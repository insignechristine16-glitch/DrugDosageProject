import base64
import io
import json
import math
import os
import threading
from dataclasses import dataclass, replace
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.ticker import StrMethodFormatter


LOW, HIGH = 800.0, 1000.0

FREQUENCIES = (1, 2, 3, 4, 6, 8, 12, 24)

TOTAL_STEP = 500

DAILY_TOTALS = tuple(range(6000, 18001, TOTAL_STEP))

BLOOD_L_PER_KG = 0.07

BLOOD_L_PER_KG_BY_AGE = ((1, 0.080), (12, 0.075), (math.inf, BLOOD_L_PER_KG))

EXTENDED_H = 168.0

REFINED_DT = 0.005

OUT = 'results'

COLORS = ('#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4')

GREEN, RED, INK = '#0ca30c', '#d03b3b', '#52514e'

plt.rcParams.update({'figure.dpi': 110, 'savefig.dpi': 200, 'axes.grid': True,
                     'grid.color': '#e1e0d9', 'grid.linewidth': 0.8,
                     'axes.edgecolor': '#c3c2b7', 'axes.spines.top': False,
                     'axes.spines.right': False, 'lines.linewidth': 2,
                     'legend.frameon': False, 'legend.fontsize': 8})

@dataclass(frozen=True)
class Parameters:
    """Store the inputs for one simulation, with the handout as the default."""

    daily_mg: float = 6000.0
    doses_per_day: int = 1
    volume_l: float = 4.60
    ka_per_h: float = 0.25
    half_life_h: float = 6.0
    dt_h: float = 0.01
    duration_h: float = 48.0
    bioavailability: float = 1.0
    medicinal_mg_l: float = LOW
    toxic_mg_l: float = HIGH
    single_dose: bool = False

    @property
    def ke_per_h(self):
        """Calculate the first-order elimination rate from the half-life."""
        return math.log(2.0) / self.half_life_h


def integer_steps(hours, dt):
    """Convert hours to steps and require the duration to fit the time grid."""
    steps = round(hours / dt)
    if steps < 1 or not math.isclose(steps * dt, hours, abs_tol=1e-9):
        raise ValueError('Duration and dose interval must be multiples of dt.')
    return steps


def simulate(p):
    """Return the time series of drug amounts and plasma concentration."""
    values = (p.daily_mg, p.volume_l, p.ka_per_h, p.half_life_h, p.dt_h,
              p.duration_h, p.bioavailability, p.medicinal_mg_l, p.toxic_mg_l)
    if not all(math.isfinite(x) for x in values):
        raise ValueError('All numerical parameters must be finite.')
    if p.daily_mg < 0 or p.volume_l <= 0 or p.ka_per_h < 0:
        raise ValueError('Require dosage >= 0, volume > 0, ka >= 0.')
    if min(p.half_life_h, p.dt_h, p.duration_h) <= 0:
        raise ValueError('Half-life, dt, and duration must be positive.')
    if not 0 < p.bioavailability <= 1:
        raise ValueError('Bioavailability must be above 0 and at most 1.')
    if not 0 < p.medicinal_mg_l < p.toxic_mg_l:
        raise ValueError('Require 0 < medicinal level < toxic level.')
    if not isinstance(p.doses_per_day, int) or p.doses_per_day < 1:
        raise ValueError('doses_per_day must be a positive integer.')
    if p.dt_h * max(p.ka_per_h, p.ke_per_h) > 1:
        raise ValueError('Time step permits negative drug amounts; reduce dt.')
    # Align the run and the dose interval to the same time grid.
    n = integer_steps(p.duration_h, p.dt_h)
    spacing = integer_steps(24.0 / p.doses_per_day, p.dt_h)
    t = [i * p.dt_h for i in range(n + 1)]
    gut, plasma, eliminated, total_in = ([0.0] * (n + 1) for _ in range(4))
    intake = [0.0] * n
    dose = p.bioavailability * p.daily_mg / p.doses_per_day
    for i in range(n):
        scheduled = i == 0 if p.single_dose else i % spacing == 0
        intake[i] = dose if scheduled else 0.0
        # Forward Euler uses the old amounts for both transfers. Intake enters the next gut state.
        absorbed = p.dt_h * p.ka_per_h * gut[i]
        excreted = p.dt_h * p.ke_per_h * plasma[i]
        gut[i + 1] = gut[i] - absorbed + intake[i]
        plasma[i + 1] = plasma[i] - excreted + absorbed
        eliminated[i + 1] = eliminated[i] + excreted
        total_in[i + 1] = total_in[i] + intake[i]
    concentration = [amount / p.volume_l for amount in plasma]
    return dict(p=p, time=t, gut=gut, plasma=plasma, eliminated=eliminated,
                total_in=total_in, intake=intake, concentration=concentration)


def first_entry(t, c, low, high):
    """Estimate when concentration first enters the target range, or return None."""
    if low <= c[0] < high:
        return t[0]
    for i in range(len(c) - 1):
        if c[i] < low <= c[i + 1]:
            return t[i] + (t[i + 1] - t[i]) * (low - c[i]) / (c[i + 1] - c[i])
        if c[i] >= high > c[i + 1]:
            # Interpolate the crossing at the upper limit.
            return t[i] + (t[i + 1] - t[i]) * (high - c[i]) / (c[i + 1] - c[i])
    return None


def exposure_hours(t, c, low, high):
    """Return hours below, within, and at or above the target range."""
    totals = [0.0, 0.0, 0.0]
    for i in range(len(t) - 1):
        a, b = c[i], c[i + 1]
        # Split each step wherever the straight line crosses a threshold.
        cuts = [0.0, 1.0]
        if b != a:
            cuts.extend(f for level in (low, high)
                        if 0 < (f := (level - a) / (b - a)) < 1)
        cuts.sort()
        for left, right in zip(cuts, cuts[1:]):
            midpoint = a + (b - a) * (left + right) / 2
            group = 0 if midpoint < low else (1 if midpoint < high else 2)
            totals[group] += (right - left) * (t[i + 1] - t[i])
    return totals


def summarize(run):
    """Measure time in range, first-entry behavior, and the final dose cycle."""
    p, t, c = run['p'], run['time'], run['concentration']
    low, high = p.medicinal_mg_l, p.toxic_mg_l
    entry = first_entry(t, c, low, high)
    below, within, above = exposure_hours(t, c, low, high)
    after_ok = False
    enough_followup = False
    if entry is not None:
        # The zero-drug initial state first crosses the lower limit.
        remaining = [low] + [v for ti, v in zip(t, c) if ti >= entry]
        enough_followup = p.duration_h - entry >= 24.0 / p.doses_per_day
        after_ok = enough_followup and min(remaining) >= low and max(remaining) < high
    m = integer_steps(24.0 / p.doses_per_day, p.dt_h)
    cycle_change, cycle_min, cycle_max, cycle_mean, cycle_ok = None, None, None, None, False
    if len(c) >= 2 * m + 1:
        # Compare matching points in the last two dose intervals to check convergence.
        current, previous = c[-m - 1:], c[-2 * m - 1:-m]
        scale = max(current) if max(current) > 0 else 1.0    # 0/0 for a zero dose
        cycle_change = max(abs(a - b) for a, b in zip(current, previous)) / scale
        cycle_min, cycle_max = min(current), max(current)
        cycle_mean = sum(current[1:]) / m
        cycle_ok = cycle_change < 0.001 and cycle_min >= low and cycle_max < high
    # Account for every modeled dose across the gut, plasma, and eliminated amounts.
    balance = max(abs(g + q + e - d) for g, q, e, d in
                  zip(run['gut'], run['plasma'], run['eliminated'], run['total_in']))
    return dict(daily_mg=p.daily_mg, doses_per_day=p.doses_per_day,
                mg_per_dose=p.daily_mg / p.doses_per_day,
                interval_h=24.0 / p.doses_per_day, volume_l=p.volume_l,
                duration_h=p.duration_h, dt_h=p.dt_h,
                peak_full_mg_l=max(c), trough_full_mg_l=min(c),
                first_entry_h=entry, below_h=below, within_h=within,
                at_or_above_toxic_h=above,
                full_run_ever_reaches_toxic=max(c) >= high,
                at_least_one_interval_after_entry=enough_followup,
                stays_in_range_after_first_entry=after_ok,
                last_cycle_min_mg_l=cycle_min, last_cycle_max_mg_l=cycle_max,
                last_cycle_mean_mg_l=cycle_mean,
                last_cycle_relative_change=cycle_change,
                last_cycle_converged=cycle_change is not None and cycle_change < 0.001,
                last_cycle_in_range_and_converged=cycle_ok,
                max_mass_balance_error_mg=balance,
                medicinal_mg_l=low, toxic_mg_l=high)


def ka_from_peak_time(tmax_h, half_life_h):
    """Compute the absorption rate by bisection from the single-dose peak time."""
    ke = math.log(2.0) / half_life_h
    if not 0 < tmax_h < 1 / ke:
        raise ValueError(f'Time of peak must be between 0 and {1 / ke:.2f} h for this '
                         'half-life; otherwise enter ka_per_h instead.')

    def peak_time(ka):
        """Calculate the single-dose peak time for a trial absorption rate."""
        return math.log(ka / ke) / (ka - ke)

    # Find bounds around the answer, then halve the interval repeatedly.
    low, high = ke, 2 * ke
    while peak_time(high) > tmax_h:
        low, high = high, 2 * high
    for _ in range(100):
        middle = (low + high) / 2
        if peak_time(middle) > tmax_h:
            low = middle
        else:
            high = middle
    return (low + high) / 2


def yes_no(flag):
    """Format a true or false value for the study tables."""
    return 'Yes' if flag else 'No'


def hours(value):
    """Round a time to two decimals or report that the event never occurred."""
    return 'never' if value is None else round(value, 2)


def zone(c, low=LOW, high=HIGH):
    """Classify a concentration as below target, in range, or toxic."""
    return f'below {low:g}' if c < low else ('in range' if c < high else 'toxic')


def sig(value, digits=4):
    """Round a number to the requested count of significant digits."""
    return float(f'{value:.{digits}g}')


def schedule_text(r):
    """Describe a schedule by its daily total and dose frequency."""
    if r is None:
        return 'no tested schedule'
    n = r['doses_per_day']
    return f"{r['daily_mg']:,g} mg/day as {n} dose{'s' if n > 1 else ''}/day"


def status(row):
    """Assign a status from the final cycle and the first-entry check."""
    if not row['last_cycle_converged']:
        return 'n/c'
    if row['last_cycle_in_range_and_converged']:
        return 'OK+' if row['stays_in_range_after_first_entry'] else 'OK'
    if row['last_cycle_max_mg_l'] < row['medicinal_mg_l']:
        return 'low'
    if row['last_cycle_min_mg_l'] >= row['medicinal_mg_l']:
        return 'high'
    return 'dip' if row['last_cycle_max_mg_l'] < row['toxic_mg_l'] else 'swing'


def plot_concentration(ax, series, title):
    """Plot one or more concentration curves against the target band."""
    p = series[0][1]['p']
    low, high = p.medicinal_mg_l, p.toxic_mg_l
    end = max(run['time'][-1] for _, run in series)
    top = max(max(run['concentration']) for _, run in series)
    ax.axhspan(low, high, color=GREEN, alpha=0.08, lw=0)
    ax.axhline(low, color=GREEN, lw=1.2, ls='--')
    ax.axhline(high, color=RED, lw=1.2, ls='--')
    ax.text(1.01, low, f'medicinal\n{low:g} mg/L', transform=ax.get_yaxis_transform(),
            va='center', color=INK, fontsize=8)
    ax.text(1.01, high, f'toxic\n{high:g} mg/L', transform=ax.get_yaxis_transform(),
            va='center', color=INK, fontsize=8)
    for color, (label, run) in zip(COLORS, series):
        ax.plot(run['time'], run['concentration'], color=color, label=label)
    ax.set(title=title, xlabel='Time (hours)', ylabel='Concentration (mg/L)',
           xlim=(0, end), ylim=(0, max(high * 1.12, top * 1.05)))
    if len(series) > 1:
        ax.legend(loc='best')


def plot_amounts(ax, run, title):
    """Plot drug in the gut, drug in plasma, and total eliminated over time."""
    for color, key, label in zip(COLORS, ('gut', 'plasma', 'eliminated'),
                                 ('Medicine in intestines G', 'Drug in plasma P', 'Eliminated so far E')):
        ax.plot(run['time'], run[key], color=color, label=label)
    ax.set(title=title, xlabel='Time (hours)', ylabel='Amount (mg)', xlim=(0, run['p'].duration_h), ylim=(0, None))
    ax.yaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
    ax.legend(loc='upper left')


base = Parameters()

criteria = (('Repeating cycle in range', 'last_cycle_in_range_and_converged'),
            ('Stays in range after first entry', 'stays_in_range_after_first_entry'))

def estimated_dose_window(row):
    """Estimate whole-mg daily totals that keep the repeating cycle in range."""
    lowest = row['daily_mg'] * row['medicinal_mg_l'] / row['last_cycle_min_mg_l']
    upper_limit = row['daily_mg'] * row['toxic_mg_l'] / row['last_cycle_max_mg_l']
    # Include the lower bound and stop at the last integer below the upper bound.
    first, last = math.ceil(lowest), math.ceil(upper_limit) - 1
    return f'{first:,} - {last:,}' if first <= last else 'no whole-mg total'


def blood_l_per_kg(age_years=None):
    """Choose the blood-volume factor for the simulated age group [4]."""
    if age_years is None:
        return BLOOD_L_PER_KG
    return next(l_per_kg for under, l_per_kg in BLOOD_L_PER_KG_BY_AGE if age_years < under)


def blood_volume_l(weight_kg, age_years=None):
    """Estimate blood volume using the model's age-based litres per kg [4]."""
    return blood_l_per_kg(age_years) * weight_kg


def candidate_totals(p, step_mg):
    """List daily totals whose steady-state mean can meet the target."""
    per_mg_l = 24 * p.ke_per_h * p.volume_l / p.bioavailability   # mg/day for an average of 1 mg/L
    return [k * step_mg for k in range(math.ceil(p.medicinal_mg_l * per_mg_l / step_mg),
                                       math.ceil(p.toxic_mg_l * per_mg_l / step_mg))]


def best_schedule(p, step_mg):
    """Pick the fewest doses, then the lowest total whose cycle passes at both time steps."""
    for frequency in FREQUENCIES:
        for daily in candidate_totals(p, step_mg):
            q = replace(p, daily_mg=daily, doses_per_day=frequency)
            if summarize(simulate(q))['last_cycle_in_range_and_converged']:
                fine = summarize(simulate(replace(q, dt_h=REFINED_DT)))
                if fine['last_cycle_in_range_and_converged']:
                    return fine
    return None


REAL_DRUG = None

def drug_parameters(drug, weight_kg, age_years=None):
    """Build simulation parameters from the optional regimen configuration."""
    half_life_h, l_per_kg = drug['half_life_h'], drug['volume_l_per_kg']
    for first_age, end_age, group_half_life_h, group_l_per_kg in drug.get('age_groups', ()):
        if age_years is not None and first_age <= age_years < end_age:
            half_life_h, l_per_kg = group_half_life_h, group_l_per_kg
    ka = drug.get('ka_per_h') or ka_from_peak_time(drug['time_of_peak_h'], half_life_h)
    # Let the slower process set the minimum time needed to approach a repeating cycle.
    slower_half_life_h = math.log(2.0) / min(ka, math.log(2.0) / half_life_h)
    return Parameters(daily_mg=drug['dose_mg'] * drug['doses_per_day'], doses_per_day=drug['doses_per_day'],
                      volume_l=l_per_kg * weight_kg, ka_per_h=ka,
                      half_life_h=half_life_h, bioavailability=drug['bioavailability'],
                      medicinal_mg_l=drug['medicinal_mg_l'], toxic_mg_l=drug['toxic_mg_l'],
                      duration_h=max(EXTENDED_H, 24.0 * math.ceil(12 * slower_half_life_h / 24)))


drug_p = None

HANDOUT_NAME = 'Handout drug'

DRUGS = [HANDOUT_NAME] + ([name] if drug_p is not None else [])

def recommend(drug_name, age_years, weight_kg):
    """Calculate the age-and-weight simulation result and prepare its display text."""
    if drug_name == HANDOUT_NAME:
        p, step = Parameters(volume_l=blood_volume_l(weight_kg, age_years), duration_h=EXTENDED_H), TOTAL_STEP
        volume = f'Blood volume {p.volume_l:.2f} L = {1000 * blood_l_per_kg(age_years):g} mL/kg x {weight_kg:g} kg'
        adult_values = True
    else:
        p, step = drug_parameters(REAL_DRUG, weight_kg, age_years), REAL_DRUG['daily_step_mg']
        volume = f'Volume of distribution {p.volume_l:.1f} L'
        adult_values = not any(first <= age_years < end for first, end, *_ in REAL_DRUG.get('age_groups', ()))
    # Try smaller daily-total increments only when the current search finds no match.
    for size in (step, step / 5, step / 50):
        best = best_schedule(p, size)
        if best is not None:
            break
    low, high = p.medicinal_mg_l, p.toxic_mg_l
    result = dict(p=p, best=best, run=None, title='', headline='No tested schedule fits',
                  details=[volume, f'No dose keeps the level between {low:g} and {high:g} mg/L.'])
    if best is None:
        return result
    n = best['doses_per_day']
    result['run'] = simulate(replace(p, daily_mg=best['daily_mg'], doses_per_day=n))
    result['title'] = f'{schedule_text(best)} ({weight_kg:g} kg, age {age_years:g})'
    result['headline'] = f"{sig(best['mg_per_dose']):,g} mg every {best['interval_h']:g} hours"
    result['details'] = [
        f"{n} dose{'s' if n > 1 else ''} a day = {best['daily_mg']:,g} mg per day", volume,
        f"After a week the level repeats between {sig(best['last_cycle_min_mg_l']):g} and "
        f"{sig(best['last_cycle_max_mg_l']):g} mg/L (target {low:g} to {high:g} mg/L).",
        f"It first reaches {low:g} mg/L after {hours(best['first_entry_h'])} h"
        + ('.' if best['stays_in_range_after_first_entry'] else ' and dips below it during the first days.')]
    if size < step:
        result['details'].append(f'Small patient: no dose fits in steps of {step:g} mg/day, so steps of '
                                 f'{size:g} mg/day were used.')
    if age_years < 18 and adult_values:
        result['details'].append(
            'Age affects estimated blood volume only. Absorption and half-life use the handout values.'
            if drug_name == HANDOUT_NAME else 'Under 18: the label values are for adults (add age_groups).')
    return result


def picture(fig):
    """Encode a graph as base64 PNG text for the browser response."""
    fig.tight_layout()
    image = io.BytesIO()
    fig.savefig(image, format='png', dpi=150, bbox_inches='tight')
    return base64.b64encode(image.getvalue()).decode()


def web_answer(drug_name, age_text, weight_text):
    """Validate age and weight, then return the simulated schedule and graph."""
    if drug_name not in DRUGS:
        return dict(found=False, headline='Check the numbers',
                    details=['Select a drug from the calculator list.'], graph=None)
    try:
        age, weight = float(age_text), float(weight_text)
    except ValueError:
        age = weight = math.nan
    if not (0 <= age <= 110 and 2 <= weight <= 250):
        return dict(found=False, headline='Check the numbers',
                    details=['Age must be 0 to 110 years and weight 2 to 250 kg.'], graph=None)
    with WEB_LOCK:                      # one calculation at a time: matplotlib is not thread-safe
        result = recommend(drug_name, age, weight)
        graph = None
        if result['run']:
            fig = Figure(figsize=(7.2, 4.6))
            plot_concentration(fig.add_subplot(), [(result['title'], result['run'])], result['title'])
            fig.tight_layout()
            fig.savefig(os.path.join(OUT, 'fig7_patient_dose.png'), bbox_inches='tight')
            graph = picture(fig)
    print(f"Calculator: {drug_name}, age {age:g}, {weight:g} kg -> {result['headline']}")
    return dict(found=result['run'] is not None, headline=result['headline'],
                details=result['details'], graph=graph)


def web_number(form, key, label, low, high, default=None):
    """Read a form number or raise an error the browser can display."""
    try:
        value = float(form.get(key, default))
    except (TypeError, ValueError):
        value = math.nan
    if not low <= value <= high:
        raise ValueError(f'{label} must be a number from {low:,g} to {high:,g}.')
    return value


def web_parameters(form, length_h, row=''):
    """Turn a form row into parameters, using handout defaults where needed."""
    doses = web_number(form, 'doses' + row, 'Doses per day', 1, 24)
    if doses not in FREQUENCIES:
        raise ValueError('Doses per day must be ' + ', '.join(map(str, FREQUENCIES)) + '.')
    p = Parameters(daily_mg=web_number(form, 'daily' + row, 'Daily dose', 1, 1000000), doses_per_day=int(doses),
                   volume_l=web_number(form, 'volume' + row, 'Blood volume', 0.05, 200),
                   ka_per_h=web_number(form, 'ka', 'Absorption rate', 0.01, 20, base.ka_per_h),
                   half_life_h=web_number(form, 'half_life', 'Half-life', 0.1, 200, base.half_life_h),
                   bioavailability=web_number(form, 'bioavailability', 'Bioavailability', 0.01, 1, base.bioavailability),
                   medicinal_mg_l=web_number(form, 'low', 'Medicinal level', 0.001, 100000, LOW),
                   toxic_mg_l=web_number(form, 'high', 'Toxic level', 0.001, 1000000, HIGH),
                   duration_h=length_h)
    if p.medicinal_mg_l >= p.toxic_mg_l:
        raise ValueError('The medicinal level must be below the toxic level.')
    return p


def level(value):
    """Format a concentration for the browser's result tables."""
    return f'{value:,.1f}' if abs(value) >= 100 else f'{sig(value):g}'


def entry_text(row):
    """Show the first time in range, or report that the curve never entered."""
    return 'never' if row['first_entry_h'] is None else f"{row['first_entry_h']:.2f} h"


def verdict(row):
    """Explain a schedule's status in a sentence for the browser."""
    if status(row) == 'n/c' and row['peak_full_mg_l'] < row['medicinal_mg_l']:
        return 'It never reaches the medicinal level in this run, and the level is still changing. Try a longer run.'
    return {'OK+': 'In range from the first time it reaches the medicinal level until the end.',
            'OK': 'The repeating cycle stays in range, but the level dips below the medicinal level during build-up.',
            'low': 'Too low: even the peaks stay below the medicinal level.',
            'dip': 'Too low at the bottom of each cycle: the troughs fall below the medicinal level.',
            'high': 'Too high: the peaks reach the toxic level.',
            'swing': 'Swings too much: the peaks reach the toxic level and the troughs fall below the medicinal level.',
            'n/c': 'Not settled yet: the level has not reached a repeating pattern in this run. Try a longer run.'
            }[status(row)]


def web_schedule(form):
    """Run one schedule and return its verdict, time series table, and graphs."""
    length_h = web_number(form, 'hours', 'Run length', 48, 336, 48)
    if length_h not in (48, 72, 168, 336):
        raise ValueError('Run length must be 48, 72, 168 or 336 hours.')
    p = web_parameters(form, length_h)
    run = simulate(p)
    row, c = summarize(run), run['concentration']
    top = max(range(len(c)), key=c.__getitem__)
    theory = p.bioavailability * p.daily_mg / (24 * p.ke_per_h * p.volume_l)
    facts = [['Each dose', f"{sig(row['mg_per_dose']):,g} mg every {row['interval_h']:g} hours"],
             ['Highest level in the run', f"{level(c[top])} mg/L at {run['time'][top]:.2f} h"],
             ['First reaches the target range', entry_text(row)],
             [f'Hours below / in range / toxic (of {length_h:g})',
              f"{row['below_h']:.1f} / {row['within_h']:.1f} / {row['at_or_above_toxic_h']:.1f}"],
             ['Last cycle: trough to peak',
              f"{level(row['last_cycle_min_mg_l'])} to {level(row['last_cycle_max_mg_l'])} mg/L"],
             ['Last cycle: peak/trough', f"{row['last_cycle_max_mg_l'] / row['last_cycle_min_mg_l']:.3f} "
              f'(the limits allow under {p.toxic_mg_l / p.medicinal_mg_l:.3g})'],
             ['Last cycle: average', f"{level(row['last_cycle_mean_mg_l'])} mg/L"],
             ['Long-run average from the formula', f'{level(theory)} mg/L'],
             ['Last cycle repeats the one before within 0.1%?',
              f"{yes_no(row['last_cycle_converged'])} (change {row['last_cycle_relative_change']:.1%})"],
             ['Drug balance error', f"{row['max_mass_balance_error_mg']:.1e} mg"]]
    every_h = 2.0 if length_h <= 72 else 6.0
    value_rows = []
    for i in range(0, len(c), integer_steps(every_h, p.dt_h)):
        value_rows.append([f"{run['time'][i]:g}", f"{run['intake'][i] if i < len(run['intake']) else 0:,g}",
                           f"{run['gut'][i]:,.1f}", f"{run['plasma'][i]:,.1f}", f"{run['eliminated'][i]:,.1f}",
                           level(c[i]), zone(c[i], p.medicinal_mg_l, p.toxic_mg_l)])
    fig = Figure(figsize=(7.2, 7.2))
    upper, lower = fig.subplots(2, 1)
    plot_concentration(upper, [(schedule_text(row), run)], f'{schedule_text(row)}, {p.volume_l:g} L')
    plot_amounts(lower, run, 'Drug amounts in each part of the model')
    print(f'Schedule: {schedule_text(row)}, {p.volume_l:g} L, {length_h:g} h -> {status(row)}')
    return dict(found=True, status=status(row), headline=schedule_text(row), details=[verdict(row)], facts=facts,
                values_title=f'Values every {every_h:g} hours',
                value_columns=['Time (h)', 'Dose taken (mg)', 'Intestines G (mg)', 'Plasma P (mg)',
                               'Eliminated E (mg)', 'Concentration C (mg/L)', 'Zone'],
                value_rows=value_rows, graph=picture(fig))


def web_compare(form):
    """Compare up to five one-week schedules on one graph and in a results table."""
    span_h = web_number(form, 'span', 'Graph length', 48, 168, 72)
    runs = [simulate(web_parameters(form, EXTENDED_H, str(i))) for i in range(5) if form.get(f'daily{i}')]
    if not runs:
        raise ValueError('Enter at least one schedule.')
    texts = [(f'{r["p"].daily_mg:,g} mg/day',
              f'{r["p"].doses_per_day} dose{"s" if r["p"].doses_per_day > 1 else ""}/day',
              f'{r["p"].volume_l:.2f} L') for r in runs]
    differs = [i for i in range(3) if len({text[i] for text in texts}) > 1] or [0, 1, 2]
    labels = [', '.join(text[i] for i in differs) for text in texts]
    shared = ', '.join(texts[0][i] for i in range(3) if i not in differs)
    rows = []
    for label, run in zip(labels, runs):
        r = summarize(run)
        rows.append([label, f"{sig(r['mg_per_dose']):,g}", f"{r['interval_h']:g}", level(r['last_cycle_min_mg_l']),
                     level(r['last_cycle_max_mg_l']), f"{r['last_cycle_max_mg_l'] / r['last_cycle_min_mg_l']:.3f}",
                     level(r['last_cycle_mean_mg_l']), f"{r['within_h']:.1f}", entry_text(r), status(r)])
    fig = Figure(figsize=(7.2, 4.6))
    ax = fig.add_subplot()
    plot_concentration(ax, list(zip(labels, runs)), f'First {span_h:g} hours')
    ax.set_xlim(0, span_h)
    print(f'Compare: {len(runs)} schedule{"s" if len(runs) > 1 else ""}')
    return dict(found=True, headline=shared or f'{len(runs)} schedules', graph=picture(fig), rows=rows,
                columns=['Schedule', 'mg per dose', 'Every (h)', 'Trough (mg/L)', 'Peak (mg/L)', 'Peak/trough',
                         'Average (mg/L)', 'Hours in range (of 168)', 'First entry', 'Status'])


def web_find(form):
    """Search schedules at one volume and return the status map and refined picks."""
    volume = web_number(form, 'volume', 'Blood volume', 0.05, 200, 4.60)
    first = web_number(form, 'first', 'Lowest daily total', 1, 1000000, DAILY_TOTALS[0])
    last = web_number(form, 'last', 'Highest daily total', first, 1000000, DAILY_TOTALS[-1])
    step = web_number(form, 'step', 'Step', 1, 1000000, TOTAL_STEP)
    count = math.floor((last - first) / step + 1e-9) + 1
    if count > 61:
        raise ValueError('Test at most 61 daily totals: use a larger step or a smaller range.')
    totals = [first + k * step for k in range(count)]
    tested = {(d, f): summarize(simulate(Parameters(daily_mg=d, doses_per_day=f, volume_l=volume,
                                                    duration_h=EXTENDED_H)))
              for d in totals for f in FREQUENCIES}
    # Recheck candidates before ranking the schedules.
    checked = {(d, f): summarize(simulate(Parameters(daily_mg=d, doses_per_day=f, volume_l=volume,
                                                     duration_h=EXTENDED_H, dt_h=REFINED_DT)))
               for (d, f), r in tested.items()
               if r['last_cycle_in_range_and_converged'] or r['stays_in_range_after_first_entry']}
    refinement_rows = [[f'{d:,g}', f, status(tested[d, f]), status(r)] for (d, f), r in checked.items()
                       if status(tested[d, f]) != status(r)]
    refinement_note = (f'{len(checked)} candidates were rechecked at {REFINED_DT:g} h. '
                       'The selected schedules use the finer results.')
    if not refinement_rows:
        refinement_note += ' No status labels changed.'
    picks = {}
    for label, key in criteria:
        passing = [r for r in checked.values() if r[key]]
        picks[label] = min(passing, key=lambda r: (r['doses_per_day'], r['daily_mg'])) if passing else None
    details, series = [], []
    for label, r in picks.items():
        if r is None:
            details.append(f'{label}: no tested schedule.')
            continue
        details.append(f"{label}: {schedule_text(r)} ({sig(r['mg_per_dose']):,g} mg every {r['interval_h']:g} hours, "
                       f"repeats between {level(r['last_cycle_min_mg_l'])} and {level(r['last_cycle_max_mg_l'])} mg/L).")
        series.append((f'{label}: {schedule_text(r)}',
                       simulate(Parameters(daily_mg=r['daily_mg'], doses_per_day=r['doses_per_day'], volume_l=volume,
                                           duration_h=EXTENDED_H, dt_h=REFINED_DT))))
    window_rows = []
    for f in FREQUENCIES:
        r = tested[first, f]
        window_rows.append([f, f"{r['last_cycle_max_mg_l'] / r['last_cycle_min_mg_l']:.3f}",
                            estimated_dose_window(r)])
    graph = None
    if series:
        fig = Figure(figsize=(7.2, 4.6))
        plot_concentration(fig.add_subplot(), series, f'Selected tested schedules at {volume:g} L')
        graph = picture(fig)
    best = picks[criteria[0][0]]
    headline = schedule_text(best) if best else 'No tested schedule fits'
    print(f'Find: {volume:g} L -> {headline}')
    return dict(found=best is not None, headline=headline, details=details, graph=graph,
                map_columns=['Daily total (mg)'] + [f'{f}/day' for f in FREQUENCIES],
                map_rows=[[f'{d:,g}'] + [status(tested[d, f]) for f in FREQUENCIES] for d in totals],
                refinement_note=refinement_note,
                refinement_columns=['Daily total (mg)', 'Doses/day', '0.01 h', '0.005 h'] if refinement_rows else [],
                refinement_rows=refinement_rows,
                window_columns=['Doses/day', 'Peak/trough', f'Daily total at {volume:g} L (mg/day)'],
                window_rows=window_rows)


def web_measured(form):
    """Plot one Theoph subject's prediction and measurements alongside the saved errors."""
    subject = web_number(form, 'subject', 'Person', 1, 12, 1)
    if not subject.is_integer():
        raise ValueError('Person must be a whole number from 1 to 12.')
    subject = int(subject)
    samples = pd.read_csv(os.path.join(OUT, 'theoph_observed_vs_predicted.csv'))
    people = pd.read_csv(os.path.join(OUT, 'theoph_subject_metrics.csv'))
    group = samples[samples['Subject'] == subject].sort_values('Time_h')
    person = people[people['Subject'] == subject].iloc[0]
    weight, dose, start = (float(group.iloc[0][key]) for key in
                           ('Weight_kg', 'Single_dose_mg', 'Initial_concentration_mg_L'))
    fixed = {row['Parameter']: row['Value'] for row in theoph_comparison['parameters']}
    p = Parameters(daily_mg=dose, doses_per_day=1, volume_l=fixed['Distribution volume per kg'] * weight,
                   ka_per_h=fixed['Absorption rate'], half_life_h=fixed['Half-life'], duration_h=25.,
                   single_dose=True, dt_h=fixed['Numerical time step'], medicinal_mg_l=10., toxic_mg_l=20.)
    run = simulate(p)
    curve = [c + start * math.exp(-p.ke_per_h * t) for t, c in zip(run['time'], run['concentration'])]
    fig = Figure(figsize=(7.2, 4.6))
    ax = fig.add_subplot()
    ax.plot(run['time'], curve, color=COLORS[0], label='Model with fixed published values')
    ax.scatter(group['Time_h'], group['Observed_mg_L'], s=30, color=COLORS[1], zorder=3, label='Measured serum')
    ax.set(title=f'Person {subject}: {weight:g} kg, one dose of {dose:,.0f} mg', xlabel='Time after one dose (h)',
           ylabel='Concentration (mg/L)', xlim=(0, 25), ylim=(0, None))
    ax.legend(loc='best')
    overall = theoph_comparison['metrics'][0]
    print(f'Measured data: person {subject}')
    return dict(
        found=True, headline=f"Average error {person['Post-dose MAE (mg/L)']:.4f} mg/L", graph=picture(fig),
        details=[f'Weight {weight:g} kg, one dose of {dose:,.1f} mg.',
                 f"Root mean squared error {person['Post-dose RMSE (mg/L)']:.4f} mg/L over 10 samples after the dose.",
                 f"Highest measured {person['Observed sampled peak (mg/L)']:.2f} mg/L; "
                 f"highest predicted {person['Predicted sampled peak (mg/L)']:.2f} mg/L."],
        overall=[['Average error (MAE)', f"{overall['MAE (mg/L)']:.4f} mg/L"],
                 ['Root mean squared error (RMSE)', f"{overall['RMSE (mg/L)']:.4f} mg/L"],
                 ['Average bias (predicted minus measured)', f"{overall['Mean bias (mg/L)']:+.4f} mg/L"],
                 ['Descriptive R squared', f"{overall['R squared (descriptive)']:.4f}"],
                 ['What this does not show', 'One dose only: it does not test repeating doses, children or '
                                             'individual prescriptions.']],
        sample_columns=['Time (h)', 'Measured (mg/L)', 'Predicted (mg/L)', 'Predicted minus measured (mg/L)'],
        sample_rows=[[f"{row['Time_h']:g}", f"{row['Observed_mg_L']:.2f}", f"{row['Predicted_mg_L']:.2f}",
                      f"{row['Residual_predicted_minus_observed_mg_L']:+.2f}"] for _, row in group.iterrows()],
        people_columns=['Person', 'Weight (kg)', 'Dose (mg)', 'Average error (mg/L)', 'RMSE (mg/L)'],
        people_rows=[[int(row['Subject']), f"{row['Weight (kg)']:g}", f"{row['Single dose (mg)']:,.1f}",
                      f"{row['Post-dose MAE (mg/L)']:.4f}", f"{row['Post-dose RMSE (mg/L)']:.4f}"]
                     for _, row in people.iterrows()])


WEB_CALCULATIONS = {'/api/schedule': web_schedule, '/api/compare': web_compare,
                    '/api/find': web_find, '/api/measured': web_measured}

WEB_LOCK = threading.Lock()

theoph_comparison = json.loads(Path(OUT, 'theoph_validation_report.json').read_text())


def run_calculation(path, query):
    form = json.loads(query)
    try:
        if path == '/api/dose':
            answer = web_answer(form.get('drug', ''), form.get('age', ''), form.get('weight', ''))
        else:
            answer = WEB_CALCULATIONS[path](form)
    except ValueError as problem:
        answer = dict(found=False, headline='Check the numbers', details=[str(problem)])
    return json.dumps(answer)
