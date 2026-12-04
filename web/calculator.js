// Connect the calculator's tabs to Python and display the returned tables and graphs.

// Look up a page element by its ID.
const $ = id => document.getElementById(id);
const STATUS = {'OK+': 's-okplus', OK: 's-ok', low: 's-low', dip: 's-dip', high: 's-high', swing: 's-swing', 'n/c': 's-nc'};
const REFERENCE = JSON.parse(document.querySelector('main').dataset.reference);
// Each preset stores the graph length and rows of daily total, frequency, and volume.
const PRESETS = {
  split: [48, [1, 2, 3, 4, 6].map(doses => [6000, doses, 4.6])],
  totals: [72, [6000, 9000, 12000, 15000].map(daily => [daily, 4, 4.6])],
  volumes: [72, [3.68, 4.6, 5.52].map(volume => [REFERENCE[0], REFERENCE[1], volume])],
};
const LEGEND = [['OK+', 'in range from first entry to the end'], ['OK', 'repeating cycle in range, dips during build-up'],
  ['low', 'never reaches the medicinal level'], ['dip', 'troughs fall below it'], ['high', 'peaks reach the toxic level'],
  ['swing', 'both limits crossed'], ['n/c', 'not settled yet']];

// Send form values to the Python worker in this browser.
const runtimeStatus = $('runtime-status');
const calculatorWorker = new Worker(
  new URL('./calculator-worker.mjs', document.currentScript.src),
  {type: 'module'}
);
const pending = new Map();
let requestId = 0;
let calculatorFailed = false;

function failCalculator() {
  calculatorFailed = true;
  runtimeStatus.textContent = 'Python could not load. Check your connection and reload the page.';
  runtimeStatus.hidden = false;
  pending.forEach(({reject}) => reject());
  pending.clear();
}

calculatorWorker.addEventListener('error', failCalculator);
calculatorWorker.addEventListener('message', ({data}) => {
  if (data.type === 'ready') {
    runtimeStatus.hidden = true;
  } else if (data.type === 'startupError') {
    failCalculator();
  } else {
    const request = pending.get(data.id);
    pending.delete(data.id);
    if (data.type === 'result') request.resolve(data.answer);
    else request.reject();
  }
});

async function ask(path, query) {
  try {
    if (calculatorFailed) throw new Error('Python failed to load');
    const id = ++requestId;
    return await new Promise((resolve, reject) => {
      pending.set(id, {resolve, reject});
      calculatorWorker.postMessage({id, path, query});
    });
  } catch {
    return {
      found: false,
      headline: 'The calculation could not run',
      details: [calculatorFailed ? 'Reload the page to restart Python.' : 'Try the calculation again.']
    };
  }
}


// Replace a result list with plain-text items from the reply.
function fillList(list, items) {
  list.replaceChildren(...items.map(text => {
    const item = document.createElement('li');
    item.textContent = text;
    return item;
  }));
}

// Build a table and apply status colors to the designated columns.
function fillTable(table, headers, rows, statusFrom = Infinity) {
  table.replaceChildren();
  if (headers.length) {
    const head = table.createTHead().insertRow();
    headers.forEach(text => {
      const cell = document.createElement('th');
      cell.scope = 'col';
      cell.textContent = text;
      head.append(cell);
    });
  }
  const body = table.createTBody();
  rows.forEach(values => {
    const row = body.insertRow();
    values.forEach((text, index) => {
      const cell = row.insertCell();
      cell.textContent = text;
      if (index >= statusFrom) cell.className = STATUS[text] || '';
    });
  });
}

// Show the headline, details, and optional graph for a calculation tab.
function showAnswer(prefix, answer) {
  const headline = $(prefix + '-headline');
  headline.textContent = answer.headline;
  headline.classList.toggle('problem', !answer.found);
  fillList($(prefix + '-details'), answer.details || []);
  const graph = $(prefix + '-graph');
  graph.hidden = !answer.graph;
  if (answer.graph) graph.src = 'data:image/png;base64,' + answer.graph;
  else graph.removeAttribute('src');
}

// Connect a form to its Python endpoint and return a function that can also run it on demand.
function connect(formId, path, show) {
  const form = $(formId), button = form.querySelector('button[type=submit]'), label = button.textContent;
  let latestRun = 0;
  // Submit the current inputs and apply the reply only if it is the latest request.
  const run = async event => {
    if (event) event.preventDefault();
    const runId = ++latestRun;
    button.disabled = true;
    button.textContent = 'Calculating...';
    // Omit blank optional fields so the model applies its existing defaults.
    const fields = [...new FormData(form)].filter(([, value]) => value !== '');
    const answer = await ask(path, Object.fromEntries(fields));
    if (runId !== latestRun) return;
    show(answer);
    button.disabled = false;
    button.textContent = label;
  };
  form.addEventListener('submit', run);
  // Reset also invalidates a pending result so it cannot restore the cleared output.
  form.addEventListener('reset', () => {
    latestRun += 1;
    button.disabled = false;
    button.textContent = label;
    show({found: true, headline: ''});
    form.closest('.tab').querySelectorAll('details[open]').forEach(details => { details.open = false; });
  });
  return run;
}

// Patient dosage shows the age-and-weight result using the shared answer layout.
connect('form-patient', '/api/dose', answer => showAnswer('p', answer));

// Try a schedule adds a status badge, summary figures, and a table over time.
connect('form-schedule', '/api/schedule', answer => {
  showAnswer('s', answer);
  const chip = $('s-status');
  chip.textContent = answer.status || '';
  chip.className = 'chip ' + (STATUS[answer.status] || '');
  chip.hidden = !answer.status;
  fillTable($('s-facts'), [], answer.facts || []);
  $('s-values-title').textContent = answer.values_title || 'Values over time';
  fillTable($('s-values'), answer.value_columns || [], answer.value_rows || []);
});

// Prefill the examples once. The HTML values stay blank so Reset clears the forms.
document.querySelectorAll('form [data-initial-value]').forEach(field => {
  field.value = field.dataset.initialValue;
});

// Make five comparison rows from one HTML template, with a unique index for each row.
const compareForm = $('form-compare');
for (let i = 0; i < 5; i++) {
  const letter = 'ABCDE'[i];
  const row = $('c-row-template').content.cloneNode(true);
  row.querySelector('td').textContent = letter;
  row.querySelectorAll('[name]').forEach(field => {
    field.name += i;
    field.setAttribute('aria-label', `Schedule ${letter} ${field.dataset.label}`);
  });
  $('c-rows').append(row);
}
// Show the comparison graph and the final-cycle table for the entered schedules.
const runCompare = connect('form-compare', '/api/compare', answer => {
  showAnswer('c', answer);
  const columns = answer.columns || [];
  fillTable($('c-table'), columns, answer.rows || [], columns.length - 1);
});

// Fill the comparison form from a study preset.
function fillPreset(name) {
  const [span, rows] = PRESETS[name];
  for (let i = 0; i < 5; i++) {
    const [daily, doses, volume] = rows[i] || ['', 4, ''];
    compareForm.elements['daily' + i].value = daily;
    compareForm.elements['doses' + i].value = doses;
    compareForm.elements['volume' + i].value = volume;
  }
  $('c-span').value = span;
}
fillPreset('split');
document.querySelectorAll('[data-preset]').forEach(button =>
  button.addEventListener('click', () => {
    fillPreset(button.dataset.preset);
    runCompare();
  }));

// Show the initial status map, finer-step changes, and estimated dose windows.
connect('form-find', '/api/find', answer => {
  showAnswer('f', answer);
  fillTable($('f-map'), answer.map_columns || [], answer.map_rows || [], 1);
  $('f-refinement-note').textContent = answer.refinement_note || '';
  fillTable($('f-refinement'), answer.refinement_columns || [], answer.refinement_rows || [], 2);
  fillTable($('f-windows'), answer.window_columns || [], answer.window_rows || []);
});

// Show the selected Theoph subject's graph and the saved comparison results.
const runMeasured = connect('form-measured', '/api/measured', answer => {
  showAnswer('m', answer);
  fillTable($('m-overall'), [], answer.overall || []);
  fillTable($('m-samples'), answer.sample_columns || [], answer.sample_rows || []);
  fillTable($('m-people'), answer.people_columns || [], answer.people_rows || []);
});
$('m-subject').addEventListener('change', runMeasured);

// Use the same status legend on every tab that needs it.
document.querySelectorAll('.legend').forEach(note => {
  note.innerHTML = LEGEND.map(([label, text]) => `<span class="chip ${STATUS[label]}">${label}</span> ${text}`).join(' &nbsp; ');
});

const tabs = [...document.querySelectorAll('[role=tab]')];
// Switch the visible panel and update the page address.
function openTab(name) {
  tabs.forEach(tab => {
    const open = tab.dataset.tab === name;
    tab.setAttribute('aria-selected', open);
    tab.tabIndex = open ? 0 : -1;
  });
  document.querySelectorAll('.tab').forEach(panel => { panel.hidden = panel.id !== 'tab-' + name; });
  history.replaceState(null, '', '#' + name);
}
tabs.forEach(tab => tab.addEventListener('click', () => openTab(tab.dataset.tab)));

// Let the arrow keys move focus and selection through the tab bar.
$('tabs').addEventListener('keydown', event => {
  const move = {ArrowRight: 1, ArrowLeft: -1}[event.key];
  if (!move) return;
  const next = tabs[(tabs.indexOf(document.activeElement) + move + tabs.length) % tabs.length];
  next.focus();
  openTab(next.dataset.tab);
});

// Restore the tab named in the address when the page reloads.
openTab(tabs.some(tab => '#' + tab.dataset.tab === location.hash) ? location.hash.slice(1) : 'patient');

// Return to the top of the read-only report and keep Study results selected.
$('reset-study-view').addEventListener('click', () => {
  document.querySelector('[data-tab="results"]').focus({preventScroll: true});
  window.scrollTo(0, 0);
});

