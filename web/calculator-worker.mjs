import {loadPyodide} from 'https://cdn.jsdelivr.net/pyodide/v314.0.8/full/pyodide.mjs';

async function readAsset(path) {
  const response = await fetch(new URL(path, import.meta.url));
  if (!response.ok) throw new Error('Could not load ' + path);
  return new Uint8Array(await response.arrayBuffer());
}

async function startCalculator() {
  const paths = [
    'theoph_observed_vs_predicted.csv',
    'theoph_subject_metrics.csv',
    'theoph_validation_report.json',
  ];
  const [python, source, ...datasets] = await Promise.all([
    loadPyodide(),
    readAsset('./calculator-runtime.py'),
    ...paths.map(name => readAsset('../results/' + name)),
  ]);
  await python.loadPackage(['pandas', 'matplotlib']);
  python.FS.mkdir('results');
  paths.forEach((name, index) => python.FS.writeFile('results/' + name, datasets[index]));
  python.runPython(new TextDecoder().decode(source));
  self.postMessage({type: 'ready'});
  return python.globals.get('run_calculation');
}

const calculator = startCalculator().catch(error => {
  console.error(error);
  self.postMessage({type: 'startupError'});
  return null;
});

self.onmessage = async ({data: {id, path, query}}) => {
  const calculate = await calculator;
  if (!calculate) return;
  try {
    const answer = JSON.parse(calculate(path, JSON.stringify(query)));
    self.postMessage({type: 'result', id, answer});
  } catch (error) {
    console.error(error);
    self.postMessage({type: 'calculationError', id});
  }
};
