// Execute the shipped calculator with a minimal input/output adapter.
const fs = require('node:fs');
const html = fs.readFileSync(__dirname + '/index.html','utf8');
const body = html.slice(html.indexOf('const n=id'), html.indexOf('function exportPDF'));
const run = new Function('document','route','result','detail','comparison','log','chart',
  body + '\ncalc(); return [result.textContent, log.innerHTML];');
const cases = JSON.parse(fs.readFileSync(0,'utf8'));
const answers = cases.map(({fields, stages}) => {
  const doc = {
    getElementById(id) { return {value: fields[id], replaceChildren() {}}; },
    querySelectorAll() { return []; }
  };
  const rows = stages.map(values => ({
    cells: [{textContent: 'Stage'}],
    querySelectorAll() { return values.map(value => ({value})); }
  }));
  const [screen, log] = run(doc,{rows},{},{},{},{},{});
  const match = log.match(/Final mass = .*? = ([0-9.]+) g/);
  if (!match) throw Error(screen);
  return [parseFloat(screen), Number(match[1])];
});
console.log(JSON.stringify(answers));
