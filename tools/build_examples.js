// Packs examples/*.las into examples/examples.js, so the page also works when opened straight from disk.
const fs = require('fs'), path = require('path'), dir = path.join(__dirname, '..', 'examples');
const out = fs.readdirSync(dir).filter(f => f.endsWith('.las')).sort().reverse().map(f => ({ file: f, text: fs.readFileSync(path.join(dir, f), 'utf8'), zones: [] }));
fs.writeFileSync(path.join(dir, 'examples.js'), 'window.OPENHOLE_EXAMPLES = ' + JSON.stringify(out) + ';\n');
console.log(out.map(o => o.file + ' ' + (o.text.length / 1024 | 0) + ' KB').join('\n'));
