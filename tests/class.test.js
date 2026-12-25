// Compares the engine with LithoQuant 2.2.0 on well 121-1, using the numbers printed in the HAGI x LithoQuant training guide.
// The training files are not ours to share, so point OPENHOLE_CLASS at your own copy. Without it these tests are skipped.
const test = require('node:test'), assert = require('node:assert/strict'), fs = require('fs'), path = require('path');
const L = require('../js/las.js'), P = require('../js/petro.js'), dir = process.env.OPENHOLE_CLASS;
test('same answers as the class guide', { skip: !dir }, () => {
  const w = L.toWell(fs.readFileSync(path.join(dir, '01_LAS/121-1.las'), 'latin1')), c = { depth: w.depth }, h = P.thickness(w.depth);
  for (const r of Object.keys(w.roles)) if (w.roles[r]) c[r] = w.curves.find(k => k.name === w.roles[r]).data;
  const p = P.setRock(Object.assign(P.defaults(c), { grMin: 15, grMax: 75 }), 'limestone');
  assert.equal(P.shalePorosity(p).toFixed(4), '0.1573');
  p.rw = +P.snapRw(w.depth, P.compute(c, () => p), 4600, 4690).rw.toFixed(4); assert.equal(p.rw, .1423);
  const o = P.compute(c, () => p), s = P.summary(w.depth, h, o, 0, 1e9);
  assert.deepEqual([s.net, s.pay, +s.netPhi.toFixed(3), +s.phi.toFixed(3), +s.sw.toFixed(3)], [723.25, 306.5, .147, .177, .142]);
  const core = L.readCore(fs.readFileSync(path.join(dir, '02_Data_Core_CSV/CORE_121-1_RCAL_synthetic.csv'), 'utf8'), 'ft'), q = P.compare(core.map(r => r.por), core.map(r => P.sampleAt(w.depth, o.PHIT, r.d)));
  assert.deepEqual([q.n, q.r2.toFixed(2), (100 * q.bias).toFixed(2), (100 * q.rmse).toFixed(2)], [108, '0.82', '-0.57', '1.83']);
  assert.deepEqual(P.flowUnits(core, 5).groups.map(g => +g.fzi.toFixed(3)), [.144, .345, .736, 1.555, 3.48]);
});
