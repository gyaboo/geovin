const test = require('node:test'), assert = require('node:assert/strict'), fs = require('fs');
const S = require('../js/pages/shift.js'), Q = require('../js/pages/qc.js'), L = require('../js/las.js'), P = require('../js/petro.js');
const near = (a, b, t = 1e-9) => assert.ok(Math.abs(a - b) <= t, `${a} is not ${b}`);
const f = (...a) => Float64Array.from(a);

test('a shift moves values down, and empties where nothing was logged', () => {
  const d = f(0, 1, 2, 3, 4), v = f(10, 20, 30, 40, 50);
  assert.deepEqual([...S.shiftData(d, v, { s: 1 })], [NaN, 10, 20, 30, 40]);
  assert.deepEqual([...S.shiftData(d, v, { s: -.5 })], [15, 25, 35, 45, NaN]);
  assert.deepEqual([...S.shiftData(d, f(10, NaN, 30, 40, 50), { s: 1 })], [NaN, 10, NaN, 30, 40]);
  assert.deepEqual([...S.shiftData(f(5), f(1), { s: 0 })], [1]);
  assert.deepEqual([...S.shiftData(f(0, 1, 2, 50, 51), v, { s: .5 })], [NaN, 15, 25, NaN, 45]); // not across a hole
});

test('tie pairs stretch between and hold outside, and must not cross', () => {
  const m = { ties: [[10, 12], [20, 26]] };
  near(S.moved(m, 5), 7); near(S.moved(m, 10), 12); near(S.moved(m, 15), 19); near(S.moved(m, 30), 36);
  for (const z of [0, 11, 17.3, 40]) near(S.source(m, S.moved(m, z)), z);
  assert.deepEqual(S.addTie([[20, 26]], 10, 12), m.ties);
  assert.equal(S.addTie(m.ties, 15, 27), null); assert.equal(S.addTie(m.ties, 15, 11), null); assert.equal(S.addTie(m.ties, 10, 13), null); assert.equal(S.addTie([], NaN, 1), null);
});

function well() {
  const depth = Float64Array.from({ length: 200 }, (_, i) => i * .5), v = depth.map(z => Math.sin(z / 3) + Math.sin(z / 7.3));
  return { unit: 'm', depth, curves: [{ name: 'A', data: v, raw: v }], core: [{ d: 10, por: .1 }, { d: 20, por: .2 }], ext: {} };
}

test('prepare: nothing set keeps raw, twice gives the same, removing restores', () => {
  const w = well(), c = w.curves[0]; S.prepare(w); assert.equal(c.data, c.raw); assert.deepEqual(w.core[0], { d: 10, por: .1 });
  w.ext.shift = { curves: { A: { s: 2 } }, core: { s: 1.5 } };
  S.prepare(w); const once = [...c.data]; S.prepare(w); assert.deepEqual([...c.data], once); assert.deepEqual(w.core.map(r => r.d), [11.5, 21.5]); near(once[10], c.raw[6]);
  w.core.forEach(r => r.d += 1); S.prepare(w); assert.deepEqual(w.core.map(r => r.d), [12.5, 22.5]); // "Move all plugs by" still counts
  w.ext.shift = null; S.prepare(w); assert.equal(c.data, c.raw); assert.deepEqual(w.core.map(r => r.d), [11, 21]); assert.ok(!('ds' in w.core[0]));
});

test('it shifts what the data check left, and both come off cleanly', () => {
  const w = well(), c = w.curves[0]; w.roles = {};
  w.ext = { qc: { fixes: [{ curve: 'A', type: 'smooth', n: 5, on: true }] }, shift: { curves: { A: { s: 1 } } } };
  const run = () => { Q.prepare(w); S.prepare(w); return [...c.data]; };
  const sm = Q.smooth(c.raw, 5); near(run()[20], sm[18]); near(run()[20], sm[18]);
  w.ext.qc.fixes = []; near(run()[20], c.raw[18]);
  w.ext.shift.curves = {}; run(); assert.equal(c.data, c.raw);
  w.ext.qc.fixes = [{ curve: 'A', type: 'smooth', n: 5, on: true }]; w.ext.shift.curves = { A: { s: 1 } }; run(); w.ext.shift.curves = {}; near(run()[20], sm[20]);
});

test('suggest recovers a known shift, with plugs too', () => {
  const w = well(), v = w.curves[0].raw, late = S.shiftData(w.depth, v, { s: 2.5 }), o = { from: 20, to: 70, max: 5 };
  const r = S.suggest(w.depth, v, late, o); near(r.lag, -2.5); near(r.r, 1, 1e-9);
  const pts = [22, 27, 31, 36, 40, 47, 52, 60].map(d => ({ d, v: S.sample(w.depth, v, d + 1.5) }));
  near(S.suggestPoints(w.depth, v, pts, o).lag, 1.5);
  assert.equal(S.suggest(w.depth, v, new Float64Array(200).fill(NaN), o), null);
  assert.equal(S.suggest(w.depth, v, late, { from: 500, to: 600, max: 5 }), null);
});

const FILE = (process.env.OPENHOLE_CLASS || 'none') + '/01_LAS/121-1.las';
test('121-1: a real curve moved by 3 ft is found again, and pay comes back when the move is removed', { skip: !fs.existsSync(FILE) }, () => {
  const w = L.toWell(fs.readFileSync(FILE, 'utf8'), '121-1.las'); w.ext = {}; w.curves.forEach(c => c.raw = c.data); const h = P.thickness(w.depth);
  const curve = n => w.curves.find(c => c.name === n), get = () => { const c = { depth: w.depth }; for (const r in w.roles) if (w.roles[r]) c[r] = curve(w.roles[r]).data; return c; };
  const p = Object.assign(P.setRock(P.defaults(get()), 'limestone'), { grMin: 15, grMax: 75, rw: .1423 });
  const run = () => { S.prepare(w); return P.summary(w.depth, h, P.compute(get(), () => p), -Infinity, Infinity); };
  const rhob = curve('RHOB').raw, late = S.shiftData(w.depth, rhob, { s: 3 }), o = { from: 3900, to: 5000, max: 10 };
  near(S.suggest(w.depth, rhob, late, o).lag, -3); // against itself
  for (const ref of ['NPHI', 'GR']) { // against another log: the same answer, 3 ft apart
    const a = S.suggest(w.depth, curve(ref).raw, rhob, o), b = S.suggest(w.depth, curve(ref).raw, late, o);
    near(a.lag, 0); near(b.lag, -3);
  }
  w.ext.shift = { curves: { RHOB: { s: 3 }, NPHI: { s: 3 } } }; assert.notEqual(run().pay, 306.5);
  w.ext.shift = { curves: {} }; const s = run(); near(s.net, 723.25); near(s.pay, 306.5); w.curves.forEach(c => assert.equal(c.data, c.raw));
});
