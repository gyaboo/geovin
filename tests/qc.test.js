const test = require('node:test'), assert = require('node:assert/strict'), fs = require('fs');
const Q = require('../js/pages/qc.js'), L = require('../js/las.js'), P = require('../js/petro.js');
const near = (a, b, t = 1e-9) => assert.ok(Math.abs(a - b) <= t, `${a} is not ${b}`);
const f = (...a) => Float64Array.from(a);
const smoothGr = n => Float64Array.from({ length: n }, (_, i) => 60 + 20 * Math.sin(i / 15) + (i % 3));

test('spikes: one or two samples are found, a bed edge is not', () => {
  const d = smoothGr(100); d[30] += 150; d[60] -= 100; d[61] -= 100;
  assert.deepEqual(Q.spikes(d, Q.RULES.GR), [30, 60, 61]);
  assert.deepEqual(Q.spikes(Float64Array.from({ length: 60 }, (_, i) => i < 30 ? 20 : 120), Q.RULES.GR), []);
  assert.deepEqual(Q.spikes(Float64Array.from({ length: 60 }, (_, i) => i < 30 || i > 34 ? 20 : 120), Q.RULES.GR), []); // a 5 sample bed
  assert.deepEqual(Q.spikes(f(NaN, NaN), Q.RULES.GR), []); assert.deepEqual(Q.spikes(f(5), Q.RULES.GR), []);
});

test('removing a spike draws a line between its neighbours, on a log scale for resistivity', () => {
  const d = f(10, 10, 10, 10, 1000, 10, 10, 10, 10);
  near(Q.despike(d, Q.RULES.RT)[4], 10); near(d[4], 1000);
});

test('fillGaps fills short inside gaps only', () => {
  const d = f(NaN, 1, NaN, NaN, 4, NaN, NaN, NaN, 8, NaN);
  assert.deepEqual([...Q.fillGaps(d, 2)], [NaN, 1, 2, 3, 4, NaN, NaN, NaN, 8, NaN]);
  near(Q.fillGaps(f(1, NaN, 100), 1, true)[1], 10);
});

test('smooth is a centred running mean that leaves holes', () => {
  assert.deepEqual([...Q.smooth(f(0, 3, 6, NaN, 9), 3)], [1.5, 3, 4.5, NaN, 9]);
  assert.deepEqual([...Q.smooth(f(1, 5), 1)], [1, 5]);
});

test('analyse: gaps, stuck values and limits, in feet and metres', () => {
  const n = 60, depth = Float64Array.from({ length: n }, (_, i) => i * .5), h = P.thickness(depth);
  const d = Float64Array.from({ length: n }, (_, i) => 2.3 + .001 * i); d[5] = d[6] = NaN; for (let i = 20; i < 45; i++) d[i] = 2.4; d[50] = 3.5;
  const ft = Q.analyse(depth, h, d, 'RHOB', 'ft'), m = Q.analyse(depth, h, d, 'RHOB', 'm');
  near(ft.longest, 1); near(ft.present, 58 / 60); assert.equal(ft.flats.length, 1); near(ft.flats[0].thk, 12.5); assert.equal(m.flats.length, 1);
  assert.deepEqual(ft.out, [{ i0: 50, i1: 50 }]); assert.deepEqual(ft.spikes, [50]);
  const e = Q.analyse(depth, h, new Float64Array(n).fill(NaN), 'GR', 'ft'); assert.equal(e.count, 0);
  assert.equal(Q.analyse(f(1), f(1), f(50), 'GR', 'ft').gaps.length, 0);
});

test('unit problems', () => {
  assert.match(Q.unitProblem('NPHI', f(18, 20, 22)), /percent/);
  assert.match(Q.unitProblem('DRHO', f(.5, .51, .49)), /offset/);
  assert.equal(Q.unitProblem('DRHO', f(0, .01, -.01)), null);
  assert.equal(Q.unitProblem('RHOB', f()), null);
});

function fake() {
  const depth = Float64Array.from({ length: 80 }, (_, i) => 100 + i * .5), gr = smoothGr(80); gr[40] = 250;
  return { unit: 'ft', step: .5, depth, h: P.thickness(depth), curves: [{ name: 'GR', data: gr, raw: gr }], roles: { GR: 'GR' }, p: { porM: 'nd' }, ext: {} };
}

test('prepare: nothing set keeps raw, a fix is applied once and can be switched off', () => {
  const w = fake(), c = w.curves[0]; Q.prepare(w); assert.equal(c.data, c.raw);
  w.ext.qc = { fixes: [{ curve: 'GR', type: 'spikes', on: true }] };
  Q.prepare(w); const once = [...c.data]; assert.ok(once[40] < 100); Q.prepare(w); assert.deepEqual([...c.data], once); assert.equal(c.raw[40], 250);
  w.ext.qc.fixes[0].on = false; Q.prepare(w); assert.equal(c.data, c.raw);
});

test('findings: pay overlap ranks first', () => {
  const w = fake(), n = w.depth.length; w.curves.push({ name: 'CALI', data: new Float64Array(n).fill(8) }); w.roles.CALI = 'CALI';
  w.calc = { PAY: Float64Array.from({ length: n }, (_, i) => i >= 38 && i <= 42 ? 1 : 0), BAD: new Float64Array(n) };
  const r = Q.findings(w).list; assert.equal(r[0].kind, 'spikes'); near(r[0].pay, .5); assert.equal(r[0].level, 1); assert.equal(r[1].kind, 'flat'); assert.equal(r[1].level, 3);
  w.calc.BAD[41] = 1; assert.ok(Q.findings(w).list.some(o => o.kind === 'badhole'));
});

const FILE = (process.env.OPENHOLE_CLASS || 'none') + '/01_LAS/121-1.las';
test('121-1: the DRHO offset is reported and pay is unchanged once fixes are removed', { skip: !fs.existsSync(FILE) }, () => {
  const w = L.toWell(fs.readFileSync(FILE, 'utf8'), '121-1.las');
  w.ext = {}; w.curves.forEach(c => c.raw = c.data); w.h = P.thickness(w.depth); w.step = .5;
  const get = () => { const c = { depth: w.depth }; for (const r in w.roles) if (w.roles[r]) c[r] = w.curves.find(k => k.name === w.roles[r]).data; return c; };
  w.p = Object.assign(P.setRock(P.defaults(get()), 'limestone'), { grMin: 15, grMax: 75, rw: .1423 });
  const run = () => { Q.prepare(w); w.calc = P.compute(get(), () => w.p); return P.summary(w.depth, w.h, w.calc, -Infinity, Infinity); };
  let s = run(); near(s.net, 723.25); near(s.pay, 306.5);
  assert.ok(Q.findings(w).list.some(o => o.curve === 'DRHO' && o.kind === 'units'));
  w.ext.qc = { fixes: w.curves.map(c => ({ curve: c.name, type: 'smooth', n: 11, on: true })) }; s = run(); assert.notEqual(s.pay, 306.5);
  w.ext.qc.fixes = []; s = run(); near(s.net, 723.25); near(s.pay, 306.5);
  w.curves.forEach(c => assert.equal(c.data, c.raw));
});
