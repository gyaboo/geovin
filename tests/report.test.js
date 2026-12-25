const test = require('node:test'), assert = require('node:assert/strict');
const R = require('../js/pages/report.js'), P = require('../js/petro.js');
const near = (a, b, t = 1e-9) => assert.ok(Math.abs(a - b) <= t, `${a} is not ${b}`);

test('1:500 is 2 mm of paper per metre, feet use their real length', () => {
  near(R.mmPerUnit('m', 500), 2); near(R.mmPerUnit('ft', 500), .6096); near(R.mmPerUnit('m', 200), 5); near(R.mmPerUnit('ft', 1000), .3048);
});

function whole(top, base, unit, scale, body) {
  const s = R.pageSlices(top, base, unit, scale, body);
  assert.equal(s[0].a, top); assert.equal(s[s.length - 1].b, base);
  s.forEach((p, i) => { assert.ok(p.b > p.a); assert.ok(p.mm <= body + 1e-6); near(p.mm, (p.b - p.a) * R.mmPerUnit(unit, scale)); if (i) assert.equal(p.a, s[i - 1].b); });
  near(s.reduce((t, p) => t + p.b - p.a, 0), base - top, 1e-6);
  return s;
}

test('pages neither lose nor repeat depth, metres and feet', () => {
  // 240 mm at 1:500 holds 120 m, or 393.7 ft
  const m = whole(1000, 1300, 'm', 500, 240); assert.deepEqual(m.map(p => [p.a, p.b]), [[1000, 1120], [1120, 1240], [1240, 1300]]);
  const f = whole(4000.5, 6000, 'ft', 500, 240); assert.equal(f.length, 6); assert.equal(f[0].b, 4380); // round depth at or above 4000.5 + 393.7
  whole(2613.37, 2614.01, 'm', 200, 240); whole(0.3, 12345.7, 'ft', 200, 231.5); whole(100, 100.001, 'm', 1000, 10);
  assert.equal(whole(1000, 1120, 'm', 500, 240).length, 1);
  assert.deepEqual(R.pageSlices(5, 5, 'm', 500, 240), []);
});

test('fit one page gives one slice at a whole-number scale', () => {
  const n = R.fitScale(1000, 1300, 'm', 240); assert.equal(n, 1250); assert.equal(R.pageSlices(1000, 1300, 'm', n, 240).length, 1);
  const k = R.fitScale(4000, 6000, 'ft', 233); assert.equal(R.pageSlices(4000, 6000, 'ft', k, 233).length, 1);
});

test('tracks fill the page width', () => {
  const o = R.trackWidths([{ type: 'depth' }, { type: 'curves', w: 1, curves: [] }, { type: 'mystery', w: 3 }, { type: 'pay' }], 732);
  near(o[3].x + o[3].w, 732); near(o[2].w, 3 * o[1].w);
});

test('only settings that change the numbers are listed, and zone overrides are found', () => {
  const p = Object.assign(P.defaults({}), { porM: 'nd' }), keys = q => R.settings(q, P).map(r => r[0]);
  assert.ok(!keys(p).includes('rsh') && !keys(p).includes('dtMa') && keys(p).includes('n'));
  assert.ok(keys({ ...p, swM: 'simandoux' }).includes('rsh') && !keys({ ...p, swM: 'simandoux' }).includes('n'));
  assert.ok(keys({ ...p, porM: 'wyllie' }).includes('dtF') && !keys({ ...p, porM: 'wyllie' }).includes('rhoMa'));
  const d = R.zoneDifferences(p, [{ name: 'A', p: { ...p } }, { name: 'B', p: { ...p, rw: .05, swM: 'indonesia' } }], P);
  assert.deepEqual(d.map(x => [x.zone, x.key, x.well, x.value]), [['B', 'swM', 'Archie', 'Indonesia'], ['B', 'rw', .1, .05], ['B', 'rsh', 'not used', 5]]);
  assert.deepEqual(R.zoneDifferences(p, [], P), []);
});

test('the source of Rw is told honestly', () => {
  const w = { p: { rw: .1423 }, unit: 'ft', water: { top: 4600, base: 4690, n: 181 } };
  assert.match(R.rwSource({ ...w, rwFrom: 'guess' }), /first guess.*not a measurement/);
  assert.match(R.rwSource({ ...w, rwFrom: 'typed' }), /by hand/);
  assert.match(R.rwSource({ ...w, rwFrom: 'copied' }), /another well/);
  assert.match(R.rwSource({ ...w, rwFrom: 'sample' }), /water sample/);
  assert.match(R.rwSource({ ...w, rwFrom: 'zone' }, .14231), /4600 to 4690 ft \(181 samples\)/);
  assert.match(R.rwSource({ ...w, rwFrom: 'zone' }, .2), /gives 0\.2 ohm\.m, which is not the same/);
});

test('result sentence and worked example depth', () => {
  const fm = { dep: String, pct: v => Math.round(v * 100) + '%' };
  assert.equal(R.resultText('X', { pay: 3, phi: .2, sw: .25 }, 'm', 1, 9, fm), 'Well X has 3 m of net pay between 1 and 9 m, with average effective porosity 20% and water saturation 25% in the pay.');
  assert.match(R.resultText('X', { pay: 0, net: 2 }, 'm', 1, 9, fm), /no net pay/);
  const d = [0, 1, 2, 3, 4, 5, 6], pay = [0, 1, 0, 1, 1, 1, 0], list = [{ top: .5, base: 1.5, pay: 1 }, { top: 2.5, base: 5.5, pay: 3 }];
  assert.equal(R.exampleIndex(list, d, pay, 0, 6), 4);
  assert.equal(R.exampleIndex(list, d, pay, 0, 2), 1);   // the thick one is outside the interval
  assert.equal(R.exampleIndex([], d, pay, 0, 6), 3);     // no pay: middle
  assert.equal(R.exampleIndex([], [7], [0], 7, 7), 0);
  assert.equal(R.exampleIndex([], d, pay, 10, 20), -1);
});
