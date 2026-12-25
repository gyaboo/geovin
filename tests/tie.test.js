'use strict';
const test = require('node:test'), assert = require('node:assert');
const T = require('../js/pages/tie.js');
const near = (a, b, e) => assert.ok(Math.abs(a - b) <= (e || 1e-9), a + ' is not ' + b);

test('two layers: R = (Z2 - Z1) / (Z2 + Z1)', () => {
  // Z1 = 2500 * 2.2 = 5500, Z2 = 3000 * 2.5 = 7500, R = 2000 / 13000
  const r = T.reflectivity(Float64Array.of(5500, 5500, 7500, 7500));
  near(r[0], 0); near(r[1], 0); near(r[2], 2000 / 13000); near(r[3], 0);
});

test('Ricker: peak 1 at time zero, troughs at sqrt(6)/(2 pi f) with value -2 e^-1.5', () => {
  const f = 25, tr = Math.sqrt(6) / (2 * Math.PI * f) * 1000, step = tr / 50, w = T.ricker(f, step), h = (w.length - 1) / 2;
  near(w[h], 1); near(w[h + 50], -2 * Math.exp(-1.5), 1e-12); near(w[h - 50], w[h + 50]);
  assert.ok(w[h + 49] > w[h + 50] && w[h + 51] > w[h + 50]);
});

test('a spike gives back the wavelet, centred on the spike', () => {
  const w = Float64Array.of(-1, 2, -1), s = T.convolve(Float64Array.of(0, 0, .5, 0), w);
  assert.deepEqual(Array.from(s), [0, 0, -.5, 1, -.5, 0]); // spike at sample 2, middle at 2 + 1
  const syn = T.synthetic({ k0: 100, step: 1, r: Float64Array.of(0, 0, .5, 0) }, w);
  near(T.sampleAt(syn, 102), 1);
});

test('phase rotation: 180 turns it over, 90 is odd about the middle, 0 leaves it', () => {
  const w = T.ricker(30, 1), h = (w.length - 1) / 2, a = T.rotate(w, 180), b = T.rotate(w, 90);
  near(a[h], -1, .002); near(T.rotate(w, 0)[h], 1); near(b[h], 0, 1e-6); near(b[h + 7], -b[h - 7], 1e-6);
  assert.ok(Math.abs(b[h + 7]) > .3);
});

test('cleaning: out of range removed, short gaps bridged, long ones left', () => {
  const c = T.clean(Float64Array.of(100, -999, 90, NaN), 1, 35, 250); assert.equal(c.rejected, 1);
  const d = Float64Array.of(0, 1, 2, 3, 20, 21), b = T.bridge(Float64Array.of(10, NaN, NaN, 16, NaN, 30), d, 5);
  assert.deepEqual(Array.from(b.data.slice(0, 4)), [10, 12, 14, 16]); assert.equal(b.filled, 2); assert.ok(isNaN(b.data[4]));
  near(T.slowFactor('us/m'), .3048); near(T.slowFactor('us/ft'), 1); near(T.rhoFactor('kg/m3'), .001);
});

test('Gardner and sonic time, feet and metres', () => {
  near(T.gardner(100), .23 * Math.pow(10000, .25)); // V = 10,000 ft/s, so 0.23 * 10 = 2.3
  near(T.gardner(100), 2.3);
  // 100 us/ft over 100 ft: one way 10 ms, two way 20 ms
  near(T.sonicTimes([0, 50, 100], [100, 100, 100], 1)[2], 20);
  near(T.sonicTimes([0, 30.48], [100, 100], 1 / .3048)[1], 20);
});

test('drift correction passes exactly through every checkshot point inside the logs', () => {
  const depth = Float64Array.from({ length: 201 }, (_, i) => 1000 + i), dt = new Float64Array(201).fill(100), son = T.sonicTimes(depth, dt, 1);
  const cs = [[0, 0], [1020, 300], [1100, 318], [1180, 331], [1500, 400]], d = T.drift(depth, son, cs);
  assert.equal(d.used.length, 3);
  near(d.twt[20], 300); near(d.twt[100], 318); near(d.twt[180], 331);
  near(d.twt[0], 300 - 4); near(d.twt[200], 331 + 4); // outside the points the correction is held: 20 ft = 4 ms of sonic
  const none = T.drift(depth, son, [[900, 200], [1400, 300]]); near(none.twt[0], 220); near(none.twt[200], 260);
});

test('resampling averages thin beds over time instead of picking one', () => {
  // samples every 0.25 ms alternating 4000 and 6000: every 1 ms bin holds two of each
  const t = Float64Array.from({ length: 81 }, (_, i) => i * .25), z = t.map((_, i) => i % 2 ? 6000 : 4000), s = T.resample(t, z, 1);
  assert.equal(s.k0, 0); assert.equal(s.v.length, 20); for (let k = 1; k < 19; k++) near(s.v[k], 5000);
  assert.equal(T.resample(Float64Array.of(3.2), Float64Array.of(1), 1).v.length, 0);
});

test('tie mapping is monotonic, hits its points and can be undone', () => {
  const map = T.tieMap([{ t: 1200, d: 6 }, { t: 1100, d: -4 }], 10);
  assert.ok(map.monotonic); near(map(1100), 1106); near(map(1200), 1216); near(map(1000), 1006); near(map(1300), 1316); near(map(1150), 1161);
  let last = -Infinity; for (let t = 1000; t < 1300; t += 1) { assert.ok(map(t) > last); last = map(t); near(map.inverse(map(t)), t, 1e-9); }
  assert.equal(T.tieMap([{ t: 1100, d: 30 }, { t: 1120, d: -10 }], 0).monotonic, false);
  // 100 ms of log over 500 ft, squeezed to 80 ms: velocity up 25%, 152.4 m in 40 ms one way = 3810 m/s
  const c = T.tieCheck([{ t: 1000, d: 0 }, { t: 1100, d: -20 }], t => (t - 1000) * 5, .3048);
  near(c[0].change, 25, 1e-9); near(c[0].v, 3810, 1e-6); assert.equal(c[0].warn, true);
});

function reflect(seed) { let s = seed; return () => (s = (s * 16807) % 2147483647) / 2147483647 - .5; }
function model(shift, sign) {
  const rnd = reflect(7), r = Float64Array.from({ length: 400 }, () => rnd() * .2), w = T.ricker(30, 1);
  const syn = T.synthetic({ k0: 800, step: 1, r }, w);
  const trace = { t0: 0, dt: 4, v: Float64Array.from({ length: 500 }, (_, i) => sign * T.sampleAt(syn, i * 4 - shift)) };
  return { syn, trace };
}
test('a known shift comes back with its sign, also with reversed polarity', () => {
  for (const [shift, sign] of [[23, 1], [-17, 1], [12, -1]]) {
    const m = model(shift, sign), b = T.bests(T.scan(m.syn, m.trace, [850, 1150], 60, 1));
    assert.equal(b.polarity, sign); assert.equal(b.best.lag, shift); assert.ok(b.best.r > .99);
  }
});
test('correlation: hand value and gaps', () => {
  near(T.corr([1, 2, 3], [2, 4, 6]), 1); near(T.corr([1, 2, 3], [3, 2, 1]), -1);
  near(T.corr([1, 2, 3, 4], [1, 3, 2, 4]), .8); assert.ok(isNaN(T.corr([1, NaN, 2], [1, 2, 3])));
});

test('statistical wavelet: zero phase, peak near the frequency of the data', () => {
  const rnd = reflect(3), w = T.ricker(30, 4), traces = [];
  for (let k = 0; k < 20; k++) traces.push(T.convolve(Float64Array.from({ length: 300 }, rnd), w));
  const s = T.statWavelet(traces, 4, 1, 100), h = (s.w.length - 1) / 2;
  near(s.w[h], 1); near(s.w[h + 9], s.w[h - 9]); assert.ok(Math.abs(s.peak - 30) <= 8, 'peak ' + s.peak);
  assert.equal(T.statWavelet([new Float64Array(50)], 4, 1, 100), null);
});

test('whole chain: two layers in feet, without and with a checkshot, Gardner, and too little data', () => {
  const depth = Float64Array.from({ length: 401 }, (_, i) => 1000 + i * .5);
  const dt = Float64Array.from(depth, z => z < 1100 ? 100 : 80), rho = Float64Array.from(depth, z => z < 1100 ? 2.2 : 2.4);
  const M = T.prepare({ depth, dt, rho, unit: 'ft', cs: null, start: 500 });
  near(M.base[0], 500); near(M.base[200], 520, .05); near(M.base[400], 536, .05);
  const L = T.layers(M, T.tieMap([], 0), 1), k = L.r.reduce((b, v, i) => Math.abs(v) > Math.abs(L.r[b]) ? i : b, 0);
  const z1 = 3048 * 2.2, z2 = 3810 * 2.4; assert.ok(Math.abs(L.k0 + k - 520) <= 1);
  near(L.z[0], z1, 1e-6); near(L.z[L.z.length - 1], z2, 1e-6);
  near(L.r.reduce((a, b) => a + b, 0), (z2 - z1) / (z2 + z1), .02);
  const G = T.prepare({ depth, dt, rho: null, unit: 'ft', cs: [[1000, 600], [1200, 640]], start: 0 });
  near(G.base[0], 600); near(G.base[400], 640); near(G.rho[0], 2.3);
  assert.equal(T.prepare({ depth, dt: new Float64Array(401).fill(NaN), rho, unit: 'ft', cs: null, start: 0 }), null);
});

test('any rotation is a mix of the wavelet and its 90 degree turn (the phase scan relies on it)', () => {
  const w = T.ricker(20, 1), q = T.rotate(w, 90), c = Math.cos(.7), s = Math.sin(.7);
  T.rotate(w, .7 * 180 / Math.PI).forEach((v, i) => near(v, c * w[i] + s * q[i], 1e-9));
});
