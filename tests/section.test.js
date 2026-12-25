const test = require('node:test'), assert = require('node:assert/strict');
const C = require('../js/pages/section.js'), G = require('../js/segy.js');

const ricker = (t, f = 25) => { const a = (Math.PI * f * t / 1000) ** 2; return (1 - 2 * a) * Math.exp(-a); };
const DT = 4, NS = 101;
/* a volume with one event at time(a, b) ms */
function volume(nIl, nXl, time, amp = 1) {
  const data = new Float32Array(nIl * nXl * NS);
  for (let a = 0; a < nIl; a++) for (let b = 0; b < nXl; b++) for (let k = 0; k < NS; k++) data[(a * nXl + b) * NS + k] = amp * ricker(k * DT - time(a, b));
  return { data, vol: G.memory({ name: 'x', ns: NS, dt: DT, nIl, nXl, il0: 100, xl0: 200, ilStep: 2, xlStep: 1, G: { c: [1000, 2000], ui: [0, 25], ux: [12.5, 0] }, data }) };
}
const O = { half: 6, jump: 2.5, minCorr: 0.7, minSeed: 0.5 };
const getter = d => i => d.subarray(i * NS, (i + 1) * NS);

test('snap finds peak, trough and zero crossings between samples', () => {
  const tr = new Float32Array(NS).map((_, k) => ricker(k * DT - 201.3));
  const p = C.snap(tr, 49, 4, 'peak'); assert.equal(p.kind, 'peak'); assert.ok(Math.abs(p.s * DT - 201.3) < 0.3, String(p.s * DT));
  const tro = C.snap(tr, 49, 6, 'trough'); assert.equal(tro.kind, 'trough'); assert.ok(tro.s < 49); // the side lobe above
  assert.equal(C.snap(tr.map(v => -v), 50, 3, 'ext').kind, 'trough'); // reversed polarity
  assert.ok(Math.abs(C.snap(tr.map(v => -v), 50, 3, 'trough').s * DT - 201.3) < 0.3);
  const z = C.snap(tr, 47, 3, 'zup'); assert.ok(Math.abs(C.sinc(tr, z.s)) < 0.12);
  assert.equal(C.snap(tr, 5, 3, 'peak'), null);
});
test('a clipped flat top snaps to its middle, a NaN trace snaps to nothing', () => {
  assert.equal(C.snap(Int8Array.from([0, 50, 127, 127, 127, 50, 0]), 2, 3, 'peak').s, 3);
  assert.equal(C.snap(new Float32Array(9).fill(NaN), 4, 3, 'any'), null);
});
test('a dipping event is tracked along a line within 0.3 ms', () => {
  const time = (a, b) => 150 + 2.7 * b, { data } = volume(1, 40, time);
  const s0 = C.snap(getter(data)(20), time(0, 20) / DT, 3, 'peak').s, r = C.track2d(40, getter(data), 20, s0, 'peak', O);
  for (let b = 0; b < 40; b++) assert.ok(Math.abs(r.s[b] * DT - time(0, b)) < 0.3, b + ' ' + r.s[b] * DT);
  assert.deepEqual(r.stops.map(x => x.why), ['end of line', 'end of line']);
});
test('tracking stops at a NaN trace', () => {
  const { data } = volume(1, 20, () => 200); data.fill(NaN, 12 * NS, 13 * NS);
  const r = C.track2d(20, getter(data), 3, 50, 'peak', O);
  assert.ok(isNaN(r.s[12]) && !isNaN(r.s[11]) && isNaN(r.s[15])); assert.equal(r.stops[1].why, 'no data');
});
test('a throw larger than the step limit stops the track', () => {
  const { data } = volume(1, 20, (a, b) => b < 10 ? 160 : 176); // 16 ms down
  const r = C.track2d(20, getter(data), 0, 40, 'peak', O); assert.ok(!isNaN(r.s[9])); assert.ok(isNaN(r.s[10]));
});
test('a fault stick stops a track that would otherwise cross', () => {
  const { data } = volume(1, 20, (a, b) => b < 10 ? 200 : 204);
  const bl = C.blocker([{ sticks: [[[0, 9.5, 150], [0, 9.5, 260]]] }]);
  const r = C.track2d(20, getter(data), 0, 50, 'peak', O, (i, j, si, sj) => bl(0, i, si * DT, 0, j, sj * DT));
  assert.ok(!isNaN(r.s[9])); assert.ok(isNaN(r.s[10])); assert.equal(r.stops[1].why, 'fault');
});
test('3D tracking covers a dipping surface within 0.3 ms and leaves the other side of a fault', () => {
  const time = (a, b) => 150 + 1.7 * a + 2.1 * b, { data } = volume(15, 20, time);
  const picks = new Float64Array(300).fill(NaN); picks[7 * 20 + 3] = time(7, 3) / DT;
  const t = C.tracker(15, 20, getter(data), picks, 'peak', O, [{ cell: 7 * 20 + 3, s: picks[7 * 20 + 3] }]);
  while (!t.step(50));
  for (let c = 0; c < 300; c++) assert.ok(Math.abs(picks[c] * DT - time(c / 20 | 0, c % 20)) < 0.3, c + ' ' + picks[c] * DT);
  // one stick on two inlines makes a surface across the whole volume
  const bl = C.blocker([{ sticks: [[[0, 10.5, 100], [0, 10.5, 300]], [[14, 10.5, 100], [14, 10.5, 300]]] }]);
  const p2 = new Float64Array(300).fill(NaN); p2[3] = time(0, 3) / DT;
  const t2 = C.tracker(15, 20, getter(data), p2, 'peak', O, [{ cell: 3, s: p2[3] }], (a, b, s, a2, b2, s2) => bl(a, b, s * DT, a2, b2, s2 * DT));
  while (!t2.step(1000));
  for (let c = 0; c < 300; c++) assert.equal(isNaN(p2[c]), c % 20 > 10, 'cell ' + c);
});
test('3D tracking works on the one byte cube too', async () => {
  const time = (a, b) => 160 + 1.5 * a + b, { vol } = volume(8, 9, time), cube = await vol.loadCube(40, 360);
  const get = i => cube.data.subarray(i * cube.ns, (i + 1) * cube.ns), picks = new Float64Array(72).fill(NaN);
  picks[0] = C.snap(get(0), time(0, 0) / DT - cube.s0, 3, 'peak').s;
  const t = C.tracker(8, 9, get, picks, 'peak', O, [{ cell: 0, s: picks[0] }]); while (!t.step(100));
  for (let c = 0; c < 72; c++) assert.ok(Math.abs((picks[c] + cube.s0) * DT - time(c / 9 | 0, c % 9)) < 1, c + ' ' + (picks[c] + cube.s0) * DT);
});
test('a fault cuts a line where its surface passes', () => {
  const tris = C.mesh({ sticks: [[[0, 4, 100], [0, 6, 300]], [[10, 4, 100], [10, 6, 300]]] }, 0);
  const seg = C.cut(tris, 0, 5); assert.ok(seg.length); for (const s of seg) for (const p of s) assert.ok(Math.abs(p[1] - (4 + (p[2] - 100) / 100)) < 1e-9);
  assert.equal(C.cut(tris, 0, 25).length, 0);
});
test('small gaps fill, wide ones and faulted ones do not', () => {
  const g = Float32Array.from([10, NaN, NaN, 16, NaN, NaN, NaN, NaN, 20]);
  assert.equal(C.fillGaps(g, 1, 9, 2), 2); assert.deepEqual([g[1], g[2]], [12, 14]); assert.ok(isNaN(g[5]));
  const h = Float32Array.from([10, NaN, 12]); assert.equal(C.fillGaps(h, 1, 3, 2, () => true), 0);
});
test('variance is 0 for equal traces, high where they differ, NaN for dead ones', () => {
  const flat = volume(3, 3, () => 200), out = new Float32Array(9);
  C.variance(flat.data, 3, 3, NS, 50, 3, 0, 3, out); assert.ok(out.every(v => v < 1e-6));
  const broken = volume(3, 3, (a, b) => b < 1 ? 200 : 220); C.variance(broken.data, 3, 3, NS, 50, 3, 0, 3, out); assert.ok(out[4] > 0.2);
  C.variance(new Float32Array(9 * NS), 3, 3, NS, 50, 3, 0, 3, out); assert.ok(out.every(isNaN));
});
test('RMS of a constant window is that constant', () => {
  const d = Float32Array.from([3, -3, 3, -3, 3, 0, 0, 0, 0, 0]), out = new Float32Array(2);
  C.rms(d, 5, () => 2, 2, 2, 0, 2, out); assert.equal(out[0], 6); assert.ok(isNaN(out[1]));
});
test('exports carry line numbers, coordinates and stick numbers', () => {
  const { vol } = volume(3, 4, () => 200), grid = new Float32Array(12).fill(NaN); grid[1 * 4 + 2] = 201.25;
  assert.equal(C.horizonText({ name: 'H', grid }, vol).split('\r\n')[2], '102 202 1025.00 2025.00 201.25');
  const f = C.faultText({ name: 'F', sticks: [[[0, 0, 100], [0, 1, 200]], [[2, 0, 100]]] }, vol).trim().split('\r\n');
  assert.equal(f[2], '1000.00 2000.00 100.00 1'); assert.equal(f[3], '1012.50 2000.00 200.00 1'); assert.equal(f[4], '1000.00 2050.00 100.00 2');
});
test('coverage counts live traces; time at a well falls back to the nearest pick', () => {
  const g = Float32Array.from([1, 2, NaN, NaN]); assert.deepEqual(C.coverage(g, i => i !== 3), { picked: 2, of: 3, share: 2 / 3 });
  assert.equal(C.timeAt(Float32Array.from([10, 20, 30, 40]), 2, 2, 0.5, 0.5), 25);
  assert.equal(C.timeAt(g, 2, 2, 0.2, 0.8), 2); assert.ok(isNaN(C.timeAt(g, 2, 2, 5, 0)));
});

test('a stored synthetic follows the polarity of the project', () => {
  const q = { t0: 100, dt: 2, v: [0, 3, -1], pol: 1 };
  assert.deepStrictEqual(C.synthTrace(q, 1).v, [0, 3, -1]);
  assert.deepStrictEqual(C.synthTrace(q, -1).v, [-0, -3, 1]);
  assert.deepStrictEqual(C.synthTrace(q, -1).t, [100, 102, 104]);
});
