const test = require('node:test'), assert = require('node:assert/strict');
const M = require('../js/model3d.js');
const near = (a, b, t = 1e-6) => assert.ok(Math.abs(a - b) <= t, `${a} is not ${b}`);

/* A well with constant properties between two depths. step in the well unit. */
function well(name, x, y, opt = {}) {
  const o = Object.assign({ unit: 'm', kb: 0, top: 1000, base: 1010, step: .5, phi: .2, sw: .3, vsh: .1, res: 1, zones: null }, opt);
  const n = Math.round((o.base - o.top) / o.step), depth = Float64Array.from({ length: n }, (_, i) => o.top + (i + .5) * o.step);
  const fill = v => Float64Array.from(depth, (d, i) => typeof v === 'function' ? v(d, i) : v);
  return { name, x, y, unit: o.unit, kb: o.kb, depth, h: fill(o.step), zones: o.zones || [{ name: 'RES', top: o.top, base: o.base }], calc: { PHIE: fill(o.phi), SW: fill(o.sw), VSH: fill(o.vsh), RES: fill(o.res), PAY: fill(o.res) } };
}
const four = (opt = {}) => [well('A', 0, 0, opt), well('B', 1000, 0, opt), well('C', 0, 1000, opt), well('D', 1000, 1000, opt)];
const box = (wells, extra) => Object.assign({ wells, x0: 0, x1: 1000, y0: 0, y1: 1000, cell: 100, layers: 5, surface: 'smooth', fill: 'idw', power: 2, contact: NaN }, extra);

test('a box model has the volume of the box', () => {
  const G = M.build(box(four())), v = M.volumes(G, 1.25).total;
  assert.equal(G.nx * G.ny * G.nk, 500);
  near(v.bulk, 1000 * 1000 * 10, 1e-3); near(v.net, v.bulk, 1e-3);
  near(v.pore, 1e7 * .2, 1); near(v.hcpv, 1e7 * .2 * .7, 1); near(v.stoiip, 1e7 * .2 * .7 / 1.25, 1); near(v.stb, v.stoiip * 6.28981, 1e-3);
});

test('the zone total is the sum of the cells', () => {
  const w = four(); w[1] = well('B', 1000, 0, { phi: .1, sw: .6, res: d => d < 1006 ? 1 : 0 });
  const G = M.build(box(w, { contact: 1007 })), v = M.volumes(G, 1.3);
  let bulk = 0, hc = 0;
  for (let k = 0; k < G.nk; k++) for (let j = 0; j < G.ny; j++) for (let i = 0; i < G.nx; i++) { const c = M.cell(G, i, j, k, 1.3); bulk += c.bulk; hc += c.bulk * c.above * c.ntg * (c.ntg ? c.phi * (1 - c.sw) : 0) || 0; }
  near(v.total.bulk, bulk, 1e-3); near(v.total.hcpv, hc, 1);
});

test('the contact cuts cells', () => {
  const G = M.build(box(four(), { contact: 1005 })), v = M.volumes(G, 1).total;
  near(v.hcBulk, 5e6, 1); near(v.hcpv, 5e6 * .2 * .7, 1);
  assert.equal(M.cell(G, 0, 0, 0, 1).above, 1); assert.equal(M.cell(G, 0, 0, 4, 1).above, 0); near(M.cell(G, 0, 0, 2, 1).above, .5, 1e-6);
  near(M.above([0, 2, 0, 2, 10, 12, 10, 12], 100), 1); near(M.above([0, 0, 0, 0, 10, 10, 10, 10], 2.5), .25);
});

test('dipping surfaces: a plane through three or four tops stays a plane', () => {
  const plane = (x, y) => 1000 + .1 * x - .05 * y, pts = [[0, 0], [1000, 0], [0, 1000], [900, 800]].map(([x, y]) => ({ x, y, z: plane(x, y) }));
  for (const n of [3, 4]) { const s = M.surface(pts.slice(0, n), 'smooth'); for (const [x, y] of [[500, 500], [-200, 300], [1200, 1200]]) near(s(x, y), plane(x, y), 1e-6); }
  const w = pts.map((p, i) => well('W' + i, p.x, p.y, { top: p.z, base: p.z + 10 })), G = M.build(box(w, { cell: 100 }));
  near(M.volumes(G, 1).total.bulk, 1e7, 1e-2);
  near(M.corners(G, 2, 3, 0)[0], plane(200, 300), 1e-6);
});

test('the smooth surface passes through every top; inverse distance stays inside their range', () => {
  const pts = [{ x: 0, y: 0, z: 10 }, { x: 100, y: 0, z: 14 }, { x: 0, y: 100, z: 9 }, { x: 100, y: 100, z: 20 }, { x: 40, y: 70, z: 12 }];
  for (const m of ['smooth', 'idw']) { const s = M.surface(pts, m); pts.forEach(p => near(s(p.x, p.y), p.z, 1e-6)); }
  const s = M.surface(pts, 'idw'); for (let x = -500; x <= 500; x += 100) assert.ok(s(x, x) >= 9 && s(x, x) <= 20);
});

test('two wells give a surface that dips along the line between them only; one well is flat', () => {
  const s = M.surface([{ x: 0, y: 0, z: 100 }, { x: 100, y: 100, z: 120 }], 'smooth');
  near(s(50, 50), 110); near(s(0, 100), 110); near(s(100, 0), 110);
  near(M.surface([{ x: 3, y: 4, z: 55 }], 'smooth')(900, -900), 55);
  const G = M.build(box([well('A', 0, 0), well('B', 1000, 1000, { phi: .1 })]));
  assert.equal(G.used, 2); near(M.cell(G, 0, 0, 0, 1).phi, .2, 1e-6); near(M.cell(G, 9, 9, 0, 1).phi, .1, 1e-6);
  const one = M.build(box([well('A', 500, 500)], { x0: 250, x1: 750, y0: 250, y1: 750 }));
  near(M.volumes(one, 1).total.bulk, 500 * 500 * 10, 1e-3);
  assert.throws(() => M.build(box([well('A', NaN, NaN)])), /X and Y/);
});

test('weights add up to 1', () => {
  const pts = [{ x: 0, y: 0 }, { x: 500, y: 100 }, { x: 100, y: 900 }, { x: 700, y: 700 }];
  for (const o of [{ method: 'idw', power: 2 }, { method: 'kriging', range: 800, sill: 1, nugget: .2 }, { method: 'kriging', range: 50, sill: 2 }]) {
    const f = M.weighter(pts, o); for (const [x, y] of [[0, 0], [250, 250], [5000, -3000], [700, 700]]) near(f(x, y).reduce((a, b) => a + b, 0), 1, 1e-9);
  }
});

test('kriging returns the data at the wells and the mean far away', () => {
  const pts = [{ x: 0, y: 0 }, { x: 5000, y: 0 }, { x: 0, y: 5000 }], v = [.1, .2, .33], f = M.weighter(pts, { method: 'kriging', range: 1000, sill: 1, nugget: .3 });
  const est = (x, y) => f(x, y).reduce((a, w, i) => a + w * v[i], 0);
  pts.forEach((p, i) => near(est(p.x, p.y), v[i], 1e-9));
  near(est(50000, 50000), (.1 + .2 + .33) / 3, 1e-9);
  near(M.variogram(1000, { range: 1000, sill: 2, nugget: .5 }), 2); near(M.variogram(500, { range: 1000, sill: 1, nugget: 0 }), .6875);
});

test('kriging with two wells at one place falls back to the plain mean', () => {
  const f = M.weighter([{ x: 0, y: 0 }, { x: 0, y: 0 }], { method: 'kriging', range: 100, sill: 1 });
  assert.equal(f.singular, true); assert.deepEqual(f(40, 40), [.5, .5]);
});

test('kriging in a grid: data at the well cells, and never outside the range of the data', () => {
  const phi = [.05, .25, .1, .2], w = [[50, 50], [950, 150], [150, 850], [850, 950]].map(([x, y], i) => well('W' + i, x, y, { phi: phi[i] }));
  const G = M.build(box(w, { fill: 'kriging', range: 700, sill: 1, nugget: 0 }));
  G.wellsAt.forEach((a, i) => near(M.cell(G, a.i, a.j, 2, 1).phi, phi[i], 1e-6));
  for (const v of G.PHIE) assert.ok(v >= .05 - 1e-7 && v <= .25 + 1e-7);
});

test('upscaling: thickness means, Sw weighted by porosity, N/G from the flag', () => {
  // one layer of 4 samples: porosity .1 .2 .3 (net) and .05 (not net)
  const w = well('A', 500, 500, { top: 1000, base: 1002, phi: (d, i) => [.1, .2, .3, .05][i], sw: (d, i) => [.5, .4, .2, 1][i], vsh: (d, i) => [.1, .2, .3, .8][i], res: (d, i) => i < 3 ? 1 : 0 });
  const G = M.build(box([w], { layers: 1 })), c = M.cell(G, 5, 5, 0, 1);
  near(c.ntg, .75); near(c.phi, .2, 1e-6); near(c.sw, (.05 + .08 + .06) / .6, 1e-6); near(c.vsh, .35, 1e-6);
  for (const p of ['PHIE', 'SW', 'VSH', 'NTG']) { const q = M.check(G, p); near(q.upMean, q.logMean, 1e-6); near(q.log.reduce((a, b) => a + b, 0), 1); }
});

test('upscaling keeps the means over several layers', () => {
  const w = well('A', 500, 500, { phi: d => .1 + (d - 1000) * .02, sw: d => .2 + (d - 1000) * .05, res: (d, i) => i % 3 ? 1 : 0 });
  const G = M.build(box([w], { layers: 4 }));
  for (const p of ['PHIE', 'SW', 'VSH', 'NTG']) { const q = M.check(G, p); near(q.upMean, q.logMean, 1e-6); }
});

test('feet and metres mixed give the same model as metres only', () => {
  const ft = 1 / .3048, a = well('A', 0, 0), b = well('B', 1000, 1000, { unit: 'ft', kb: 10, top: 1010 * ft, base: 1020 * ft, step: .5 * ft });
  const G = M.build(box([a, b])), v = M.volumes(G, 1).total;
  near(v.bulk, 1e7, 1); near(v.pore, 2e6, 1);
  near(M.tvdssAt(b, 1010 * ft), 1000, 1e-9);
  b.calc.TVDSS = Float64Array.from(b.depth, d => d - 10 * ft); near(M.tvdssAt(b, 1010 * ft), 1010 * .3048 * ft - 10, 1e-6);
});

test('a zone missing in one well is taken from the others and said so', () => {
  const two = (n, x, y) => well(n, x, y, { base: 1020, zones: [{ name: 'RES', top: 1000, base: 1010 }, { name: 'LOW', top: 1010, base: 1020 }] });
  const w = [two('A', 0, 0), two('B', 1000, 0), well('C', 0, 1000, { base: 1010 })], G = M.build(box(w));
  assert.deepEqual(G.zones, ['RES', 'LOW']);
  assert.ok(G.notes.some(s => /LOW is not picked in C/.test(s)));
  const v = M.volumes(G, 1); near(v.zones[0].bulk, 1e7, 1); near(v.zones[1].bulk, 1e7, 1); near(v.total.bulk, 2e7, 2);
});

test('gaps between zones are not counted, and crossing zones are pushed apart', () => {
  const w = [well('A', 500, 500, { base: 1030, zones: [{ name: 'U', top: 1000, base: 1010 }, { name: 'L', top: 1015, base: 1030 }] })];
  const G = M.build(box(w)); near(M.volumes(G, 1).total.bulk, 1e6 * 25, 1);
  const show = new Uint8Array(G.n).fill(1), f = M.faces(G, show);
  let tops = 0; for (let i = 0; i < f.length; i += 2) if (f[i + 1] === 0) tops++;
  assert.equal(tops, 200, 'both zones show a top because of the gap');
});

test('a horizon gives the shape, the well tops give the depth', () => {
  const horizon = (x, y) => 990 + .02 * x, w = four();
  w.forEach(q => { q.zones = [{ name: 'RES', top: 1000, base: 1010 }]; });
  const G = M.build(box(w, { horizons: { 'top:RES': horizon } }));
  near(M.corners(G, 0, 0, 0)[0], 1000, 1e-6); near(M.corners(G, 9, 9, 0)[3], 1000, 1e-6);
  const H = M.build(box([well('A', 0, 0), well('B', 1000, 0)], { horizons: { 'top:RES': (x, y) => 990 + .01 * y } }));
  near(M.corners(H, 0, 9, 0)[2], 1010, 1e-6); // 1000 at the wells plus the 10 m the horizon drops northwards
  const N = M.build(box(four(), { horizons: { 'top:RES': () => NaN } }));
  near(M.volumes(N, 1).total.bulk, 1e7, 1); assert.ok(N.notes.some(s => /no picks/.test(s)));
});

test('a horizon on one surface carries the zones that touch it', () => {
  const two = (n, x, y) => well(n, x, y, { base: 1020, zones: [{ name: 'U', top: 1000, base: 1010 }, { name: 'L', top: 1010, base: 1020 }] });
  const w = [two('A', 0, 0), two('B', 1000, 0), two('C', 0, 1000), two('D', 1000, 1000)], bump = (x, y) => 900 + 30 * Math.sin(Math.PI * x / 1000);
  for (const key of ['top:U', 'top:L']) {
    const G = M.build(box(w, { horizons: { [key]: bump } })), v = M.volumes(G, 1);
    near(v.zones[0].bulk, 1e7, 1); near(v.zones[1].bulk, 1e7, 1);
    near(M.corners(G, 5, 0, 0)[0], 1000 + 30, 1e-6);
  }
});

test('holes in a horizon are filled from the neighbours', () => {
  const g = Float64Array.from([1, NaN, 3, NaN, NaN, NaN, 1, NaN, 3]);
  assert.equal(M.fillHoles(g, 3, 3), 5); assert.ok([...g].every(v => v >= 1 && v <= 3)); near(g[1], 2);
});

test('average time and depth of the wells', () => {
  const td = M.timeDepth([{ t: [0, 1000], z: [0, 1000] }, { t: [0, 1000], z: [0, 1200] }]);
  near(td.z(500), 550); near(td.t(550), 500, 1e-3); assert.equal(M.timeDepth([]), null);
});

test('grid size and the cell limit', () => {
  const o = { x0: 0, x1: 10000, y0: 0, y1: 10000, cell: 10, layers: 10, zones: 2 };
  assert.equal(M.size(o).ok, false); const c = M.cellFor(o); assert.ok(M.size({ ...o, cell: c }).ok);
  assert.throws(() => M.build(box(four(), { cell: 1, layers: 10 })), /limit/);
});

test('lowest pay is the deepest pay sample below sea level', () => {
  const a = well('A', 0, 0, { res: d => d < 1004 ? 1 : 0 }), b = well('B', 0, 1, { res: d => d < 1007 ? 1 : 0, kb: 3 });
  const p = M.lowestPay([a, b]); assert.equal(p.well, 'A'); near(p.z, 1004);
});

test('GRDECL read back gives the same cell volumes and properties', () => {
  const w = [[0, 0, 1000], [1000, 0, 1040], [0, 1000, 990], [1000, 1000, 1060]].map(([x, y, z], i) => well('W' + i, x, y, { top: z, base: z + 10 + i * 3, phi: .1 + i * .03 }));
  const G = M.build(box(w, { contact: 1030, cell: 200, layers: 3, x0: 576000, x1: 577000, y0: 9607000, y1: 9608000, wells: w.map(q => Object.assign(q, { x: q.x + 576000, y: q.y + 9607000 })) }));
  const R = M.readGrdecl(M.grdecl(G));
  assert.equal(R.COORD.length, 6 * (G.nx + 1) * (G.ny + 1)); assert.equal(R.ZCORN.length, 8 * G.n); assert.equal(R.PORO.length, G.n); assert.equal(R.ACTNUM.length, G.n);
  let sum = 0;
  for (let k = 0; k < G.nk; k++) for (let j = 0; j < G.ny; j++) for (let i = 0; i < G.nx; i++) { const c = M.cell(G, i, j, k, 1); near(R.volume(i, j, k), c.bulk, Math.max(.05, c.bulk * 1e-4)); sum += R.volume(i, j, k) * R.NTG[c.id] * R.PORO[c.id] * (1 - R.SWAT[c.id]); }
  near(sum / M.volumes(G, 1).total.hcpv, 1, 1e-3);
});

test('outer faces of a full box, contours and CSV', () => {
  const G = M.build(box(four(), { cell: 500, layers: 2 }));
  assert.equal(M.faces(G, new Uint8Array(G.n).fill(1)).length / 2, 2 * 4 + 4 * 4);
  const show = new Uint8Array(G.n); show[0] = 1; assert.equal(M.faces(G, show).length / 2, 6);
  const c = M.contours(Float64Array.from([0, 1, 0, 1]), 1, 1, [.25]); assert.deepEqual(c, [.25, 0, .25, 1, .25]);
  assert.equal(M.csv(G).trim().split('\r\n').length, G.n + 1);
});
