'use strict';
const test = require('node:test'), assert = require('node:assert');
const M = require('../js/pages/map.js');
const near = (a, b, tol) => assert.ok(Math.abs(a - b) <= tol, a + ' is not within ' + tol + ' of ' + b);
const grid = (ni, nj, f) => { const g = new Float32Array(ni * nj); for (let i = 0; i < ni; i++) for (let j = 0; j < nj; j++) g[i * nj + j] = f(i, j); return g; };

test('distance to the nearest pick uses the cell size', () => {
  const m = new Uint8Array(9); m[0] = 1;
  const d = M.distance(m, 3, 3, 10, 5);
  near(d[1], 5, 1e-9); near(d[3], 10, 1e-9); near(d[8], Math.hypot(20, 10), 1e-9);
});

test('a plane with holes comes back as the same plane', () => {
  const plane = (i, j) => 1000 + 0.8 * i + 0.3 * j;
  const g = grid(60, 90, (i, j) => (i % 7 === 0 || j % 11 === 0) && !(i > 20 && i < 40 && j > 30 && j < 60) ? plane(i, j) : NaN);
  const f = M.fill(g, 60, 90, { da: 25, db: 12.5, maxDist: 5000 });
  let worst = 0; for (let i = 0; i < 60; i++) for (let j = 0; j < 90; j++) worst = Math.max(worst, Math.abs(f[i * 90 + j] - plane(i, j)));
  assert.ok(worst < 0.25, 'worst ' + worst);
  assert.strictEqual(f.filled[0], 0); assert.strictEqual(f.filled[1 * 90 + 1], 1);
  assert.strictEqual(f[7 * 90 + 5], g[7 * 90 + 5]); // picks are kept
});

test('nothing is filled further than the distance from a pick', () => {
  const g = new Float32Array(21 * 21).fill(NaN); g[10 * 21 + 10] = 500;
  const f = M.fill(g, 21, 21, { da: 10, db: 10, maxDist: 30 });
  near(f[10 * 21 + 13], 500, 1e-3); assert.ok(isNaN(f[10 * 21 + 14])); assert.ok(isNaN(f[0]));
  assert.ok(Array.from(M.fill(new Float32Array(4).fill(NaN), 2, 2, {})).every(isNaN));
  near(M.fill(Float32Array.of(7), 1, 1, {})[0], 7, 0);
});

test('a fault trace breaks the grid', () => {
  const g = grid(30, 40, (i, j) => j < 8 ? 100 : j > 31 ? 200 : NaN);
  const f = M.fill(g, 30, 40, { da: 10, db: 10, maxDist: 1000, barriers: [[[-2, 19.5], [31, 19.5]]] });
  near(f[15 * 40 + 19], 100, 0.2); near(f[15 * 40 + 20], 200, 0.2);
  const s = M.fill(g, 30, 40, { da: 10, db: 10, maxDist: 1000 });
  assert.ok(s[15 * 40 + 19] > 120 && s[15 * 40 + 19] < 180); // without the fault the two sides join
});

test('smoothing leaves an even slope alone and lowers a spike', () => {
  const g = grid(20, 20, (i, j) => 2 * i + j); const f = M.fill(g, 20, 20, { da: 10, db: 10, smooth: 40 });
  near(f[10 * 20 + 10], 30, 1e-4);
  const s = new Float32Array(400).fill(0); s[210] = 100;
  assert.ok(M.fill(s, 20, 20, { da: 10, db: 10, smooth: 30 })[210] < 30);
});

test('velocity fits: constant velocity, linear increase, polynomial', () => {
  const c = [200, 500, 900, 1300].map(t => [t, 2000 * t / 2000]); // 2000 m/s
  let m = M.fitV0k(c); near(m.v0, 2000, 1); near(m.k, 0, 0.002); near(m.z(1000), 1000, 0.1);
  near(M.fitPoly(c).z(1000), 1000, 1e-6);
  // V0 = 1800, k = 0.5 per s: z(1000 ms, one way 0.5 s) = 1800 * (e^0.25 - 1) / 0.5 = 1022.49 m
  const l = [300, 700, 1100, 1500].map(t => [t, 1800 * (Math.exp(0.5 * t / 2000) - 1) / 0.5]);
  m = M.fitV0k(l); near(m.v0, 1800, 0.5); near(m.k, 0.5, 0.001); near(m.z(1000), 1022.49, 0.05);
  assert.strictEqual(M.fitV0k([[1000, 1000]]), null);
});

test('depth conversion keeps NaN, and the tied velocity map honours the tops', () => {
  const t = Float32Array.of(1000, NaN, 1200, 1000);
  const z = M.convert(t, 2, 2, { z: ms => ms }, null); near(z[0], 1000, 1e-6); assert.ok(isNaN(z[1])); near(z[2], 1200, 1e-6);
  const pairs = [[500, 500], [1500, 1500]]; // 2000 m/s
  const wells = [{ name: 'A', x: 0, y: 0, a: 0, b: 0, t: 1000, top: 1010, pairs }, { name: 'B', x: 900, y: 900, a: 9, b: 9, t: 1100, top: 1150, pairs }];
  const B = M.buildModel({ method: 'tops', fn: 'v0k', wells });
  near(B.rows[0].before, -10, 0.1); near(B.rows[0].after, 0, 1e-3); near(B.rows[1].after, 0, 1e-3); assert.strictEqual(B.tied, 2);
  const tt = grid(10, 10, (i, j) => i === 0 && j === 0 ? 1000 : i === 9 && j === 9 ? 1100 : 1050), xy = (a, b) => [b * 100, a * 100];
  const d = M.convert(tt, 10, 10, B.model, xy); near(d[0], 1010, 0.01); near(d[99], 1150, 0.01);
  const F = M.buildModel({ method: 'function', fn: 'v0k', wells }); near(F.rows[0].after, -10, 0.1);
});

test('MD to depth below sea level in feet and metres', () => {
  near(M.subsea({ unit: 'ft', kb: 12.4968, calc: {} }, 3955), 3955 * 0.3048 - 12.4968, 1e-9); // 1192.99 m
  near(M.subsea({ unit: 'm', kb: 20 }, 1000), 980, 1e-9);
  assert.ok(isNaN(M.subsea({ unit: 'm', kb: null }, 1000)));
});

// a paraboloid dome: depth = 1000 + (r / 10)^2 * 1 m, cells 10 m
const dome = (n, c) => grid(n, n, (i, j) => 1000 + ((i - c) ** 2 + (j - c) ** 2) * 0.1);

test('closure of a dome beside a second high: crest, spill, area', () => {
  // two domes of the same shape, crests 60 cells apart; the second is 10 m shallower
  const g = grid(81, 141, (i, j) => Math.min(1000 + ((i - 40) ** 2 + (j - 40) ** 2) * 0.1, 990 + ((i - 40) ** 2 + (j - 100) ** 2) * 0.1));
  const c = M.closure(g, 81, 141, { seed: [42, 37] });
  assert.deepStrictEqual(c.crest, [40, 40]);
  // on the line between them the two surfaces meet where 1000 + 0.1 x^2 = 990 + 0.1 (60 - x)^2, x = 29.17; the last cell before the second dome holds 1000 + 0.1 * 29^2 = 1084.1
  near(c.spillZ, 1084.1, 0.01); near(c.height, 84.1, 0.01); assert.strictEqual(c.edge, false);
  near(c.cells, Math.PI * 841, 40); // radius^2 = 84.1 / 0.1 cells
  assert.strictEqual(M.highest(g), 40 * 141 + 100);
});

test('a dome running into the edge of the data is reported as not proven', () => {
  const g = dome(41, 20), c = M.closure(g, 41, 41, {});
  assert.strictEqual(c.edge, true); near(c.spillZ, 1040, 1e-3); near(c.cells, Math.PI * 400, 40);
  g[20 * 41 + 25] = NaN; const d = M.closure(g, 41, 41, {}); assert.strictEqual(d.edge, true); near(d.spillZ, 1001.6, 0.01);
  assert.strictEqual(M.closure(new Float32Array(9).fill(NaN), 3, 3, {}), null);
});

test('volume of a cone above a contact', () => {
  // cone: depth = 1000 + distance (m), cells 2 m. Above 1100 m: V = pi r^2 h / 3 = 1 047 198 m3, area 31 416 m2
  const g = grid(121, 121, (i, j) => 1000 + 2 * Math.hypot(i - 60, j - 60));
  const v = M.volume({ top: g, thickness: 500, contact: 1100, cellArea: 4 });
  near(v.grv, 1047198, 2000); near(v.area, 31416, 150); near(v.column, 100, 1e-9);
  // 20 m thick shell only: cone to 100 m minus the same cone 20 m lower = pi/3 (100^3 - 80^3) = 510 941 m3
  near(M.volume({ top: g, thickness: 20, contact: 1100, cellArea: 4 }).grv, 510941, 2000);
  const base = g.map(x => x + 20); base[60 * 121 + 60] = NaN;
  assert.strictEqual(M.volume({ top: g, base, contact: 1100, cellArea: 4 }).noBase, 1);
});

test('rotated grid: cell area is the true cell size, polygons count cell centres', () => {
  const c = Math.cos(0.5), s = Math.sin(0.5), ui = [25 * c, 25 * s], ux = [-12.5 * s, 12.5 * c];
  near(Math.abs(ui[0] * ux[1] - ui[1] * ux[0]), 312.5, 1e-9);
  const m = M.polyMask(10, 10, [[1.5, 1.5], [6.5, 1.5], [6.5, 4.5], [1.5, 4.5]]); assert.strictEqual(m.reduce((a, b) => a + b, 0), 15);
  // plane falling 0.1 m per metre to the east, on the rotated grid
  const xy = (a, b) => [a * ui[0] + b * ux[0], a * ui[1] + b * ux[1]], g = grid(6, 6, (i, j) => 0.1 * xy(i, j)[0]);
  const d = M.gradient(g, 6, 6, ui, ux); near(d[0], 0.1, 1e-6); near(d[14], 0.1, 1e-6);
});

test('contours of a plane are straight and at round levels', () => {
  const g = grid(11, 11, (i, j) => 100 + 3 * i + j), l = M.contours(g, 11, 11, 10);
  assert.deepStrictEqual(l.map(x => x.level).sort((a, b) => a - b), [110, 120, 130, 140]);
  l.forEach(x => x.pts.forEach(p => near(100 + 3 * p[0] + p[1], x.level, 1e-4)));
  assert.strictEqual(l.filter(x => x.level === 120).length, 1); // one joined line
  g[60] = NaN; assert.ok(M.contours(g, 11, 11, 10).length > 0);
  assert.strictEqual(M.contours(new Float32Array(4).fill(NaN), 2, 2, 1).length, 0);
});

test('in-place volumes and units', () => {
  // 10e6 m3 x 0.5 x 0.2 x 0.7 / 1.25 = 560 000 m3 = 3.522 million stb
  const o = M.inPlace({ grv: 10e6, ntg: 0.5, phi: 0.2, sw: 0.3, bo: 1.25, fluid: 'oil' });
  near(o.sm3, 560000, 1e-6); near(o.stb, 3522294, 1);
  const g = M.inPlace({ grv: 10e6, ntg: 0.5, phi: 0.2, sw: 0.3, bg: 0.005, fluid: 'gas' });
  near(g.sm3, 140e6, 1e-3); near(g.scf / 1e9, 4.944, 0.001);
  const a = M.rockAverage([{ gross: 100, net: 50, netPhi: 0.2, pay: 20, phi: 0.2, sw: 0.3 }, { gross: 100, net: 10, netPhi: 0.1, pay: 0, phi: NaN, sw: NaN }]);
  near(a.ntg, 0.3, 1e-12); near(a.phi, 11 / 60, 1e-12); near(a.sw, 0.3, 1e-12);
});

test('a fault trace comes from where its sticks cross the horizon', () => {
  const t = M.faultTrace([[[2, 5, 900], [2, 9, 1100]], [[6, 5, 900], [6, 9, 1100]], [[9, 0, 100], [9, 1, 200]]], () => 1000);
  assert.strictEqual(t.length, 2); near(t[0][1], 7, 1e-9); near(Math.abs(t[1][0] - t[0][0]), 4, 1e-9);
});

test('XYZ and ZMAP+ text', () => {
  const g = Float32Array.of(1, 2, 3, NaN), xy = (a, b) => [1000 + b * 10, 2000 + a * 10];
  const x = M.toXYZ(g, 2, 2, xy, a => 100 + a, b => 200 + b, 't').trim().split('\n');
  assert.strictEqual(x.length, 5); assert.strictEqual(x[2], '1000.00 2000.00 1.000 100 200');
  const n = M.northUp(g, 2, 2, xy, (X, Y) => [(Y - 2000) / 10, (X - 1000) / 10], 10);
  assert.deepStrictEqual([n.nx, n.ny, n.xmin, n.xmax, n.ymin, n.ymax], [2, 2, 1000, 1010, 2000, 2010]);
  assert.strictEqual(n.data[0], 3); assert.ok(isNaN(n.data[1])); assert.strictEqual(n.data[2], 1);
  const z = M.toZmap(n, 'test').trim().split('\n');
  assert.strictEqual(z[1], '@GRID FILE, GRID, 5');
  assert.deepStrictEqual(z[3].split(',').map(Number), [2, 2, 1000, 1010, 2000, 2010]);
  assert.strictEqual(z[5], '@');
  assert.deepStrictEqual(z[6].trim().split(/\s+/).map(Number), [3, 1]); // west column, north first
  assert.deepStrictEqual(z[7].trim().split(/\s+/).map(Number), [-99999, 2]);
});
