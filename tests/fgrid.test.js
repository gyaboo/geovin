const test = require('node:test'), assert = require('node:assert/strict');
const M = require('../js/model3d.js');
const near = (a, b, t = 1e-6) => assert.ok(Math.abs(a - b) <= t, `${a} is not ${b} (within ${t})`);

/* A well with one zone, 'RES', between two depths below sea level. */
function well(name, x, y, top, thick = 20) {
  const depth = Float64Array.from({ length: thick * 2 }, (_, i) => top + (i + .5) * .5), fill = v => new Float64Array(depth.length).fill(v);
  return { name, x, y, unit: 'm', kb: 0, depth, h: fill(.5), zones: [{ name: 'RES', top, base: top + thick }], calc: { PHIE: fill(.2), SW: fill(.3), VSH: fill(.1), RES: fill(1), PAY: fill(1) } };
}
const plane = (x, y) => 1000 + .05 * x - .03 * y;
const AT = [[120, 180], [330, 820], [770, 230], [880, 870], [180, 520], [830, 560]];
const wellsOn = (z, thick) => AT.map(([x, y], i) => well('W' + i, x, y, z(x, y), thick));
const box = (wells, extra) => Object.assign({ wells, x0: 0, x1: 1000, y0: 0, y1: 1000, cell: 100, layers: 4, surface: 'smooth', fill: 'idw', power: 2, contact: NaN }, extra);
const northFault = (x, extra) => Object.assign({ name: 'F1', trace: [[x, -100], [x, 1100]] }, extra);
/* A picked horizon: exact away from the traces and smeared into a ramp within 60 m of the one at x = xf. */
const smeared = (xf, jump) => (x, y) => plane(x, y) + jump * Math.max(0, Math.min(1, (x - xf + 60) / 120));

/* Every cell corner of the top surface against the truth of the side the cell centre is on. */
function corners(G, truth, tol = 1e-6) {
  for (let j = 0; j < G.ny; j++) for (let i = 0; i < G.nx; i++) {
    const c = M.corners(G, i, j, 0), cx = (i + .5) * G.dx, cy = (j + .5) * G.dy;
    for (let q = 0; q < 4; q++) near(c[q], truth((i + (q & 1)) * G.dx, (j + (q >> 1)) * G.dy, cx, cy), tol);
  }
}
/* Neighbours that no fault separates must share their corners exactly. */
function noCracks(G) {
  const closed = new Set(G.fault.map(e => e[0] + ',' + e[1]));
  for (let k = 0; k < G.nk; k++) for (let j = 0; j < G.ny; j++) for (let i = 0; i < G.nx; i++) {
    const a = M.corners(G, i, j, k), id = j * G.nx + i;
    if (i < G.nx - 1 && !closed.has(id + ',' + (id + 1))) { const b = M.corners(G, i + 1, j, k); for (const [p, q] of [[1, 0], [3, 2], [5, 4], [7, 6]]) assert.equal(a[p], b[q]); }
    if (j < G.ny - 1 && !closed.has(id + ',' + (id + G.nx))) { const b = M.corners(G, i, j + 1, k); for (const [p, q] of [[2, 0], [3, 1], [6, 4], [7, 5]]) assert.equal(a[p], b[q]); }
  }
}

test('no faults, an empty list and a trace outside the model give the very same grid', () => {
  const input = box(wellsOn(plane), { horizons: { 'top:RES': (x, y) => plane(x, y) + 5 * Math.sin(x / 90) }, contact: 1020 });
  const a = M.build(input), b = M.build({ ...input, faults: [] }), c = M.build({ ...input, faults: [{ name: 'far', trace: [[5000, 0], [5000, 1000]], throw: 30 }] });
  for (const G of [b, c]) {
    assert.equal(G.cornerTop, undefined); assert.equal(G.blocks, 1); assert.deepEqual(G.fault, []);
    assert.deepEqual(G.tops, a.tops); assert.deepEqual(G.bases, a.bases); assert.deepEqual(M.volumes(G, 1.2), M.volumes(a, 1.2)); assert.equal(M.grdecl(G), M.grdecl(a));
  }
  assert.ok(c.notes.some(s => /far does not separate/.test(s)));
});

test('a plane cut by a 40 m fault: both sides exact, offset 40 m, bulk as calculated', () => {
  const xf = 520, truth = (x, y, cx) => plane(x, y) + (cx > xf ? 40 : 0);
  const G = M.build(box(wellsOn((x, y) => truth(x, y, x)), { faults: [northFault(xf)], horizons: { 'top:RES': smeared(xf, 40) } }));
  assert.equal(G.blocks, 2); assert.equal(G.fault.length, 10); assert.deepEqual(G.fault[0], [4, 5, 0]);
  corners(G, truth); noCracks(G);
  for (let j = 0; j < G.ny; j++) near(M.corners(G, 5, j, 0)[0] - M.corners(G, 4, j, 0)[1], 40, 1);
  near(M.volumes(G, 1).total.bulk, 1000 * 1000 * 20, 1e-3);
});

test('an oblique fault keeps both planes', () => {
  const trace = [[200, -100], [800, 1100]], right = (x, y) => (600 * (y + 100) - 1200 * (x - 200)) < 0; // walking north east
  const truth = (x, y, cx, cy) => plane(x, y) + (right(cx, cy) ? 30 : 0);
  const G = M.build(box(wellsOn((x, y) => truth(x, y, x, y)), { faults: [{ trace }], horizons: { 'top:RES': (x, y) => truth(x, y, x, y) } }));
  assert.equal(G.blocks, 2); corners(G, truth); noCracks(G);
});

test('a fault that ends inside the model dies out without splitting it', () => {
  const xf = 520, h = (x, y) => plane(x, y) + (x > xf ? 40 * Math.max(0, 1 - y / 500) : 0);
  const G = M.build(box(wellsOn(h), { faults: [{ name: 'tip', trace: [[xf, -100], [xf, 500]] }], horizons: { 'top:RES': h } }));
  assert.equal(G.blocks, 1); assert.equal(G.fault.length, 5); noCracks(G);
  const step = j => M.corners(G, 5, j, 0)[0] - M.corners(G, 4, j, 0)[1];
  assert.ok(step(0) > 25, 'offset near the southern end: ' + step(0));
  assert.ok(step(1) > step(3), 'the offset shrinks towards the tip');
  for (let j = 5; j < 10; j++) near(step(j), 0, 1e-9);
});

test('two crossing faults make four blocks, each with its own offset', () => {
  const truth = (x, y, cx, cy) => plane(x, y) + (cx > 520 ? 40 : 0) + (cy > 480 ? 15 : 0);
  const faults = [northFault(520), { name: 'F2', trace: [[-100, 480], [1100, 480]] }];
  const G = M.build(box(wellsOn((x, y) => truth(x, y, x, y)), { faults, horizons: { 'top:RES': (x, y) => truth(x, y, x, y) } }));
  assert.equal(G.blocks, 4); corners(G, truth); noCracks(G);
  const v = M.volumes(G, 1);
  assert.equal(v.blocks.length, 4); v.blocks.forEach(b => near(b.total.bulk, 500 * 500 * 20, 1e-3));
  near(v.blocks.reduce((a, b) => a + b.total.hcpv, 0), v.total.hcpv, 1e-3);
});

test('a throw moves surfaces that have no horizon', () => {
  const trace = [[520, -99500], [520, 100500]], jump = y => 40 * (1 - Math.abs(y - 500) / 100000); // right hand side walking north is east
  const truth = (x, y, cx) => plane(x, y) + (cx > 520 ? 1 : -1) * jump(y) / 2;
  const G = M.build(box(wellsOn((x, y) => truth(x, y, x)), { faults: [{ trace, throw: 40 }] }));
  assert.equal(G.blocks, 2); corners(G, truth, .05); noCracks(G);
  for (let j = 0; j < G.ny; j++) near(M.corners(G, 5, j, 0)[0] - M.corners(G, 4, j, 0)[1], 40, 1);
  near(M.volumes(G, 1).total.bulk, 2e7, 1);
  // walking south the right hand side is west
  const S = M.build(box(wellsOn(plane), { faults: [{ trace: [trace[1], trace[0]], throw: 40 }] }));
  near(M.corners(S, 4, 5, 0)[1] - M.corners(S, 5, 5, 0)[0], 40, 1);
});

test('without horizon or throw each separated block is made from its own wells', () => {
  const z = (x) => x > 520 ? 1070 : 1000;
  const G = M.build(box(wellsOn(z), { faults: [northFault(520)] }));
  corners(G, (x, y, cx) => z(cx));
});

test('contact volume in both blocks, by hand', () => {
  const z = x => x > 520 ? 1040 : 1000, input = box(wellsOn(z), { faults: [northFault(520)] });
  const G = M.build({ ...input, contact: 1010 }), v = M.volumes(G, 1);
  const w = M.cell(G, 0, 0, 0, 1).block, e = 1 - w;
  near(v.blocks[w].total.hcBulk, 500 * 1000 * 10, 1); near(v.blocks[e].total.hcBulk, 0, 1e-9);
  M.setContact(G, 1050); const u = M.volumes(G, 1);
  near(u.blocks[w].total.hcBulk, 500 * 1000 * 20, 1); near(u.blocks[e].total.hcBulk, 500 * 1000 * 10, 1); near(u.total.hcpv, 1.5e7 * .2 * .7, 1);
});

test('juxtaposition and drawn faces across a 10 m throw', () => {
  const z = x => x > 520 ? 1010 : 1000, G = M.build(box(wellsOn(z), { faults: [northFault(520)], layers: 2 }));
  const list = M.juxtaposition(G, 0), nc = G.nx * G.ny;
  assert.equal(list.length, 10); // only the lower west layer touches the upper east layer
  list.forEach(p => { assert.equal((p.a / nc) | 0, 1); assert.equal((p.b / nc) | 0, 0); near(p.top, 1010); near(p.base, 1020); near(p.area, 1000, 1e-6); });
  assert.deepEqual(list.map(p => Math.round(p.along)).sort((a, b) => a - b), [150, 250, 350, 450, 550, 650, 750, 850, 950, 1050]);
  assert.deepEqual(M.juxtaposition(G, 1), []);
  const f = M.faces(G, new Uint8Array(G.n).fill(1));
  let east = 0, west = 0;
  for (let q = 0; q < f.length; q += 2) { const i = f[q] % G.nx; if (i === 4 && f[q + 1] === 3) east++; if (i === 5 && f[q + 1] === 2) west++; }
  assert.equal(east, 20); assert.equal(west, 20);
  const q = M.quad(G, 4, 3); near(q[0][2], 1000); near(M.quad(G, 5, 2)[0][2], 1010);
});

test('contours of a faulted surface are drawn cell by cell, never along the fault', () => {
  const xf = 520, h = (x, y) => 1000 + .05 * y + (x > xf ? 40 : 0);
  const G = M.build(box(wellsOn(h), { faults: [northFault(xf)], horizons: { 'top:RES': h } }));
  const c = M.contoursCells(G.cornerTop[0], G.nx, G.ny, [1025]);
  assert.equal(c.length / 5, 5); // only the west side reaches 1025, one segment per cell
  for (let t = 0; t < c.length; t += 5) { near(c[t + 1], 5, 1e-6); near(c[t + 3], 5, 1e-6); assert.ok(Math.max(c[t], c[t + 2]) <= 5 + 1e-9); }
});

test('a faulted grid written as GRDECL reads back with the same volumes and lists its faults', () => {
  const truth = (x, y) => plane(x, y) + (x > 520 ? 40 : 0) + (y > 480 ? 15 : 0);
  const faults = [northFault(520, { name: 'Main fault' }), { name: 'F2', trace: [[-100, 480], [1100, 480]] }];
  const G = M.build(box(wellsOn(truth), { faults, horizons: { 'top:RES': truth }, contact: 1040 }));
  const R = M.readGrdecl(M.grdecl(G));
  let sum = 0;
  for (let k = 0; k < G.nk; k++) for (let j = 0; j < G.ny; j++) for (let i = 0; i < G.nx; i++) { const c = M.cell(G, i, j, k, 1); near(R.volume(i, j, k), c.bulk, c.bulk * 1e-4); sum += R.volume(i, j, k) * R.NTG[c.id] * R.PORO[c.id] * (1 - R.SWAT[c.id]); }
  near(sum / M.volumes(G, 1).total.hcpv, 1, 1e-3);
  assert.deepEqual(R.FAULTS, [['Main_fau', 5, 5, 1, 10, 1, 4, 'X'], ['F2', 1, 10, 5, 5, 1, 4, 'Y']]);
  assert.equal(R.SWAT.length, G.n); assert.equal(R.ZCORN.length, 8 * G.n);
  assert.equal(M.csv(G).trim().split('\r\n').length, G.n + 1);
});

test('rough horizon, bent and crossing traces, two zones: no cracks and no crossed cells', () => {
  const wells = AT.map(([x, y], i) => { const w = well('W' + i, x, y, plane(x, y), 30); w.zones = [{ name: 'A', top: plane(x, y), base: plane(x, y) + 15 }, { name: 'B', top: plane(x, y) + 18, base: plane(x, y) + 30 }]; return w; });
  const faults = [{ trace: [[200, -50], [450, 400], [430, 760]], throw: 25 }, { trace: [[-50, 610], [1050, 300]] }, { trace: [[700, 1050], [760, 600]] }];
  const h = (x, y) => x > 940 ? NaN : plane(x, y) + 12 * Math.sin(x / 70) * Math.cos(y / 110);
  for (const horizons of [{ 'top:A': h }, { 'top:B': h }, { 'base:A': h }, {}]) {
    const G = M.build(box(wells, { cell: 40, faults, horizons }));
    noCracks(G);
    for (let k = 0; k < G.nk; k++) for (let j = 0; j < G.ny; j++) for (let i = 0; i < G.nx; i++) { const c = M.corners(G, i, j, k); for (let q = 0; q < 4; q++) assert.ok(c[q + 4] >= c[q] - 1e-9 && c[q] > 900 && c[q] < 1150, c.join()); }
  }
});
