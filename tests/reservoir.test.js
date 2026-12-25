'use strict';
const test = require('node:test'), assert = require('node:assert');
const M = require('../js/model3d.js'), R = require('../js/reservoir.js'), GEO = require('../js/geostat.js');

function done(it) { let r; do r = it.next(); while (!r.done); return r.value; }
/* Wells in a flat zone from 1000 to 1040 m below sea level. rock(x, y, d) gives {sand, phi, sw, k}. */
function field(places, rock, zoneBase) {
  return places.map(([x, y], n) => {
    const depth = [], h = [], c = { PHIE: [], SW: [], VSH: [], RES: [], PAY: [], PERM: [] };
    for (let d = 1000.25; d < (zoneBase || 1040); d += .5) { const q = rock(x, y, d); depth.push(d); h.push(.5); c.PHIE.push(q.phi); c.SW.push(q.sw); c.VSH.push(q.sand ? .1 : .8); c.RES.push(q.sand ? 1 : 0); c.PAY.push(q.sand && q.sw < .6 ? 1 : 0); c.PERM.push(q.k); }
    return { name: 'W' + n, x, y, kb: 0, unit: 'm', depth, h, calc: c, zones: [{ name: 'A', top: 1000, base: zoneBase || 1040 }] };
  });
}
const nine = []; for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) nine.push([200 + i * 300, 200 + j * 300]);
const box = { x0: 0, x1: 1000, y0: 0, y1: 1000, cell: 50, layers: 20, contact: NaN };
const kOf = phi => Math.pow(10, -1 + 15 * phi);
function noise(seed) { const r = GEO.rng(seed); return () => Math.sqrt(-2 * Math.log(r())) * Math.cos(2 * Math.PI * r()); }

test('the simple fill gives the same volumes as the grid itself, and in place = hand sum', () => {
  const G = M.build(Object.assign({ wells: field(nine, () => ({ sand: true, phi: .2, sw: .3, k: 100 })) }, box));
  R.put(G, done(R.fill(G, R.defaults(), 1)));
  const V = R.table(G, 'zone', 1.25);
  // 1000 x 1000 x 40 x 0.2 x 0.7 / 1.25
  assert.ok(Math.abs(V.total.place / (1e6 * 40 * .2 * .7 / 1.25) - 1) < 1e-6);
  assert.ok(Math.abs(V.total.hcpv / M.volumes(G, 1).total.hcpv - 1) < 1e-12);
  assert.ok(Math.abs(R.columns(G)[7] - 40 * .2 * .7) < 1e-4);
});

test('the permeability line and the J function give back the numbers the logs were made with', () => {
  const o = R.defaults(), a = .3, b = .5, contact = 1035, g = noise(3); o.sw.method = 'j';
  const wells = field(nine, (x, y, d) => { const phi = Math.max(.05, .2 + .03 * g()), k = kOf(phi), J = R.jOf(contact - d, k, phi, o.sw); return { sand: true, phi, k, sw: J > 0 ? Math.min(1, a * Math.pow(J, -b)) : 1 }; });
  const G = M.build(Object.assign({ wells }, box, { contact })), f = R.permFit(G);
  assert.ok(Math.abs(f.a + 1) < 1e-6 && Math.abs(f.b - 15) < 1e-6 && f.r2 > .9999);
  R.put(G, done(R.fill(G, o, 1)));
  assert.ok(Math.abs(G.fill.ja - a) < .005 && Math.abs(G.fill.jb - b) < .005, G.fill.ja + ' ' + G.fill.jb);
  const id = 5 * G.nx * G.ny + 44, c = M.cell(G, 4, 2, 5, 1), J = R.jOf(contact - (c.top + c.base) / 2, G.PERM[c.id], c.phi, o.sw);
  assert.ok(Math.abs(c.sw - Math.min(1, a * Math.pow(J, -b))) < .005); assert.ok(id > 0);
  // drier upwards
  assert.ok(M.cell(G, 4, 2, 1, 1).sw < M.cell(G, 4, 2, 15, 1).sw);
});
test('J at a hand worked point', () => { // H 30.48 m = 100 ft, Pc = 0.433 x 0.25 x 100 = 10.825 psi, J = 0.21645 x 10.825 / 26 x sqrt(100 / 0.25) = 1.8024
  assert.ok(Math.abs(R.jOf(30.48, 100, .25, { rhow: 1.05, rhoh: .8, ift: 26 }) - 1.8024) < 1e-3);
});
test('J function without a contact says why and leaves Sw empty', () => {
  const o = R.defaults(); o.sw.method = 'j'; const G = M.build(Object.assign({ wells: field(nine, () => ({ sand: true, phi: .2, sw: .3, k: 100 })) }, box)), P = done(R.fill(G, o, 1));
  assert.match(P.why, /contact/); assert.ok(Number.isNaN(P.SW[0]));
});

/* Sand in the upper half, shale below, with some mixing; sand 0.25, shaly beds not net. */
const layered = () => { const g = noise(9), r = GEO.rng(5); return field(nine, (x, y, d) => { const sand = r() < (d < 1020 ? .97 : .03); return { sand, phi: sand ? .25 + .02 * g() : .03, sw: .3, k: 100 }; }); };
test('facies and porosity are honoured in the well cells, and shares and trend survive', () => {
  const o = R.defaults(); o.facies.on = true; o.rock.method = 'sgs'; o.facies.vert = 3;
  const G = M.build(Object.assign({ wells: layered() }, box)); R.put(G, done(R.fill(G, o, 4)));
  const B = R.block(G, 'cut'); let n = 0;
  Object.keys(B.at).forEach(id => { assert.equal(G.FAC[id], B.at[id]); if (G.up[id].PHIE === G.up[id].PHIE) { n++; assert.ok(Math.abs(G.PHIE[id] - G.up[id].PHIE) < 1e-5); } });
  assert.ok(n > 80);
  R.compare(G, 'cut').forEach(c => assert.ok(Math.abs(c.model - c.cells) < .05, JSON.stringify(c)));
  const nc = G.nx * G.ny; let top = 0, low = 0; for (let i = 0; i < nc * 10; i++) { top += G.FAC[i]; low += G.FAC[i + nc * 10]; }
  assert.ok(top / nc / 10 > .9 && low / nc / 10 < .1, top / nc / 10 + ' ' + low / nc / 10);
});
test('the same seed repeats, another seed does not, and switching back to the simple fill restores it', () => {
  const o = R.defaults(), G = M.build(Object.assign({ wells: layered() }, box)), first = done(R.fill(G, o, 1)).PHIE; o.facies.on = true; o.rock.method = 'sgs';
  const a = done(R.fill(G, o, 1)), b = done(R.fill(G, o, 1)), c = done(R.fill(G, o, 2));
  assert.deepEqual(a.PHIE, b.PHIE); assert.notDeepEqual(a.FAC, c.FAC);
  R.put(G, a); o.facies.on = false; o.rock.method = 'layers'; assert.strictEqual(done(R.fill(G, o, 1)).PHIE, first);
});
test('vertical range of facies is found back from beds of known thickness', () => {
  const r = GEO.rng(2), beds = {}; // independent beds of 4 m: the variogram of such a set rises straight to the sill at 4 m; a spherical curve with the same start has a range of 6 m
  const wells = field(nine, (x, y, d) => { const k = x + '|' + y + '|' + Math.floor((d + x / 97 + y / 61) / 4); if (beds[k] === undefined) beds[k] = r() < .5; return { sand: beds[k], phi: .2, sw: .3, k: 100 }; }, 1200);
  const G = M.build(Object.assign({ wells }, box, { layers: 60 })), q = R.vertical(G, 'F', 'cut', 1);
  assert.ok(q.fit.range > 3.5 && q.fit.range < 7.5, String(q.fit.range));
});
test('range: a contact that is only moved up and down gives the volumes of the moved contacts', () => {
  const o = R.defaults(), wells = field(nine, () => ({ sand: true, phi: .2, sw: .3, k: 100 })), G = M.build(Object.assign({ wells }, box, { contact: 1020 }));
  R.put(G, done(R.fill(G, o, 1)));
  const u = { n: 400, contact: 10, phi: 0, b: 0 }, q = done(R.range(G, o, u, 1)), per = 1e6 * .2 * .7; // m3 per metre of column
  assert.ok(Math.abs(q.base / (20 * per) - 1) < 1e-6);
  // even contact 1010 to 1030: P90 12 m, P50 20 m, P10 28 m of column
  assert.ok(Math.abs(q.p90 / per - 12) < .8 && Math.abs(q.p50 / per - 20) < 1 && Math.abs(q.p10 / per - 28) < .8, [q.p90, q.p50, q.p10].map(v => v / per).join());
  assert.ok(Math.abs(q.bars[0].lo / per - 10) < .05 && Math.abs(q.bars[0].hi / per - 30) < .05);
  assert.ok(Math.abs(R.table(G, 'zone', 1).total.hcpv / (20 * per) - 1) < 1e-6, 'the model on screen must not change');
});
test('no wells in the reservoir flags: facies says why', () => {
  const wells = field(nine, () => ({ sand: true, phi: .2, sw: .3, k: 1 })); wells.forEach(w => { w.calc.RES = w.calc.RES.map(() => NaN); });
  const o = R.defaults(); o.facies.on = true; const G = M.build(Object.assign({ wells }, box)); assert.throws(() => done(R.fill(G, o, 1)), /net reservoir/);
});
test('one well: everything runs and copies the well', () => {
  const o = R.defaults(); o.facies.on = true; o.rock.method = 'sgs'; const G = M.build(Object.assign({ wells: layered().slice(4, 5) }, box)); R.put(G, done(R.fill(G, o, 1)));
  const q = done(R.range(G, o, { n: 5, contact: 0, phi: .01, b: .05 }, 1.2)); assert.ok(q.p90 <= q.p50 && q.p50 <= q.p10 && q.p90 > 0);
});
test('a wet zone above the reservoir stays out of the volumes and of the J function', () => {
  const wells = field(nine, () => ({ sand: true, phi: .2, sw: .3, k: 100 })); wells.forEach(w => { w.zones = [{ name: 'WET', top: 1000, base: 1010 }, { name: 'RES', top: 1010, base: 1040 }]; });
  const G = M.build(Object.assign({ wells }, box, { contact: 1030 })); G.wet = [true, false]; R.contact(G, 1030); const o = R.defaults(); R.put(G, done(R.fill(G, o, 1)));
  const V = R.table(G, 'zone', 1); assert.equal(V.rows[0].hcpv, 0); assert.ok(Math.abs(V.total.hcpv / (1e6 * 20 * .2 * .7) - 1) < 1e-6);
  const q = done(R.range(G, o, { n: 3, contact: 5, phi: 0, b: 0 }, 1)); assert.ok(Math.abs(q.bars[0].hi / (1e6 * 25 * .2 * .7) - 1) < 1e-6);
  G.samples.forEach(s => { if (s.z === 0) s.SW = .9; }); assert.ok(R.jFit(G, o.sw, R.permLine(G, o.perm)).pts.every(p => p[1] < .5));
});
test('only the high with a paying well counts, and a pool at the edge is called open', () => {
  // two equal domes 30 m high in a 3 km box; the contact closes both
  const wells = field([[750, 750]], () => ({ sand: true, phi: .2, sw: .3, k: 100 })), dome = (x, y, a, b) => 40 * Math.exp(-((x - a) ** 2 + (y - b) ** 2) / 2 / 250 ** 2);
  const top = (x, y) => 1040 - dome(x, y, 750, 750) - dome(x, y, 2250, 2250), b = { x0: 0, x1: 3000, y0: 0, y1: 3000, cell: 50, layers: 10, contact: 1025, horizons: { 'top:A': top } };
  const G = M.build(Object.assign({ wells }, b)), o = R.defaults(); G.payAt = [15 * G.nx + 15]; R.contact(G, 1025); R.put(G, done(R.fill(G, o, 1))); const both = R.table(G, 'zone', 1).total.hcpv;
  G.trap = true; R.contact(G, 1025); const one = R.table(G, 'zone', 1).total.hcpv; assert.ok(Math.abs(one / both - .5) < 1e-6, String(one / both)); assert.equal(G.open, false);
  R.contact(G, 1045); assert.equal(G.open, true);
});
test('one typed Sw fills net rock only and leaves the log values alone; no Sw anywhere says so', () => {
  const G = M.build(Object.assign({ wells: field([[500, 500], [1500, 900]], () => ({ sand: true, phi: .2, sw: .3, k: 100 })) }, { x0: 0, x1: 2000, y0: 0, y1: 2000, cell: 100, layers: 5 }));
  const o = R.defaults(); o.sw.method = 'one'; assert.match(done(R.fill(G, o, 1)).why, /from 0 to 1/); o.sw.value = .45; R.put(G, done(R.fill(G, o, 1))); let i = [...G.SW].findIndex(v => v >= 0); assert.ok(Math.abs(G.SW[i] - .45) < 1e-6);
  o.sw.method = 'logs'; const P = done(R.fill(G, o, 1)); assert.ok(Math.abs(P.SW[i] - .3) < 1e-6, String(P.SW[i])); assert.ok(!P.why);
  const N = M.build(Object.assign({ wells: field([[500, 500], [1500, 900]], () => ({ sand: true, phi: .2, sw: NaN, k: 100 })) }, { x0: 0, x1: 2000, y0: 0, y1: 2000, cell: 100, layers: 5 })); assert.match(done(R.fill(N, R.defaults(), 1)).why, /No well has a water saturation/);
});
test('two areas, two contacts: the wells split where oil lies deeper than water, and each side counts its own height', () => {
  // west: water from 1012, east: oil down to 1030
  const wells = field(nine, (x, y, d) => ({ sand: true, phi: .2, sw: d < (x < 600 ? 1012 : 1030) ? .3 : 1, k: 100 }));
  const ev = R.evidence(wells, 'a'), con = R.areas(ev, 1);
  ev.forEach(e => { const c = e.x < 600 ? 1012 : 1030; assert.ok(Math.abs(e.low - c) < 1e-6 && Math.abs(e.high - c) < 1e-6); });
  assert.equal(con.at.length, 2); assert.equal(con.at[con.of.W0], 1012); assert.equal(con.at[con.of.W8], 1030); assert.equal(con.of.W0, con.of.W5);
  const at = w => con.at[con.of[w]], G = M.build(Object.assign({ wells }, box, { contactAt: at })), o = R.defaults();
  G.cmap = R.contactMap(G, { A: con }, wells); R.contact(G, NaN); R.put(G, done(R.fill(G, o, 1)));
  const V = R.table(G, 'zone', 1).total.hcpv, hand = (650 * 12 + 350 * 30) * 1000 * .2 * .7; assert.ok(Math.abs(V / hand - 1) < 1e-6, V + ' ' + hand);
  const q = done(R.range(G, o, { n: 3, contact: 2, phi: 0, b: 0 }, 1)); assert.ok(Math.abs(q.bars[0].hi - q.bars[0].lo - 1e6 * 4 * .2 * .7) < 1);
  // the same contact everywhere is the plain contact
  G.cmap.fill(1020); R.contact(G, NaN); const same = G.above.slice(); G.cmap = null; R.contact(G, 1020); assert.deepEqual(Array.from(same), Array.from(G.above));
});
test('a well with water only makes its area all water, and wells of two fault blocks are never joined', () => {
  const wells = field(nine, (x, y, d) => ({ sand: true, phi: .2, sw: x < 300 ? 1 : .3, k: 100 })), con = R.areas(R.evidence(wells, 'A'), 1);
  assert.equal(con.at[con.of.W0], 'water'); assert.equal(con.at[con.of.W8], 1040); assert.equal(R.depthOf('water'), R.DRY); assert.ok(Number.isNaN(R.depthOf('')));
  assert.equal(R.areas(R.evidence(field(nine, () => ({ sand: true, phi: .2, sw: .3, k: 1 })), 'A'), 1, w => +w[1] % 2).at.length, 2);
});
test('a variogram without a usable number stops with a message instead of running for ever', () => {
  const g = { nx: 4, ny: 4, nk: 1, dx: NaN, dy: 50, dz: 1 };
  assert.throws(() => done(GEO.krige(g, [{ id: 0, v: 1 }, { id: 5, v: 2 }, { id: 9, v: 3 }], { type: 'spherical', major: 100, minor: 100, vert: 5, azimuth: 0, nugget: 0 }, {})));
});
