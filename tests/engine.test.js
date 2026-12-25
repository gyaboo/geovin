const test = require('node:test'), assert = require('node:assert/strict'), fs = require('fs'), path = require('path');
const L = require('../js/las.js'), P = require('../js/petro.js');
const near = (a, b, t = 1e-9) => assert.ok(Math.abs(a - b) <= t, `${a} is not ${b}`);
const f = (...a) => Float64Array.from(a);

// A made-up well with known answers: shale, wet sand, oil sand (0.5 m samples).
function sand() {
  const rho = 2.65 - .2 * 1.65, c = { depth: f(1, 1.5, 2, 2.5, 3, 3.5), GR: f(120, 20, 20, 20, 20, 120), RHOB: f(2.5, rho, rho, rho, rho, 2.5), RT: f(2, 2.5, 2.5, 40, 40, 2) };
  return { c, p: Object.assign(P.defaults(c), { grMin: 20, grMax: 120, porM: 'density', rw: .1 }) };
}

test('clean sand gives textbook porosity and saturation', () => {
  const { c, p } = sand(), o = P.compute(c, () => p);
  near(o.PHIE[1], .2); near(o.SW[1], 1); near(o.SW[3], .25); near(o.VSH[0], 1);
  assert.deepEqual([...o.PAY], [0, 0, 0, 1, 1, 0]);
});

test('net pay adds up sample thickness and weights Sw by porosity', () => {
  const { c, p } = sand(), o = P.compute(c, () => p), h = P.thickness(c.depth), s = P.summary(c.depth, h, o, 0, 9);
  near(s.gross, 2.5); near(s.net, 2); near(s.pay, 1); near(s.sw, .25); near(s.hpt, 1 * .2 * .75);
});

test('a hole in the depths is not counted as rock', () => near(P.thickness(f(0, 1, 2, 50, 51)).reduce((a, b) => a + b), 4.5));

test('pay intervals join across small gaps only', () => {
  const d = f(0, 1, 2, 3, 4, 5, 6, 7, 8, 9), pay = f(0, 1, 1, 0, 1, 0, 0, 0, 1, 1), one = new Float64Array(10).fill(.2), o = { PAY: pay, RES: pay, PHIE: one, VSH: one, SW: one, PERM: one }, h = P.thickness(d);
  assert.equal(P.intervals(d, h, o, 0, 0).length, 3); assert.equal(P.intervals(d, h, o, 1, 0).length, 2); assert.equal(P.intervals(d, h, o, 0, 1.2).length, 2);
});

test('shale methods agree at both ends and stay below linear between them', () => {
  for (const k of Object.keys(P.VSH)) { near(P.VSH[k].f(0), 0, .01); near(P.VSH[k].f(1), 1, .011); if (k !== 'linear' && !P.VSH[k].nd) assert.ok(P.VSH[k].f(.5) < .5); }
});

test('shaly sand equations reduce to Archie in clean rock and read less water in shaly rock', () => {
  const p = Object.assign(P.defaults({}), { rw: .1, rsh: 3 }), sw = (m, v) => P.saturation(20, .2, v, { ...p, swM: m });
  near(sw('simandoux', 0), sw('archie', 0)); near(sw('indonesia', 0), sw('archie', 0));
  assert.ok(sw('simandoux', .3) < sw('archie', .3)); assert.ok(sw('indonesia', .3) < sw('archie', .3));
});

test('a water zone gives back the Rw it was made with', () => {
  const { c, p } = sand(), o = P.compute(c, () => p); near(P.snapRw(c.depth, o, 1.5, 2).rw, .1);
});

test('settings can differ by depth', () => {
  const { c, p } = sand(), o = P.compute(c, i => i === 3 ? { ...p, cS: .2 } : p); assert.deepEqual([...o.PAY], [0, 0, 0, 0, 1, 0]);
});

test('flow units find groups that are really there', () => {
  const core = []; for (const z of [.2, 1, 5]) for (const e of [.1, .15, .2, .25]) { const q = z * e / (1 - e) / .0314; core.push({ por: e, k: q * q * e }); }
  const u = P.flowUnits(core, 3).groups; assert.deepEqual(u.map(g => g.n), [4, 4, 4]); near(u[0].fzi, .2, 1e-6); near(u[2].fzi, 5, 1e-6);
});

test('formula: order, functions, gaps and errors', () => {
  const c = { GR: f(10, 60, NaN) }, run = t => [...P.formula(t, n => c[n], 3)];
  assert.deepEqual(run('2 + 3 * 2 ^ 2'), [14, 14, 14]); assert.deepEqual(run('-2^2'), [-4, -4, -4]); assert.deepEqual(run('if(GR < 50, 1, 0)'), [1, 0, NaN]); assert.deepEqual(run('max(GR, 20) / 2'), [10, 30, NaN]);
  for (const bad of ['', '2 +', '(GR', 'foo(1)', 'NOPE', 'GR; alert(1)', 'if(GR)', '1 2']) assert.throws(() => run(bad), undefined, bad);
});

test('LAS: units, nulls, order and a round trip', () => {
  const t = '~V\nVERS. 2.0:\nWRAP. NO:\n~W\nNULL. -999.25:\nWELL. A-1 : WELL\nKB.ft 100 : KB\n~C\nDEPT.ft :\nGR.gAPI :\nDEN.kg/m3 :\nNPHI.% :\nHLLD.ohm.m :\n~A\n102 50 2300 20 5\n101 40 2400 -999.25 6\n';
  const w = L.toWell(t, 'x.las'); assert.equal(w.unit, 'ft'); assert.deepEqual([...w.depth], [101, 102]); assert.equal(w.roles.RT, 'HLLD'); near(w.kb, 30.48);
  const g = n => [...w.curves.find(c => c.name === n).data]; assert.deepEqual(g('DEN').map(v => +v.toFixed(3)), [2.4, 2.3]); assert.deepEqual(g('NPHI'), [NaN, .2]);
  const b = L.toWell(L.writeLas(w, w.curves), 'y.las'); assert.equal(b.name, 'A-1'); assert.deepEqual([...b.curves[3].data], [6, 5]); near(b.kb, w.kb);
  assert.throws(() => L.toWell('hello', 'x'), /does not look like/);
});

test('zone and core tables convert their depth unit', () => {
  const z = L.readZones('Name,Top (ft),Base (ft)\nB,200,300\nA,100,200\n', 'm', 0); assert.equal(z[0].name, 'A'); near(z[0].base, 60.96);
  const c = L.readCore('DEPTH (m);CPOR (%);KAIR (mD)\n10;20;5\n11;10;1\n12;15;\n', 'm'); near(c[0].por, .2); assert.ok(isNaN(c[2].k));
  assert.equal(L.csvKind('Name,Top\nA,1'), 'zones'); assert.equal(L.csvKind('DEPTH,CPOR\n1,.2'), 'core'); assert.equal(L.csvKind('a,b\n1,2'), null);
});

test('the example wells open and find their curves', () => {
  for (const n of ['35_9-7', '25_10-9']) { const w = L.toWell(fs.readFileSync(path.join(__dirname, '..', 'examples', n + '.las'), 'utf8'), n); for (const r of ['GR', 'RT', 'RHOB', 'NPHI', 'DT']) assert.ok(w.roles[r], n + ' ' + r); }
});

test('neutron and density shale volume is 0 on the rock line and 1 at the shale point', () => {
  const p = Object.assign(P.defaults({}), { vshM: 'nd', rock: 'limestone', rhoMa: 2.71, nMa: 0, rhoSh: 2.5, nSh: .3 }), phi = .2;
  const c = { depth: f(1, 2, 3), GR: f(50, 50, 50), RHOB: f(2.71 - phi * 1.71, 2.5, NaN), NPHI: f(phi, .3, .3), RT: f(10, 10, 10) }, o = P.compute(c, () => p);
  near(o.VSH[0], 0, 1e-9); near(o.VSH[1], 1); assert.ok(isNaN(o.VSH[2]));
});

test('Ro is the resistivity of the same rock full of water', () => {
  const { c, p } = sand(), o = P.compute(c, () => p); near(o.RO[1], 2.5); near(Math.sqrt(o.RO[3] / 40), o.SW[3]);
});
