const test = require('node:test'), assert = require('node:assert/strict'), fs = require('fs');
const L = require('../js/las.js'), P = require('../js/petro.js'), S = require('../js/pages/sure.js');
const near = (a, b, t = 1e-9) => assert.ok(Math.abs(a - b) <= t, `${a} is not ${b}`);
const f = (...a) => Float64Array.from(a);

// The app's run(): per-zone settings by depth, then P.compute on the whole well.
function run(w) {
  const ps = S.settings(w), c = { depth: w.depth, ...w.c };
  w.pick = Int16Array.from(w.depth, d => 1 + w.zones.findIndex(z => d >= z.top && d < z.base));
  w.calc = P.compute(c, i => ps[w.pick[i]]); w.h = P.thickness(w.depth); return w;
}
// The plain answer: full run, then P.summary over the scope.
function plain(w, scope) {
  run(w); const z = w.zones[scope];
  const t = P.summary(w.depth, w.h, w.calc, z ? z.top : -Infinity, z ? z.base - 1e-6 : Infinity); return { pay: t.pay, hpt: t.hpt };
}
const logs = w => ({ depth: w.depth, ...w.c });

// Shale, wet sand, oil sand, shale. 0.5 ft samples, so h = .25 .5 .5 .5 .5 .25.
// Sand: PHIE = .2. Wet: Sw = 1. Oil: Sw = .25. Net pay = 1 ft, hydrocarbon = 1 x .2 x .75 = .15 ft.
function sand() {
  const rho = 2.65 - .2 * 1.65, c = { GR: f(120, 20, 20, 20, 20, 120), RHOB: f(2.5, rho, rho, rho, rho, 2.5), RT: f(2, 2.5, 2.5, 40, 40, 2) };
  const p = Object.assign(P.defaults(c), { grMin: 20, grMax: 120, porM: 'density', rw: .1, cV: .4, cP: .08, cS: .6 });
  return run({ unit: 'ft', depth: f(1, 1.5, 2, 2.5, 3, 3.5), c, p, zones: [] });
}

test('sweep of each cutoff, worked by hand', () => {
  const w = sand(), s = S.subset(w, logs(w), -1), o = S.compute(P, s, S.settings(w));
  const sw = S.sweeper(s, o, w, -1, 'cS'); near(sw(.2), 0); near(sw(.3), 1); near(sw(.6), 1); near(sw(1), 2);
  const por = S.sweeper(s, o, w, -1, 'cP'); near(por(.19), 1); near(por(.21), 0);
  const v = S.sweeper(s, o, w, -1, 'cV'); near(v(.4), 1); near(v(1), 1); // the shale samples are too wet or too tight anyway
  assert.deepEqual(S.steepness(sw, .6, .05).flat, true);
  const st = S.steepness(sw, .26, .05); near(st.move, 1); near(st.share, 1); assert.equal(st.flat, false);
});

test('tornado on the hand case: Rw changes hydrocarbon thickness, not net pay', () => {
  const w = sand(), s = S.subset(w, logs(w), -1), list = S.inputs(S.settings(w)), r = Object.fromEntries(list.map(x => [x.k, x.d]));
  const res = S.tornadoCases(list, r).map(o => S.evaluate(P, s, S.settings(w).map(p => S.shifted(p, list, o))));
  const hpt = S.tornadoRows(list, res, 'hpt'), rw = hpt.find(x => x.k === 'rw');
  near(rw.lo, .2 * (1 - .25 * Math.sqrt(.8))); near(rw.hi, .2 * (1 - .25 * Math.sqrt(1.2)));
  assert.equal(S.tornadoRows(list, res, 'pay').find(x => x.k === 'rw').swing, 0);
  for (let i = 1; i < hpt.length; i++) assert.ok(hpt[i - 1].swing >= hpt[i].swing);
});

test('the inputs follow the method', () => {
  const k = o => S.inputs([Object.assign(P.defaults({}), { porM: 'nd' }, o)]).map(x => x.k);
  assert.ok(!k({}).includes('rsh') && k({}).includes('n') && k({}).includes('rhoMa'));
  assert.ok(k({ swM: 'simandoux' }).includes('rsh') && !k({ swM: 'simandoux' }).includes('n'));
  assert.ok(k({ porM: 'wyllie' }).includes('dtMa') && !k({ porM: 'wyllie' }).includes('rhoMa'));
});

test('ranges of zero leave the settings alone; shifted values stay physical', () => {
  const p = Object.assign(P.defaults({}), { grMin: 50, grMax: 55, cS: .98 }), list = S.inputs([p]);
  assert.deepEqual(S.shifted(p, list, {}), p);
  const q = S.shifted(p, list, { grMin: 10, cS: .05, rw: -20 }); assert.equal(q.grMax, 61); assert.equal(q.cS, 1); near(q.rw, p.rw * .8);
});

test('random offsets repeat with the seed, stay inside the range, and have the right shape', () => {
  const list = [{ k: 'm' }], a = S.draws(list, { m: .1 }, 'tri', 2000, 1), b = S.draws(list, { m: .1 }, 'tri', 2000, 1);
  assert.deepEqual(a, b); assert.notDeepEqual(a, S.draws(list, { m: .1 }, 'tri', 2000, 2));
  assert.ok(a.every(o => Math.abs(o.m) <= .1));
  near(S.offset(0, 2, 'tri'), -2); near(S.offset(.5, 2, 'tri'), 0); near(S.offset(1, 2, 'tri'), 2); near(S.offset(.125, 2, 'tri'), -1); near(S.offset(.25, 2, 'uni'), -1);
  const half = x => x.filter(o => Math.abs(o.m) < .05).length / x.length;
  near(half(a), .75, .03); near(half(S.draws(list, { m: .1 }, 'uni', 2000, 1)), .5, .03);
});

test('P90 is the low figure', () => {
  const v = Array.from({ length: 101 }, (_, i) => i); assert.deepEqual(S.percentiles(P, v), { p90: 10, p50: 50, p10: 90 });
});

// A rough made-up well with NaN gaps, a bad-hole stretch, a depth gap and two zones with own settings.
function rough(unit) {
  const rnd = S.random(7), n = 600, step = unit === 'm' ? .1524 : .5, depth = new Float64Array(n), c = {};
  ['GR', 'RT', 'RHOB', 'NPHI', 'CALI', 'BS', 'DRHO'].forEach(k => c[k] = new Float64Array(n));
  for (let i = 0; i < n; i++) {
    depth[i] = 1000 + i * step + (i > 300 ? 40 : 0); c.GR[i] = 15 + 120 * rnd(); c.RT[i] = Math.pow(10, 2.5 * rnd()); c.RHOB[i] = 2.1 + .5 * rnd(); c.NPHI[i] = .05 + .3 * rnd();
    c.BS[i] = 8.5; c.CALI[i] = 8.5 + (i % 90 < 8 ? 3 : 0); c.DRHO[i] = .08 + (i % 77 === 0 ? .3 : 0);
    if (i % 41 === 0) c.GR[i] = NaN; if (i % 53 === 0) c.RT[i] = NaN; if (i % 67 === 0) c.RHOB[i] = NaN;
  }
  const p = Object.assign(P.defaults(c), { bad: 1, rw: .08 }), a = depth[100], b = depth[250], d = depth[420];
  return run({ unit, depth, c, p, zones: [{ name: 'A', top: a, base: b, p: { cS: .4, rw: .2, swM: 'indonesia' } }, { name: 'B', top: b, base: d, p: { grMax: 100, cP: .12, bad: 0 } }, { name: 'empty', top: 5000, base: 5100, p: {} }] });
}

function sameAsPlain(w, scopes) {
  for (const scope of scopes) {
    const s = S.subset(w, logs(w), scope), ps = S.settings(w), list = S.inputs(ps), r = Object.fromEntries(list.map(x => [x.k, x.d]));
    assert.deepEqual(S.evaluate(P, s, ps), plain(w, scope));
    for (const off of [...S.tornadoCases(list, r), ...S.draws(list, r, 'tri', 5, 3)]) {
      const moved = ps.map(p => S.shifted(p, list, off));
      // the same shifted settings, run the plain way over the whole well
      const calc = P.compute(logs(w), i => moved[w.pick[i]]), z = w.zones[scope];
      const t = P.summary(w.depth, w.h, calc, z ? z.top : -Infinity, z ? z.base - 1e-6 : Infinity);
      assert.deepEqual(S.evaluate(P, s, moved), { pay: t.pay, hpt: t.hpt });
    }
    const o = S.compute(P, s, ps);
    for (const k of ['cV', 'cP', 'cS']) {
      const sweep = S.sweeper(s, o, w, scope, k);
      for (const x of [0, .05, .1, .3, .5, .75, 1]) {
        const copy = { ...w, p: { ...w.p }, zones: w.zones.map(z => ({ ...z, p: { ...z.p } })) };
        if (scope >= 0) copy.zones[scope].p[k] = x; else copy.p[k] = x; // what dragging does
        assert.equal(sweep(x), plain(copy, scope).pay, `${k}=${x} scope ${scope}`);
      }
    }
    run(w);
  }
}
for (const unit of ['ft', 'm']) test(`fast results equal plain P.compute runs, zones and bad hole included (${unit})`, () => sameAsPlain(rough(unit), [-1, 0, 1, 2]));

test('one sample and an empty zone do not break anything', () => {
  const c = { GR: f(20), RHOB: f(2.32), RT: f(40) }, p = Object.assign(P.defaults(c), { grMin: 20, grMax: 120, porM: 'density' });
  const w = run({ unit: 'ft', depth: f(10), c, p, zones: [{ name: 'x', top: 90, base: 99, p: {} }] });
  assert.deepEqual(S.evaluate(P, S.subset(w, logs(w), -1), S.settings(w)), { pay: 0, hpt: 0 });
  assert.equal(S.subset(w, logs(w), 0).n, 0); assert.deepEqual(S.evaluate(P, S.subset(w, logs(w), 0), S.settings(w)), { pay: 0, hpt: 0 });
});

const DATA = (process.env.OPENHOLE_CLASS || 'none') + '/';
test('class well 121-1: LithoQuant answer, and fast results equal plain runs', { skip: !fs.existsSync(DATA) && 'class data not on this computer' }, () => {
  const x = L.toWell(fs.readFileSync(DATA + '01_LAS/121-1.las', 'utf8'), '121-1.las'), c = {};
  for (const [r, name] of Object.entries(x.roles)) { const k = x.curves.find(q => q.name === name); if (k) c[r] = k.data; }
  const p = Object.assign(P.setRock(P.defaults(c), 'limestone'), { grMin: 15, grMax: 75, rw: .1423 });
  const zones = L.readZones(fs.readFileSync(DATA + '07_Marker/121-1_zones.csv', 'utf8'), x.unit, x.depth[x.depth.length - 1]).map(z => ({ ...z, p: {} }));
  const w = run({ unit: x.unit, depth: x.depth, c, p, zones }), s = S.subset(w, logs(w), -1), now = S.evaluate(P, s, S.settings(w));
  near(now.pay, 306.5); assert.deepEqual(now, plain(w, -1));
  zones[0].p = { cS: .4 }; run(w); sameAsPlain(w, [-1, 0]);
});
