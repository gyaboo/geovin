'use strict';
const test = require('node:test'), assert = require('node:assert');
const S = require('../js/pages/survey.js');
const near = (a, b, e) => assert.ok(Math.abs(a - b) <= (e || 1e-6), a + ' is not ' + b);

/* By hand: 0 deg at 1000, 30 deg at 1300, same azimuth. Dogleg 30 deg = 0.523599 rad.
   RF = 2/0.523599 * tan(15 deg) = 3.819719 * 0.267949 = 1.023491.
   dTVD = 300/2 * (1 + 0.866025) * RF = 279.9038 * 1.023491 = 286.479. North = 150 * 0.5 * RF = 76.762.
   This is a circle of radius 300/0.523599 = 572.958: TVD = R sin30 = 286.479, out = R (1 - cos30) = 76.762. */
const arc = [{ md: 1000, inc: 0, azi: 0 }, { md: 1300, inc: 30, azi: 0 }];

test('minimum curvature against the hand-worked arc, stations and between', () => {
  const at = S.path(arc);
  near(at(1000).tvd, 1000); near(at(1300).tvd, 1286.479, 1e-3); near(at(1300).north, 76.762, 1e-3);
  const R = 300 / (Math.PI / 6);
  near(at(1150).tvd, 1000 + R * Math.sin(Math.PI / 12)); near(at(1150).inc, 15);
});

test('vertical above the first station, straight on and flagged below the last', () => {
  const at = S.path(arc);
  near(at(500).tvd, 500); assert.equal(at(500).below, false);
  near(at(1400).tvd, 1286.479 + 100 * Math.cos(Math.PI / 6), 1e-3); assert.equal(at(1400).below, true);
});

test('MD and TVD rows: straight lines, last slope carried on, one station', () => {
  const at = S.path([{ md: 100, tvd: 100 }, { md: 200, tvd: 180 }]);
  near(at(150).tvd, 140); near(at(300).tvd, 260); assert.equal(at(300).below, true); near(at(150).inc, Math.acos(.8) * 180 / Math.PI);
  near(S.path([{ md: 100, tvd: 90 }])(150).tvd, 140);
  near(S.path([{ md: 100, inc: 60, azi: 0 }])(120).tvd, 110);
});

test('checkshot interpolation only inside its range', () => {
  const r = [{ md: 10, twt: 100 }, { md: 20, twt: 120 }];
  near(S.interp(r, 15, 'twt'), 110); near(S.interp(r, 20, 'twt'), 120);
  assert.ok(isNaN(S.interp(r, 9, 'twt'))); assert.ok(isNaN(S.interp(r, 21, 'twt')));
});

test('net pay vertical: 60 degree hole halves it', () => {
  const at = S.path([{ md: 0, inc: 60, azi: 45 }, { md: 100, inc: 60, azi: 45 }]);
  const d = Float64Array.from([10, 11, 12, 13]), h = Float64Array.from([1, 1, 1, 1]);
  const p = S.netPay(d, h, S.vertical(at, d, h), [1, 1, 0, NaN], -Infinity, Infinity);
  near(p.md, 2); near(p.tv, 1);
  assert.deepEqual(S.netPay(d, h, h, [1, 1, 1, 1], 50, 60), { md: 0, tv: 0 });
});

test('compute: feet well with a metre survey, TVDSS from kb, TWT', () => {
  const w = { unit: 'ft', kb: 30.48, depth: Float64Array.from([0, 1000, 2000]), calc: {}, ext: { survey: {
    survey: { unit: 'm', rows: [{ md: 0, tvd: 0 }, { md: 609.6, tvd: 304.8 }] },
    checkshot: { unit: 'ft', rows: [{ md: 0, twt: 0 }, { md: 1000, twt: 200 }] } } } };
  S.compute(w);
  near(w.calc.TVD[1], 500); near(w.calc.TVD[2], 1000); near(w.calc.TVDSS[1], 400);
  near(w.calc.TWT[1], 200); assert.ok(isNaN(w.calc.TWT[2]));
  const none = { depth: Float64Array.from([1]), calc: {}, ext: {} }; S.compute(none); assert.deepEqual(none.calc, {});
});

test('thin keeps both ends', () => {
  const r = Array.from({ length: 5001 }, (_, i) => ({ md: i }));
  const t = S.thin(r, 2000); assert.ok(t.length <= 2001); assert.equal(t[0].md, 0); assert.equal(t[t.length - 1].md, 5000);
});
