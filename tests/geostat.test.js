'use strict';
/* Checks against known truth: hand-solved systems, analytic variograms and fields built independently of the module. */
var test = require('node:test');
var assert = require('node:assert');
var G = require('../js/geostat.js');

function close(a, b, tol, msg) { assert.ok(Math.abs(a - b) <= tol, (msg || '') + ' got ' + a + ', expected ' + b + ' +- ' + tol); }
function grid(nx, ny, nk, dx, dy, dz, act) { return { nx: nx, ny: ny, nk: nk, dx: dx, dy: dy, dz: dz, act: act || null }; }
/* independent random numbers for the test (Park-Miller) */
function lcg(seed) { var s = seed; return function () { s = s * 48271 % 2147483647; return s / 2147483647; }; }
function normals(n, seed) {
  var r = lcg(seed), out = [];
  while (out.length < n) out.push(Math.sqrt(-2 * Math.log(r())) * Math.cos(2 * Math.PI * r()));
  return out;
}
var NORMAL = normals(20000, 7);
/* semivariance of a gridded field at a cell offset */
function semi(a, g, di, dj, dk) {
  var s = 0, n = 0, i, j, k;
  for (k = 0; k + dk < g.nk; k++) for (j = Math.max(0, -dj); j < g.ny - Math.max(0, dj); j++) for (i = Math.max(0, -di); i < g.nx - Math.max(0, di); i++) {
    var d = a[((k + dk) * g.ny + j + dj) * g.nx + i + di] - a[(k * g.ny + j) * g.nx + i];
    s += d * d; n++;
  }
  return s / n / 2;
}
function spherical(h, range) { var r = h / range; return r >= 1 ? 1 : 1.5 * r - 0.5 * r * r * r; }
function columns(g, list, value) { // one well per [i, j], all layers
  var data = [];
  list.forEach(function (w) { for (var k = 0; k < g.nk; k++) data.push({ id: (k * g.ny + w[1]) * g.nx + w[0], v: value(w[0], w[1], k) }); });
  return data;
}
function share(codes, c) { var n = 0, m = 0; codes.forEach(function (x) { if (x !== 255) { m++; if (x === c) n++; } }); return n / m; }

test('rng is reproducible and uniform', function () {
  var a = G.rng(3), b = G.rng(3), c = G.rng(4), sum = 0, diff = false;
  for (var i = 0; i < 20000; i++) { var x = a(); assert.strictEqual(x, b()); if (x !== c()) diff = true; assert.ok(x > 0 && x < 1); sum += x; }
  assert.ok(diff);
  close(sum / 20000, 0.5, 0.01);
});

test('model: ranges, azimuth, nugget', function () {
  var m = G.model({ type: 'spherical', major: 1000, minor: 200, vert: 10, azimuth: 45, nugget: 0.2 }), d = Math.SQRT1_2;
  assert.strictEqual(m(0, 0, 0), 1);
  close(m(1e-6, 0, 0), 0.8, 1e-6);
  close(m(500 * d, 500 * d, 0), 0.8 * (1 - 0.6875), 1e-9, 'half the major range, north-east');
  close(m(100 * d, -100 * d, 0), 0.8 * (1 - 0.6875), 1e-9, 'half the minor range, south-east');
  close(m(0, 0, 5), 0.8 * (1 - 0.6875), 1e-9, 'half the vertical range');
  close(G.model({ type: 'exponential', major: 300 })(300, 0, 0), Math.exp(-3), 1e-9);
  close(G.model({ type: 'gaussian', major: 300 })(0, 300, 0), 0.999 * Math.exp(-3), 1e-9);
});

test('kriging matches a hand-solved two-point system', function () {
  // cells 100 m apart, spherical range 200 m: rho(100) = 0.3125, rho(200) = 0
  var g = grid(3, 1, 1, 100, 100, 1), data = [{ id: 0, v: 12 }, { id: 1, v: 15 }], v = { major: 200 };
  var sk = G.krige(g, data, v, { kind: 'simple', mean: 10, clamp: false });
  var w1 = -0.3125 * 0.3125 / (1 - 0.3125 * 0.3125), w2 = 0.3125 / (1 - 0.3125 * 0.3125);
  close(sk.value[2], 10 + w1 * 2 + w2 * 5, 1e-5);
  close(sk.variance[2], 1 - w2 * 0.3125, 1e-6);
  var ok = G.krige(g, data, v); // weights 3/11 and 8/11, Lagrange multiplier -0.5
  close(ok.value[2], (3 * 12 + 8 * 15) / 11, 1e-5);
  close(ok.variance[2], 1 - 8 / 11 * 0.3125 + 0.5, 1e-6);
  assert.strictEqual(G.krige(g, data, v, { kind: 'simple', mean: 10 }).value[2], 12, 'clamped to the data range');
});

test('kriging is exact at data and returns to mean and sill far away', function () {
  var g = grid(60, 10, 2, 50, 50, 2), data = [{ id: 0, v: 0.1 }, { id: 3 * 60 + 2, v: 0.25 }, { id: 600 + 60 + 4, v: 0.16 }];
  ['spherical', 'exponential', 'gaussian'].forEach(function (type) {
    var r = G.krige(g, data, { type: type, major: 300, vert: 4 }, { kind: 'simple', sill: 4 });
    data.forEach(function (d) { assert.strictEqual(r.value[d.id], Math.fround(d.v)); assert.strictEqual(r.variance[d.id], 0); });
    close(r.value[59], 0.17, 1e-6, type);
    close(r.variance[59], 4, 1e-4, type);
    assert.ok(r.variance[1] < 4);
  });
  assert.strictEqual(G.krige(g, [], {}), null);
});

test('kriging uses all wells, not only the layers of the nearest one', function () {
  // two wells of 40 layers, long vertical range: the 16 nearest data alone would all come from one well
  var g = grid(41, 1, 40, 50, 50, 1), data = columns(g, [[0, 0], [40, 0]], function (i) { return i ? 3 : 1; });
  var r = G.krige(g, data, { major: 3000, vert: 200 }), row = 20 * 41, i;
  close(r.value[row + 20], 2, 1e-5, 'half way');
  for (i = 1; i <= 40; i++) assert.ok(r.value[row + i] >= r.value[row + i - 1] - 1e-6 && r.value[row + i] - r.value[row + i - 1] < 0.2, 'no jump at ' + i);
});

test('normal score round trip, ties, weights, bounds', function () {
  var vals = [3, 1, 4, 1, 5, 9, 2, 6], ns = G.normalScore(vals);
  vals.forEach(function (x) { close(ns.back(ns.fwd(x)), x, 1e-12); });
  assert.strictEqual(ns.values.length, 7);
  close(ns.scores[0], -1.1503494, 1e-6, 'two tied values: middle of 0..2/8 is p = 0.125');
  assert.strictEqual(ns.back(-99), 1);
  assert.strictEqual(ns.back(99), 9);
  var big = G.normalScore(NORMAL);
  [-2, -0.5, 0, 1, 2.5].forEach(function (x) { close(big.fwd(x), x, 0.06); });
  close(G.normalScore([0, 10], [3, 1]).scores[0], -0.318639, 1e-5, 'weight 3 of 4: p = 0.375');
  assert.strictEqual(G.normalScore([2, 2]).fwd(2), 0);
});

/* moving average of white noise over L samples: the semivariance is min(h / L, 1) */
function movingAverage(n, L, r) {
  var e = [], out = [], i, j;
  for (i = 0; i < n + L; i++) e.push(Math.sqrt(-2 * Math.log(r())) * Math.cos(2 * Math.PI * r()));
  for (i = 0; i < n; i++) { var s = 0; for (j = 0; j < L; j++) s += e[i + j]; out.push(s / Math.sqrt(L)); }
  return out;
}

test('experimental variogram of fields with a known range', function () {
  var r = lcg(11), vert = [], east = [], i, k;
  for (i = 0; i < 100; i++) movingAverage(50, 8, r).forEach(function (v, k) { vert.push({ x: (i % 10) * 500, y: Math.floor(i / 10) * 500, z: k * 0.5, v: v }); });
  var e = G.experimental(vert, { dir: 'vertical', lag: 0.5, nlags: 12 });
  assert.strictEqual(e.capped, false);
  e.forEach(function (p, m) { close(p.h, (m + 1) * 0.5, 1e-9); close(p.gamma, Math.min(p.h / 4, 1), 0.08, 'vertical h=' + p.h); });
  for (k = 0; k < 4; k++) for (i = 0; i < 40; i++) movingAverage(80, 10, r).forEach(function (v, x) { east.push({ x: x * 25, y: i * 100, z: k * 2, v: v }); });
  G.experimental(east, { dir: { azimuth: 90, tol: 1 }, lag: 25, nlags: 14, maxPairs: 1e9 }).forEach(function (p) { close(p.gamma, Math.min(p.h / 250, 1), 0.08, 'east h=' + p.h); });
  G.experimental(east, { dir: { azimuth: 0, tol: 1 }, lag: 100, nlags: 5, maxPairs: 1e9 }).forEach(function (p) { close(p.gamma, 1, 0.12, 'north h=' + p.h); });
  var thin = G.experimental(east, { dir: { azimuth: 90, tol: 1 }, lag: 25, nlags: 14, maxPairs: 100000 });
  assert.strictEqual(thin.capped, true);
  close(thin[3].gamma, 0.4, 0.08);
  close(G.variance(east), 1, 0.1);
  close(G.variance([{ v: 1 }, { v: 3 }]), 1, 1e-12);
});

test('experimental: 5000 points are capped and quick', function () {
  var r = lcg(5), pts = [];
  for (var i = 0; i < 5000; i++) pts.push({ x: r() * 4000, y: r() * 4000, z: 0, v: r() });
  var t = Date.now(), e = G.experimental(pts, { lag: 100 });
  assert.ok(e.capped && Date.now() - t < 2000);
});

test('fit recovers a known model', function () {
  ['spherical', 'exponential', 'gaussian'].forEach(function (type) {
    var pts = [];
    for (var m = 1; m <= 12; m++) {
      var h = 50 * m, r = h / 320, f = type === 'spherical' ? spherical(h, 320) : type === 'exponential' ? 1 - Math.exp(-3 * r) : 1 - Math.exp(-3 * r * r);
      pts.push({ h: h, gamma: 2 * (0.15 + 0.85 * f), n: 100 });
    }
    var out = G.fit(pts, type, 2);
    close(out.range, 320, 3, type);
    close(out.nugget, 0.15, 0.01, type);
    assert.ok(out.error < 0.005);
  });
  assert.strictEqual(G.fit([{ h: 1, gamma: 1, n: 3 }, { h: 2, gamma: 1, n: 3 }], 'spherical', 1), null);
});

/* Tolerance 0.1 on the semivariance: with 12 neighbours SGS comes out up to about 0.08 too continuous near half the
   minor range (screening by the limited neighbourhood). */
test('unconditional SGS: mean, variance and anisotropic variogram (azimuth 45)', function () {
  var g = grid(100, 100, 1, 20, 20, 1), v = { major: 500, minor: 150, vert: 5, azimuth: 45 }, seeds = 12;
  var lags = [2, 5, 10], maj = [0, 0, 0], min = [0, 0, 0], mean = 0, vari = 0, step = 20 * Math.SQRT2;
  for (var s = 1; s <= seeds; s++) {
    var a = G.run(G.sgs(g, [], v, { seed: s, values: NORMAL })), sum = G.summary(a);
    mean += sum.mean / seeds; vari += sum.sd * sum.sd / seeds;
    lags.forEach(function (m, q) { maj[q] += semi(a, g, m, m, 0) / seeds; min[q] += semi(a, g, m, -m, 0) / seeds; });
  }
  close(mean, 0, 0.08, 'mean');
  close(vari, 1, 0.1, 'variance');
  lags.forEach(function (m, q) {
    close(maj[q], spherical(m * step, 500), 0.1, 'major h=' + m * step);
    close(min[q], spherical(m * step, 150), 0.1, 'minor h=' + m * step);
  });
});

test('unconditional SGS: vertical variogram', function () {
  var g = grid(30, 30, 40, 50, 50, 1), v = { major: 200, minor: 200, vert: 8 }, lags = [1, 2, 4, 8], got = [0, 0, 0, 0];
  for (var s = 1; s <= 4; s++) {
    var a = G.run(G.sgs(g, [], v, { seed: s, values: NORMAL }));
    lags.forEach(function (m, q) { got[q] += semi(a, g, 0, 0, m) / 4; });
  }
  lags.forEach(function (m, q) { close(got[q], spherical(m, 8), 0.08, 'vertical h=' + m); });
});

test('conditional SGS follows the simple kriging mean and variance', function () {
  var g = grid(21, 21, 1, 50, 50, 1), mid = 10 * 21 + 10, N = 600, at = [mid + 2, mid + 6, mid + 10], sum = [0, 0, 0], sq = [0, 0, 0];
  for (var s = 1; s <= N; s++) {
    var a = G.run(G.sgs(g, [{ id: mid, v: 2 }], { major: 400 }, { seed: s, values: NORMAL }));
    assert.strictEqual(a[mid], 2);
    at.forEach(function (id, q) { sum[q] += a[id]; sq[q] += a[id] * a[id]; });
  }
  [100, 300, 500].forEach(function (h, q) {
    var rho = 1 - spherical(h, 400), m = sum[q] / N;
    close(m, 2 * rho, 0.16, 'mean at ' + h);
    close(sq[q] / N - m * m, 1 - rho * rho, 0.18, 'variance at ' + h);
  });
});

test('SGS: data, reproducibility, inactive cells, trend, degenerate input', function () {
  var act = new Uint8Array(40 * 30 * 5).fill(1), i;
  for (i = 0; i < act.length; i += 7) act[i] = 0;
  var g = grid(40, 30, 5, 50, 50, 2, act), v = { major: 500, minor: 300, vert: 6, nugget: 0.1 };
  var data = columns(g, [[3, 4], [30, 20], [15, 25]], function (i, j, k) { return 0.1 + 0.001 * (i + j + k); });
  var a = G.run(G.sgs(g, data, v, { seed: 9 })), b = G.run(G.sgs(g, data, v, { seed: 9 })), c = G.run(G.sgs(g, data, v, { seed: 10 }));
  assert.deepStrictEqual(a, b);
  assert.notDeepStrictEqual(a, c);
  var lo = Math.min.apply(null, data.filter(function (d) { return act[d.id]; }).map(function (d) { return d.v; }));
  var hi = Math.max.apply(null, data.filter(function (d) { return act[d.id]; }).map(function (d) { return d.v; }));
  for (i = 0; i < a.length; i++) {
    if (!act[i]) assert.ok(isNaN(a[i])); else assert.ok(a[i] >= Math.fround(lo) && a[i] <= Math.fround(hi));
  }
  data.forEach(function (d) { if (act[d.id]) assert.strictEqual(a[d.id], Math.fround(d.v)); });
  var one = G.run(G.sgs(g, [{ id: 1, v: 0.2 }], v));
  for (i = 0; i < one.length; i++) if (act[i]) assert.strictEqual(one[i], Math.fround(0.2));
  assert.strictEqual(G.run(G.sgs(g, [], v)), null);
  assert.strictEqual(G.run(G.sgs(g, [{ id: 0, v: 1 }], v)), null, 'a datum on a missing cell does not count');
  var progress = [];
  G.run(G.sgs(g, data, v), function (p) { progress.push(p); });
  assert.ok(progress.length > 1 && progress[progress.length - 1] === 1);
  progress.forEach(function (p, q) { assert.ok(p >= 0 && p <= 1 && (!q || p >= progress[q - 1])); });

  var t = grid(50, 50, 1, 20, 20, 1), trend = new Float32Array(2500);
  for (i = 0; i < 2500; i++) trend[i] = 0.1 + 0.2 * (i % 50) / 49; // rises eastwards
  var well = [], r = lcg(3);
  for (i = 0; i < 60; i++) { var id = Math.floor(r() * 2500); well.push({ id: id, v: trend[id] + 0.01 * NORMAL[i] }); }
  var f = G.run(G.sgs(t, well, { major: 200 }, { trend: trend, seed: 2 })), err = 0;
  for (i = 0; i < 2500; i++) err += Math.abs(f[i] - trend[i]) / 2500;
  assert.ok(err < 0.02, 'trend error ' + err);
});

test('SIS: shares and longer continuity along the azimuth', function () {
  var g = grid(100, 100, 2, 20, 20, 2), v = { major: 600, minor: 150, vert: 6, azimuth: 45 };
  [[0.3, 0.7], [0.2, 0.3, 0.5]].forEach(function (targets) {
    var facies = targets.map(function (p, c) { return { code: c, share: p, v: v }; });
    for (var s = 1; s <= 4; s++) {
      var a = G.run(G.sis(g, [], facies, { seed: s }));
      targets.forEach(function (p, c) { close(share(a, c), p, 0.03, 'facies ' + c + ' seed ' + s); });
      var sand = Array.from(a, function (x) { return x === 0 ? 1 : 0; }), m = 5;
      var along = semi(sand, g, m, m, 0), across = semi(sand, g, m, -m, 0);
      assert.ok(along < 0.65 * across, 'along ' + along + ' across ' + across);
    }
  });
  var mixed = G.run(G.sis(g, [], [{ code: 3, share: 0.4, v: v }, { code: 8, share: 0.6, v: { major: 300, type: 'exponential' } }], { seed: 1 }));
  close(share(mixed, 3), 0.4, 0.03);
});

test('facies: data, local proportions, degenerate input', function () {
  var act = new Uint8Array(30 * 30 * 4).fill(1); act[5] = 0; act[1000] = 0;
  var g = grid(30, 30, 4, 50, 50, 2, act), v = { major: 400, vert: 6 };
  var facies = [{ code: 1, share: 0.4, v: v }, { code: 2, share: 0.6, v: v }];
  var data = columns(g, [[2, 2], [25, 8], [10, 24]], function (i, j, k) { return i < 15 && k < 2 ? 1 : 2; });
  var a = G.run(G.sis(g, data, facies, { seed: 4 }));
  assert.deepStrictEqual(a, G.run(G.sis(g, data, facies, { seed: 4 })));
  assert.notDeepStrictEqual(a, G.run(G.sis(g, data, facies, { seed: 5 })));
  var ik = G.indicatorKrige(g, data, facies);
  data.forEach(function (d) { assert.strictEqual(a[d.id], d.v); assert.strictEqual(ik.codes[d.id], d.v); assert.strictEqual(ik.prob[d.v][d.id], 1); });
  assert.strictEqual(a[5], 255); assert.strictEqual(ik.codes[1000], 255); assert.ok(isNaN(ik.prob[1][5]));
  for (var id = 0; id < act.length; id++) if (act[id]) { assert.ok(a[id] === 1 || a[id] === 2); close(ik.prob[1][id] + ik.prob[2][id], 1, 1e-6); }
  // local proportions: facies 1 certain in the west half, absent in the east half
  var p1 = new Float32Array(act.length), p2 = new Float32Array(act.length);
  for (id = 0; id < act.length; id++) { p1[id] = id % 30 < 15 ? 1 : 0; p2[id] = 1 - p1[id]; }
  var b = G.run(G.sis(g, [], facies, { prob: { 1: p1, 2: p2 } }));
  for (id = 0; id < act.length; id++) if (act[id]) assert.strictEqual(b[id], id % 30 < 15 ? 1 : 2);
  // all data in one facies, one datum, no data
  var same = data.map(function (d) { return { id: d.id, v: 2 }; });
  var c = G.run(G.sis(g, same, facies, { seed: 1 }));
  close(share(c, 1), 0.4, 0.05);
  assert.strictEqual(G.run(G.sis(g, [{ id: 7, v: 1 }], facies))[7], 1);
  assert.strictEqual(share(G.indicatorKrige(g, [], facies).codes, 2), 1);
  assert.strictEqual(share(G.run(G.sis(g, [], [{ code: 7, share: 1, v: v }])), 7), 1);
  assert.throws(function () { G.run(G.sis(g, [{ id: 0, v: 9 }], facies)); });
});

test('proportions, clean, declus, quantiles, summary', function () {
  var g = grid(3, 1, 4, 10, 10, 1);
  var vpc = G.proportions([{ id: 0, v: 1 }, { id: 1, v: 1 }, { id: 2, v: 2 }, { id: 9, v: 2 }], g, [1, 2], { min: 2 });
  close(vpc.share[1][0], 2 / 3, 1e-6);
  assert.deepStrictEqual(Array.from(vpc.count), [3, 0, 0, 1]);
  for (var k = 0; k < 4; k++) close(vpc.share[1][k] + vpc.share[2][k], 1, 1e-6);
  close(vpc.share[2][3], 0.5, 1e-6, 'one datum in the layer: widened until two are found (layers 0..3 hold 2 of code 2 in 4)');
  close(G.proportions([], g, [1, 2]).share[1][2], 0.5, 1e-9);
  var s = grid(5, 5, 1, 1, 1, 1), codes = new Uint8Array(25).fill(1); codes[12] = 2; codes[0] = 2;
  var out = G.clean(codes, s, { data: [{ id: 0 }] });
  assert.strictEqual(out[12], 1); assert.strictEqual(out[0], 2); assert.strictEqual(codes[12], 2);
  var w = G.declus([{ id: 0 }, { id: 1 }, { id: 2 }, { id: 24 }], grid(5, 5, 1, 100, 100, 1), 300);
  close(w[0], 2 / 3, 1e-9); close(w[3], 2, 1e-9);
  assert.deepStrictEqual(G.quantiles([4, 1, 3, 2, 5], [0, 0.5, 1]), [1, 3, 5]);
  var list = []; for (var i = 1; i <= 11; i++) list.push(i); list.push(NaN, 100);
  var act = new Uint8Array(13).fill(1); act[12] = 0;
  var u = G.summary(list, act);
  assert.strictEqual(u.n, 11); close(u.mean, 6, 1e-12); close(u.p10, 2, 1e-12); close(u.p90, 10, 1e-12); close(u.sd, Math.sqrt(10), 1e-12);
});

test('speed: 80,000 cells with 12 neighbours', function (t) {
  var g = grid(80, 50, 20, 50, 50, 2), v = { major: 1000, minor: 400, vert: 10, azimuth: 45 };
  var t0 = Date.now(); G.run(G.sgs(g, [], v, { values: NORMAL }));
  var t1 = Date.now(); G.run(G.sis(g, [], [{ code: 0, share: 0.4, v: v }, { code: 1, share: 0.6, v: v }]));
  var t2 = Date.now();
  t.diagnostic('sgs ' + (t1 - t0) + ' ms, sis ' + (t2 - t1) + ' ms');
  assert.ok(t1 - t0 < 4000 && t2 - t1 < 4000);
});
