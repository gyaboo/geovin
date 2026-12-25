'use strict';
const test = require('node:test'), assert = require('node:assert/strict');
const F = require('../js/pages/facies.js');
const lim = { shale: .5, shaly: .25, tight: .08 };

test('rules in order: pay, shale, tight, shaly sand, reservoir', () => {
  const c = { PAY: [1, 0, 0, 0, 0, NaN, 0], VSH: [.3, .7, .1, .3, .1, NaN, .1], PHIE: [.2, .2, .05, .2, .2, .2, NaN] };
  assert.deepEqual(Array.from(F.rules(c, lim)), [5, 1, 3, 2, 4, NaN, NaN]);
});
test('k-means separates two groups, numbers them by GR, same every run', () => {
  const gr = [100, 20, 101, 21, 99, 19, NaN], rho = [2.55, 2.2, 2.56, 2.21, 2.54, 2.19, 2.3];
  const a = F.kmeans([gr, rho], [false, false], 2, gr);
  assert.deepEqual(Array.from(a.labels), [2, 1, 2, 1, 2, 1, NaN]); assert.equal(a.k, 2); assert.equal(a.n, 6);
  assert.deepEqual(F.kmeans([gr, rho], [false, false], 2, gr).labels, a.labels);
});
test('k-means: log10 curves drop values at or below zero; too few samples', () => {
  const rt = [1, 1.1, 100, 110, 0], gr = [1, 1, 1, 1, 1];
  const a = F.kmeans([rt, gr], [true, false], 2, rt);
  assert.deepEqual(Array.from(a.labels), [1, 1, 2, 2, NaN]);
  assert.equal(F.kmeans([[1], [2]], [false, false], 3, [1]).k, 0);
  assert.equal(F.kmeans([[NaN, NaN], [1, 2]], [false, false], 2, [1, 2]).k, 0);
});
test('k-means fitted on a thinned long log still labels every sample', () => {
  const x = Float64Array.from({ length: 1000 }, (_, i) => (i % 300 < 150 ? 1 : 9) + (i % 7) / 100);
  const a = F.kmeans([x, x], [false, false], 2, x, 100);
  assert.ok(a.labels.every((v, i) => v === (i % 300 < 150 ? 1 : 2)));
});
test('class curve: whole numbers only', () => {
  assert.deepEqual(F.classValues([NaN, 3, 1, 3]), [1, 3]);
  assert.equal(F.classValues([1, 1.5]), null);
  assert.equal(F.classValues([NaN]), null);
  assert.equal(F.classValues(Array.from({ length: 30 }, (_, i) => i)), null);
  assert.deepEqual(Array.from(F.fromValues([3, 1, NaN], [1, 3])), [2, 1, NaN]);
});
test('class table by hand, in feet or metres alike', () => {
  const depth = [10, 11, 12, 13], h = [.5, 1, 1, .5], lab = [1, 1, 2, NaN];
  const t = F.table(depth, h, lab, [1, 2, 3], { gr: [30, 60, 90, 50], sw: [NaN, .4, 1, 1] }, -Infinity, Infinity);
  assert.equal(t.total, 2.5); assert.equal(t.rows[0].thick, 1.5); assert.equal(t.rows[0].share, .6);
  assert.equal(t.rows[0].mean.gr, 50); assert.equal(t.rows[0].mean.sw, .4);
  assert.equal(t.rows[2].thick, 0); assert.equal(t.rows[2].share, 0); assert.ok(isNaN(t.rows[2].mean.gr));
  assert.equal(F.table(depth, h, lab, [1, 2], {}, 11, 12).total, 1);
  const none = F.table(depth, h, lab, [1], {}, 100, 200); assert.equal(none.total, 0); assert.ok(isNaN(none.rows[0].share));
});
