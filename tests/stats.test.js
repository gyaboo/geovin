'use strict';
const test = require('node:test'), assert = require('node:assert/strict');
const S = require('../js/pages/stats.js');
const close = (a, b, e = 1e-9) => assert.ok(Math.abs(a - b) <= e, a + ' is not ' + b);

test('summary of 1 2 3 4 10 by hand', () => {
  // mean 4, deviations -3 -2 -1 0 6: squares 50, cubes 180
  const d = S.describe([1, 2, 3, 4, 10, NaN]);
  assert.equal(d.n, 5); assert.equal(d.missing, 1);
  close(d.min, 1); close(d.max, 10); close(d.mean, 4); close(d.median, 3);
  close(d.sd, Math.sqrt(12.5)); close(d.cv, Math.sqrt(12.5) / 4);
  close(d.skew, 5 / 12 * 180 / Math.pow(12.5, 1.5));
});
test('median of an even count and geometric mean', () => {
  const d = S.describe([1, 10, 100, 1000]);
  close(d.median, 55); close(d.gmean, Math.pow(10, 1.5));
  const z = S.describe([0, -5, 100]); assert.equal(z.positive, 1); close(z.gmean, 100);
});
test('empty, one sample, two samples, all equal', () => {
  const e = S.describe([NaN, NaN]); assert.equal(e.n, 0); assert.equal(e.missing, 2); assert.ok(isNaN(e.mean) && isNaN(e.sd));
  assert.equal(S.describe([1, 2], []).n, 0);
  const o = S.describe([7]); close(o.median, 7); assert.ok(isNaN(o.sd) && isNaN(o.skew) && isNaN(o.cv));
  assert.ok(isNaN(S.describe([1, 3]).skew));
  const c = S.describe([.1, .1, .1]); close(c.sd, 0); assert.ok(isNaN(c.skew));
});
test('zones take top, leave base; an empty zone is empty', () => {
  const g = S.groups({ depth: [1000, 1000.5, 1001, 1001.5], zones: [{ name: 'A', top: 1000, base: 1001 }, { name: 'none', top: 5, base: 9 }] });
  assert.deepEqual(g.map(x => x.idx), [[0, 1], [], [0, 1, 2, 3]]);
  assert.equal(g[2].zone, -1);
});
test('classes and frequency', () => {
  const data = [0, 1, 2, 3, 4, NaN], e = S.edges(data, 4);
  assert.deepEqual(e, [0, 1, 2, 3, 4]);
  const f = S.frequency(data, [0, 1, 2, 3, 4, 5], e);
  assert.deepEqual(f.rows.map(r => r.count), [1, 1, 1, 2]); assert.equal(f.total, 5);
  close(f.rows[3].p, .4); close(f.rows[3].cum, 1);
  assert.deepEqual(S.edges([5, 5], 2), [4.5, 5, 5.5]);
  assert.equal(S.edges([NaN], 3), null);
});
test('log classes leave out values at or below zero', () => {
  const e = S.edges([0, 1, 10, 100], 2, true);
  close(e[0], 1); close(e[1], 10); close(e[2], 100);
  assert.equal(S.frequency([0, 1, 10, 100], [0, 1, 2, 3], e).total, 3);
});
test('correlation', () => {
  const x = [1, 2, 3, 4], idx = [0, 1, 2, 3];
  close(S.correlation(x, [2, 4, 6, 8], idx).r, 1);
  close(S.correlation(x, [8, 6, 4, 2], idx).r, -1);
  // x dev -1.5 -.5 .5 1.5, y 1 3 2 4 dev -1.5 .5 -.5 1.5: sum 4, both squares 5
  const c = S.correlation(x, [1, 3, 2, 4], idx); close(c.r, .8); close(c.r2, .64);
  close(S.correlation(x, [10, 100, 1000, 10000], idx, false, true).r, 1);
  assert.equal(S.correlation(x, [1, NaN, NaN, 2], idx).n, 2);
  assert.ok(isNaN(S.correlation(x, [1, 1, 1, 1], idx).r));
});
test('csv quotes and blanks', () => { assert.equal(S.csv([['a,b', NaN, 2]]), '"a,b",,2'); });
