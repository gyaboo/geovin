const test = require('node:test'), assert = require('node:assert/strict'), S = require('../js/surfaces.js'), I = require('../js/import.js'), P = require('../js/petro.js');
const near = (a, b, t) => assert.ok(Math.abs(a - b) <= t, a + ' is not ' + b);
const z = (i, j) => 1000 + 2 * i + 5 * j;
test('IRAP classic: x runs first from the south west, holes stay empty', () => {
  let s = '-996 4 25 50\n100 200 0 150\n5 0 100 0\n0 0 0 0 0 0 0\n'; for (let j = 0; j < 4; j++) for (let i = 0; i < 5; i++) s += (i === 4 && j === 3 ? '9999900.0' : z(i, j)) + ' ';
  const g = S.read('Top_A.irap', s); assert.equal(g.name, 'Top A'); near(S.at(g, 125, 50), z(1, 1), 1e-3); near(S.at(g, 137.5, 75), 1000 + 3 + 7.5, 1e-3); assert.ok(isNaN(S.at(g, 199, 149))); assert.ok(isNaN(S.at(g, 99, 0))); near(S.at(g, 200, 0), z(4, 0), 1e-3);
  assert.throws(() => S.read('x', s.slice(0, 90)), /cut short/);
});
test('a turned grid is read along its own axes', () => {
  let s = '-996 4 25 50\n0 1 0 1\n5 90 100 0\n0 0 0 0 0 0 0\n'; for (let j = 0; j < 4; j++) for (let i = 0; i < 5; i++) s += z(i, j) + ' ';
  const g = S.read('a', s); near(S.at(g, 100 - 50, 25), z(1, 1), 1e-3); // a quarter turn to the left: x of the grid points north, y points west
});
test('ZMAP+: columns from north to south', () => {
  let s = '! made up\n@Top B, GRID, 4\n15, 1E+30, , 7, 1\n4, 5, 100, 200, 0, 150\n0, 0, 0\n@\n'; for (let i = 0; i < 5; i++) { for (let j = 3; j >= 0; j--) s += String(i === 0 && j === 3 ? '0.1000000E+31' : z(i, j)).padStart(15); s += '\n'; }
  const g = S.read('f.dat', s); assert.equal(g.name, 'Top B'); near(S.at(g, 150, 100), z(2, 2), 1e-3); assert.ok(isNaN(S.at(g, 101, 149)));
});
test('fault sticks are split at 999 lines, and other tables are left alone', async () => {
  const f = S.read('Main_F.txt', '1 2 -3\n2 3 -9\n999.0 999.0 999.0\n4 5 -3\n5 6 -9\n6 7 -12\n'); assert.deepEqual(f.sticks.map(k => k.length), [2, 3]);
  assert.equal(S.read('log.txt', 'DEPT GR RHOB\n1 2 3\n'), null); assert.equal(S.read('t.csv', '1,2,3,4\n5,6,7,8\n'), null);
  const r = await I.read('F.txt', new TextEncoder().encode('1 2 -3\n2 3 -9\n\n4 5 -3\n5 6 -9\n').buffer); assert.equal(r[0].kind, 'sticks');
});
test('a .dev file gives the position and kelly bushing of its well', async () => {
  const t = '# Well Name : A-1\n# Well Head X-Coordinate: 1000.0, ft\n# Well Head Y-Coordinate: 2000.0, ft\n# Depth (Z, TVD) are given in ft\n  MD X Y Z TVD DX DY AZIM INCL DLS\n# ====\n 0 1000 2000 100 0 0 0 0 0 0\n 500 1000 2000 -400 500 0 0 0 0 0\n';
  const h = S.head(t); near(h.x, 304.8, 1e-6); near(h.y, 609.6, 1e-6); near(h.kb, 30.48, 1e-6); near(h.feet, .3048, 1e-12);
  const r = (await I.read('A-1.dev', new TextEncoder().encode(t).buffer))[0]; assert.equal(r.kind, 'survey'); assert.equal(r.unit, 'ft'); near(r.head.x, 304.8, 1e-6);
});
test('finished curves are used only when the raw log is missing', () => {
  const depth = [1, 2, 3], c = { depth, VSHF: [.1, .2, .9], PHIF: [.2, .02, .2], SWF: [.3, .3, .3] }, p = Object.assign(P.defaults({ depth }), { cV: .5, cP: .08, cS: .6 });
  const o = P.compute(c, () => p); near(o.PHIE[0], .2, 1e-12); assert.deepEqual([...o.RES], [1, 0, 0]); assert.deepEqual([...o.PAY], [1, 0, 0]);
  const q = P.compute(Object.assign({}, c, { RHOB: [NaN, 2.3, 2.3], GR: [50, 50, 50] }), () => p); assert.ok(isNaN(q.PHIE[0]), 'no mixing of the two');
  const f = P.compute(Object.assign({}, c, { RHOB: [2.3, 2.3, 2.3], GR: [50, 50, 50] }), () => Object.assign({}, p, { vF: 'file', pF: 'file' })); assert.deepEqual([f.PHIE[0], f.VSH[2]], [.2, .9]);
});
