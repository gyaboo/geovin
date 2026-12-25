'use strict';
const test = require('node:test'), assert = require('node:assert');
const L = require('../js/las.js'), P = require('../js/petro.js'), S = require('../js/pages/sure.js');

const head = (curves, more) => '~V\nVERS. 2.0 :\n' + (more || '') + '~W\nNULL. -999.25 :\nWELL. A1 :\n~C\n' + curves + '\n~A\n';
const three = 'DEPT.M :\nGR.GAPI :\nRT.OHMM :';
const data = (w, name) => Array.from(w.curves.find(c => c.name === name).data);

test('an empty value between commas stays empty', () => {
  const w = L.toWell(head(three) + '100,50,2\n101,,3\n102,60,4\n', 'a.las');
  assert.deepStrictEqual(data(w, 'GR'), [50, NaN, 60]);
  assert.deepStrictEqual(data(w, 'RT'), [2, 3, 4]);
});

test('decimal commas are not read as two values', () => {
  const w = L.toWell(head('DEPT.M :\nGR.GAPI :') + '100,5 45,2\n101,5 46,2\n', 'a.las');
  assert.deepStrictEqual(Array.from(w.depth), [100.5, 101.5]);
  assert.deepStrictEqual(data(w, 'GR'), [45.2, 46.2]);
});

test('LAS 3.0 log sections are read and core sections are left out', () => {
  const w = L.toWell('~Version\nVERS. 3.0 :\nDLM . COMMA :\n~Well\nWELL. A3 :\n~Log_Definition\nDEPT.M : d\nGR.GAPI : g\n~Core_Definition\nCDEPT.M :\n~Log_Data | Log_Definition\n100,50\n101,51\n~Core_Data\n100\n', 'a.las');
  assert.deepStrictEqual(w.curves.map(c => c.name), ['GR']);
  assert.deepStrictEqual(data(w, 'GR'), [50, 51]);
});

test('LAS 1.2 well name, a missing depth unit, depth only, DRHO in kg/m3', () => {
  assert.strictEqual(L.toWell('~V\nVERS. 1.2 :\n~W\nWELL.   WELL: ANY 9-16\n~C\nDEPT.M :\nGR. :\n~A\n1 2\n2 3\n', 'x.las').name, 'ANY 9-16');
  assert.match(L.toWell(head('DEPT. :\nGR. :') + '1 2\n2 3\n', 'x.las').notes.join(), /no depth unit/);
  assert.throws(() => L.toWell(head('DEPT.M :') + '1\n2\n', 'x.las'), /no logs/);
  const w = L.toWell(head('DEPT.M :\nDRHO.K/M3 :') + '1 20\n2 -30\n', 'x.las');
  assert.ok(Math.abs(data(w, 'DRHO')[1] + .03) < 1e-12);
});

test('neutron and density shale volume needs no GR, so those samples still count', () => {
  const depth = Float64Array.from([1, 2, 3]), p = P.defaults({ depth, RHOB: depth, NPHI: depth });
  p.vshM = 'nd';
  const w = { depth, h: Float64Array.from([1, 1, 1]), pick: new Int16Array(3), zones: [], p, calc: { BAD: new Float64Array(3) } };
  const c = { depth, GR: Float64Array.from([20, NaN, 30]), RT: Float64Array.from([10, 10, 10]) };
  assert.strictEqual(S.subset(w, c, -1).n, 3);
  p.vshM = 'linear';
  assert.strictEqual(S.subset(w, c, -1).n, 2);
});
