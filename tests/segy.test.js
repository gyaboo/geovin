const test = require('node:test'), assert = require('node:assert/strict'), G = require('../js/segy.js');
const made = (nIl = 5, nXl = 7, ns = 11) => { const data = new Float32Array(nIl * nXl * ns).map((_, i) => (i % 97) - 40); return { name: 'x', ns, dt: 4, nIl, nXl, il0: 100, xl0: 300, ilStep: 2, xlStep: 1, G: { c: [5000, 9000], ui: [0, 25], ux: [12.5, 0] }, data }; };
test('a written file reads back with the same grid, positions and samples', async () => {
  const o = made(), v = await G.open(new Blob([G.write(o)]));
  assert.deepEqual([v.nIl, v.nXl, v.il0, v.xl0, v.ilStep, v.ns, v.dt, v.is3d], [5, 7, 100, 300, 2, 11, 4, true]);
  assert.deepEqual(v.xy(2, 4), [5050, 9050]); assert.deepEqual(v.at(5050, 9050), [2, 4]);
  const s = await v.section('xl', 3); for (let a = 0; a < 5; a++) for (let i = 0; i < 11; i++) assert.equal(s.data[a * 11 + i], o.data[(a * 7 + 3) * 11 + i]);
  const m = G.memory(made()); assert.deepEqual([...(await m.trace(1, 2))], [...(await v.trace(1, 2))]);
});
test('missing traces give an irregular grid with holes, not a shifted one', async () => {
  const o = made(), b = Buffer.from(G.write(o)), L = 240 + 44, cut = Buffer.concat([b.subarray(0, 3600 + 8 * L), b.subarray(3600 + 9 * L)]), v = await G.open(new Blob([cut]));
  assert.equal(v.index(1, 1), -1); assert.ok(isNaN((await v.trace(1, 1))[0])); assert.equal((await v.trace(4, 6))[10], o.data[(4 * 7 + 6) * 11 + 10]); assert.deepEqual(v.xy(2, 4), [5050, 9050]);
});
test('IBM floats decode', async () => { const o = made(2, 2, 3), b = G.write(o), d = new DataView(b); d.setInt16(3224, 1); for (let k = 0; k < 4; k++) [0xC276A000, 0x42640000, 0].forEach((x, i) => d.setUint32(3600 + k * 252 + 240 + i * 4, x)); const v = await G.open(new Blob([b])); assert.deepEqual([...(await v.trace(1, 1))], [-118.625, 100, 0]); });
test('the cube keeps sign and order', async () => { const v = await G.open(new Blob([G.write(made())])), c = await v.loadCube(8, 24), t = await v.trace(3, 5); for (let s = 0; s < c.ns; s++) assert.equal(Math.sign(c.data[(3 * 7 + 5) * c.ns + s]), Math.sign(t[s + 2])); });
test('a variable number of extended headers (count -1) is read up to the end stanza', async () => {
  const o = made(), plain = new Uint8Array(G.write(o)), ext = new Uint8Array(3200).fill(32), b = new Uint8Array(plain.length + 3200);
  '((SEG: EndText))'.split('').forEach((c, i) => ext[i] = c.charCodeAt(0));
  b.set(plain.subarray(0, 3600)); b.set(ext, 3600); b.set(plain.subarray(3600), 6800); new DataView(b.buffer).setInt16(3504, -1);
  const v = await G.open(new Blob([b])), w = await G.open(new Blob([plain]));
  assert.deepEqual([v.is3d, v.nIl, v.nXl, v.il0, v.xl0], [w.is3d, w.nIl, w.nXl, w.il0, w.xl0]);
  assert.deepEqual([...(await v.trace(1, 2))], [...(await w.trace(1, 2))]);
});
test('picks made on one grid survive opening a volume with another, and a save and load', () => {
  const Q = require('../js/seis.js'), vol = (name, nXl) => ({ name, nIl: 2, nXl, il0: 1, xl0: 1, ns: 10, dt: 4, t0: 0 });
  Q.load(null); Q.use(vol('a.sgy', 3)); Q.addHorizon('top').grid[4] = 120; Q.state.file.polarity = -1;
  Q.use(vol('b.sgy', 5)); assert.deepEqual([Q.state.horizons.length, Q.aside, Q.state.file.polarity], [0, 'a.sgy', 1]);
  Q.load(Q.save()); Q.use(vol('a.sgy', 3));
  assert.deepEqual([Q.state.horizons[0].name, Q.state.horizons[0].grid[4], Q.state.file.polarity, Q.state.kept], ['top', 120, -1, undefined]);
  Q.load(null);
});
