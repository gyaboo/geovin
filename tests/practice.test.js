const test = require('node:test'), assert = require('node:assert/strict');
const L = require('../js/las.js'), P = require('../js/petro.js'), S = require('../js/segy.js'), F = require('../js/practice.js');
const near = (a, b, t) => assert.ok(Math.abs(a - b) <= t, `${a} is not ${b} (within ${t})`);
const quiet = (seed, level) => F.make(seed, level, null, { noise: 0 });
const SEEDS = [[1, 1], [2, 2], [3, 3]];

test('the same seed and level give the same field, another seed does not', async () => {
  const a = await F.make(5, 2);
  delete require.cache[require.resolve('../js/practice.js')];
  const G = require('../js/practice.js'), b = await G.make(5, 2), c = await G.make(6, 2);
  assert.deepEqual(a.data, b.data);
  assert.equal(a.wells[0].text, b.wells[0].text);
  assert.deepEqual(a.wells[0].checkshot, b.wells[0].checkshot);
  assert.notEqual(a.wells[0].text, c.wells[0].text);
});

test('impedance falls into the sand, so the reservoir top is a trough and a flat contact is a peak', async () => {
  for (const [seed, level] of SEEDS) {
    const r = await quiet(seed, level), m = r.model, w = m.wells[0], seg = F.column(m, w.u, w.v);
    const i = seg.findIndex(s => s.kind === 'sand'), above = seg[i - 1], sand = seg[i];
    assert.ok(sand.v * sand.rho < above.v * above.rho);
    assert.equal(sand.fluid, m.fluid);
    const water = seg.find(s => s.fluid === 'water');
    assert.ok(water.v * water.rho > sand.v * sand.rho); // peak at the contact
    near(water.z, m.contact, 1e-6);
  }
});

test('at a well the event time equals the checkshot time when there is no noise', async () => {
  for (const [seed, level] of SEEDS) {
    const r = await quiet(seed, level), m = r.model, top = F.surface(m, 'top');
    for (let k = 0; k < 3; k++) {
      const w = m.wells[k], data = r.wells[k], md = data.zones[1].top;
      const cs = data.checkshot.find(c => Math.abs(c.md - md) < .01), t = top[w.a * F.NXL + w.b];
      near(cs.twt, t, .05);
      const tr = await r.vol.trace(w.a, w.b);
      let best = Math.round((t - 10) / 4);
      for (let s = best; s <= Math.round((t + 10) / 4); s++) if (tr[s] < tr[best]) best = s;
      assert.ok(tr[best] < 0);
      near(best * 4, t, 6); // the trough, with thin beds close by
    }
  }
});

test('truth volume agrees with slicing the pool in depth on another grid', () => {
  for (const [seed, level] of SEEDS) {
    const m = F.model(seed, level), dz = .5, step = 12, off = 4.3;
    let cells = 0;
    for (let v = off; v <= (F.NIL - 1) * F.BIN; v += step) for (let u = off; u <= (F.NXL - 1) * F.BIN; u += step) {
      if (!F.inPool(m, u, v)) continue;
      const a = F.zOf(m, 1300, u, v); if (a >= m.contact) continue;
      const b = F.zOf(m, 1300 + .62 * m.H, u, v), c = F.zOf(m, 1300 + .62 * m.H + 3.5, u, v), d = F.zOf(m, 1300 + m.H, u, v);
      for (let z = m.crest - 5 + dz / 2; z < m.contact; z += dz) if ((z >= a && z < b) || (z >= c && z < d)) cells++;
    }
    const rock = cells * dz * step * step, hc = rock * m.phi * (1 - m.sw);
    const vol = m.fluid === 'oil' ? hc / F.BO * 6.28981 / 1e6 : hc / F.BG * 35.3147 / 1e9;
    near(vol / m.volume, 1, .02);
    near(m.volumeCheck / m.volume, 1, .02);
  }
});

test('every field has a closed pool, a paying well, a wet well and at least 40 m of closure', () => {
  for (let seed = 1; seed <= 25; seed++) for (const level of [1, 2, 3]) {
    const m = F.model(seed, level);
    assert.equal(m.wells.length, 3);
    assert.ok(m.spill - m.crest >= 40 && m.contact < m.spill && m.contact > m.crest);
    assert.ok(F.truePay(m, 0) > 10 && F.truePay(m, 1) > 0 && F.truePay(m, 2) === 0, `seed ${seed} level ${level}`);
    assert.equal(m.faults.length, level === 1 ? 1 : 2);
    assert.equal(!!m.channel, level === 3);
  }
});

test('marking gives full marks to the truth and low marks to a surface 40 ms too deep', () => {
  const m = F.model(2, 2), top = F.surface(m, 'top');
  const full = F.markHorizon(top, top), low = F.markHorizon(top, top.map(t => t + 40));
  near(full.score, 1, 0); near(full.rms, 0, 0); near(full.within, 100, 0);
  near(low.score, 0, 0); near(low.rms, 40, .001);
  assert.equal(F.markHorizon(top, null).score, 0);
  assert.equal(F.markHorizon(top, new Float32Array(top.length).fill(NaN)).n, 0);
  const faults = m.faults.map((_, i) => ({ sticks: F.faultSticks(m, i) }));
  near(F.markFaults(m, faults).score, 1, .001);
  assert.equal(F.markFaults(m, []).score, 0);
  const off = faults.map(f => ({ sticks: f.sticks.map(s => s.map(p => [p[0], p[1] + 12, p[2]])) })); // 300 m aside
  assert.ok(F.markFaults(m, off).score < .1);
  assert.ok(F.markFaults(m, faults.slice(0, 1)).score <= .5);
  const w = m.wells[0], seg = F.column(m, w.u, w.v), exact = md => F.timeAt(seg, md - F.KB);
  near(F.markTie(m, 0, exact).score, 1, 0);
  near(F.markTie(m, 0, md => exact(md) + 40).score, 0, 0);
  near(F.markPay(m, 0, F.truePay(m, 0)).score, 1, 0);
  assert.equal(F.markPay(m, 2, 30).score, 0);
  assert.equal(F.markNumber(m.contact, m.contact, 'contact'), 1);
  assert.equal(F.markNumber(undefined, m.contact, 'contact'), 0);
  assert.equal(F.markNumber(m.volume * 2, m.volume, 'volume'), 0);
  assert.equal(F.markWell(m, 0, 0).inside, false);
  assert.equal(F.markWell(m, F.IL0 + m.crestAt[0], F.XL0 + m.crestAt[1]).on, true);
  assert.equal(F.markWell(m, F.IL0, F.XL0).score, 0);
});

test('time and depth convert both ways', () => {
  const m = F.model(4, 2), seg = F.column(m, 1234, 987);
  for (const z of [100, 777, 1234.5, 1700]) near(F.depthAt(seg, F.timeAt(seg, z)), z, 1e-6);
});

test('Openhole itself finds the true net pay on the made logs with the stated Rw and m', () => {
  for (const [seed, level] of [[1, 1], [2, 2], [3, 3], [8, 1]]) {
    const m = F.model(seed, level), wells = F.wellData(m);
    wells.forEach((d, k) => {
      const w = L.toWell(d.text, d.name + '.las'), c = {};
      assert.equal(w.kb, F.KB); assert.equal(w.unit, 'm'); near(w.x, d.x, .01);
      Object.keys(w.roles).forEach(r => { if (w.roles[r]) c[r] = w.curves.find(q => q.name === w.roles[r]).data; });
      c.depth = w.depth;
      const p = Object.assign(P.defaults(c), { grMin: 33, grMax: 104, rw: m.rw, a: m.a, m: m.m, n: m.n });
      const z = d.zones[1], s = P.summary(w.depth, P.thickness(w.depth), P.compute(c, () => p), z.top, z.base - 1e-6);
      near(s.pay, F.truePay(m, k), Math.max(1, .05 * F.truePay(m, k)));
      if (s.pay > 1) { near(s.phi, m.phi, .02); near(s.sw, m.sw, .05); }
    });
  }
});

test('the SEG-Y file reopens with the same grid and samples, and wells land on their trace', async () => {
  const r = await F.make(3, 1), v = await S.open(new File([F.segy(r)], r.vol.name));
  assert.deepEqual([v.nIl, v.nXl, v.il0, v.xl0, v.ns, v.dt], [F.NIL, F.NXL, F.IL0, F.XL0, F.NS, F.DT]);
  const w = r.model.wells[0], at = v.at(w.x, w.y);
  near(at[0], w.a, .01); near(at[1], w.b, .01); near(v.dIl, 25, .01); near(v.dXl, 25, .01);
  assert.deepEqual(await v.trace(w.a, w.b), await r.vol.trace(w.a, w.b));
});
