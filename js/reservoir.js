/* Reservoir properties on the grid of model3d.js: facies, porosity inside facies, permeability, water saturation,
   volumes and their range. The order follows the usual static model: structure, blocked wells, facies, porosity, saturation, volumes.
   No DOM. Lengths in m, depth below sea level, permeability in mD. */
(function (root) {
  'use strict';
  var node = typeof module !== 'undefined' && module.exports;
  var M = node ? require('./model3d.js') : root.OHModel, GEO = node ? require('./geostat.js') : root.OHGeo;
  var SCF = 35.3147, FT = 0.3048, NONE = 255;

  function fin(v) { return typeof v === 'number' && isFinite(v); }
  /* Start values. What a well cannot tell (sideways ranges, fluid densities, interfacial tension) is an assumption the user can change. */
  function defaults() {
    return {
      facies: { on: false, from: 'cut', method: 'sis', trend: true, major: '', minor: '', vert: '', azimuth: 0, type: 'exponential', nugget: 0 },
      rock: { method: 'layers', major: '', minor: '', vert: '', azimuth: 0, type: 'spherical', nugget: 0 },
      perm: { a: '', b: '' }, // log10 k = a + b * porosity
      sw: { method: 'logs', value: '', rhow: 1.05, rhoh: 0.8, ift: 26, a: '', b: '' }, // Sw = a * J^-b
      fluid: 'oil', bo: 1.2, bg: 0.005, seed: 1
    };
  }

  /* ---------- blocked wells ---------- */
  /* Which facies a log sample has. 'cut': 1 where the sample passes the net reservoir cutoffs, 0 where it does not. 'log': the class of the Facies page. */
  function codeOf(s, from) { if (from === 'log') return s.F >= 0 && s.F < NONE ? Math.round(s.F) : -1; return s.NTG === 1 ? 1 : s.NTG === 0 ? 0 : -1; }
  function block(G, from) { // the facies with the most log thickness wins the cell
    var by = {}, out = {}, codes = {};
    G.samples.forEach(function (s) { var c = codeOf(s, from); if (c < 0) return; codes[c] = (codes[c] || 0) + s.h; var o = by[s.cell] || (by[s.cell] = {}); o[c] = (o[c] || 0) + s.h; });
    Object.keys(by).forEach(function (id) { var o = by[id], best = -1; Object.keys(o).forEach(function (c) { if (best < 0 || o[c] > o[best]) best = +c; }); out[id] = best; });
    return { at: out, codes: Object.keys(codes).map(Number).sort(function (a, b) { return a - b; }), h: codes };
  }

  /* ---------- variogram settings ---------- */
  function mean(a) { var s = 0, n = 0; for (var i = 0; i < a.length; i++) if (a[i] === a[i]) { s += a[i]; n++; } return n ? s / n : NaN; }
  function thickness(G, z) { var t = G.tops[z], b = G.bases[z], s = 0; for (var i = 0; i < t.length; i++) s += b[i] - t[i]; return Math.max(1e-3, s / t.length); }
  /* Sideways range when nothing is typed: 1.5 times the largest distance between wells, at least 500 m. An assumption, not a measurement. */
  function autoRange(G) { var d = 0, w = G.wellsAt; w.forEach(function (a) { w.forEach(function (b) { d = Math.max(d, Math.hypot(a.x - b.x, a.y - b.y)); }); }); return Math.round(Math.max(500, w.length < 10 ? 1.5 * d : d / 3) / 50) * 50; } // with many wells a range longer than the field would hide what they show
  /* Up and down, the logs do measure it. Points from the log samples of one facies. */
  function logPoints(G, prop, from, code) {
    var pts = [], by = {}, sum = {};
    G.samples.forEach(function (s) {
      var c = codeOf(s, from), v = prop === 'F' ? (c < 0 ? NaN : c === code ? 1 : 0) : s[prop];
      if (prop !== 'F' && (s.NTG !== 1 || code !== undefined && c !== code)) return;
      if (!fin(v)) return;
      var key = s.w + '|' + s.z; if (!by[key]) by[key] = G.wellsAt.filter(function (w) { return w.name === s.w; })[0];
      var at = by[key]; if (at) { pts.push({ x: at.x, y: at.y + s.z * 1e7, z: s.d, v: v, q: s.z }); var a = sum[s.z] || (sum[s.z] = [0, 0]); a[0] += v; a[1]++; } // zones apart, so pairs never cross a zone
    });
    pts.forEach(function (p) { p.v -= sum[p.q][0] / sum[p.q][1]; }); // the step in mean from zone to zone is not part of the variogram
    return pts;
  }
  function vertical(G, prop, from, code) {
    var pts = logPoints(G, prop, from, code); if (pts.length < 20) return null;
    var step = Infinity, col = {}; pts.forEach(function (p) { var k = p.x + '|' + p.y; if (col[k] !== undefined && p.z > col[k]) step = Math.min(step, p.z - col[k]); col[k] = p.z; });
    var H = 0; for (var z = 0; z < G.zones.length; z++) H = Math.max(H, thickness(G, z));
    var lag = Math.max(step, H / 40), e = GEO.experimental(pts, { dir: 'vertical', lag: lag, nlags: 20 }), v = GEO.variance(pts);
    if (!(v > 0)) return null;
    return { points: e, sill: v, n: pts.length, fit: GEO.fit(e, 'spherical', v), fitExp: GEO.fit(e, 'exponential', v) };
  }
  function ranges(G, o, vert) {
    var major = +o.major > 0 ? +o.major : autoRange(G), minor = +o.minor > 0 ? +o.minor : major;
    return { type: o.type, major: major, minor: Math.min(minor, major), vert: +o.vert > 0 ? +o.vert : vert, azimuth: +o.azimuth || 0, nugget: Math.max(0, Math.min(.99, +o.nugget || 0)) };
  }
  function vertRange(G, prop, o, from, code) {
    var q = vertical(G, prop, from, code), f = q && (o.type === 'exponential' ? q.fitExp : q.fit), H = thickness(G, 0);
    return f && f.range > 0 ? Math.max(G.dzMean ? G.dzMean / 2 : .1, Math.min(f.range, 2 * H)) : Math.max(1, H / 5);
  }

  /* ---------- permeability ---------- */
  /* Straight line of log10 k against porosity through the net reservoir samples, by least squares, weighted by thickness. */
  function permFit(G) {
    var n = 0, w = 0, sx = 0, sy = 0, sxx = 0, sxy = 0, syy = 0;
    G.samples.forEach(function (s) { if (s.NTG !== 1 || !(s.K > 0) || !fin(s.PHIE) || !(s.PHIE > 0)) return; var y = Math.log10(s.K), h = s.h; n++; w += h; sx += h * s.PHIE; sy += h * y; sxx += h * s.PHIE * s.PHIE; sxy += h * s.PHIE * y; syy += h * y * y; });
    var d = w * sxx - sx * sx; if (n < 5 || !(d > 1e-12)) return null;
    var b = (w * sxy - sx * sy) / d, a = (sy - b * sx) / w, r2 = Math.pow(w * sxy - sx * sy, 2) / (d * (w * syy - sy * sy) || 1);
    return { a: a, b: b, r2: Math.min(1, r2), n: n };
  }
  function permLine(G, o) { var f = G.permFit === undefined ? G.permFit = permFit(G) : G.permFit; if (fin(o.a) && fin(o.b)) return { a: o.a, b: o.b, typed: true }; return f; }

  /* ---------- saturation from height above the contact ---------- */
  /* Leverett J = 0.21645 (Pc / (ift)) sqrt(k / phi). Pc in psi = 0.433 (rhow - rhoh) H, H in ft, densities in g/cc,
     ift = interfacial tension times the cosine of the contact angle, dyn/cm, k in mD, phi a fraction. */
  function jOf(H, k, phi, o) { return H > 0 && k > 0 && phi > 0 ? .21645 * (.433 * (o.rhow - o.rhoh) * H / FT) / o.ift * Math.sqrt(k / phi) : 0; }
  /* ln Sw = ln a - b ln J by least squares, over net samples above the contact. Samples with Sw of 0.99 and more are left out: there the log is at its limit. */
  function jFit(G, o, line) {
    if (!known(G)) return null;
    var pts = [], n = 0, sx = 0, sy = 0, sxx = 0, sxy = 0, syy = 0;
    G.samples.forEach(function (s) {
      var H = M.contactOf(G, s.z, s.cell % (G.nx * G.ny)) - s.d; if (G.wet && G.wet[s.z]) return; if (s.NTG !== 1 || !(H > .5) || !fin(s.PHIE) || !(s.SW > 0) || s.SW >= .99) return;
      var k = line ? Math.pow(10, line.a + line.b * s.PHIE) : s.K, J = jOf(H, k, s.PHIE, o); if (!(J > 0)) return;
      var x = Math.log(J), y = Math.log(s.SW); pts.push([J, s.SW]); n++; sx += x; sy += y; sxx += x * x; sxy += x * y; syy += y * y;
    });
    var d = n * sxx - sx * sx; if (n < 5 || !(d > 1e-12)) return { n: n, pts: pts };
    var m = (n * sxy - sx * sy) / d;
    return { n: n, pts: pts, a: Math.exp((sy - m * sx) / n), b: -m, r2: Math.pow(n * sxy - sx * sy, 2) / (d * (n * syy - sy * sy) || 1) };
  }

  /* ---------- a contact for each area ---------- */
  /* What each well says about the contact of one zone, in m below sea level: low = the deepest pay (the contact is there or deeper),
     high = the shallowest net rock with water under that pay (the contact is there or shallower). A well without pay that has wet net rock is water from its first net sample. */
  function evidence(wells, name) {
    return wells.map(function (w) {
      var z = (w.zones || []).filter(function (q) { return String(q.name).trim().toUpperCase() === name.toUpperCase(); })[0], c = w.calc, o = { name: w.name, x: w.x, y: w.y, low: NaN, high: NaN }, i, wet;
      if (!z || !c || !c.PAY || !c.SW || !c.RES) return o;
      var f = w.unit === 'ft' ? FT : 1;
      for (i = 0; i < w.depth.length; i++) {
        if (w.depth[i] < z.top || w.depth[i] >= z.base) continue;
        if (c.PAY[i] === 1) { o.low = M.tvdssAt(w, w.depth[i]) + w.h[i] * f / 2; o.high = NaN; }
        else if (c.RES[i] === 1 && c.SW[i] >= 0 && !fin(o.high)) o.high = M.tvdssAt(w, w.depth[i]) - w.h[i] * f / 2;
      }
      return o;
    });
  }
  /* Areas that agree with the wells: join the two nearest wells first, then the next, as long as no pay in an area lies deeper than
     water in the same area (tol m of play). block(well) keeps fault blocks apart. Returns {of: {well: area number}, at: [contact or 'water' or '']}. */
  function areas(ev, tol, block) {
    var up = ev.map(function (e, i) { return i; }), low = ev.map(function (e) { return fin(e.low) ? e.low : -Infinity; }), high = ev.map(function (e) { return fin(e.high) ? e.high : Infinity; }), pairs = [];
    function top(i) { while (up[i] !== i) i = up[i]; return i; }
    ev.forEach(function (a, i) { for (var j = i + 1; j < ev.length; j++) if (!block || block(a.name) === block(ev[j].name)) pairs.push([Math.hypot(a.x - ev[j].x, a.y - ev[j].y), i, j]); });
    pairs.sort(function (a, b) { return a[0] - b[0]; }).forEach(function (q) {
      var a = top(q[1]), b = top(q[2]); if (a === b) return; var l = Math.max(low[a], low[b]), h = Math.min(high[a], high[b]); if (l > h + (tol || 0)) return;
      // a wet well does not join wells with pay when nothing says the pay is lower than its rock, but it does hold their contact down: that is the rule above
      up[b] = a; low[a] = l; high[a] = h;
    });
    var size = {}, of = {}, at = [], roots; ev.forEach(function (e, i) { var r = top(i); size[r] = (size[r] || 0) + 1; });
    roots = Object.keys(size).map(Number).sort(function (a, b) { return size[b] - size[a] || a - b; });
    roots.forEach(function (r, n) { at[n] = low[r] > -Infinity ? +low[r].toFixed(1) : high[r] < Infinity ? 'water' : ''; });
    ev.forEach(function (e, i) { of[e.name] = roots.indexOf(top(i)); });
    return { of: of, at: at };
  }
  /* con: {ZONE: {of, at}}. Every map cell takes the area of its nearest well, of its own fault block when that has one. */
  function contactMap(G, con, wells) {
    var nc = G.nx * G.ny, m = new Float32Array(nc * G.zones.length).fill(NaN), who = G.areaAt = new Int16Array(nc * G.zones.length).fill(-1);
    var at = {}; G.wellsAt.forEach(function (w) { at[w.name] = G.block ? G.block[w.j * G.nx + w.i] : 0; });
    G.zones.forEach(function (n, z) {
      var c = con[n.toUpperCase()]; if (!c) return; var list = wells.filter(function (w) { return c.of[w.name] !== undefined; }); if (!list.length) return;
      for (var p = 0; p < nc; p++) {
        var x = G.x0 + (p % G.nx + .5) * G.dx, y = G.y0 + (((p / G.nx) | 0) + .5) * G.dy, best = -1, d0 = Infinity;
        for (var pass = 0; pass < 2 && best < 0; pass++) for (var i = 0; i < list.length; i++) { if (!pass && G.block && at[list[i].name] !== G.block[p]) continue; var d = Math.hypot(list[i].x - x, list[i].y - y); if (d < d0) { d0 = d; best = i; } }
        var a = c.of[list[best].name]; who[z * nc + p] = a; m[z * nc + p] = depthOf(c.at[a]);
      }
    });
    return m;
  }
  var DRY = -1e6; // a contact far above everything: all water
  function depthOf(v) { return v === 'water' ? DRY : v === '' || v === undefined || v === null || !isFinite(+v) ? NaN : +v; }
  function known(G) { return fin(G.contact) || !!G.cmap && G.cmap.some(fin); }

  /* Water zones: G.wet[z] true. A shallower wet zone lies above the contact of the reservoir but holds no oil or gas,
     so its share above the contact is set to 0 and its Sw is kept out of the J function. */
  function contact(G, c) {
    M.setContact(G, c); var N = G.nx * G.ny * G.nl;
    (G.wet || []).forEach(function (w, z) { if (w) G.above.fill(0, z * N, (z + 1) * N); });
    G.col = null; G.poolCells = 0; G.open = false;
    if (G.trap && known(G) && G.payAt && G.payAt.length) trap(G);
    return G;
  }
  /* Keep only what is joined, side by side and above the contact, to a column where a well found pay (G.payAt).
     Other highs in the box may well be dry. G.open: the pool runs into the edge of the model, so it is not closed there. */
  function trap(G) {
    var nx = G.nx, ny = G.ny, nc = nx * ny, a = G.above, up = new Uint8Array(nc), q = [], id;
    for (id = 0; id < G.n; id++) if (a[id] > 0 && G.act[id]) up[id % nc] = 1;
    G.payAt.forEach(function (p) { if (up[p] === 1) { up[p] = 2; q.push(p); } });
    while (q.length) {
      var p = q.pop(), i = p % nx, j = (p / nx) | 0; G.poolCells++; if (!i || !j || i === nx - 1 || j === ny - 1) G.open = true;
      [i ? p - 1 : -1, i < nx - 1 ? p + 1 : -1, j ? p - nx : -1, j < ny - 1 ? p + nx : -1].forEach(function (r) { if (r >= 0 && up[r] === 1) { up[r] = 2; q.push(r); } });
    }
    for (id = 0; id < G.n; id++) if (up[id % nc] !== 2) a[id] = 0;
  }

  /* ---------- fill the grid ---------- */
  function* drive(it, a, b) { // run a generator (or take a plain result) and pass its progress on
    if (!it || typeof it.next !== 'function') return it;
    var r; do { r = it.next(); if (!r.done) yield a + (b - a) * (typeof r.value === 'number' ? r.value : 0); } while (!r.done); return r.value;
  }
  /* o: see defaults(). Returns new arrays and leaves the grid as it is: {FAC, PHIE, NTG, VSH, PERM, SW, notes, codes, vario}. */
  function* fill(G, o, seed) {
    var nc = G.nx * G.ny, nl = G.nl, nz = G.zones.length, N = nc * nl, notes = [], on = o.facies.on, from = o.facies.from;
    var B = on ? G['block_' + from] || (G['block_' + from] = block(G, from)) : null, codes = on ? B.codes : [0], sgs = o.rock.method === 'sgs', out = { notes: notes, codes: codes, vario: {} };
    if (on && !codes.length) throw new Error(from === 'log' ? 'No well has classes from the Facies page yet.' : 'No well has net reservoir flags, so sand and shale cannot be told apart.');
    var raw = G.raw || (G.raw = { PHIE: G.PHIE, NTG: G.NTG, VSH: G.VSH, SW: G.SW });
    if (!on && o.rock.method === 'layers') { out.FAC = new Uint8Array(G.n); out.PHIE = raw.PHIE; out.NTG = raw.NTG; out.VSH = raw.VSH; out.SW = o.sw.method === 'j' ? new Float32Array(G.n).fill(NaN) : raw.SW; yield .9; return finish(G, o, out); }
    out.FAC = new Uint8Array(G.n).fill(on ? NONE : 0); out.PHIE = new Float32Array(G.n).fill(NaN); out.NTG = new Float32Array(G.n); out.VSH = new Float32Array(G.n).fill(NaN); out.SW = new Float32Array(G.n).fill(NaN);
    G.dzMean = 0; for (var z = 0; z < nz; z++) G.dzMean += thickness(G, z) / nl / nz;
    var keys = Object.keys(G.up).map(Number), rk = '';
    function vr(name, prop, set, code) { // measured once per grid
      rk = [name, from, set.type, code].join(); var c = G.vr || (G.vr = {}); if (c[rk] === undefined) c[rk] = vertRange(G, prop, set, from, code); return ranges(G, set, c[rk]);
    }
    for (z = 0; z < nz; z++) {
      var off = z * N, act = G.act.subarray(off, off + N), g = { nx: G.nx, ny: G.ny, nk: nl, dx: G.dx, dy: G.dy, dz: thickness(G, z) / nl, act: act }, p0 = z / nz, p1 = 1 / nz, fac = null;
      var here = keys.filter(function (id) { return id >= off && id < off + N; });
      if (on) {
        var data = here.filter(function (id) { return B.at[id] !== undefined; }).map(function (id) { return { id: id - off, v: B.at[id] }; });
        if (!data.length) { notes.push('No well shows the facies of ' + G.zones[z] + ', so that zone stays empty.'); continue; }
        var h = {}, all = 0; G.samples.forEach(function (s) { if (s.z !== z) return; var c = codeOf(s, from); if (c < 0) return; h[c] = (h[c] || 0) + s.h; all += s.h; });
        // shares counted over cells, so they can be compared with the model
        var cnt = {}; data.forEach(function (d) { cnt[d.v] = (cnt[d.v] || 0) + 1; });
        var present = codes.filter(function (c) { return cnt[c]; });
        if (present.length === 1) { fac = new Uint8Array(N).fill(present[0]); }
        else {
          var list = present.map(function (c) { return { code: c, share: cnt[c] / data.length, v: vr('fac', 'F', o.facies, c) }; }), prob = null;
          out.vario.facies = list[list.length - 1].v;
          if (o.facies.trend) { var pc = GEO.proportions(data, g, present); prob = {}; present.forEach(function (c) { var a = prob[c] = new Float32Array(N); for (var k = 0; k < nl; k++) a.fill(pc.share[c][k], k * nc, (k + 1) * nc); }); }
          if (o.facies.method === 'sis') fac = yield* drive(GEO.sis(g, data, list, { seed: seed * 101 + z, prob: prob }), p0, p0 + .45 * p1);
          else { var ik = yield* drive(GEO.indicatorKrige(g, data, list, { prob: prob }), p0, p0 + .45 * p1); fac = ik.codes; }
        }
        for (var i = 0; i < N; i++) out.FAC[off + i] = act[i] ? fac[i] : NONE;
      }
      for (var ci = 0; ci < codes.length; ci++) {
        var code = codes[ci], inside = act, any = 0;
        if (on) { inside = new Uint8Array(N); for (i = 0; i < N; i++) if (act[i] && fac[i] === code) { inside[i] = 1; any++; } if (!any) continue; }
        var ids = here.filter(function (id) { return !on || B.at[id] === code; }), gf = Object.assign({}, g, { act: inside }), q0 = p0 + p1 * (.45 + .5 * ci / codes.length), q1 = p0 + p1 * (.45 + .5 * (ci + 1) / codes.length);
        var props = ['PHIE', 'NTG', 'VSH'].concat(o.sw.method === 'j' ? [] : ['SW']);
        for (var pi = 0; pi < props.length; pi++) {
          var prop = props[pi], d2 = [], res = null; ids.forEach(function (id) { var v = G.up[id][prop]; if (fin(v)) d2.push({ id: id - off, v: v }); });
          var v3 = vr('rock', 'PHIE', o.rock, on ? code : undefined); if (prop === 'PHIE') out.vario.rock = v3;
          if (!d2.length) { // borrow the mean of this facies from the other zones
            var m = mean(keys.filter(function (id) { return !on || B.at[id] === code; }).map(function (id) { return G.up[id][prop]; }));
            if (prop === 'NTG' && !fin(m)) m = 0; if (prop === 'NTG' && !on && !here.length) notes.push('No well sample in ' + G.zones[z] + ': it takes the mean of the other zones.');
            for (i = 0; i < N; i++) if (inside[i]) out[prop][off + i] = m; continue;
          }
          if (prop === 'PHIE' && sgs && d2.length > 1) {
            var pool = []; G.samples.forEach(function (s) { if (s.z === z && s.NTG === 1 && fin(s.PHIE) && (!on || codeOf(s, from) === code)) pool.push(s.PHIE); });
            res = yield* drive(GEO.sgs(gf, d2, v3, { seed: seed * 1009 + z * 31 + ci, values: d2.length < 10 ? pool : undefined }), q0, q1);
          } else { var kr = yield* drive(GEO.krige(gf, d2, v3, { kind: 'ordinary', max: 12 }), q0, q1); res = kr.value; }
          for (i = 0; i < N; i++) if (inside[i]) out[prop][off + i] = res[i];
          yield q0 + (q1 - q0) * (pi + 1) / props.length;
        }
      }
    }
    finish(G, o, out);
    return out;
  }
  /* Permeability and, for the J function, Sw. Needs the contact. */
  function finish(G, o, P) {
    var line = permLine(G, o.perm), n = G.n, i; P.line = line; P.PERM = new Float32Array(n).fill(NaN);
    if (line) for (i = 0; i < n; i++) if (P.PHIE[i] > 0) P.PERM[i] = Math.min(1e5, Math.pow(10, line.a + line.b * P.PHIE[i]));
    if (o.sw.method === 'one') {
      if (!(o.sw.value !== '' && +o.sw.value >= 0 && +o.sw.value <= 1)) P.why = 'Type the water saturation, from 0 to 1.'; P.SW = new Float32Array(n).fill(NaN); if (!P.why) for (i = 0; i < n; i++) if (P.PHIE[i] > 0) P.SW[i] = +o.sw.value;
      return P;
    }
    if (o.sw.method !== 'j') { for (i = 0; i < n && !(P.SW[i] >= 0); i++); if (i === n) P.why = 'No well has a water saturation in net rock' + (known(G) ? ' above the contact' : '') + '. Type one number for it, or use the height above the contact.'; return P; }
    var f = P.jfit = jFit(G, o.sw, line), a = fin(o.sw.a) ? o.sw.a : f && f.a, b = fin(o.sw.b) ? o.sw.b : f && f.b;
    if (!known(G)) { P.why = 'The J function needs a water contact, because it counts height above it.'; return P; }
    if (!line) { P.why = 'The J function needs permeability. No well has enough of it, so type the two numbers of the line on the Rock page.'; return P; }
    if (!(a > 0) || !fin(b)) { P.why = 'Too few net samples above the contact to fit the J function. Type its two numbers, or use Sw from the logs.'; return P; }
    if (b <= 0) { P.why = 'In these wells Sw does not fall with height above the contact, so the J function does not fit here. Use Sw from the logs, or check the contact.'; return P; }
    P.ja = a; P.jb = b;
    var nc = G.nx * G.ny;
    for (i = 0; i < n; i++) if (P.PHIE[i] > 0) { var k = (i / nc) | 0, r = i - k * nc, H = height(G, r % G.nx, (r / G.nx) | 0, k), J = jOf(H, P.PERM[i], P.PHIE[i], o.sw); P.SW[i] = J > 0 ? Math.min(1, a * Math.pow(J, -b)) : 1; }
    return P;
  }
  /* Middle of the part of the cell above the contact, as height above the contact (m). */
  function height(G, i, j, k) { var w = M.contactOf(G, (k / G.nl) | 0, j * G.nx + i), c = M.corners(G, i, j, k), top = (c[0] + c[1] + c[2] + c[3]) / 4, base = Math.min(w, (c[4] + c[5] + c[6] + c[7]) / 4); return w - (top + base) / 2; }
  function put(G, P) { ['FAC', 'PHIE', 'NTG', 'VSH', 'PERM', 'SW'].forEach(function (k) { if (P[k]) G[k] = P[k]; }); G.fill = P; G.col = null; return G; }

  /* ---------- volumes ---------- */
  function bulk(G) { // once per grid
    if (G.bulk) return G.bulk;
    var b = G.bulk = new Float64Array(G.n), id = 0;
    for (var k = 0; k < G.nk; k++) for (var j = 0; j < G.ny; j++) for (var i = 0; i < G.nx; i++, id++) b[id] = G.act[id] ? M.volume(G, i, j, k) : 0;
    return b;
  }
  /* by: 'zone', 'facies' or 'block'. Rows with m3 at reservoir conditions, and in place at surface conditions: hcpv / factor. */
  function table(G, by, factor, names) {
    var b = bulk(G), nc = G.nx * G.ny, rows = {}, order = [];
    function row(key, name) { if (!rows[key]) { rows[key] = { key: key, name: name, bulk: 0, net: 0, pore: 0, hcpv: 0, place: 0, share: 0 }; order.push(rows[key]); } return rows[key]; }
    var T = { key: 'all', name: 'All', bulk: 0, net: 0, pore: 0, hcpv: 0, place: 0, share: 1 };
    if (by === 'zone') G.zones.forEach(function (z, q) { row(q, z); });
    for (var id = 0; id < G.n; id++) {
      if (!G.act[id]) continue;
      var key = by === 'facies' ? (G.FAC ? G.FAC[id] : 0) : by === 'block' ? (G.block ? G.block[id % nc] : 0) : ((id / nc) | 0) / G.nl | 0;
      if (by === 'facies' && key === NONE) continue;
      var r = row(key, by === 'facies' ? names && names[key] || 'Facies ' + key : by === 'block' ? 'Block ' + (key + 1) : G.zones[key]), V = b[id], n = V * (G.NTG[id] || 0), phi = G.PHIE[id], sw = G.SW[id];
      var p = fin(phi) ? n * phi : 0, h = fin(sw) ? p * G.above[id] * (1 - sw) : 0;
      r.bulk += V; r.net += n; r.pore += p; r.hcpv += h; T.bulk += V; T.net += n; T.pore += p; T.hcpv += h;
    }
    order.forEach(function (r) { r.place = r.hcpv / factor; r.share = T.bulk ? r.bulk / T.bulk : 0; }); T.place = T.hcpv / factor;
    if (by !== 'zone') order.sort(function (a, c) { return a.key - c.key; });
    return { rows: order, total: T };
  }
  /* Hydrocarbon column: metres of pure oil or gas under each map cell. */
  function columns(G) {
    if (G.col) return G.col;
    var b = bulk(G), nc = G.nx * G.ny, A = G.dx * G.dy, c = G.col = new Float32Array(nc);
    for (var id = 0; id < G.n; id++) { var h = b[id] * G.above[id] * G.NTG[id] * G.PHIE[id] * (1 - G.SW[id]); if (h > 0) c[id % nc] += h / A; }
    return c;
  }
  /* The richest column at least far (m) from every well and one cell from the edge of the model. */
  function richest(G, far) {
    var c = columns(G), best = -1, at = -1;
    for (var j = 1; j < G.ny - 1; j++) for (var i = 1; i < G.nx - 1; i++) { var p = j * G.nx + i, x = G.x0 + (i + .5) * G.dx, y = G.y0 + (j + .5) * G.dy; if (c[p] > best && G.wellsAt.every(function (w) { return Math.hypot(w.x - x, w.y - y) >= far; })) { best = c[p]; at = p; } }
    return at < 0 || !(best > 0) ? null : { i: at % G.nx, j: (at / G.nx) | 0, x: G.x0 + (at % G.nx + .5) * G.dx, y: G.y0 + (((at / G.nx) | 0) + .5) * G.dy, hc: best };
  }

  /* ---------- range of the answer ---------- */
  /* u: {n, contact: +- m, phi: +- porosity, b: +- share of the volume factor}. Each run draws a new seed for the rock and, evenly inside
     its limits, a contact, a porosity shift and a volume factor. Returns runs of in place volume (m3 at surface), low (P90) to high (P10):
     P90 is the volume that 90% of the runs exceed. bars: what each input does on its own. */
  function* range(G, o, u, factor) {
    var b = bulk(G), n = Math.max(3, Math.round(u.n)), R = GEO.rng(o.seed * 7919 + 13), c0 = G.cmap ? 0 : G.contact, use = known(G) && u.contact > 0, runs = [], rockOnly = [], cache = {}, random = o.rock.method === 'sgs' || o.facies.on && o.facies.method === 'sis';
    var tmp = Object.create(G);
    function moved(t, c) { if (G.cmap) t.cmap = G.cmap.map(function (x) { return x + c; }); else t.contact = c; return t; } // c: the contact, or how far all of them move
    function aboveAt(c) { if (!use) return G.above; moved(tmp, c); contact(tmp, G.cmap ? NaN : c); return tmp.above; }
    function vol(P, above, dphi) { var s = 0; for (var i = 0; i < G.n; i++) { if (!b[i]) continue; var phi = P.PHIE[i] + dphi, h = b[i] * above[i] * P.NTG[i] * phi * (1 - P.SW[i]); if (h > 0) s += h; } return s; }
    var base = G.fill || { PHIE: G.PHIE, NTG: G.NTG, SW: G.SW }, v0 = vol(base, G.above, 0) / factor;
    /* Sw follows a moved contact only with the J function. */
    function sat(P, c) { if (o.sw.method !== 'j' || !use || !P.ja) return P; var t = moved(Object.create(G), c), Q = { PHIE: P.PHIE, NTG: P.NTG, SW: new Float32Array(G.n).fill(NaN) }; finish(t, Object.assign({}, o, { sw: Object.assign({}, o.sw, { a: P.ja, b: P.jb }) }), Q); return Q; }
    for (var r = 0; r < n; r++) {
      var P = base;
      if (random) { var it = fill(G, o, o.seed + r), q; do { q = it.next(); if (!q.done) yield (r + q.value) / (n + 1); } while (!q.done); P = q.value; }
      var c = use ? c0 + (2 * R() - 1) * u.contact : c0, dp = (2 * R() - 1) * (u.phi || 0), f = factor * (1 + (2 * R() - 1) * (u.b || 0));
      rockOnly.push(vol(P, G.above, 0) / factor);
      runs.push({ seed: o.seed + r, contact: c, dphi: dp, factor: f, v: vol(sat(P, c), aboveAt(c), dp) / f });
      yield (r + 1) / (n + 1);
    }
    var bars = [];
    if (random) { var s = rockOnly.slice().sort(function (a, d) { return a - d; }); bars.push({ name: 'Where the rock is (seeds)', lo: pct(s, .1), hi: pct(s, .9) }); }
    if (use) bars.push({ name: 'Contact \u00b1 ' + u.contact + ' m', lo: vol(sat(base, c0 - u.contact), aboveAt(c0 - u.contact), 0) / factor, hi: vol(sat(base, c0 + u.contact), aboveAt(c0 + u.contact), 0) / factor });
    if (u.phi > 0) bars.push({ name: 'Porosity \u00b1 ' + u.phi, lo: vol(base, G.above, -u.phi) / factor, hi: vol(base, G.above, u.phi) / factor });
    if (u.b > 0) bars.push({ name: (o.fluid === 'gas' ? 'Bg' : 'Bo') + ' \u00b1 ' + Math.round(100 * u.b) + '%', lo: v0 / (1 + u.b), hi: v0 / (1 - u.b) });
    bars.sort(function (a, d) { return Math.abs(d.hi - d.lo) - Math.abs(a.hi - a.lo); });
    var v = runs.map(function (x) { return x.v; }).sort(function (a, d) { return a - d; });
    return { runs: runs, sorted: v, base: v0, p90: pct(v, .1), p50: pct(v, .5), p10: pct(v, .9), mean: mean(v), bars: bars };
  }
  function pct(s, p) { var x = p * (s.length - 1), i = Math.floor(x); return s[i] + (s[Math.min(s.length - 1, i + 1)] - s[i]) * (x - i); }

  /* Shares and means of a property: logs (thickness), well cells and the whole model. Porosity counts net rock only. */
  function compare(G, from) {
    var B = block(G, from), out = [], tot = 0, cells = 0, all = 0, nm = {}, ph = {}, i;
    B.codes.forEach(function (c) { tot += B.h[c]; }); var cnt = {}; Object.keys(B.at).forEach(function (id) { var w = G.up[id].h; cnt[B.at[id]] = (cnt[B.at[id]] || 0) + w; cells += w; }); // by thickness, as the logs are
    var b = bulk(G); for (i = 0; i < G.n; i++) if (G.act[i] && G.FAC && G.FAC[i] !== NONE) { var c = G.FAC[i]; nm[c] = (nm[c] || 0) + b[i]; all += b[i]; if (fin(G.PHIE[i])) { var w = b[i] * G.NTG[i], q = ph[c] || (ph[c] = [0, 0]); q[0] += w * G.PHIE[i]; q[1] += w; } }
    B.codes.forEach(function (c) { out.push({ code: c, log: B.h[c] / tot, cells: (cnt[c] || 0) / cells, model: all ? (nm[c] || 0) / all : NaN, phi: ph[c] && ph[c][1] > 0 ? ph[c][0] / ph[c][1] : NaN }); });
    return out;
  }

  var api = { evidence: evidence, areas: areas, contactMap: contactMap, known: known, depthOf: depthOf, DRY: DRY, NONE: NONE, SCF: SCF, defaults: defaults, block: block, codeOf: codeOf, vertical: vertical, vertRange: vertRange, logPoints: logPoints, ranges: ranges, autoRange: autoRange, thickness: thickness, permFit: permFit, permLine: permLine, jOf: jOf, jFit: jFit, height: height, contact: contact, fill: fill, finish: finish, put: put, bulk: bulk, table: table, columns: columns, richest: richest, range: range, compare: compare, pct: pct };
  if (node) module.exports = api; else root.OHRes = api;
})(typeof window === 'undefined' ? globalThis : window);
