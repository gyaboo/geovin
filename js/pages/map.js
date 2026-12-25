/* Map: picked horizons to time, depth, thickness and amplitude maps, closure and volume.
   A grid is nIl rows by nXl columns (a = inline position, b = crossline position, both from 0), NaN = no value.
   Depth is metres below sea level, positive down. Time is two-way time in ms, taken as 0 at sea level. */
(function () {
  'use strict';
  var FT = 0.3048, BBL = 6.28981, FT3 = 35.3147;

  /* ---------- gridding ---------- */
  function nanGrid(n) { return new Float32Array(n).fill(NaN); }
  // Exact squared distance from every cell to the nearest marked cell (Felzenszwalb and Huttenlocher), cells da by db metres.
  function distance(mask, ni, nj, da, db) {
    var BIG = 1e20, D = new Float64Array(ni * nj), m = Math.max(ni, nj), f = new Float64Array(m), d = new Float64Array(m), v = new Int32Array(m), z = new Float64Array(m + 1), i, j;
    for (i = 0; i < ni * nj; i++) D[i] = mask[i] ? 0 : BIG;
    function line(n, w) {
      var k = 0, q, s; v[0] = 0; z[0] = -Infinity; z[1] = Infinity;
      for (q = 1; q < n; q++) { do { s = (f[q] + w * q * q - f[v[k]] - w * v[k] * v[k]) / (2 * w * (q - v[k])); } while (s <= z[k] && k-- >= 0); k++; v[k] = q; z[k] = s; z[k + 1] = Infinity; }
      for (q = 0, k = 0; q < n; q++) { while (z[k + 1] < q) k++; d[q] = w * (q - v[k]) * (q - v[k]) + f[v[k]]; }
    }
    for (j = 0; j < nj; j++) { for (i = 0; i < ni; i++) f[i] = D[i * nj + j]; line(ni, da * da); for (i = 0; i < ni; i++) D[i * nj + j] = d[i]; }
    for (i = 0; i < ni; i++) { for (j = 0; j < nj; j++) f[j] = D[i * nj + j]; line(nj, db * db); for (j = 0; j < nj; j++) D[i * nj + j] = d[j]; }
    for (i = 0; i < D.length; i++) D[i] = Math.sqrt(D[i]);
    return D;
  }
  function segCross(p, q, r, s) {
    function o(a, b, c) { return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]); }
    return o(p, q, r) * o(p, q, s) <= 0 && o(r, s, p) * o(r, s, q) <= 0 && (o(p, q, r) !== 0 || o(p, q, s) !== 0);
  }
  // Which links between neighbouring cells does a fault trace cut? A: (i,j)-(i+1,j). B: (i,j)-(i,j+1).
  function blocks(barriers, ni, nj) {
    var A = new Uint8Array(ni * nj), B = new Uint8Array(ni * nj);
    (barriers || []).forEach(function (line) {
      for (var k = 1; k < line.length; k++) {
        var p = line[k - 1], q = line[k];
        for (var i = Math.max(0, Math.floor(Math.min(p[0], q[0])) - 1); i <= Math.min(ni - 1, Math.ceil(Math.max(p[0], q[0])) + 1); i++)
          for (var j = Math.max(0, Math.floor(Math.min(p[1], q[1])) - 1); j <= Math.min(nj - 1, Math.ceil(Math.max(p[1], q[1])) + 1); j++) {
            if (segCross(p, q, [i, j], [i + 1, j])) A[i * nj + j] = 1;
            if (segCross(p, q, [i, j], [i, j + 1])) B[i * nj + j] = 1;
          }
      }
    });
    return { A: A, B: B };
  }
  /* Minimum curvature: make the sum of squared second differences as small as possible. A flat or evenly dipping
     surface costs nothing, so a plane comes back as a plane. It is solved in two steps. First directly on a grid with
     every s-th node, each pick pulling on the four nodes around it. Then on every cell with the picks held. */
  function stencils(ni, nj, da, db, tension) {
    var ref = Math.sqrt(da * db), wa = Math.pow(ref / da, 4), wb = Math.pow(ref / db, 4);
    return [{ o: [0, nj, 2 * nj], c: [1, -2, 1], w: wa }, { o: [0, 1, 2], c: [1, -2, 1], w: wb }, { o: [0, 1, nj, nj + 1], c: [1, -1, -1, 1], w: 2 * Math.sqrt(wa * wb) },
      { o: [0, nj], c: [-1, 1], w: tension * (ref / da) * (ref / da) }, { o: [0, 1], c: [-1, 1], w: tension * (ref / db) * (ref / db) }];
  }
  // every place a stencil fits: all its cells in the domain and no fault through it
  function places(types, dom, free, ni, nj, blk) {
    var A = blk.A, B = blk.B, lists = [[], [], [], [], []], i, j, k;
    function use(t, at) { var o = types[t].o, any = free ? 0 : 1; for (var q = 0; q < o.length; q++) { if (!dom[at + o[q]]) return; if (free) any |= free[at + o[q]]; } if (any) lists[t].push(at); }
    for (i = 0; i < ni; i++) for (j = 0; j < nj; j++) {
      k = i * nj + j;
      if (i + 2 < ni && !A[k] && !A[k + nj]) use(0, k);
      if (j + 2 < nj && !B[k] && !B[k + 1]) use(1, k);
      if (i + 1 < ni && j + 1 < nj && !A[k] && !A[k + 1] && !B[k] && !B[k + nj]) use(2, k);
      if (i + 1 < ni && !A[k]) use(3, k);
      if (j + 1 < nj && !B[k]) use(4, k);
    }
    types.forEach(function (t, q) { t.l = Int32Array.from(lists[q]); });
  }
  function* coarse(vals, dom, ni, nj, da, db, barriers) {
    var s = 1, mi, mj;
    for (;; s++) { mi = Math.ceil((ni - 1) / s) + 1; mj = Math.ceil((nj - 1) / s) + 1; var m = Math.min(mi, mj); if (mi * mj * (2 * m + 1) * (2 * m + 1) / 2 < 6e8) break; }
    var n = mi * mj, byRow = mj <= mi, cd = new Uint8Array(n), i, j, k, a, b, q, r;
    function pos(k) { var x = (k / mj) | 0, y = k % mj; return byRow ? k : y * mi + x; } // order along the short side keeps the band narrow
    for (i = 0; i < ni; i++) for (j = 0; j < nj; j++) if (dom[i * nj + j]) { a = (i / s) | 0; b = (j / s) | 0; for (q = a; q <= Math.min(mi - 1, a + 1); q++) for (r = b; r <= Math.min(mj - 1, b + 1); r++) cd[q * mj + r] = 1; }
    var blk = blocks((barriers || []).map(function (l) { return l.map(function (p) { return [p[0] / s, p[1] / s]; }); }), mi, mj);
    yield 0;
    var types = stencils(mi, mj, da * s, db * s, 1e-6); places(types, cd, null, mi, mj, blk);
    var bw = Math.max(2 * Math.min(mi, mj), Math.min(mi, mj) + 1), W = bw + 1, L = new Float64Array(n * W), rhs = new Float64Array(n); // L[row * W + (row - column)]
    function add(p, q, v) { if (p >= q) L[p * W + p - q] += v; }
    types.forEach(function (T) { for (var z = 0; z < T.l.length; z++) for (var p = 0; p < T.o.length; p++) for (var u = 0; u < T.o.length; u++) add(pos(T.l[z] + T.o[p]), pos(T.l[z] + T.o[u]), T.w * T.c[p] * T.c[u]); });
    yield 0;
    var at = [0, 0, 0, 0], f = [0, 0, 0, 0], WD = 100;
    for (i = 0; i < ni; i++) for (j = 0; j < nj; j++) {
      var v = vals[i * nj + j]; if (v !== v) continue;
      a = Math.min(mi - 2, (i / s) | 0); b = Math.min(mj - 2, (j / s) | 0); a = Math.max(0, a); b = Math.max(0, b);
      var fx = mi > 1 ? i / s - a : 0, fy = mj > 1 ? j / s - b : 0, c = 0;
      for (q = 0; q < 2; q++) for (r = 0; r < 2; r++) { var w = (q ? fx : 1 - fx) * (r ? fy : 1 - fy); if (w > 1e-9) { at[c] = pos(Math.min(mi - 1, a + q) * mj + Math.min(mj - 1, b + r)); f[c] = w; c++; } }
      for (q = 0; q < c; q++) { rhs[at[q]] += WD * f[q] * v; for (r = 0; r < c; r++) add(at[q], at[r], WD * f[q] * f[r]); }
    }
    yield 0;
    for (i = 0; i < n; i++) { // banded Cholesky
      var j0 = Math.max(0, i - bw), ri = i * W + i;
      for (j = j0; j <= i; j++) {
        var sum = L[ri - j], rj = j * W + j;
        for (k = j0; k < j; k++) { var x = L[ri - k]; if (x !== 0) sum -= x * L[rj - k]; }
        if (j < i) L[ri - j] = L[j * W] ? sum / L[j * W] : 0; else L[i * W] = sum > 1e-12 ? Math.sqrt(sum) : 0;
      }
      if (i % 100 === 99) yield i / n;
    }
    yield 1;
    var y = new Float64Array(n);
    for (i = 0; i < n; i++) { var t = rhs[i]; for (k = Math.max(0, i - bw); k < i; k++) t -= L[i * W + i - k] * y[k]; y[i] = L[i * W] ? t / L[i * W] : 0; }
    for (i = n - 1; i >= 0; i--) { var t2 = y[i]; for (k = i + 1; k <= Math.min(n - 1, i + bw); k++) t2 -= L[k * W + k - i] * y[k]; y[i] = L[i * W] ? t2 / L[i * W] : 0; }
    var u = new Float64Array(ni * nj);
    for (i = 0; i < ni; i++) for (j = 0; j < nj; j++) {
      k = i * nj + j; if (!dom[k]) continue;
      a = Math.max(0, Math.min(mi - 2, (i / s) | 0)); b = Math.max(0, Math.min(mj - 2, (j / s) | 0));
      var gx = mi > 1 ? i / s - a : 0, gy = mj > 1 ? j / s - b : 0, S = 0, Wt = 0;
      for (q = 0; q < 2; q++) for (r = 0; r < 2; r++) { var node = Math.min(mi - 1, a + q) * mj + Math.min(mj - 1, b + r), ww = (q ? gx : 1 - gx) * (r ? gy : 1 - gy); if (cd[node]) { S += ww * y[pos(node)]; Wt += ww; } }
      u[k] = Wt ? S / Wt : 0;
    }
    return u;
  }
  // Conjugate gradients on the free cells, starting from u.
  function* polish(u, free, dom, ni, nj, da, db, blk, maxIt) {
    var n = ni * nj, types = stencils(ni, nj, da, db, 1e-6), k; yield 1; places(types, dom, free, ni, nj, blk); yield 1;
    var idx = []; for (k = 0; k < n; k++) if (free[k]) idx.push(k); idx = Int32Array.from(idx); if (!idx.length) return;
    function apply(p, out) {
      out.fill(0);
      for (var t = 0; t < 5; t++) {
        var T = types[t], l = T.l, o0 = T.o[0], o1 = T.o[1], o2 = T.o[2], o3 = T.o[3], c0 = T.c[0], c1 = T.c[1], c2 = T.c[2], c3 = T.c[3], w = T.w, m = T.o.length, s, v, x;
        for (s = 0; s < l.length; s++) { x = l[s]; v = c0 * p[x + o0] + c1 * p[x + o1]; if (m > 2) v += c2 * p[x + o2]; if (m > 3) v += c3 * p[x + o3]; v *= w; out[x + o0] += c0 * v; out[x + o1] += c1 * v; if (m > 2) out[x + o2] += c2 * v; if (m > 3) out[x + o3] += c3 * v; }
      }
    }
    var diag = new Float64Array(n); types.forEach(function (T) { for (var s = 0; s < T.l.length; s++) for (var q = 0; q < T.o.length; q++) diag[T.l[s] + T.o[q]] += T.w * T.c[q] * T.c[q]; });
    var r = new Float64Array(n), z = new Float64Array(n), p = new Float64Array(n), Ap = new Float64Array(n), rz = 0, q, it;
    apply(u, Ap);
    for (q = 0; q < idx.length; q++) { k = idx[q]; r[k] = -Ap[k]; z[k] = diag[k] ? r[k] / diag[k] : 0; p[k] = z[k]; rz += r[k] * z[k]; }
    for (it = 0; it < maxIt && rz > 0; it++) {
      apply(p, Ap); var pAp = 0; for (q = 0; q < idx.length; q++) pAp += p[idx[q]] * Ap[idx[q]];
      if (!(pAp > 0)) break;
      var al = rz / pAp, next = 0, step = 0;
      for (q = 0; q < idx.length; q++) { k = idx[q]; u[k] += al * p[k]; r[k] -= al * Ap[k]; z[k] = diag[k] ? r[k] / diag[k] : 0; next += r[k] * z[k]; step += z[k] * z[k]; }
      if (Math.sqrt(step / idx.length) < 2e-4) break;
      var be = next / rz; rz = next; for (q = 0; q < idx.length; q++) { k = idx[q]; p[k] = z[k] + be * p[k]; }
      if (it % 2) yield it / maxIt;
    }
  }
  // Which cells can be reached from a pick without crossing a fault?
  function reach(known, dom, ni, nj, blk) {
    var seen = new Uint8Array(ni * nj), q = new Int32Array(ni * nj), h = 0, t = 0, k;
    for (k = 0; k < ni * nj; k++) if (known[k]) { seen[k] = 1; q[t++] = k; }
    function go(to, cut) { if (!seen[to] && dom[to] && !cut) { seen[to] = 1; q[t++] = to; } }
    while (h < t) { k = q[h++]; var i = (k / nj) | 0, j = k % nj; if (i > 0) go(k - nj, blk.A[k - nj]); if (i < ni - 1) go(k + nj, blk.A[k]); if (j > 0) go(k - 1, blk.B[k - 1]); if (j < nj - 1) go(k + 1, blk.B[k]); }
    return seen;
  }
  function* level(grid, dom, ni, nj, da, db, barriers) {
    var n = ni * nj, known = new Uint8Array(n), vals = new Float64Array(n), free = new Uint8Array(n), k, sum = 0, cnt = 0, any = 0;
    for (k = 0; k < n; k++) if (grid[k] === grid[k]) { known[k] = 1; dom[k] = 1; sum += grid[k]; cnt++; }
    yield 0;
    var mean = sum / cnt, blk = blocks(barriers, ni, nj), seen = reach(known, dom, ni, nj, blk);
    for (k = 0; k < n; k++) { vals[k] = known[k] ? grid[k] - mean : NaN; if (!seen[k]) dom[k] = 0; if (dom[k] && !known[k]) { free[k] = 1; any = 1; } }
    var u = any ? yield* coarse(vals, dom, ni, nj, da, db, barriers) : new Float64Array(n);
    for (k = 0; k < n; k++) if (known[k]) u[k] = vals[k];
    if (any) yield* polish(u, free, dom, ni, nj, da, db, blk, 80);
    for (k = 0; k < n; k++) u[k] = dom[k] ? u[k] + mean : NaN;
    return u;
  }
  // Smoothing: 1-2-1 passes along both axes, only where both neighbours exist, so an even slope is not changed.
  function* smoothGen(g, ni, nj, da, db, radius, blk) {
    var pa = Math.round(radius * radius / (da * da) / 2), pb = Math.round(radius * radius / (db * db) / 2), P = Math.max(pa, pb), cur = Float64Array.from(g), nxt = new Float64Array(g.length), it, i, j, k, axis, t;
    for (it = 0; it < P; it++) {
      for (axis = 0; axis < 2; axis++) {
        if (it >= (axis ? pb : pa)) continue;
        var s = axis ? 1 : nj, cut = axis ? blk.B : blk.A;
        for (i = 0, k = 0; i < ni; i++) for (j = 0; j < nj; j++, k++) {
          var v = cur[k], inside = axis ? j > 0 && j < nj - 1 : i > 0 && i < ni - 1;
          if (inside && !cut[k] && !cut[k - s]) { var m = (cur[k - s] + 2 * v + cur[k + s]) / 4; if (m === m) v = m; }
          nxt[k] = v;
        }
        t = cur; cur = nxt; nxt = t;
      }
      if (it % 4 === 3) yield it / P;
    }
    return cur;
  }
  /* options: da, db (metres between inlines and between crosslines), maxDist (m, cells further from a pick stay empty),
     smooth (m), barriers (fault traces [[[a, b], ...], ...]). Returns a Float32Array with .filled (1 = interpolated). */
  function* fillGen(grid, ni, nj, o) {
    o = o || {};
    var n = ni * nj, da = o.da || 1, db = o.db || da, max = o.maxDist === undefined ? 20 * Math.max(da, db) : o.maxDist, known = new Uint8Array(n), any = 0, k, out;
    for (k = 0; k < n; k++) if (!isNaN(grid[k])) { known[k] = 1; any = 1; }
    out = nanGrid(n);
    if (any) {
      var dist = distance(known, ni, nj, da, db), dom = new Uint8Array(n);
      for (k = 0; k < n; k++) dom[k] = dist[k] <= max + 1e-9 ? 1 : 0;
      yield 0;
      var u = yield* level(grid, dom, ni, nj, da, db, o.barriers);
      if (o.smooth > 0) u = yield* smoothGen(u, ni, nj, da, db, o.smooth, blocks(o.barriers, ni, nj));
      out.set(u);
    }
    out.filled = new Uint8Array(n); for (k = 0; k < n; k++) out.filled[k] = !known[k] && !isNaN(out[k]) ? 1 : 0;
    return out;
  }
  function fill(grid, ni, nj, o) { var g = fillGen(grid, ni, nj, o), r; do r = g.next(); while (!r.done); return r.value; }
  function fillAsync(grid, ni, nj, o, progress) {
    var g = fillGen(grid, ni, nj, o);
    return new Promise(function (done, fail) { (function step() { try { var t = Date.now(), r; do r = g.next(); while (!r.done && Date.now() - t < 40); if (r.done) return done(r.value); if (progress) progress(r.value); setTimeout(step, 0); } catch (e) { fail(e); } })(); });
  }

  /* ---------- time to depth ---------- */
  // Pairs are [two-way time ms, depth m below sea level].
  function fitPoly(pairs) { // z = c1 t + c2 t^2, through zero at sea level
    var s2 = 0, s3 = 0, s4 = 0, r1 = 0, r2 = 0;
    pairs.forEach(function (p) { var t = p[0] / 1000; s2 += t * t; s3 += t * t * t; s4 += t * t * t * t; r1 += t * p[1]; r2 += t * t * p[1]; });
    var det = s2 * s4 - s3 * s3; if (!(Math.abs(det) > 1e-12)) return null;
    var c1 = (r1 * s4 - r2 * s3) / det, c2 = (s2 * r2 - s3 * r1) / det;
    return { kind: 'poly', c1: c1, c2: c2, z: function (ms) { var t = ms / 1000; return c1 * t + c2 * t * t; } };
  }
  function fitV0k(pairs) { // speed v = V0 + k z, so z = V0 (exp(k T) - 1) / k with T the one-way time
    function at(k) { var sxz = 0, sxx = 0, e = 0, x = pairs.map(function (p) { var T = p[0] / 2000; return Math.abs(k) < 1e-9 ? T : (Math.exp(k * T) - 1) / k; }); pairs.forEach(function (p, i) { sxz += x[i] * p[1]; sxx += x[i] * x[i]; }); var v0 = sxx ? sxz / sxx : NaN; pairs.forEach(function (p, i) { var d = v0 * x[i] - p[1]; e += d * d; }); return { v0: v0, k: k, e: e }; }
    if (pairs.length < 2) return null;
    var lo = -1, hi = 3, best = null, i, r;
    for (r = 0; r < 4; r++) { for (i = 0; i <= 40; i++) { var q = at(lo + (hi - lo) * i / 40); if (!best || q.e < best.e) best = q; } var w = (hi - lo) / 40; lo = best.k - w; hi = best.k + w; }
    var v0 = best.v0, k = best.k;
    return { kind: 'v0k', v0: v0, k: k, z: function (ms) { var T = ms / 2000; return Math.abs(k) < 1e-9 ? v0 * T : v0 * (Math.exp(k * T) - 1) / k; } };
  }
  function rms(model, pairs) { var s = 0; pairs.forEach(function (p) { var d = model.z(p[0]) - p[1]; s += d * d; }); return pairs.length ? Math.sqrt(s / pairs.length) : NaN; }
  function solveLin(M, v) { // Gauss with pivoting
    var n = v.length, i, j, r; M = M.map(function (row, q) { return row.concat(v[q]); });
    for (i = 0; i < n; i++) { var m = i; for (r = i + 1; r < n; r++) if (Math.abs(M[r][i]) > Math.abs(M[m][i])) m = r; var t = M[i]; M[i] = M[m]; M[m] = t; if (!M[i][i]) return null; for (r = 0; r < n; r++) if (r !== i) { var f = M[r][i] / M[i][i]; for (j = i; j <= n; j++) M[r][j] -= f * M[i][j]; } }
    return M.map(function (row, q) { return row[n] / row[q]; });
  }
  /* A smooth surface through [x, y, value] points that honours them exactly and returns to their mean far away. */
  function surface(pts, range) {
    var mean = pts.reduce(function (s, p) { return s + p[2]; }, 0) / pts.length;
    function cov(d) { var r = d / range * 2; return (1 + r) * Math.exp(-r); }
    var w = solveLin(pts.map(function (p, i) { return pts.map(function (q, j) { return cov(Math.hypot(p[0] - q[0], p[1] - q[1])) + (i === j ? 1e-9 : 0); }); }), pts.map(function (p) { return p[2] - mean; }));
    return function (x, y) { if (!w) return mean; var v = mean; for (var i = 0; i < pts.length; i++) v += w[i] * cov(Math.hypot(x - pts[i][0], y - pts[i][1])); return v; };
  }
  /* Depth of every cell of a time grid. model: {z: function (ms)} for one function for the whole map, or
     {vel: function (x, y)} for an average velocity map (depth = V t / 2) with xy(a, b) -> [x, y]. */
  function convert(t, ni, nj, model, xy) {
    var out = nanGrid(ni * nj), i, j, k;
    if (model.z) { var lut = new Map(); for (k = 0; k < ni * nj; k++) { var v = t[k]; if (v === v) { var z = lut.get(v); if (z === undefined) { z = model.z(v); if (lut.size < 60000) lut.set(v, z); } out[k] = z; } } }
    else { // velocity changes slowly, so it is worked out every 4th cell and interpolated
      var S = 4, mi = Math.ceil((ni - 1) / S) + 1, mj = Math.ceil((nj - 1) / S) + 1, V = new Float64Array(mi * mj);
      for (i = 0; i < mi; i++) for (j = 0; j < mj; j++) { var p = xy(i * S, j * S); V[i * mj + j] = model.vel(p[0], p[1]); }
      for (i = 0, k = 0; i < ni; i++) for (j = 0; j < nj; j++, k++) {
        if (t[k] !== t[k]) continue;
        var x = i / S, y = j / S, a = Math.min(mi - 2, x | 0), b = Math.min(mj - 2, y | 0); a = Math.max(0, a); b = Math.max(0, b);
        var fx = x - a, fy = y - b, a2 = Math.min(a + 1, mi - 1), b2 = Math.min(b + 1, mj - 1);
        var vel = (V[a * mj + b] * (1 - fy) + V[a * mj + b2] * fy) * (1 - fx) + (V[a2 * mj + b] * (1 - fy) + V[a2 * mj + b2] * fy) * fx;
        out[k] = vel * t[k] / 2000;
      }
      // cells around each well are worked out exactly, so the tie is not blurred by the interpolation above
      (model.wells || []).forEach(function (q) {
        var ra = Math.floor(q.a), rb = Math.floor(q.b);
        for (var a = Math.max(0, ra - 1); a <= Math.min(ni - 1, ra + 2); a++) for (var b = Math.max(0, rb - 1); b <= Math.min(nj - 1, rb + 2); b++) { var k = a * nj + b; if (t[k] === t[k]) { var p = xy(a, b); out[k] = model.vel(p[0], p[1]) * t[k] / 2000; } }
      });
    }
    return out;
  }

  /* ---------- structure ---------- */
  function bilinear(g, ni, nj, a, b) { // ignores empty neighbours; NaN outside the grid
    if (a < -.5 || b < -.5 || a > ni - .5 || b > nj - .5) return NaN;
    var i = Math.max(0, Math.min(ni - 2, Math.floor(a))), j = Math.max(0, Math.min(nj - 2, Math.floor(b))), u = Math.max(0, Math.min(1, a - i)), v = Math.max(0, Math.min(1, b - j)), s = 0, w = 0, p, q;
    for (p = 0; p < 2; p++) for (q = 0; q < 2; q++) { var x = g[Math.min(ni - 1, i + p) * nj + Math.min(nj - 1, j + q)], f = (p ? u : 1 - u) * (q ? v : 1 - v); if (x === x) { s += f * x; w += f; } }
    return w > .5 ? s / w : NaN;
  }
  function highest(z) { var best = -1, k; for (k = 0; k < z.length; k++) if (z[k] === z[k] && (best < 0 || z[k] < z[best])) best = k; return best; }
  function climb(z, ni, nj, k) { // walk up the structure (to smaller depth) from a cell
    for (;;) { var i = (k / nj) | 0, j = k % nj, best = k, a, b; for (a = Math.max(0, i - 1); a <= Math.min(ni - 1, i + 1); a++) for (b = Math.max(0, j - 1); b <= Math.min(nj - 1, j + 1); b++) if (z[a * nj + b] < z[best]) best = a * nj + b; if (best === k) return k; k = best; }
  }
  /* Flood from the crest, always taking the shallowest cell next. The closure ends where the flood reaches a higher
     culmination (spill point) or the edge of the data (closure not proven). Depth or time, positive down.
     options: seed [a, b], minRelief (smaller bumps are not treated as their own structure). */
  function closure(z, ni, nj, o) {
    o = o || {};
    var k = o.seed ? Math.round(o.seed[0]) * nj + Math.round(o.seed[1]) : highest(z);
    if (!(k >= 0 && k < ni * nj) || z[k] !== z[k]) return null;
    k = climb(z, ni, nj, k);
    var crest = k, lv = z[k], spillCell = k, spillAt = 0, seen = new Uint8Array(ni * nj), heap = [], order = [], edge = false, a, b;
    function push(c) { var h = heap, i = h.length; h.push(c); while (i) { var p = (i - 1) >> 1; if (z[h[p]] <= z[c]) break; h[i] = h[p]; i = p; } h[i] = c; }
    function pop() { var h = heap, top = h[0], last = h.pop(), i = 0, n = h.length; if (n) { for (;;) { var c = 2 * i + 1; if (c >= n) break; if (c + 1 < n && z[h[c + 1]] < z[h[c]]) c++; if (z[h[c]] >= z[last]) break; h[i] = h[c]; i = c; } h[i] = last; } return top; }
    push(k); seen[k] = 1;
    while (heap.length) {
      var c = pop(), i = (c / nj) | 0, j = c % nj;
      if (z[c] < z[crest]) { if (lv - z[crest] >= (o.minRelief || 0)) break; crest = c; }
      order.push(c);
      if (z[c] > lv) { lv = z[c]; spillCell = c; spillAt = order.length - 1; }
      var rim = i === 0 || j === 0 || i === ni - 1 || j === nj - 1;
      for (a = Math.max(0, i - 1); a <= Math.min(ni - 1, i + 1); a++) for (b = Math.max(0, j - 1); b <= Math.min(nj - 1, j + 1); b++) { var m = a * nj + b; if (z[m] !== z[m]) rim = true; else if (!seen[m]) { seen[m] = 1; push(m); } }
      if (rim) { edge = true; spillCell = c; spillAt = order.length - 1; break; }
    }
    var region = new Uint8Array(ni * nj), cells = 0, q;
    for (q = 0; q <= spillAt && q < order.length; q++) if (z[order[q]] < lv) { region[order[q]] = 1; cells++; }
    return { crest: [(crest / nj) | 0, crest % nj], crestZ: z[crest], spill: [(spillCell / nj) | 0, spillCell % nj], spillZ: lv, height: lv - z[crest], cells: cells, region: region, edge: edge };
  }
  function inPolygon(x, y, poly) { var inside = false; for (var i = 0, j = poly.length - 1; i < poly.length; j = i++) { var p = poly[i], q = poly[j]; if ((p[1] > y) !== (q[1] > y) && x < (q[0] - p[0]) * (y - p[1]) / (q[1] - p[1]) + p[0]) inside = !inside; } return inside; }
  function polyMask(ni, nj, poly) { var m = new Uint8Array(ni * nj); if (poly.length > 2) for (var i = 0; i < ni; i++) for (var j = 0; j < nj; j++) if (inPolygon(i, j, poly)) m[i * nj + j] = 1; return m; }
  /* Gross rock volume above a contact. o: top, base (grids) or thickness (m), contact (m), region (mask), cellArea (m2). */
  function volume(o) {
    var grv = 0, cells = 0, noBase = 0, crossed = 0, maxCol = 0, top = o.top, k;
    for (k = 0; k < top.length; k++) {
      if (o.region && !o.region[k]) continue;
      var t = top[k]; if (!(t < o.contact)) continue;
      var b = o.base ? o.base[k] : t + o.thickness;
      if (b !== b) { noBase++; continue; }
      if (b < t) crossed++;
      var c = Math.min(b, o.contact) - t; if (c > 0) { grv += c * o.cellArea; cells++; maxCol = Math.max(maxCol, o.contact - t); }
    }
    return { grv: grv, area: cells * o.cellArea, cells: cells, noBase: noBase, crossed: crossed, column: maxCol };
  }
  /* Oil: STOIIP (stock tank m3 and stb) = GRV NG phi (1-Sw) / Bo. Gas: GIIP (Sm3 and scf) = GRV NG phi (1-Sw) / Bg. */
  function inPlace(o) {
    var pore = o.grv * o.ntg * o.phi, hc = pore * (1 - o.sw), fvf = o.fluid === 'gas' ? o.bg : o.bo, sm3 = hc / fvf;
    return { nrv: o.grv * o.ntg, pore: pore, hcpv: hc, sm3: sm3, stb: sm3 * BBL, scf: sm3 * FT3 };
  }
  /* Net to gross and porosity over net reservoir, water saturation over net pay, each weighted by thickness.
     rows: [{gross, net, pay, netPhi, phi, sw}], one per well. */
  function rockAverage(rows) {
    var G = 0, N = 0, Np = 0, H = 0, Hs = 0;
    rows.forEach(function (r) { G += r.gross; if (r.net) { N += r.net; Np += r.netPhi * r.net; } if (r.pay) { H += r.phi * r.pay; Hs += r.sw * r.phi * r.pay; } });
    return { ntg: G ? N / G : NaN, phi: N ? Np / N : NaN, sw: H ? Hs / H : NaN };
  }

  /* ---------- contours, dip, export ---------- */
  function niceStep(span, parts) { var r = span / parts, p = Math.pow(10, Math.floor(Math.log10(r))), m = r / p; return (m > 5 ? 10 : m > 2 ? 5 : m > 1 ? 2 : 1) * p; }
  function range(g) { var lo = Infinity, hi = -Infinity; for (var k = 0; k < g.length; k++) { var v = g[k]; if (v < lo) lo = v; if (v > hi) hi = v; } return lo <= hi ? [lo, hi] : null; }
  /* Marching squares. Returns [{level, pts: [[a, b], ...]}], segments joined into lines. */
  function contours(g, ni, nj, step) {
    var r = range(g), out = []; if (!r || !(step > 0) || (r[1] - r[0]) / step > 400) return out;
    var by = new Map(), i, j;
    for (i = 0; i < ni - 1; i++) for (j = 0; j < nj - 1; j++) {
      var k = i * nj + j, v = [g[k], g[k + 1], g[k + nj + 1], g[k + nj]];
      if (v[0] !== v[0] || v[1] !== v[1] || v[2] !== v[2] || v[3] !== v[3]) continue;
      var lo = Math.min(v[0], v[1], v[2], v[3]), hi = Math.max(v[0], v[1], v[2], v[3]);
      for (var n = Math.ceil(lo / step); n * step <= hi; n++) {
        var L = n * step, hit = [], e = [[0, 1, k * 2 + 1, i, j, 0, 1], [1, 2, (k + 1) * 2, i, j + 1, 1, 0], [3, 2, (k + nj) * 2 + 1, i + 1, j, 0, 1], [0, 3, k * 2, i, j, 1, 0]];
        for (var s = 0; s < 4; s++) { var p = e[s][0], q = e[s][1]; if ((v[p] >= L) !== (v[q] >= L)) { var f = (L - v[p]) / (v[q] - v[p]); hit.push({ key: e[s][2], at: [e[s][3] + f * e[s][5], e[s][4] + f * e[s][6]] }); } }
        if (hit.length < 2) continue;
        var list = by.get(n); if (!list) by.set(n, list = []);
        if (hit.length === 4) { var mid = (v[0] + v[1] + v[2] + v[3]) / 4 >= L; if (mid === (v[0] >= L)) list.push([hit[0], hit[1]], [hit[2], hit[3]]); else list.push([hit[3], hit[0]], [hit[1], hit[2]]); } else list.push([hit[0], hit[1]]);
      }
    }
    by.forEach(function (segs, n) {
      var at = new Map(), used = new Uint8Array(segs.length);
      segs.forEach(function (s, q) { s.forEach(function (e) { var l = at.get(e.key); if (l) l.push(q); else at.set(e.key, [q]); }); });
      segs.forEach(function (s, q) {
        if (used[q]) return; used[q] = 1; var line = [s[0], s[1]];
        for (var end = 0; end < 2; end++) { for (;;) { var tail = line[line.length - 1], nx = (at.get(tail.key) || []).filter(function (x) { return !used[x]; })[0]; if (nx === undefined) break; used[nx] = 1; line.push(segs[nx][0].key === tail.key ? segs[nx][1] : segs[nx][0]); } line.reverse(); }
        out.push({ level: +(n * step).toPrecision(10), pts: line.map(function (e) { return e.at; }) });
      });
    });
    return out;
  }
  /* Slope in map coordinates, value per metre. ui, ux: metres moved on the map per inline and per crossline position. */
  function gradient(g, ni, nj, ui, ux) {
    var det = ui[0] * ux[1] - ui[1] * ux[0], out = nanGrid(ni * nj), i, j, k;
    function d(k, s, lo, hi) { var p = lo ? g[k - s] : NaN, q = hi ? g[k + s] : NaN; return p === p && q === q ? (q - p) / 2 : q === q ? q - g[k] : p === p ? g[k] - p : NaN; }
    for (i = 0, k = 0; i < ni; i++) for (j = 0; j < nj; j++, k++) { if (g[k] !== g[k]) continue; var za = d(k, nj, i > 0, i < ni - 1), zb = d(k, 1, j > 0, j < nj - 1); out[k] = Math.hypot((za * ux[1] - zb * ui[1]) / det, (ui[0] * zb - ux[0] * za) / det); }
    return out;
  }
  /* Where the sticks of a fault cross the horizon: a line in grid positions, ordered along its long direction. */
  function faultTrace(sticks, at) {
    var pts = [];
    sticks.forEach(function (s) {
      var p = s.slice().sort(function (x, y) { return x[2] - y[2]; });
      for (var i = 1; i < p.length; i++) {
        var f0 = p[i - 1][2] - at(p[i - 1][0], p[i - 1][1]), f1 = p[i][2] - at(p[i][0], p[i][1]);
        if (f0 === f0 && f1 === f1 && f0 <= 0 && f1 >= 0 && f1 > f0) { var u = -f0 / (f1 - f0); pts.push([p[i - 1][0] + u * (p[i][0] - p[i - 1][0]), p[i - 1][1] + u * (p[i][1] - p[i - 1][1])]); break; }
      }
    });
    if (pts.length < 2) return pts;
    var ma = 0, mb = 0; pts.forEach(function (p) { ma += p[0] / pts.length; mb += p[1] / pts.length; });
    var xx = 0, yy = 0, xy = 0; pts.forEach(function (p) { xx += (p[0] - ma) * (p[0] - ma); yy += (p[1] - mb) * (p[1] - mb); xy += (p[0] - ma) * (p[1] - mb); });
    var th = Math.atan2(2 * xy, xx - yy) / 2, c = Math.cos(th), s = Math.sin(th);
    return pts.sort(function (p, q) { return (p[0] - q[0]) * c + (p[1] - q[1]) * s; });
  }
  function toXYZ(g, ni, nj, xy, il, xl, title) {
    var out = ['# ' + title, '# X Y Z inline crossline'], i, j;
    for (i = 0; i < ni; i++) for (j = 0; j < nj; j++) { var v = g[i * nj + j]; if (v === v) { var p = xy(i, j); out.push(p[0].toFixed(2) + ' ' + p[1].toFixed(2) + ' ' + v.toFixed(3) + ' ' + il(i) + ' ' + xl(j)); } }
    return out.join('\n') + '\n';
  }
  /* The same grid on north-up squares, which grid file formats need. at(x, y) -> [a, b]. Row 0 is north. */
  function northUp(g, ni, nj, xy, at, cell) {
    var c = [xy(0, 0), xy(0, nj - 1), xy(ni - 1, 0), xy(ni - 1, nj - 1)], xs = c.map(function (p) { return p[0]; }), ys = c.map(function (p) { return p[1]; }), x0 = Math.min.apply(null, xs), y0 = Math.min.apply(null, ys);
    var nx = Math.floor((Math.max.apply(null, xs) - x0) / cell) + 1, ny = Math.floor((Math.max.apply(null, ys) - y0) / cell) + 1, out = nanGrid(nx * ny), r, q;
    for (r = 0; r < ny; r++) for (q = 0; q < nx; q++) { var p = at(x0 + q * cell, y0 + (ny - 1 - r) * cell); out[r * nx + q] = bilinear(g, ni, nj, p[0], p[1]); }
    return { data: out, nx: nx, ny: ny, xmin: x0, xmax: x0 + (nx - 1) * cell, ymin: y0, ymax: y0 + (ny - 1) * cell };
  }
  /* ZMAP+ grid, layout as read and written by GDAL's ZMap driver (frmts/zmap): values go column by column from west,
     each column from north to south. The limits here are node positions (GDAL: ZMAP_PIXEL_IS_POINT=TRUE). */
  function toZmap(n, name) {
    var NULL = -99999, W = 15, per = 5, r, c;
    function right(v, w) { v = String(v); while (v.length < w) v = ' ' + v; return v; }
    var out = ['! ' + name, '@GRID FILE, GRID, ' + per, [right(W, 10), right(NULL.toFixed(4), 14), right('', 10), right(4, 10), right(1, 10)].join(','), [right(n.ny, 10), right(n.nx, 10), right(n.xmin.toFixed(2), 14), right(n.xmax.toFixed(2), 14), right(n.ymin.toFixed(2), 14), right(n.ymax.toFixed(2), 14)].join(','), '0.0, 0.0, 0.0', '@'];
    for (c = 0; c < n.nx; c++) { var line = ''; for (r = 0; r < n.ny; r++) { var v = n.data[r * n.nx + c]; line += right((v === v ? v : NULL).toFixed(4), W); if (r % per === per - 1 || r === n.ny - 1) { out.push(line); line = ''; } } }
    return out.join('\n') + '\n';
  }

  /* ---------- wells, shared with other pages ---------- */
  function key(s) { return String(s || '').replace(/\([^)]*\)/g, '').toUpperCase().replace(/[^A-Z0-9]/g, '').replace(/^TOP/, ''); }
  function subsea(w, md) { // MD in the well's unit -> metres below sea level
    if (w.kb === null || w.kb === undefined) return NaN;
    var f = w.unit === 'ft' ? FT : 1, t = w.calc && w.calc.TVDSS;
    if (t) { var d = w.depth, i = 1; while (i < d.length - 1 && d[i] < md) i++; var v = t[i - 1] + (t[i] - t[i - 1]) * (md - d[i - 1]) / ((d[i] - d[i - 1]) || 1); if (v === v) return v * f; }
    return md * f - w.kb;
  }
  function wellPairs(w, td, up) { // [twt ms, depth m below seismic time 0] from a tie or checkshot; up: height of time 0 above sea level, m
    if (!td) return [];
    return td.points.map(function (p) { return [p[1], subsea(w, p[0]) + (up || 0)]; }).filter(function (p) { return p[0] > 0 && p[1] > 0; });
  }
  // Depth of the horizon from a well's own time-depth, at a given time
  function wellZ(pairs, t) { if (pairs.length < 2) return NaN; var i = 1; while (i < pairs.length - 1 && pairs[i][0] < t) i++; var a = pairs[i - 1], b = pairs[i]; return a[1] + (b[1] - a[1]) * (t - a[0]) / ((b[0] - a[0]) || 1e-9); }
  /* Build the depth model of one horizon. o: method 'tops' | 'function', fn 'v0k' | 'poly', zone (name or ''), range (m),
     wells: [{name, x, y, a, b, t (horizon time at the well), pairs, top (NaN if none)}]. Depths here count from seismic time 0, in m. */
  function buildModel(o) {
    var all = []; o.wells.forEach(function (w) { all = all.concat(w.pairs); });
    var fn = (o.fn === 'poly' ? fitPoly(all) : fitV0k(all)); if (!fn) return null;
    var rows = o.wells.map(function (w) { return { name: w.name, rms: w.pairs.length ? rms(fn, w.pairs) : NaN, t: w.t, top: w.top, before: fn.z(w.t) - w.top, after: NaN }; });
    if (o.method === 'function') { rows.forEach(function (r) { r.after = r.before; }); return { model: fn, fn: fn, rows: rows, pairs: all, tied: 0 }; }
    var pts = [], tied = 0;
    o.wells.forEach(function (w) { if (!(w.t > 0)) return; var z = isFinite(w.top) ? w.top : wellZ(w.pairs, w.t); if (!(z > 0)) return; if (isFinite(w.top)) tied++; pts.push({ x: w.x, y: w.y, a: w.a, b: w.b, v: z / (w.t / 2000), name: w.name, tie: isFinite(w.top) }); });
    if (!pts.length) return null;
    var span = []; pts.forEach(function (p, i) { pts.slice(i + 1).forEach(function (q) { span.push(Math.hypot(p.x - q.x, p.y - q.y)); }); }); span.sort(function (a, b) { return a - b; });
    var rg = o.range > 0 ? o.range : span.length ? span[span.length >> 1] : 2000, vel = surface(pts.map(function (p) { return [p.x, p.y, p.v]; }), rg);
    rows.forEach(function (r, i) { var w = o.wells[i]; if (w.t > 0) r.after = vel(w.x, w.y) * w.t / 2000 - r.top; });
    return { model: { vel: vel, wells: pts }, fn: fn, rows: rows, pairs: all, velPts: pts, range: rg, tied: tied };
  }

  var calc = { distance: distance, fill: fill, fillAsync: fillAsync, fillGen: fillGen, fitPoly: fitPoly, fitV0k: fitV0k, surface: surface, convert: convert, buildModel: buildModel, bilinear: bilinear, closure: closure, highest: highest, inPolygon: inPolygon, polyMask: polyMask, volume: volume, inPlace: inPlace, rockAverage: rockAverage, contours: contours, niceStep: niceStep, range: range, gradient: gradient, faultTrace: faultTrace, toXYZ: toXYZ, northUp: northUp, toZmap: toZmap, subsea: subsea, BBL: BBL, FT3: FT3, FT: FT };
  if (typeof module !== 'undefined' && module.exports) { module.exports = calc; return; }

  /* ================= page ================= */
  var api = null, stage = null, canvas = null, readout = null, bar = {}, view = null, tool = 'pan', step = 'grid', busy = '', drag = null, sectionAt = null, geomKey = '';
  var fills = {}, amps = {}, art = {};
  var TYPES = [['time', 'Time structure'], ['depth', 'Depth structure'], ['isochron', 'Isochron (time thickness)'], ['isopach', 'Isopach (thickness)'], ['amp', 'Amplitude on horizon'], ['rms', 'RMS amplitude below'], ['dip', 'Dip']];
  var STRUCT = [[157, 25, 36], [215, 75, 40], [244, 147, 50], [250, 211, 90], [240, 239, 190], [160, 214, 224], [86, 160, 204], [50, 96, 168], [40, 48, 112]];
  var THICK = [[250, 247, 240], [236, 214, 170], [213, 164, 105], [170, 108, 62], [112, 64, 43], [60, 34, 28]];
  var RMSR = [[255, 255, 245], [254, 230, 140], [253, 170, 72], [230, 76, 40], [150, 10, 30], [66, 0, 20]];
  var BWR = [[28, 66, 150], [120, 160, 220], [255, 255, 255], [232, 130, 110], [160, 20, 30]];
  var GREY = [[255, 255, 255], [20, 24, 34]];
  function rgb(stops, t) { t = Math.max(0, Math.min(1, t)) * (stops.length - 1); var i = Math.min(stops.length - 2, t | 0), f = t - i, a = stops[i], b = stops[i + 1]; return [a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f, a[2] + (b[2] - a[2]) * f]; }

  function S() { return window.OHSeis; }
  function cfg() { var e = S().state.ext; return e.map || (e.map = { type: 'time', h: '', h2: '', maxDist: 500, smooth: 0, faults: true, fade: true, method: 'tops', fn: 'v0k', range: 0, feet: false, link: {}, intervals: {}, window: 40, crest: null, poly: [], inside: 'closure', base: 'thickness', thick: null, contact: null, fluid: 'oil', rock: {}, zone: '' }); }
  function horizon(id) { return S().state.horizons.filter(function (h) { return h.id === id; })[0] || null; }
  function hasPicks(h) { for (var i = 0; i < h.grid.length; i++) if (h.grid[i] === h.grid[i]) return true; return false; }
  function current() { var c = cfg(), list = S().state.horizons; return horizon(c.h) || list.filter(hasPicks)[0] || list[0] || null; }
  function other() { var c = cfg(), h = current(), list = S().state.horizons; var o = horizon(c.h2); return o && o !== h ? o : list.filter(function (q) { return q !== h; })[0] || null; }
  function geom() { // grid geometry; null when the seismic file is not open
    var v = S().vol, f = S().state.file; if (!v || !f) return null;
    var gk = [v.name, v.nIl, v.nXl, v.size].join(); if (gk !== geomKey) { geomKey = gk; view = null; fills = {}; amps = {}; art = {}; } // another volume
    var G = v.G, ui = G ? G.ui : [0, v.dIl || 1], ux = G ? G.ux : [v.dXl || 1, 0];
    return { vol: v, ni: v.nIl, nj: v.nXl, hasXY: !!G, ui: ui, ux: ux, xy: v.xy, at: G ? v.at : function (x, y) { return [y, x]; }, dIl: v.dIl, dXl: v.dXl, cell: Math.abs(ui[0] * ux[1] - ui[1] * ux[0]) };
  }
  function sum(g) { var s = 0, n = 0; for (var i = 0; i < g.length; i++) { var v = g[i]; if (v === v) { n++; s = (s * 31 + v * 8 + i) % 1000000007; } } return n + ':' + Math.round(s); }
  function zonesAll() { var out = []; api.wells().forEach(function (w) { w.zones.forEach(function (z) { if (out.indexOf(z.name) < 0) out.push(z.name); }); }); return out; }
  function linkOf(h) { var c = cfg(); if (!h) return ''; if (c.link[h.id] !== undefined) return c.link[h.id]; var k = key(h.name); return zonesAll().filter(function (z) { return key(z) === k && k; })[0] || ''; }

  /* Fault traces on a horizon (needed both to draw them and to break the grid). */
  function traces(h, g) {
    var G = geom(); if (!G) return [];
    return S().state.faults.map(function (f) { return { name: f.name, color: f.color, sticks: f.sticks, pts: faultTrace(f.sticks, function (a, b) { return bilinear(g || h.grid, G.ni, G.nj, a, b); }) }; });
  }
  /* The gridded horizon, from the cache or worked out in the background (then null for now). */
  function filled(h) {
    var G = geom(); if (!G || !h) return null;
    var c = cfg(), sig = [sum(h.grid), c.maxDist, c.smooth, c.faults ? JSON.stringify(S().state.faults.map(function (f) { return f.sticks; })) : 0, G.ni, G.nj, G.dIl].join('|'), have = fills[h.id];
    if (have && have.sig === sig) return have.grid;
    if (have && have.job === sig) return null;
    var mine = fills[h.id] = { job: sig };
    var opt = { da: G.dIl, db: G.dXl, maxDist: c.maxDist, smooth: c.smooth };
    var first = c.faults && S().state.faults.length ? fillAsync(h.grid, G.ni, G.nj, { da: G.dIl, db: G.dXl, maxDist: c.maxDist }) : Promise.resolve(null);
    first.then(function (rough) {
      if (rough) opt.barriers = traces(h, rough).map(function (t) { return t.pts; }).filter(function (p) { return p.length > 1; });
      return fillAsync(h.grid, G.ni, G.nj, opt, function (q) { if (fills[h.id] === mine) note('Gridding ' + h.name + ' ' + Math.round(100 * q) + '%'); });
    }).then(function (g) { if (fills[h.id] !== mine) return; fills[h.id] = { sig: sig, grid: g, barriers: opt.barriers || [] }; note(''); refresh(); }, function (e) { note(''); api.say('Gridding failed: ' + e.message, true); });
    return null;
  }
  function note(t) { busy = t; if (readout) readout.textContent = t; }

  /* Wells with what the maps and the depth conversion need. */
  function wellInfo(h, g, wells) {
    var G = geom(), zone = linkOf(h);
    return (wells || api.wells()).map(function (w) {
      var pos = G && G.hasXY && isFinite(w.x) && isFinite(w.y) ? G.vol.at(w.x, w.y) : null, inside = !!pos && pos[0] >= -.5 && pos[1] >= -.5 && pos[0] <= G.ni - .5 && pos[1] <= G.nj - .5;
      var z = w.zones.filter(function (q) { return q.name === zone; })[0];
      return { well: w, name: w.name, x: w.x, y: w.y, a: pos ? pos[0] : NaN, b: pos ? pos[1] : NaN, inside: inside, t: inside && g ? bilinear(g, G.ni, G.nj, pos[0], pos[1]) : NaN, top: z ? subsea(w, z.top) + S().datum() : NaN, pairs: wellPairs(w, S().td(w), S().datum()) };
    });
  }
  function lift(z) { var up = S().datum(); if (up) for (var i = 0; i < z.length; i++) z[i] -= up; return z; } // from below time 0 to below sea level
  function depthOf(h, g) { // {z, built} for one horizon, or {why}
    var G = geom(), c = cfg(); if (!G || !g) return { why: 'The grid is not ready.' };
    var wells = wellInfo(h, g), usable = wells.filter(function (w) { return w.pairs.length > 1; });
    if (!usable.length) return { why: 'Depth needs at least one well with a checkshot or a well tie, and a KB value. Load a checkshot file or make a tie on the Tie page.', wells: wells };
    var built = buildModel({ method: c.method, fn: c.fn, range: c.range, wells: usable });
    if (!built) return { why: c.method === 'tops' ? 'No well with a time-depth table stands where this horizon has values. Choose "One velocity function" or increase the fill distance.' : 'The velocity function could not be fitted.', wells: wells };
    var z = lift(convert(g, G.ni, G.nj, built.model, G.xy)); z.filled = g.filled;
    return { z: z, built: built, wells: wells };
  }

  /* Amplitude on the horizon and RMS below it, read inline by inline from the file (values are not clipped). */
  function amplitudes(h, g) {
    var G = geom(), c = cfg(), vol = G.vol, sig = sum(g) + '|' + c.window, have = amps[h.id];
    if (have && have.sig === sig) return have;
    var job = amps[h.id] = { sig: sig, amp: nanGrid(G.ni * G.nj), rms: nanGrid(G.ni * G.nj), done: false };
    (async function () {
      var ns = vol.ns, win = Math.max(1, Math.round(c.window / vol.dt));
      for (var i = 0; i < G.ni; i++) {
        if (amps[h.id] !== job || S().vol !== vol) return;
        var list = [], cols = []; for (var j = 0; j < G.nj; j++) if (g[i * G.nj + j] === g[i * G.nj + j]) { list.push([i, j]); cols.push(j); }
        if (!list.length) continue;
        var d = await vol.traces(list);
        for (var q = 0; q < cols.length; q++) {
          var k = i * G.nj + cols[q], s = (g[k] - vol.t0) / vol.dt, s0 = Math.floor(s), f = s - s0, o = q * ns;
          if (s0 < 0 || s0 + 1 >= ns) continue;
          job.amp[k] = d[o + s0] * (1 - f) + d[o + s0 + 1] * f;
          var e = 0, n = 0; for (var m = Math.ceil(s); m <= Math.min(ns - 1, Math.ceil(s) + win - 1); m++) { var v = d[o + m]; if (v === v) { e += v * v; n++; } }
          if (n) job.rms[k] = Math.sqrt(e / n);
        }
        if (i % 4 === 0) { note('Reading amplitudes ' + Math.round(100 * i / G.ni) + '%'); await new Promise(function (r) { setTimeout(r, 0); }); }
      }
      job.done = true; note(''); refresh();
    })().catch(function (e) { note(''); api.say('Could not read the amplitudes: ' + e.message, true); });
    return job;
  }

  /* Closure of the current top: on depth when it can be converted, else on time. */
  function closureOf(z, unit) {
    var G = geom(), c = cfg(), sig = 'cl|' + sum(z) + '|' + JSON.stringify(c.crest) + unit;
    if (art.clSig !== sig) { art.clSig = sig; art.cl = closure(z, G.ni, G.nj, { seed: c.crest, minRelief: 2 }); if (art.cl) art.cl.unit = unit; }
    return art.cl;
  }

  /* Everything the current map shows. {grid, unit, title, stops, range, filled, why} */
  function layer() {
    var G = geom(), c = cfg(), h = current(); if (!G || !h) return null;
    var g = filled(h); if (!g) return { why: 'Gridding ' + h.name + '.' };
    var out = { h: h, time: g, filled: g.filled, type: c.type }, d = depthOf(h, g);
    out.depth = d; out.wells = d.wells || wellInfo(h, g);
    var f = c.feet ? 1 / FT : 1, du = c.feet ? 'ft' : 'm';
    function scaled(z, k) { if (k === 1) return z; var o = new Float32Array(z.length); for (var i = 0; i < z.length; i++) o[i] = z[i] * k; return o; }
    function diff(a, b) { var o = new Float32Array(a.length); for (var i = 0; i < a.length; i++) o[i] = b[i] - a[i]; return o; }
    if (c.type === 'time') Object.assign(out, { grid: g, unit: 'ms', title: 'Time structure, ' + h.name, stops: STRUCT });
    else if (c.type === 'depth') { if (!d.z) return Object.assign(out, { why: d.why }); Object.assign(out, { grid: scaled(d.z, f), unit: du + ' below sea level', title: 'Depth structure, ' + h.name, stops: STRUCT }); }
    else if (c.type === 'isochron' || c.type === 'isopach') {
      var h2 = other(); if (!h2) return Object.assign(out, { why: 'A thickness map needs a second horizon. Pick one on the Section page.' });
      var g2 = filled(h2); if (!g2) return Object.assign(out, { why: 'Gridding ' + h2.name + '.' });
      var both = new Uint8Array(g.length); for (var q = 0; q < g.length; q++) both[q] = g.filled[q] | g2.filled[q];
      if (c.type === 'isochron') Object.assign(out, { grid: diff(g, g2), unit: 'ms', title: 'Isochron, ' + h.name + ' to ' + h2.name, stops: THICK, filled: both });
      else { var d2 = depthOf(h2, g2); if (!d.z || !d2.z) return Object.assign(out, { why: d.why || d2.why }); Object.assign(out, { grid: scaled(diff(d.z, d2.z), f), unit: du + ' (vertical)', title: 'Isopach, ' + h.name + ' to ' + h2.name, stops: THICK, filled: both }); }
      var neg = 0; for (q = 0; q < out.grid.length; q++) if (out.grid[q] < 0) neg++;
      if (neg) out.warn = neg + ' cells are negative: ' + h2.name + ' lies above ' + h.name + ' there. Check the order and the picks.';
    } else if (c.type === 'amp' || c.type === 'rms') {
      var a = amplitudes(h, g); if (!a.done) return Object.assign(out, { why: 'Reading amplitudes from the file.' });
      var pol = S().state.file.polarity === -1 ? 'a trough' : 'a peak';
      if (c.type === 'amp') Object.assign(out, { grid: a.amp, unit: 'amplitude', title: 'Amplitude on ' + h.name, stops: BWR, symmetric: true, sub: 'Red is positive. An increase in impedance is ' + pol + '.' });
      else Object.assign(out, { grid: a.rms, unit: 'RMS amplitude', title: 'RMS amplitude, ' + c.window + ' ms below ' + h.name, stops: RMSR });
    } else {
      var useZ = !!d.z, sl = gradient(useZ ? d.z : g, G.ni, G.nj, G.ui, G.ux);
      for (var i2 = 0; i2 < sl.length; i2++) sl[i2] = useZ ? Math.atan(sl[i2]) * 180 / Math.PI : sl[i2] * 100;
      Object.assign(out, { grid: sl, unit: useZ ? 'degrees' : 'ms per 100 m', title: 'Dip, ' + h.name, stops: GREY });
    }
    var r = range(out.grid); if (!r) return Object.assign(out, { why: 'There are no values to show. Pick the horizon on the Section page or increase the fill distance.' });
    if (out.type === 'dip' || out.type === 'amp' || out.type === 'rms') { // ignore the extreme 2 % so one spike does not flatten the colours
      var s = []; for (var k = 0; k < out.grid.length; k += 7) if (out.grid[k] === out.grid[k]) s.push(out.symmetric ? Math.abs(out.grid[k]) : out.grid[k]); s.sort(function (x, y) { return x - y; });
      var top = s[Math.floor(s.length * .98)] || r[1] || 1; r = out.symmetric ? [-top, top] : [r[0], top > r[0] ? top : r[1]];
    }
    out.range = r[1] > r[0] ? r : [r[0] - 1, r[0] + 1];
    var auto = niceStep(out.range[1] - out.range[0], 12);
    out.step = c.intervals[c.type] > 0 ? c.intervals[c.type] : (c.type === 'amp' || c.type === 'rms' || c.type === 'dip') ? 0 : auto; out.auto = auto;
    return out;
  }

  /* The structure used for closure and volume: depth when possible. */
  function structure(L) {
    if (!L) return null;
    if (L.depth && L.depth.z) return closureOf(L.depth.z, 'm');
    return L.time ? closureOf(L.time, 'ms') : null;
  }
  /* Rock thickness: typed, else the zone in the wells, else 30 m. Contact: typed, else the lowest pay in the zone, else the spill point. */
  function thickness() { var c = cfg(); if (c.thick > 0) return { v: c.thick, from: 'typed' }; var u = rockFromWells().used, t = u.reduce(function (s, x) { return s + x.s.gross * (x.unit === 'ft' ? .3048 : 1); }, 0) / (u.length || 1); return t ? { v: +t.toFixed(1), from: 'average of the zone in the wells' } : { v: 30, from: 'assumption' }; }
  function lowestPay() {
    var zone = rockFromWells().zone, best = null; api.wells().forEach(function (w) { var z = w.zones.filter(function (q) { return q.name === zone; })[0], pay = w.calc && w.calc.PAY; if (!z || !pay) return; for (var i = w.depth.length - 1; i >= 0; i--) if (w.depth[i] >= z.top && w.depth[i] < z.base && pay[i] === 1) { var f = w.unit === 'ft' ? .3048 : 1, d = w.calc.TVDSS ? w.calc.TVDSS[i] * f : w.depth[i] * f - (w.kb || 0); if (isFinite(d) && (!best || d > best.z)) best = { z: d, well: w.name }; break; } });
    return best;
  }
  function volumeState(L) {
    var G = geom(), c = cfg(); if (!L || !L.depth || !L.depth.z) return { why: (L && L.depth && L.depth.why) || 'The volume needs a depth map.' };
    var top = L.depth.z, cl = closureOf(top, 'm'), base = null, thick = thickness().v, baseName = thick + ' m below the top';
    if (c.base === 'horizon') { var h2 = other(); if (!h2) return { why: 'There is no second horizon. Use a constant thickness.' }; var g2 = filled(h2); if (!g2) return { why: 'Gridding ' + h2.name + '.' }; var d2 = depthOf(h2, g2); if (!d2.z) return { why: d2.why }; base = d2.z; baseName = h2.name; }
    var region = null;
    if (c.inside === 'polygon') { if (c.poly.length < 3) return { why: 'Choose "Draw polygon" above the map and click at least three points.', cl: cl }; region = polyMask(G.ni, G.nj, c.poly); }
    else { if (!cl || !cl.cells) return { why: 'No closure around this crest. Pick another crest, or draw a polygon.', cl: cl }; region = cl.region; }
    var low = lowestPay(), contact = c.contact !== null && isFinite(c.contact) ? c.contact : low ? +low.z.toFixed(1) : cl ? cl.spillZ : NaN;
    if (!isFinite(contact)) return { why: 'Type a contact depth.', cl: cl };
    function vol(z) { return volume({ top: top, base: base, thickness: thick, contact: z, region: region, cellArea: G.cell }); }
    return { cl: cl, low: low, contact: contact, typed: c.contact !== null && isFinite(c.contact), base: base, baseName: baseName, vol: vol, region: region };
  }
  function rockFromWells() {
    var c = cfg(), h = current(), zone = c.zone || linkOf(h) || zonesAll()[0] || '', rows = [], used = [];
    api.wells().forEach(function (w) { var z = w.zones.filter(function (q) { return q.name === zone; })[0]; if (!z || !w.total || !w.calc.RES) return; var s = api.P.summary(w.depth, w.h, w.calc, z.top, z.base - 1e-6); if (s.gross) { rows.push(s); used.push({ name: w.name, unit: w.unit, s: s }); } });
    var avg = rows.length ? rockAverage(rows) : { ntg: NaN, phi: NaN, sw: NaN };
    function span(f) { var v = used.map(function (u) { return f(u.s); }).filter(isFinite); return v.length ? [Math.min.apply(null, v), Math.max.apply(null, v)] : [NaN, NaN]; }
    return { zone: zone, used: used, ntg: [span(function (s) { return s.gross ? s.net / s.gross : NaN; }), avg.ntg], phi: [span(function (s) { return s.net ? s.netPhi : NaN; }), avg.phi], sw: [span(function (s) { return s.pay ? s.sw : NaN; }), avg.sw] };
  }
  // low, base, high of one input; typed values win, then the wells, then a stated assumption
  function caseOf(k, r) {
    var c = cfg(), t = c.rock[k] || [], dflt = { ntg: [.4, .5, .6], phi: [.15, .2, .25], sw: [.45, .3, .2], bo: [1.3, 1.2, 1.1], bg: [.006, .005, .004] }[k], from = 'assumption', v = dflt.slice();
    if (r && r[k] && isFinite(r[k][1])) { var lo = r[k][0][0], hi = r[k][0][1]; v = k === 'sw' ? [hi, r[k][1], lo] : [lo, r[k][1], hi]; from = 'wells'; }
    for (var i = 0; i < 3; i++) if (t[i] !== undefined && t[i] !== null) { v[i] = t[i]; from = 'typed'; }
    return { v: v.map(function (x) { return +x.toFixed(k === 'bg' ? 5 : 3); }), from: from };
  }

  /* ---------- drawing ---------- */
  function lineNo(G, a, b) { return 'IL ' + Math.round(G.vol.il(a)) + ', XL ' + Math.round(G.vol.xl(b)); }
  function extent(G) { var c = [G.xy(0, 0), G.xy(0, G.nj - 1), G.xy(G.ni - 1, G.nj - 1), G.xy(G.ni - 1, 0)], xs = c.map(function (p) { return p[0]; }), ys = c.map(function (p) { return p[1]; }); return { corners: c, x0: Math.min.apply(null, xs), x1: Math.max.apply(null, xs), y0: Math.min.apply(null, ys), y1: Math.max.apply(null, ys) }; }
  function fit(G, w, h) { var e = extent(G), s = Math.min((w - 40) / ((e.x1 - e.x0) || 1), (h - 40) / ((e.y1 - e.y0) || 1)); return { s: s, x: (e.x0 + e.x1) / 2, y: (e.y0 + e.y1) / 2 }; }
  function image(G, L) {
    var c = cfg(), sig = sum(L.grid) + c.type + c.fade + L.range.join();
    if (art.imgSig === sig) return art.img;
    var cv = document.createElement('canvas'); cv.width = G.nj; cv.height = G.ni;
    var g = cv.getContext('2d'), im = g.createImageData(G.nj, G.ni), d = im.data, lo = L.range[0], w = L.range[1] - lo, lut = [];
    for (var i = 0; i < 256; i++) lut.push(rgb(L.stops, i / 255));
    for (var k = 0; k < L.grid.length; k++) {
      var v = L.grid[k]; if (v !== v) continue;
      var col = lut[Math.max(0, Math.min(255, Math.round((v - lo) / w * 255)))], f = c.fade && L.filled && L.filled[k] ? .5 : 0, o = k * 4;
      d[o] = col[0] + (255 - col[0]) * f; d[o + 1] = col[1] + (255 - col[1]) * f; d[o + 2] = col[2] + (255 - col[2]) * f; d[o + 3] = 255;
    }
    g.putImageData(im, 0, 0); art.imgSig = sig; art.img = cv; return cv;
  }
  function maskImage(G, mask) {
    if (art.maskOf === mask) return art.mask;
    var cv = document.createElement('canvas'); cv.width = G.nj; cv.height = G.ni;
    var g = cv.getContext('2d'), im = g.createImageData(G.nj, G.ni);
    for (var k = 0; k < mask.length; k++) if (mask[k]) { im.data[k * 4] = 230; im.data[k * 4 + 2] = 169; im.data[k * 4 + 3] = 70; }
    g.putImageData(im, 0, 0); art.maskOf = mask; art.mask = cv; return cv;
  }
  function fmt(v, step) { var d = step >= 1 ? 0 : step >= .1 ? 1 : step >= .01 ? 2 : 3; return v.toFixed(d); }
  function text(g, t, x, y, o) { o = o || {}; g.font = (o.bold ? '600 ' : '') + (o.size || 13) + 'px Bahnschrift, "Arial Narrow", sans-serif'; g.textAlign = o.align || 'left'; g.textBaseline = o.base || 'middle'; if (o.halo !== false) { g.lineWidth = 3.5; g.strokeStyle = 'rgba(255,255,255,.92)'; g.lineJoin = 'round'; g.strokeText(t, x, y); } g.fillStyle = o.color || '#17202e'; g.fillText(t, x, y); }
  function drawMap(g, w, h, v, L) {
    var G = geom(), c = cfg();
    function P(x, y) { return [w / 2 + (x - v.x) * v.s, h / 2 - (y - v.y) * v.s]; }
    function Q(a, b) { var p = G.xy(a, b); return P(p[0], p[1]); }
    g.fillStyle = '#fff'; g.fillRect(0, 0, w, h);
    function raster(img) { var o = Q(0, 0), base = g.getTransform(); g.save(); g.transform(G.ux[0] * v.s, -G.ux[1] * v.s, G.ui[0] * v.s, -G.ui[1] * v.s, o[0], o[1]); g.imageSmoothingEnabled = true; g.drawImage(img, -.5, -.5); g.restore(); g.setTransform(base); }
    var ready = L.grid && L.range;
    if (ready) raster(image(G, L));
    // survey outline
    var e = extent(G); g.beginPath(); e.corners.forEach(function (p, i) { var q = P(p[0], p[1]); if (i) g.lineTo(q[0], q[1]); else g.moveTo(q[0], q[1]); }); g.closePath(); g.strokeStyle = '#17202e'; g.lineWidth = 1; g.stroke();
    var cl = (step === 'closure' || (step === 'volume' && c.inside !== 'polygon')) ? structure(L) : null, V = step === 'volume' ? volumeState(L) : null;
    if (cl && cl.cells) {
      if (c.type === 'time' || c.type === 'depth') raster(maskImage(G, cl.region));
      else { if (art.edgeOf !== cl.region) { art.edgeOf = cl.region; art.edge = contours(Float32Array.from(cl.region), G.ni, G.nj, .5).filter(function (l) { return l.level === .5; }); } g.strokeStyle = '#e600a9'; g.lineWidth = 2; art.edge.forEach(function (l) { g.beginPath(); l.pts.forEach(function (p, i) { var q = Q(p[0], p[1]); if (i) g.lineTo(q[0], q[1]); else g.moveTo(q[0], q[1]); }); g.stroke(); }); }
    }
    if (ready && L.step > 0) {
      var csig = sum(L.grid) + '|' + L.step; if (art.cSig !== csig) { art.cSig = csig; art.lines = contours(L.grid, G.ni, G.nj, L.step); }
      var labels = [];
      art.lines.forEach(function (l) {
        var index = Math.abs(l.level / L.step % 5) < 1e-6, pts = l.pts.map(function (p) { return Q(p[0], p[1]); }), len = 0, i;
        g.beginPath(); pts.forEach(function (p, i) { if (i) g.lineTo(p[0], p[1]); else g.moveTo(p[0], p[1]); }); g.strokeStyle = 'rgba(23,32,46,' + (index ? .9 : .55) + ')'; g.lineWidth = index ? 1.5 : .8; g.stroke();
        for (i = 1; i < pts.length; i++) len += Math.hypot(pts[i][0] - pts[i - 1][0], pts[i][1] - pts[i - 1][1]);
        if (len > 90) labels.push({ pts: pts, len: len, level: l.level });
      });
      var placed = [];
      labels.sort(function (a, b) { return b.len - a.len; }).forEach(function (l) {
        var run = 0, i = 1; while (i < l.pts.length - 1) { run += Math.hypot(l.pts[i][0] - l.pts[i - 1][0], l.pts[i][1] - l.pts[i - 1][1]); if (run > l.len * .45) break; i++; }
        var a = l.pts[Math.max(0, i - 3)], b = l.pts[Math.min(l.pts.length - 1, i + 3)], p = l.pts[i];
        if (p[0] < 10 || p[1] < 10 || p[0] > w - 10 || p[1] > h - 10 || placed.some(function (q) { return Math.hypot(q[0] - p[0], q[1] - p[1]) < 48; })) return;
        placed.push(p); var ang = Math.atan2(b[1] - a[1], b[0] - a[0]); if (ang > Math.PI / 2) ang -= Math.PI; if (ang < -Math.PI / 2) ang += Math.PI;
        g.save(); g.translate(p[0], p[1]); g.rotate(ang); text(g, fmt(l.level, L.step), 0, 0, { size: 12, align: 'center' }); g.restore();
      });
    }
    // faults: sticks thin, crossing of the horizon thick
    var faultNames = [];
    if (L.h) traces(L.h, L.time).forEach(function (f) {
      g.lineWidth = 1; g.strokeStyle = f.color; g.setLineDash([4, 3]);
      f.sticks.forEach(function (s) { g.beginPath(); s.forEach(function (p, i) { var q = Q(p[0], p[1]); if (i) g.lineTo(q[0], q[1]); else g.moveTo(q[0], q[1]); }); g.stroke(); });
      g.setLineDash([]);
      if (f.pts.length > 1) { g.beginPath(); f.pts.forEach(function (p, i) { var q = Q(p[0], p[1]); if (i) g.lineTo(q[0], q[1]); else g.moveTo(q[0], q[1]); }); g.lineWidth = 3.5; g.strokeStyle = '#17202e'; g.stroke(); faultNames.push([Q(f.pts[f.pts.length - 1][0], f.pts[f.pts.length - 1][1]), f.name]); }
    });
    if (c.poly.length && ((step === 'volume' && c.inside === 'polygon') || tool === 'poly')) { g.beginPath(); c.poly.forEach(function (p, i) { var q = Q(p[0], p[1]); if (i) g.lineTo(q[0], q[1]); else g.moveTo(q[0], q[1]); }); if (c.poly.length > 2) g.closePath(); g.strokeStyle = '#e600a9'; g.lineWidth = 2; g.stroke(); c.poly.forEach(function (p) { var q = Q(p[0], p[1]); g.fillStyle = '#e600a9'; g.fillRect(q[0] - 3, q[1] - 3, 6, 6); }); }
    if (cl) {
      var cr = Q(cl.crest[0], cl.crest[1]), sp = Q(cl.spill[0], cl.spill[1]);
      g.strokeStyle = '#e600a9'; g.lineWidth = 2.5; g.beginPath(); g.moveTo(cr[0] - 7, cr[1]); g.lineTo(cr[0] + 7, cr[1]); g.moveTo(cr[0], cr[1] - 7); g.lineTo(cr[0], cr[1] + 7); g.stroke(); g.beginPath(); g.arc(sp[0], sp[1], 6, 0, 7); g.stroke();
    }
    if (V && V.typed && L.depth.z) { g.strokeStyle = '#1c6fd0'; g.lineWidth = 2.2; var cs = 'w|' + art.clSig + V.contact; if (art.wSig !== cs) { art.wSig = cs; art.water = contours(Float32Array.from(L.depth.z, function (z) { return z - V.contact; }), G.ni, G.nj, 1e9); } art.water.forEach(function (l) { g.beginPath(); l.pts.forEach(function (p, i) { var q = Q(p[0], p[1]); if (i) g.lineTo(q[0], q[1]); else g.moveTo(q[0], q[1]); }); g.stroke(); }); }
    if (sectionAt) { [[[sectionAt[0], 0], [sectionAt[0], G.nj - 1]], [[0, sectionAt[1]], [G.ni - 1, sectionAt[1]]]].forEach(function (s) { var p = Q(s[0][0], s[0][1]), q = Q(s[1][0], s[1][1]); g.beginPath(); g.moveTo(p[0], p[1]); g.lineTo(q[0], q[1]); g.strokeStyle = '#e600a9'; g.lineWidth = 1.2; g.stroke(); }); }
    // line numbers along the outline
    var q00 = Q(0, 0), q0n = Q(0, G.nj - 1), qm0 = Q(G.ni - 1, 0);
    text(g, lineNo(G, 0, 0), q00[0], q00[1] + 11, { size: 11, align: 'center', color: '#5a6577' }); text(g, 'XL ' + Math.round(G.vol.xl(G.nj - 1)), q0n[0], q0n[1] + 11, { size: 11, align: 'center', color: '#5a6577' }); text(g, 'IL ' + Math.round(G.vol.il(G.ni - 1)), qm0[0], qm0[1] - 11, { size: 11, align: 'center', color: '#5a6577' });
    // wells, then crest and spill: each label takes the first free side of its point
    var taken = [];
    (L.wells || []).forEach(function (wl) { if (G.hasXY && isFinite(wl.x)) { var p = P(wl.x, wl.y); taken.push([p[0] - 6, p[1] - 6, 12, 12]); } });
    function label(p, lines, o) {
      var tw = 0, hh = lines.length * 15; lines.forEach(function (t, i) { g.font = (i ? '' : '600 ') + '13px Bahnschrift, "Arial Narrow", sans-serif'; tw = Math.max(tw, g.measureText(t).width); });
      var sides = [[9, -hh / 2], [-tw - 9, -hh / 2], [-tw / 2, 9], [-tw / 2, -hh - 9], [9, -hh - 6], [9, 6], [-tw - 9, -hh - 6], [-tw - 9, 6], [9, 22], [-tw - 9, -hh - 22]], best = null, least = Infinity;
      sides.forEach(function (d) { var x = p[0] + d[0], y = p[1] + d[1], over = 0; taken.forEach(function (q) { over += Math.max(0, Math.min(x + tw, q[0] + q[2]) - Math.max(x, q[0])) * Math.max(0, Math.min(y + hh, q[1] + q[3]) - Math.max(y, q[1])); }); if (x < 0 || x + tw > w) over += 1e6; if (over < least) { least = over; best = [x, y]; } });
      taken.push([best[0], best[1], tw, hh]);
      lines.forEach(function (t, i) { text(g, t, best[0], best[1] + 8 + i * 15, { bold: !i || o === '#8a0066', color: o, size: 13 }); });
    }
    (L.wells || []).forEach(function (wl) {
      if (!G.hasXY || !isFinite(wl.x)) return; var p = P(wl.x, wl.y);
      g.beginPath(); g.arc(p[0], p[1], 5, 0, 7); g.fillStyle = '#fff'; g.fill(); g.strokeStyle = '#17202e'; g.lineWidth = 2; g.stroke(); g.beginPath(); g.arc(p[0], p[1], 1.5, 0, 7); g.fillStyle = '#17202e'; g.fill();
      var parts = [], du = c.feet ? 'ft' : 'm', k = c.feet ? 1 / FT : 1, map = ready && wl.inside ? bilinear(L.grid, G.ni, G.nj, wl.a, wl.b) : NaN;
      if (c.type === 'depth' && isFinite(wl.top)) parts.push('top ' + ((wl.top - S().datum()) * k).toFixed(0) + ' ' + du);
      if (c.type === 'time' && isFinite(wl.top) && wl.pairs.length > 1) parts.push('top ' + timeAt(wl.pairs, wl.top).toFixed(0) + ' ms');
      if (map === map) parts.push('map ' + fmt(map, c.type === 'amp' || c.type === 'rms' ? Math.max(Math.abs(map) / 500, 1e-3) : c.type === 'dip' ? .1 : 1));
      label(p, parts.length ? [wl.name, parts.join(', ')] : [wl.name]);
    });
    faultNames.forEach(function (f) { label(f[0], [f[1]]); });
    if (cl) { label(Q(cl.crest[0], cl.crest[1]), ['crest ' + cl.crestZ.toFixed(0) + ' ' + cl.unit], '#8a0066'); label(Q(cl.spill[0], cl.spill[1]), [(cl.edge ? 'reaches data edge ' : 'spill ') + cl.spillZ.toFixed(0) + ' ' + cl.unit], '#8a0066'); }
    // north arrow
    if (G.hasXY) { var nx = w - 30, ny = 46; g.beginPath(); g.moveTo(nx, ny - 26); g.lineTo(nx + 8, ny); g.lineTo(nx, ny - 6); g.lineTo(nx - 8, ny); g.closePath(); g.fillStyle = '#17202e'; g.fill(); g.strokeStyle = '#fff'; g.lineWidth = 1.5; g.stroke(); text(g, 'N', nx, ny + 12, { align: 'center', bold: true, size: 15 }); }
    // scale bar
    if (G.hasXY) { var len = niceStep(140 / v.s, 1); if (len * v.s > 200) len /= 2; var px = len * v.s, sx = 18, sy = h - 22; g.fillStyle = 'rgba(255,255,255,.85)'; g.fillRect(sx - 8, sy - 22, px + 50, 36); g.fillStyle = '#17202e'; for (var i = 0; i < 4; i++) { g.fillStyle = i % 2 ? '#fff' : '#17202e'; g.fillRect(sx + px * i / 4, sy, px / 4, 6); } g.strokeStyle = '#17202e'; g.lineWidth = 1; g.strokeRect(sx, sy, px, 6); text(g, '0', sx, sy - 9, { align: 'center', size: 12, halo: false }); text(g, len >= 1000 ? len / 1000 + ' km' : len + ' m', sx + px, sy - 9, { align: 'center', size: 12, halo: false }); }
    // colour bar
    if (ready) {
      var bw = 14, bh = Math.min(240, h - 190), bx = w - 70, by = 90, deep = c.type === 'time' || c.type === 'depth';
      g.fillStyle = 'rgba(255,255,255,.9)'; g.fillRect(bx - 8, by - 26, 76, bh + 36);
      for (var y = 0; y < bh; y++) { var t = y / (bh - 1), col = rgb(L.stops, deep ? t : 1 - t); g.fillStyle = 'rgb(' + col.map(Math.round) + ')'; g.fillRect(bx, by + y, bw, 1.5); }
      g.strokeStyle = '#17202e'; g.lineWidth = 1; g.strokeRect(bx, by, bw, bh);
      var tk = niceStep(L.range[1] - L.range[0], 6);
      for (var val = Math.ceil(L.range[0] / tk) * tk; val <= L.range[1] + 1e-9; val += tk) { var u = (val - L.range[0]) / (L.range[1] - L.range[0]), ty = by + bh * (deep ? u : 1 - u); g.beginPath(); g.moveTo(bx + bw, ty); g.lineTo(bx + bw + 4, ty); g.stroke(); text(g, fmt(val, tk), bx + bw + 7, ty, { size: 12, halo: false }); }
      text(g, L.unit.split(' ')[0], bx - 2, by - 14, { size: 12, halo: false });
    }
    // title
    if (L.title) {
      var lines = [L.title, L.unit + (L.step > 0 ? ', contour every ' + fmt(L.step, L.step) : '') + (c.type === 'depth' || c.type === 'isopach' ? (c.method === 'tops' ? ', average velocity tied to wells' : ', one velocity function') : '')];
      if (L.sub) lines.push(L.sub); if (c.fade && L.filled && ready) lines.push('Faded colour = filled between picks' + (c.smooth ? ', smoothed ' + c.smooth + ' m' : ''));
      if (cl) lines.push((c.type === 'time' || c.type === 'depth' ? 'Pink' : 'Pink outline') + ' = closure around the crest' + (cl.edge ? ' (not proven)' : ''));
      g.font = '600 16px Bahnschrift, sans-serif'; var tw = g.measureText(lines[0]).width; g.font = '12px Bahnschrift, sans-serif'; lines.slice(1).forEach(function (t) { tw = Math.max(tw, g.measureText(t).width); });
      g.fillStyle = 'rgba(255,255,255,.92)'; g.fillRect(8, 8, tw + 18, 26 + (lines.length - 1) * 16); g.strokeStyle = '#aeb8c8'; g.strokeRect(8, 8, tw + 18, 26 + (lines.length - 1) * 16);
      lines.forEach(function (t, i) { text(g, t, 17, i ? 22 + i * 16 : 21, { size: i ? 12 : 16, bold: !i, halo: false }); });
    }
    if (L.why) text(g, L.why.length > 110 ? L.why.slice(0, 108) + '...' : L.why, w / 2, h / 2, { align: 'center', size: 15 });
  }
  function timeAt(pairs, z) { var i = 1; while (i < pairs.length - 1 && pairs[i][1] < z) i++; var a = pairs[i - 1], b = pairs[i]; return a[0] + (b[0] - a[0]) * (z - a[1]) / ((b[1] - a[1]) || 1e-9); }

  var lastL = null, queued = false;
  function paint() { if (queued) return; queued = true; requestAnimationFrame(function () { queued = false; paintNow(); }); }
  function paintNow() {
    if (!canvas || !stage || stage.hidden || !stage.offsetParent) return;
    var G = geom(); if (!G) return;
    var r = canvas.getBoundingClientRect(), dpr = window.devicePixelRatio || 1; if (r.width < 10) return;
    if (canvas.width !== Math.round(r.width * dpr) || canvas.height !== Math.round(r.height * dpr)) { canvas.width = Math.round(r.width * dpr); canvas.height = Math.round(r.height * dpr); }
    if (!view || !view.moved) view = fit(G, r.width, r.height);
    var g = canvas.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0);
    lastL = layer() || { why: 'No horizon yet. Pick one on the Section page.' };
    drawMap(g, r.width, r.height, view, lastL);
    canvas.setAttribute('aria-label', lastL.title || lastL.why || 'Map');
  }

  /* ---------- stage ---------- */
  function emptyState() {
    var el = api.el, st = S().state, G = geom(), msg = null;
    if (!G) msg = st.file ? 'Open ' + st.file.name + ' again to see the maps. Your picks are kept.' : 'Maps are made from horizons picked on seismic. Open a SEG-Y file first, together with your wells, their tops and checkshots.';
    else if (!st.horizons.length) msg = 'There is no horizon yet. Pick one on the Section page, then come back here.';
    if (!msg) return null;
    var row = [];
    if (!G) row.push(api.button('Open a SEG-Y file', function () { window.OHFiles.again(); }, 'b main'));
    if (!G && window.OHPractice) row.push(api.button('Use the practice volume', function () { window.OHPractice.start(api); }));
    if (G && window.OHPages.section) row.push(api.button('Go to the Section page', function () { api.go('section'); }, 'b main'));
    return el('div', { style: 'position:absolute;inset:0;padding:40px;background:#fff' }, [el('p', { text: msg, style: 'max-width:46ch' }), el('div', { class: 'row' }, row)]);
  }
  function buildBar() {
    var el = api.el, c = cfg(), box = bar.box; box.textContent = '';
    var hs = S().state.horizons; if (!geom() || !hs.length) { box.hidden = true; return; }
    box.hidden = false;
    var h = current(), thick = c.type === 'isochron' || c.type === 'isopach';
    function lab(t, node) { return el('label', {}, [t, node]); }
    box.append(lab('Map', api.choose('', TYPES, c.type, function (v) { c.type = v; keep(); })), lab(thick ? 'Top' : 'Horizon', api.choose('', hs.map(function (q) { return [q.id, q.name]; }), h && h.id, function (v) { c.h = v; c.crest = null; keep(); })));
    if (thick && hs.length > 1) box.append(lab('Base', api.choose('', hs.filter(function (q) { return q !== h; }).map(function (q) { return [q.id, q.name]; }), other() && other().id, function (v) { c.h2 = v; keep(); })));
    if (c.type === 'rms') { var win = el('input', { type: 'text', inputmode: 'decimal', size: '5', value: c.window, onchange: function () { var x = parseFloat(win.value.replace(',', '.')); if (x > 0) { c.window = x; keep(); } } }); box.append(lab('Window ms', win)); }
    var iv = el('input', { type: 'text', inputmode: 'decimal', size: '5', value: c.intervals[c.type] || '', placeholder: 'auto', onchange: function () { var x = parseFloat(iv.value.replace(',', '.')); if (x > 0) c.intervals[c.type] = x; else delete c.intervals[c.type]; keep(); } });
    box.append(lab('Contour every', iv));
    [['pan', 'Move'], ['crest', 'Pick crest'], ['poly', 'Draw polygon'], ['section', 'Show section']].forEach(function (t) { var b = api.button(t[1], function () { tool = t[0]; if (tool === 'crest') step = step === 'volume' ? 'volume' : 'closure'; if (tool === 'poly') { c.inside = 'polygon'; step = 'volume'; } if (tool !== 'section') sectionAt = null; buildBar(); api.redraw(); paint(); }); b.setAttribute('aria-pressed', tool === t[0]); box.append(b); });
    if (tool === 'poly') box.append(api.button('Undo point', function () { c.poly.pop(); keep(); }), api.button('Clear polygon', function () { c.poly = []; keep(); }));
    if (tool === 'section' && sectionAt) { var G = geom(), il = Math.round(G.vol.il(sectionAt[0])), xl = Math.round(G.vol.xl(sectionAt[1])); box.append(api.button('Open inline ' + il, function () { goSection({ il: il }); }, 'b main'), api.button('Open crossline ' + xl, function () { goSection({ xl: xl }); }, 'b main')); }
    else if (tool === 'section') box.append(el('span', { text: 'Click a place on the map.' }));
    box.append(api.button('Fit', function () { view = null; paint(); }));
  }
  function goSection(to) {
    var e = S().state.ext; e.section = e.section || {}; e.section.goto = to; api.store();
    if (window.OHPages.section) api.go('section'); else api.say('The Section page is not available.', true);
  }
  function keep() { art.maskOf = null; api.store(); refresh(); }
  function refresh() { if (!stage || stage.hidden || !stage.offsetParent) return; var em = emptyState(); if (bar.empty) bar.empty.remove(); bar.empty = em; if (em) bar.plate.append(em); buildBar(); api.redraw(); paint(); }

  function pos(e) { var r = canvas.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top, r.width, r.height]; }
  function world(p) { return [view.x + (p[0] - p[2] / 2) / view.s, view.y - (p[1] - p[3] / 2) / view.s]; }
  function pointer() {
    canvas.addEventListener('pointerdown', function (e) { if (!view || !geom()) return; var p = pos(e); drag = { p: p, x: view.x, y: view.y, moved: 0 }; canvas.setPointerCapture(e.pointerId); });
    canvas.addEventListener('pointermove', function (e) {
      var G = geom(); if (!view || !G) return; var p = pos(e);
      if (drag) { drag.moved = Math.max(drag.moved, Math.hypot(p[0] - drag.p[0], p[1] - drag.p[1])); if (drag.moved > 3) { view.moved = true; view.x = drag.x - (p[0] - drag.p[0]) / view.s; view.y = drag.y + (p[1] - drag.p[1]) / view.s; paint(); } }
      var w = world(p), g = G.at(w[0], w[1]), out = '';
      if (g[0] > -.5 && g[1] > -.5 && g[0] < G.ni - .5 && g[1] < G.nj - .5) {
        var k = Math.round(g[0]) * G.nj + Math.round(g[1]), v = lastL && lastL.grid ? lastL.grid[k] : NaN;
        out = (G.hasXY ? 'X ' + w[0].toFixed(0) + '   Y ' + w[1].toFixed(0) + '   ' : '') + 'IL ' + Math.round(G.vol.il(g[0])) + '   XL ' + Math.round(G.vol.xl(g[1])) + '   ' + (v === v && v !== undefined ? +v.toPrecision(5) + ' ' + lastL.unit.split(' ')[0] + (lastL.filled && lastL.filled[k] ? ' (filled)' : '') : 'no value');
      }
      if (!busy) readout.textContent = out;
    });
    canvas.addEventListener('pointerup', function (e) {
      var d = drag; drag = null; var G = geom(); if (!d || d.moved > 3 || !G) return;
      var w = world(pos(e)), g = G.at(w[0], w[1]), c = cfg(); if (!(g[0] > -.5 && g[1] > -.5 && g[0] < G.ni - .5 && g[1] < G.nj - .5)) return;
      if (tool === 'crest') { c.crest = [Math.round(g[0]), Math.round(g[1])]; keep(); }
      else if (tool === 'poly') { c.poly.push([+g[0].toFixed(1), +g[1].toFixed(1)]); keep(); }
      else if (tool === 'section') { sectionAt = [Math.round(g[0]), Math.round(g[1])]; buildBar(); paint(); }
    });
    canvas.addEventListener('wheel', function (e) { if (!view) return; e.preventDefault(); var p = pos(e), w = world(p), f = Math.exp(-e.deltaY * .0015); view.moved = true; view.s *= f; view.x = w[0] - (p[0] - p[2] / 2) / view.s; view.y = w[1] + (p[1] - p[3] / 2) / view.s; paint(); }, { passive: false });
  }

  /* ---------- exports ---------- */
  function fileName(L, ext) { return L.title.replace(/[^A-Za-z0-9]+/g, '_').replace(/_+$/, '') + ext; }
  function exportPng() {
    var G = geom(), L = lastL; if (!G || !L || !L.grid) return api.say('There is no map to save yet.', true);
    var w = 1100, h = 850, cv = document.createElement('canvas'); cv.width = w * 2; cv.height = h * 2; var g = cv.getContext('2d'); g.setTransform(2, 0, 0, 2, 0, 0);
    var v = fit(G, w - 160, h - 90);
    drawMap(g, w, h, v, L);
    cv.toBlob(function (b) { api.download(fileName(L, '.png'), b, 'image/png'); });
  }
  function exportXyz() { var G = geom(), L = lastL; if (!G || !L || !L.grid) return api.say('There is no map to save yet.', true); api.download(fileName(L, '.xyz'), toXYZ(L.grid, G.ni, G.nj, G.xy, G.vol.il, G.vol.xl, L.title + ', Z in ' + L.unit), 'text/plain'); }
  function exportZmap() { var G = geom(), L = lastL; if (!G || !L || !L.grid) return api.say('There is no map to save yet.', true); if (!G.hasXY) return api.say('ZMAP+ needs map coordinates, and this file has none.', true); var cell = Math.max(G.dIl, G.dXl); api.download(fileName(L, '.zmap'), toZmap(northUp(L.grid, G.ni, G.nj, G.xy, G.at, cell), L.title + ', ' + L.unit), 'text/plain'); }

  /* ---------- side panel ---------- */
  function draw(box, a) {
    api = a; var el = api.el, c = cfg(), G = geom(), hs = S().state.horizons;
    function add() { for (var i = 0; i < arguments.length; i++) if (arguments[i]) box.append(arguments[i]); }
    api.heading('Map', 'Turn picked horizons into maps, a closure and a volume.').forEach(function (x) { add(x); });
    if (!G || !hs.length) { if (G) add(el('p', { text: 'Pick a horizon on the Section page first.' })); else if (S().state.file) add(el('p', { text: 'Open ' + S().state.file.name + ' again. Your picks are kept.' })); return; }
    add(el('div', { class: 'row', style: 'margin:0 0 6px' }, [['grid', '1 Grid'], ['depth', '2 Depth'], ['closure', '3 Closure'], ['volume', '4 Volume']].map(function (t) { var b = api.button(t[1], function () { step = t[0]; if (step === 'depth' && c.type === 'time') c.type = 'depth'; if ((step === 'closure' || step === 'volume') && c.type !== 'time') c.type = 'depth'; buildBar(); api.redraw(); paint(); }, step === t[0] ? 'b main' : 'b'); b.setAttribute('aria-pressed', step === t[0]); return b; })));
    var h = current(), L = layer(); lastL = L;
    if (step === 'grid') panelGrid(add, el, c, h, L);
    else if (step === 'depth') panelDepth(add, el, c, h, L);
    else if (step === 'closure') panelClosure(add, el, c, L);
    else panelVolume(add, el, c, h, L);
    add(el('h4', { text: 'Save this map' }), el('div', { class: 'row', style: 'margin:0' }, [api.button('Picture (PNG)', exportPng), api.button('Points (XYZ text)', exportXyz), api.button('Grid (ZMAP+)', exportZmap)]), el('p', { class: 'plotnote', text: 'XYZ keeps every cell. ZMAP+ is resampled onto north-up squares of ' + Math.max(G.dIl, G.dXl).toFixed(1) + ' m and its limits are node positions.' }));
  }
  function numField(label, small, value, set) { var i = api.el('input', { type: 'text', inputmode: 'decimal', value: value === null || value !== value ? '' : String(value) }); i.addEventListener('change', function () { var x = parseFloat(i.value.replace(',', '.')); set(isFinite(x) ? x : null); keep(); }); return api.field(label, small, i); }
  function check(label, on, set) { var i = api.el('input', { type: 'checkbox' }); i.checked = !!on; i.addEventListener('change', function () { set(i.checked); keep(); }); return api.el('label', { class: 'check' }, [i, label]); }
  function table(el, head, rows) { return el('div', { class: 'wide' }, el('table', {}, [el('thead', {}, el('tr', {}, head.map(function (t) { return el('th', { text: t }); }))), el('tbody', {}, rows.map(function (r) { return el('tr', {}, r.map(function (x) { return el('td', typeof x === 'object' && x ? {} : { text: x }, typeof x === 'object' && x ? x : null); })); }))])); }
  function panelGrid(add, el, c, h, L) {
    var G = geom(), picked = 0, filledN = 0, i;
    for (i = 0; i < h.grid.length; i++) if (h.grid[i] === h.grid[i]) picked++;
    var g = fills[h.id] && fills[h.id].grid; if (g) for (i = 0; i < g.length; i++) filledN += g.filled[i];
    add(numField('Fill up to', 'm from a pick', c.maxDist, function (v) { c.maxDist = v > 0 ? v : 0; }), numField('Smooth over', 'm, 0 = none', c.smooth, function (v) { c.smooth = v > 0 ? Math.min(v, 1000) : 0; }));
    add(check('Faults break the grid', c.faults, function (v) { c.faults = v; }), check('Fade filled cells', c.fade, function (v) { c.fade = v; }));
    var pct = function (n) { return (100 * n / h.grid.length).toFixed(0) + '%'; };
    add(el('p', { class: 'plotnote', text: h.name + ': ' + picked.toLocaleString('en-US') + ' cells picked (' + pct(picked) + ' of the survey)' + (g ? ', ' + filledN.toLocaleString('en-US') + ' filled (' + pct(filledN) + ').' : '.') }));
    add(el('p', { class: 'plotnote', text: 'Filled cells are a guess: the further from a pick, the weaker. Smoothing also moves picked values.' }), api.why('Filled cells are a minimum curvature surface through the picks. Cells beyond the fill distance stay empty.', 'How cells are filled'));
    if (c.faults && S().state.faults.length) { var tr = (fills[h.id] && fills[h.id].barriers) || []; add(el('p', { class: 'plotnote', text: tr.length + ' of ' + S().state.faults.length + ' faults cross this horizon with two or more sticks and break the grid. A break only reaches from the first stick to the last; beyond that the surface runs across.' })); }
    if (L && L.warn) add(el('p', { class: 'err', text: L.warn }));
    add(el('p', { class: 'plotnote', text: 'Cell size ' + G.dIl.toFixed(1) + ' m between inlines, ' + G.dXl.toFixed(1) + ' m between crosslines' + (G.hasXY ? '.' : '. The file has no coordinates, so distances and areas are counted in traces and are not real.') }));
  }
  function panelDepth(add, el, c, h, L) {
    var zones = zonesAll();
    add(api.choose('Method', [['tops', 'Average velocity, tied to tops'], ['function', 'One velocity function']], c.method, function (v) { c.method = v; keep(); }));
    add(api.choose('Velocity function', [['v0k', 'V = V0 + k z'], ['poly', 'z = c1 t + c2 t²']], c.fn, function (v) { c.fn = v; keep(); }));
    if (zones.length) add(api.choose('Top that is ' + h.name, [['', 'No top']].concat(zones.map(function (z) { return [z, z]; })), linkOf(h), function (v) { c.link[h.id] = v; keep(); }));
    var h2 = other(); if (h2 && zones.length && (c.type === 'isopach' || c.base === 'horizon')) add(api.choose('Top that is ' + h2.name, [['', 'No top']].concat(zones.map(function (z) { return [z, z]; })), linkOf(h2), function (v) { c.link[h2.id] = v; keep(); }));
    if (c.method === 'tops') add(numField('Velocity range', 'm, empty = well spacing', c.range || null, function (v) { c.range = v > 0 ? v : 0; }));
    add(check('Show depth in feet', c.feet, function (v) { c.feet = v; }));
    var d = L && L.depth; if (!d || !d.built) { add(el('p', { class: 'err', text: (d && d.why) || (L && L.why) || '' })); return; }
    var B = d.built, fn = B.fn, k = c.feet ? 1 / FT : 1, u = c.feet ? 'ft' : 'm';
    add(el('p', { class: 'plotnote', text: fn.kind === 'v0k' ? 'Fit to all time-depth points: V0 = ' + fn.v0.toFixed(0) + ' m/s, k = ' + fn.k.toFixed(3) + ' per s.' : 'Fit to all time-depth points: z = ' + fn.c1.toFixed(1) + ' t + ' + fn.c2.toFixed(1) + ' t², with t the two-way time in s and z in m.' }));
    var pts = B.pairs, hi = Math.max.apply(null, pts.map(function (p) { return p[0]; }));
    add(api.plot(function () { return { x: { min: 0, max: hi, label: 'Two-way time (ms)' }, y: { min: fn.z(hi) * 1.03 * k, max: 0, label: 'Depth below ' + (S().datum() ? 'time 0' : 'sea level') + ' (' + u + ')' }, dots: pts.map(function (p) { return { x: p[0], y: p[1] * k, color: '#ffd91a' }; }), over: function (g, X, Y) { g.strokeStyle = '#17202e'; g.lineWidth = 1.5; g.beginPath(); for (var i = 0; i <= 60; i++) { var t = hi * i / 60; if (i) g.lineTo(X(t), Y(fn.z(t) * k)); else g.moveTo(X(t), Y(0)); } g.stroke(); } }; }, 'Dots: checkshot or tie points. Line: the fit.'));
    var f = function (v, n) { return isFinite(v) ? (v * k).toFixed(n === undefined ? 1 : n) : 'n/a'; }, sg = function (v) { return isFinite(v) ? (Math.abs(v) < .05 ? '0.0' : (v > 0 ? '+' : '') + (v * k).toFixed(1)) : 'n/a'; };
    add(el('h4', { text: 'At each well (' + u + ')' }), table(el, ['Well', 'Top', 'Misfit of fit', 'Map minus top, before', 'after'], B.rows.map(function (r) { return [r.name, f(r.top - S().datum()), f(r.rms), sg(r.before), sg(r.after)]; })));
    add(el('p', { class: 'plotnote', text: c.method === 'tops' ? (B.tied ? B.tied + ' well(s) tie the velocity map to their top, so the map passes through those tops exactly. That says nothing about the error between wells.' : 'No top is linked, so each well only gives the velocity of its own time-depth table.') + ' Velocity is smoothed with a range of ' + B.range.toFixed(0) + ' m and returns to the average of the wells far from them.' + (B.velPts.length < 3 ? ' With fewer than three wells the velocity map is very poorly known.' : ' Velocities at the wells: ' + B.velPts.map(function (p) { return p.name + ' ' + p.v.toFixed(0); }).join(', ') + ' m/s.') : 'One function cannot follow lateral velocity changes. The difference to the tops is the error you should expect.' }));
    add(el('p', { class: 'plotnote', text: 'Assumptions: seismic time 0 is at ' + (S().datum() ? S().datum() + ' m above sea level' : 'sea level') + ' (set on the Well tie page), wells are vertical unless a survey is loaded, depth = measured depth minus KB.' }));
    var w = B.rows.filter(function (r) { return isFinite(r.top) && isFinite(r.t); })[0];
    if (w) add(el('div', { class: 'work' }, [el('b', { text: 'Worked at ' + w.name }), el('p', { text: 'horizon time ' + w.t.toFixed(1) + ' ms, one way ' + (w.t / 2000).toFixed(4) + ' s' }), el('p', { text: fn.kind === 'v0k' ? 'z = ' + fn.v0.toFixed(0) + ' x (exp(' + fn.k.toFixed(3) + ' x ' + (w.t / 2000).toFixed(4) + ') - 1) / ' + fn.k.toFixed(3) + ' = ' + fn.z(w.t).toFixed(1) + ' m' : 'z = ' + fn.c1.toFixed(1) + ' x ' + (w.t / 1000).toFixed(4) + ' + ' + fn.c2.toFixed(1) + ' x ' + (w.t / 1000).toFixed(4) + '² = ' + fn.z(w.t).toFixed(1) + ' m' }), c.method === 'tops' ? el('p', { text: 'tied: V average = top / one-way time = ' + w.top.toFixed(1) + ' / ' + (w.t / 2000).toFixed(4) + ' = ' + (w.top / (w.t / 2000)).toFixed(0) + ' m/s' }) : null, S().datum() ? el('p', { text: 'Depths in this box count from time 0. Below sea level is ' + S().datum() + ' m less.' }) : null]));
  }
  function panelClosure(add, el, c, L) {
    var cl = structure(L), G = geom();
    add(el('div', { class: 'row', style: 'margin:0' }, [api.button('Pick a crest on the map', function () { tool = 'crest'; buildBar(); }), c.crest ? api.button('Use the highest point', function () { c.crest = null; keep(); }) : null]));
    if (!cl) { add(el('p', { class: 'err', text: (L && L.why) || 'No closure: click a cell that has a value.' })); return; }
    var u = cl.unit, area = cl.cells * G.cell;
    add(table(el, ['Closure', ''], [['Crest', cl.crestZ.toFixed(1) + ' ' + u], [cl.edge ? 'Deepest closed contour' : 'Spill point', cl.spillZ.toFixed(1) + ' ' + u], ['Closure height', cl.height.toFixed(1) + ' ' + u], ['Area', (area / 1e6).toFixed(3) + ' km² (' + (area / 4046.856).toFixed(0) + ' acres)'], ['Crest at', lineNo(G, cl.crest[0], cl.crest[1])], [cl.edge ? 'Reaches the edge at' : 'Spills at', lineNo(G, cl.spill[0], cl.spill[1])]]));
    if (!cl.cells || cl.height <= 0) add(el('p', { class: 'err', text: 'There is no closure here: the surface runs straight off from this point.' }));
    if (cl.edge) add(el('p', { class: 'err', text: 'Closure not proven. The contour reaches the edge of the data before it finds a spill point. The structure may close further out, or not at all.' }));
    add(el('p', { class: 'plotnote', text: 'Fault seal is not judged: a trap that relies on a fault must be drawn as a polygon.' + (u === 'ms' ? ' This is in time; load checkshots for depth.' : '') + (L.filled ? ' Check that the spill point is not in filled cells.' : '') }), api.why('The flood starts at the crest and goes down until it can climb to a higher point (the spill point). Bumps under 2 ' + u + ' are ignored.', 'How the spill point is found'));
    if (L.filled && L.filled[cl.spill[0] * G.nj + cl.spill[1]]) add(el('p', { class: 'err', text: 'The spill point lies in filled cells, not on picks.' }));
  }
  function panelVolume(add, el, c, h, L) {
    var zones = zonesAll(), R = rockFromWells(), gas = c.fluid === 'gas';
    add(api.choose('Inside', [['closure', 'The closure'], ['polygon', 'My polygon']], c.inside, function (v) { c.inside = v; keep(); }));
    add(api.choose('Base of rock', [['thickness', 'Constant thickness'], ['horizon', 'Second horizon']], c.base, function (v) { c.base = v; keep(); }));
    if (c.base === 'horizon' && other()) add(api.choose('Base horizon', S().state.horizons.filter(function (q) { return q !== h; }).map(function (q) { return [q.id, q.name]; }), other().id, function (v) { c.h2 = v; keep(); }));
    else { var TH = thickness(); add(numField('Thickness', 'm, ' + TH.from, TH.v, function (v) { c.thick = v > 0 ? v : null; })); }
    var V = volumeState(L);
    if (!V.typed && V.contact) add(el('p', { class: 'plotnote', text: V.low ? 'No contact typed, so the lowest pay is used: ' + V.contact.toFixed(1) + ' m in ' + V.low.well + '. The real contact may be deeper.' : 'No contact typed and no pay in the wells, so the trap is taken as full to the spill point, ' + V.contact.toFixed(1) + ' m. That is the most it can hold.' }));
    add(numField('Contact', V.typed ? 'm below sea level, typed' : 'm, empty = ' + (V.low ? 'lowest pay' : 'spill point'), V.typed ? c.contact : null, function (v) { c.contact = v; }));
    add(api.choose('Fluid', [['oil', 'Oil'], ['gas', 'Gas']], c.fluid, function (v) { c.fluid = v; keep(); }));
    if (zones.length) add(api.choose('Rock values from', zones.map(function (z) { return [z, z]; }), R.zone, function (v) { c.zone = v; keep(); }));
    var keys = ['ntg', 'phi', 'sw', gas ? 'bg' : 'bo'], names = { ntg: 'N/G', phi: 'Porosity', sw: 'Sw', bo: 'Bo', bg: 'Bg' }, cases = {};
    keys.forEach(function (k) { cases[k] = caseOf(k, R); });
    var res = el('div'); add(res);
    add(el('h4', { text: 'Inputs' }), table(el, ['', 'Low', 'Base', 'High', 'From'], keys.map(function (k) {
      return [names[k]].concat([0, 1, 2].map(function (i) { var inp = el('input', { type: 'text', inputmode: 'decimal', value: String(cases[k].v[i]), 'aria-label': names[k] + ' ' + ['low', 'base', 'high'][i], style: 'width:52px' }); inp.addEventListener('change', function () { var x = parseFloat(inp.value.replace(',', '.')), ok = isFinite(x) && x > 0 && (k === 'bo' || k === 'bg' || x <= 1); var t = c.rock[k] || (c.rock[k] = [null, null, null]); t[i] = ok ? x : null; keep(); }); return inp; }), [cases[k].from]);
    })));
    if (Object.keys(c.rock).length) add(el('div', { class: 'row' }, api.button('Back to well values', function () { c.rock = {}; keep(); })));
    add(R.used.length ? api.why('Wells: ' + R.used.map(function (u) { return u.name + ' (net ' + u.s.net.toFixed(0) + ', pay ' + u.s.pay.toFixed(0) + ')'; }).join(', ') + ' in zone ' + R.zone + '. N/G = sum of net / sum of gross. Porosity is weighted by net thickness, Sw by porosity x pay thickness. Low and high are the worst and best well. They depend on the cutoffs on the Pay page.', 'How the well values are made') : el('p', { class: 'plotnote', text: 'No well zone results, so N/G, porosity and Sw are assumptions. Replace them.' }));
    var zoneThick = R.used.reduce(function (t, u) { return t + u.s.gross * (u.unit === 'ft' ? .3048 : 1); }, 0) / (R.used.length || 1);
    if (!(c.base === 'horizon' && other()) && zoneThick && Math.abs(thickness().v - zoneThick) > .2 * zoneThick) res.append(el('p', { class: 'err', text: 'Zone ' + R.zone + ' is ' + zoneThick.toFixed(0) + ' m thick in the wells, but this volume takes ' + thickness().v + ' m of rock below the top. Check Thickness above.' }));
    add(el('p', { class: 'plotnote', text: (gas ? 'Bg (reservoir m3 per standard m3)' : 'Bo (reservoir m3 per stock tank m3)') + ' is an assumption until you have a fluid study.' }));
    if (V.why) { add(el('p', { class: 'err', text: V.why })); return; }
    var G = geom(), results = [0, 1, 2].map(function (i) {
      var vol = V.vol(V.contact), o = { grv: vol.grv, fluid: c.fluid }; keys.forEach(function (k) { o[k] = cases[k].v[i]; }); return { vol: vol, o: o, r: inPlace(o) };
    });
    var B = results[1], M = function (v) { return (v / 1e6).toFixed(v >= 1e8 ? 1 : 2); };
    if (!B.vol.cells) { add(el('p', { class: 'err', text: 'No rock lies above the contact inside this area.' })); return; }
    res.append(el('h4', { text: gas ? 'Gas in place (GIIP)' : 'Oil in place (STOIIP)' }), table(el, ['', 'Low', 'Base', 'High'], gas ? [['Million Sm³'].concat(results.map(function (q) { return M(q.r.sm3); })), ['bcf'].concat(results.map(function (q) { return (q.r.scf / 1e9).toFixed(2); }))] : [['Million m³'].concat(results.map(function (q) { return M(q.r.sm3); })), ['Million stb'].concat(results.map(function (q) { return M(q.r.stb); }))]));
    res.append(el('p', { class: 'plotnote', text: 'Low takes every low input at once and high every high one. They are a range, not P90 and P10. Structure and contact stay the same in all three, so change them to see their effect.' }));
    if (V.cl && V.contact > V.cl.spillZ + .5 && c.inside === 'closure') res.append(el('p', { class: 'err', text: 'The contact is deeper than the spill point (' + V.cl.spillZ.toFixed(0) + ' m). A closure cannot hold that column; only the part inside the closure is counted.' }));
    if (V.cl && V.cl.edge && c.inside === 'closure') res.append(el('p', { class: 'err', text: 'The closure reaches the edge of the data, so it is not proven and the volume could be wrong either way.' }));
    if (B.vol.crossed) res.append(el('p', { class: 'err', text: B.vol.crossed + ' cells have the base above the top. They count as zero.' }));
    if (B.vol.noBase) res.append(el('p', { class: 'err', text: B.vol.noBase + ' cells inside have no base value and are left out.' }));
    var o = B.o, r = B.r, f = gas ? o.bg : o.bo;
    add(el('div', { class: 'work' }, [el('b', { text: 'Worked, base case' }),
      el('p', { text: 'cell area = ' + G.cell.toFixed(1) + ' m²; contact ' + V.contact.toFixed(1) + ' m' + (V.typed ? ' (typed)' : V.low ? ' (lowest pay)' : ' (spill)') + '; base: ' + V.baseName }),
      el('p', { text: 'GRV = sum of (min(base, contact) - top) x cell area over ' + B.vol.cells.toLocaleString('en-US') + ' cells = ' + M(B.vol.grv) + ' million m³' }),
      el('p', { text: 'area above contact = ' + (B.vol.area / 1e6).toFixed(3) + ' km², average thickness ' + (B.vol.grv / B.vol.area).toFixed(1) + ' m' }),
      el('p', { text: (gas ? 'GIIP' : 'STOIIP') + ' = GRV x N/G x porosity x (1 - Sw) / ' + (gas ? 'Bg' : 'Bo') }),
      el('p', { text: '= ' + M(B.vol.grv) + 'e6 x ' + o.ntg + ' x ' + o.phi + ' x (1 - ' + o.sw + ') / ' + f }),
      el('p', { text: '= ' + M(r.sm3) + ' million ' + (gas ? 'Sm³' : 'm³ stock tank') }),
      el('p', { text: gas ? 'x 35.3147 ft³/m³ = ' + (r.scf / 1e9).toFixed(2) + ' bcf' : 'x 6.28981 bbl/m³ = ' + M(r.stb) + ' million stb' }),
      el('p', { class: 't', text: 'This is what is in the ground, not what can be produced.' })]));
  }

  /* ---------- hooks ---------- */
  /* For other pages (3D): depth in metres below sea level of a horizon (object or time grid). options: wells, method, fn,
     zone; the grid geometry comes from the open volume. Returns null when there is no time-depth data. NaN cells stay NaN. */
  function toDepth(hz, o) {
    o = o || {};
    var G = geom(); if (!G) return null;
    var grid = hz && hz.grid ? hz.grid : hz, c = cfg(), h = hz && hz.grid ? hz : { id: '', name: '', grid: grid };
    var wells = o.wells || (api ? api.wells() : window.OPENHOLE ? window.OPENHOLE.state().wells : []);
    var zone = o.zone !== undefined ? o.zone : c.link[h.id] !== undefined ? c.link[h.id] : (function () { var k = key(h.name), z = ''; wells.forEach(function (w) { w.zones.forEach(function (q) { if (k && key(q.name) === k) z = q.name; }); }); return z; })();
    var at = fills[h.id] && fills[h.id].grid;
    if (!at) at = wells.some(function (w) { var p = G.hasXY && isFinite(w.x) && G.vol.at(w.x, w.y); return p && !(bilinear(grid, G.ni, G.nj, p[0], p[1]) > 0); }) ? fill(grid, G.ni, G.nj, { da: G.dIl, db: G.dXl, maxDist: c.maxDist }) : grid;
    var info = wells.map(function (w) {
      var p = G.hasXY && isFinite(w.x) && isFinite(w.y) ? G.vol.at(w.x, w.y) : null, z = w.zones.filter(function (q) { return q.name === zone; })[0];
      return { name: w.name, x: w.x, y: w.y, a: p ? p[0] : NaN, b: p ? p[1] : NaN, t: p ? bilinear(at, G.ni, G.nj, p[0], p[1]) : NaN, top: z ? subsea(w, z.top) + S().datum() : NaN, pairs: wellPairs(w, S().td(w), S().datum()) };
    }).filter(function (w) { return w.pairs.length > 1; });
    if (!info.length) return null;
    var built = buildModel({ method: o.method || c.method, fn: o.fn || c.fn, range: o.range || c.range, wells: info }) || buildModel({ method: 'function', fn: o.fn || c.fn, wells: info });
    if (!built) return null;
    var out = lift(convert(grid, G.ni, G.nj, built.model, G.xy)); out.model = built.model; out.unit = 'm';
    if (grid.filled) out.filled = grid.filled;
    return out;
  }

  var listening = false;
  function listen() { if (listening) return; listening = true; S().on(function (what) { if (what === 'volume' || what === 'project') { fills = {}; amps = {}; art = {}; view = null; geomKey = ''; } if (stage && !stage.hidden && stage.offsetParent) refresh(); }); }

  window.OHMap = Object.assign({}, calc, { toDepth: toDepth, fill: fill });
  window.OHPages = window.OHPages || {};
  window.OHPages.map = {
    label: 'Map', bare: true,
    draw: draw,
    stage: function (box, a) {
      api = a; stage = box; var el = api.el;
      bar.box = el('div', { class: 'sbar' }); bar.plate = el('div', { class: 'plate' }); canvas = el('canvas', { role: 'img', 'aria-label': 'Map' });
      readout = el('div', { style: 'position:absolute;right:8px;bottom:6px;background:rgba(255,255,255,.9);padding:2px 8px;font:13px Bahnschrift,sans-serif;pointer-events:none;white-space:pre', 'aria-live': 'off' });
      bar.plate.append(canvas, readout); box.append(bar.box, bar.plate); pointer(); listen();
    },
    onShow: function (a) { api = a; listen(); var em = emptyState(); if (bar.empty) bar.empty.remove(); bar.empty = em; if (em) bar.plate.append(em); buildBar(); paint(); }
  };
})();
