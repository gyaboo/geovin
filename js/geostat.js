/* Geostatistics for one zone of a layered grid: variograms, normal score, kriging, SGS, SIS. No DOM here.
   Grid g = {nx, ny, nk, dx, dy, dz, act}: cell id = (k * ny + j) * nx + i; i eastwards, j northwards, k downwards from
   the zone top (stratigraphic layers); dz is the mean layer thickness, so distances are stratigraphic and in metres.
   act: Uint8Array (1 = cell exists) or null. Missing cells give NaN (values) or 255 (facies codes).
   Data are blocked well cells [{id, v}], one value per cell; data on missing cells or without a finite value are ignored.
   Azimuths are in degrees clockwise from north and give the MAJOR direction. */
(function (root) {
  'use strict';

  function fin(v) { return typeof v === 'number' && isFinite(v); }

  /* Uniform (0, 1) generator, reproducible from the seed (mulberry32). */
  function rng(seed) {
    var a = (seed === undefined ? 1 : seed) >>> 0;
    return function () {
      a = (a + 0x6D2B79F5) >>> 0;
      var t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return (((t ^ (t >>> 14)) >>> 0) + 0.5) / 4294967296;
    };
  }

  /* ---------- variogram model ---------- */
  /* Fills in defaults. Nugget is a share of a sill of 1. A gaussian model is unstable without a nugget,
     so a nugget below 0.001 is raised to 0.001 without a warning. */
  function complete(v) {
    v = v || {};
    var type = v.type || 'spherical';
    if (type !== 'spherical' && type !== 'exponential' && type !== 'gaussian') throw new Error('unknown variogram type ' + type);
    var major = v.major > 0 ? v.major : 1000, nugget = Math.min(0.99, Math.max(0, v.nugget || 0));
    if (type === 'gaussian' && nugget < 0.001) nugget = 0.001;
    return { type: type, major: major, minor: v.minor > 0 ? v.minor : major, vert: v.vert > 0 ? v.vert : 10, azimuth: v.azimuth || 0, nugget: nugget };
  }
  /* Squared distance in units of the ranges; dx east, dy north, dz down (m). */
  function metric(m) {
    var a = m.azimuth * Math.PI / 180, s = Math.sin(a), c = Math.cos(a);
    return function (dx, dy, dz) {
      var u = (dx * s + dy * c) / m.major, w = (dx * c - dy * s) / m.minor, z = dz / m.vert;
      return u * u + w * w + z * z;
    };
  }
  /* Correlation at squared reduced distance r2. The range is the practical range (95 % of the sill) for exponential and gaussian. */
  function shape(type, r2, nugget) {
    if (r2 <= 0) return 1;
    var f;
    if (type === 'exponential') f = Math.exp(-3 * Math.sqrt(r2));
    else if (type === 'gaussian') f = Math.exp(-3 * r2);
    else if (r2 >= 1) f = 0;
    else { var r = Math.sqrt(r2); f = 1 - 1.5 * r + 0.5 * r * r2; }
    return (1 - nugget) * f;
  }
  /* rho(dx, dy, dz) -> correlation; 1 at zero distance. */
  function model(v) {
    var m = complete(v), d2 = metric(m);
    return function (dx, dy, dz) { return shape(m.type, d2(dx || 0, dy || 0, dz || 0), m.nugget); };
  }

  /* ---------- statistics ---------- */
  function quantileSorted(s, p) {
    if (!s.length) return NaN;
    var t = Math.min(1, Math.max(0, p)) * (s.length - 1), i = Math.floor(t), j = Math.min(s.length - 1, i + 1);
    return s[i] + (s[j] - s[i]) * (t - i);
  }
  function sortedFinite(list) {
    var a = new Float64Array(list.length), n = 0, i;
    for (i = 0; i < list.length; i++) if (fin(list[i])) a[n++] = list[i];
    return a.subarray(0, n).sort();
  }
  /* Quantiles (p in 0..1, linear interpolation) of the finite values. */
  function quantiles(list, ps) { var s = sortedFinite(list); return ps.map(function (p) { return quantileSorted(s, p); }); }
  /* {n, mean, sd, min, max, p10, p50, p90} over existing cells with a finite value.
     p10 is the LOW value (10 % of values lie below it), p90 the high one. sd is the population value. */
  function summary(array, act) {
    var keep = [], i;
    for (i = 0; i < array.length; i++) if ((!act || act[i]) && fin(array[i])) keep.push(array[i]);
    var s = sortedFinite(keep), n = s.length, mean = 0, q = 0;
    for (i = 0; i < n; i++) mean += s[i];
    mean = n ? mean / n : NaN;
    for (i = 0; i < n; i++) q += (s[i] - mean) * (s[i] - mean);
    return { n: n, mean: mean, sd: n ? Math.sqrt(q / n) : NaN, min: n ? s[0] : NaN, max: n ? s[n - 1] : NaN,
      p10: quantileSorted(s, 0.1), p50: quantileSorted(s, 0.5), p90: quantileSorted(s, 0.9) };
  }
  /* Population variance of pts[].v (the usual sill of an experimental variogram). */
  function variance(pts) {
    var n = 0, m = 0, q = 0, i, d;
    for (i = 0; i < pts.length; i++) if (fin(pts[i].v)) { n++; d = pts[i].v - m; m += d / n; q += d * (pts[i].v - m); }
    return n ? q / n : NaN;
  }

  /* ---------- experimental variogram ---------- */
  var MAXPAIRS = 4000000;
  /* pts [{x, y, z, v}] in metres (z = stratigraphic depth). o: {dir: 'vertical' | 'horizontal' | {azimuth, tol},
     lag, nlags, band, zband, maxPairs}. tol is the half angle in degrees (22.5), band the half width across the azimuth (m).
     Vertical pairs come from the same column (same x and y) only. Horizontal and azimuth pairs must differ in z by at
     most zband (default: half the smallest layer step, so same layer only). Bin m (1..nlags) holds pairs with h nearest
     to m * lag; shorter pairs go to bin 1. Returns [{h, gamma, n}] for the bins with pairs; .capped is true when the
     pairs were randomly thinned (fixed seed) to about maxPairs. */
  function experimental(pts, o) {
    o = o || {};
    var dir = o.dir || 'horizontal', vertical = dir === 'vertical', directed = typeof dir === 'object';
    var p = pts.filter(function (q) { return fin(q.v) && fin(q.x) && fin(q.y) && fin(q.z || 0); });
    var n = p.length, i, j, out = [];
    out.capped = false;
    if (n < 2) return out;
    p = p.slice().sort(vertical ? function (a, b) { return a.x - b.x || a.y - b.y || (a.z || 0) - (b.z || 0); }
      : function (a, b) { return (a.z || 0) - (b.z || 0); });
    var x = new Float64Array(n), y = new Float64Array(n), z = new Float64Array(n), v = new Float64Array(n), step = Infinity;
    for (i = 0; i < n; i++) { x[i] = p[i].x; y[i] = p[i].y; z[i] = p[i].z || 0; v[i] = p[i].v; if (i && !vertical && z[i] - z[i - 1] > 1e-6) step = Math.min(step, z[i] - z[i - 1]); }
    var zband = fin(o.zband) ? o.zband : (step < Infinity ? step / 2 : 0.5);
    /* end[i]: first index that can no longer pair with i */
    var end = new Int32Array(n), e = 0, total = 0;
    for (i = 0; i < n; i++) {
      if (e < i + 1) e = i + 1;
      while (e < n && (vertical ? Math.abs(x[e] - x[i]) < 1e-6 && Math.abs(y[e] - y[i]) < 1e-6 : z[e] - z[i] <= zband)) e++;
      end[i] = e; total += e - i - 1;
    }
    var nlags = o.nlags > 0 ? Math.round(o.nlags) : 12, lag = o.lag;
    if (!(lag > 0)) {
      var span = function (a) { var lo = a[0], hi = a[0], q; for (q = 1; q < a.length; q++) { if (a[q] < lo) lo = a[q]; if (a[q] > hi) hi = a[q]; } return hi - lo; };
      lag = (vertical ? span(z) : Math.hypot(span(x), span(y))) / 2 / nlags || 1;
    }
    var cap = o.maxPairs > 0 ? o.maxPairs : MAXPAIRS, keep = total > cap ? cap / total : 1, random = keep < 1 ? rng(12345) : null;
    out.capped = keep < 1;
    var sh = new Float64Array(nlags), sg = new Float64Array(nlags), cnt = new Float64Array(nlags);
    var ux = 0, uy = 0, cos = 0, band = fin(o.band) ? o.band : Infinity, reach = (nlags + 0.5) * lag;
    if (directed) {
      var a = (dir.azimuth || 0) * Math.PI / 180; ux = Math.sin(a); uy = Math.cos(a);
      cos = Math.cos((fin(dir.tol) ? dir.tol : 22.5) * Math.PI / 180) - 1e-9;
    }
    for (i = 0; i < n; i++) for (j = i + 1; j < end[i]; j++) {
      if (random && random() > keep) continue;
      var h, ex, ey;
      if (vertical) h = z[j] - z[i];
      else {
        ex = x[j] - x[i]; ey = y[j] - y[i]; h = Math.sqrt(ex * ex + ey * ey);
        if (directed && h > 0) {
          if (Math.abs(ex * ux + ey * uy) < cos * h || Math.abs(ex * uy - ey * ux) > band) continue;
        }
      }
      if (!(h > 1e-9) || h >= reach) continue;
      var b = Math.round(h / lag); b = b < 1 ? 0 : b - 1;
      if (b >= nlags) continue;
      var d = v[j] - v[i];
      sh[b] += h; sg[b] += d * d; cnt[b]++;
    }
    for (i = 0; i < nlags; i++) if (cnt[i]) out.push({ h: sh[i] / cnt[i], gamma: sg[i] / cnt[i] / 2, n: cnt[i] });
    return out;
  }

  /* Fits range and nugget for a given sill by least squares with weights n / h^2 (short lags count most).
     For each trial range the best nugget is solved exactly; the range is found on a log grid and then refined.
     Returns {range, nugget (share of the sill, 0..0.99), error (weighted RMS misfit as a share of the sill)} or null. */
  function fit(points, type, sill) {
    var p = (points || []).filter(function (q) { return fin(q.h) && fin(q.gamma) && q.h > 0 && q.n > 0; });
    if (p.length < 3 || !(sill > 0)) return null;
    var floor = type === 'gaussian' ? 0.001 : 0, sumW = 0, lo = Infinity, hi = 0;
    var w = p.map(function (q) { var a = q.n / (q.h * q.h); sumW += a; lo = Math.min(lo, q.h); hi = Math.max(hi, q.h); return a; });
    function at(logR) {
      var range = Math.exp(logR), top = 0, bot = 0, i, f = new Array(p.length);
      for (i = 0; i < p.length; i++) {
        var r = p[i].h / range;
        f[i] = 1 - shape(type, r * r, 0);
        var y = p[i].gamma / sill;
        top += w[i] * (1 - f[i]) * (y - f[i]); bot += w[i] * (1 - f[i]) * (1 - f[i]);
      }
      var nug = bot > 0 ? Math.min(0.99, Math.max(floor, top / bot)) : floor, err = 0;
      for (i = 0; i < p.length; i++) { var d = p[i].gamma / sill - nug - (1 - nug) * f[i]; err += w[i] * d * d; }
      return { range: range, nugget: nug, error: Math.sqrt(err / sumW) };
    }
    var a = Math.log(lo / 2), b = Math.log(hi * 5), N = 200, step = (b - a) / N, best = null, bx = a, i;
    for (i = 0; i <= N; i++) { var c = at(a + i * step); if (!best || c.error < best.error) { best = c; bx = a + i * step; } }
    for (i = 0; i < 30; i++) {
      step /= 2;
      var l = at(bx - step), r = at(bx + step);
      if (l.error < best.error) { best = l; bx -= step; } else if (r.error < best.error) { best = r; bx += step; }
    }
    return best;
  }

  /* ---------- normal score ---------- */
  /* Inverse of the standard normal distribution (Acklam's rational approximation, relative error about 1e-9). */
  function probit(p) {
    var a = [-39.69683028665376, 220.9460984245205, -275.9285104469687, 138.357751867269, -30.66479806614716, 2.506628277459239];
    var b = [-54.47609879822406, 161.5858368580409, -155.6989798598866, 66.80131188771972, -13.28068155288572];
    var c = [-0.007784894002430293, -0.3223964580411365, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783];
    var d = [0.007784695709041462, 0.3224671290700398, 2.445134137142996, 3.754408661907416];
    var q, r;
    if (p < 0.02425) { q = Math.sqrt(-2 * Math.log(p)); return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
    if (p > 0.97575) return -probit(1 - p);
    q = p - 0.5; r = q * q;
    return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
  }
  function lerp(x, y, t) {
    var n = x.length;
    if (!n) return NaN;
    if (t <= x[0]) return y[0];
    if (t >= x[n - 1]) return y[n - 1];
    var lo = 0, hi = n - 1;
    while (hi - lo > 1) { var m = (lo + hi) >> 1; if (x[m] <= t) lo = m; else hi = m; }
    return y[lo] + (y[hi] - y[lo]) * (t - x[lo]) / (x[hi] - x[lo]);
  }
  /* weights optional (e.g. thickness). Equal values share one score (the middle of their probability block).
     Returns {fwd(v), back(y), values (distinct, ascending), scores}. Both directions interpolate linearly and clamp at
     the ends, so back() never leaves the smallest and largest value given. With one distinct value its score is 0. */
  function normalScore(values, weights) {
    var list = [], total = 0, i;
    for (i = 0; i < values.length; i++) {
      var w = weights ? weights[i] : 1;
      if (fin(values[i]) && w > 0) { list.push([values[i], w]); total += w; }
    }
    list.sort(function (a, b) { return a[0] - b[0]; });
    var vals = [], scores = [], cum = 0;
    for (i = 0; i < list.length;) {
      var v = list[i][0], block = 0;
      while (i < list.length && list[i][0] === v) block += list[i++][1];
      vals.push(v); scores.push(probit((cum + block / 2) / total));
      cum += block;
    }
    if (vals.length === 1) scores[0] = 0;
    return { values: vals, scores: scores,
      fwd: function (v) { return lerp(vals, scores, v); },
      back: function (y) { return lerp(scores, vals, y); } };
  }

  /* Cell declustering: blocks of `cell` metres (areal), each occupied block gets the same total weight.
     Returns one weight per datum, mean 1. */
  function declus(data, g, cell) {
    var count = {}, keys = data.map(function (d) {
      var i = d.id % g.nx, j = Math.floor(d.id / g.nx) % g.ny;
      var key = Math.floor((i + 0.5) * g.dx / cell) + ':' + Math.floor((j + 0.5) * g.dy / cell);
      count[key] = (count[key] || 0) + 1;
      return key;
    });
    var blocks = Object.keys(count).length;
    return keys.map(function (key) { return data.length / blocks / count[key]; });
  }

  /* ---------- the moving neighbourhood ---------- */
  function cellData(g, data) { // id -> value; the last datum of a cell wins
    var n = g.nx * g.ny * g.nk, map = new Map();
    (data || []).forEach(function (d) { if (d && d.id >= 0 && d.id < n && fin(d.v) && (!g.act || g.act[d.id])) map.set(d.id, d.v); });
    return map;
  }
  /* Offsets between cells are integers, so correlations and distances are tabulated once. search = variogram that sets
     the search distance; radius = search radius in ranges (Infinity = no limit). */
  function neighbourhood(g, search, radius, variograms) {
    var m = complete(search), d2 = metric(m), a = m.azimuth * Math.PI / 180, s = Math.abs(Math.sin(a)), c = Math.abs(Math.cos(a));
    var rx = g.nx - 1, ry = g.ny - 1, rk = g.nk - 1;
    if (radius < Infinity) {
      rx = Math.min(rx, Math.floor(radius * Math.hypot(m.major * s, m.minor * c) / g.dx));
      ry = Math.min(ry, Math.floor(radius * Math.hypot(m.major * c, m.minor * s) / g.dy));
      rk = Math.min(rk, Math.floor(radius * m.vert / g.dz));
    }
    /* two neighbours of one cell can be twice the radius apart */
    var hx = Math.min(g.nx - 1, 2 * rx), hy = Math.min(g.ny - 1, 2 * ry), hk = Math.min(g.nk - 1, 2 * rk);
    var W = 2 * hx + 1, H = 2 * hy + 1, size = W * H * (2 * hk + 1), mid = (hk * H + hy) * W + hx;
    var dist = new Float32Array(size), max2 = radius * radius; // Float32 halves the memory on large grids
    var tables = variograms.map(function () { return new Float32Array(size); }), ms = variograms.map(complete), mt = ms.map(metric);
    var di, dj, dk, t, q = 0;
    for (dk = -hk; dk <= hk; dk++) for (dj = -hy; dj <= hy; dj++) for (di = -hx; di <= hx; di++, q++) {
      var x = di * g.dx, y = dj * g.dy, z = dk * g.dz;
      dist[q] = d2(x, y, z);
      for (t = 0; t < ms.length; t++) tables[t][q] = shape(ms[t].type, mt[t](x, y, z), ms[t].nugget);
    }
    return { g: g, rx: rx, ry: ry, rk: rk, W: W, H: H, mid: mid, dist: dist, max2: max2, tables: tables };
  }
  /* Offsets inside the search radius, nearest first (bucket sort), at most `limit` of them. */
  function spiral(nb, limit) {
    var B = 2048, max2 = nb.max2, count = new Int32Array(B + 1), found = [], di, dj, dk, i;
    for (dk = -nb.rk; dk <= nb.rk; dk++) for (dj = -nb.ry; dj <= nb.ry; dj++) for (di = -nb.rx; di <= nb.rx; di++) {
      if (!di && !dj && !dk) continue;
      var d = nb.dist[nb.mid + (dk * nb.H + dj) * nb.W + di];
      if (d > max2) continue;
      var b = Math.min(B - 1, Math.floor(Math.sqrt(d / max2) * B));
      found.push(di, dj, dk, b); count[b + 1]++;
    }
    for (i = 1; i <= B; i++) count[i] += count[i - 1];
    var n = found.length / 4, I = new Int32Array(n), J = new Int32Array(n), K = new Int32Array(n);
    for (i = 0; i < n; i++) { var at = count[found[4 * i + 3]]++; I[at] = found[4 * i]; J[at] = found[4 * i + 1]; K[at] = found[4 * i + 2]; }
    return { n: Math.min(n, limit), i: I, j: J, k: K };
  }
  /* Finds up to `max` known cells around a cell. While few cells are known every one of them is checked; once they are
     dense the spiral is walked instead, which finds the near ones much sooner. */
  function searcher(nb, max) {
    var g = nb.g, n = g.nx * g.ny * g.nk, known = new Uint8Array(n);
    var listId = new Int32Array(n), listI = new Int32Array(n), listJ = new Int32Array(n), listK = new Int32Array(n), count = 0;
    var id = new Int32Array(max), off = new Int32Array(max), far = new Float64Array(max), sp = null;
    var W = nb.W, WH = nb.W * nb.H, crossover = Math.sqrt(2 * max * n);
    return {
      id: id, off: off,
      add: function (cell) {
        known[cell] = 1;
        listId[count] = cell; listI[count] = cell % g.nx; listJ[count] = Math.floor(cell / g.nx) % g.ny; listK[count] = Math.floor(cell / (g.nx * g.ny));
        count++;
      },
      /* fills id[] and off[] (table offset from the cell) and returns how many were found */
      find: function (i, j, k) {
        var m = 0, q, di, dj, dk, d, p, o;
        if (count <= crossover) {
          for (q = 0; q < count; q++) {
            di = listI[q] - i; if (di > nb.rx || di < -nb.rx) continue;
            dj = listJ[q] - j; if (dj > nb.ry || dj < -nb.ry) continue;
            dk = listK[q] - k; if (dk > nb.rk || dk < -nb.rk) continue;
            o = dk * WH + dj * W + di;
            d = nb.dist[nb.mid + o];
            if (d > nb.max2 || (m === max && d >= far[max - 1])) continue;
            for (p = m < max ? m++ : max - 1; p > 0 && far[p - 1] > d; p--) { far[p] = far[p - 1]; id[p] = id[p - 1]; off[p] = off[p - 1]; }
            far[p] = d; id[p] = listId[q]; off[p] = o;
          }
          return m;
        }
        if (!sp) sp = spiral(nb, 30000);
        for (q = 0; q < sp.n && m < max; q++) {
          di = sp.i[q]; if (i + di < 0 || i + di >= g.nx) continue;
          dj = sp.j[q]; if (j + dj < 0 || j + dj >= g.ny) continue;
          dk = sp.k[q]; if (k + dk < 0 || k + dk >= g.nk) continue;
          var cell = ((k + dk) * g.ny + j + dj) * g.nx + i + di;
          if (!known[cell]) continue;
          id[m] = cell; off[m] = dk * WH + dj * W + di; m++;
        }
        return m;
      }
    };
  }
  /* Cholesky solver for the small kriging matrices. A tiny value is added to the diagonal if the matrix is not
     positive definite (possible with the gaussian model). */
  function solver(max) {
    var L = new Float64Array(max * max), inv = new Float64Array(max), n = 0;
    function factor(nb, table, off, m) {
      var jitter = 0, i, j, k, s, mid = nb.mid;
      n = m;
      for (;;) {
        var ok = true;
        for (i = 0; i < m && ok; i++) {
          for (j = 0; j <= i; j++) {
            s = i === j ? 1 + jitter : table[mid + off[i] - off[j]];
            for (k = 0; k < j; k++) s -= L[i * max + k] * L[j * max + k];
            if (i === j) { if (!(s > 1e-10)) { ok = false; break; } inv[i] = 1 / Math.sqrt(s); }
            else L[i * max + j] = s * inv[j];
          }
        }
        if (ok) return;
        if (jitter > 1e3) throw new Error('The variogram gives no usable number here. Check the ranges and the positions of the wells.'); // NaN would loop for ever
        jitter = jitter ? jitter * 10 : 1e-8;
      }
    }
    function solve(b, x) {
      var i, k, s;
      for (i = 0; i < n; i++) { s = b[i]; for (k = 0; k < i; k++) s -= L[i * max + k] * x[k]; x[i] = s * inv[i]; }
      for (i = n - 1; i >= 0; i--) { s = x[i]; for (k = i + 1; k < n; k++) s -= L[k * max + i] * x[k]; x[i] = s * inv[i]; }
    }
    return { factor: factor, solve: solve };
  }
  /* Data search for kriging (no simulated cells). Taking simply the nearest data would fill the whole neighbourhood
     from one or two wells and leave sharp edges where the set of wells changes, so the search goes by grid column:
     the `max` nearest columns with data, and from each the `percol` data closest in layer number. By default percol is
     max / number of columns (at least 1). A deviated well counts as several columns. Same find() as searcher(). */
  function columnSearch(nb, map, max, percol) {
    var g = nb.g, layer = g.nx * g.ny, by = new Map();
    Array.from(map.keys()).sort(function (a, b) { return a - b; }).forEach(function (cell) {
      var c = cell % layer;
      if (!by.has(c)) by.set(c, []);
      by.get(c).push(cell);
    });
    var cols = Array.from(by.keys()), use = Math.min(max, cols.length), per = percol > 0 ? percol : Math.max(1, Math.floor(max / cols.length));
    var id = new Int32Array(max), off = new Int32Array(max), W = nb.W, WH = nb.W * nb.H;
    var near = [], d = new Float64Array(cols.length), order = cols.map(function (c, q) { return q; }), at = -1;
    return {
      id: id, off: off,
      find: function (i, j, k) {
        var here = j * g.nx + i, q, m = 0;
        if (here !== at) { // the column ranking is the same for every layer
          at = here;
          for (q = 0; q < cols.length; q++) d[q] = nb.dist[nb.mid + (Math.floor(cols[q] / g.nx) - j) * W + cols[q] % g.nx - i];
          order.sort(function (a, b) { return d[a] - d[b] || a - b; });
          near = order.slice(0, use).map(function (q) { return cols[q]; });
        }
        for (var c = 0; c < near.length && m < max; c++) {
          var list = by.get(near[c]), lo = 0, hi = list.length;
          while (lo < hi) { var mid = (lo + hi) >> 1; if (Math.floor(list[mid] / layer) < k) lo = mid + 1; else hi = mid; }
          var down = lo, up = lo - 1;
          for (var t = 0; t < per && m < max && (up >= 0 || down < list.length); t++) {
            var cell = up < 0 || (down < list.length && Math.floor(list[down] / layer) - k <= k - Math.floor(list[up] / layer)) ? list[down++] : list[up--];
            id[m] = cell;
            off[m] = (Math.floor(cell / layer) - k) * WH + (Math.floor(cell / g.nx) % g.ny - j) * W + cell % g.nx - i;
            m++;
          }
        }
        return m;
      }
    };
  }
  function radiusOf(v) { var t = v.type || 'spherical'; return t === 'exponential' ? 1.5 : t === 'gaussian' ? 1.2 : 1; }

  /* Random path over `cells`, coarse lattice first (every 8th, 4th, 2nd cell, then the rest) so that long ranges are
     reproduced. The lattice origin moves with the seed. */
  function path(g, cells, random) {
    var sx = Math.floor(random() * 8), sy = Math.floor(random() * 8), sk = Math.floor(random() * 8);
    var levels = [[], [], [], []], i;
    for (i = 0; i < cells.length; i++) {
      var id = cells[i], a = id % g.nx + sx, b = Math.floor(id / g.nx) % g.ny + sy, c = Math.floor(id / (g.nx * g.ny)) + sk, level = 3;
      if (!(a % 8 || b % 8 || c % 4)) level = 0; else if (!(a % 4 || b % 4 || c % 4)) level = 1; else if (!(a % 2 || b % 2 || c % 2)) level = 2;
      levels[level].push(id);
    }
    var out = new Int32Array(cells.length), n = 0;
    levels.forEach(function (list) {
      for (var q = list.length - 1; q > 0; q--) { var r = Math.floor(random() * (q + 1)), t = list[q]; list[q] = list[r]; list[r] = t; }
      for (var p = 0; p < list.length; p++) out[n++] = list[p];
    });
    return out;
  }
  function freeCells(g, taken) {
    var n = g.nx * g.ny * g.nk, out = [], i;
    for (i = 0; i < n; i++) if ((!g.act || g.act[i]) && !taken.has(i)) out.push(i);
    return out;
  }
  function gauss(random) { return Math.sqrt(-2 * Math.log(random())) * Math.cos(2 * Math.PI * random()); }

  /* Runs a generator to the end and returns its result; onProgress(fraction) is optional. */
  function run(gen, onProgress) {
    var r = gen.next();
    while (!r.done) { if (onProgress) onProgress(r.value); r = gen.next(); }
    return r.value;
  }

  /* ---------- kriging ---------- */
  /* Ordinary (default) or simple kriging from at most o.max (16) data near in anisotropic distance, spread over the
     wells (see columnSearch); no search limit. o: {kind: 'ordinary' | 'simple', max, percol, mean (simple kriging, default data mean), sill (scales the variance, 1),
     clamp (keep inside the data range, true)}. Returns {value, variance} (Float32Array), or null without data.
     Data cells keep their value (to Float32 precision) with variance 0. */
  function krige(g, data, v, o) {
    o = o || {};
    var map = cellData(g, data);
    if (!map.size) return null;
    var n = g.nx * g.ny * g.nk, value = new Float32Array(n).fill(NaN), vari = new Float32Array(n).fill(NaN);
    var max = Math.max(1, Math.min(o.max || 16, map.size)), sill = o.sill > 0 ? o.sill : 1, simple = o.kind === 'simple';
    var nb = neighbourhood(g, v || {}, Infinity, [v || {}]), find = columnSearch(nb, map, max, o.percol), chol = solver(max), table = nb.tables[0];
    var lo = Infinity, hi = -Infinity, sum = 0;
    map.forEach(function (x) { lo = Math.min(lo, x); hi = Math.max(hi, x); sum += x; });
    var mean = fin(o.mean) ? o.mean : sum / map.size;
    var c = new Float64Array(max), w = new Float64Array(max), ones = new Float64Array(max).fill(1), one = new Float64Array(max);
    var id, a;
    for (id = 0; id < n; id++) {
      if (g.act && !g.act[id]) continue;
      if (map.has(id)) { value[id] = map.get(id); vari[id] = 0; continue; }
      var m = find.find(id % g.nx, Math.floor(id / g.nx) % g.ny, Math.floor(id / (g.nx * g.ny)));
      chol.factor(nb, table, find.off, m);
      for (a = 0; a < m; a++) c[a] = table[nb.mid + find.off[a]];
      chol.solve(c, w);
      var mu = 0;
      if (!simple) {
        chol.solve(ones, one);
        var sw = 0, so = 0;
        for (a = 0; a < m; a++) { sw += w[a]; so += one[a]; }
        mu = (sw - 1) / so;
        for (a = 0; a < m; a++) w[a] -= mu * one[a];
      }
      var est = simple ? mean : 0, s = 1 - mu;
      for (a = 0; a < m; a++) { est += w[a] * (map.get(find.id[a]) - (simple ? mean : 0)); s -= w[a] * c[a]; }
      if (o.clamp !== false) est = est < lo ? lo : est > hi ? hi : est;
      value[id] = est; vari[id] = Math.max(0, s) * sill;
    }
    return { value: value, variance: vari };
  }

  /* ---------- sequential Gaussian simulation ---------- */
  /* Generator: yields progress 0..1, returns Float32Array (NaN outside the grid), or null when there are neither data
     nor o.values. o: {seed (1), max (12 neighbours, data and simulated together), trend (Float32Array, local mean in
     data units), values (extra numbers pooled with the data to define the distribution), weights (one per data entry,
     e.g. from declus)}. Simple kriging of normal scores; data are honoured; results stay inside the range of the data
     and o.values. With a trend the simulation is done on the residuals (value - trend); extra values are taken as
     residuals about the mean trend. A single distinct value gives a constant field. */
  function* sgs(g, data, v, o) {
    o = o || {};
    var n = g.nx * g.ny * g.nk, map = cellData(g, data), extra = (o.values || []).filter(fin);
    if (!map.size && !extra.length) return null;
    var trend = null, id, i;
    if (o.trend) {
      var sum = 0, cnt = 0;
      for (id = 0; id < n; id++) if ((!g.act || g.act[id]) && fin(o.trend[id])) { sum += o.trend[id]; cnt++; }
      var fill = cnt ? sum / cnt : 0;
      trend = new Float64Array(n);
      for (id = 0; id < n; id++) trend[id] = fin(o.trend[id]) ? o.trend[id] : fill;
    }
    var vals = [], w = [], weightOf = new Map(), atData = 0;
    if (o.weights) (data || []).forEach(function (d, q) { weightOf.set(d.id, o.weights[q]); });
    var lo = Infinity, hi = -Infinity;
    map.forEach(function (x, c) {
      var r = trend ? x - trend[c] : x;
      vals.push(r); w.push(o.weights ? weightOf.get(c) : 1);
      lo = Math.min(lo, x); hi = Math.max(hi, x);
      if (trend) atData += trend[c];
    });
    var shift = 0;
    if (trend && extra.length) {
      if (map.size) shift = atData / map.size;
      else { var total = 0, k = 0; for (id = 0; id < n; id++) if (!g.act || g.act[id]) { total += trend[id]; k++; } shift = k ? total / k : 0; }
    }
    extra.forEach(function (x) { vals.push(x - shift); w.push(1); lo = Math.min(lo, x); hi = Math.max(hi, x); });
    var ns = normalScore(vals, w);

    var max = Math.max(1, o.max || 12), vm = v || {};
    var nb = neighbourhood(g, vm, radiusOf(vm), [vm]), find = searcher(nb, max), chol = solver(max), table = nb.tables[0];
    var y = new Float64Array(n);
    map.forEach(function (x, c) { y[c] = ns.fwd(trend ? x - trend[c] : x); find.add(c); });
    var random = rng(o.seed), order = path(g, freeCells(g, map), random);
    var c0 = new Float64Array(max), wt = new Float64Array(max);
    for (i = 0; i < order.length; i++) {
      id = order[i];
      var m = find.find(id % g.nx, Math.floor(id / g.nx) % g.ny, Math.floor(id / (g.nx * g.ny))), mean = 0, s = 1, a;
      if (m) {
        chol.factor(nb, table, find.off, m);
        for (a = 0; a < m; a++) c0[a] = table[nb.mid + find.off[a]];
        chol.solve(c0, wt);
        for (a = 0; a < m; a++) { mean += wt[a] * y[find.id[a]]; s -= wt[a] * c0[a]; }
      }
      y[id] = mean + Math.sqrt(s > 0 ? s : 0) * gauss(random);
      find.add(id);
      if (i % 2000 === 1999) yield i / order.length;
    }
    var out = new Float32Array(n).fill(NaN);
    for (id = 0; id < n; id++) {
      if (g.act && !g.act[id]) continue;
      var z = ns.back(y[id]) + (trend ? trend[id] : 0);
      out[id] = z < lo ? lo : z > hi ? hi : z;
    }
    map.forEach(function (x, c) { out[c] = x; });
    yield 1;
    return out;
  }

  /* ---------- facies ---------- */
  function faciesSetup(g, data, facies, o) {
    if (!facies || !facies.length) throw new Error('no facies given');
    var n = g.nx * g.ny * g.nk, K = facies.length, index = new Map(), total = 0, k;
    facies.forEach(function (f, q) {
      if (!(f.code >= 0 && f.code < 255) || index.has(f.code)) throw new Error('facies codes must be distinct and in 0..254');
      index.set(f.code, q); total += f.share > 0 ? f.share : 0;
    });
    var share = facies.map(function (f) { return total > 0 ? Math.max(0, f.share || 0) / total : 1 / K; });
    var map = cellData(g, data);
    map.forEach(function (code) { if (!index.has(code)) throw new Error('data facies code ' + code + ' is not in the facies list'); });
    var prob = facies.map(function (f) { return o.prob && o.prob[f.code] || null; });
    /* local proportion of facies q in cell id, made to add up to 1 */
    function local(id, out) {
      var s = 0, q;
      for (q = 0; q < K; q++) { var p = prob[q] ? prob[q][id] : share[q]; out[q] = p > 0 ? p : 0; s += out[q]; }
      for (q = 0; q < K; q++) out[q] = s > 0 ? out[q] / s : share[q];
    }
    /* one table and one kriging system per distinct variogram */
    var vars = [], keys = [], which = facies.map(function (f) {
      var key = JSON.stringify(complete(f.v)), at = keys.indexOf(key);
      if (at < 0) { at = keys.push(key) - 1; vars.push(f.v || {}); }
      return at;
    });
    /* one search ellipsoid for all facies: the longest ranges, azimuth of the most common facies */
    var main = 0;
    for (k = 1; k < K; k++) if (share[k] > share[main]) main = k;
    var all = facies.map(function (f) { return complete(f.v); });
    var longest = function (key) { return Math.max.apply(null, all.map(function (m) { return m[key]; })); };
    var search = { major: longest('major'), minor: longest('minor'), vert: longest('vert'), azimuth: all[main].azimuth };
    var radius = Math.max.apply(null, all.map(radiusOf));
    return { n: n, K: K, index: index, share: share, map: map, local: local, vars: vars, which: which, search: search, radius: radius };
  }
  /* Indicator simple kriging with local means at one cell: P = p(u) + sum w (I - p(neighbour)), then clipped to 0..1
     and rescaled to add up to 1 (order relations). */
  function indicatorKriging(s, nb, find, chol, max) {
    var K = s.K, c = new Float64Array(max), w = s.vars.map(function () { return new Float64Array(max); });
    var near = []; for (var a = 0; a < max; a++) near.push(new Float64Array(K));
    var here = new Float64Array(K), P = new Float64Array(K);
    return function (id, i, j, k, cat) {
      var m = find.find(i, j, k), t, q, b;
      s.local(id, here);
      for (q = 0; q < K; q++) P[q] = here[q];
      if (m) {
        for (b = 0; b < m; b++) s.local(find.id[b], near[b]);
        for (t = 0; t < s.vars.length; t++) {
          chol.factor(nb, nb.tables[t], find.off, m);
          for (b = 0; b < m; b++) c[b] = nb.tables[t][nb.mid + find.off[b]];
          chol.solve(c, w[t]);
        }
        for (q = 0; q < K; q++) {
          var wq = w[s.which[q]];
          for (b = 0; b < m; b++) P[q] += wq[b] * ((cat[find.id[b]] === q ? 1 : 0) - near[b][q]);
        }
      }
      var sum = 0;
      for (q = 0; q < K; q++) { P[q] = P[q] < 0 ? 0 : P[q] > 1 ? 1 : P[q]; sum += P[q]; }
      for (q = 0; q < K; q++) P[q] = sum > 0 ? P[q] / sum : here[q];
      return P;
    };
  }
  /* Strength of the servo correction in sis: the probability of each facies is multiplied by
     exp(SERVO * (expected share - share so far)) and rescaled. Multiplying keeps a probability of 0 at 0. */
  var SERVO = 12;
  /* Sequential indicator simulation. Generator: yields progress 0..1, returns Uint8Array of facies codes (255 = no cell).
     facies [{code, share, v}], data v = code. o: {seed (1), max (12), prob: {code: Float32Array} local proportions,
     servo (true)}. Data are honoured. The servo steers the shares of the whole zone towards the targets (the shares,
     or the average of o.prob). No data is fine: the result is then unconditional. */
  function* sis(g, data, facies, o) {
    o = o || {};
    var s = faciesSetup(g, data, facies, o), K = s.K, max = Math.max(1, o.max || 12);
    var nb = neighbourhood(g, s.search, s.radius, s.vars), find = searcher(nb, max), chol = solver(max);
    var cat = new Uint8Array(s.n).fill(255), count = new Float64Array(K), want = new Float64Array(K), here = new Float64Array(K), done = 0, q, i;
    function tally(id, q) { s.local(id, here); for (var p = 0; p < K; p++) want[p] += here[p]; count[q]++; done++; }
    s.map.forEach(function (code, id) { cat[id] = s.index.get(code); find.add(id); tally(id, cat[id]); });
    var random = rng(o.seed), order = path(g, freeCells(g, s.map), random), krig = indicatorKriging(s, nb, find, chol, max);
    var servo = o.servo === false ? 0 : SERVO;
    for (i = 0; i < order.length; i++) {
      var id = order[i], P = krig(id, id % g.nx, Math.floor(id / g.nx) % g.ny, Math.floor(id / (g.nx * g.ny)), cat);
      if (servo && done) {
        var sum = 0;
        for (q = 0; q < K; q++) { P[q] *= Math.exp(servo * (want[q] - count[q]) / done); sum += P[q]; }
        for (q = 0; q < K; q++) P[q] /= sum;
      }
      var u = random(), acc = 0, pick = -1;
      for (q = 0; q < K; q++) { if (P[q] > 0) pick = q; acc += P[q]; if (u < acc && P[q] > 0) break; }
      cat[id] = pick; find.add(id); tally(id, pick);
      if (i % 2000 === 1999) yield i / order.length;
    }
    var out = new Uint8Array(s.n).fill(255);
    for (i = 0; i < s.n; i++) if (cat[i] !== 255) out[i] = facies[cat[i]].code;
    yield 1;
    return out;
  }
  /* Indicator kriging from the data only (o.max, default 16, o.percol and search as in krige; o.prob as in sis). Returns
     {codes (most likely facies, Uint8Array), prob: {code: Float32Array}}. Without data each cell gets its proportions. */
  function indicatorKrige(g, data, facies, o) {
    o = o || {};
    var s = faciesSetup(g, data, facies, o), K = s.K, max = Math.max(1, Math.min(o.max || 16, s.map.size || 1));
    var nb = neighbourhood(g, s.search, Infinity, s.vars), find = s.map.size ? columnSearch(nb, s.map, max, o.percol) : searcher(nb, max), chol = solver(max);
    var cat = new Uint8Array(s.n).fill(255);
    s.map.forEach(function (code, id) { cat[id] = s.index.get(code); });
    var krig = indicatorKriging(s, nb, find, chol, max);
    var codes = new Uint8Array(s.n).fill(255), prob = facies.map(function () { return new Float32Array(s.n).fill(NaN); });
    for (var id = 0; id < s.n; id++) {
      if (g.act && !g.act[id]) continue;
      var best = 0, q, P = null;
      if (cat[id] === 255) P = krig(id, id % g.nx, Math.floor(id / g.nx) % g.ny, Math.floor(id / (g.nx * g.ny)), cat);
      for (q = 0; q < K; q++) {
        var p = P ? P[q] : (cat[id] === q ? 1 : 0);
        prob[q][id] = p;
        if (p > prob[best][id]) best = q;
      }
      codes[id] = facies[best].code;
    }
    var by = {};
    facies.forEach(function (f, q) { by[f.code] = prob[q]; });
    return { codes: codes, prob: by };
  }

  /* Vertical proportion curve from the wells. o: {window: layers each side always pooled (0), min: data wanted per
     layer (3); the window widens until that many are found or all layers are used}.
     Returns {share: {code: Float32Array(nk)}, count: Int32Array(nk) data in the layer itself}. The shares of a layer add
     up to 1; with no data at all they are equal. Data with other codes are ignored. */
  function proportions(data, g, codes, o) {
    o = o || {};
    var K = codes.length, layer = g.nx * g.ny, per = [], count = new Int32Array(g.nk), k, q;
    for (k = 0; k < g.nk; k++) per.push(new Float64Array(K));
    cellData(g, data).forEach(function (code, id) {
      var at = codes.indexOf(code);
      if (at >= 0) { per[Math.floor(id / layer)][at]++; count[Math.floor(id / layer)]++; }
    });
    var share = {}, min = o.min > 0 ? o.min : 3, window = o.window > 0 ? o.window : 0;
    codes.forEach(function (c) { share[c] = new Float32Array(g.nk); });
    for (k = 0; k < g.nk; k++) {
      var w = window, sum, total;
      for (;;) {
        sum = new Float64Array(K); total = 0;
        for (var a = Math.max(0, k - w); a <= Math.min(g.nk - 1, k + w); a++) for (q = 0; q < K; q++) { sum[q] += per[a][q]; total += per[a][q]; }
        if (total >= min || w >= g.nk) break;
        w++;
      }
      for (q = 0; q < K; q++) share[codes[q]][k] = total ? sum[q] / total : 1 / K;
    }
    return { share: share, count: count };
  }

  /* Removes isolated single cells: a cell with no face neighbour (6) of its own code takes the most common code of
     those neighbours. o: {data: [{id}] cells left untouched, passes (1)}. Returns a new array. */
  function clean(codes, g, o) {
    o = o || {};
    var out = codes.slice(), keep = new Set((o.data || []).map(function (d) { return d.id; }));
    var layer = g.nx * g.ny, n = layer * g.nk, pass, id, a;
    for (pass = 0; pass < (o.passes || 1); pass++) {
      var changed = 0;
      for (id = 0; id < n; id++) {
        if (out[id] === 255 || keep.has(id)) continue;
        var i = id % g.nx, j = Math.floor(id / g.nx) % g.ny, k = Math.floor(id / layer), near = [];
        if (i > 0) near.push(out[id - 1]);
        if (i < g.nx - 1) near.push(out[id + 1]);
        if (j > 0) near.push(out[id - g.nx]);
        if (j < g.ny - 1) near.push(out[id + g.nx]);
        if (k > 0) near.push(out[id - layer]);
        if (k < g.nk - 1) near.push(out[id + layer]);
        near = near.filter(function (c) { return c !== 255; });
        if (!near.length || near.indexOf(out[id]) >= 0) continue;
        var best = near[0], times = 0;
        for (a = 0; a < near.length; a++) {
          var t = 0, b;
          for (b = 0; b < near.length; b++) if (near[b] === near[a]) t++;
          if (t > times) { times = t; best = near[a]; }
        }
        out[id] = best; changed++;
      }
      if (!changed) break;
    }
    return out;
  }

  var api = { rng: rng, model: model, experimental: experimental, variance: variance, fit: fit, normalScore: normalScore,
    declus: declus, krige: krige, sgs: sgs, sis: sis, indicatorKrige: indicatorKrige, proportions: proportions,
    clean: clean, quantiles: quantiles, summary: summary, run: run };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.OHGeo = api;
})(typeof self !== 'undefined' ? self : this);
