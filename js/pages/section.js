/* Section: look at the seismic and pick horizons and faults on it. */
(function () {
  'use strict';

  /* ---------- calculations: no page code in here ---------- */
  function sinc(tr, x) { // 8 point windowed sinc between samples
    var i0 = Math.floor(x), s = 0, w = 0;
    for (var i = i0 - 3; i <= i0 + 4; i++) {
      var v = tr[i]; if (i < 0 || i >= tr.length || v !== v) continue;
      var d = (x - i) * Math.PI, k = Math.abs(d) < 1e-9 ? 1 : Math.sin(d) / d * (0.5 + 0.5 * Math.cos(d / 4)); s += v * k; w += k;
    }
    return w ? s / w : NaN;
  }
  function vertex(a, b, c) { var d = a - 2 * b + c; return d ? Math.max(-1, Math.min(1, 0.5 * (a - c) / d)) : 0; }

  /* Positions (in samples, with fractions) of one kind of event within win samples of s. kind: peak, trough, zup, zdown. */
  function events(tr, s, win, kind) {
    var out = [], lo = Math.max(1, Math.floor(s - win) - 1), hi = Math.min(tr.length - 2, Math.ceil(s + win) + 1), i, j, x;
    for (i = lo; i <= hi; i++) {
      var a = tr[i - 1], b = tr[i], c = tr[i + 1];
      if (kind === 'peak' || kind === 'trough') {
        var sg = kind === 'peak' ? 1 : -1;
        if (!(sg * b > 0 && sg * b > sg * a)) continue;
        for (j = i; j + 1 < tr.length && tr[j + 1] === b; j++); // flat top of a clipped trace
        if (!(sg * tr[j + 1] < sg * b)) continue;
        if (j > i) x = (i + j) / 2;
        else {
          x = i + vertex(a, b, c);
          var y0 = sinc(tr, x - 0.25), y1 = sinc(tr, x), y2 = sinc(tr, x + 0.25), r = vertex(y0, y1, y2); if (r === r) x += 0.25 * r;
        }
      } else {
        if (!(kind === 'zup' ? b < 0 && c >= 0 : b > 0 && c <= 0)) continue;
        x = i + b / (b - c);
      }
      if (Math.abs(x - s) <= win + 1e-9) out.push(x);
    }
    return out;
  }
  var KINDS = { ext: ['peak', 'trough'], any: ['peak', 'trough', 'zup', 'zdown'], zero: ['zup', 'zdown'], peak: ['peak'], trough: ['trough'], zup: ['zup'], zdown: ['zdown'] };
  /* The nearest event of the wanted kind: {s, kind} or null. */
  function snap(tr, s, win, want) {
    var best = null;
    (KINDS[want] || KINDS.ext).forEach(function (k) { events(tr, s, win, k).forEach(function (x) { if (!best || Math.abs(x - s) < Math.abs(best.s - s)) best = { s: x, kind: k }; }); });
    return best;
  }
  /* Normalised correlation of the window around sample ia of a with the window around ib of b. NaN when it cannot be told. */
  function ncc(a, ia, b, ib, half) {
    var n = 2 * half + 1, sa = 0, sb = 0, i, x, y;
    if (ia - half < 0 || ib - half < 0 || ia + half >= a.length || ib + half >= b.length) return NaN;
    for (i = -half; i <= half; i++) { sa += a[ia + i]; sb += b[ib + i]; }
    sa /= n; sb /= n;
    var xy = 0, xx = 0, yy = 0;
    for (i = -half; i <= half; i++) { x = a[ia + i] - sa; y = b[ib + i] - sb; xy += x * y; xx += x * x; yy += y * y; }
    return xx > 1e-20 && yy > 1e-20 ? xy / Math.sqrt(xx * yy) : NaN;
  }
  /* Follow an event from one trace to the next. o: {half, jump (samples), minCorr}. Returns {s, cc} or {stop: reason}. */
  function match(ref, sRef, tar, kind, o) {
    var c = Math.round(sRef), J = Math.ceil(o.jump), best = -2, lag = 0, L, v;
    for (L = 0; L <= J; L++) for (var g = 0; g < (L ? 2 : 1); g++) { var l = g ? -L : L; v = ncc(ref, c, tar, c + l, o.half); if (v > best) { best = v; lag = l; } }
    if (best === -2) return { stop: 'no data' };
    if (best < o.minCorr) return { stop: 'low correlation' };
    var near = events(tar, sRef + lag, 2.5, kind), s = null;
    near.forEach(function (x) { if (s === null || Math.abs(x - sRef - lag) < Math.abs(s - sRef - lag)) s = x; });
    if (s === null) return { stop: 'event ends' };
    if (Math.abs(s - sRef) > o.jump + 0.5) return { stop: 'jump' };
    return { s: s, cc: best };
  }
  /* Both ways along a line of n traces from trace i0. blocked(i, j, si, sj) says a fault lies between. */
  function track2d(n, get, i0, s0, kind, o, blocked) {
    var out = new Float64Array(n).fill(NaN), stops = [];
    out[i0] = s0;
    [-1, 1].forEach(function (d) {
      var i = i0, why = 'end of line';
      while (i + d >= 0 && i + d < n) {
        var j = i + d, m = match(get(i), out[i], get(j), kind, o);
        if (m.stop) { why = m.stop; break; }
        if (blocked && blocked(i, j, out[i], m.s)) { why = 'fault'; break; }
        out[j] = m.s; i = j;
      }
      stops.push({ at: i, why: why });
    });
    return { s: out, stops: stops };
  }
  /* 3D tracking: the surface grows from its starting picks, best correlation first.
     get(cell) -> trace; picks: Float64Array of sample positions (NaN = not picked), filled in place.
     o: {half, jump, minCorr, minSeed}. seeds: [{cell, s}] used to stop drift away from the seed wavelet. */
  function tracker(nIl, nXl, get, picks, kind, o, seeds, blocked) {
    var heap = [], count = 0, added = 0;
    function push(e) { var i = heap.length; heap.push(e); while (i) { var p = (i - 1) >> 1; if (heap[p].cc >= e.cc) break; heap[i] = heap[p]; i = p; } heap[i] = e; }
    function pop() {
      var top = heap[0], e = heap.pop(), n = heap.length, i = 0;
      if (n) { for (;;) { var k = 2 * i + 1; if (k >= n) break; if (k + 1 < n && heap[k + 1].cc > heap[k].cc) k++; if (heap[k].cc <= e.cc) break; heap[i] = heap[k]; i = k; } heap[i] = e; }
      return top;
    }
    var refs = (seeds || []).slice(0, 24).map(function (q) { return { tr: get(q.cell), c: Math.round(q.s) }; });
    function like(tr, s) { if (!refs.length || !(o.minSeed > -1)) return true; var c = Math.round(s); for (var i = 0; i < refs.length; i++) if (ncc(refs[i].tr, refs[i].c, tr, c, o.half) >= o.minSeed) return true; return false; }
    function spread(cell) {
      var a = (cell / nXl) | 0, b = cell - a * nXl, s = picks[cell], tr = get(cell);
      for (var k = 0; k < 4; k++) {
        var a2 = a + (k === 0 ? 1 : k === 1 ? -1 : 0), b2 = b + (k === 2 ? 1 : k === 3 ? -1 : 0);
        if (a2 < 0 || b2 < 0 || a2 >= nIl || b2 >= nXl) continue;
        var c2 = a2 * nXl + b2; if (picks[c2] === picks[c2]) continue;
        var t2 = get(c2); if (!t2) continue;
        var m = match(tr, s, t2, kind, o); if (m.stop) continue;
        if (blocked && blocked(a, b, s, a2, b2, m.s)) continue;
        if (!like(t2, m.s)) continue;
        push({ cell: c2, s: m.s, cc: m.cc });
      }
    }
    function torn(e) {
      var a = (e.cell / nXl) | 0, b = e.cell - a * nXl, lim = o.jump + 0.5;
      return (a > 0 && Math.abs(picks[e.cell - nXl] - e.s) > lim) || (a < nIl - 1 && Math.abs(picks[e.cell + nXl] - e.s) > lim) || (b > 0 && Math.abs(picks[e.cell - 1] - e.s) > lim) || (b < nXl - 1 && Math.abs(picks[e.cell + 1] - e.s) > lim);
    }
    var start = [], at = 0; for (var c = 0; c < picks.length; c++) if (picks[c] === picks[c]) start.push(c);
    return {
      get added() { return added; }, get seen() { return count; },
      step: function (max) { // true when nothing is left to do
        for (var n = 0; n < max; n++) {
          if (at < start.length) { spread(start[at++]); continue; }
          if (!heap.length) return true;
          var e = pop(); count++; if (picks[e.cell] === picks[e.cell]) continue;
          if (torn(e)) continue; // it does not meet the surface already there: a skip to another cycle
          picks[e.cell] = e.s; added++; spread(e.cell);
        }
        return at >= start.length && !heap.length;
      }
    };
  }

  /* ---------- faults ---------- */
  function atFraction(st, f) { var x = f * (st.length - 1), i = Math.min(st.length - 2, Math.floor(x)), u = x - i, p = st[i], q = st[i + 1]; return [p[0] + (q[0] - p[0]) * u, p[1] + (q[1] - p[1]) * u, p[2] + (q[2] - p[2]) * u]; }
  /* Triangles [p, q, r] of a fault: neighbouring sticks are joined, and the two end sticks reach `reach` lines further. */
  function mesh(fault, reach) {
    var sticks = fault.sticks.filter(function (s) { return s.length > 1; }).map(function (s) { return s.slice().sort(function (p, q) { return p[2] - q[2]; }); });
    if (!sticks.length) return [];
    function mid(s) { var a = 0, b = 0; s.forEach(function (p) { a += p[0]; b += p[1]; }); return [a / s.length, b / s.length]; }
    function same(s, k) { return s.every(function (p) { return Math.abs(p[k] - s[0][k]) < 1e-6; }); }
    var across = same(sticks[0], 0) ? 0 : same(sticks[0], 1) ? 1 : 0; // the axis the sticks step along
    sticks.sort(function (p, q) { return mid(p)[across] - mid(q)[across]; });
    function moved(s, d) { return s.map(function (p) { var o = p.slice(); o[across] += d; return o; }); }
    var all = [moved(sticks[0], -reach)].concat(sticks, [moved(sticks[sticks.length - 1], reach)]), tris = [];
    for (var i = 0; i + 1 < all.length; i++) {
      var n = Math.max(all[i].length, all[i + 1].length) - 1;
      for (var k = 0; k < n; k++) {
        var p = atFraction(all[i], k / n), q = atFraction(all[i], (k + 1) / n), r = atFraction(all[i + 1], k / n), s = atFraction(all[i + 1], (k + 1) / n);
        tris.push([p, q, r], [q, s, r]);
      }
    }
    return tris;
  }
  function crosses(p, q, tri) { // does the straight step p -> q pass through the triangle
    var a = tri[0], e1x = tri[1][0] - a[0], e1y = tri[1][1] - a[1], e1z = tri[1][2] - a[2], e2x = tri[2][0] - a[0], e2y = tri[2][1] - a[1], e2z = tri[2][2] - a[2];
    var dx = q[0] - p[0], dy = q[1] - p[1], dz = q[2] - p[2], hx = dy * e2z - dz * e2y, hy = dz * e2x - dx * e2z, hz = dx * e2y - dy * e2x, det = e1x * hx + e1y * hy + e1z * hz;
    if (Math.abs(det) < 1e-9) return false;
    var sx = p[0] - a[0], sy = p[1] - a[1], sz = p[2] - a[2], u = (sx * hx + sy * hy + sz * hz) / det; if (u < -1e-9 || u > 1 + 1e-9) return false;
    var qx = sy * e1z - sz * e1y, qy = sz * e1x - sx * e1z, qz = sx * e1y - sy * e1x, v = (dx * qx + dy * qy + dz * qz) / det; if (v < -1e-9 || u + v > 1 + 1e-9) return false;
    var t = (e2x * qx + e2y * qy + e2z * qz) / det; return t >= -1e-9 && t <= 1 + 1e-9;
  }
  /* blocked(a1, b1, t1, a2, b2, t2) for all faults, or null when there are none. */
  function blocker(faults, reach) {
    var tris = []; faults.forEach(function (f) { mesh(f, reach === undefined ? 5 : reach).forEach(function (t) { tris.push({ t: t, lo: [0, 1, 2].map(function (k) { return Math.min(t[0][k], t[1][k], t[2][k]); }), hi: [0, 1, 2].map(function (k) { return Math.max(t[0][k], t[1][k], t[2][k]); }) }); }); });
    if (!tris.length) return null;
    return function (a1, b1, t1, a2, b2, t2) {
      for (var i = 0; i < tris.length; i++) {
        var q = tris[i];
        if (Math.max(a1, a2) < q.lo[0] || Math.min(a1, a2) > q.hi[0] || Math.max(b1, b2) < q.lo[1] || Math.min(b1, b2) > q.hi[1] || Math.max(t1, t2) < q.lo[2] || Math.min(t1, t2) > q.hi[2]) continue;
        if (crosses([a1, b1, t1], [a2, b2, t2], q.t)) return true;
      }
      return false;
    };
  }
  /* Where a fault's surface meets a line (axis 0 = inline k, 1 = crossline k, 2 = time k): segments of two points. */
  function cut(tris, axis, k) {
    var out = [];
    tris.forEach(function (t) {
      var pts = [];
      for (var i = 0; i < 3; i++) { var p = t[i], q = t[(i + 1) % 3], dp = p[axis] - k, dq = q[axis] - k; if ((dp < 0) === (dq < 0)) continue; var u = dp / (dp - dq); pts.push([p[0] + (q[0] - p[0]) * u, p[1] + (q[1] - p[1]) * u, p[2] + (q[2] - p[2]) * u]); }
      if (pts.length === 2) out.push(pts);
    });
    return out;
  }

  /* Fill holes no wider than maxGap traces, between picks on both sides along the inline or crossline. Returns how many. */
  function fillGaps(grid, nIl, nXl, maxGap, blocked, live) {
    var sum = new Float64Array(grid.length), num = new Uint8Array(grid.length), n = 0;
    function run(len, stride, first, along) {
      var last = -1;
      for (var i = 0; i < len; i++) {
        var c = first + i * stride; if (grid[c] !== grid[c]) continue;
        if (last >= 0 && i - last > 1 && i - last - 1 <= maxGap) {
          var t0 = grid[first + last * stride], t1 = grid[c], a = (first / nXl) | 0, b = first % nXl;
          var p = along ? [a, last] : [last, b], q = along ? [a, i] : [i, b];
          if (!blocked || !blocked(p[0], p[1], t0, q[0], q[1], t1)) for (var j = last + 1; j < i; j++) { var m = first + j * stride; sum[m] += t0 + (t1 - t0) * (j - last) / (i - last); num[m]++; }
        }
        last = i;
      }
    }
    for (var a = 0; a < nIl; a++) run(nXl, 1, a * nXl, true);
    for (var b = 0; b < nXl; b++) run(nIl, nXl, b, false);
    for (var c = 0; c < grid.length; c++) if (num[c] && (!live || live(c))) { grid[c] = sum[c] / num[c]; n++; }
    return n;
  }

  /* ---------- attributes on a cube (trace after trace, ns samples each) ---------- */
  /* 1 - semblance of the trace and its neighbours (3 by 3) over 2 half + 1 samples around k. Rows aFrom to aTo. */
  function variance(data, nIl, nXl, ns, k, half, aFrom, aTo, out) {
    var lo = Math.max(0, k - half), hi = Math.min(ns - 1, k + half), m = hi - lo + 1, s1 = new Float64Array(m), s2 = new Float64Array(m);
    for (var a = aFrom; a < aTo; a++) for (var b = 0; b < nXl; b++) {
      var n = 0, t; s1.fill(0); s2.fill(0);
      for (var i = Math.max(0, a - 1); i <= Math.min(nIl - 1, a + 1); i++) for (var j = Math.max(0, b - 1); j <= Math.min(nXl - 1, b + 1); j++) {
        var at = (i * nXl + j) * ns, any = 0; for (t = 0; t < m; t++) { var v = data[at + lo + t]; if (v === v && v !== 0) any = 1; }
        if (!any) continue; // dead or missing trace
        n++; for (t = 0; t < m; t++) { v = data[at + lo + t] || 0; s1[t] += v; s2[t] += v * v; }
      }
      var num = 0, den = 0; for (t = 0; t < m; t++) { num += s1[t] * s1[t]; den += s2[t]; }
      out[a * nXl + b] = n > 1 && den > 0 ? Math.max(0, 1 - num / (n * den)) : NaN;
    }
  }
  /* RMS amplitude of each trace between samples around centre(cell) (NaN skips the trace). scale turns stored values into amplitude. */
  function rms(data, ns, centre, half, scale, from, to, out) {
    for (var c = from; c < to; c++) {
      var k = centre(c), s = 0, n = 0, any = 0;
      if (k === k) for (var t = Math.max(0, Math.round(k) - half); t <= Math.min(ns - 1, Math.round(k) + half); t++) { var v = data[c * ns + t]; if (v === v) { s += v * v; n++; if (v !== 0) any = 1; } }
      out[c] = n && any ? Math.sqrt(s / n) * scale : NaN;
    }
  }

  /* ---------- exports and checks ---------- */
  function horizonText(h, vol) {
    var out = ['# Horizon ' + h.name + '. Two-way time in ms, down positive.' + (vol.hasXY ? '' : ' The file has no X and Y: these columns are grid positions.'), 'IL XL X Y TWT'];
    for (var a = 0; a < vol.nIl; a++) for (var b = 0; b < vol.nXl; b++) { var t = h.grid[a * vol.nXl + b]; if (t !== t) continue; var p = vol.xy(a, b); out.push(vol.il(a) + ' ' + vol.xl(b) + ' ' + p[0].toFixed(2) + ' ' + p[1].toFixed(2) + ' ' + t.toFixed(2)); }
    return out.join('\r\n') + '\r\n';
  }
  function faultText(f, vol) {
    var out = ['# Fault ' + f.name + '. Two-way time in ms, down positive.', 'X Y TWT STICK'];
    f.sticks.forEach(function (s, i) { s.forEach(function (p) { var q = vol.xy(p[0], p[1]); out.push(q[0].toFixed(2) + ' ' + q[1].toFixed(2) + ' ' + p[2].toFixed(2) + ' ' + (i + 1)); }); });
    return out.join('\r\n') + '\r\n';
  }
  function coverage(grid, live) { var n = 0, of = 0; for (var i = 0; i < grid.length; i++) if (!live || live(i)) { of++; if (grid[i] === grid[i]) n++; } return { picked: n, of: of, share: of ? n / of : 0 }; }
  /* Horizon time at a grid position with fractions: between four picks, else the nearest pick trace. */
  function timeAt(grid, nIl, nXl, a, b) {
    if (!(a > -0.5 && b > -0.5 && a < nIl - 0.5 && b < nXl - 0.5)) return NaN;
    var i = Math.max(0, Math.min(nIl - 2, Math.floor(a))), j = Math.max(0, Math.min(nXl - 2, Math.floor(b))), u = Math.max(0, Math.min(1, a - i)), v = Math.max(0, Math.min(1, b - j));
    if (nIl > 1 && nXl > 1) { var t = (grid[i * nXl + j] * (1 - v) + grid[i * nXl + j + 1] * v) * (1 - u) + (grid[(i + 1) * nXl + j] * (1 - v) + grid[(i + 1) * nXl + j + 1] * v) * u; if (t === t) return t; }
    return grid[Math.round(Math.max(0, a)) * nXl + Math.round(Math.max(0, b))];
  }

  /* The synthetic the tie page left, in the polarity the project uses now (q.pol: the one it was stored with). */
  function synthTrace(q, polarity) {
    if (!q) return null;
    var v = q.v || q.values || q.amp || q.data; if (!v || v.length < 2) return null;
    var tt = q.t || q.twt; if (!tt && isFinite(q.t0) && q.dt) tt = v.map(function (_, i) { return q.t0 + i * q.dt; });
    if (!tt || tt.length !== v.length) return null;
    return { t: tt, v: q.pol && polarity && q.pol !== polarity ? v.map(function (x) { return -x; }) : v };
  }

  var calc = { synthTrace: synthTrace, sinc: sinc, events: events, snap: snap, ncc: ncc, match: match, track2d: track2d, tracker: tracker, mesh: mesh, crosses: crosses, blocker: blocker, cut: cut, fillGaps: fillGaps, variance: variance, rms: rms, horizonText: horizonText, faultText: faultText, coverage: coverage, timeAt: timeAt };
  if (typeof module !== 'undefined' && module.exports) { module.exports = calc; return; }

  /* ---------- the page ---------- */
  var FONT = 'Bahnschrift, "DIN Alternate", "Roboto Condensed", "Arial Narrow", sans-serif';
  var CMAPS = { rwb: ['Red is positive, blue negative', ['#08306b', '#4a8bc9', '#ffffff', '#e0604a', '#8c0d0d']], bwr: ['Blue is positive, red negative', ['#8c0d0d', '#e0604a', '#ffffff', '#4a8bc9', '#08306b']], grey: ['Black is positive, white negative', ['#ffffff', '#808080', '#000000']], rwk: ['Black is positive, red negative', ['#b3150c', '#ee8a72', '#ffffff', '#8a8a8a', '#000000']] };
  var api, S, A = { vol: null, cache: new Map(), tool: 'hand', view: null, undo: [], busy: null, stick: null, showing: false, seq: 0, clip: 1, attr: null, hover: null, stops: '' };
  var ui = {};
  function lut(name) { var stops = CMAPS[name][1].map(function (h) { return [1, 3, 5].map(function (i) { return parseInt(h.substr(i, 2), 16); }); }), out = new Uint32Array(256); for (var i = 0; i < 256; i++) { var x = i / 255 * (stops.length - 1), k = Math.min(stops.length - 2, Math.floor(x)), u = x - k, c = [0, 1, 2].map(function (j) { return Math.round(stops[k][j] + (stops[k + 1][j] - stops[k][j]) * u); }); out[i] = (255 << 24 | c[2] << 16 | c[1] << 8 | c[0]) >>> 0; } return out; }
  function greys() { var o = new Uint32Array(256); for (var i = 0; i < 256; i++) { var g = 255 - i; o[i] = (255 << 24 | g << 16 | g << 8 | g) >>> 0; } return o; }
  function heat() { var st = [[255, 255, 229], [254, 196, 79], [204, 76, 2], [80, 20, 6]], o = new Uint32Array(256); for (var i = 0; i < 256; i++) { var x = i / 255 * 3, k = Math.min(2, Math.floor(x)), u = x - k, c = [0, 1, 2].map(function (j) { return Math.round(st[k][j] + (st[k + 1][j] - st[k][j]) * u); }); o[i] = (255 << 24 | c[2] << 16 | c[1] << 8 | c[0]) >>> 0; } return o; }

  function st() {
    var e = S.state.ext; if (!e.section) e.section = {};
    var s = e.section, d = { dir: 'il', il: null, xl: null, t: null, gain: 1, cmap: 'rwb', wiggle: true, dist: 100, step: 1, flat: '', active: '', fault: '', show: 'amp', win: 16, jump: 4, minCorr: 0.7, minSeed: 0.5, pickWin: 12, snap: 'ext', brush: 3, gap: 5, reach: 5, cubeFrom: null, cubeTo: null, rmsAt: '', wellTrace: {} };
    Object.keys(d).forEach(function (k) { if (s[k] === undefined) s[k] = d[k]; });
    var v = S.vol; if (v) { if (s.il === null || s.il >= v.nIl) s.il = Math.floor(v.nIl / 2); if (s.xl === null || s.xl >= v.nXl) s.xl = Math.floor(v.nXl / 2); if (!v.is3d) { s.dir = 'il'; s.il = 0; } if (s.t === null || s.t < v.t0 || s.t > v.time(v.ns - 1)) s.t = v.time(Math.floor(v.ns / 3)); }
    return s;
  }
  var saveTimer = 0; function keep() { clearTimeout(saveTimer); saveTimer = setTimeout(function () { api.store(); }, 700); }
  function shared(what) { S.emit(what); keep(); }
  function el() { return api.el.apply(api, arguments); }
  function active() { var s = st(); return S.state.horizons.filter(function (h) { return h.id === s.active; })[0] || S.state.horizons[0] || null; }
  function activeFault() { var s = st(); return S.state.faults.filter(function (f) { return f.id === s.fault; })[0] || S.state.faults[S.state.faults.length - 1] || null; }
  function live(c) { var v = S.vol; return v.index((c / v.nXl) | 0, c % v.nXl) >= 0; }
  function visible(h) { return h.visible !== false; }
  function faultsBlock() { return blocker(S.state.faults, st().reach); }
  function lineNo() { var s = st(); return s.dir === 'il' ? s.il : s.xl; }
  function lineName(dir, k) { var v = S.vol; return !v.is3d ? 'Line ' + v.name : dir === 'il' ? 'Inline ' + v.il(k) : 'Crossline ' + v.xl(k); }
  function nTraces(dir) { return dir === 'il' ? S.vol.nXl : S.vol.nIl; }
  function cellOf(dir, k, i) { return dir === 'il' ? k * S.vol.nXl + i : i * S.vol.nXl + k; }
  function abOf(dir, k, u) { return dir === 'il' ? [k, u] : [u, k]; }
  function spacing(dir) { var v = S.vol; if (v.is3d) return v.hasXY ? (dir === 'il' ? v.dXl : v.dIl) : null; return null; }
  function asideNote() { return S.aside ? 'The picks made on ' + S.aside + ' do not fit this grid. They are set aside and come back when you open that volume again.' : ''; }
  function info(msg, bad) { if (ui.info) { ui.info.textContent = msg || ''; ui.info.style.color = bad ? '#b3261e' : ''; } }

  /* ---------- data ---------- */
  function section(dir, k) {
    var key = dir + k, p = A.cache.get(key);
    if (p) { A.cache.delete(key); A.cache.set(key, p); return p; }
    var vol = S.vol; p = vol.section(dir, k).then(function (sec) { p.done = sec; return sec; }); p.catch(function () { A.cache.delete(key); });
    A.cache.set(key, p); while (A.cache.size > 14) A.cache.delete(A.cache.keys().next().value);
    return p;
  }
  function prefetch() { var s = st(), k = lineNo(), n = s.dir === 'il' ? S.vol.nIl : S.vol.nXl, dir = s.dir; setTimeout(function () { if (!S.vol || st().dir !== dir || lineNo() !== k) return; [1, -1, 2].forEach(function (d) { var j = k + d * s.step; if (j >= 0 && j < n) section(dir, j); }); }, 60); }
  function traceOf(sec, i) { return sec.data.subarray(i * sec.ns, (i + 1) * sec.ns); }
  function cubeCovers(t) { var c = S.cube; return c && t >= c.tA - 1e-6 && t <= c.tB + 1e-6; }
  function megabytes(tA, tB) { var v = S.vol; return v.nIl * v.nXl * (Math.max(0, Math.round((tB - tA) / v.dt)) + 1) / 1e6; }
  function progress(text, f, stop) {
    var p = ui.busy; if (!p) return; if (text === null) { p.hidden = true; return; }
    p.hidden = false; p.firstChild.textContent = text + (f === undefined ? '' : ' ' + Math.round(100 * f) + '%'); p.childNodes[1].value = f || 0; p.childNodes[2].hidden = !stop; p.childNodes[2].onclick = stop || null;
  }
  async function loadCube(tA, tB) {
    var vol = S.vol; if (A.busy) return null; A.busy = 'cube'; progress('Loading the cube', 0);
    try {
      var t0 = performance.now(), c = await vol.loadCube(tA, tB, function (f) { progress('Loading the cube', f); });
      if (S.vol !== vol) return null; S.cube = c; A.attr = null; A.cubeSeconds = (performance.now() - t0) / 1000; S.emit('cube');
      info('Cube loaded from ' + c.tA + ' to ' + c.tB + ' ms in ' + A.cubeSeconds.toFixed(1) + ' s (' + Math.round(c.data.length / 1e6) + ' MB).'); return c;
    } catch (e) { info(e.message, true); return null; } finally { A.busy = null; progress(null); }
  }

  /* ---------- undo ---------- */
  function remember(u) { A.undo.push(u); if (A.undo.length > 30) A.undo.shift(); if (ui.undo) ui.undo.disabled = false; }
  function rememberGrid(h) { var g = h.grid.slice(), seeds = h.seeds.slice(), kind = h.kind; remember(function () { h.grid.set(g); h.seeds = seeds; h.kind = kind; return 'horizons'; }); }
  function rememberFaults() { var j = JSON.stringify(S.state.faults); remember(function () { S.state.faults = JSON.parse(j); return 'faults'; }); }
  function undoPick() {
    if (A.busy) return;
    if (A.stick) { A.stick.pts.pop(); if (!A.stick.pts.length) A.stick = null; draw(); return; }
    var u = A.undo.pop(); if (!u) return; var what = u(); ui.undo.disabled = !A.undo.length; shared(what); api.redraw(); draw(); info('Undone.');
  }

  /* ---------- wells ---------- */
  function wellPlace(w) { // {a, b} on the grid
    var v = S.vol; if (!v.is3d) { var i = st().wellTrace[w.name]; return isFinite(i) ? { a: 0, b: i - 1 } : null; }
    var p = S.wellAt(w); return p && p[0] > -0.5 && p[1] > -0.5 && p[0] < v.nIl - 0.5 && p[1] < v.nXl - 0.5 ? { a: p[0], b: p[1] } : null;
  }
  function onSection(dir, k) {
    var out = [], v = S.vol, far = st().dist;
    api.wells().forEach(function (w) {
      var p = wellPlace(w); if (!p) return; var off = v.is3d ? Math.abs((dir === 'il' ? p.a : p.b) - k) * (dir === 'il' ? v.dIl : v.dXl) : 0;
      if (off > far) return; var td = S.td(w); out.push({ w: w, u: dir === 'il' ? p.b : p.a, off: off, td: td });
    });
    return out;
  }
  function synthOf(w) { var t = w.ext && w.ext.tie; return synthTrace(t && (t.synth || t.synthetic), S.state.file && S.state.file.polarity); }
  function topsOf(w, td) { return td ? w.zones.map(function (z) { return { name: z.name, t: td.toT(z.top) }; }) : []; }

  /* ---------- picking ---------- */
  function newHorizon(name) {
    var h = S.addHorizon(name); st().active = h.id;
    remember(function () { S.state.horizons = S.state.horizons.filter(function (x) { return x !== h; }); return 'horizons'; });
    return h;
  }
  function kindFor(h, want) { return h.kind || want || st().snap; }
  async function startFrom(name) {
    var vol = S.vol, s = st(), got = [], skipped = []; if (A.busy) return;
    for (var w of api.wells()) {
      var z = w.zones.filter(function (q) { return q.name === name; })[0]; if (!z) continue;
      var p = wellPlace(w), td = S.td(w);
      if (!p) { skipped.push(w.name + ' (not on the survey)'); continue; }
      if (!td) { skipped.push(w.name + ' (no checkshot or tie)'); continue; }
      var a = Math.round(p.a), b = Math.round(p.b), tr = await vol.trace(a, b), t = td.toT(z.top);
      got.push({ w: w, a: a, b: b, tr: tr, t: t, s: vol.sample(t) });
    }
    if (!got.length) { info('No well with ' + name + ' can be placed. ' + skipped.join(', '), true); return; }
    var win = s.pickWin / vol.dt, kind = s.snap;
    if (kind === 'ext' || kind === 'any' || kind === 'zero') { // every well must land on the same kind of event
      var votes = {}; got.forEach(function (g) { var e = snap(g.tr, g.s, win, kind); if (e) votes[e.kind] = (votes[e.kind] || 0) + 1; });
      var best = Object.keys(votes).sort(function (x, y) { return votes[y] - votes[x]; })[0]; if (best) kind = best;
    }
    var h = newHorizon(name); h.kind = kind; h.top = name;
    got.forEach(function (g) {
      var e = snap(g.tr, g.s, win, kind); if (!e) { skipped.push(g.w.name + ' (no ' + KINDNAME[kind] + ' within ' + s.pickWin + ' ms)'); return; }
      var t = vol.time(e.s); h.grid[g.a * vol.nXl + g.b] = t; h.seeds.push([g.a, g.b, t]);
    });
    shared('horizons'); api.redraw();
    if (h.seeds.length) { var q = got[0]; s.il = q.a; s.xl = q.b; if (s.dir === 't') { s.dir = 'il'; A.view = null; } }
    if (h.seeds.length && s.dir !== 't') { // bring the seeded interval into view
      var ts = h.seeds.map(function (q) { return q[2]; }), v2 = view(); v2.v0 = Math.max(vol.t0, Math.min.apply(null, ts) - 350); v2.v1 = Math.min(vol.time(vol.ns - 1), Math.max.apply(null, ts) + 350); v2.isWhole = false;
    }
    show(); info(h.seeds.length + ' seeds on the ' + KINDNAME[kind] + ' nearest ' + name + (skipped.length ? '. Left out: ' + skipped.join(', ') : '.'), !h.seeds.length);
  }
  var KINDNAME = { peak: 'peak', trough: 'trough', zup: 'zero crossing (minus to plus)', zdown: 'zero crossing (plus to minus)', ext: 'peak or trough', any: 'event', zero: 'zero crossing' };

  function clickPick(u, t, track) {
    var vol = S.vol, s = st(), dir = s.dir, k = lineNo(), sec = A.sec; if (dir === 't' || !sec || sec.dir !== dir || sec.k !== k) return;
    var i = Math.round(u); if (i < 0 || i >= sec.n) return;
    var h = active(), made = !h;
    var e = snap(traceOf(sec, i), vol.sample(t), s.pickWin / vol.dt, h ? kindFor(h) : s.snap);
    if (!e) { info('No ' + KINDNAME[h ? kindFor(h) : s.snap] + ' within ' + s.pickWin + ' ms of that click.', true); return; }
    if (made) { h = newHorizon('Horizon 1'); api.redraw(); }
    rememberGrid(h); if (!h.kind) h.kind = e.kind;
    var tm = vol.time(e.s), ab = abOf(dir, k, i); h.grid[cellOf(dir, k, i)] = tm; h.seeds.push([ab[0], ab[1], tm]);
    if (track) {
      var bl = faultsBlock();
      var r = track2d(sec.n, function (j) { return traceOf(sec, j); }, i, e.s, h.kind, limits(), bl && function (x, y, sx, sy) { var p = abOf(dir, k, x), q = abOf(dir, k, y); return bl(p[0], p[1], vol.time(sx), q[0], q[1], vol.time(sy)); });
      var n = 0; for (var j = 0; j < sec.n; j++) if (r.s[j] === r.s[j]) { h.grid[cellOf(dir, k, j)] = vol.time(r.s[j]); n++; }
      info('Tracked ' + n + ' traces. Stopped: ' + r.stops.map(function (q) { return q.why + ' at ' + (dir === 'il' ? vol.xl(q.at) : vol.il(q.at)); }).join('; ') + '.');
    } else info(h.name + ': seed at ' + tm.toFixed(1) + ' ms on a ' + KINDNAME[e.kind] + '.');
    shared('horizons'); qcSoon(); draw();
  }
  function limits() { var s = st(), dt = S.vol.dt; return { half: Math.max(2, Math.round(s.win / dt)), jump: s.jump / dt, minCorr: s.minCorr, minSeed: s.minSeed }; }

  async function track3d() {
    var vol = S.vol, s = st(), h = active(); if (A.busy) return;
    if (!h || !h.seeds.length && !coverage(h.grid).picked) { info('Put at least one seed on the horizon first.', true); return; }
    var lo = Infinity, hi = -Infinity, i; for (i = 0; i < h.grid.length; i++) { var t = h.grid[i]; if (t === t) { if (t < lo) lo = t; if (t > hi) hi = t; } }
    if (lo > hi) { info('This horizon has no picks to start from.', true); return; }
    var c = S.cube;
    if (!c || lo - s.win < c.tA || hi + s.win > c.tB) {
      var tA = Math.max(vol.t0, Math.floor((lo - 200) / vol.dt) * vol.dt), tB = Math.min(vol.time(vol.ns - 1), Math.ceil((hi + 200) / vol.dt) * vol.dt);
      if (megabytes(tA, tB) > 300 && !window.confirm('3D tracking needs the cube from ' + tA + ' to ' + tB + ' ms in memory: about ' + Math.round(megabytes(tA, tB)) + ' MB. The whole file is read once. Load it?')) return;
      c = await loadCube(tA, tB); if (!c) return;
    }
    var picks = new Float64Array(h.grid.length).fill(NaN), ns = c.ns, data = c.data, base = c.s0, t00 = performance.now();
    for (i = 0; i < picks.length; i++) if (h.grid[i] === h.grid[i]) { var p = vol.sample(h.grid[i]) - base; if (p >= 0 && p < ns) picks[i] = p; }
    var seeds = h.seeds.map(function (q) { return { cell: q[0] * vol.nXl + q[1], s: vol.sample(q[2]) - base }; });
    var bl = faultsBlock(), get = function (k) { return data.subarray(k * ns, (k + 1) * ns); };
    var tr = tracker(vol.nIl, vol.nXl, get, picks, h.kind || 'peak', limits(), seeds, bl && function (a, b, sa, a2, b2, sb) { return bl(a, b, vol.time(sa + base), a2, b2, vol.time(sb + base)); });
    rememberGrid(h); A.busy = 'track'; var stop = false, total = coverage(h.grid, live).of;
    await new Promise(function (done) {
      (function go() {
        var until = performance.now() + 35, end = false; while (!end && performance.now() < until) end = tr.step(400);
        progress('Tracking ' + h.name + ': ' + tr.added.toLocaleString('en') + ' new picks.', Math.min(1, tr.added / total), function () { stop = true; });
        if (end || stop || S.vol !== vol) done(); else setTimeout(go, 0);
      })();
    });
    A.busy = null; progress(null); if (S.vol !== vol) return;
    for (i = 0; i < picks.length; i++) if (picks[i] === picks[i] && h.grid[i] !== h.grid[i]) h.grid[i] = vol.time(picks[i] + base);
    A.trackSeconds = (performance.now() - t00) / 1000;
    shared('horizons'); api.redraw(); draw();
    info((stop ? 'Stopped. ' : '') + h.name + ': ' + tr.added.toLocaleString('en') + ' new picks in ' + A.trackSeconds.toFixed(1) + ' s, ' + Math.round(100 * coverage(h.grid, live).share) + '% of the survey. Check it on inlines and crosslines before you use it.');
  }
  function erase(a, b) {
    var h = active(); if (!h) return; var r = st().brush, v = S.vol, n = 0;
    for (var i = Math.max(0, Math.ceil(a - r)); i <= Math.min(v.nIl - 1, Math.floor(a + r)); i++) for (var j = Math.max(0, Math.ceil(b - r)); j <= Math.min(v.nXl - 1, Math.floor(b + r)); j++) if ((i - a) * (i - a) + (j - b) * (j - b) <= r * r && h.grid[i * v.nXl + j] === h.grid[i * v.nXl + j]) { h.grid[i * v.nXl + j] = NaN; n++; }
    if (n) h.seeds = h.seeds.filter(function (q) { return (q[0] - a) * (q[0] - a) + (q[1] - b) * (q[1] - b) > r * r; });
  }
  function finishStick() {
    var k = A.stick; A.stick = null; if (!k || k.pts.length < 2) { draw(); if (k) info('A stick needs at least two points.', true); return; }
    rememberFaults(); var f = activeFault(); if (!f) f = S.addFault('Fault 1'); st().fault = f.id; f.sticks.push(k.pts.slice().sort(function (p, q) { return p[2] - q[2]; }));
    shared('faults'); api.redraw(); draw(); info(f.name + ': stick ' + f.sticks.length + ' added. Draw the next one on another line.');
  }

  /* ---------- the big canvas ---------- */
  var M = { l: 56, t: 50, r: 76, b: 40 };
  function geom() {
    var cv = ui.cv, W = cv.clientWidth, H = cv.clientHeight; return { W: W, H: H, x: M.l, y: M.t, w: Math.max(10, W - M.l - M.r), h: Math.max(10, H - M.t - M.b) };
  }
  function whole() {
    var v = S.vol, s = st(), g = geom();
    if (s.dir === 't') { var dx = v.hasXY ? v.dXl : 1, dy = v.hasXY ? v.dIl : 1, ppm = Math.min(g.w / (v.nXl * dx), g.h / (v.nIl * dy)), wu = g.w / (ppm * dx), wv = g.h / (ppm * dy); return { u0: (v.nXl - 1 - wu) / 2, u1: (v.nXl - 1 + wu) / 2, v0: (v.nIl - 1 - wv) / 2, v1: (v.nIl - 1 + wv) / 2 }; }
    return { u0: -0.5, u1: nTraces(s.dir) - 0.5, v0: v.t0, v1: v.time(v.ns - 1) };
  }
  function view() {
    var s = st(), type = s.dir === 't' ? 't' : s.dir; if (!A.view || A.view.type !== type) { var old = A.view; A.view = whole(); A.view.type = type; if (old && old.type !== 't' && type !== 't') { A.view.v0 = old.v0; A.view.v1 = old.v1; } A.view.isWhole = !(old && old.type !== 't' && !old.isWhole); }
    return A.view;
  }
  function zoom(f, fx, fy, onlyTime) {
    var v = view(), lim = whole(), du = v.u1 - v.u0, dv = v.v1 - v.v0; if (fx === undefined) fx = fy = 0.5;
    var nu = onlyTime ? du : Math.min(du / f, (lim.u1 - lim.u0) * 1.02), nv = dv / f; if (v.type !== 't') nv = Math.min(nv, lim.v1 - lim.v0);
    if (nu < 6 || nv < (v.type === 't' ? 4 : 40)) return;
    var cu = v.u0 + du * fx, cv = v.v0 + dv * fy; v.u0 = cu - nu * fx; v.u1 = v.u0 + nu; v.v0 = cv - nv * fy; v.v1 = v.v0 + nv; v.isWhole = false; clampView(); draw();
  }
  function clampView() {
    var v = A.view, lim = whole();
    function fit(a, b, lo, hi) { var d = A.view[b] - A.view[a]; if (d >= hi - lo) { var c = (lo + hi) / 2; v[a] = c - d / 2; v[b] = c + d / 2; } else { if (v[a] < lo) { v[a] = lo; v[b] = lo + d; } if (v[b] > hi) { v[b] = hi; v[a] = hi - d; } } }
    fit('u0', 'u1', lim.u0, lim.u1); fit('v0', 'v1', lim.v0, lim.v1);
  }
  function X(g, u) { return g.x + (u - A.view.u0) / (A.view.u1 - A.view.u0) * g.w; }
  function Y(g, t) { return g.y + (t - A.view.v0) / (A.view.v1 - A.view.v0) * g.h; }
  function U(g, x) { return A.view.u0 + (x - g.x) / g.w * (A.view.u1 - A.view.u0); }
  function V(g, y) { return A.view.v0 + (y - g.y) / g.h * (A.view.v1 - A.view.v0); }
  function nice(span, target) { var r = span / target, p = Math.pow(10, Math.floor(Math.log10(r))), m = r / p; return (m > 5 ? 10 : m > 2 ? 5 : m > 1 ? 2 : 1) * p; }

  /* Time shift per trace (ms) when flattened on a horizon, or null. */
  function shifts(dir, k) {
    var s = st(), h = S.state.horizons.filter(function (x) { return x.id === s.flat; })[0]; if (!h) return null;
    var n = nTraces(dir), t = new Float64Array(n), got = [], i; for (i = 0; i < n; i++) { t[i] = h.grid[cellOf(dir, k, i)]; if (t[i] === t[i]) got.push(t[i]); }
    got.sort(function (a, b) { return a - b; });
    var all = []; for (i = 0; i < h.grid.length; i += 7) if (h.grid[i] === h.grid[i]) all.push(h.grid[i]); if (!all.length) all = got; if (!all.length) return null; all.sort(function (a, b) { return a - b; });
    var last = -1; // holes between picks take a straight line, so the section does not break into stripes
    for (i = 0; i < n; i++) if (t[i] === t[i]) { if (last >= 0) for (var j = last + 1; j < i; j++) t[j] = t[last] + (t[i] - t[last]) * (j - last) / (i - last); last = i; }
    var datum = all[all.length >> 1]; for (i = 0; i < n; i++) t[i] -= datum; return { d: t, datum: datum, name: h.name };
  }
  function image(g2, g, pixel) { // pixel(ix, iy) gives a packed colour; drawn at screen resolution
    var r = Math.min(2, window.devicePixelRatio || 1), w = Math.max(1, Math.round(g.w * r)), h = Math.max(1, Math.round(g.h * r));
    var off = A.off || (A.off = document.createElement('canvas')); if (off.width !== w || off.height !== h) { off.width = w; off.height = h; A.img = null; }
    var o = off.getContext('2d'); if (!A.img) A.img = o.createImageData(w, h); pixel(new Uint32Array(A.img.data.buffer), w, h); o.putImageData(A.img, 0, 0); g2.drawImage(off, g.x, g.y, g.w, g.h);
  }
  var NONE = 0xfff0ebe8 >>> 0;

  function frame(c, g) { c.beginPath(); c.rect(g.x, g.y, g.w, g.h); c.clip(); }
  function paintSection(c, g, sec) {
    c.save(); frame(c, g);
    var vol = S.vol, s = st(), v = view(), L = lut(s.cmap), sh = A.shift = shifts(s.dir, sec.k), ns = sec.ns, scale = 127.5 * s.gain / A.clip, data = sec.data, n = sec.n;
    var ppt = g.w / (v.u1 - v.u0), wig = s.wiggle && ppt >= 7;
    image(c, g, function (out, w, h) {
      var rows = new Float64Array(h); for (var y = 0; y < h; y++) rows[y] = (v.v0 + (y + 0.5) / h * (v.v1 - v.v0) - vol.t0) / vol.dt;
      for (var x = 0; x < w; x++) {
        var u = v.u0 + (x + 0.5) / w * (v.u1 - v.u0), i = Math.round(u), y2;
        var d = i >= 0 && i < n ? (sh ? sh.d[i] / vol.dt : 0) : NaN;
        if (d !== d) { for (y2 = 0; y2 < h; y2++) out[y2 * w + x] = NONE; continue; }
        var at = i * ns;
        for (y2 = 0; y2 < h; y2++) {
          var p = rows[y2] + d, k = Math.floor(p), col = NONE;
          if (k >= 0 && k < ns - 1) { var a = data[at + k], val = a + (data[at + k + 1] - a) * (p - k); if (val === val) { var q = (val * scale + 127.5) | 0; col = L[q < 0 ? 0 : q > 255 ? 255 : q]; } }
          out[y2 * w + x] = col;
        }
      }
    });
    if (wig) {
      var i0 = Math.max(0, Math.floor(v.u0)), i1 = Math.min(n - 1, Math.ceil(v.u1)), amp = ppt * 0.9 * s.gain / A.clip;
      c.lineWidth = 0.8; c.strokeStyle = '#111';
      for (var i = i0; i <= i1; i++) {
        var d = sh ? sh.d[i] : 0; if (d !== d) continue; var k0 = Math.max(0, Math.floor(vol.sample(v.v0 + d)) - 1), k1 = Math.min(ns - 1, Math.ceil(vol.sample(v.v1 + d)) + 1), x0 = X(g, i), pts = [];
        for (var k = k0; k <= k1; k++) { var val = data[i * ns + k]; if (val !== val) val = 0; pts.push([x0 + Math.max(-ppt, Math.min(ppt, val * amp)), Y(g, vol.time(k) - d)]); }
        if (!pts.length) continue;
        c.beginPath(); c.moveTo(x0, pts[0][1]); pts.forEach(function (p) { c.lineTo(Math.max(x0, p[0]), p[1]); }); c.lineTo(x0, pts[pts.length - 1][1]); c.fillStyle = 'rgba(0,0,0,.45)'; c.fill();
        c.beginPath(); pts.forEach(function (p, j) { j ? c.lineTo(p[0], p[1]) : c.moveTo(p[0], p[1]); }); c.stroke();
      }
    }
    // horizons
    S.state.horizons.forEach(function (h) {
      if (!visible(h)) return; var i0 = Math.max(0, Math.floor(v.u0)), i1 = Math.min(n - 1, Math.ceil(v.u1));
      [['#fff', h === active() ? 4.5 : 3.5], [h.color, h === active() ? 2.5 : 1.6]].forEach(function (pass) {
        c.strokeStyle = pass[0]; c.lineWidth = pass[1]; c.beginPath(); var pen = false;
        for (var i = i0; i <= i1; i++) { var t = h.grid[cellOf(s.dir, sec.k, i)] - (sh ? sh.d[i] : 0); if (t !== t) { pen = false; continue; } var x = X(g, i), y = Y(g, t); if (pen) c.lineTo(x, y); else { c.moveTo(x - Math.min(2, ppt / 2), y); c.lineTo(x + Math.min(2, ppt / 2), y); c.moveTo(x, y); } pen = true; }
        c.stroke();
      });
      h.seeds.forEach(function (q) { if (Math.abs(q[s.dir === 'il' ? 0 : 1] - sec.k) > 0.5) return; var i = q[s.dir === 'il' ? 1 : 0], t = q[2] - (sh ? sh.d[i] : 0); if (t !== t) return; c.fillStyle = h.color; c.strokeStyle = '#fff'; c.lineWidth = 1.5; c.beginPath(); c.arc(X(g, i), Y(g, t), 4, 0, 7); c.fill(); c.stroke(); });
    });
    paintFaults(c, g, sec);
    c.restore();
    paintWellsOn(c, g, sec);
  }
  function paintFaults(c, g, sec) {
    var s = st(), axis = s.dir === 'il' ? 0 : 1, other = 1 - axis, sh = A.shift, near = 10;
    function Yf(p) { return Y(g, p[2] - (sh ? sh.d[Math.max(0, Math.min(sec.n - 1, Math.round(p[other])))] || 0 : 0)); }
    function poly(pts, col, width, alpha, dash) { c.globalAlpha = alpha; c.setLineDash(dash || []); [['#fff', width + 2], [col, width]].forEach(function (q) { c.strokeStyle = q[0]; c.lineWidth = q[1]; c.beginPath(); pts.forEach(function (p, j) { j ? c.lineTo(X(g, p[other]), Yf(p)) : c.moveTo(X(g, p[other]), Yf(p)); }); c.stroke(); }); c.setLineDash([]); c.globalAlpha = 1; }
    S.state.faults.forEach(function (f) {
      var on = false;
      f.sticks.forEach(function (stick) {
        var off = Math.max.apply(null, stick.map(function (p) { return Math.abs(p[axis] - sec.k); }));
        if (off < 0.5) { poly(stick, f.color, 2.2, 1); on = true; label(stick[0]); } else if (off <= near) poly(stick, f.color, 1.4, 0.45 * (1 - off / (near + 1)) + 0.1);
      });
      if (!on) { var segs = cut(mesh(f, s.reach), axis, sec.k); c.strokeStyle = f.color; c.lineWidth = 2; c.setLineDash([5, 3]); c.beginPath(); segs.forEach(function (q) { c.moveTo(X(g, q[0][other]), Yf(q[0])); c.lineTo(X(g, q[1][other]), Yf(q[1])); }); c.stroke(); c.setLineDash([]); if (segs.length) label(segs[0][0]); }
      function label(p) { c.font = '600 13px ' + FONT; c.textAlign = 'center'; c.textBaseline = 'bottom'; halo(c, f.name, X(g, p[other]), Yf(p) - 4, f.color); }
    });
    if (A.stick && A.stick.dir === s.dir && A.stick.k === sec.k) { var pts = A.stick.pts.slice(); poly(pts, '#e600a9', 2, 1, [6, 3]); pts.forEach(function (p) { c.fillStyle = '#e600a9'; c.fillRect(X(g, p[other]) - 3, Yf(p) - 3, 6, 6); }); }
  }
  function halo(c, text, x, y, col) { c.lineJoin = 'round'; c.strokeStyle = 'rgba(255,255,255,.92)'; c.lineWidth = 3.5; c.strokeText(text, x, y); c.fillStyle = col || '#17202e'; c.fillText(text, x, y); }
  function paintWellsOn(c, g, sec) {
    var s = st(), vol = S.vol, sh = A.shift, labelY = [];
    onSection(s.dir, sec.k).forEach(function (q, wi) {
      var x = X(g, q.u); if (x < g.x - 30 || x > g.x + g.w + 30) return;
      var ti = Math.max(0, Math.min(sec.n - 1, Math.round(q.u))), d = sh ? sh.d[ti] || 0 : 0, w = q.w;
      c.font = '600 14px ' + FONT; c.textAlign = 'center'; c.textBaseline = 'bottom';
      halo(c, w.name + (vol.is3d ? ', ' + q.off.toFixed(0) + ' m off' : ''), Math.max(g.x + 30, Math.min(g.x + g.w - 30, x)), g.y - 17 - (wi % 2) * 13);
      c.save(); frame(c, g); wellBody(c, g, q, x, d, labelY); c.restore();
    });
    c.save(); frame(c, g); c.font = '12px ' + FONT; c.textAlign = 'right'; c.textBaseline = 'middle'; labelY.forEach(function (p) { halo(c, p[2], p[0] - 17, p[1]); }); c.restore(); // names last, so no well track crosses them
  }
  function wellBody(c, g, q, x, d, labelY) {
      var w = q.w, vol = S.vol;
      if (!q.td) { c.textBaseline = 'top'; halo(c, 'no checkshot or tie', x, g.y + 4, '#b3261e'); return; }
      var a = w.depth[0], b = w.depth[w.depth.length - 1], y0 = Y(g, q.td.toT(a) - d), y1 = Y(g, q.td.toT(b) - d);
      c.strokeStyle = '#17202e'; c.lineWidth = 1.2; c.beginPath(); c.moveTo(x, Math.max(g.y, Y(g, vol.t0))); c.lineTo(x, Math.min(g.y + g.h, y1)); c.stroke();
      var syn = synthOf(w), pts = [], j;
      if (syn) { var mx = 0; syn.v.forEach(function (v) { if (Math.abs(v) > mx) mx = Math.abs(v); }); for (j = 0; j < syn.v.length; j++) pts.push(syn.v[j] === syn.v[j] ? [x + 26 * syn.v[j] / (mx || 1), Y(g, syn.t[j] - d)] : null); }
      else {
        var gr = api.get(w, '@GR'); if (gr) { var step = Math.max(1, Math.floor(w.depth.length / Math.max(200, Math.abs(y1 - y0)))); for (j = 0; j < w.depth.length; j += step) pts.push(gr[j] === gr[j] ? [x + 4 + Math.max(0, Math.min(1, gr[j] / 150)) * 38, Y(g, q.td.toT(w.depth[j]) - d)] : null); }
      }
      [['rgba(255,255,255,.9)', 3], [syn ? '#000' : '#006b00', 1.1]].forEach(function (p) { c.strokeStyle = p[0]; c.lineWidth = p[1]; c.beginPath(); var pen = false; pts.forEach(function (pt) { if (!pt) { pen = false; return; } pen ? c.lineTo(pt[0], pt[1]) : c.moveTo(pt[0], pt[1]); pen = true; }); c.stroke(); });
      c.font = '11px ' + FONT; c.textAlign = 'center'; c.textBaseline = 'top'; if (pts.length) halo(c, syn ? 'synthetic' : 'GR 0-150', x + 20, Math.max(g.y + 2, Math.min(g.y + g.h - 14, y0 - 14)));
      c.textAlign = 'right'; c.textBaseline = 'middle'; c.font = '12px ' + FONT;
      topsOf(w, q.td).forEach(function (z) { var y = Y(g, z.t - d); if (y < g.y || y > g.y + g.h) return; c.strokeStyle = '#fff'; c.lineWidth = 4; c.beginPath(); c.moveTo(x - 14, y); c.lineTo(x + 14, y); c.stroke(); c.strokeStyle = '#17202e'; c.lineWidth = 2; c.stroke(); var ly = y; while (labelY.some(function (p) { return Math.abs(p[0] - x) < 60 && Math.abs(p[1] - ly) < 11; })) ly += 11; labelY.push([x, ly, z.name]); });
  }

  /* values of the slice on screen: {v: Float32Array(nIl * nXl), lo, hi, unit, table, title} or null while computing */
  function sliceData() {
    var vol = S.vol, s = st(), cube = S.cube, n = vol.nIl * vol.nXl; if (!cubeCovers(s.t)) return null;
    var k = Math.max(0, Math.min(cube.ns - 1, Math.round(vol.sample(s.t)) - cube.s0)), half = Math.max(1, Math.round(s.win / vol.dt / 2));
    var hz = s.show === 'rms' && S.state.horizons.filter(function (h) { return h.id === s.rmsAt; })[0];
    var key = [s.show, hz ? hz.id + ':' + coverage(hz.grid).picked : k, half].join();
    if (A.attr && A.attr.key === key && A.attr.cube === cube) return A.attr.done ? A.attr : null;
    var a = A.attr = { key: key, cube: cube, v: new Float32Array(n), done: false, unit: 'amplitude', k: k };
    if (s.show === 'amp') { var sc = cube.clip / 127; for (var i = 0; i < n; i++) { var x = cube.data[i * cube.ns + k]; a.v[i] = x === 0 && !live(i) ? NaN : x * sc; } a.done = true; return a; }
    var row = 0, chunk = function () {
      if (A.attr !== a) return; var until = performance.now() + 35;
      while (row < vol.nIl && performance.now() < until) {
        var to = Math.min(vol.nIl, row + 4);
        if (s.show === 'var') variance(cube.data, vol.nIl, vol.nXl, cube.ns, k, half, row, to, a.v);
        else rms(cube.data, cube.ns, hz ? function (c) { return vol.sample(hz.grid[c]) - cube.s0; } : function () { return k; }, half, cube.clip / 127, row * vol.nXl, to * vol.nXl, a.v);
        row = to;
      }
      if (row < vol.nIl) { progress('Computing', row / vol.nIl); setTimeout(chunk, 0); } else { a.done = true; progress(null); draw(); }
    };
    setTimeout(chunk, 0); return null;
  }
  function paintSlice(c, g) {
    var vol = S.vol, s = st(), v = view(), d = sliceData(), nXl = vol.nXl, nIl = vol.nIl;
    if (!d) return false;
    var L = s.show === 'var' ? greys() : s.show === 'rms' ? heat() : lut(s.cmap), lo, hi;
    if (s.show === 'var') { lo = 0; hi = 0.6 / s.gain; } else if (s.show === 'rms') { lo = 0; hi = A.clip / s.gain; } else { hi = A.clip / s.gain; lo = -hi; }
    A.bar = { lo: lo, hi: hi, table: L, title: s.show === 'var' ? 'Variance' : s.show === 'rms' ? 'RMS amp.' : 'Amplitude' };
    image(c, g, function (out, w, h) {
      for (var y = 0; y < h; y++) {
        var a = Math.round(v.v0 + (y + 0.5) / h * (v.v1 - v.v0));
        for (var x = 0; x < w; x++) {
          var b = Math.round(v.u0 + (x + 0.5) / w * (v.u1 - v.u0)), col = NONE;
          if (a >= 0 && a < nIl && b >= 0 && b < nXl) { var val = d.v[a * nXl + b]; if (val === val) { var q = ((val - lo) / (hi - lo) * 255) | 0; col = L[q < 0 ? 0 : q > 255 ? 255 : q]; } }
          out[y * w + x] = col;
        }
      }
    });
    var pu = g.w / (v.u1 - v.u0), pv = g.h / (v.v1 - v.v0);
    // horizons as contours: where the surface passes through this time
    S.state.horizons.forEach(function (h) {
      if (!visible(h)) return; var gd = h.grid; c.strokeStyle = h.color; c.lineWidth = h === active() ? 2.2 : 1.3; c.beginPath();
      var a0 = Math.max(0, Math.floor(v.v0)), a1 = Math.min(nIl - 1, Math.ceil(v.v1)), b0 = Math.max(0, Math.floor(v.u0)), b1 = Math.min(nXl - 1, Math.ceil(v.u1));
      for (var a = a0; a <= a1; a++) for (var b = b0; b <= b1; b++) {
        var t = gd[a * nXl + b] - s.t; if (t !== t) continue;
        if (b + 1 < nXl) { var r = gd[a * nXl + b + 1] - s.t; if (t < 0 ? r >= 0 : r < 0) { var x = X(g, b + 0.5); c.moveTo(x, Y(g, a - 0.5)); c.lineTo(x, Y(g, a + 0.5)); } }
        if (a + 1 < nIl) { var dn = gd[(a + 1) * nXl + b] - s.t; if (t < 0 ? dn >= 0 : dn < 0) { var y = Y(g, a + 0.5); c.moveTo(X(g, b - 0.5), y); c.lineTo(X(g, b + 0.5), y); } }
      }
      c.stroke();
    });
    S.state.faults.forEach(function (f) { var segs = cut(mesh(f, s.reach), 2, s.t); c.strokeStyle = f.color; c.lineWidth = 2.4; c.beginPath(); segs.forEach(function (q) { c.moveTo(X(g, q[0][1]), Y(g, q[0][0])); c.lineTo(X(g, q[1][1]), Y(g, q[1][0])); }); c.stroke(); if (segs.length) { c.font = '600 13px ' + FONT; c.textAlign = 'center'; halo(c, f.name, X(g, segs[0][0][1]), Y(g, segs[0][0][0]) - 6, f.color); } });
    api.wells().forEach(function (w) { var p = wellPlace(w); if (!p) return; var x = X(g, p.b), y = Y(g, p.a); if (x < g.x || x > g.x + g.w || y < g.y || y > g.y + g.h) return; c.fillStyle = '#17202e'; c.strokeStyle = '#fff'; c.lineWidth = 2; c.beginPath(); c.arc(x, y, 4.5, 0, 7); c.fill(); c.stroke(); c.font = '600 13px ' + FONT; c.textAlign = 'left'; c.textBaseline = 'middle'; halo(c, w.name, x + 8, y); });
    return pu && pv;
  }

  /* A 3D file with its line numbers in unusual bytes opens as one long line. Here the student can say where they are. */
  function bytesPart() {
    var el = api.el, v = { il: 189, xl: 193, x: 181, y: 185 }, out = el('p', { class: 'plotnote', text: 'Bytes are counted from 1, in the trace header. The text header of the file or the processing report names them.' });
    function f(k, t) { return api.field(t, 'first byte', api.numIn(v[k], 4, function (q) { v[k] = q; }, function () { })); }
    var d = el('details', { class: 'more' }, [el('summary', { text: 'Is this a 3D volume?' }), f('il', 'Inline'), f('xl', 'Crossline'), f('x', 'X'), f('y', 'Y'), el('div', { class: 'row' }, [api.button('Read as 3D', async function () {
      if (['il', 'xl', 'x', 'y'].some(function (k) { return !(v[k] >= 1 && v[k] <= 237); })) { out.textContent = 'A byte position is a number from 1 to 237.'; return; }
      try { var g = await window.OHSegy.open(S.vol.file, function (q) { out.textContent = 'Reading ' + Math.round(100 * q) + '%'; }, v); if (!g.is3d) { out.textContent = 'Those bytes do not hold a regular grid of line numbers. Try others.'; return; } S.use(g); api.say(g.nIl + ' inlines by ' + g.nXl + ' crosslines.'); api.redraw(); } catch (e) { out.textContent = e.message; }
    }, 'b main')]), out]);
    return d;
  }

  function velocity(t) { // average velocity down to time t from a well, for the vertical exaggeration only
    var ws = api.wells(); for (var i = 0; i < ws.length; i++) { var td = S.td(ws[i]); if (!td || ws[i].kb === null || !(t > 0)) continue; var md = td.toMd(t) * (ws[i].unit === 'ft' ? 0.3048 : 1), kb = ws[i].kb, z = md - kb + S.datum(); if (z > 0) { var v = 2000 * z / t; if (v > 1200 && v < 7000) return { v: v, from: ws[i].name }; } }
    return { v: 2500, from: null };
  }
  function exaggeration() {
    var s = st(), v = view(), g = geom(), sp = spacing(s.dir); if (!sp) return '';
    var vel = velocity((v.v0 + v.v1) / 2), across = g.w / (v.u1 - v.u0) / sp, down = g.h / ((v.v1 - v.v0) / 2000 * vel.v);
    return 'Vertical exaggeration about ' + (down / across).toFixed(1) + 'x (' + Math.round(vel.v) + ' m/s ' + (vel.from ? 'average from ' + vel.from : 'assumed') + ')';
  }
  function paintAxes(c, g) {
    var s = st(), v = view(), vol = S.vol, slice = s.dir === 't', i, x, y, step;
    c.fillStyle = '#17202e'; c.strokeStyle = '#5a6577'; c.lineWidth = 1; c.strokeRect(g.x - 0.5, g.y - 0.5, g.w + 1, g.h + 1); c.font = '12px ' + FONT;
    // left axis
    c.textAlign = 'right'; c.textBaseline = 'middle';
    if (slice) { step = Math.max(1, nice(v.v1 - v.v0, 10)); for (i = Math.ceil(Math.max(0, v.v0) / step) * step; i <= Math.min(vol.nIl - 1, v.v1); i += step) { y = Y(g, i); c.fillText(vol.il(i), g.x - 7, y); c.fillRect(g.x - 4, y, 4, 1); } }
    else { step = nice(v.v1 - v.v0, g.h / 50); for (i = Math.ceil(v.v0 / step) * step; i <= v.v1; i += step) { y = Y(g, i); c.fillText(Math.round(i * 10) / 10, g.x - 7, y); c.fillRect(g.x - 4, y, 4, 1); } }
    c.save(); c.translate(13, g.y + g.h / 2); c.rotate(-Math.PI / 2); c.textAlign = 'center'; c.fillText(slice ? 'Inline' : A.shift ? 'Time (ms), flattened on ' + A.shift.name : 'Two-way time (ms)', 0, 0); c.restore();
    // top axis
    c.textAlign = 'center'; c.textBaseline = 'bottom'; var num = slice || s.dir === 'il' ? vol.xl : vol.il, max = (slice || s.dir === 'il' ? vol.nXl : vol.nIl) - 1; step = Math.max(1, nice(v.u1 - v.u0, g.w / 90));
    for (i = Math.ceil(Math.max(0, v.u0) / step) * step; i <= Math.min(max, v.u1); i += step) { x = X(g, i); c.fillText(num(i), x, g.y - 4); c.fillRect(x, g.y - 3, 1, 3); }
    c.textAlign = 'left'; c.textBaseline = 'top'; c.fillText(!vol.is3d ? 'Trace' : slice || s.dir === 'il' ? 'Crossline' : 'Inline', 6, 4);
    // scale bar
    var sp = slice ? (vol.hasXY ? vol.dXl : null) : spacing(s.dir), barEnd = 0;
    if (sp) { var ppm = g.w / (v.u1 - v.u0) / sp, len = nice(160 / ppm, 1); if (len * ppm > 220) len /= 2; var by = g.y + g.h + 14; c.fillRect(g.x, by, len * ppm, 3); c.fillRect(g.x, by - 4, 1, 11); c.fillRect(g.x + len * ppm, by - 4, 1, 11); c.textBaseline = 'middle'; c.fillText(len >= 1000 ? len / 1000 + ' km' : len + ' m', g.x + len * ppm + 8, by + 1); barEnd = g.x + len * ppm + 70; }
    c.textAlign = 'right'; c.textBaseline = 'middle'; var pol = S.state.file.polarity === -1 ? 'a rise in impedance is a trough (negative)' : 'a rise in impedance is a peak (positive)';
    var foot = slice ? 'Polarity: ' + pol : exaggeration() + (vol.is3d ? '' : 'Positions unknown: no distance scale') + '.  Polarity: ' + pol; // on a narrow window it goes under the scale bar, not over it
    c.fillText(foot, g.x + g.w, g.y + g.h + (g.x + g.w - c.measureText(foot).width < barEnd ? 32 : 15));
    // colour bar
    var bar = slice ? A.bar : { lo: -A.clip / s.gain, hi: A.clip / s.gain, table: lut(s.cmap), title: 'Amplitude' }; if (!bar) return;
    var bx = g.x + g.w + 14, bh = Math.min(240, g.h - 24), by0 = g.y + 16;
    for (i = 0; i < bh; i++) { var col = bar.table[Math.round((1 - i / (bh - 1)) * 255)]; c.fillStyle = 'rgb(' + (col & 255) + ',' + (col >> 8 & 255) + ',' + (col >> 16 & 255) + ')'; c.fillRect(bx, by0 + i, 13, 1.5); }
    c.strokeRect(bx - 0.5, by0 - 0.5, 14, bh + 1); c.fillStyle = '#17202e'; c.textAlign = 'left'; var f = function (n) { return Math.abs(n) >= 1e5 ? n.toExponential(1) : Math.abs(n) >= 1000 ? Math.round(n).toLocaleString('en-US') : Math.abs(n) >= 10 ? n.toFixed(0) : +n.toPrecision(2) + ''; };
    c.fillText(f(bar.hi), bx + 17, by0 + 5); c.fillText(f((bar.lo + bar.hi) / 2), bx + 17, by0 + bh / 2); c.fillText(f(bar.lo), bx + 17, by0 + bh - 5); c.fillText(bar.title, bx - 2, by0 - 9);
  }

  function sizeCanvas() {
    var cv = ui.cv, r = Math.min(2, window.devicePixelRatio || 1), W = cv.clientWidth, H = cv.clientHeight;
    if (cv.width !== Math.round(W * r) || cv.height !== Math.round(H * r)) { cv.width = Math.round(W * r); cv.height = Math.round(H * r); }
    var c = cv.getContext('2d'); c.setTransform(r, 0, 0, r, 0, 0); return c;
  }
  var pending = false; function draw() { if (pending) return; pending = true; requestAnimationFrame(function () { pending = false; paint(); }); }
  function paint() {
    if (!A.showing || !S.vol || !ui.cv.clientWidth) return;
    var vol = S.vol, s = st(), c = sizeCanvas(), g = geom(), v = view();
    if (v.isWhole) { var w = whole(); v.u0 = w.u0; v.u1 = w.u1; v.v0 = w.v0; v.v1 = w.v1; }
    var slice = s.dir === 't', sec = null;
    if (!slice) {
      var p = section(s.dir, lineNo()); sec = p.done;
      if (!sec) { var want = s.dir + lineNo(); info('Reading ' + lineName(s.dir, lineNo()) + '...'); p.then(function () { if (st().dir + lineNo() === want) { info(asideNote()); draw(); } }, function (e) { info(e.message, true); }); return; }
      A.sec = sec;
    }
    c.fillStyle = '#fff'; c.fillRect(0, 0, g.W, g.H);
    ui.ask.hidden = !(slice && !cubeCovers(s.t)); if (!ui.ask.hidden) { syncBar(); paintMap(); if (!ui.ask.contains(document.activeElement)) askCube(); return; }
    var ok = true;
    if (slice) { c.save(); frame(c, g); ok = paintSlice(c, g) !== false; c.restore(); }
    else paintSection(c, g, sec);
    if (ok) paintAxes(c, g);
    if (A.hover && A.tool === 'erase') { c.strokeStyle = '#e600a9'; c.lineWidth = 1.5; c.beginPath(); c.ellipse(A.hover[0], A.hover[1], Math.max(3, s.brush * g.w / (v.u1 - v.u0)), slice ? Math.max(3, s.brush * g.h / (v.v1 - v.v0)) : 10, 0, 0, 7); c.stroke(); }
    syncBar(); paintMap(); if (!slice) prefetch();
  }
  function askCube() {
    var vol = S.vol, s = st(), box = ui.ask, end = vol.time(vol.ns - 1);
    if (s.cubeFrom === null || s.t < s.cubeFrom || s.t > s.cubeTo) { s.cubeFrom = Math.max(vol.t0, Math.round((s.t - 200) / vol.dt) * vol.dt); s.cubeTo = Math.min(end, Math.round((s.t + 200) / vol.dt) * vol.dt); }
    var size = el('p', {}), say = function () { size.textContent = 'This window needs ' + Math.round(megabytes(s.cubeFrom, s.cubeTo)) + ' MB of memory. The whole file (' + Math.round(vol.size / 1e6) + ' MB) is read once.'; };
    box.textContent = ''; say();
    box.append(el('h3', { text: 'Time slices need part of the cube in memory' }), el('p', { class: 'lead', text: 'Choose the time window you want to slice through.' }),
      api.field('From', 'ms', api.numIn(s.cubeFrom, vol.dt, function (x) { s.cubeFrom = Math.max(vol.t0, x); say(); }, function () { })),
      api.field('To', 'ms', api.numIn(s.cubeTo, vol.dt, function (x) { s.cubeTo = Math.min(end, x); say(); }, function () { })), size,
      el('div', { class: 'row' }, api.button('Load the cube', function () { loadCube(s.cubeFrom, s.cubeTo).then(function (c) { if (c) { s.t = Math.max(c.tA, Math.min(c.tB, s.t)); draw(); } }); }, 'b main')));
  }

  /* ---------- base map ---------- */
  function paintMap() {
    var cv = ui.map; if (!cv || !S.vol || !cv.clientWidth) return; var vol = S.vol, s = st(), r = window.devicePixelRatio || 1, W = cv.clientWidth, H = cv.clientHeight; cv.width = W * r; cv.height = H * r; var c = cv.getContext('2d'); c.scale(r, r);
    var corners = [[0, 0], [0, vol.nXl - 1], [vol.nIl - 1, vol.nXl - 1], [vol.nIl - 1, 0]].map(function (p) { return vol.xy(p[0], p[1]); }), xs = corners.map(function (p) { return p[0]; }), ys = corners.map(function (p) { return p[1]; });
    var x0 = Math.min.apply(null, xs), x1 = Math.max.apply(null, xs), y0 = Math.min.apply(null, ys), y1 = Math.max.apply(null, ys), pad = 14, f = Math.min((W - 2 * pad) / (x1 - x0 || 1), (H - 2 * pad) / (y1 - y0 || 1)), ox = (W - (x1 - x0) * f) / 2, oy = (H - (y1 - y0) * f) / 2;
    function P(a, b) { var p = vol.xy(a, b); return [ox + (p[0] - x0) * f, H - oy - (p[1] - y0) * f]; }
    A.mapAt = function (px, py) { var x = x0 + (px - ox) / f, y = y0 + (H - oy - py) / f; return vol.hasXY ? vol.at(x, y) : [y, x]; };
    c.fillStyle = '#f3f5f9'; c.fillRect(0, 0, W, H);
    c.beginPath(); corners.forEach(function (p, i) { var x = ox + (p[0] - x0) * f, y = H - oy - (p[1] - y0) * f; i ? c.lineTo(x, y) : c.moveTo(x, y); }); c.closePath(); c.fillStyle = '#fff'; c.fill(); c.strokeStyle = '#5a6577'; c.stroke();
    var h = active();
    if (h && visible(h)) { // coverage of the active horizon, coloured by time
      var key = h.id + coverage(h.grid).picked;
      if (A.cov === undefined || A.cov.key !== key) {
        var im = document.createElement('canvas'); im.width = vol.nXl; im.height = vol.nIl; var o = im.getContext('2d'), d = o.createImageData(vol.nXl, vol.nIl), lo = Infinity, hi = -Infinity, i;
        for (i = 0; i < h.grid.length; i++) { var t = h.grid[i]; if (t < lo) lo = t; if (t > hi) hi = t; }
        for (i = 0; i < h.grid.length; i++) { t = h.grid[i]; if (t !== t) continue; var u = (t - lo) / ((hi - lo) || 1); d.data[i * 4] = 40 + 200 * u; d.data[i * 4 + 1] = 170 - 60 * u; d.data[i * 4 + 2] = 220 - 190 * u; d.data[i * 4 + 3] = 255; }
        o.putImageData(d, 0, 0); A.cov = { key: key, im: im, lo: lo, hi: hi };
      }
      var p0 = P(0, 0), pb = P(0, 1), pa = P(1, 0); if (vol.nIl < 2) pa = [p0[0], p0[1] + 2];
      c.save(); c.transform(pb[0] - p0[0], pb[1] - p0[1], pa[0] - p0[0], pa[1] - p0[1], p0[0], p0[1]); c.imageSmoothingEnabled = false; c.drawImage(A.cov.im, -0.5, -0.5); c.restore();
    }
    S.state.faults.forEach(function (fl) { c.strokeStyle = fl.color; c.lineWidth = 1.5; c.beginPath(); fl.sticks.forEach(function (stick) { stick.forEach(function (p, i) { var q = P(p[0], p[1]); i ? c.lineTo(q[0], q[1]) : c.moveTo(q[0], q[1]); }); }); c.stroke(); });
    if (s.dir !== 't') { var a = s.dir === 'il' ? P(s.il, 0) : P(0, s.xl), b = s.dir === 'il' ? P(s.il, vol.nXl - 1) : P(vol.nIl - 1, s.xl); c.strokeStyle = '#e600a9'; c.lineWidth = 2; c.beginPath(); c.moveTo(a[0], a[1]); c.lineTo(b[0], b[1]); c.stroke(); }
    else { var v = view(); c.strokeStyle = '#e600a9'; c.beginPath(); [[v.v0, v.u0], [v.v0, v.u1], [v.v1, v.u1], [v.v1, v.u0]].forEach(function (q, i) { var p = P(Math.max(0, Math.min(vol.nIl - 1, q[0])), Math.max(0, Math.min(vol.nXl - 1, q[1]))); i ? c.lineTo(p[0], p[1]) : c.moveTo(p[0], p[1]); }); c.closePath(); c.stroke(); }
    c.font = '12px ' + FONT; c.textBaseline = 'middle';
    var used = []; api.wells().forEach(function (w) { var p = wellPlace(w); if (!p) return; var q = P(p.a, p.b); c.fillStyle = '#17202e'; c.beginPath(); c.arc(q[0], q[1], 3.5, 0, 7); c.fill(); var left = q[0] > W - 90, x = q[0] + (left ? -6 : 6), x0 = left ? x - c.measureText(w.name).width : x, x1 = x0 + c.measureText(w.name).width, y = q[1]; for (var i = 0; i < used.length; i++) if (x0 < used[i][1] && x1 > used[i][0] && Math.abs(y - used[i][2]) < 13) { y = used[i][2] + 13; i = -1; } used.push([x0, x1, y]); c.textAlign = 'left'; halo(c, w.name, x0, y); });
    if (vol.hasXY) { c.textAlign = 'left'; halo(c, 'N up', 5, 10, '#5a6577'); }
    if (ui.mapnote) ui.mapnote.textContent = h && A.cov ? 'Colour: time of ' + h.name + ', ' + (isFinite(A.cov.lo) ? A.cov.lo.toFixed(0) + ' ms (blue) to ' + A.cov.hi.toFixed(0) + ' ms (orange).' : 'no picks yet.') : 'Click or drag to move the line.';
  }

  /* ---------- toolbar ---------- */
  function setDir(d) { var s = st(); if (!S.vol.is3d && d !== 'il') return; if (d === 't' && s.dir !== 't') { // start at the picks of the active horizon, else at the middle of what was on screen
      var h = active(), ts = []; if (h) for (var i = 0; i < h.grid.length; i += 13) if (h.grid[i] === h.grid[i]) ts.push(h.grid[i]); ts.sort(function (a, b) { return a - b; });
      var t = ts.length ? ts[ts.length >> 1] : A.view ? (A.view.v0 + A.view.v1) / 2 : s.t; s.t = S.vol.time(Math.round(S.vol.sample(t)));
    }
    leaveStick(); s.dir = d; keep(); draw(); }
  function leaveStick() { if (!A.stick) return; if (A.stick.pts.length > 1) finishStick(); else A.stick = null; } // two points or more are kept as a stick
  function goLine(k) {
    leaveStick();
    var s = st(), vol = S.vol; if (s.dir === 't') s.t = Math.max(vol.t0, Math.min(vol.time(vol.ns - 1), vol.time(Math.round(vol.sample(k))))); // outside the loaded window the page asks to load it
    else { k = Math.max(0, Math.min((s.dir === 'il' ? vol.nIl : vol.nXl) - 1, Math.round(k))); if (s.dir === 'il') s.il = k; else s.xl = k; }
    keep(); draw();
  }
  function stepLine(d) { var s = st(); goLine(s.dir === 't' ? s.t + d * s.step * S.vol.dt : lineNo() + d * s.step); }
  function syncBar() {
    var vol = S.vol, s = st(), slice = s.dir === 't', f = document.activeElement;
    ui.dir.value = s.dir; ui.dir.options[1].disabled = ui.dir.options[2].disabled = !vol.is3d;
    ui.slider.min = slice ? vol.t0 : 0; ui.slider.max = slice ? vol.time(vol.ns - 1) : (s.dir === 'il' ? vol.nIl : vol.nXl) - 1; ui.slider.step = slice ? vol.dt : 1; ui.slider.value = slice ? s.t : lineNo(); ui.slider.disabled = !vol.is3d;
    if (f !== ui.num) ui.num.value = slice ? s.t : !vol.is3d ? 1 : s.dir === 'il' ? vol.il(s.il) : vol.xl(s.xl); ui.numName.textContent = slice ? 'Time (ms)' : 'Line';
    ui.cmap.value = s.cmap; ui.gain.value = Math.log2(s.gain); ui.gainOut.textContent = s.gain.toFixed(s.gain < 1 ? 2 : 1) + 'x'; ui.wig.checked = s.wiggle; ui.step.value = s.step;
    var opts = [['', 'Not flattened']].concat(S.state.horizons.map(function (h) { return [h.id, 'On ' + h.name]; })); fill(ui.flat, opts, s.flat); ui.flatBox.hidden = slice;
    ui.showBox.hidden = !slice; ui.show.value = s.show; ui.rmsBox.hidden = !(slice && s.show === 'rms'); fill(ui.rmsAt, [['', 'the slice time']].concat(S.state.horizons.map(function (h) { return [h.id, h.name]; })), s.rmsAt);
    ui.tools.forEach(function (b) { b.setAttribute('aria-pressed', b.dataset.tool === A.tool); }); ui.undo.disabled = !A.undo.length && !A.stick;
    ui.cv.style.cursor = A.tool === 'hand' ? 'grab' : A.tool === 'erase' ? 'cell' : 'crosshair';
  }
  function fill(sel, opts, value) { var key = JSON.stringify(opts); if (sel.dataset.key !== key) { sel.dataset.key = key; sel.textContent = ''; opts.forEach(function (o) { sel.append(el('option', { value: o[0], text: o[1] })); }); } sel.value = value; if (sel.selectedIndex < 0) sel.selectedIndex = 0; }
  var HELP = { hand: 'Drag to move. Ctrl and scroll to zoom. Left and right keys change line.', point: 'Click on a reflector to place a seed. It snaps to the chosen event.', track: 'Click on a reflector. The pick follows it both ways along this line until it stops matching.', erase: 'Drag to remove picks of the active horizon within the brush.', fault: 'Click points down the fault. Double-click or Enter finishes the stick. Make it cross the horizons.' };
  function setTool(t) { if (t !== 'fault') leaveStick(); A.tool = t; info(HELP[t]); draw(); }

  function stageBuild(box) {
    function sel(opts, on, title) { var s = el('select', { 'aria-label': title, title: title }, opts.map(function (o) { return el('option', { value: o[0], text: o[1] }); })); s.onchange = function () { on(s.value); s.blur(); }; return s; }
    function btn(t, on, title) { var b = api.button(t, on, 'b'); if (title) b.title = title; return b; }
    ui.dir = sel([['il', 'Inline'], ['xl', 'Crossline'], ['t', 'Time slice']], setDir, 'What to look at');
    ui.num = el('input', { type: 'text', inputmode: 'numeric', style: 'width:66px', 'aria-label': 'Line number or time' }); ui.numName = el('span', { text: 'Line' });
    ui.num.onchange = function () { var x = parseFloat(ui.num.value), s = st(); ui.num.blur(); if (!isFinite(x)) return; goLine(s.dir === 't' ? x : s.dir === 'il' ? S.vol.aOf(x) : S.vol.bOf(x)); };
    ui.slider = el('input', { type: 'range', 'aria-label': 'Line slider', style: 'width:130px' }); ui.slider.oninput = function () { goLine(+ui.slider.value); };
    ui.step = sel([['1', '1'], ['5', '5'], ['10', '10'], ['25', '25']], function (v) { st().step = +v; keep(); }, 'Lines per step');
    ui.cmap = sel(Object.keys(CMAPS).map(function (k) { return [k, CMAPS[k][0]]; }), function (v) { st().cmap = v; keep(); draw(); }, 'Colours');
    ui.gain = el('input', { type: 'range', min: -2, max: 3, step: 0.25, style: 'width:90px', 'aria-label': 'Gain' }); ui.gain.oninput = function () { st().gain = Math.pow(2, +ui.gain.value); keep(); draw(); }; ui.gainOut = el('output');
    ui.wig = el('input', { type: 'checkbox' }); ui.wig.onchange = function () { st().wiggle = ui.wig.checked; keep(); draw(); };
    ui.flat = sel([], function (v) { st().flat = v; A.stick = null; keep(); draw(); }, 'Flatten on a horizon');
    ui.show = sel([['amp', 'Amplitude'], ['var', 'Variance (finds faults)'], ['rms', 'RMS amplitude']], function (v) { st().show = v; A.attr = null; keep(); draw(); }, 'Slice shows');
    ui.rmsAt = sel([], function (v) { st().rmsAt = v; A.attr = null; keep(); draw(); }, 'RMS window centred on');
    ui.flatBox = el('label', {}, ['Flatten', ui.flat]); ui.showBox = el('label', {}, ['Show', ui.show]); ui.rmsBox = el('label', {}, ['centred on', ui.rmsAt]);
    ui.tools = [['hand', 'Move'], ['point', 'Pick point'], ['track', 'Track along line'], ['erase', 'Erase'], ['fault', 'Fault stick']].map(function (t) { var b = btn(t[1], function () { setTool(t[0]); }, HELP[t[0]]); b.dataset.tool = t[0]; return b; });
    ui.undo = btn('Undo pick', undoPick); ui.info = el('span', { role: 'status', class: 'two' });
    function short(text, label, on) { var b = btn(text, on, label); b.setAttribute('aria-label', label); return b; }
    var disp = el('details', { class: 'pop' }, [el('summary', { class: 'b', text: 'Display' }), el('div', {}, [el('label', {}, ['Colours', ui.cmap]), el('label', {}, ['Gain', ui.gain, ui.gainOut]), el('label', {}, [ui.wig, 'Wiggles when zoomed in']), ui.flatBox, ui.showBox, ui.rmsBox, btn('Save picture', picture)])]);
    document.addEventListener('pointerdown', function (e) { if (disp.open && !disp.contains(e.target)) disp.open = false; });
    var bar1 = el('div', { class: 'sbar tight' }, [ui.dir, el('label', {}, [ui.numName, ui.num]), short('\u2190', 'Previous line', function () { stepLine(-1); }), ui.slider, short('\u2192', 'Next line', function () { stepLine(1); }), el('label', {}, ['Step', ui.step]),
      el('span', { text: 'Zoom' }), short('\u2212', 'Zoom out', function () { zoom(1 / 1.4); }), short('+', 'Zoom in', function () { zoom(1.4); }), btn('Taller', function () { if (st().dir !== 't') zoom(1.4, 0.5, 0.5, true); }, 'Stretch time only'), btn('Whole section', function () { A.view = null; draw(); }), disp]);
    var bar3 = el('div', { class: 'sbar' }, ui.tools.concat([ui.undo, ui.info]));
    ui.cv = el('canvas', { tabindex: '0', 'aria-label': 'Seismic section' });
    ui.busy = el('div', { style: 'position:absolute;left:50%;top:14px;transform:translateX(-50%);background:#fff;border:1px solid #aeb8c8;padding:8px 12px;display:flex;gap:10px;align-items:center;white-space:nowrap', role: 'status' }, [el('span'), el('progress', { max: 1, value: 0 }), el('button', { type: 'button', class: 'b', text: 'Stop' })]);
    ui.ask = el('div', { style: 'position:absolute;left:50%;top:60px;transform:translateX(-50%);width:400px;background:#fff;border:1px solid #aeb8c8;padding:14px 16px' });
    ui.busy.hidden = ui.ask.hidden = true;
    ui.plate = el('div', { class: 'plate' }, [ui.cv, ui.ask, ui.busy]);
    ui.empty = el('div', { style: 'padding:40px;max-width:520px' });
    ui.bars = [bar1, bar3];
    box.append(bar1, bar3, ui.plate, ui.empty);
    mouse(ui.cv);
    document.addEventListener('keydown', function (e) {
      if (!A.showing || !S.vol || /INPUT|TEXTAREA|SELECT/.test(e.target.tagName) || e.ctrlKey || e.metaKey || e.altKey) return;
      var s = st();
      if (e.key === 'ArrowLeft') stepLine(-1); else if (e.key === 'ArrowRight') stepLine(1); else if (e.key === 'ArrowUp' && s.dir === 't') stepLine(-1); else if (e.key === 'ArrowDown' && s.dir === 't') stepLine(1);
      else if (e.key === 'Enter' && A.stick) finishStick(); else if (e.key === 'Escape' && A.stick) { A.stick = null; draw(); }
      else if (e.key === '+' || e.key === '=') zoom(1.4); else if (e.key === '-') zoom(1 / 1.4); else if (e.key === '0') { A.view = null; draw(); }
      else return;
      e.preventDefault();
    });
  }
  function mouse(cv) {
    var drag = null;
    function at(e) { var r = cv.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top, g = geom(); return { x: x, y: y, g: g, u: U(g, x), v: V(g, y), inside: x >= g.x && x <= g.x + g.w && y >= g.y && y <= g.y + g.h }; }
    function timeAtTrace(q) { var i = Math.round(q.u); return q.v + (A.shift && i >= 0 && i < A.shift.d.length ? A.shift.d[i] : 0); }
    function ab(q) { var s = st(); return s.dir === 't' ? [q.v, q.u] : abOf(s.dir, lineNo(), q.u); }
    cv.addEventListener('pointerdown', function (e) {
      if (!S.vol || A.busy) return; var q = at(e), s = st(); cv.focus();
      if (e.button === 1 || e.button === 0 && A.tool === 'hand') { e.preventDefault(); drag = { pan: true, x: q.x, y: q.y, u0: A.view.u0, u1: A.view.u1, v0: A.view.v0, v1: A.view.v1 }; cv.setPointerCapture(e.pointerId); cv.style.cursor = 'grabbing'; return; }
      if (e.button !== 0 || !q.inside) return;
      if (A.tool === 'erase') { var h = active(); if (!h) return; rememberGrid(h); drag = { erase: true }; cv.setPointerCapture(e.pointerId); var p = ab(q); erase(p[0], p[1]); draw(); return; }
      if (s.dir === 't') { info('Pick on an inline or crossline. On a time slice you can move, zoom and erase.', true); return; }
      if (A.tool === 'point' || A.tool === 'track') clickPick(q.u, timeAtTrace(q), A.tool === 'track');
      else if (A.tool === 'fault') {
        var t = timeAtTrace(q), pt = abOf(s.dir, lineNo(), q.u).concat([t]);
        if (!A.stick) A.stick = { dir: s.dir, k: lineNo(), pts: [], px: [] };
        var last = A.stick.px[A.stick.px.length - 1];
        if (!last || Math.hypot(last[0] - q.x, last[1] - q.y) > 4) { A.stick.pts.push(pt); A.stick.px.push([q.x, q.y]); }
        info(A.stick.pts.length + ' points. Double-click or Enter finishes the stick.'); draw();
      }
    });
    cv.addEventListener('pointermove', function (e) {
      if (!S.vol || !A.view) return; var q = at(e), s = st(), vol = S.vol; A.hover = q.inside ? [q.x, q.y] : null;
      if (drag && drag.pan) { var du = (q.x - drag.x) / q.g.w * (drag.u1 - drag.u0), dv = (q.y - drag.y) / q.g.h * (drag.v1 - drag.v0); A.view.u0 = drag.u0 - du; A.view.u1 = drag.u1 - du; A.view.v0 = drag.v0 - dv; A.view.v1 = drag.v1 - dv; A.view.isWhole = false; clampView(); draw(); return; }
      if (drag && drag.erase) { var p = ab(q); erase(p[0], p[1]); draw(); return; }
      if (A.tool === 'erase') draw();
      if (q.inside && !A.busy) {
        if (s.dir === 't') { var a = Math.round(q.v), b = Math.round(q.u); if (a >= 0 && b >= 0 && a < vol.nIl && b < vol.nXl) ui.cv.title = 'Inline ' + vol.il(a) + ', crossline ' + vol.xl(b) + ', ' + s.t + ' ms' + (A.attr && A.attr.done ? ', value ' + (+A.attr.v[a * vol.nXl + b].toPrecision(3)) : ''); }
        else { var i = Math.round(q.u); if (i >= 0 && i < nTraces(s.dir)) ui.cv.title = (vol.is3d ? (s.dir === 'il' ? 'Crossline ' + vol.xl(i) : 'Inline ' + vol.il(i)) : 'Trace ' + (i + 1)) + ', ' + timeAtTrace(q).toFixed(0) + ' ms'; }
      }
    });
    function up() { if (!drag) return; var was = drag; drag = null; cv.style.cursor = A.tool === 'hand' ? 'grab' : 'crosshair'; if (was.erase) { A.cov = undefined; shared('horizons'); qcSoon(); draw(); } }
    cv.addEventListener('pointerup', up); cv.addEventListener('pointercancel', up);
    cv.addEventListener('pointerleave', function () { A.hover = null; if (A.tool === 'erase') draw(); });
    cv.addEventListener('dblclick', function () { if (A.tool === 'fault') finishStick(); else if (A.tool === 'hand') zoom(1.8); });
    cv.addEventListener('wheel', function (e) {
      if (!S.vol || !A.view) return; e.preventDefault(); var q = at(e);
      if (e.ctrlKey || e.metaKey) zoom(Math.exp(-Math.max(-120, Math.min(120, e.deltaY)) / 300), (q.x - q.g.x) / q.g.w, (q.y - q.g.y) / q.g.h);
      else { var dx = (e.shiftKey ? e.deltaY : e.deltaX) / q.g.w * (A.view.u1 - A.view.u0), dy = (e.shiftKey ? 0 : e.deltaY) / q.g.h * (A.view.v1 - A.view.v0); A.view.u0 += dx; A.view.u1 += dx; A.view.v0 += dy; A.view.v1 += dy; A.view.isWhole = false; clampView(); draw(); }
    }, { passive: false });
  }

  /* ---------- exports ---------- */
  function picture() {
    if (!S.vol) return; var s = st(), src = ui.cv, r = src.width / src.clientWidth, top = 34, out = document.createElement('canvas'); out.width = src.width; out.height = src.height + top * r;
    var c = out.getContext('2d'); c.fillStyle = '#fff'; c.fillRect(0, 0, out.width, out.height); c.drawImage(src, 0, top * r); c.scale(r, r); c.fillStyle = '#17202e'; c.textBaseline = 'middle';
    var title = s.dir === 't' ? 'Time slice ' + s.t + ' ms, ' + { amp: 'amplitude', var: 'variance', rms: 'RMS amplitude' }[s.show] : lineName(s.dir, lineNo());
    c.font = '600 18px ' + FONT; c.fillText(title + '   ' + S.vol.name, 10, 13); c.font = '12px ' + FONT;
    var x = 10; S.state.horizons.filter(visible).forEach(function (h) { c.fillStyle = h.color; c.fillRect(x, 26, 14, 3); c.fillStyle = '#17202e'; c.fillText(h.name, x + 18, 28); x += 30 + c.measureText(h.name).width; });
    if (s.dir !== 't') c.fillText('Wells within ' + s.dist + ' m are projected onto the line.', x + 10, 28);
    out.toBlob(function (b) { api.download((title + '.png').replace(/ /g, '_'), b); });
  }

  /* ---------- side panel ---------- */
  var qcTimer = 0; function qcSoon() { clearTimeout(qcTimer); qcTimer = setTimeout(function () { if (A.showing && ui.qc && ui.qc.isConnected) qcTable(ui.qc); A.cov = undefined; paintMap(); }, 250); }
  function zoneNames() { var out = []; api.wells().forEach(function (w) { w.zones.forEach(function (z) { if (out.indexOf(z.name) < 0) out.push(z.name); }); }); return out; }
  function num(label, small, key, step, after) { return api.field(label, small, api.numIn(st()[key], step, function (v) { st()[key] = v; keep(); if (after) after(); }, function () { })); }
  function qcTable(box) {
    var vol = S.vol, hs = S.state.horizons; box.textContent = ''; if (!hs.length) { box.append(el('p', { class: 'plotnote', text: 'No horizon yet.' })); return; }
    var wells = api.wells().filter(function (w) { return wellPlace(w) && S.td(w); });
    box.append(el('table', {}, [el('thead', {}, el('tr', {}, [el('th', { text: 'Horizon' }), el('th', { text: 'Picked' })].concat(wells.map(function (w) { return el('th', { text: w.name }); })))), el('tbody', {}, hs.map(function (h) {
      return el('tr', {}, [el('td', { text: h.name }), el('td', { text: Math.round(100 * coverage(h.grid, live).share) + '%' })].concat(wells.map(function (w) {
        var z = w.zones.filter(function (q) { return q.name === (h.top || h.name); })[0]; if (!z) return el('td', { text: '' });
        var p = wellPlace(w), t = timeAt(h.grid, vol.nIl, vol.nXl, p.a, p.b), m = t - S.td(w).toT(z.top);
        return el('td', { text: m === m ? (m > 0 ? '+' : '') + m.toFixed(1) : 'no pick', class: Math.abs(m) > 8 ? 'no' : '' });
      })));
    }))]), el('p', { class: 'plotnote', text: 'Mistie in ms: horizon time at the well minus the time of the well top (from the tie, else the checkshot). Positive means the pick is deeper. A large value means the wrong event, a wrong time-depth relation, or both.' }));
  }
  function panelDraw(box) {
    ui.map = null; ui.qc = null;
    var add = function () { for (var i = 0; i < arguments.length; i++) if (arguments[i]) box.append(arguments[i]); };
    api.heading('Section', 'Look at the seismic, then pick horizons and faults.').forEach(function (n) { box.append(n); });
    var vol = S.vol; if (!vol) { if (S.state.file) add(el('p', { class: 'plotnote', text: 'Open ' + S.state.file.name + ' again to see the seismic. Your picks are kept.' })); return; }
    var s = st();
    ui.map = el('canvas', { style: 'width:100%;height:190px;display:block;cursor:crosshair;touch-action:none', 'aria-label': 'Base map of the survey' }); ui.mapnote = el('p', { class: 'plotnote' });
    add(ui.map, ui.mapnote);
    var dragging = false, move = function (e) { var r = ui.map.getBoundingClientRect(), p = A.mapAt(e.clientX - r.left, e.clientY - r.top); if (!p) return; var s = st(); if (s.dir === 't') { var v = view(), du = v.u1 - v.u0, dv = v.v1 - v.v0; v.u0 = p[1] - du / 2; v.u1 = v.u0 + du; v.v0 = p[0] - dv / 2; v.v1 = v.v0 + dv; v.isWhole = false; clampView(); draw(); } else goLine(s.dir === 'il' ? p[0] : p[1]); };
    ui.map.onpointerdown = function (e) { dragging = true; ui.map.setPointerCapture(e.pointerId); move(e); }; ui.map.onpointermove = function (e) { if (dragging) move(e); }; ui.map.onpointerup = function () { dragging = false; };
    add(el('h4', { text: '1. Wells on the section' }), el('p', { class: 'plotnote', text: 'Wells are taken as vertical.' }), num('Projection distance', 'm', 'dist', 25, draw), api.why('A well closer to the line than this distance is projected onto it. It shows the tie synthetic if there is one, else gamma ray.'));
    if (!vol.is3d && vol.n > 99 && vol.file) add(bytesPart());
    if (!vol.is3d) api.wells().forEach(function (w) { add(api.field(w.name + ' at trace', '2D line', api.numIn(s.wellTrace[w.name], 1, function (v) { s.wellTrace[w.name] = v; keep(); draw(); }, function () { }))); });
    var noTd = api.wells().filter(function (w) { return !S.td(w); }).map(function (w) { return w.name; }); if (noTd.length) add(el('p', { class: 'plotnote', text: 'No time-depth relation (checkshot or tie): ' + noTd.join(', ') + '.' }));

    add(el('h4', { text: '2. Horizons' }), el('p', { class: 'plotnote', text: 'Start one from a well top, or make an empty one and click on the reflector.' }));
    var names = zoneNames(), chosen = names.indexOf(A.top) >= 0 ? A.top : names[0]; // the choice stays when the panel is rebuilt
    if (names.length) add(el('div', { class: 'row' }, [api.choose('Well top', names.map(function (n) { return [n, n]; }), chosen, function (v) { chosen = A.top = v; }), api.button('Start from this top', function () { startFrom(chosen); }, 'b main')]));
    add(el('div', { class: 'row' }, api.button('New empty horizon', function () { newHorizon('Horizon ' + (S.state.horizons.length + 1)); shared('horizons'); api.redraw(); setTool('point'); })));
    var cur = active();
    if (S.state.horizons.length) add(el('table', {}, el('tbody', {}, S.state.horizons.map(function (h) {
      var vis = el('input', { type: 'checkbox', checked: visible(h), 'aria-label': 'Show ' + h.name, onchange: function () { h.visible = this.checked; shared('horizons'); draw(); } }), col = el('input', { type: 'color', value: h.color, 'aria-label': 'Colour of ' + h.name, style: 'width:30px;height:22px;padding:0;border:0', oninput: function () { h.color = this.value; A.cov = undefined; shared('horizons'); draw(); } });
      var name = el('input', { type: 'text', value: h.name, 'aria-label': 'Name of horizon', style: 'width:130px', onchange: function () { if (this.value.trim()) h.name = this.value.trim(); shared('horizons'); api.redraw(); draw(); } });
      var pick = el('input', { type: 'radio', name: 'section-active', checked: h === cur, 'aria-label': 'Pick on ' + h.name, onchange: function () { st().active = h.id; keep(); api.redraw(); draw(); } });
      return el('tr', {}, [el('td', {}, pick), el('td', {}, col), el('td', { style: 'text-align:left' }, name), el('td', {}, vis), el('td', {}, api.cross('Delete ' + h.name, function () { var i = S.state.horizons.indexOf(h); S.state.horizons.splice(i, 1); remember(function () { S.state.horizons.splice(i, 0, h); return 'horizons'; }); shared('horizons'); api.redraw(); draw(); }))]);
    }))), el('p', { class: 'plotnote', text: 'The round button chooses the horizon you pick on. The tick box shows or hides it.' }));

    add(el('h4', { text: '3. Pick' }), el('p', { class: 'plotnote', text: 'Seeds first, then Track along line, then 3D track.' }));
    var panel = box, limits = el('details', { class: 'more', open: A.limits, ontoggle: function () { A.limits = this.open; } }, [el('summary', { text: 'Tracking limits (starting guesses)' }), el('p', { class: 'plotnote', text: 'Tighten them if the surface jumps to another reflector.' })]); box = limits;
    add(api.field('Snap to', cur && cur.kind ? 'fixed by first seed: ' + KINDNAME[cur.kind] : 'first seed', api.choose('', [['ext', 'Peak or trough'], ['peak', 'Peak'], ['trough', 'Trough'], ['zero', 'Zero crossing'], ['any', 'Whichever is nearest']], s.snap, function (v) { st().snap = v; keep(); })),
      num('Snap window', 'ms', 'pickWin', 4), num('Match window', '± ms', 'win', 4, function () { A.attr = null; }), num('Largest step', 'ms per trace', 'jump', 4), num('Least correlation', '0 to 1', 'minCorr', 0.05), num('Likeness to seed', '0 to 1', 'minSeed', 0.05));
    box = panel;
    add(el('div', { class: 'row' }, [vol.is3d ? api.button('3D track from all picks', track3d, 'b main') : null, api.button('Clear all but seeds', function () { var h = active(); if (!h || A.busy) return; rememberGrid(h); h.grid.fill(NaN); h.seeds.forEach(function (q) { h.grid[q[0] * vol.nXl + q[1]] = q[2]; }); A.cov = undefined; shared('horizons'); api.redraw(); draw(); })]));
    add(limits, num('Erase brush', 'radius in lines', 'brush', 1, draw), num('Fill holes up to', 'traces wide', 'gap', 1));
    add(el('div', { class: 'row' }, api.button('Fill small gaps', function () { var h = active(); if (!h || A.busy) return; rememberGrid(h); var n = fillGaps(h.grid, vol.nIl, vol.nXl, st().gap, faultsBlock(), live); A.cov = undefined; shared('horizons'); api.redraw(); draw(); info(n + ' picks filled by straight lines between neighbours. They are guesses, not tracked events.'); })));

    add(el('h4', { text: '4. Faults' }), el('p', { class: 'plotnote', text: 'Choose Fault stick, click down the fault on one line, then go to a line 10 to 20 further and draw again. Tracking does not cross a fault.' }), el('div', { class: 'row' }, api.button('New fault', function () { rememberFaults(); var f = S.addFault('Fault ' + (S.state.faults.length + 1)); st().fault = f.id; shared('faults'); api.redraw(); setTool('fault'); })));
    var fc = activeFault();
    if (S.state.faults.length) add(el('table', {}, el('tbody', {}, S.state.faults.map(function (f) {
      var sw = el('i', { class: 'sw' }); sw.style.background = f.color;
      return el('tr', {}, [el('td', {}, el('input', { type: 'radio', name: 'section-fault', checked: f === fc, 'aria-label': 'Add sticks to ' + f.name, onchange: function () { st().fault = f.id; keep(); } })), el('td', { style: 'text-align:left' }, [sw, el('input', { type: 'text', value: f.name, 'aria-label': 'Name of fault', style: 'width:110px', onchange: function () { if (this.value.trim()) f.name = this.value.trim(); shared('faults'); draw(); } })]), el('td', { text: f.sticks.length + ' sticks' }),
        el('td', {}, api.button('Save', function () { api.download(f.name + '_sticks.txt', faultText(f, vol), 'text/plain'); }, 'link')), el('td', {}, api.cross('Delete ' + f.name, function () { rememberFaults(); S.state.faults = S.state.faults.filter(function (x) { return x !== f; }); shared('faults'); api.redraw(); draw(); }))]);
    }))), num('Fault reaches past end sticks', 'lines', 'reach', 1, draw));

    add(el('h4', { text: '5. Check' })); ui.qc = el('div'); add(ui.qc); qcTable(ui.qc);
    add(el('h4', { text: '6. Save' }), el('p', { class: 'plotnote', text: 'Horizon file: inline, crossline, X, Y, two-way time. Fault files: X, Y, time, stick number.' }),
      el('div', { class: 'row' }, [api.button('Save active horizon', function () { var h = active(); if (h) api.download(h.name + '.txt', horizonText(h, vol), 'text/plain'); }), api.button('Save picture', picture)]));
    add(el('p', { class: 'plotnote', text: 'Time 0 is at ' + (S.datum() ? S.datum() + ' m above sea level' : 'sea level, an assumption') + ' (set on the Well tie page). Amplitude scale: 98th percentile of the file = ' + +A.clip.toPrecision(3) + '.' }));
    requestAnimationFrame(paintMap);
  }

  /* ---------- page ---------- */
  function emptyState() {
    var f = S.state.file, box = ui.empty; box.textContent = '';
    box.append(el('h3', { text: f ? 'Open ' + f.name + ' again to see the seismic.' : 'No seismic is open yet.' }), el('p', { class: 'lead', text: f ? 'Your picks are kept.' : 'Open a SEG-Y file, together with your wells and checkshots if you have them.' }),
      el('div', { class: 'row' }, [api.button('Open a SEG-Y file', function () { window.OHFiles.again(); }, 'b main'), window.OHPractice ? api.button('Use the practice volume', function () { window.OHPractice.start(api); }) : null]));
  }
  async function onShow(a) {
    api = a; S = a.seis; A.showing = true; var vol = S.vol;
    ui.bars.forEach(function (b) { b.hidden = !vol; }); ui.plate.hidden = !vol; ui.empty.hidden = !!vol;
    if (!vol) { emptyState(); return; }
    if (A.vol !== vol) {
      A.vol = vol; A.cache.clear(); A.view = null; A.attr = null; A.cov = undefined; A.undo = []; A.stick = null; A.sec = null;
      info('Reading the file...'); A.clip = 1; A.clip = await window.OHSegy.loud(vol); if (A.vol !== vol) return; info(asideNote() || HELP[A.tool]); api.redraw();
    }
    var to = S.state.ext.section && S.state.ext.section.goto; if (to) { delete S.state.ext.section.goto; var s = st(); if (to.il !== undefined) { s.dir = 'il'; s.il = Math.max(0, Math.min(vol.nIl - 1, vol.aOf(to.il))); } else { s.dir = 'xl'; s.xl = Math.max(0, Math.min(vol.nXl - 1, vol.bOf(to.xl))); } keep(); } // sent here from the map
    draw();
  }
  function show() { if (A.showing) draw(); }

  window.OHPages = window.OHPages || {};
  window.OHPages.section = {
    label: 'Section', bare: true,
    stage: function (box, a) {
      api = a; S = a.seis; stageBuild(box);
      S.on(function (what) {
        if (what === 'volume' || what === 'project') { A.vol = null; A.undo = []; if (A.showing) { onShow(api); api.redraw(); } }
        else if (A.showing) { A.cov = undefined; if (what === 'cube') A.attr = null; draw(); }
      });
    },
    onShow: onShow,
    onHide: function () { leaveStick(); A.showing = false; }, undo: function () { if (S && S.vol) undoPick(); },
    draw: function (box, a) { api = a; S = a.seis; panelDraw(box); }
  };
})();
