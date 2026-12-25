/* Well tie: sonic and density become a synthetic trace, and the synthetic is lined up with the seismic at the well. */
(function () {
  'use strict';
  var FT = .3048;

  /* ---------- logs ---------- */
  function slowFactor(unit) { return /\/\s*m\b/i.test(String(unit)) ? FT : 1; } // to us/ft
  function rhoFactor(unit) { return /kg/i.test(String(unit)) ? .001 : 1; } // to g/cc
  /* Times a factor, with values outside [lo, hi] thrown out (they become gaps). */
  function clean(data, factor, lo, hi) {
    var out = new Float64Array(data.length), bad = 0;
    for (var i = 0; i < data.length; i++) { var v = data[i] * factor; if (v >= lo && v <= hi) out[i] = v; else { out[i] = NaN; if (data[i] === data[i]) bad++; } }
    return { data: out, rejected: bad };
  }
  /* Straight line across every gap that has a value on both sides and is no longer than maxGap (depth units). */
  function bridge(data, depth, maxGap) {
    var out = Float64Array.from(data), filled = 0, last = -1;
    for (var i = 0; i < data.length; i++) {
      if (data[i] !== data[i]) continue;
      if (last >= 0 && i - last > 1 && depth[i] - depth[last] <= maxGap) for (var k = last + 1; k < i; k++) { out[k] = data[last] + (data[i] - data[last]) * (depth[k] - depth[last]) / (depth[i] - depth[last]); filled++; }
      last = i;
    }
    return { data: out, filled: filled };
  }
  /* Gardner: density (g/cc) = 0.23 V^0.25 with V in ft/s. An estimate, not a measurement. */
  function gardner(dtUsFt) { return 0.23 * Math.pow(1e6 / dtUsFt, .25); }

  /* ---------- time and depth ---------- */
  /* Two-way time in ms below the first sample. dt in us/ft, depth * toFt = feet. */
  function sonicTimes(depth, dt, toFt) {
    var out = new Float64Array(depth.length);
    for (var i = 1; i < depth.length; i++) out[i] = out[i - 1] + (dt[i - 1] + dt[i]) * (depth[i] - depth[i - 1]) * toFt / 1000; // 2 * mean * dz, us to ms
    return out;
  }
  function interp(x, y, v) { // x ascending; end values held outside
    var n = x.length; if (v <= x[0]) return y[0]; if (v >= x[n - 1]) return y[n - 1];
    var a = 0, b = n - 1; while (b - a > 1) { var m = (a + b) >> 1; if (x[m] <= v) a = m; else b = m; }
    return y[a] + (y[b] - y[a]) * (v - x[a]) / ((x[b] - x[a]) || 1e-12);
  }
  /* Sonic time corrected to the checkshot. At every checkshot point inside the logged depths the result is the checkshot time;
     between points the correction changes evenly with depth; above the first and below the last it stays constant. */
  function drift(depth, son, cs) {
    var n = depth.length, md = cs.map(function (p) { return p[0]; }), tt = cs.map(function (p) { return p[1]; });
    var used = cs.filter(function (p) { return p[0] >= depth[0] && p[0] <= depth[n - 1]; }).map(function (p) { return { md: p[0], cs: p[1], d: p[1] - interp(depth, son, p[0]) }; });
    var x = used.map(function (u) { return u.md; }), y = used.map(function (u) { return u.d; });
    if (!used.length) { x = [depth[0]]; y = [interp(md, tt, depth[0]) - son[0]]; } // no point inside: only the start is taken from the checkshot
    var out = new Float64Array(n);
    for (var i = 0; i < n; i++) out[i] = son[i] + interp(x, y, depth[i]);
    return { twt: out, used: used, at: function (z) { return interp(x, y, z); } };
  }
  /* Bulk shift plus stretch: a time t (before tying) goes to t + shift + d(t). points: [{t, d}], d straight between points, constant outside. */
  function tieMap(points, shift) {
    var p = (points || []).slice().sort(function (a, b) { return a.t - b.t; }), x = p.map(function (q) { return q.t; }), y = p.map(function (q) { return q.d; });
    function go(t) { return t + shift + (p.length ? interp(x, y, t) : 0); }
    go.inverse = function (T) {
      var u = T - shift; if (!p.length) return u;
      if (u <= x[0] + y[0]) return u - y[0]; var k = p.length - 1; if (u >= x[k] + y[k]) return u - y[k];
      var i = 1; while (x[i] + y[i] < u) i++;
      return x[i - 1] + (x[i] - x[i - 1]) * (u - x[i - 1] - y[i - 1]) / (x[i] + y[i] - x[i - 1] - y[i - 1]);
    };
    go.monotonic = p.every(function (q, i) { return !i || q.t + q.d > p[i - 1].t + p[i - 1].d; });
    go.points = p; return go;
  }
  /* What the stretch between neighbouring tie points does to the velocity. md(t) gives depth for a time before tying. */
  function tieCheck(points, md, toM) {
    var p = tieMap(points, 0).points, out = [];
    for (var i = 1; i < p.length; i++) {
      var a = p[i - 1], b = p[i], before = b.t - a.t, after = before + b.d - a.d, v = (md(b.t) - md(a.t)) * toM / (after / 2000), chg = (before / after - 1) * 100;
      out.push({ from: a.t + a.d, to: b.t + b.d, change: chg, v: v, warn: Math.abs(chg) > 10 || !(v >= 1500 && v <= 7000) });
    }
    return out;
  }

  /* ---------- impedance and reflectivity ---------- */
  /* Time average over bins [k*step, (k+1)*step]. Sample i counts from halfway to the one above to halfway to the one below,
     so many thin beds in one bin are averaged instead of one being picked out (which would alias). Only full bins are returned. */
  function resample(t, v, step) {
    var n = t.length, k0 = Math.ceil(t[0] / step - 1e-9), k1 = Math.floor(t[n - 1] / step + 1e-9), m = Math.max(0, k1 - k0), out = new Float64Array(m), i = 0;
    for (var k = 0; k < m; k++) {
      var a = (k0 + k) * step, b = a + step, s = 0, w = 0;
      while (i < n - 1 && (t[i] + t[i + 1]) / 2 <= a) i++;
      for (var j = i; j < n; j++) {
        var lo = j ? (t[j - 1] + t[j]) / 2 : t[0], hi = j < n - 1 ? (t[j] + t[j + 1]) / 2 : t[n - 1];
        if (lo >= b) break;
        var q = Math.min(b, hi) - Math.max(a, lo); if (q > 0) { s += q * v[j]; w += q; }
      }
      out[k] = w ? s / w : NaN;
    }
    return { k0: k0, v: out };
  }
  /* r[k] = (Z[k] - Z[k-1]) / (Z[k] + Z[k-1]), at the boundary above bin k. r[0] has no layer above it. */
  function reflectivity(z) {
    var r = new Float64Array(z.length);
    for (var k = 1; k < z.length; k++) { var v = (z[k] - z[k - 1]) / (z[k] + z[k - 1]); r[k] = v === v ? v : 0; }
    return r;
  }

  /* ---------- wavelets (times in ms; w has an odd number of samples, time zero in the middle) ---------- */
  function ricker(f, step, half) {
    var m = Math.ceil((half || 2500 / f) / step), w = new Float64Array(2 * m + 1);
    for (var i = -m; i <= m; i++) { var a = Math.PI * f * i * step / 1000; a *= a; w[i + m] = (1 - 2 * a) * Math.exp(-a); }
    return w;
  }
  /* Zero-phase wavelet from the average autocorrelation of traces (seismic step dts). Assumes the reflectivity has no colour of its own. */
  function statWavelet(traces, dts, step, half) {
    var L = Math.round(half / dts), acf = new Float64Array(L + 1), used = 0;
    traces.forEach(function (x) {
      var n = x.length, mean = 0, i, lag; for (i = 0; i < n; i++) { if (x[i] !== x[i]) return; mean += x[i]; } mean /= n;
      var e = 0; for (i = 0; i < n; i++) e += (x[i] - mean) * (x[i] - mean); if (!e) return;
      for (lag = 0; lag <= L && lag < n; lag++) { var s = 0; for (i = lag; i < n; i++) s += (x[i] - mean) * (x[i - lag] - mean); acf[lag] += s / e; }
      used++;
    });
    if (!used) return null;
    var nyq = 500 / dts, f = [], amp = [], best = 0, peak = 0;
    for (var hz = 0; hz <= nyq; hz++) {
      var p = acf[0];
      for (var l = 1; l <= L; l++) p += 2 * acf[l] * (.5 + .5 * Math.cos(Math.PI * l / (L + 1))) * Math.cos(2 * Math.PI * hz * l * dts / 1000);
      var a = Math.sqrt(Math.max(0, p)); f.push(hz); amp.push(a); if (a > best) { best = a; peak = hz; }
    }
    var m = Math.ceil(half / step), w = new Float64Array(2 * m + 1), top = 0;
    for (var i = -m; i <= m; i++) {
      var s = 0; for (var k = 0; k < f.length; k++) s += amp[k] * Math.cos(2 * Math.PI * f[k] * i * step / 1000);
      w[i + m] = s * (.5 + .5 * Math.cos(Math.PI * i / (m + 1))); if (i === 0) top = w[m];
    }
    for (i = 0; i < w.length; i++) w[i] /= top || 1;
    return { w: w, peak: peak, amp: amp, traces: used };
  }
  /* Constant phase rotation: every frequency cos(2 pi f t) becomes cos(2 pi f t + deg). 180 turns the wavelet upside down. */
  function rotate(w, deg) {
    if (!deg) return Float64Array.from(w);
    var n = w.length, N = 4 * n, c = Math.cos(deg * Math.PI / 180), s = Math.sin(deg * Math.PI / 180), h = new Float64Array(n), cs = new Float64Array(N), sn = new Float64Array(N), k, i;
    for (i = 0; i < N; i++) { cs[i] = Math.cos(2 * Math.PI * i / N); sn[i] = Math.sin(2 * Math.PI * i / N); }
    for (k = 1; k < N / 2; k++) { // Hilbert transform: each cosine becomes a sine
      var re = 0, im = 0; for (i = 0; i < n; i++) { var q = k * i % N; re += w[i] * cs[q]; im -= w[i] * sn[q]; }
      for (i = 0; i < n; i++) { var p = k * i % N; h[i] += 2 / N * (re * sn[p] + im * cs[p]); }
    }
    var out = new Float64Array(n); for (i = 0; i < n; i++) out[i] = w[i] * c - h[i] * s; return out;
  }
  /* Full convolution: a spike r[k] puts the wavelet with its middle at output sample k + half. */
  function convolve(r, w) {
    var out = new Float64Array(r.length + w.length - 1);
    for (var i = 0; i < r.length; i++) if (r[i]) for (var j = 0; j < w.length; j++) out[i + j] += r[i] * w[j];
    return out;
  }
  function sampleAt(s, t) { // s = {t0, dt, v}; 0 outside
    var x = (t - s.t0) / s.dt, i = Math.floor(x); if (i < 0 || i >= s.v.length - 1) return 0;
    return s.v[i] + (s.v[i + 1] - s.v[i]) * (x - i);
  }

  /* ---------- the whole chain ---------- */
  /* o: {depth, dt (us/ft, NaN gaps), rho (g/cc, NaN gaps) or null for Gardner, unit, cs: [[md, twt]] or null, start (ms, sonic only)} */
  function prepare(o) {
    var n = o.depth.length, ok = function (i) { return o.dt[i] === o.dt[i] && (!o.rho || o.rho[i] === o.rho[i]); }, i0 = 0, i1 = n - 1;
    while (i0 < n && !ok(i0)) i0++; while (i1 > i0 && !ok(i1)) i1--;
    if (i1 - i0 < 2) return null;
    var depth = o.depth.subarray(i0, i1 + 1), dt = o.dt.slice(i0, i1 + 1), m = depth.length, longS = 0, longZ = 0, i;
    var full = bridge(dt, depth, Infinity); longS = full.filled; dt = full.data;
    var z = new Float64Array(m), rho = new Float64Array(m), vel = new Float64Array(m);
    for (i = 0; i < m; i++) { var r = o.rho ? o.rho[i0 + i] : gardner(o.dt[i0 + i]); vel[i] = 304800 / dt[i]; rho[i] = r; z[i] = o.dt[i0 + i] === o.dt[i0 + i] ? vel[i] * r : NaN; }
    var zf = bridge(z, depth, Infinity); longZ = zf.filled; z = zf.data; rho = bridge(rho, depth, Infinity).data;
    var son = sonicTimes(depth, dt, o.unit === 'ft' ? 1 : 1 / FT), base, dr = null;
    if (o.cs && o.cs.length >= 2) { dr = drift(depth, son, o.cs); base = dr.twt; }
    else { base = new Float64Array(m); for (i = 0; i < m; i++) base[i] = o.start + son[i]; }
    for (i = 1; i < m; i++) if (base[i] <= base[i - 1]) base[i] = base[i - 1] + 1e-4; // a checkshot that goes backwards cannot make time go backwards
    return { depth: depth, base: base, son: son, drift: dr, z: z, rho: rho, unit: o.unit, cs: o.cs || null, i0: i0, longS: longS, longZ: longZ };
  }
  /* Impedance and reflectivity on a fine time step, with the tie applied to time first (so the wavelet itself is never stretched). */
  function layers(M, map, step) {
    var t = new Float64Array(M.base.length); for (var i = 0; i < t.length; i++) t[i] = map(M.base[i]);
    var z = resample(t, M.z, step), rho = resample(t, M.rho, step);
    return { t: t, step: step, k0: z.k0, z: z.v, rho: rho.v, r: reflectivity(z.v) };
  }
  function synthetic(L, w) { var half = (w.length - 1) / 2; return { t0: (L.k0 - half) * L.step, dt: L.step, v: convolve(L.r, w) }; }

  /* ---------- match ---------- */
  function corr(a, b) {
    var n = 0, sa = 0, sb = 0, i; for (i = 0; i < a.length; i++) if (a[i] === a[i] && b[i] === b[i]) { n++; sa += a[i]; sb += b[i]; }
    if (n < 3) return NaN; sa /= n; sb /= n; var ab = 0, aa = 0, bb = 0;
    for (i = 0; i < a.length; i++) if (a[i] === a[i] && b[i] === b[i]) { var x = a[i] - sa, y = b[i] - sb; ab += x * y; aa += x * x; bb += y * y; }
    return aa && bb ? ab / Math.sqrt(aa * bb) : NaN;
  }
  /* trace = {t0, dt, v}; window [a, b] in ms. lag > 0 means the synthetic is moved down (later). */
  function corrAt(syn, trace, a, b, lag) {
    var i0 = Math.max(0, Math.ceil((a - trace.t0) / trace.dt)), i1 = Math.min(trace.v.length - 1, Math.floor((b - trace.t0) / trace.dt)), x = [], y = [];
    for (var i = i0; i <= i1; i++) { x.push(sampleAt(syn, trace.t0 + i * trace.dt - lag)); y.push(trace.v[i]); }
    return corr(x, y);
  }
  function scan(syn, trace, win, max, step) {
    var out = []; for (var l = -max; l <= max + 1e-9; l += step || 1) out.push([l, corrAt(syn, trace, win[0], win[1], l)]); return out;
  }
  /* Best lag for synthetic * +1 and synthetic * -1. */
  function bests(curve) {
    var p = { lag: 0, r: -Infinity }, m = { lag: 0, r: -Infinity };
    curve.forEach(function (c) { if (c[1] > p.r) p = { lag: c[0], r: c[1] }; if (-c[1] > m.r) m = { lag: c[0], r: -c[1] }; });
    return { plus: p, minus: m, polarity: m.r > p.r ? -1 : 1, best: m.r > p.r ? m : p };
  }
  /* The same search at places in the trace where the answer must be wrong (more than 2*max away). How often is chance as good? */
  function chance(syn, trace, win, max, found) {
    var n = 0, as = 0, top = 0, len = win[1] - win[0], end = trace.t0 + (trace.v.length - 1) * trace.dt;
    for (var k = -12; k <= 12; k++) {
      if (!k) continue; var off = k * (2 * max + 20), a = win[0] + off, b = a + len; if (a - max < trace.t0 + 100 || b + max > end) continue;
      var moved = { t0: syn.t0 + off, dt: syn.dt, v: syn.v }, best = 0;
      for (var l = -max; l <= max; l += 2) { var r = Math.abs(corrAt(moved, trace, a, b, l)); if (r > best) best = r; }
      n++; if (best >= found) as++; if (best > top) top = best;
    }
    return { n: n, asGood: as, top: top };
  }
  function peakFreq(traces, dts) { var s = statWavelet(traces, dts, dts, 100); return s ? s.peak : null; }

  var calc = { slowFactor: slowFactor, rhoFactor: rhoFactor, clean: clean, bridge: bridge, gardner: gardner, sonicTimes: sonicTimes, interp: interp, drift: drift, tieMap: tieMap, tieCheck: tieCheck, resample: resample, reflectivity: reflectivity, ricker: ricker, statWavelet: statWavelet, rotate: rotate, convolve: convolve, sampleAt: sampleAt, prepare: prepare, layers: layers, synthetic: synthetic, corr: corr, corrAt: corrAt, scan: scan, bests: bests, chance: chance, peakFreq: peakFreq };
  if (typeof module !== 'undefined' && module.exports) { module.exports = calc; return; }

  /* ====================================================================== page ====================================================================== */
  var A, box, canvas, bar, note, visible = false, listening = false, data = null, loading = '', loadError = '', view = null, viewFor = '', picking = false, first = null, pickZ = null, G = null, drag = null, preview = 0, M = null, found = null;
  var MAXLAG = 60, SYN = '#c2410c';

  function cfg(w) {
    var c = w.ext.tie; if (!c) c = w.ext.tie = {};
    var d = { shift: 0, points: [], wavelet: 'ricker', freq: null, phase: 0, dtf: 1, avg: 3, win: null, start: null, gardner: false, pos: null };
    Object.keys(d).forEach(function (k) { if (c[k] === undefined) c[k] = d[k]; });
    return c;
  }
  function look(w) { return (w.ext && w.ext.tie) || { shift: 0, points: [], wavelet: 'ricker', freq: null, phase: 0, dtf: 1, avg: 3, win: null, start: null, gardner: false, pos: null }; }
  function checkshot(w) {
    var s = w.ext && w.ext.survey && w.ext.survey.checkshot; if (!s || !s.rows || s.rows.length < 2) return null;
    var f = s.unit === w.unit ? 1 : s.unit === 'ft' ? FT : 1 / FT;
    return s.rows.map(function (r) { return [r.md * f, r.twt]; }).sort(function (a, b) { return a[0] - b[0]; });
  }
  function guessStart(w, z) { var m = z * (w.unit === 'ft' ? FT : 1) - (w.kb || 0) + (A && A.seis ? A.seis.datum() : 0); return Math.round(Math.max(0, m)); } // assumption: 2000 m/s average above the logs, which makes each metre 1 ms of two-way time
  function position(w) {
    var v = A.seis.vol; if (!v) return null; var c = look(w), p = A.seis.wellAt(w) || c.pos; if (!p) return null;
    var a = Math.round(p[0]), b = Math.round(p[1]);
    return a >= 0 && b >= 0 && a < v.nIl && b < v.nXl ? [a, b] : null;
  }
  /* Everything that follows from the settings. */
  function model(well) {
    var w = well || A.well(); if (!w) return null; var c = look(w), dtc = curveOf(w, 'DT'), rhc = curveOf(w, 'RHOB');
    var out = { w: w, c: c, why: '' };
    if (!dtc) { out.why = 'dt'; return out; }
    var s = clean(A.get(w, '@DT'), slowFactor(dtc.unit), 35, 250), maxGap = w.unit === 'ft' ? 10 : 3, sb = bridge(s.data, w.depth, maxGap), rb = null, r = null;
    if (rhc) { r = clean(A.get(w, '@RHOB'), rhoFactor(rhc.unit), 1.2, 3.2); rb = bridge(r.data, w.depth, maxGap); }
    if (!rhc && !c.gardner) { out.why = 'rho'; return out; }
    var useLog = rhc && !c.gardner, cs = checkshot(w), top = 0; while (top < w.depth.length - 1 && sb.data[top] !== sb.data[top]) top++;
    var start = c.start === null ? guessStart(w, w.depth[top]) : c.start;
    var P = prepare({ depth: w.depth, dt: sb.data, rho: useLog ? rb.data : null, unit: w.unit, cs: cs, start: start });
    if (!P) { out.why = 'short'; return out; }
    var map = tieMap(c.points, c.shift), L = layers(P, map, c.dtf);
    out.P = P; out.map = map; out.L = L; out.cs = cs; out.start = start;
    out.clean = { filledS: sb.filled, badS: s.rejected, filledR: rb ? rb.filled : 0, badR: r ? r.rejected : 0, maxGap: maxGap, gardner: !useLog };
    out.dt = sb.data; out.rho = useLog ? rb.data : Float64Array.from(sb.data, gardner);
    // wavelet
    var pos = position(w), trace = data && pos && data.a === pos[0] && data.b === pos[1] && data.vol === A.seis.vol ? data.at[c.avg] : null;
    out.trace = trace; out.freq = c.freq || (trace ? data.peak : null) || 25; out.freqFrom = c.freq ? 'typed' : trace ? 'seismic' : 'assumed';
    var tied = L.t, range = [tied[0], tied[tied.length - 1]];
    out.range = range;
    out.win = c.win || [Math.ceil((range[0] + 20) / 10) * 10, Math.floor((range[1] - 20) / 10) * 10];
    var wav = null;
    if (c.wavelet === 'stat' && trace) {
      var key = data.key + '|' + c.dtf + '|' + out.win.join();
      if (data.statKey !== key) { data.statKey = key; data.stat = statWavelet(windowed(data.patch, out.win, trace), trace.dt, c.dtf, 100); }
      if (data.stat) { wav = data.stat.w; out.statPeak = data.stat.peak; out.statTraces = data.stat.traces; }
    }
    out.kind = wav ? 'stat' : 'ricker'; if (!wav) wav = ricker(out.freq, c.dtf);
    out.wav0 = wav; out.wav = rotate(wav, c.phase); out.syn = synthetic(L, out.wav);
    out.pol = (A.seis.state.file && A.seis.state.file.polarity) || 1;
    if (trace) {
      var signed = { t0: out.syn.t0, dt: out.syn.dt, v: out.syn.v.map(function (v) { return v * out.pol; }) };
      out.signed = signed;
      // a window that does not touch the logged times has nothing to compare
      var overlap = Math.min(out.win[1], range[1]) - Math.max(out.win[0], range[0]);
      out.eff = overlap >= 20 ? out.win : [0, 0]; out.r = overlap >= 20 ? corrAt(signed, trace, out.win[0], out.win[1], 0) : NaN;
    }
    return out;
  }
  function curveOf(w, role) { var name = w.roles[role]; return name ? A.curve(w, name) : null; }
  function windowed(patch, win, trace) { // the part of each patch trace in the window, at least 300 ms long
    var mid = (win[0] + win[1]) / 2, half = Math.max(150, (win[1] - win[0]) / 2), i0 = Math.max(0, Math.round((mid - half - trace.t0) / trace.dt)), i1 = Math.min(trace.v.length, Math.round((mid + half - trace.t0) / trace.dt));
    return patch.map(function (x) { return x.subarray(i0, i1); });
  }

  /* Traces around the well: the inline strip and an 11 x 11 patch. */
  function load() {
    var w = A.well(), v = A.seis.vol; if (!w || !v) return; var p = position(w); if (!p) return;
    var key = [v.name, v.size, p[0], p[1]].join('|'); if ((data && data.key === key && data.vol === v) || loading === key) return;
    loading = key; loadError = '';
    var strip = [], patch = [], i, j;
    for (i = -21; i <= 21; i++) strip.push([p[0], p[1] + i]);
    for (i = -5; i <= 5; i++) for (j = -5; j <= 5; j++) patch.push([p[0] + i, p[1] + j]);
    Promise.all([v.traces(strip), v.traces(patch), window.OHSegy.loud(v)]).then(function (res) {
      if (loading !== key) return; loading = '';
      var ns = v.ns, cut = function (buf, k) { return buf.subarray(k * ns, (k + 1) * ns); };
      var d = { key: key, vol: v, a: p[0], b: p[1], clip: res[2], at: {}, strip: strip.map(function (_, k) { return cut(res[0], k); }), patch: [] };
      patch.forEach(function (_, k) { var x = cut(res[1], k); if (x[0] === x[0]) d.patch.push(x); });
      [1, 3, 5].forEach(function (size) {
        var h = (size - 1) / 2, sum = new Float64Array(ns), n = new Uint16Array(ns);
        for (var a = -h; a <= h; a++) for (var b = -h; b <= h; b++) { var x = cut(res[1], (a + 5) * 11 + b + 5); for (var s = 0; s < ns; s++) if (x[s] === x[s]) { sum[s] += x[s]; n[s]++; } }
        d.at[size] = { t0: v.t0, dt: v.dt, v: Float64Array.from(sum, function (q, s) { return n[s] ? q / n[s] : NaN; }) };
      });
      var P = M && M.P, win = P ? [P.base[0], P.base[P.base.length - 1]] : [v.t0, v.time(ns - 1)];
      d.peak = peakFreq(windowed(d.patch, win, d.at[1]), v.dt);
      data = d; refresh();
    }).catch(function (e) { loadError = e.message; refresh(); }); // loading stays set, so this position is not read again and again
  }

  /* ---------- changes ---------- */
  /* The time-depth table other pages use: checkshot points outside the logs (moved with the tie) around the tied log times. */
  function table(m) {
    var P = m.P, t = m.L.t, out = [], n = P.depth.length, step = m.c.dtf * 2, last = -Infinity, i;
    var lowShift = t[0] - P.base[0], highShift = t[n - 1] - P.base[n - 1];
    if (m.cs) m.cs.forEach(function (p) { if (p[0] < P.depth[0]) { var tt = p[1] + lowShift; if (!out.length || tt > out[out.length - 1][1]) out.push([p[0], tt]); } });
    for (i = 0; i < n; i++) if (t[i] - last >= step || i === n - 1) { out.push([P.depth[i], t[i]]); last = t[i]; }
    if (m.cs) m.cs.forEach(function (p) { if (p[0] > P.depth[n - 1]) { var tt = p[1] + highShift; if (tt > out[out.length - 1][1]) out.push([p[0], tt]); } });
    return out.map(function (p) { return [+p[0].toFixed(3), +p[1].toFixed(3)]; });
  }
  function store(m) { // keep the result on the well
    var c = m.c; c.td = table(m); var hop = Math.max(1, Math.round(2 / m.syn.dt)); c.synth = { t0: +m.syn.t0.toFixed(3), dt: m.syn.dt * hop, v: Array.from(m.syn.v).filter(function (_, i) { return i % hop === 0; }).map(function (v) { return +(v * m.pol).toFixed(5); }), pol: m.pol }; // drawn on sections
    c.from = JSON.stringify(m.cs); // the checkshot this table was made with
    c.window = m.win; c.r = m.r === undefined || m.r !== m.r ? null : +m.r.toFixed(4);
  }
  /* A tie made with another checkshot is rebuilt, so other pages do not go on with the old times until this page is visited. */
  function retie(w, api) {
    var c = w.ext && w.ext.tie; if (!c || !c.td) return;
    var now = JSON.stringify(checkshot(w)); if (c.from === undefined) c.from = now; if (c.from === now) return;
    A = api; var m = model(w); if (m && m.P) store(m); else delete c.td;
  }
  function edit(fn, tying) { // a setting or the tie changed
    var w = A.well(), c = cfg(w); fn(c);
    var m = model(); if (m && m.P && (tying || c.td)) store(m);
    found = null; A.commit(); A.seis.emit('tie'); refresh();
  }
  function quick(fn) { var c = cfg(A.well()); fn(c); found = null; paint(); }
  function refresh() { if (visible) { A.redraw(); paint(); } }
  function removeTie() { edit(function (c) { c.shift = 0; c.points = []; delete c.td; c.r = null; }); first = null; A.say(checkshot(A.well()) ? 'Tie removed. Time comes from the checkshot again.' : 'Tie removed. This well has no checkshot, so other pages now have no time for it.'); }
  function setPolarity(p) { if (!A.seis.state.file) return; A.seis.state.file.polarity = p; A.store(); A.seis.emit('tie'); var w = A.well(); if (w.ext.tie && w.ext.tie.td) edit(function () {}); else refresh(); }
  function findBest() {
    var m = model(); if (!m || !m.trace) { A.say('Open the seismic first: there is nothing to match against.', true); return; }
    if (!(m.eff[1] - m.eff[0] >= 40)) { A.say('The window overlaps the logged times by less than 40 ms. Make it longer.', true); return; }
    var raw = bests(scan(m.syn, m.trace, m.eff, MAXLAG, 1));
    found = { id: m.w.id, b: raw, chance: chance(m.syn, m.trace, m.eff, MAXLAG, raw.best.r), eff: m.eff.slice(), shift: m.c.shift };
    refresh();
  }
  function applyFound(which) {
    var f = found; if (!f || f.id !== A.well().id) return; var b = which > 0 ? f.b.plus : f.b.minus;
    if (A.seis.state.file) { A.seis.state.file.polarity = which; A.store(); }
    edit(function (c) { c.shift = +(f.shift + b.lag).toFixed(1); c.win = f.eff; }, true); // the same window, so r is the one in the table
    found = f; A.say('Shift and polarity applied. Other pages now use this time-depth.'); refresh();
  }

  /* ---------- tie points ---------- */
  function snap(at, t) { // nearest peak or trough within 8 ms
    var best = null, step = .5;
    for (var x = t - 8; x <= t + 8; x += step) { var v = at(x), a = at(x - step), b = at(x + step); if ((v >= a && v > b) || (v <= a && v < b)) if (best === null || Math.abs(x - t) < Math.abs(best - t)) best = x; }
    return best === null ? t : best;
  }
  function pickTie(where, t) {
    var m = G.m;
    if (!first) {
      if (where !== 'syn') { A.say('Click an event on the synthetic first, then the same event on the seismic.', true); return; }
      first = { t: snap(function (x) { return sampleAt(m.syn, x); }, t) }; paint(); return;
    }
    if (where !== 'seis') { first = { t: snap(function (x) { return sampleAt(m.syn, x); }, t) }; paint(); return; }
    var to = snap(function (x) { return sampleAt({ t0: m.trace.t0, dt: m.trace.dt, v: m.trace.v }, x); }, t), base = m.map.inverse(first.t), pts = m.c.points.concat({ t: +base.toFixed(2), d: +(to - base - m.c.shift).toFixed(2) });
    if (!tieMap(pts, m.c.shift).monotonic) { A.say('That point would turn time upside down: it crosses another tie point. Nothing was added.', true); first = null; paint(); return; }
    first = null; picking = false; setBar();
    edit(function (c) { c.points = pts; }, true);
    var bad = tieCheck(pts, mdAt(model()), m.w.unit === 'ft' ? FT : 1).filter(function (q) { return q.warn; });
    A.say(bad.length ? 'Tie point added, but it needs a velocity change of ' + Math.round(bad[0].change) + '% (' + Math.round(bad[0].v) + ' m/s) between ' + Math.round(bad[0].from) + ' and ' + Math.round(bad[0].to) + ' ms. Check that you matched the right event.' : 'Tie point added.', bad.length > 0);
  }
  function mdAt(m) { return function (t) { return interp(m.P.base, m.P.depth, t); }; }

  /* ---------- files ---------- */
  function csv(head, rows) { return '\ufeff' + [head.join(',')].concat(rows.map(function (r) { return r.join(','); })).join('\r\n') + '\r\n'; }
  function saveTd() { var m = model(), w = m.w; A.download(w.name + '_time_depth.csv', csv(['MD_' + w.unit, 'TWT_ms', 'TVDSS_m_if_vertical'], table(m).map(function (p) { return [p[0], p[1], w.kb === null ? '' : (p[0] * (w.unit === 'ft' ? FT : 1) - w.kb).toFixed(2)]; })), 'text/csv'); }
  function saveSyn() {
    var m = model(), s = m.syn, step = A.seis.vol ? A.seis.vol.dt : 4, t0 = A.seis.vol ? A.seis.vol.t0 : 0, rows = [], k = Math.ceil((m.range[0] - t0) / step);
    for (var t = t0 + k * step; t <= m.range[1]; t += step) rows.push([+t.toFixed(3), (m.pol * sampleAt(s, t)).toFixed(6), m.trace ? sampleAt(m.trace, t).toPrecision(6) : '']);
    A.download(m.w.name + '_synthetic.csv', csv(['TWT_ms', 'synthetic', 'seismic_at_well'], rows), 'text/csv');
  }
  function saveWav() { var m = model(), h = (m.wav.length - 1) / 2; A.download(m.w.name + '_wavelet.csv', csv(['time_ms', 'amplitude'], Array.from(m.wav, function (v, i) { return [(i - h) * m.c.dtf, v.toFixed(6)]; })), 'text/csv'); }

  /* ---------- drawing ---------- */
  function text(g, t, x, y, color, align, font, room) { g.fillStyle = color || '#17202e'; g.textAlign = align || 'left'; g.font = font || '13px ' + A.D.FONT; if (room) g.fillText(t, x, y, room); else g.fillText(t, x, y); } // room squeezes a long label into its column
  function wiggle(g, val, x, half, t0, t1, Y, color, shift) { // val(t) in units of the half width; positive side filled
    var y0 = Math.max(Y.top, Y(t0 + (shift || 0))), y1 = Math.min(Y.bot, Y(t1 + (shift || 0))), pts = [];
    for (var y = y0; y <= y1; y++) { var v = val(Y.inv(y) - (shift || 0)); if (v !== v) v = 0; pts.push([x + half * Math.max(-2, Math.min(2, v)), y]); }
    if (pts.length < 2) return;
    g.save(); g.beginPath(); g.rect(x, Y.top, half * 2.2, Y.bot - Y.top); g.clip();
    g.beginPath(); g.moveTo(x, pts[0][1]); pts.forEach(function (p) { g.lineTo(p[0], p[1]); }); g.lineTo(x, pts[pts.length - 1][1]); g.closePath(); g.fillStyle = color; g.fill(); g.restore();
    g.beginPath(); pts.forEach(function (p, i) { i ? g.lineTo(p[0], p[1]) : g.moveTo(p[0], p[1]); }); g.strokeStyle = color; g.lineWidth = .9; g.stroke();
  }
  function logTrack(g, m, values, x, w, Y, color) {
    var t = m.L.t, lo = Infinity, hi = -Infinity, i;
    for (i = 0; i < values.length; i++) if (values[i] === values[i]) { if (values[i] < lo) lo = values[i]; if (values[i] > hi) hi = values[i]; }
    if (!(hi > lo)) return null;
    g.save(); g.beginPath(); g.rect(x, Y.top, w, Y.bot - Y.top); g.clip(); g.beginPath();
    var pen = false; for (i = 0; i < values.length; i++) { if (values[i] !== values[i]) { pen = false; continue; } var px = x + 3 + (w - 6) * (values[i] - lo) / (hi - lo), py = Y(t[i]); pen ? g.lineTo(px, py) : g.moveTo(px, py); pen = true; }
    g.strokeStyle = color; g.lineWidth = 1; g.stroke(); g.restore(); return [lo, hi];
  }
  function paint() {
    if (!visible || !canvas) return;
    var plate = canvas.parentNode, W = plate.clientWidth, H = plate.clientHeight; if (!W || !H) return;
    var dpr = window.devicePixelRatio || 1; canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
    var g = canvas.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, W, H); g.fillStyle = '#fff'; g.fillRect(0, 0, W, H);
    var m = model(); G = null; note.textContent = ''; note.hidden = true;
    if (!m || m.why) { message(m); return; }
    M = m;
    var vkey = m.w.id; if (!view || viewFor !== vkey) { viewFor = vkey; view = [m.range[0] - 80, m.range[1] + 80]; }
    var top = 52, bot = H - 8, Y = function (t) { return top + (t - view[0]) / (view[1] - view[0]) * (bot - top); }; Y.top = top; Y.bot = bot; Y.inv = function (y) { return view[0] + (y - top) / (bot - top) * (view[1] - view[0]); };
    // columns
    var axis = 96, zoneW = 4, rest = W - axis - zoneW - 8;
    var share = [['dt', 'Sonic', .09], ['rho', 'Density', .09], ['z', 'Impedance', .09], ['r', 'Reflectivity', .08], ['syn', 'Synthetic', .14], ['seis', 'Seismic at well', .14], ['sec', 'Inline through the well', .37]];
    var x = axis, col = {}; share.forEach(function (s) { col[s[0]] = { x: x, w: rest * s[2] - 6, label: s[1] }; x += rest * s[2]; });
    G = { m: m, Y: Y, col: col };
    // grid
    var step = A.D.nice(view[1] - view[0], (bot - top) / 50); g.lineWidth = 1;
    for (var t = Math.ceil(view[0] / step) * step; t <= view[1]; t += step) { var y = Math.round(Y(t)) + .5; g.strokeStyle = '#e4e7ee'; g.beginPath(); g.moveTo(axis - 4, y); g.lineTo(W, y); g.stroke(); text(g, Math.round(t) + '', 42, y + 4, '#17202e', 'right'); var md = m.map.inverse(t); if (md >= m.P.base[0] && md <= m.P.base[m.P.base.length - 1]) text(g, A.dep(mdAt(m)(md), 0), axis - 8, y + 4, '#5a6577', 'right'); }
    text(g, 'ms', 42, 20, '#5a6577', 'right'); text(g, 'MD ' + m.w.unit, axis - 8, 20, '#5a6577', 'right');
    // window
    var wy0 = Math.max(top, Y(m.win[0])), wy1 = Math.min(bot, Y(m.win[1]));
    if (wy1 > wy0) { g.fillStyle = 'rgba(255,217,26,.13)'; g.fillRect(col.syn.x, wy0, col.seis.x + col.seis.w - col.syn.x, wy1 - wy0); g.strokeStyle = '#a07c00'; g.setLineDash([4, 3]); [wy0, wy1].forEach(function (yy) { g.beginPath(); g.moveTo(col.syn.x, yy); g.lineTo(col.seis.x + col.seis.w, yy); g.stroke(); }); g.setLineDash([]); }
    Object.keys(col).forEach(function (k) { var c = col[k]; g.strokeStyle = '#aeb8c8'; g.beginPath(); g.moveTo(Math.round(c.x) - 2.5, 4); g.lineTo(Math.round(c.x) - 2.5, bot); g.stroke(); text(g, c.label, c.x + 2, 16, '#17202e', 'left', '600 14px ' + A.D.FONT, c.w - 2); });
    var head = function (c, t, y, color, font) { text(g, t, c.x + 2, y, color, 'left', font, c.w - 2); };
    // logs
    var i, P = m.P, i0 = P.i0, n = P.depth.length, dtv = m.dt.subarray(i0, i0 + n), rhov = m.rho.subarray(i0, i0 + n), rg;
    rg = logTrack(g, m, dtv, col.dt.x, col.dt.w, Y, '#7a00c2'); if (rg) { head(col.dt, Math.round(rg[0]) + ' to ' + Math.round(rg[1]), 32, '#7a00c2'); head(col.dt, 'us/ft', 45, '#7a00c2'); }
    rg = logTrack(g, m, rhov, col.rho.x, col.rho.w, Y, '#c00000'); if (rg) { head(col.rho, rg[0].toFixed(2) + ' to ' + rg[1].toFixed(2), 32, '#c00000'); head(col.rho, m.clean.gardner ? 'g/cc, Gardner' : 'g/cc', 45, m.clean.gardner ? '#7a5200' : '#c00000'); }
    var zz = m.L.z, zlo = Infinity, zhi = -Infinity, k; for (k = 0; k < zz.length; k++) { zlo = Math.min(zlo, zz[k]); zhi = Math.max(zhi, zz[k]); }
    g.save(); g.beginPath(); g.rect(col.z.x, top, col.z.w, bot - top); g.clip(); g.beginPath(); for (k = 0; k < zz.length; k++) { var px = col.z.x + 3 + (col.z.w - 6) * (zz[k] - zlo) / ((zhi - zlo) || 1), t0 = (m.L.k0 + k) * m.L.step; k ? g.lineTo(px, Y(t0)) : g.moveTo(px, Y(t0)); g.lineTo(px, Y(t0 + m.L.step)); } g.strokeStyle = '#17202e'; g.stroke(); g.restore();
    head(col.z, Math.round(zlo) + ' to ' + Math.round(zhi), 32, '#5a6577'); head(col.z, '(m/s)(g/cc)', 45, '#5a6577');
    var rr = m.L.r, rmax = 0; for (k = 0; k < rr.length; k++) rmax = Math.max(rmax, Math.abs(rr[k]));
    var mid = col.r.x + col.r.w / 2; g.strokeStyle = '#8b95a6'; g.beginPath(); g.moveTo(mid, top); g.lineTo(mid, bot); g.stroke();
    g.save(); g.beginPath(); g.rect(col.r.x, top, col.r.w, bot - top); g.clip(); g.strokeStyle = '#17202e'; g.beginPath(); for (k = 1; k < rr.length; k++) { var yr = Y((m.L.k0 + k) * m.L.step); g.moveTo(mid, yr); g.lineTo(mid + rr[k] / (rmax || 1) * (col.r.w / 2 - 3), yr); } g.stroke();
    if (pickZ !== null) { var py = Y(pickZ * m.L.step); g.strokeStyle = '#e600a9'; g.lineWidth = 2; g.beginPath(); g.moveTo(col.r.x, py); g.lineTo(col.r.x + col.r.w, py); g.stroke(); g.lineWidth = 1; } g.restore();
    head(col.r, '±' + rmax.toFixed(3), 32, '#5a6577'); head(col.r, 'click a spike', 45, '#5a6577');
    // synthetic: five copies, one scale
    var smax = 0; for (k = 0; k < m.syn.v.length; k++) smax = Math.max(smax, Math.abs(m.syn.v[k]));
    var synAt = function (t) { return m.pol * sampleAt(m.syn, t) / (smax || 1); }, send = m.syn.t0 + (m.syn.v.length - 1) * m.syn.dt;
    var sw = col.syn.w / 5; for (i = 0; i < 5; i++) wiggle(g, synAt, col.syn.x + sw * (i + .5), sw * .55, m.syn.t0, send, Y, SYN, preview);
    head(col.syn, m.pol > 0 ? 'impedance up = peak' : 'impedance up = trough', 32, '#5a6577'); head(col.syn, 'drag to shift', 45, '#5a6577');
    // wavelet inset
    var iw = Math.min(col.dt.w + col.rho.w, 150), ih = 62, ix = col.dt.x + 4, iy = bot - ih - 4, wh = (m.wav.length - 1) / 2;
    g.fillStyle = 'rgba(255,255,255,.95)'; g.fillRect(ix, iy, iw, ih); g.strokeStyle = '#aeb8c8'; g.strokeRect(ix + .5, iy + .5, iw, ih); g.beginPath(); g.moveTo(ix + iw / 2, iy + 3); g.lineTo(ix + iw / 2, iy + ih - 3); g.stroke();
    g.beginPath(); for (i = 0; i < m.wav.length; i++) { var wx = ix + 3 + (iw - 6) * i / (m.wav.length - 1), wy = iy + ih * .64 - m.wav[i] * ih * .42; i ? g.lineTo(wx, wy) : g.moveTo(wx, wy); } g.strokeStyle = SYN; g.lineWidth = 1.3; g.stroke(); g.lineWidth = 1;
    text(g, (m.kind === 'stat' ? 'From seismic, ' + m.statPeak + ' Hz' : 'Ricker ' + Math.round(m.freq) + ' Hz') + (m.c.phase ? ', ' + m.c.phase + '°' : ''), ix + 4, iy + 12, '#17202e', 'left', '12px ' + A.D.FONT); text(g, '±' + Math.round(wh * m.c.dtf) + ' ms', ix + iw - 4, iy + ih - 4, '#5a6577', 'right', '11px ' + A.D.FONT);
    // seismic
    var v = A.seis.vol;
    if (m.trace) {
      var clip = data.clip * 1.4, trAt = function (tr) { return function (t) { return t < tr.t0 || t > tr.t0 + (tr.v.length - 1) * tr.dt ? 0 : sampleAt(tr, t); }; };
      var at = trAt(m.trace), own = 0, s; for (s = Math.max(0, Math.floor((view[0] - m.trace.t0) / m.trace.dt)); s < m.trace.v.length && m.trace.t0 + s * m.trace.dt <= view[1]; s++) own = Math.max(own, Math.abs(m.trace.v[s]) || 0);
      var qw = col.seis.w / 5; for (i = 0; i < 5; i++) wiggle(g, function (t) { return at(t) / (own || 1); }, col.seis.x + qw * (i + .5), qw * .55, view[0], view[1], Y, '#17202e');
      head(col.seis, m.c.avg === 1 ? 'nearest trace, repeated' : 'mean of ' + m.c.avg + ' x ' + m.c.avg + ' traces', 32, '#5a6577'); head(col.seis, 'filled = positive', 45, '#5a6577');
      var cw = col.sec.w / 45, xs = col.sec.x;
      for (i = -20; i <= 23; i++) {
        var slot = i + 20;
        if (i >= 0 && i < 3) wiggle(g, synAt, xs + cw * slot, cw * .9, m.syn.t0, send, Y, SYN, preview);
        else { var off = i < 0 ? i : i - 2, tr = data.strip[off + 21]; if (tr && tr[0] === tr[0]) wiggle(g, (function (q) { return function (t) { return q(t) / clip; }; })(trAt({ t0: v.t0, dt: v.dt, v: tr })), xs + cw * slot, cw * .9, view[0], view[1], Y, '#17202e'); }
      }
      head(col.sec, 'IL ' + v.il(data.a) + ', XL ' + v.xl(data.b - 20) + ' to ' + v.xl(data.b + 21) + '. Well at XL ' + v.xl(data.b) + ' (orange).', 32, '#5a6577');
      head(col.sec, m.r === m.r ? 'r = ' + m.r.toFixed(2) + ' in the yellow window' : 'no r: the window misses the logs', 45, '#17202e', '600 13px ' + A.D.FONT);
    } else {
      var msg = !v ? (A.seis.state.file ? ['Open ' + A.seis.state.file.name + ' again to see the seismic.', 'Your picks are kept.'] : ['No seismic is open. The synthetic is ready;', 'open a SEG-Y file to compare it.']) : loadError ? ['The traces could not be read:', loadError] : !position(m.w) ? ['The well is not on this volume.', 'Type its inline and crossline in the panel.'] : ['Reading traces around the well...', ''];
      if (v) msg.forEach(function (s, j) { text(g, s, col.seis.x + 6, top + 60 + j * 18, '#17202e', 'left', '14px ' + A.D.FONT); });
      if (!v) { note.hidden = false; note.style.left = (col.seis.x + 6) + 'px'; note.style.top = (top + 60) + 'px'; openButtons(note); note.prepend(A.el('p', { text: msg.join(' '), style: 'margin:0 0 8px' })); }
    }
    // zones
    var toT = function (md) { var bt = md < P.depth[0] || md > P.depth[n - 1] ? null : interp(P.depth, P.base, md); return bt === null ? null : m.map(bt); };
    m.w.zones.forEach(function (z, j) { var tz = toT(z.top); if (tz === null || tz < view[0] || tz > view[1]) return; var yz = Math.round(Y(tz)) + .5, color = A.D.UNITS[j % 8]; g.strokeStyle = color; g.beginPath(); g.moveTo(axis, yz); g.lineTo(W, yz); g.stroke(); g.font = '600 12px ' + A.D.FONT; var tw = g.measureText(z.name).width + 6; g.fillStyle = 'rgba(255,255,255,.9)'; g.fillRect(col.dt.x + 1, yz - 14, tw, 13); text(g, z.name, col.dt.x + 4, yz - 4, color, 'left', '600 12px ' + A.D.FONT); });
    // tie points and the first half of a new one
    m.map.points.forEach(function (p) { var T = m.map(p.t); g.strokeStyle = '#e600a9'; g.lineWidth = 1.5; g.beginPath(); g.moveTo(col.syn.x, Y(T)); g.lineTo(col.seis.x + col.seis.w, Y(T)); g.stroke(); g.lineWidth = 1; g.fillStyle = '#e600a9'; g.fillRect(col.seis.x - 6, Y(T) - 3, 6, 6); });
    if (first) { g.strokeStyle = '#e600a9'; g.setLineDash([3, 3]); g.lineWidth = 2; g.beginPath(); g.moveTo(col.syn.x, Y(first.t)); g.lineTo(col.syn.x + col.syn.w, Y(first.t)); g.stroke(); g.setLineDash([]); g.lineWidth = 1; }
    if (preview) text(g, (preview > 0 ? '+' : '') + preview.toFixed(0) + ' ms', col.syn.x + col.syn.w - 2, top + 14, '#e600a9', 'right', '600 15px ' + A.D.FONT);
    if (picking) text(g, first ? 'Now click the same event on the seismic.' : 'Click an event (peak or trough) on the synthetic.', col.syn.x + 4, top + 14, '#e600a9', 'left', '600 14px ' + A.D.FONT);
    load();
  }
  function openButtons(into) {
    into.textContent = '';
    into.append(A.button('Open a SEG-Y file', function () { window.OHFiles.again(); }, 'b main'));
    if (window.OHPractice) into.append(' ', A.button('Use the practice volume', function () { window.OHPractice.start(A); }));
  }
  function message(m) {
    var W = canvas.parentNode.clientWidth; note.hidden = false; note.style.left = '24px'; note.style.top = '24px'; note.style.maxWidth = Math.min(520, W - 48) + 'px';
    var why = m && m.why, el = A.el;
    var say = why === 'dt' ? 'This well has no sonic curve, so no synthetic can be made. If the file has one under another name, pick it on the Curves page.' : why === 'rho' ? 'This well has no density curve. Density can be estimated from the sonic with the Gardner equation, rho = 0.23 V^0.25 (V in ft/s). That is an estimate, not a measurement.' : why === 'short' ? 'The sonic and density curves hardly overlap, so there is nothing to tie.' : 'Open a well first.';
    note.append(el('p', { text: say, style: 'margin:0 0 10px' }));
    if (why === 'dt') note.append(A.button('Go to Curves', function () { A.go('curves'); }, 'b main'));
    if (why === 'rho') note.append(A.button('Use the Gardner estimate', function () { edit(function (c) { c.gardner = true; }); }, 'b main'));
  }

  /* ---------- toolbar and mouse ---------- */
  function setBar() {
    bar.textContent = '';
    var w = A.well(), c = w ? look(w) : null, el = A.el;
    var pickB = A.button(picking ? 'Cancel tie point' : 'Add tie point', function () { if (!M || !M.trace) { A.say('Tie points need the seismic: open it first.', true); return; } picking = !picking; first = null; setBar(); paint(); }); pickB.setAttribute('aria-pressed', picking);
    bar.append(A.button('Find best shift (±' + MAXLAG + ' ms)', findBest, 'b main'), pickB,
      A.button('Undo tie point', function () { if (!c || !c.points.length) { A.say('There is no tie point to take back.'); return; } edit(function (q) { q.points = q.points.slice(0, -1); }, true); }),
      A.button('Shift back to 0', function () { edit(function (q) { q.shift = 0; }, true); }),
      A.button('Remove tie', removeTie),
      A.button('Fit logs', function () { view = null; paint(); }),
      el('span', { text: 'Scroll to zoom in time. Drag the orange synthetic to shift it, drag elsewhere to move up and down.' }));
  }
  function whereX(x) { if (!G) return ''; var c = G.col; if (x >= c.syn.x && x <= c.syn.x + c.syn.w) return 'syn'; if (x >= c.seis.x && x <= c.seis.x + c.seis.w) return 'seis'; if (x >= c.r.x && x <= c.r.x + c.r.w) return 'r'; if (x >= c.sec.x && x <= c.sec.x + c.sec.w) { var slot = Math.round((x - c.sec.x) / (c.sec.w / 45) - .5); return slot >= 20 && slot < 23 ? 'syn' : 'seis'; } return 'other'; }
  function down(e) {
    if (!G) return; var b = canvas.getBoundingClientRect(), x = e.clientX - b.left, y = e.clientY - b.top, where = whereX(x), t = G.Y.inv(y);
    if (picking) { if (y > G.Y.top) pickTie(where, t); return; }
    canvas.setPointerCapture(e.pointerId);
    drag = { y: y, where: where, view: view.slice(), moved: false, per: (view[1] - view[0]) / (G.Y.bot - G.Y.top) };
  }
  function move(e) {
    if (!G) return; var b = canvas.getBoundingClientRect(), y = e.clientY - b.top;
    if (!drag) { canvas.style.cursor = picking ? 'crosshair' : whereX(e.clientX - b.left) === 'syn' ? 'ns-resize' : whereX(e.clientX - b.left) === 'r' ? 'pointer' : 'grab'; return; }
    var d = y - drag.y; if (Math.abs(d) > 3) drag.moved = true; if (!drag.moved) return;
    if (drag.where === 'syn') preview = Math.round(d * drag.per); else view = [drag.view[0] - d * drag.per, drag.view[1] - d * drag.per];
    paint();
  }
  function up() {
    if (!drag) return; var d = drag; drag = null;
    if (d.moved && d.where === 'syn' && preview) { var p = preview; preview = 0; edit(function (c) { c.shift = +(c.shift + p).toFixed(1); }, true); return; }
    preview = 0;
    if (!d.moved && d.where === 'r' && G) { var t = G.Y.inv(d.y), L = G.m.L, k0 = Math.round(t / L.step) - L.k0, best = -1, bv = -1, reach = Math.max(1, Math.round(6 * d.per / L.step)); for (var k = Math.max(1, k0 - reach); k <= Math.min(L.r.length - 1, k0 + reach); k++) if (Math.abs(L.r[k]) > bv) { bv = Math.abs(L.r[k]); best = k; } if (best > 0) { pickZ = L.k0 + best; refresh(); } }
  }
  function wheel(e) {
    if (!G) return; e.preventDefault(); var t = G.Y.inv(e.clientY - canvas.getBoundingClientRect().top), f = e.deltaY > 0 ? 1.15 : 1 / 1.15, span = Math.max(60, Math.min(6000, (view[1] - view[0]) * f)), q = (t - view[0]) / (view[1] - view[0]);
    view = [t - q * span, t + (1 - q) * span]; paint();
  }

  /* ---------- side panel ---------- */
  function miniPlot(pts, o) { // a line against x, with marks
    var cv = A.el('canvas', { role: 'img', 'aria-label': o.label, style: 'display:block;width:100%;height:130px' + (o.onPick ? ';cursor:pointer' : '') });
    function draw() {
      var W = cv.clientWidth || 320, H = 130, dpr = window.devicePixelRatio || 1; cv.width = W * dpr; cv.height = H * dpr; var g = cv.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0);
      var x0 = pts[0][0], x1 = pts[pts.length - 1][0], X = function (v) { return 30 + (W - 36) * (v - x0) / (x1 - x0); }, Y = function (v) { return 6 + (H - 32) * (1 - v) / 2; };
      g.strokeStyle = '#d5dae3'; [-1, -.5, 0, .5, 1].forEach(function (v) { g.beginPath(); g.moveTo(30, Math.round(Y(v)) + .5); g.lineTo(W - 6, Math.round(Y(v)) + .5); g.stroke(); text(g, v + '', 26, Y(v) + 4, '#5a6577', 'right', '11px ' + A.D.FONT); });
      [x0, x0 / 2, 0, x1 / 2, x1].forEach(function (v, i) { text(g, Math.round(v) + '', X(v), H - 14, '#5a6577', i === 0 ? 'left' : i === 4 ? 'right' : 'center', '11px ' + A.D.FONT); });
      text(g, o.label, W / 2, H - 2, '#5a6577', 'center', '11px ' + A.D.FONT);
      g.beginPath(); pts.forEach(function (p, i) { i ? g.lineTo(X(p[0]), Y(p[1] || 0)) : g.moveTo(X(p[0]), Y(p[1] || 0)); }); g.strokeStyle = '#17202e'; g.lineWidth = 1.4; g.stroke();
      g.strokeStyle = '#e600a9'; g.beginPath(); g.moveTo(X(o.at), 6); g.lineTo(X(o.at), H - 26); g.stroke();
    }
    if (o.onPick) cv.onclick = function (e) { var b = cv.getBoundingClientRect(), x0 = pts[0][0], x1 = pts[pts.length - 1][0]; o.onPick(x0 + (x1 - x0) * Math.max(0, Math.min(1, (e.clientX - b.left - 30) / (b.width - 36)))); };
    requestAnimationFrame(draw); return cv;
  }
  function panelDraw(panel, api) {
    A = api; var el = A.el, w = A.well(), add = function () { for (var i = 0; i < arguments.length; i++) [].concat(arguments[i]).forEach(function (n) { if (n) panel.append(n); }); };
    var p = function (t, cls) { return el('p', { class: cls || 'plotnote', text: t }); };
    add(A.heading('Well tie', 'Make a trace from the sonic and density logs, then slide it until it matches the seismic at the well.'));
    var m = model(); M = m && !m.why ? m : null;
    if (!m || m.why) { add(p(m && m.why === 'rho' ? 'This well has no density curve. See the choice in the middle of the page.' : 'The synthetic needs a sonic curve and a density curve (or an estimate of density).', 'lead')); if (visible) requestAnimationFrame(paint); return; }
    var c = m.c, P = m.P, u = ' ' + w.unit, num = function (value, step, set) { var v = null, i = A.numIn(value, step, function (x) { v = x; }, function () { if (v !== null) { var y = v; v = null; set(y); } }); i.addEventListener('keydown', function (e) { if (e.key === 'ArrowUp' || e.key === 'ArrowDown') { var y = v; v = null; set(y); } }); return i; };

    // correlation first: it is what the student is after
    add(el('h4', { text: 'Match in the window' }));
    if (m.trace && m.r === m.r) {
      var len = m.eff[1] - m.eff[0], waves = len / (2000 / (m.kind === 'stat' ? m.statPeak || m.freq : m.freq));
      add(el('h2', { text: 'r = ' + m.r.toFixed(2) }), p(Math.round(m.eff[0]) + ' to ' + Math.round(m.eff[1]) + ' ms: ' + Math.round(len) + ' ms, about ' + waves.toFixed(1) + ' wavelet lengths (one length taken as two periods of the peak frequency).'),
        p(waves < 5 ? 'This window is short. A high r in so few wavelet lengths can easily be chance.' : 'r says how alike the two traces are, not that the depth of each event is right.', waves < 5 ? 'plotnote no' : 'plotnote'));
    } else add(p(m.trace ? 'The window hardly overlaps the logged times, so there is no r.' : 'No r yet: the seismic at the well is not loaded.'));
    if (m.win[0] < m.range[0] - 10 || m.win[1] > m.range[1] + 10) add(p('Part of the window lies outside the logged times (' + Math.round(m.range[0]) + ' to ' + Math.round(m.range[1]) + ' ms). There the synthetic is only the tail of the wavelet.', 'plotnote no'));
    add(el('div', { class: 'f' }, [el('label', { text: 'Window from, to (ms)' }), el('div', { style: 'display:flex;gap:6px' }, [num(m.win[0], 10, function (v) { if (v < m.win[1]) edit(function (q) { q.win = [v, m.win[1]]; }); }), num(m.win[1], 10, function (v) { if (v > m.win[0]) edit(function (q) { q.win = [m.win[0], v]; }); })])]));
    Array.prototype.forEach.call(panel.lastChild.querySelectorAll('input'), function (i, k) { i.style.width = '80px'; i.setAttribute('aria-label', k ? 'Window end in ms' : 'Window start in ms'); });
    if (c.win) add(el('div', { class: 'row' }, A.button('Window back to the logs', function () { edit(function (q) { q.win = null; }); }, 'link')));
    if (found && found.id === w.id) {
      var line = function (which) { var b = which > 0 ? found.b.plus : found.b.minus, s = found.shift + b.lag; return el('tr', {}, [el('td', { text: which > 0 ? 'Impedance up = peak' : 'Impedance up = trough' }), el('td', { text: (s > 0 ? '+' : '') + s.toFixed(0) + ' ms' }), el('td', { text: b.r.toFixed(2) }), el('td', {}, A.button('Use', function () { applyFound(which); }))]); };
      add(el('table', {}, [el('thead', {}, el('tr', {}, ['Polarity', 'Total shift', 'r', ''].map(function (t) { return el('th', { text: t }); }))), el('tbody', {}, [line(1), line(-1)])]));
      var ch = found.chance, ob = found.b.best;
      add(p('"Use" sets both the shift and the polarity of the whole project.' + (Math.abs(found.b.plus.r - found.b.minus.r) < .08 ? ' The two polarities are nearly equal, so this data does not decide the polarity.' : '') + (Math.abs(ob.lag) >= MAXLAG ? ' The best shift is at the edge of the search, so it is not a real peak.' : '')));
      if (ch.n) add(p('Chance check: the same search was run at ' + ch.n + ' places in this trace where the answer must be wrong. ' + (ch.asGood ? ch.asGood + ' of them ' + (ch.asGood > 1 ? 'reach' : 'reaches') + ' r = ' + ob.r.toFixed(2) + ' or more, so this match could be chance.' : 'None reaches r = ' + ob.r.toFixed(2) + ' (the highest is ' + ch.top.toFixed(2) + ').' + (ch.top > ob.r - .05 ? ' That is very close, so treat this match with care.' : '')), ch.asGood > ch.n * .1 ? 'plotnote no' : 'plotnote'));
    }
    if (m.trace && m.r === m.r) {
      add(el('h4', { text: 'Correlation against extra shift' }), miniPlot(scan(m.signed, m.trace, m.eff, MAXLAG, 2), { label: 'extra shift (ms), positive is down. Click to use.', at: 0, onPick: function (l) { edit(function (q) { q.shift = +(q.shift + Math.round(l)).toFixed(1); }, true); } }));
      // a rotated wavelet is cos(deg) * itself + sin(deg) * itself turned 90, so two convolutions give every phase
      var ph = [], s0 = synthetic(m.L, m.wav0), s90 = synthetic(m.L, rotate(m.wav0, 90));
      for (var d = -180; d <= 180; d += 15) { var cd = Math.cos(d * Math.PI / 180), sd = Math.sin(d * Math.PI / 180); ph.push([d, m.pol * corrAt({ t0: s0.t0, dt: s0.dt, v: s0.v.map(function (v, k) { return cd * v + sd * s90.v[k]; }) }, m.trace, m.eff[0], m.eff[1], 0)]); }
      add(el('h4', { text: 'Correlation against wavelet phase' }), miniPlot(ph, { label: 'phase rotation (degrees). Click to use.', at: c.phase, onPick: function (v) { edit(function (q) { q.phase = Math.round(v / 15) * 15; }); } }), p('Phase and shift can make up for each other. Do not choose a large rotation just because r goes up.'));
    }

    add(el('h4', { text: 'Wavelet' }));
    add(A.choose('Wavelet', [['ricker', 'Ricker'], ['stat', 'From the seismic (zero phase)']], c.wavelet, function (v) { edit(function (q) { q.wavelet = v; }); }));
    if (c.wavelet === 'ricker' || m.kind === 'ricker') add(A.field('Peak frequency', 'Hz', num(Math.round(m.freq), 1, function (v) { if (v >= 5 && v <= 90) edit(function (q) { q.freq = v; }); })), p(m.freqFrom === 'typed' ? 'Typed by you.' : m.freqFrom === 'seismic' ? 'Taken from the spectrum of the traces around the well.' : 'Assumption: 25 Hz, until the seismic is open.'));
    if (c.wavelet === 'stat') add(p(m.kind === 'stat' ? 'From the autocorrelation of ' + m.statTraces + ' traces around the well. It assumes the reflectivity has no preferred frequency and the wavelet has zero phase.' : 'Needs the seismic. A Ricker wavelet is used until it is open.'));
    var slider = el('input', { type: 'range', min: -180, max: 180, step: 5, value: c.phase, 'aria-label': 'Phase rotation in degrees' }), out = el('span', { text: c.phase + '°' });
    slider.oninput = function () { out.textContent = slider.value + '°'; quick(function (q) { q.phase = +slider.value; }); }; slider.onchange = function () { edit(function (q) { q.phase = +slider.value; }); };
    add(el('div', { class: 'f' }, [el('label', { text: 'Phase rotation' }), el('div', { style: 'display:flex;gap:6px;align-items:center' }, [slider, out])]));
    add(A.choose('Polarity (project)', [['1', 'Impedance up = peak'], ['-1', 'Impedance up = trough']], String(m.pol), function (v) { setPolarity(+v); }));
    add(A.choose('Time step for logs', [['1', '1 ms'], ['0.5', '0.5 ms']], String(c.dtf), function (v) { edit(function (q) { q.dtf = +v; }); }));
    add(A.choose('Seismic at well', [['1', 'Nearest trace'], ['3', 'Mean of 3 x 3'], ['5', 'Mean of 5 x 5']], String(c.avg), function (v) { edit(function (q) { q.avg = +v; }); }));
    var v = A.seis.vol;
    if (v) {
      var at = A.seis.wellAt(w), pos = position(w);
      if (pos) add(p('Well at inline ' + v.il(pos[0]) + ', crossline ' + v.xl(pos[1]) + (at ? ' from its X and Y.' : ' as typed.') + (w.calc.TVDSS ? ' The hole has a survey, but one trace position is used.' : ' Assumption: the well is vertical.')));
      if (!at) {
        var il = c.pos ? v.il(c.pos[0]) : NaN, xl = c.pos ? v.xl(c.pos[1]) : NaN, setPos = function () { if (il === il && xl === xl) edit(function (q) { q.pos = [v.aOf(il), v.bOf(xl)]; }); };
        add(p('The well or the volume has no usable X and Y. Type where the well is:'), A.field('Inline', '', num(il, 1, function (x) { il = x; setPos(); })), A.field('Crossline', '', num(xl, 1, function (x) { xl = x; setPos(); })));
      } else if (!pos) add(p('The X and Y of this well are outside the seismic volume.', 'plotnote no'));
    } else {
      add(p(A.seis.state.file ? 'Open ' + A.seis.state.file.name + ' again to see the seismic. Your picks are kept.' : 'Open a SEG-Y file to compare the synthetic with the seismic.'));
    }

    add(el('h4', { text: 'Time and depth' }));
    if (P.drift) {
      var used = P.drift.used;
      if (used.length) { var lo = Math.min.apply(null, used.map(function (q) { return q.d; })), hi = Math.max.apply(null, used.map(function (q) { return q.d; })); add(p('Sonic integrated, then corrected to pass through ' + used.length + ' checkshot points between ' + A.dep(P.depth[0], 0) + ' and ' + A.dep(P.depth[P.depth.length - 1], 0) + u + '. The correction (drift) changes by ' + (hi - lo).toFixed(1) + ' ms over them.')); }
      else add(p('No checkshot point lies inside the logged depths. Only the start time comes from the checkshot, so the times are less certain.', 'plotnote no'));
    } else {
      add(p('No checkshot for this well, so time comes from the sonic alone and the start time is up to you. Add a checkshot on the Depth page if you have one.'));
      add(p('The logs start at ' + A.dep(P.depth[0], 0) + u + ' MD.'), A.field('Time there', 'ms', num(Math.round(m.start), 5, function (x) { edit(function (q) { q.start = x; }); })));
      if (c.start === null) add(p('Assumption: ' + Math.round(m.start) + ' ms comes from a guessed average velocity of 2000 m/s from time 0 to the top of the logs. Shift it to fit the seismic.', 'plotnote no'));
    }
    add(A.field('Seismic time 0 is at', 'm above sea level', num(A.seis.datum(), 10, function (x) { A.seis.state.ext.datum = isFinite(x) ? x : 0; A.seis.emit('datum'); edit(function () {}); })), p('0 for a marine survey. On land the header or the processing report gives it as the datum.'));
    if (c.shift || c.points.length) add(p('Applied: bulk shift ' + (c.shift > 0 ? '+' : '') + c.shift + ' ms' + (c.points.length ? ' and ' + c.points.length + ' tie point' + (c.points.length > 1 ? 's' : '') : '') + '.'));
    if (c.points.length > 1) tieCheck(c.points, mdAt(m), w.unit === 'ft' ? FT : 1).forEach(function (q) { add(p(Math.round(q.from + c.shift) + ' to ' + Math.round(q.to + c.shift) + ' ms: velocity changed by ' + (q.change > 0 ? '+' : '') + q.change.toFixed(1) + '% to ' + Math.round(q.v) + ' m/s on average.' + (q.warn ? ' That is more than a sonic log is usually wrong by. Check the tie point.' : ''), q.warn ? 'plotnote no' : 'plotnote')); });
    if (!c.td) add(el('div', { class: 'row' }, A.button('Use this time-depth on other pages', function () { edit(function () {}, true); }, 'b main')), p(m.cs ? 'Until then other pages use the checkshot.' : 'Until then other pages have no time for this well.'));
    else add(p('Other pages now use this time-depth.'));

    add(el('h4', { text: 'Logs used' }), p('Sonic: ' + w.roles.DT + '. ' + m.clean.filledS + ' samples filled in gaps up to ' + m.clean.maxGap + u + ', ' + m.clean.badS + ' values outside 35 to 250 us/ft removed.' + (P.longS ? ' ' + P.longS + ' samples lie in longer gaps: a straight line is used there, so do not trust those depths.' : '')));
    add(p(m.clean.gardner ? 'Density: estimated with Gardner, rho = 0.23 V^0.25 (V in ft/s). This is an estimate, not a measurement.' : 'Density: ' + w.roles.RHOB + '. ' + m.clean.filledR + ' samples filled, ' + m.clean.badR + ' values outside 1.2 to 3.2 g/cc removed.' + (P.longZ > P.longS ? ' ' + (P.longZ - P.longS) + ' samples in longer gaps were bridged by a straight line in impedance, so there are no reflections from those depths.' : '')));
    if (curveOf(w, 'RHOB')) add(el('label', { class: 'check' }, [el('input', { type: 'checkbox', checked: c.gardner, onchange: function () { var on = this.checked; edit(function (q) { q.gardner = on; }); } }), 'Use the Gardner estimate instead of the density log']));

    // worked example
    var L = m.L, k = pickZ === null ? -1 : pickZ - L.k0;
    if (k < 1 || k >= L.r.length) { var bv = -1; for (var j = 1; j < L.r.length; j++) { var tj = (L.k0 + j) * L.step; if (tj >= m.win[0] && tj <= m.win[1] && Math.abs(L.r[j]) > bv) { bv = Math.abs(L.r[j]); k = j; } } }
    if (k >= 1) {
      var t = (L.k0 + k) * L.step, z1 = L.z[k - 1], z2 = L.z[k], r1 = L.rho[k - 1], r2 = L.rho[k], md = mdAt(m)(m.map.inverse(t));
      add(el('div', { class: 'work' }, [el('b', { text: 'Worked at ' + A.dep(md, 1) + u + ', ' + t.toFixed(1) + ' ms' }),
        el('p', { text: 'above: V = ' + Math.round(z1 / r1) + ' m/s, rho = ' + r1.toFixed(3) + ' g/cc, Z = ' + Math.round(z1) }),
        el('p', { text: 'below: V = ' + Math.round(z2 / r2) + ' m/s, rho = ' + r2.toFixed(3) + ' g/cc, Z = ' + Math.round(z2) }),
        el('p', { text: 'R = (' + Math.round(z2) + ' − ' + Math.round(z1) + ') / (' + Math.round(z2) + ' + ' + Math.round(z1) + ') = ' + L.r[k].toFixed(4) }),
        el('p', { class: 't plotnote', text: 'Z is averaged over ' + L.step + ' ms each side; V is Z / rho. ' + (L.r[k] > 0 ? 'Impedance goes up.' : 'Impedance goes down.') + ' Click another spike in the Reflectivity column.' })]));
    }

    if (w.zones.length) {
      add(el('h4', { text: 'Tops: time before and after the tie' }), el('table', {}, [el('thead', {}, el('tr', {}, ['Top', 'MD ' + w.unit, m.cs ? 'Checkshot ms' : 'Sonic ms', 'Tied ms', 'Change'].map(function (s) { return el('th', { text: s }); }))), el('tbody', {}, w.zones.map(function (z) {
        var inside = z.top >= P.depth[0] && z.top <= P.depth[P.depth.length - 1], bt = inside ? interp(P.depth, P.base, z.top) : NaN, csT = m.cs && z.top >= m.cs[0][0] && z.top <= m.cs[m.cs.length - 1][0] ? interp(m.cs.map(function (q) { return q[0]; }), m.cs.map(function (q) { return q[1]; }), z.top) : NaN, before = m.cs ? csT : bt, after = inside ? m.map(bt) : NaN;
        return el('tr', {}, [z.name, A.dep(z.top, 0), before === before ? before.toFixed(1) : '', after === after ? after.toFixed(1) : 'no log', before === before && after === after ? (after - before > 0 ? '+' : '') + (after - before).toFixed(1) : ''].map(function (s) { return el('td', { text: s }); }));
      }))]));
    }
    add(el('h4', { text: 'Save' }), el('div', { class: 'row' }, [A.button('Time-depth table', saveTd), A.button('Synthetic (CSV)', saveSyn), A.button('Wavelet (CSV)', saveWav)]));
    if (visible) requestAnimationFrame(function () { paint(); });
  }

  window.OHPages = window.OHPages || {};
  window.OHPages.tie = {
    label: 'Well tie', bare: true,
    compute: retie,
    draw: panelDraw,
    stage: function (b, api) {
      A = api; box = b; var el = A.el;
      bar = el('div', { class: 'sbar' }); canvas = el('canvas', { role: 'img', 'aria-label': 'Logs, synthetic trace and seismic against two-way time' }); note = el('div', { style: 'position:absolute;z-index:1;max-width:320px;background:#fff;border:1px solid #aeb8c8;padding:10px 12px' });
      note.hidden = true; box.append(bar, el('div', { class: 'plate' }, [canvas, note]));
      canvas.onpointerdown = down; canvas.onpointermove = move; canvas.onpointerup = up; canvas.onpointercancel = function () { drag = null; preview = 0; paint(); };
      canvas.addEventListener('wheel', wheel, { passive: false });
      if (!listening) { listening = true; A.seis.on(function (what) { if (what === 'volume' || what === 'project') { data = null; loading = ''; found = null; } if (what !== 'tie' && visible) refresh(); }); document.addEventListener('keydown', function (e) { if (e.key === 'Escape' && visible && picking) { picking = false; first = null; setBar(); paint(); } }); }
    },
    onShow: function (api) {
      A = api; var w = A.well(), m;
      if (visible && G && G.m.w !== w) { picking = false; first = null; pickZ = null; found = null; }
      var was = visible; visible = true; setBar(); paint();
      m = model(); if (m && m.P && m.c.td) { var fresh = table(m); if (JSON.stringify(fresh) !== JSON.stringify(m.c.td)) { store(m); A.store(); A.seis.emit('tie'); } } // settings or curves changed elsewhere
      if (!was) A.redraw();
    },
    onHide: function () { visible = false; picking = false; first = null; }
  };
})();
