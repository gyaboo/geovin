/* Drawing: log tracks and crossplots on a canvas. Knows nothing about the page. */
(function () {
  'use strict';
  var FONT = 'Bahnschrift, "DIN Alternate", "Roboto Condensed", "Arial Narrow", sans-serif';
  // ColorBrewer YlOrRd: pale is clean, dark red is shaly
  var RAMP = [[255, 255, 204], [255, 237, 160], [254, 217, 118], [254, 178, 76], [253, 141, 60], [252, 78, 42], [227, 26, 28], [189, 0, 38], [128, 0, 38]], LUT = [];
  for (var q = 0; q <= 100; q++) { var a0 = q / 100 * 8, b0 = Math.min(7, Math.floor(a0)); LUT.push('rgb(' + [0, 1, 2].map(function (c) { return Math.round(RAMP[b0][c] + (RAMP[b0 + 1][c] - RAMP[b0][c]) * (a0 - b0)); }) + ')'); }
  function ramp(t) { return LUT[Math.round(100 * Math.max(0, Math.min(1, t)))]; }
  var VOL = { shale: '#9a9488', rock: '#ffe873', water: '#7db8ea', hc: '#1c9a1c' }, PAYC = { pay: '#1c9a1c', res: '#f3dc7a', none: '#fff' }, SAND = '#fff04d', SHALE = '#aaa497', PASS = '#33425c';
  var UNITS = ['#0f8b8d', '#c8553d', '#7a4fb5', '#3b74c4', '#a07c00', '#b0417d', '#4c7a34', '#5a6577'];

  function frac(v, c) { return c.log ? Math.log(v / c.min) / Math.log(c.max / c.min) : (v - c.min) / (c.max - c.min); }
  function nice(span, target) { var r = span / target, p = Math.pow(10, Math.floor(Math.log10(r))), m = r / p; return (m > 5 ? 10 : m > 2 ? 5 : m > 1 ? 2 : 1) * p; }
  function find(d, v) { var lo = 0, hi = d.length; while (lo < hi) { var m = (lo + hi) >> 1; if (d[m] < v) lo = m + 1; else hi = m; } return lo; }
  function near(d, v) { var i = find(d, v); return i > 0 && (i >= d.length || v - d[i - 1] < d[i] - v) ? i - 1 : Math.min(i, d.length - 1); }

  /* Value of a curve on every pixel row: the mean when zoomed out, a straight line between samples when zoomed in. */
  function rows(v, data) {
    var d = v.depth, out = new Float64Array(Math.ceil(v.h)).fill(NaN), st = v.step, j = find(d, v.top);
    for (var y = 0; y < out.length; y++) {
      var a = v.top + y / v.ppu, b = a + 1 / v.ppu, s = 0, n = 0;
      while (j < d.length && d[j] < a) j++;
      for (var k = j; k < d.length && d[k] < b; k++) if (!isNaN(data[k])) { s += data[k]; n++; }
      if (n) out[y] = s / n;
      else if (j > 0 && j < d.length && d[j] - d[j - 1] < 2.5 * st) out[y] = data[j - 1] + (data[j] - data[j - 1]) * (a - d[j - 1]) / (d[j] - d[j - 1]);
    }
    return out;
  }

  function line(g, v, data, c, x, w) {
    var d = v.depth, i0 = Math.max(0, find(d, v.top) - 1), i1 = Math.min(d.length, find(d, v.top + v.h / v.ppu) + 1), dense = v.step * v.ppu < .6, pen = false, i, y, u;
    g.beginPath();
    function px(val) { u = frac(val, c); return x + w * Math.max(-.02, Math.min(1.02, u)); }
    if (dense) {
      var row = -1, lo, hi, last;
      var flush = function () { if (row < 0 || lo === undefined) return; var a = px(lo), b = px(hi); if (Math.abs(a - last) > Math.abs(b - last)) { var t = a; a = b; b = t; } pen ? g.lineTo(a, row) : g.moveTo(a, row); g.lineTo(b, row + .5); last = b; pen = true; };
      for (i = i0; i < i1; i++) { y = Math.floor((d[i] - v.top) * v.ppu); if (y !== row) { flush(); if (lo === undefined || (i && d[i] - d[i - 1] > 3 * v.step)) pen = false; row = y; lo = hi = undefined; } if (!isNaN(data[i]) && !(c.log && data[i] <= 0)) { if (lo === undefined) lo = hi = data[i]; else { if (data[i] < lo) lo = data[i]; if (data[i] > hi) hi = data[i]; } } }
      flush();
    } else for (i = i0; i < i1; i++) {
      if (isNaN(data[i]) || (c.log && data[i] <= 0)) { pen = false; continue; }
      if (i && d[i] - d[i - 1] > 3 * v.step) pen = false;
      y = (d[i] - v.top) * v.ppu; pen ? g.lineTo(px(data[i]), y) : g.moveTo(px(data[i]), y); pen = true;
    }
    g.strokeStyle = c.color; g.lineWidth = (c.lw || 1.5) * (dense ? .7 : 1); g.lineJoin = 'round'; g.setLineDash(c.dash ? [5, 3] : []); g.stroke(); g.setLineDash([]);
  }

  function grid(g, v, t, x, w) {
    var st = nice(v.h / v.ppu, v.h / 70), end = v.top + v.h / v.ppu, z, y, k, i;
    g.lineWidth = 1; g.strokeStyle = '#e9ecf1';
    g.beginPath(); for (z = Math.ceil(v.top / (st / 5)) * st / 5; z < end; z += st / 5) { y = Math.round((z - v.top) * v.ppu) + .5; g.moveTo(x, y); g.lineTo(x + w, y); } g.stroke();
    g.strokeStyle = '#a3aab6'; g.beginPath(); for (z = Math.ceil(v.top / st) * st; z < end; z += st) { y = Math.round((z - v.top) * v.ppu) + .5; g.moveTo(x, y); g.lineTo(x + w, y); } g.stroke();
    var c = t.curves && t.curves[0]; if (!c) return;
    if (c.log) {
      var lo = Math.min(c.min, c.max), hi = Math.max(c.min, c.max);
      for (k = Math.floor(Math.log10(lo)); k <= Math.log10(hi); k++) for (i = 1; i < 10; i++) { var val = i * Math.pow(10, k); if (val <= lo * 1.001 || val >= hi * .999) continue; g.strokeStyle = i === 1 ? '#aaaeb8' : '#e0e3ea'; g.beginPath(); g.moveTo(x + w * frac(val, c), 0); g.lineTo(x + w * frac(val, c), v.h); g.stroke(); }
    } else { g.strokeStyle = '#d3d7df'; g.beginPath(); for (i = 1; i < 5; i++) { g.moveTo(Math.round(x + w * i / 5) + .5, 0); g.lineTo(Math.round(x + w * i / 5) + .5, v.h); } g.stroke(); }
  }

  function passes(v, d, i) { var o = new Float64Array(d.length); for (var k = 0; k < d.length; k++) { var p = v.cut(k); o[k] = isNaN(d[k]) ? NaN : (i === 1 ? d[k] >= p.cP : d[k] <= (i ? p.cS : p.cV)) ? 1 : 0; } return o; }

  /* v: {depth, step, top, ppu, h, get(ref), calc, zones, core, scope, cut(i), list, facies}. Tracks: [{t, x, w}]. */
  function tracks(g, v, list) {
    list.forEach(function (o) {
      var t = o.t, x = o.x, w = o.w, y, k, a;
      g.save(); g.beginPath(); g.rect(x, 0, w, v.h); g.clip(); g.fillStyle = '#fff'; g.fillRect(x, 0, w, v.h);
      if (t.type === 'depth') {
        var st = nice(v.h / v.ppu, v.h / 70), dec = st < 1 ? 1 : 0, z; g.font = '14px ' + FONT; g.textAlign = 'center'; g.textBaseline = 'middle'; g.strokeStyle = '#17202e'; g.lineWidth = 1;
        g.beginPath(); if (w > 54) for (z = Math.ceil(v.top / (st / 5)) * st / 5; z < v.top + v.h / v.ppu; z += st / 5) { y = Math.round((z - v.top) * v.ppu) + .5; k = Math.abs(z / st - Math.round(z / st)) < .01 ? 7 : 3; g.moveTo(x, y); g.lineTo(x + k, y); g.moveTo(x + w, y); g.lineTo(x + w - k, y); } g.stroke(); g.fillStyle = '#17202e';
        for (var zz = Math.ceil(Math.max(v.top, v.depth[0]) / st) * st, zl = Math.min(v.top + v.h / v.ppu, v.depth[v.depth.length - 1]); zz <= zl; zz += st) { y = (zz - v.top) * v.ppu; if (y > 8 && y < v.h - 8) g.fillText(zz.toLocaleString('en-US', { minimumFractionDigits: dec, maximumFractionDigits: dec }), x + w / 2, y); }
      } else if (t.type === 'zone') {
        v.zones.forEach(function (r, i) {
          var a = (r.top - v.top) * v.ppu, b = (r.base - v.top) * v.ppu; if (b < 0 || a > v.h) return;
          g.fillStyle = r.color || UNITS[i % 8]; g.fillRect(x, a, w, b - a); if (i === v.scope) { g.strokeStyle = '#17202e'; g.lineWidth = 3; g.strokeRect(x + 1.5, Math.max(1.5, a + 1.5), w - 3, Math.min(v.h, b) - Math.max(0, a) - 3); }
          var ya = Math.max(0, a), yb = Math.min(v.h, b); if (yb - ya < 15) return;
          g.save(); g.beginPath(); g.rect(x, ya, w, yb - ya); g.clip(); g.translate(x + w / 2, (ya + yb) / 2); g.fillStyle = '#fff'; g.font = '600 14px ' + FONT; g.textAlign = 'center'; g.textBaseline = 'middle';
          if (g.measureText(r.name).width > w - 6) g.rotate(-Math.PI / 2); if (yb - ya > g.measureText(r.name).width + 4 || g.measureText(r.name).width <= w - 6) g.fillText(r.name, 0, 0); g.restore();
        });
      } else if (t.type === 'pay') {
        // Three thin strips say which cutoffs pass; the wide bar is the verdict.
        var P = rows(v, v.calc.PAY), R = rows(v, v.calc.RES), B = rows(v, v.calc.BAD), full = w > 50 && v.cut, bx = full ? x + 27 : x;
        if (full) [v.calc.VSH, v.calc.PHIE, v.calc.SW].forEach(function (d, i) { var q = rows(v, passes(v, d, i)); g.fillStyle = PASS; for (y = 0; y < q.length; y++) if (q[y] >= .5) g.fillRect(x + 3 + i * 8, y, 6, 1); });
        for (y = 0; y < P.length; y++) { g.fillStyle = P[y] >= .5 ? PAYC.pay : R[y] >= .5 ? PAYC.res : isNaN(R[y]) ? '#eef0f4' : '#fff'; g.fillRect(bx, y, x + w - bx, 1); if (B[y] > 0) { g.fillStyle = '#222'; g.fillRect(x + w - 4, y, 4, 1); } }
        if (full) { g.fillStyle = '#c9ced8'; g.fillRect(bx - 1, 0, 1, v.h); }
        if (full && v.list) { g.font = '600 13px ' + FONT; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillStyle = '#fff'; v.list.forEach(function (r) { var a = (r.top - v.top) * v.ppu, b = (r.base - v.top) * v.ppu; if (b - a > 17 && b > 0 && a < v.h && r.pay > .8 * (r.base - r.top)) g.fillText(r.pay < 100 ? r.pay.toFixed(1) : r.pay.toFixed(0), bx + (x + w - bx) / 2, Math.max(9, Math.min(v.h - 9, (a + b) / 2))); }); }
      } else if (t.type === 'facies') {
        var F = v.calc.FACIES, lg = {}, i0 = Math.max(0, find(v.depth, v.top) - 1), i1 = Math.min(v.depth.length, find(v.depth, v.top + v.h / v.ppu) + 1); (v.facies || []).forEach(function (q) { lg[q.id] = q.color; });
        if (F) for (var last = -1, fi = i0; fi < i1; fi++) { var ya0 = Math.floor((v.depth[fi] - v.step / 2 - v.top) * v.ppu), yb0 = Math.ceil((v.depth[fi] + v.step / 2 - v.top) * v.ppu); if (ya0 === last && yb0 - ya0 < 2) continue; last = ya0; if (lg[F[fi]]) { g.fillStyle = lg[F[fi]]; g.fillRect(x, ya0, w, yb0 - ya0); } }
      } else if (t.type === 'volume') {
        var V = rows(v, v.calc.VSH), E = rows(v, v.calc.PHIE), S = rows(v, v.calc.SW);
        for (y = 0; y < V.length; y++) {
          if (isNaN(V[y]) || isNaN(E[y])) continue;
          var e = Math.min(1, E[y]), sh = Math.min(V[y], 1 - e), sw = isNaN(S[y]) ? 1 : S[y], x1 = x + w * sh, x2 = x + w * (1 - e), x3 = x2 + w * e * (1 - sw);
          g.fillStyle = VOL.shale; g.fillRect(x, y, x1 - x, 1); g.fillStyle = VOL.rock; g.fillRect(x1, y, x2 - x1, 1); g.fillStyle = VOL.hc; g.fillRect(x2, y, x3 - x2, 1); g.fillStyle = VOL.water; g.fillRect(x3, y, x + w - x3, 1);
        }
      } else {
        var sets = t.curves.map(function (c) { return v.get(c.c); });
        t.curves.forEach(function (c, i) {
          var A = sets[i], nxt = t.curves[i + 1], N = sets[i + 1]; if (!A || !c.fill) return; a = rows(v, A);
          var b = (c.fill === 'cross' || c.fill === 'above') && N ? rows(v, N) : null;
          for (y = 0; y < a.length; y++) {
            if (isNaN(a[y])) continue;
            var f = Math.max(0, Math.min(1, frac(a[y], c)));
            if (c.fill === 'ramp') { g.fillStyle = ramp(c.max > c.min ? f : 1 - f); g.fillRect(x + w * f, y, w * (1 - f), 1); }
            else if (b) { if (isNaN(b[y])) continue; var h = Math.max(0, Math.min(1, frac(b[y], nxt))); if (c.fill === 'above') { if (f <= h) continue; g.fillStyle = PAYC.pay; g.globalAlpha = .55; } else g.fillStyle = f < h ? SAND : SHALE; g.fillRect(x + w * Math.min(f, h), y, w * Math.abs(f - h), 1); g.globalAlpha = 1; }
            else if (c.fill === 'left' || c.fill === 'right') { g.globalAlpha = .35; g.fillStyle = c.color; c.fill === 'left' ? g.fillRect(x, y, w * f, 1) : g.fillRect(x + w * f, y, w * (1 - f), 1); g.globalAlpha = 1; }
          }
        });
        grid(g, v, t, x, w);
        t.curves.forEach(function (c, i) { if (sets[i]) line(g, v, sets[i], c, x, w); });
        if (v.core) t.curves.forEach(function (c) {
          k = { '=PHIE': 'por', '=PHIT': 'por', '=PERM': 'k', '=SW': 'sw' }[c.c]; if (!k) return;
          v.core.forEach(function (r) { var yy = (r.d - v.top) * v.ppu; if (isNaN(r[k]) || yy < -4 || yy > v.h + 4 || (c.log && r[k] <= 0)) return; g.beginPath(); g.arc(x + w * Math.max(0, Math.min(1, frac(r[k], c))), yy, v.ppu * v.step < 1.5 ? 2.2 : 3.2, 0, 7); g.fillStyle = '#fff'; g.fill(); g.lineWidth = v.ppu * v.step < 1.5 ? 1 : 1.4; g.strokeStyle = '#000'; g.stroke(); });
        });
      }
      if (t.type === 'volume') grid(g, v, {}, x, 0);
      if (t.type !== 'depth' && t.type !== 'zone') v.zones.forEach(function (r, i) { g.strokeStyle = r.color || UNITS[i % 8]; g.lineWidth = 1.5; g.setLineDash([6, 4]); [r.top, r.base].forEach(function (z) { var yy = Math.round((z - v.top) * v.ppu) + .5; g.beginPath(); g.moveTo(x, yy); g.lineTo(x + w, yy); g.stroke(); }); g.setLineDash([]); });
      g.restore(); g.fillStyle = '#8b95a6'; g.fillRect(x + w, 0, 1, v.h);
    });
  }

  /* The header a printed log carries: name and unit over a sample of the line, with its two ends. */
  function head(g, x, y, w, o) { // o: {name, unit, c}
    g.textBaseline = 'middle'; g.textAlign = 'center'; g.fillStyle = o.c.color; g.font = '14px ' + FONT; g.fillText(o.name + (o.unit ? '  ' + o.unit : ''), x + w / 2, y + 9, w - 6);
    g.fillStyle = '#5a6577'; g.font = '13px ' + FONT; g.textAlign = 'left'; g.fillText(fmt(o.c.min), x + 4, y + 23); g.textAlign = 'right'; g.fillText(fmt(o.c.max), x + w - 4, y + 23);
    var a = x + 8 + g.measureText(fmt(o.c.min)).width, b = x + w - 8 - g.measureText(fmt(o.c.max)).width; g.strokeStyle = o.c.color; g.lineWidth = 2; g.setLineDash(o.c.dash ? [6, 4] : []); g.beginPath(); g.moveTo(a, y + 23); g.lineTo(b, y + 23); g.stroke(); g.setLineDash([]);
  }

  /* ---------- crossplots ---------- */
  function fmt(v) { return v >= 1000 ? v.toLocaleString('en-US') : +v.toPrecision(3) + ''; }
  function plot(cv, o) {
    var dpr = window.devicePixelRatio || 1, W = cv.clientWidth, H = cv.clientHeight, g = cv.getContext('2d'), m = { l: 51, r: 17, t: 8, b: 38 };
    if (cv.width !== Math.round(W * dpr) || cv.height !== Math.round(H * dpr)) { cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr); }
    g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, W, H);
    var pw, ph = H - m.t - m.b;
    function X(v) { return m.l + pw * frac(v, o.x); } function Y(v) { return m.t + ph * (1 - frac(v, o.y)); }
    function inv(ax, f) { return ax.log ? ax.min * Math.pow(ax.max / ax.min, f) : ax.min + (ax.max - ax.min) * f; }
    g.font = '13px ' + FONT; g.lineWidth = 1;
    function ticks(ax) { var out = [], lo = Math.min(ax.min, ax.max), hi = Math.max(ax.min, ax.max), k, i; if (ax.log) { for (k = Math.floor(Math.log10(lo) + 1e-9); k <= Math.log10(hi) + 1e-9; k++) for (i = 1; i < 10; i++) { var v = i * Math.pow(10, k); if (v >= lo * .999 && v <= hi * 1.001) out.push([v, i === 1]); } } else { var s = nice(hi - lo, 5); for (k = Math.ceil(lo / s - 1e-9); k * s <= hi + 1e-9; k++) out.push([+(k * s).toFixed(6), true]); } return out; }
    if (!o.hist) ticks(o.y).forEach(function (t) { if (t[1]) m.l = Math.max(m.l, Math.ceil(g.measureText(fmt(t[0])).width) + 25); }); pw = W - m.l - m.r; // room for long numbers
    ticks(o.x).forEach(function (t) { var x = Math.round(X(t[0])) + .5; g.strokeStyle = t[1] ? '#c9ced8' : '#eceef3'; g.beginPath(); g.moveTo(x, m.t); g.lineTo(x, m.t + ph); g.stroke(); if (t[1]) { g.fillStyle = '#5a6577'; g.textAlign = 'center'; g.textBaseline = 'top'; g.fillText(fmt(t[0]), x, m.t + ph + 4); } });
    if (!o.hist) ticks(o.y).forEach(function (t) { var y = Math.round(Y(t[0])) + .5; g.strokeStyle = t[1] ? '#c9ced8' : '#eceef3'; g.beginPath(); g.moveTo(m.l, y); g.lineTo(m.l + pw, y); g.stroke(); if (t[1]) { g.fillStyle = '#5a6577'; g.textAlign = 'right'; g.textBaseline = 'middle'; g.fillText(fmt(t[0]), m.l - 5, y); } });
    g.fillStyle = '#17202e'; g.textAlign = 'center'; g.textBaseline = 'bottom'; g.fillText(o.x.label, m.l + pw / 2, H - 1);
    g.save(); g.translate(9, m.t + ph / 2); g.rotate(-Math.PI / 2); g.textBaseline = 'middle'; g.fillText(o.y.label, 0, 0); g.restore();
    g.save(); g.beginPath(); g.rect(m.l, m.t, pw, ph); g.clip();
    if (o.hist) {
      var n = 60, bins = new Float64Array(n), top = 0; o.hist.forEach(function (v) { var b = Math.floor(n * frac(v, o.x)); if (b >= 0 && b < n) top = Math.max(top, ++bins[b]); });
      for (var b = 0; b < n; b++) { g.fillStyle = o.binColor ? o.binColor((b + .5) / n) : '#5b84b1'; var hh = ph * .96 * bins[b] / (top || 1); g.fillRect(m.l + pw * b / n + .5, m.t + ph - hh, pw / n - 1, hh); if (bins[b]) { g.strokeStyle = 'rgba(23,32,46,.35)'; g.strokeRect(m.l + pw * b / n + .5, m.t + ph - hh, pw / n - 1, hh); } }
    }
    var size = o.pts && o.pts.length > 4000 ? 2 : 3;
    if (o.pts) [0, 1].forEach(function (pass) { o.pts.forEach(function (i) { var a = o.x.data[i], b = o.y.data[i]; if (isNaN(a) || isNaN(b)) return; var on = o.sel && o.sel[i]; if (pass !== (on ? 1 : 0)) return; g.fillStyle = on ? '#e600a9' : o.color(i); g.globalAlpha = on ? 1 : o.sel ? .25 : .75; var s = on ? 4 : size; g.fillRect(X(a) - s / 2, Y(b) - s / 2, s, s); }); }); g.globalAlpha = 1;
    (o.dots || []).forEach(function (p) { if (isNaN(p.x) || isNaN(p.y)) return; g.beginPath(); g.arc(X(p.x), Y(p.y), 3.6, 0, 7); g.fillStyle = p.color || '#fff'; g.fill(); g.strokeStyle = '#000'; g.stroke(); });
    if (o.over) o.over(g, X, Y, FONT);
    (o.handles || []).forEach(function (h) {
      g.strokeStyle = h.color; g.lineWidth = 2; g.beginPath(); if (h.axis === 'x') { g.moveTo(X(h.v), m.t); g.lineTo(X(h.v), m.t + ph); } else if (h.axis === 'y') { g.moveTo(m.l, Y(h.v)); g.lineTo(m.l + pw, Y(h.v)); } g.stroke();
      if (h.axis === 'xy') { g.beginPath(); g.arc(X(h.v[0]), Y(h.v[1]), 7, 0, 7); g.fillStyle = h.color; g.fill(); g.strokeStyle = '#fff'; g.stroke(); }
      if (h.label) { g.font = '600 13px ' + FONT; var tw = g.measureText(h.label).width + 8, lx = h.axis === 'y' ? m.l + pw - tw : X(h.axis === 'xy' ? h.v[0] : h.v) + (h.axis === 'xy' ? 10 : 0), ly = h.axis === 'x' ? m.t + (h.low ? 20 : 0) : Y(h.axis === 'xy' ? h.v[1] : h.v) - (h.axis === 'xy' ? 9 : 18); if (lx + tw > m.l + pw) lx -= tw + (h.axis === 'xy' ? 20 : 0); g.fillStyle = h.color; g.fillRect(lx, ly, tw, 18); g.fillStyle = '#fff'; g.textAlign = 'left'; g.textBaseline = 'middle'; g.fillText(h.label, lx + 4, ly + 9.5); }
    });
    if (o.mark >= 0 && o.pts) { var a = o.x.data[o.mark], c = o.y.data[o.mark]; if (!isNaN(a) && !isNaN(c)) { g.lineWidth = 2; g.strokeStyle = '#000'; g.beginPath(); g.arc(X(a), Y(c), 6, 0, 7); g.stroke(); g.strokeStyle = '#ffd91a'; g.beginPath(); g.arc(X(a), Y(c), 7.6, 0, 7); g.stroke(); } }
    if (o.box) { g.setLineDash([4, 3]); g.strokeStyle = '#e600a9'; g.lineWidth = 1.5; g.strokeRect(o.box[0], o.box[1], o.box[2] - o.box[0], o.box[3] - o.box[1]); g.setLineDash([]); }
    g.restore(); g.strokeStyle = '#8b95a6'; g.lineWidth = 1; g.strokeRect(m.l + .5, m.t + .5, pw - 1, ph - 1);
    return { X: X, Y: Y, ix: function (px) { return inv(o.x, Math.max(0, Math.min(1, (px - m.l) / pw))); }, iy: function (py) { return inv(o.y, Math.max(0, Math.min(1, 1 - (py - m.t) / ph))); } };
  }

  window.OHDraw = { FONT: FONT, ramp: ramp, VOL: VOL, PAYC: PAYC, SAND: SAND, SHALE: SHALE, PASS: PASS, head: head, UNITS: UNITS, frac: frac, nice: nice, find: find, near: near, tracks: tracks, plot: plot, fmt: fmt, rows: rows };
})();
