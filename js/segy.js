/* SEG-Y files of any size. Only the bytes that are needed are read, so a file of several GB opens at once.
   A volume is {name, ns, dt, t0, nIl, nXl, il0, xl0, ilStep, xlStep, is3d, xy, toLine, index, trace, section, loadCube}. */
(function (root) {
  'use strict';
  var BYTES = { 1: 4, 2: 4, 3: 2, 5: 4, 8: 1 }, POW = new Float64Array(128);
  for (var q = 0; q < 128; q++) POW[q] = Math.pow(16, q - 64) / 16777216;
  function ascii(b) { // EBCDIC or ASCII text header
    if (b[0] !== 0xC3 && !(b[0] === 0x4D && b[1] === 0x4D)) return String.fromCharCode.apply(null, b);
    var hi = { 0x40: ' ', 0x4B: '.', 0x4D: '(', 0x4E: '+', 0x5D: ')', 0x60: '-', 0x61: '/', 0x6B: ',', 0x6D: '_', 0x7A: ':', 0x7E: '=', 0x5C: '*', 0x7B: '#', 0x7D: "'", 0x50: '&', 0x4C: '<', 0x6E: '>' }, o = '';
    for (var i = 0; i < b.length; i++) { var c = b[i], n = c & 15, h = c >> 4; o += hi[c] || (n >= 1 && n <= 9 && h === 12 ? String.fromCharCode(64 + n) : n >= 1 && n <= 9 && h === 13 ? String.fromCharCode(73 + n) : n >= 2 && n <= 9 && h === 14 ? String.fromCharCode(81 + n) : h === 15 && n < 10 ? String(n) : n >= 1 && n <= 9 && h === 8 ? String.fromCharCode(96 + n) : n >= 1 && n <= 9 && h === 9 ? String.fromCharCode(105 + n) : n >= 2 && n <= 9 && h === 10 ? String.fromCharCode(113 + n) : ' '); }
    return o;
  }
  function decode(dv, at, ns, fmt, le, out, o) {
    var i, v;
    if (fmt === 1) for (i = 0; i < ns; i++, at += 4) { v = dv.getUint32(at, le); out[o + i] = (v >>> 31 ? -1 : 1) * (v & 0xffffff) * POW[(v >>> 24) & 127]; }
    else if (fmt === 5) for (i = 0; i < ns; i++, at += 4) out[o + i] = dv.getFloat32(at, le);
    else if (fmt === 2) for (i = 0; i < ns; i++, at += 4) out[o + i] = dv.getInt32(at, le);
    else if (fmt === 3) for (i = 0; i < ns; i++, at += 2) out[o + i] = dv.getInt16(at, le);
    else for (i = 0; i < ns; i++, at++) out[o + i] = dv.getInt8(at);
  }
  // Where inline and crossline numbers are usually kept: [inline byte, crossline byte, x byte, y byte]
  var PLACES = [[189, 193, 181, 185], [189, 193, 73, 77], [17, 13, 73, 77], [9, 21, 73, 77], [9, 21, 181, 185], [5, 21, 181, 185], [9, 13, 73, 77], [5, 21, 73, 77]];

  /* file: anything with size and slice(a, b).arrayBuffer(). want: {il, xl, x, y} header bytes when the guess is wrong. */
  async function open(file, onProgress, want) {
    var buf = function (a, b) { return file.slice(a, b).arrayBuffer(); };
    if (file.size < 3840) throw new Error('This file is too short to be SEG-Y.');
    var head = new Uint8Array(await buf(0, 3600)), hv = new DataView(head.buffer), le = false, fmt = hv.getInt16(3224);
    if (!BYTES[fmt]) { le = true; fmt = hv.getInt16(3224, true); }
    if (!BYTES[fmt]) throw new Error('This does not look like SEG-Y: the sample format code is ' + hv.getInt16(3224) + '. Codes 1, 2, 3, 5 and 8 can be read.');
    var ext = hv.getInt16(3504, le);
    if (ext < 0) { // as many extended headers as it takes, the last one carries the end stanza
      for (ext = 1; ; ext++) { if (ext > 100 || 3600 + ext * 3200 > file.size) throw new Error('The file says it has extended text headers but their end is not marked.'); if (ascii(new Uint8Array(await buf(3600 + (ext - 1) * 3200, 3600 + ext * 3200))).indexOf('EndText') >= 0) break; }
    }
    var first = 3600 + (ext <= 100 ? ext * 3200 : 0), ns = hv.getUint16(3220, le), us = hv.getUint16(3216, le), t1 = new DataView(await buf(first, first + 240));
    if (!ns) ns = t1.getUint16(114, le); if (!us) us = t1.getUint16(116, le);
    if (!ns || !us) throw new Error('The file does not say how many samples a trace has, or how far apart they are.');
    var len = 240 + ns * BYTES[fmt], n = Math.floor((file.size - first) / len), i, k;
    if (n < 1) throw new Error('The file holds no complete trace.');
    var hdr = async function (k) { return new DataView(await buf(first + k * len, first + k * len + 240)); };
    var g = function (h, b) { return h.getInt32(b - 1, le); };
    // look at traces spread over the file to find which bytes hold the grid
    var ks = [0, 1, 2]; for (i = 1; i < 60; i++) ks.push(Math.round((n - 1) * i / 59)); ks = ks.filter(function (v, j, a) { return v < n && a.indexOf(v) === j; });
    var hs = await Promise.all(ks.map(hdr)), place = null, geom = null, tries = want ? [[want.il, want.xl, want.x, want.y]] : PLACES;
    async function test(p) {
      var a = g(hs[0], p[0]), b = g(hs[0], p[1]), a1 = g(hs[1] || hs[0], p[0]), b1 = g(hs[1] || hs[0], p[1]), z = hs[hs.length - 1];
      if (n < 4 || (a1 === a) === (b1 === b)) return null; // one number has to stay while the other steps
      var fast = a1 === a ? 1 : 0, sb = p[1 - fast], fb = p[fast], s0 = g(hs[0], sb), lo = 1, hi = n; // first trace where the slow number changes
      while (lo < hi) { var m = (lo + hi) >> 1; if (g(await hdr(m), sb) === s0) lo = m + 1; else hi = m; }
      var nf = lo, nsl = n / nf; if (nf < 2 || nsl !== Math.floor(nsl) || nsl < 2) return null;
      var fs = g(hs[1], fb) - g(hs[0], fb), ss = g(await hdr(nf), sb) - s0;
      for (var j = 0; j < ks.length; j++) if (g(hs[j], sb) !== s0 + ss * Math.floor(ks[j] / nf) || g(hs[j], fb) !== g(hs[0], fb) + fs * (ks[j] % nf)) return null;
      return fast ? { ilFast: false, nIl: nsl, nXl: nf, il0: a, xl0: b, ilStep: ss, xlStep: fs } : { ilFast: true, nIl: nf, nXl: nsl, il0: a, xl0: b, ilStep: fs, xlStep: ss };
    }
    for (i = 0; i < tries.length && !geom; i++) { geom = await test(tries[i]); if (geom) place = tries[i]; }
    var map = null;
    if (!geom && n > 3) { // irregular grid: read every trace header once
      var p = null; tries.some(function (t) { var A = {}, B = {}; hs.forEach(function (h) { A[g(h, t[0])] = 1; B[g(h, t[1])] = 1; }); if (Object.keys(A).length > 1 && Object.keys(B).length > 1) { p = t; return true; } });
      if (p) {
        var A = new Int32Array(n), B = new Int32Array(n), block = Math.max(1, Math.floor(16e6 / len));
        for (k = 0; k < n; k += block) { var e = Math.min(n, k + block), dv = new DataView(await buf(first + k * len, first + (e - 1) * len + 240)); for (i = k; i < e; i++) { A[i] = dv.getInt32((i - k) * len + p[0] - 1, le); B[i] = dv.getInt32((i - k) * len + p[1] - 1, le); } if (onProgress) onProgress(e / n, 'Reading trace positions'); }
        var axis = function (V) { var u = Array.from(new Set(V)).sort(function (a, b) { return a - b; }), st = Infinity; for (var j = 1; j < u.length; j++) st = Math.min(st, u[j] - u[j - 1]); return { a: u[0], st: st === Infinity ? 1 : st, n: st === Infinity ? 1 : Math.round((u[u.length - 1] - u[0]) / st) + 1 }; }, a1 = axis(A), b1 = axis(B);
        if (a1.n > 1 && b1.n > 1 && a1.n * b1.n < 12 * n) { place = p; geom = { nIl: a1.n, nXl: b1.n, il0: a1.a, xl0: b1.a, ilStep: a1.st, xlStep: b1.st }; map = new Int32Array(a1.n * b1.n).fill(-1); for (i = 0; i < n; i++) map[(A[i] - a1.a) / a1.st * b1.n + (B[i] - b1.a) / b1.st] = i; }
      }
    }
    var line2d = !geom; if (line2d) { geom = { nIl: 1, nXl: n, il0: 1, xl0: 1, ilStep: 1, xlStep: 1, ilFast: false }; place = want ? tries[0] : [189, 193, 181, 185]; }
    var idx = function (a, b) { if (a < 0 || b < 0 || a >= geom.nIl || b >= geom.nXl) return -1; return map ? map[a * geom.nXl + b] : geom.ilFast ? b * geom.nIl + a : a * geom.nXl + b; };
    var scale = function (h) { var s = h.getInt16(70, le); return s > 0 ? s : s < 0 ? -1 / s : 1; };
    var pos = function (h, p) { var s = scale(h); return [g(h, p[2]) * s, g(h, p[3]) * s]; };
    // position of the grid from three corners
    var corner = async function (a, b) { var k = idx(a, b); if (k < 0) return null; var h = await hdr(k), c = pos(h, place); if (!c[0] && !c[1]) c = pos(h, [0, 0, place[2] === 73 ? 181 : 73, place[3] === 77 ? 185 : 77]); return c; };
    var c0 = await corner(0, 0), cx = await corner(0, geom.nXl - 1), ci = geom.nIl > 1 ? await corner(geom.nIl - 1, 0) : null, G = null;
    if (map && !(c0 && cx && ci)) { // corners are empty: fit a plane through known traces
      var pts = []; for (i = 0; i < map.length; i += Math.max(1, Math.floor(map.length / 400))) if (map[i] >= 0) pts.push([Math.floor(i / geom.nXl), i % geom.nXl, pos(await hdr(map[i]), place)]); var f = plane(pts); if (f) { c0 = f(0, 0); cx = f(0, geom.nXl - 1); ci = f(geom.nIl - 1, 0); }
    }
    if (c0 && cx && (c0[0] || c0[1])) { var ux = [(cx[0] - c0[0]) / (geom.nXl - 1), (cx[1] - c0[1]) / (geom.nXl - 1)], ui = ci ? [(ci[0] - c0[0]) / (geom.nIl - 1), (ci[1] - c0[1]) / (geom.nIl - 1)] : [-ux[1], ux[0]], det = ui[0] * ux[1] - ui[1] * ux[0]; if (Math.abs(det) > 1e-9) G = { c: c0, ui: ui, ux: ux, det: det }; }
    var vol = {
      file: file, want: want || null, name: file.name || 'seismic', size: file.size, ns: ns, dt: us / 1000, t0: hs[0].getInt16(108, le), fmt: fmt, n: n, is3d: !line2d, text: ascii(head.subarray(0, 3200)), bytes: { il: place[0], xl: place[1], x: place[2], y: place[3] },
      nIl: geom.nIl, nXl: geom.nXl, il0: geom.il0, xl0: geom.xl0, ilStep: geom.ilStep, xlStep: geom.xlStep, index: idx
    };
    grid(vol, G);
    var read = async function (list) { // traces by file order; neighbours are read in one go
      var out = new Float32Array(list.length * ns).fill(NaN), jobs = [], j = 0;
      while (j < list.length) { if (list[j] < 0) { j++; continue; } var e = j + 1; while (e < list.length && list[e] === list[e - 1] + 1 && (e - j) * len < 32e6) e++; jobs.push([j, e]); j = e; }
      for (var z = 0; z < jobs.length; z += 64) await Promise.all(jobs.slice(z, z + 64).map(async function (r) { var dv = new DataView(await buf(first + list[r[0]] * len, first + (list[r[0]] + r[1] - r[0]) * len)); for (var t = r[0]; t < r[1]; t++) decode(dv, (t - r[0]) * len + 240, ns, fmt, le, out, t * ns); }));
      return out;
    };
    vol.trace = function (a, b) { return read([idx(a, b)]); };
    vol.traces = function (list) { return read(list.map(function (p) { return idx(p[0], p[1]); })); };
    /* Whole cube between two times as one byte per sample (clip = the amplitude stored as 127). */
    vol.loadCube = async function (tA, tB, progress) {
      var s0 = Math.max(0, Math.round((tA - vol.t0) / vol.dt)), s1 = Math.min(ns, Math.round((tB - vol.t0) / vol.dt) + 1), m = s1 - s0, need = vol.nIl * vol.nXl * m; if (m < 2) throw new Error('The time window is empty.'); if (need > 1.5e9) throw new Error('That window needs ' + Math.round(need / 1e6) + ' MB of memory. Choose a shorter one.');
      var clip = await loud(vol), data = new Int8Array(need), back = null, tmp = new Float32Array(ns), block = Math.max(1, Math.floor(24e6 / len)); if (map) { back = new Int32Array(n).fill(-1); for (var c = 0; c < map.length; c++) if (map[c] >= 0) back[map[c]] = c; }
      for (var k = 0; k < n; k += block) { var e = Math.min(n, k + block), dv = new DataView(await buf(first + k * len, first + e * len)); for (var t = k; t < e; t++) { decode(dv, (t - k) * len + 240, ns, fmt, le, tmp, 0); var cell = back ? back[t] : geom.ilFast ? (t % geom.nIl) * geom.nXl + Math.floor(t / geom.nIl) : t; if (cell < 0) continue; for (var s = 0; s < m; s++) { var v = tmp[s0 + s] / clip * 127; data[cell * m + s] = v > 127 ? 127 : v < -127 ? -127 : Math.round(v); } } if (progress) progress(e / n, 'Loading the cube'); }
      return cube(vol, data, s0, m, clip);
    };
    finish(vol); return vol;
  }
  function plane(pts) { // least squares x and y against grid position
    function solve(k) { var a = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]; pts.forEach(function (p) { var r = [1, p[0], p[1]]; for (var i = 0; i < 3; i++) { for (var j = 0; j < 3; j++) a[i][j] += r[i] * r[j]; a[i][3] += r[i] * p[2][k]; } }); for (var i = 0; i < 3; i++) { var m = i; for (var r = i; r < 3; r++) if (Math.abs(a[r][i]) > Math.abs(a[m][i])) m = r; var t = a[i]; a[i] = a[m]; a[m] = t; if (Math.abs(a[i][i]) < 1e-12) return null; for (r = 0; r < 3; r++) if (r !== i) { var f = a[r][i] / a[i][i]; for (var c = i; c < 4; c++) a[r][c] -= f * a[i][c]; } } return [a[0][3] / a[0][0], a[1][3] / a[1][1], a[2][3] / a[2][2]]; }
    var X = solve(0), Y = solve(1); return X && Y ? function (a, b) { return [X[0] + X[1] * a + X[2] * b, Y[0] + Y[1] * a + Y[2] * b]; } : null;
  }
  /* Grid positions are counted from 0 (a = inline, b = crossline). Line numbers are what the file calls them. */
  function grid(vol, G) {
    vol.hasXY = !!G; vol.G = G;
    vol.xy = function (a, b) { return G ? [G.c[0] + a * G.ui[0] + b * G.ux[0], G.c[1] + a * G.ui[1] + b * G.ux[1]] : [b, a]; };
    vol.at = function (x, y) { if (!G) return null; var dx = x - G.c[0], dy = y - G.c[1]; return [(dx * G.ux[1] - dy * G.ux[0]) / G.det, (G.ui[0] * dy - G.ui[1] * dx) / G.det]; };
    vol.il = function (a) { return vol.il0 + a * vol.ilStep; }; vol.xl = function (b) { return vol.xl0 + b * vol.xlStep; };
    vol.aOf = function (il) { return Math.round((il - vol.il0) / vol.ilStep); }; vol.bOf = function (xl) { return Math.round((xl - vol.xl0) / vol.xlStep); };
    vol.dIl = G ? Math.hypot(G.ui[0], G.ui[1]) : 1; vol.dXl = G ? Math.hypot(G.ux[0], G.ux[1]) : 1; // metres between lines
  }
  function finish(vol) {
    vol.time = function (s) { return vol.t0 + s * vol.dt; }; vol.sample = function (t) { return (t - vol.t0) / vol.dt; };
    /* dir 'il': one inline, across crosslines. dir 'xl': one crossline, across inlines. Returns {data, n, ns}, trace after trace. */
    vol.section = async function (dir, k) { var l = [], i; if (dir === 'il') for (i = 0; i < vol.nXl; i++) l.push([k, i]); else for (i = 0; i < vol.nIl; i++) l.push([i, k]); return { dir: dir, k: k, n: l.length, ns: vol.ns, data: await vol.traces(l) }; };
  }
  async function loud(vol) { // 98th percentile of absolute amplitude over traces spread through the volume
    if (vol.clip) return vol.clip; var l = []; for (var i = 0; i < 60; i++) l.push([Math.floor(vol.nIl * ((i * .618) % 1)), Math.floor(vol.nXl * ((i * .382 + .1) % 1))]); var d = (await vol.traces(l)).filter(function (v) { return v; }).map(Math.abs).sort(); return vol.clip = d.length ? d[Math.floor(d.length * .98)] || 1 : 1;
  }
  function cube(vol, data, s0, m, clip) {
    return { data: data, s0: s0, ns: m, clip: clip, tA: vol.time(s0), tB: vol.time(s0 + m - 1), slice: function (t) { var s = Math.max(0, Math.min(m - 1, Math.round(vol.sample(t)) - s0)), o = new Int8Array(vol.nIl * vol.nXl); for (var i = 0; i < o.length; i++) o[i] = data[i * m + s]; return o; } };
  }
  /* A volume made in memory, for the practice data. o: {name, ns, dt, t0, nIl, nXl, il0, xl0, ilStep, xlStep, G: {c, ui, ux}, data: Float32Array}. */
  function memory(o) {
    var vol = Object.assign({ is3d: true, t0: 0, ilStep: 1, xlStep: 1, text: '', bytes: {}, n: o.nIl * o.nXl, size: o.data.length * 4 }, o), D = o.data; delete vol.data; delete vol.G; if (o.G) o.G.det = o.G.ui[0] * o.G.ux[1] - o.G.ui[1] * o.G.ux[0];
    vol.index = function (a, b) { return a < 0 || b < 0 || a >= vol.nIl || b >= vol.nXl ? -1 : a * vol.nXl + b; }; grid(vol, o.G || null);
    vol.traces = async function (l) { var out = new Float32Array(l.length * vol.ns).fill(NaN); l.forEach(function (p, i) { var k = vol.index(p[0], p[1]); if (k >= 0) out.set(D.subarray(k * vol.ns, (k + 1) * vol.ns), i * vol.ns); }); return out; };
    vol.trace = function (a, b) { return vol.traces([[a, b]]); }; finish(vol);
    vol.loadCube = async function (tA, tB) { var s0 = Math.max(0, Math.round(vol.sample(tA))), s1 = Math.min(vol.ns, Math.round(vol.sample(tB)) + 1), m = s1 - s0, clip = await loud(vol), q = new Int8Array(vol.n * m); for (var i = 0; i < vol.n; i++) for (var s = 0; s < m; s++) q[i * m + s] = Math.max(-127, Math.min(127, Math.round(D[i * vol.ns + s0 + s] / clip * 127))); return cube(vol, q, s0, m, clip); };
    return vol;
  }
  /* A small SEG-Y file (IEEE float, inline 189, crossline 193, x 181, y 185), for tests and for saving the practice data. */
  function write(o) {
    var L = 240 + o.ns * 4, b = new ArrayBuffer(3600 + o.nIl * o.nXl * L), v = new DataView(b), i; for (i = 0; i < 3200; i++) v.setUint8(i, 32); (o.text || 'C 1 OPENHOLE').split('').slice(0, 3200).forEach(function (c, i) { v.setUint8(i, c.charCodeAt(0) & 127); });
    v.setUint16(3216, o.dt * 1000); v.setUint16(3220, o.ns); v.setInt16(3224, 5); for (var a = 0; a < o.nIl; a++) for (var c = 0; c < o.nXl; c++) { var k = a * o.nXl + c, at = 3600 + k * L, G = o.G; v.setInt32(at, k + 1); v.setInt16(at + 70, -100); v.setInt16(at + 108, o.t0 || 0); v.setUint16(at + 114, o.ns); v.setUint16(at + 116, o.dt * 1000); if (G) { v.setInt32(at + 180, Math.round(100 * (G.c[0] + a * G.ui[0] + c * G.ux[0]))); v.setInt32(at + 184, Math.round(100 * (G.c[1] + a * G.ui[1] + c * G.ux[1]))); } v.setInt32(at + 188, o.il0 + a * (o.ilStep || 1)); v.setInt32(at + 192, o.xl0 + c * (o.xlStep || 1)); for (i = 0; i < o.ns; i++) v.setFloat32(at + 240 + i * 4, o.data[k * o.ns + i]); } return b;
  }
  var api = { open: open, memory: memory, write: write, loud: loud };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.OHSegy = api;
})(typeof window === 'undefined' ? globalThis : window);
