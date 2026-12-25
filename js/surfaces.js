/* Depth surfaces and fault sticks made in another program (Petrel, tNavigator, Kingdom), read from their text files.
   Surfaces: IRAP classic grid (also called ROXAR text or "Irap ASCII", first number -996) and ZMAP+ grid.
   Faults: X Y Z points, one stick per block, blocks apart by a line of 999 or by an empty line.
   Numbers stay as they are in the file. The 3D model page decides whether they are feet or metres, up or down. */
(function (root) {
  'use strict';
  function fin(v) { return typeof v === 'number' && isFinite(v); }
  function stem(name) { return String(name).replace(/^.*[\/\\]/, '').replace(/\.[^.]+$/, '').replace(/[_\s]+/g, ' ').trim(); }

  function irap(name, text) {
    var v = text.trim().split(/\s+/), a = v.slice(0, 19).map(Number), ny = a[1], nx = a[8], n = nx * ny;
    if (a[0] !== -996 || !a.every(fin) || !(nx > 1 && ny > 1)) return null;
    if (v.length - 19 < n) throw new Error('The grid should have ' + n + ' values but the file has ' + (v.length - 19) + '. It may be cut short.');
    var z = new Float32Array(n); for (var i = 0; i < n; i++) { var q = +v[19 + i]; z[i] = q > 9.9e6 || !fin(q) ? NaN : q; }
    return { kind: 'surface', name: stem(name), nx: nx, ny: ny, dx: a[2], dy: a[3], x0: a[10], y0: a[11], rot: a[9], z: z };
  }
  /* ZMAP+: columns from west to east, each from north to south. */
  function zmap(name, text) {
    var l = text.split(/\r?\n/).filter(function (s) { return s.trim() && s[0] !== '!'; }), h = /^@(.*?),\s*GRID/i.exec(l[0] || '');
    if (!h) return null;
    var end = 1; while (end < l.length && l[end][0] !== '@') end++;
    var p = l.slice(1, end).join(',').split(',').map(function (s) { return s.trim(); }), w = +p[0], nul = p[1] === '' ? +p[2] : +p[1], q = l.slice(2, end).join(',').split(',').map(Number), ny = q[0], nx = q[1], n = nx * ny;
    if (!(nx > 1 && ny > 1) || !q.slice(2, 6).every(fin)) throw new Error('The ZMAP header is not complete.');
    var out = [], cut = l.slice(end + 1); cut.forEach(function (s) {
      var parts = s.trim().split(/\s+/); if (w > 0 && parts.some(function (x) { return !isFinite(+x); })) { parts = []; for (var i = 0; i + 1 <= s.length; i += w) if (s.slice(i, i + w).trim()) parts.push(s.slice(i, i + w)); } // numbers that touch
      parts.forEach(function (x) { out.push(+x); });
    });
    if (out.length < n) throw new Error('The grid should have ' + n + ' values but the file has ' + out.length + '. It may be cut short.');
    var z = new Float32Array(n); for (var i = 0; i < nx; i++) for (var j = 0; j < ny; j++) { var v = out[i * ny + j]; z[(ny - 1 - j) * nx + i] = !fin(v) || Math.abs(v - nul) <= Math.abs(nul) * 1e-6 ? NaN : v; }
    return { kind: 'surface', name: stem(h[1]) || stem(name), nx: nx, ny: ny, dx: (q[3] - q[2]) / (nx - 1), dy: (q[5] - q[4]) / (ny - 1), x0: q[2], y0: q[4], rot: 0, z: z };
  }
  function sticks(name, text) {
    var all = [], k = [], bad = 0, n = 0; function shut() { if (k.length > 1) all.push(k); k = []; }
    text.split(/\r?\n/).forEach(function (s) {
      s = s.trim(); if (!s) { shut(); return; } if (/^[#!]/.test(s)) return;
      var v = s.split(/[\s,;]+/).map(Number); if (v.length !== 3 || !v.every(fin)) { bad++; return; }
      if (v[0] === 999 && v[1] === 999) { shut(); return; } k.push(v); n++;
    }); shut();
    return bad || n < 4 || all.length < 2 ? null : { kind: 'sticks', name: stem(name), sticks: all };
  }
  function read(name, text) {
    if (/^\s*-996\s/.test(text)) return irap(name, text);
    if (/^(!.*\r?\n|\s*\r?\n)*@.*,\s*GRID/i.test(text.slice(0, 5000))) return zmap(name, text);
    return /^\s*(-?\d|[#!])/.test(text) ? sticks(name, text) : null;
  }

  /* Value at X, Y in the units of the file. NaN outside or next to a hole. */
  function at(g, x, y) {
    var r = -(g.rot || 0) * Math.PI / 180, a = x - g.x0, b = y - g.y0, u = (a * Math.cos(r) - b * Math.sin(r)) / g.dx, v = (a * Math.sin(r) + b * Math.cos(r)) / g.dy, i = Math.floor(u + 1e-9), j = Math.floor(v + 1e-9);
    if (i === g.nx - 1 && u <= g.nx - 1 + 1e-6) i--; if (j === g.ny - 1 && v <= g.ny - 1 + 1e-6) j--;
    if (i < 0 || j < 0 || i >= g.nx - 1 || j >= g.ny - 1) return NaN;
    var p = u - i, q = v - j, k = j * g.nx + i; return g.z[k] * (1 - p) * (1 - q) + g.z[k + 1] * p * (1 - q) + g.z[k + g.nx] * (1 - p) * q + g.z[k + g.nx + 1] * p * q;
  }

  /* Position and kelly bushing from the top of a deviation file (.dev). In metres; feet is the length of the foot the file used, or 0. */
  function head(text) {
    var h = text.slice(0, 6000).split(/\r?\n/), o = { x: NaN, y: NaN, kb: NaN, feet: 0 }, cols = null;
    function val(s) { var m = /:\s*(-?[\d.]+(?:e[+-]?\d+)?)\s*[,(]?\s*([a-z-]*)/i.exec(s); return m ? { v: +m[1], f: factor(m[2]) } : null; }
    h.some(function (s) {
      var c = /^\s*#/.test(s) && /:/.test(s) && val(s);
      if (c && /head\s*x|x-coord/i.test(s)) { o.x = c.v * c.f; o.feet = c.f === 1 ? 0 : c.f; } else if (c && /head\s*y|y-coord/i.test(s)) o.y = c.v * c.f; else if (c && /\bKB\b/.test(s)) o.kb = c.v * c.f;
      if (/depth[^.]*given in\s+\S*f(ee)?t/i.test(s)) o.z = .3048;
      if (/^\s*#?\s*MD\s+X\s+Y\s+Z\b/i.test(s)) { cols = true; return false; }
      if (cols && /^\s*-?[\d.]/.test(s)) { var v = s.trim().split(/\s+/).map(Number); if (v[0] === 0 && !fin(o.kb)) o.kb = v[3] * (o.z || 1); return true; } // Z at MD 0 is the kelly bushing
      return false;
    });
    return fin(o.x) && fin(o.y) ? o : null;
  }
  function factor(u) { u = String(u || '').toLowerCase(); return /^(us-?ft|ftus)/.test(u) ? 1200 / 3937 : /^f/.test(u) ? .3048 : 1; }

  var api = { read: read, irap: irap, zmap: zmap, sticks: sticks, at: at, head: head, factor: factor };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.OHSurf = api;
})(typeof self !== 'undefined' ? self : this);
