/* What every seismic page shares: the open volume, the picks, and time against depth for a well. No drawing here. */
(function (root) {
  'use strict';
  var subs = [], COLORS = ['#d9480f', '#0b7285', '#7a4fb5', '#c2255c', '#5c7c0a', '#1864ab', '#a07c00', '#5f3dc4'];
  function blank() { return { file: null, horizons: [], faults: [], ext: {} }; }
  /* state.file      {name, size, bytes, nIl, nXl, il0, xl0, ilStep, xlStep, ns, dt, t0, polarity: 1 or -1}
     state.horizons  [{id, name, color, grid: Float32Array(nIl * nXl) of time in ms with NaN where not picked, seeds: [[a, b, t]], onset}]
     state.faults    [{id, name, color, sticks: [[[a, b, t], ...], ...]}]  a, b are grid positions (may be fractions)
     state.ext       settings of the seismic pages, one key per page, plain JSON */
  function grid(f) { return f ? [f.nIl, f.nXl, f.il0, f.xl0].join() : ''; }
  var me = {
    vol: null, cube: null, state: blank(), COLORS: COLORS,
    on: function (f) { subs.push(f); }, emit: function (what) { subs.forEach(function (f) { f(what); }); },
    /* New volume: picks stay when the grid is the same. Picks made on another grid cannot be drawn on this one, so they are
       set aside in state.kept (saved with the project) and come back when a volume with their grid is opened again. */
    use: function (vol) {
      var f = me.state.file, same = !!f && grid(f) === grid(vol); me.aside = null;
      if (!same) {
        var old = me.state, kept = old.kept || [], back = kept.filter(function (s) { return grid(s.file) === grid(vol); })[0];
        kept = kept.filter(function (s) { return s !== back; }); delete old.kept;
        if (old.horizons.length || old.faults.length) { kept.push(old); me.aside = old.file && old.file.name; }
        me.state = back || blank(); if (kept.length) me.state.kept = kept;
        if (back) { same = true; f = back.file; }
      }
      me.vol = vol; me.cube = null; me.state.file = { name: vol.name, size: vol.size, bytes: vol.bytes, nIl: vol.nIl, nXl: vol.nXl, il0: vol.il0, xl0: vol.xl0, ilStep: vol.ilStep, xlStep: vol.xlStep, ns: vol.ns, dt: vol.dt, t0: vol.t0, polarity: same ? f.polarity : 1 }; if (vol.want) me.state.file.want = vol.want; me.emit('volume');
    },
    newId: function () { return Date.now().toString(36) + Math.random().toString(36).slice(2, 6); },
    addHorizon: function (name) { var f = me.state.file, h = { id: me.newId(), name: name, color: COLORS[me.state.horizons.length % 8], grid: new Float32Array(f.nIl * f.nXl).fill(NaN), seeds: [] }; me.state.horizons.push(h); return h; },
    addFault: function (name) { var x = { id: me.newId(), name: name, color: COLORS[(me.state.faults.length + 3) % 8], sticks: [] }; me.state.faults.push(x); return x; },
    /* Time at a horizon for any grid position, straight line between its four neighbours. NaN outside picks. */
    hAt: function (h, a, b) { var n = me.state.file.nXl, i = Math.floor(a), j = Math.floor(b), u = a - i, v = b - j, g = h.grid; if (i < 0 || j < 0 || i >= me.state.file.nIl || j >= n) return NaN; var i2 = Math.min(i + 1, me.state.file.nIl - 1), j2 = Math.min(j + 1, n - 1); function q(x, y) { return g[x * n + y]; } if (!u && !v) return q(i, j); return (q(i, j) * (1 - v) + q(i, j2) * v) * (1 - u) + (q(i2, j) * (1 - v) + q(i2, j2) * v) * u; },
    /* Time against measured depth for a well: the tie if there is one, else the checkshot. Null when neither. */
    td: function (w) { var e = w.ext || {}, p = e.tie && e.tie.td, src = 'tie'; if (!p || p.length < 2) { p = e.survey && e.survey.checkshot && e.survey.checkshot.rows; src = 'checkshot'; if (p) { var f = e.survey.checkshot.unit === w.unit ? 1 : e.survey.checkshot.unit === 'ft' ? .3048 : 1 / .3048; p = p.map(function (r) { return [r.md * f, r.twt]; }); } } if (!p || p.length < 2) return null; return curve(p, src); },
    curve: curve,
    /* Where a well stands on the grid: [a, b], or null. Wells are taken as vertical unless `md` has a survey behind it. */
    wellAt: function (w) { return me.vol && me.vol.hasXY && isFinite(w.x) && isFinite(w.y) ? me.vol.at(w.x, w.y) : null; },
    /* Metres above sea level where seismic time is 0. 0 at sea; land surveys often use a height above the ground. */
    datum: function () { return +(me.state.ext && me.state.ext.datum) || 0; },
    save: function () { return JSON.parse(JSON.stringify(me.state, function (k, v) { return v instanceof Float32Array ? { f32: b64(v) } : v; })); },
    load: function (o) { me.vol = me.cube = null; me.state = o && o.horizons ? JSON.parse(JSON.stringify(o), function (k, v) { return v && v.f32 !== undefined ? unb64(v.f32) : v; }) : blank(); me.emit('project'); }
  };
  function curve(p, src) { // straight lines between points; outside them the end slope carries on
    p = p.slice().sort(function (a, b) { return a[0] - b[0]; }); function go(v, x, y) { var i = 1; while (i < p.length - 1 && p[i][x] < v) i++; var a = p[i - 1], b = p[i]; return a[y] + (b[y] - a[y]) * (v - a[x]) / ((b[x] - a[x]) || 1e-9); }
    return { src: src, points: p, toT: function (md) { return go(md, 0, 1); }, toMd: function (t) { return go(t, 1, 0); }, inside: function (md) { return md >= p[0][0] && md <= p[p.length - 1][0]; } };
  }
  function b64(f) { var u = new Uint8Array(f.buffer, f.byteOffset, f.byteLength), s = ''; for (var i = 0; i < u.length; i += 32768) s += String.fromCharCode.apply(null, u.subarray(i, i + 32768)); return btoa(s); }
  function unb64(s) { var b = atob(s), u = new Uint8Array(b.length); for (var i = 0; i < u.length; i++) u[i] = b.charCodeAt(i); return new Float32Array(u.buffer); }
  if (typeof module !== 'undefined' && module.exports) module.exports = me; else root.OHSeis = me;
})(typeof window === 'undefined' ? globalThis : window);
