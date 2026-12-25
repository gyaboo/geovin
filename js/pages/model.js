/* The 3D model page: settings in the side panel, a WebGL picture in the stage, labels on a canvas over it. */
(function () {
  'use strict';
  if (typeof module !== 'undefined' && module.exports) { module.exports = {}; return; } // the maths is in js/model3d.js

  var M = window.OHModel, R = window.OHRes, GEO = window.OHGeo;
  var PROPS = [['PHIE', 'Porosity'], ['SW', 'Water saturation'], ['VSH', 'Shale volume'], ['NTG', 'Net to gross'], ['PERM', 'Permeability'], ['FAC', 'Facies'], ['HC', 'Oil or gas in the rock'], ['COL', 'Oil or gas column'], ['ZONE', 'Zone'], ['DEPTH', 'Depth']];
  var G = null, builtSig = '', builtAt = '', buildToken = 0, building = '', problem = '', showing = false;
  var picked = null, vis = { i: [0, 1e9], j: [0, 1e9], k: [0, 1e9], on: false, lo: '', hi: '', prop: 'PHIE' };
  var cam = { az: 35, el: 30, s: 0, panx: 0, pany: 0, move: false };
  var fillSig = '';
  var ui = null, API = null, gl = null, glBad = '', prog = null, tprog = null, mesh = null, meshToken = 0, extra = null, seisTex = {}, opened = {}, checkProp = 'PHIE';

  function st() {
    var x = API.seis.state.ext.model || (API.seis.state.ext.model = {});
    var d = { area: 'wells', margin: '', cell: '', layers: 10, method: 'smooth', fill: 'idw', power: 2, range: '', sill: 1, nugget: 0, contact: '', contactBy: 'one', con: {}, bo: 1.2, sources: {}, prop: 'PHIE', ve: '', cells: true, surfaces: false, surfaceAt: -1, wells: true, log: 'GR', contactShown: true, faults: true, il: '', xl: '', colours: 'rwb', edges: true, cut: true, throws: {}, zones: {}, trap: true, res: {}, unc: { n: 50, contact: 5, phi: .01, b: 5 } };
    Object.keys(d).forEach(function (k) { if (x[k] === undefined) x[k] = d[k]; });
    if (!x.res.rock) { var r = R.defaults(); delete r.bo; Object.keys(r).forEach(function (k) { if (x.res[k] === undefined) x.res[k] = r[k]; }); }
    return x;
  }
  function keep() { API.store(); }
  function wells() { return API.wells(); }
  /* The wells with only the zones that are in the model. Start: the zones with pay, or all when none has pay. */
  function allZones() { var o = [], k = {}; located().forEach(function (w) { w.zones.forEach(function (z) { var n = String(z.name).trim(), u = n.toUpperCase(); if (!k[u] && z.base > z.top) { k[u] = 1; o.push(n); } }); }); return o; }
  function inModel(names) { var set = st().zones, any = names.some(function (n) { return hasPay(n); }); return names.filter(function (n) { return set[n] === undefined ? !any || hasPay(n) : set[n]; }); }
  function modelWells(list) { var on = {}; inModel(allZones()).forEach(function (n) { on[n.toUpperCase()] = 1; }); return list.map(function (w) { return Object.assign({}, w, { zones: w.zones.filter(function (z) { return on[String(z.name).trim().toUpperCase()]; }) }); }); }
  /* Wells with a map position. One that is more than 100 km from the middle of the others belongs to another place, and would stretch the model over half the earth. */
  function placed() { return wells().filter(function (w) { return isFinite(w.x) && isFinite(w.y); }); }
  function located() { var l = placed(); if (l.length < 2) return l; var x = half(l.map(function (w) { return w.x; })), y = half(l.map(function (w) { return w.y; })), near = l.filter(function (w) { return Math.hypot(w.x - x, w.y - y) < 1e5; }); return near.length ? near : l; }
  /* Long work goes in short slices, so that a click is never kept waiting. It rests while another page is on screen. */
  var queue = [], line1 = new MessageChannel(); line1.port1.onmessage = function () { var l = queue; queue = []; l.forEach(function (f) { f(); }); };
  function later(fn) { if (!showing) { setTimeout(function () { later(fn); }, 250); return; } queue.push(fn); if (queue.length === 1) line1.port2.postMessage(0); }
  var toldAt = 0; function tell(t) { building = t; if (showing && ui && Date.now() - toldAt > 150) { toldAt = Date.now(); ui.msg.textContent = t; ui.msg.hidden = false; } }

  /* ---------- time, depth, horizons ---------- */
  function avgTD() {
    var list = [], names = [];
    wells().forEach(function (w) {
      var c = API.seis.td(w);
      if (!c) return;
      var p = c.points.slice().sort(function (a, b) { return a[1] - b[1]; }).filter(function (q, i, a) { return !i || q[1] > a[i - 1][1]; });
      list.push({ t: p.map(function (q) { return q[1]; }), z: p.map(function (q) { return M.tvdssAt(w, q[0]); }) }); names.push(w.name);
    });
    var td = M.timeDepth(list);
    if (td) td.names = names;
    return td;
  }
  function picks(h) { var n = 0, g = h.grid; for (var i = 0; i < g.length; i += 7) if (g[i] === g[i]) n++; return n; }
  function sourceOf(key) { // which horizon gives this surface: chosen, or one whose name contains the zone name
    var s = st().sources[key], hs = sources();
    if (s !== undefined) return hs.filter(function (h) { return h.id === s; })[0] || null;
    var side = key.slice(0, key.indexOf(':')), name = plain(key.slice(side.length + 1));
    if (!name) return null;
    return hs.filter(function (h) { var n = plain(h.name); return (h.g || picks(h.h)) && (side === 'top' ? n === name || n === 'TOP' + name : n === 'BASE' + name); })[0] || null;
  }
  function plain(s) { return String(s).toUpperCase().replace(/[^A-Z0-9]/g, ''); }

  /* ---------- surfaces and faults from files, already in depth ---------- */
  var ZS = { 'down-m': ['Metres below sea level', 1], 'down-ft': ['Feet below sea level', .3048], 'up-m': ['Metres, up is plus', -1], 'up-ft': ['Feet, up is plus', -.3048] };
  function files(kind) { var d = API.seis.state.ext.depth; return d ? d.list.filter(function (q) { return q.kind === kind; }) : []; }
  function half(a) { a = a.filter(isFinite).sort(function (x, y) { return x - y; }); return a.length ? a[a.length >> 1] : NaN; }
  function sources() { return API.seis.state.horizons.map(function (h) { return { id: h.id, name: h.name, h: h }; }).concat(files('surface').map(function (g) { return { id: g.id, name: g.name, g: g }; })); }
  var XS = { m: ['Metres', 1], ft: ['Feet', .3048], us: ['US survey feet', 1200 / 3937] };
  /* X and Y: the unit of the wells, or the one that puts more wells inside the first surface. */
  function xyFactor() {
    var d = API.seis.state.ext.depth, w = located(), f = w.map(function (q) { return q.ext && q.ext.xyf; }).filter(Boolean)[0], g = files('surface')[0]; if (d && d.xy) return XS[d.xy][1]; if (f) return f; if (!g) return 1;
    var us = .3048; function hit(k) { return w.filter(function (q) { var x = q.x / k, y = q.y / k, d = Math.max(g.nx * g.dx, g.ny * g.dy); return Math.abs(x - g.x0) < d && Math.abs(y - g.y0) < d; }).length; }
    return hit(us) > hit(1) ? us : 1;
  }
  /* Depth unit and direction: chosen, else the one closest to the well tops, else a guess from the wells and the sign. */
  function zUnit() {
    var d = API.seis.state.ext.depth, k = xyFactor(), best = null; if (!d) return null; if (d.z) return { key: d.z };
    var miss = {}; M.zoneList(located()).forEach(function (z) { ['top', 'base'].forEach(function (side) { var s = sourceOf(side + ':' + z.name); if (!s || !s.g) return; z.picks.forEach(function (q) { var v = window.OHSurf.at(s.g, q.x / k, q.y / k); if (isFinite(v)) Object.keys(ZS).forEach(function (u) { (miss[u] = miss[u] || []).push(Math.abs(v * ZS[u][1] - q[side])); }); }); }); });
    Object.keys(miss).forEach(function (u) { var m = half(miss[u]); if (!best || m < best.miss) best = { key: u, miss: m, n: miss[u].length }; }); if (best) return best;
    var g = files('surface')[0], ft = k !== 1 || located().some(function (w) { return w.unit === 'ft'; }), v = g ? half(Array.from(g.z).filter(function (q, i) { return i % 7 === 0; })) : -1;
    return { key: (v < 0 ? 'up' : 'down') + (ft ? '-ft' : '-m'), guess: true };
  }
  var COLS = ['#0b7d5a', '#6b2f91', '#b3541e', '#1a5fae', '#a3195b', '#5c6b1f'];
  /* Every fault with sticks in X, Y in metres and depth below sea level. */
  function allFaults(td) {
    var vol = API.seis.vol, u = files('sticks').length ? ZS[zUnit().key][1] : 1, k = xyFactor(), sec = API.seis.state.ext.section || {}, reach = isFinite(+sec.reach) && sec.reach !== '' && sec.reach !== undefined ? +sec.reach : 5;
    var a = API.seis.state.faults.map(function (f) { var ok = vol && vol.hasXY && td; return { id: f.id, name: f.name, color: f.color, own: ok ? f.sticks.map(function (s) { return s.map(function (p) { return [p[0], p[1], td.z(p[2])]; }); }) : [], xy: ok ? function (p) { return vol.xy(p[0], p[1]); } : null, reach: reach }; });
    return a.concat(files('sticks').map(function (f, i) { return { id: f.id, name: f.name, color: COLS[i % COLS.length], own: f.sticks.map(function (s) { return s.map(function (p) { return [p[0] * k, p[1] * k, p[2] * u]; }); }), xy: function (p) { return [p[0], p[1]]; }, reach: 0 }; }));
  }
  function faultCount() { return API.seis.state.faults.length + files('sticks').length; }

  /* ---------- area and settings ---------- */
  function extent() {
    var s = st(), vol = API.seis.vol, pts = located().map(function (w) { return [w.x, w.y]; }), box = s.area === 'files' && fileBox(), survey = box || s.area === 'survey' && vol && vol.hasXY;
    if (box) pts = box; else if (survey) pts = [[0, 0], [0, vol.nXl - 1], [vol.nIl - 1, 0], [vol.nIl - 1, vol.nXl - 1]].map(function (p) { return vol.xy(p[0], p[1]); });
    if (!pts.length) return null;
    var xs = pts.map(function (p) { return p[0]; }), ys = pts.map(function (p) { return p[1]; }), x0 = Math.min.apply(null, xs), x1 = Math.max.apply(null, xs), y0 = Math.min.apply(null, ys), y1 = Math.max.apply(null, ys);
    var auto = survey ? 0 : Math.max(250, Math.round(.25 * Math.max(x1 - x0, y1 - y0) / 50) * 50), m = s.margin === '' ? auto : Math.max(0, +s.margin);
    var o = { x0: x0 - m, x1: x1 + m, y0: y0 - m, y1: y1 + m, margin: m, survey: !!survey };
    if (o.x1 - o.x0 < 100) { o.x0 -= 250; o.x1 += 250; } if (o.y1 - o.y0 < 100) { o.y0 -= 250; o.y1 += 250; }
    var zones = M.zoneList(modelWells(located())).length || 1, raw = Math.max(o.x1 - o.x0, o.y1 - o.y0) / (s.cut && faultCount() ? 100 : 60), // narrow blocks between faults need small cells
      nice = [5, 10, 20, 25, 50, 100, 200, 250, 500, 1000].filter(function (v) { return v >= raw; })[0] || 2000;
    while (nice * nice * 150000 < (o.x1 - o.x0) * (o.y1 - o.y0) * zones * Math.max(1, Math.round(+s.layers || 1))) nice = Math.ceil(nice * 1.15); // stay near 150,000 cells unless a size is typed
    o.autoCell = M.cellFor({ x0: o.x0, x1: o.x1, y0: o.y0, y1: o.y1, cell: nice, layers: s.layers, zones: zones });
    o.cell = s.cell === '' ? o.autoCell : Math.max(1, +s.cell);
    o.zones = zones;
    var dmax = 0; located().forEach(function (a) { located().forEach(function (b) { dmax = Math.max(dmax, Math.hypot(a.x - b.x, a.y - b.y)); }); });
    o.autoRange = Math.round(Math.max(500, dmax * 1.5) / 50) * 50;
    return o;
  }
  function fileBox() { // the part of the first depth surface that holds values
    var g = files('surface')[0], k = xyFactor(), r = g && g.rot * Math.PI / 180, o = null; if (!g) return null;
    for (var j = 0; j < g.ny; j++) for (var i = 0; i < g.nx; i++) if (isFinite(g.z[j * g.nx + i])) { var x = (g.x0 + i * g.dx * Math.cos(r) - j * g.dy * Math.sin(r)) * k, y = (g.y0 + i * g.dx * Math.sin(r) + j * g.dy * Math.cos(r)) * k; if (!o) o = [[x, y], [x, y]]; o[0][0] = Math.min(o[0][0], x); o[0][1] = Math.min(o[0][1], y); o[1][0] = Math.max(o[1][0], x); o[1][1] = Math.max(o[1][1], y); }
    return o;
  }
  /* Map line of each fault at the depth of the reservoir, from its sticks. Ends reach on by the same number of lines as on the Section page. */
  function faultLines(td) {
    var vol = API.seis.vol, s = st(), zones = M.zoneList(modelWells(located())), out = [], timed = API.seis.state.faults.length;
    if (!s.cut || !faultCount()) return out;
    if (timed && (!vol || !vol.hasXY)) out.why = 'Open the SEG-Y file again to place the faults picked on it.';
    else if (timed && !td) out.why = 'The faults are picked in time. Tie a well or load a checkshot first, so they get a depth.';
    var zr = zones.length ? zones.reduce(function (a, z) { return a + z.mean; }, 0) / zones.length : 1000;
    allFaults(td).forEach(function (f) {
      var reach = f.reach, pts = f.own.filter(function (k) { return k.length > 1; }).map(function (k) {
        var q = k.slice().sort(function (a, b) { return a[2] - b[2]; }), i = 1; while (i < q.length - 1 && q[i][2] < zr) i++;
        var a = q[i - 1], b = q[i], t = Math.max(0, Math.min(1, (zr - a[2]) / ((b[2] - a[2]) || 1))); return [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
      });
      if (pts.length < 2) return;
      var sp = [0, 1].map(function (d) { var v = pts.map(function (q) { return q[d]; }); return Math.max.apply(null, v) - Math.min.apply(null, v); }), ax = sp[0] > sp[1] ? 0 : 1;
      pts.sort(function (a, b) { return a[ax] - b[ax]; });
      function on(a, b) { var d = Math.hypot(a[0] - b[0], a[1] - b[1]) || 1; return [a[0] + (a[0] - b[0]) / d * reach, a[1] + (a[1] - b[1]) / d * reach]; }
      var all = reach ? [on(pts[0], pts[1])].concat(pts, [on(pts[pts.length - 1], pts[pts.length - 2])]) : pts;
      out.push({ id: f.id, name: f.name, trace: all.map(function (q) { return f.xy(q); }), throw: s.throws[f.id] });
    });
    return out;
  }
  function inputs() {
    var s = st(), e = extent(), vol = API.seis.vol, td = avgTD(), hz = {}, fx = files('surface').length ? xyFactor() : 1, fz = files('surface').length ? ZS[zUnit().key][1] : 1, used = [], waiting = [], fromMap = false;
    if (sources().length) M.zoneList(modelWells(located())).forEach(function (z) {
      ['top', 'base'].forEach(function (side) {
        var key = side + ':' + z.name, h = sourceOf(key);
        if (!h) return;
        if (h.g) { used.push(h.name); hz[key] = function (x, y) { return window.OHSurf.at(h.g, x / fx, y / fx) * fz; }; return; }
        h = h.h;
        if (!vol || !vol.hasXY) { waiting.push(h.name); return; }
        if (!td) { waiting.push(h.name); return; }
        used.push(h.name);
        // the Map page's own time to depth when it is there, else the average of the wells
        var deep = null;
        try { if (window.OHMap && window.OHMap.toDepth) deep = window.OHMap.toDepth(h, { wells: located() }); } catch (e) { console.error(e); }
        if (deep) fromMap = true;
        hz[key] = function (x, y) { var p = vol.at(x, y); if (deep) return API.seis.hAt({ grid: deep }, p[0], p[1]); var t = API.seis.hAt(h, p[0], p[1]); return isFinite(t) ? td.z(t) : NaN; };
      });
    });
    var input = { wells: modelWells(located()), x0: e && e.x0, x1: e && e.x1, y0: e && e.y0, y1: e && e.y1, cell: e && e.cell, layers: Math.max(1, Math.round(+s.layers || 1)), surface: s.method, power: +s.power || 2, fill: s.fill, range: s.range === '' ? e && e.autoRange : +s.range, sill: +s.sill || 1, nugget: +s.nugget || 0, contact: s.contactBy === 'area' || s.contact === '' ? NaN : +s.contact, contactAt: s.contactBy === 'area' ? function (w, z) { var c = s.con[z.toUpperCase()]; return c && c.of[w] !== undefined ? R.depthOf(c.at[c.of[w]]) : NaN; } : null, horizons: hz, faults: faultLines(td) };
    return { input: input, extent: e, td: td, used: used, waiting: waiting, fromMap: fromMap };
  }
  /* Everything that changes the cells. The contact is here because Sw is taken from the log above it. Bo is applied without building again. */
  function signature() {
    var s = st(), v = API.seis.vol, m = (API.seis.state.ext && API.seis.state.ext.map) || {};
    // how the Map page turns time into depth, and the time-depth pairs it uses, move the surfaces too
    return JSON.stringify([API.seis.state.ext.depth ? [API.seis.state.ext.depth.z, API.seis.state.ext.depth.xy, API.seis.state.ext.depth.list.map(function (q) { return q.id; }), wells().map(function (w) { return w.ext && w.ext.xyf; })] : 0, [API.seis.datum(), m.method || 'tops', m.fn || 'v0k', m.range || 0, m.link || {}, m.maxDist === undefined ? 500 : m.maxDist, wells().map(function (w) { var c = API.seis.td(w); return c && c.points; })], s.cut, s.throws, inModel(allZones()), API.seis.state.faults.map(function (f) { return [f.id, f.name, f.sticks]; }), (API.seis.state.ext.section || {}).reach, s.area, s.margin, s.cell, s.layers, s.method, s.fill, s.power, s.range, s.sill, s.nugget, s.sources, s.contactBy === 'area' ? s.con : s.contact, !!v && v.name,
      wells().map(function (w) { var n = 0, c = w.calc.PHIE, q = w.calc.SW; if (c) for (var i = 0; i < c.length; i += 5) { if (c[i] === c[i]) n += c[i] * 1.01 + i * 1e-9; if (q && q[i] === q[i]) n += q[i]; } return [w.id, w.x, w.y, w.kb, w.zones, w.total && w.total.net, w.total && w.total.pay, n, w.calc.TVDSS ? w.calc.TVDSS[0] + w.calc.TVDSS[w.calc.TVDSS.length - 1] : 0]; }),
      API.seis.state.horizons.map(function (h) { var sum = 0, n = 0, g = h.grid; for (var i = 0; i < g.length; i += 11) if (g[i] === g[i]) { sum += g[i]; n++; } return [h.id, h.name, n, Math.round(sum)]; })]);
  }

  /* Rock properties, on top of the grid. They change without building the grid again. */
  function props() { return st().res; }
  function fillNow(token) {
    G.wet = wetZones(); G.trap = st().trap; G.payAt = G.wellsAt.filter(function (a) { var w = wells().filter(function (x) { return x.name === a.name; })[0]; return w && G.zones.some(function (n, z) { return !G.wet[z] && hasPay(n, w); }); }).map(function (a) { return a.j * G.nx + a.i; });
    G.cmap = st().contactBy === 'area' ? R.contactMap(G, st().con, located()) : null; R.contact(G, G.contact);
    var it = R.fill(G, props(), +props().seed || 1), sig = fillKey(); G.dirty = true;
    (function step() {
      if (token !== buildToken) return;
      var t = Date.now(), r;
      try { do { r = it.next(); } while (!r.done && Date.now() - t < 14); } catch (e) { problem = e.message; building = ''; fillSig = sig; if (!G.fill) R.put(G, { notes: [] }); if (showing) { API.redraw(); refreshMesh(); } return; }
      if (r.done) { R.put(G, r.value); fillSig = sig; building = ''; if (showing) { API.redraw(); refreshMesh(); } return; }
      tell('Filling the cells. ' + Math.round(100 * r.value) + '%'); later(step);
    })();
  }
  /* Zones without oil or gas. Start: a zone with no pay in any well, unless no zone has pay. */
  function hasPay(name, one) { return (one ? [one] : wells()).some(function (w) { var z = w.zones.filter(function (a) { return String(a.name).trim().toUpperCase() === name.toUpperCase(); })[0]; return z && w.calc.PAY && w.calc.PAY.some(function (x, i) { return x === 1 && w.depth[i] >= z.top && w.depth[i] < z.base; }); }); }
  function wetZones() { var set = props().holds || {}, any = G.zones.some(function (n) { return hasPay(n); }); return G.zones.map(function (n) { return set[n] === undefined ? any && !hasPay(n) : !set[n]; }); }
  function fillKey() { var r = props(); return JSON.stringify([builtSig, r.holds, st().trap, r.facies, r.rock, r.perm, r.sw, r.seed, r.facies.on && r.facies.from === 'log' ? wells().map(function (w) { var s = 0, c = w.calc.FACIES; if (c) for (var i = 0; i < c.length; i++) if (c[i] === c[i]) s = (s * 31 + c[i] + 1) % 1e9; return s; }) : 0]); }

  /* ---------- build ---------- */
  function ensure() {
    var sig = signature();
    if (sig === builtSig) { if (!G || !G.tops || building || fillKey() === fillSig) return false; problem = ''; building = 'Filling the cells. 0%'; fillNow(++buildToken); return true; }
    builtSig = sig; var token = ++buildToken, q;
    problem = '';
    try {
      q = inputs();
      if (!located().length) throw new Error('No well has X and Y.');
    } catch (e) { G = null; problem = e.message; return true; }
    var it = M.steps(q.input);
    building = 'Building the grid. 0%';
    function step() {
      if (token !== buildToken) return;
      var t = Date.now(), r;
      try { do { r = it.next(); } while (!r.done && typeof r.value === 'number' && Date.now() - t < 14); } catch (e) { G = null; problem = e.message; building = ''; done(); return; }
      if (r.done || typeof r.value !== 'number') {
        G = r.value; if (!G) { var last = it.next(); G = last.value; }
        finish(q); return;
      }
      tell('Building the grid. ' + Math.round(100 * r.value) + '%'); later(step);
    }
    function done() { if (showing) { API.redraw(); refreshMesh(); } }
    function finish(q) {
      building = '';
      var last = G;
      if (!last || !last.tops) return;
      G.td = q.td; G.fromMap = q.fromMap; G.used3 = q.used; G.waiting = q.waiting; G.faultWhy = q.input.faults.why; G.lines = q.input.faults; G.extent = q.extent;
      var shape = [G.nx, G.ny, G.nk, G.x0, G.y0].join();
      if (shape !== builtAt) { builtAt = shape; picked = null; vis.i = [0, G.nx - 1]; vis.j = [0, G.ny - 1]; vis.k = [0, G.nk - 1]; cam.s = 0; }
      dropSeis(); building = 'Filling the cells. 0%'; fillNow(token);
    }
    step();
    return true;
  }
  /* The generator yields progress numbers and then the grid object. */
  function contactChanged() { rebuild(); }

  /* ---------- colours ---------- */
  var RAMPS = {
    PHIE: ['#2b1d52', '#7b2a6f', '#c2474f', '#ee8434', '#ffd91a', '#fff7b0'],
    SW: ['#147a14', '#7fbf4d', '#e9e6c8', '#6fb3d9', '#1a5fae', '#0b2f6b'],
    VSH: ['#ffe45c', '#e3c566', '#b7a77b', '#9a9488', '#6d685e', '#45413a'],
    NTG: ['#eeeae0', '#e8cf8f', '#e0a93f', '#c57414', '#8f4a06', '#5c2a00'],
    HC: ['#f4f4f0', '#d5e8c8', '#9fd08c', '#57b148', '#1c9a1c', '#0d5c0d'],
    PERM: ['#2b1d52', '#2f4f8f', '#2f8f8a', '#7fbf4d', '#f2d14e', '#e8743b'],
    COL: ['#f4f4f0', '#d5e8c8', '#9fd08c', '#57b148', '#1c9a1c', '#0d5c0d'],
    DEPTH: ['#f2c14e', '#e8743b', '#c73e5c', '#8b3f8f', '#4a4a9c', '#1d2b6b']
  };
  function rgb(hex) { return [parseInt(hex.slice(1, 3), 16), parseInt(hex.slice(3, 5), 16), parseInt(hex.slice(5, 7), 16)]; }
  function ramp(name, f) {
    var r = RAMPS[name].map(rgb); f = Math.max(0, Math.min(1, f)) * (r.length - 1);
    var i = Math.min(r.length - 2, Math.floor(f)), u = f - i;
    return [0, 1, 2].map(function (c) { return r[i][c] + (r[i + 1][c] - r[i][c]) * u; });
  }
  function valueOf(prop, id) {
    if (prop === 'SW') { var f = G.above[id]; return isFinite(G.SW[id]) ? f * G.SW[id] + 1 - f : f === 0 ? 1 : NaN; }
    if (prop === 'HC') return G.above[id] * G.NTG[id] * G.PHIE[id] * (1 - G.SW[id]);
    if (prop === 'COL') return R.columns(G)[id % (G.nx * G.ny)];
    if (prop === 'PERM') return G.PERM && G.PERM[id] > 0 ? Math.log10(G.PERM[id]) : NaN;
    if (prop === 'FAC') return G.FAC ? G.FAC[id] : NaN;
    if (prop === 'ZONE') return ((id / (G.nx * G.ny)) | 0) / G.nl | 0;
    if (prop === 'DEPTH') { var nc = G.nx * G.ny, k = (id / nc) | 0, r = id - k * nc, c = M.corners(G, r % G.nx, (r / G.nx) | 0, k); return (c[0] + c[1] + c[2] + c[3]) / 4; }
    return G[prop][id];
  }
  function scaleOf(prop) {
    if (prop === 'DEPTH') return [G.zmin, G.zmax];
    if (prop === 'SW' || prop === 'VSH' || prop === 'NTG') return [0, 1];
    if (prop === 'PERM') return [-1, 4]; if (prop === 'FAC') return [0, 1];
    var max = 0, step = Math.max(1, Math.floor(G.n / 5000));
    if (prop === 'COL') { R.columns(G).forEach(function (v) { if (v > max) max = v; }); return [0, max || 1]; }
    for (var i = 0; i < G.n; i += step) { var v = valueOf(prop, i); if (v > max) max = v; }
    if (G.samples) for (var key in G.up) { var u = valueOf(prop, +key); if (u > max) max = u; }
    return [0, Math.max(.05, Math.ceil(max * 20) / 20)];
  }
  function colourOf(prop, id, sc) {
    var v = valueOf(prop, id);
    if (prop === 'ZONE') return rgb(API.D.UNITS[v % API.D.UNITS.length]);
    if (!isFinite(v)) return [200, 200, 200];
    if (prop === 'FAC') { var f = facs()[v]; return rgb(f && f.color || '#999999'); }
    return ramp(prop, (v - sc[0]) / ((sc[1] - sc[0]) || 1));
  }

  /* ---------- WebGL ---------- */
  function shader(type, src) { var s = gl.createShader(type); gl.shaderSource(s, src); gl.compileShader(s); if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s)); return s; }
  function program(vs, fs) { var p = gl.createProgram(); gl.attachShader(p, shader(gl.VERTEX_SHADER, vs)); gl.attachShader(p, shader(gl.FRAGMENT_SHADER, fs)); gl.linkProgram(p); if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p)); return p; }
  function startGL() {
    try {
      gl = ui.cv.getContext('webgl', { antialias: true, preserveDrawingBuffer: true, alpha: false }) || ui.cv.getContext('experimental-webgl');
      if (!gl) throw new Error('no context');
      prog = program('attribute vec3 p; attribute vec4 c; uniform mat4 m; varying vec4 v; void main() { v = c; gl_Position = m * vec4(p, 1.0); }', 'precision mediump float; varying vec4 v; uniform float a; void main() { gl_FragColor = vec4(v.rgb, v.a * a); }');
      tprog = program('attribute vec3 p; attribute vec2 t; uniform mat4 m; varying vec2 v; void main() { v = t; gl_Position = m * vec4(p, 1.0); }', 'precision mediump float; varying vec2 v; uniform sampler2D s; void main() { vec4 c = texture2D(s, v); if (c.a < 0.5) discard; gl_FragColor = c; }');
    } catch (e) { gl = null; glBad = 'This browser cannot draw 3D (WebGL is off or missing), so there is no picture here. The grid, the volumes and the exports still work. Try another browser, or turn hardware acceleration on in its settings.'; }
  }
  function buffer(data) { var b = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, b); gl.bufferData(gl.ARRAY_BUFFER, data, gl.STATIC_DRAW); return b; }
  function batch(pos, col, mode) { return { p: buffer(new Float32Array(pos)), c: buffer(new Uint8Array(col)), n: pos.length / 3, mode: mode }; }
  function drop(x) { if (x && gl) { gl.deleteBuffer(x.p); gl.deleteBuffer(x.c || x.t); } }

  /* local coordinates: east and north from the middle of the area, depth from the middle depth */
  function mid() { return { x: G.nx * G.dx / 2, y: G.ny * G.dy / 2, z: (G.zmin + G.zmax) / 2 }; }
  function shown() {
    var show = new Uint8Array(G.n), lo = vis.lo === '' ? -Infinity : +vis.lo, hi = vis.hi === '' ? Infinity : +vis.hi, nc = G.nx * G.ny, any = 0;
    for (var k = vis.k[0]; k <= vis.k[1] && k < G.nk; k++) for (var j = vis.j[0]; j <= vis.j[1] && j < G.ny; j++) for (var i = vis.i[0]; i <= vis.i[1] && i < G.nx; i++) {
      var id = k * nc + j * G.nx + i;
      if (!G.act[id]) continue;
      if (vis.on) { var v = valueOf(vis.prop, id); if (!(v >= lo && v <= hi)) continue; }
      show[id] = 1; any++;
    }
    return { show: show, count: any };
  }
  var AREAS = [[26, 111, 174], [0, 150, 160], [96, 84, 190], [60, 140, 220], [20, 80, 120], [120, 150, 200]];
  function letter(a) { return a < 26 ? String.fromCharCode(65 + a) : 'A' + letter(a - 26); }
  function hasContact() { var s = st(); return s.contactBy === 'area' ? !!(G && G.cmap && R.known(G)) : s.contact !== ''; }
  var SHADE = [1, .55, .74, .82, .68, .9];
  function refreshMesh() {
    var token = ++meshToken;
    if (!G || !gl || !G.fill) { render(); return; }
    var s = st(), sh = shown(), list = [], sc = scaleOf(s.prop), o = mid(), k = 0, at = 0, pos, col, edge;
    function collect() {
      if (token !== meshToken) return;
      var t = Date.now();
      while (k < G.nk && Date.now() - t < 14) { M.faces(G, sh.show, k, k + 1, list); k++; }
      if (k < G.nk) { later(collect); return; }
      var nf = list.length / 2;
      pos = new Float32Array(nf * 18); col = new Uint8Array(nf * 24); edge = s.edges && nf <= 60000 ? new Float32Array(nf * 24) : null;
      fill();
    }
    function fill() {
      if (token !== meshToken) return;
      var t = Date.now(), nf = list.length / 2;
      while (at < nf && Date.now() - t < 14) {
        for (var stop = Math.min(nf, at + 2000); at < stop; at++) {
          var id = list[2 * at], side = list[2 * at + 1], q = M.quad(G, id, side), c = colourOf(s.prop, id, sc), sd = SHADE[side], order = [0, 1, 2, 0, 2, 3];
          for (var v = 0; v < 6; v++) { var p = q[order[v]], n = at * 18 + v * 3, m = at * 24 + v * 4; pos[n] = p[0] - o.x; pos[n + 1] = p[1] - o.y; pos[n + 2] = p[2] - o.z; col[m] = c[0] * sd; col[m + 1] = c[1] * sd; col[m + 2] = c[2] * sd; col[m + 3] = 255; }
          if (edge) for (var e = 0; e < 8; e++) { var r = q[[0, 1, 1, 2, 2, 3, 3, 0][e]], w = at * 24 + e * 3; edge[w] = r[0] - o.x; edge[w + 1] = r[1] - o.y; edge[w + 2] = r[2] - o.z; }
        }
      }
      if (at < nf) { later(fill); return; }
      if (mesh) { drop(mesh.tri); drop(mesh.edge); }
      mesh = { prop: s.prop, faces: list, pos: pos, tri: { p: buffer(pos), c: buffer(col), n: pos.length / 3, mode: gl.TRIANGLES }, edge: null, scale: sc, count: sh.count };
      if (edge) { var ec = new Uint8Array(edge.length / 3 * 4); for (var i = 3; i < ec.length; i += 4) ec[i] = 55; mesh.edge = { p: buffer(edge), c: buffer(ec), n: edge.length / 3, mode: gl.LINES }; }
      buildExtra(); render();
    }
    collect();
  }

  /* Surfaces, contours, the box, the contact and the faults. */
  function buildExtra() {
    if (!G || !gl) return;
    if (extra) extra.all.forEach(drop);
    var s = st(), o = mid(), nx = G.nx, ny = G.ny, W = nx * G.dx / 2, H = ny * G.dy / 2, out = { all: [], contours: [] };
    function add(name, b) { out[name] = b; out.all.push(b); }
    function P(a, i, j) { return [i * G.dx - o.x, j * G.dy - o.y, a[j * (nx + 1) + i] - o.z]; }
    var box = [], bc = [], z0 = G.zmin - o.z, z1 = G.zmax - o.z;
    [[-W, -H], [W, -H], [W, H], [-W, H]].forEach(function (a, q, all) { var b = all[(q + 1) % 4]; [[a, z0, b, z0], [a, z1, b, z1], [a, z0, a, z1]].forEach(function (l) { box.push(l[0][0], l[0][1], l[1], l[2][0], l[2][1], l[3]); bc.push(120, 130, 150, 255, 120, 130, 150, 255); }); });
    add('box', batch(box, bc, gl.LINES));
    if (s.surfaces) {
      var split = G.cornerTop && G.cornerBase, sheets = split ? G.cornerTop.concat([G.cornerBase[G.cornerBase.length - 1]]) : G.tops.concat([G.bases[G.bases.length - 1]]), names = G.zones.map(function (z) { return 'Top ' + z; }).concat('Base ' + G.zones[G.zones.length - 1]), pos = [], col = [], lp = [], lc = [];
      var span = G.zmax - G.zmin, step = API.D.nice(span, 10) || 1, levels = [];
      for (var v = Math.ceil(G.zmin / step) * step; v <= G.zmax; v += step) levels.push(+v.toFixed(6));
      out.step = step; out.names = names;
      sheets.forEach(function (a, q) {
        if (s.surfaceAt >= 0 && q !== s.surfaceAt) return;
        var every = Math.max(1, split ? 1 : Math.ceil(Math.max(nx, ny) / 120));
        for (var j = 0; j < ny; j += every) for (var i = 0; i < nx; i += every) {
          var i1 = Math.min(nx, i + every), j1 = Math.min(ny, j + every), C = function (ci, cj, q, ni, nj) { return [ni * G.dx - o.x, nj * G.dy - o.y, a[4 * (cj * nx + ci) + q] - o.z]; }, c = split ? [C(i, j, 0, i, j), C(i1 - 1, j, 1, i1, j), C(i1 - 1, j1 - 1, 3, i1, j1), C(i, j1 - 1, 2, i, j1)] : [P(a, i, j), P(a, i1, j), P(a, i1, j1), P(a, i, j1)];
          [0, 1, 2, 0, 2, 3].forEach(function (n) { var p = c[n], u = ramp('DEPTH', (p[2] + o.z - G.zmin) / (span || 1)); pos.push(p[0], p[1], p[2]); col.push(u[0], u[1], u[2], 255); });
        }
        var cl = split ? M.contoursCells(a, nx, ny, levels) : M.contours(a, nx, ny, levels);
        for (var t = 0; t < cl.length; t += 5) lp.push(cl[t] * G.dx - o.x, cl[t + 1] * G.dy - o.y, cl[t + 4] - o.z, cl[t + 2] * G.dx - o.x, cl[t + 3] * G.dy - o.y, cl[t + 4] - o.z), lc.push(23, 32, 46, 255, 23, 32, 46, 255);
        var seen = {};
        for (t = 0; t < cl.length; t += 5) { var lv = cl[t + 4]; if (!seen[lv]) seen[lv] = []; seen[lv].push(t); }
        if (s.surfaceAt >= 0 || q === 0) Object.keys(seen).forEach(function (k) { var t2 = seen[k][seen[k].length >> 1]; out.contours.push({ x: cl[t2] * G.dx - o.x, y: cl[t2 + 1] * G.dy - o.y, z: cl[t2 + 4] - o.z, text: API.dep(cl[t2 + 4], 0) }); });
      });
      add('surf', batch(pos, col, gl.TRIANGLES)); add('lines', batch(lp, lc, gl.LINES));
    }
    if (s.contactShown && isFinite(G.contact) && G.contact >= G.zmin && G.contact <= G.zmax) {
      var z = G.contact - o.z, q = [-W, -H, W, -H, W, H, -W, -H, W, H, -W, H], cp = [], cc = [], ol = [], oc = [];
      for (var i = 0; i < 12; i += 2) { cp.push(q[i], q[i + 1], z); cc.push(26, 111, 174, 90); }
      [[-W, -H], [W, -H], [W, H], [-W, H]].forEach(function (a, k2, all) { var b = all[(k2 + 1) % 4]; ol.push(a[0], a[1], z, b[0], b[1], z); oc.push(11, 95, 165, 255, 11, 95, 165, 255); });
      add('contact', batch(cp, cc, gl.TRIANGLES)); add('contactLine', batch(ol, oc, gl.LINES));
    }
    out.labels = [];
    if (s.contactShown && G.cmap) {
      var nz = Math.min(wellZone, G.zones.length - 1), nc = nx * ny, ap = [], ac = [], sum = {};
      for (var pc = 0; pc < nc; pc++) {
        var cz = G.cmap[nz * nc + pc]; if (!(cz >= G.zmin && cz <= G.zmax)) continue; var ci = pc % nx, cj = (pc / nx) | 0, xa = ci * G.dx - o.x, ya = cj * G.dy - o.y, zc = cz - o.z, w0 = G.areaAt[nz * nc + pc], tint = AREAS[w0 % AREAS.length];
        [[0, 0], [1, 0], [1, 1], [0, 0], [1, 1], [0, 1]].forEach(function (v) { ap.push(xa + v[0] * G.dx, ya + v[1] * G.dy, zc); ac.push(tint[0], tint[1], tint[2], 105); });
        var m = sum[w0] || (sum[w0] = [0, 0, 0, cz]); m[0] += xa + G.dx / 2; m[1] += ya + G.dy / 2; m[2]++;
      }
      if (ap.length) add('contact', batch(ap, ac, gl.TRIANGLES));
      Object.keys(sum).forEach(function (a) { var m = sum[a]; out.labels.push({ x: m[0] / m[2], y: m[1] / m[2], z: m[3] - o.z, text: 'Area ' + letter(+a) + ', ' + API.dep(m[3], 1) + ' m' }); });
    }
    var vol = API.seis.vol, td = G.td;
    if (s.faults && faultCount()) {
      var fp = [], fc = [], sl = [], sc = [];
      var pad = .12 * (G.zmax - G.zmin), za = G.zmin - o.z - pad, zb = G.zmax - o.z + pad;
      var within = function (k) { // the part of a stick near the model, so the planes do not stand far out of the box
        var r = []; for (var i = 1; i < k.length; i++) { var a = k[i - 1], b = k[i], h = b[2] - a[2], t0 = h > 0 ? Math.max(0, (za - a[2]) / h) : 0, t1 = h > 0 ? Math.min(1, (zb - a[2]) / h) : 1; if (t0 >= t1) continue; [t0, t1].forEach(function (t, q) { if (!q && r.length) return; r.push([0, 1, 2].map(function (d) { return a[d] + (b[d] - a[d]) * t; })); }); }
        return r;
      };
      allFaults(td).forEach(function (f) {
        var c = rgb(f.color), sticks = f.own.filter(function (k) { return k.length > 1; }).map(function (k) {
          return k.map(function (p) { var xy = f.xy(p); return [xy[0] - G.x0 - o.x, xy[1] - G.y0 - o.y, p[2] - o.z]; }).sort(function (a, b) { return a[2] - b[2]; });
        }).map(within).filter(function (k) { return k.length > 1; });
        sticks.forEach(function (k) { if (Math.abs(k[0][0]) > W || Math.abs(k[0][1]) > H) return; for (var i = 1; i < k.length; i++) { sl.push.apply(sl, k[i - 1].concat(k[i])); sc.push(c[0], c[1], c[2], 255, c[0], c[1], c[2], 255); } });
        if (sticks.length < 2) return;
        var cx = sticks.map(function (k) { return k.reduce(function (a, p) { return [a[0] + p[0] / k.length, a[1] + p[1] / k.length]; }, [0, 0]); });
        var rx = Math.max.apply(null, cx.map(function (p) { return p[0]; })) - Math.min.apply(null, cx.map(function (p) { return p[0]; })), ry = Math.max.apply(null, cx.map(function (p) { return p[1]; })) - Math.min.apply(null, cx.map(function (p) { return p[1]; })), ax = rx > ry ? 0 : 1;
        var order = sticks.map(function (k, i) { return i; }).sort(function (a, b) { return cx[a][ax] - cx[b][ax]; });
        function along(k, u) { var x = u * (k.length - 1), i = Math.min(k.length - 2, Math.floor(x)), t = x - i; return [0, 1, 2].map(function (d) { return k[i][d] + (k[i + 1][d] - k[i][d]) * t; }); }
        for (var n = 1; n < order.length; n++) for (var u = 0; u < 12; u++) {
          var a = sticks[order[n - 1]], b = sticks[order[n]], quad = [along(a, u / 12), along(b, u / 12), along(b, (u + 1) / 12), along(a, (u + 1) / 12)];
          if (Math.abs(quad[0][0] + quad[2][0]) > 2 * W || Math.abs(quad[0][1] + quad[2][1]) > 2 * H) continue;
          [0, 1, 2, 0, 2, 3].forEach(function (i) { fp.push.apply(fp, quad[i]); fc.push(c[0], c[1], c[2], 150); });
        }
      });
      add('fault', batch(fp, fc, gl.TRIANGLES)); add('sticks', batch(sl, sc, gl.LINES));
    }
    extra = out;
  }

  /* ---------- seismic planes ---------- */
  function seisKey(dir) { var s = st(), v = s[dir]; return v === '' || !API.seis.vol ? '' : [dir, v, s.colours, API.seis.vol.name, G.zmin, G.zmax].join(); }
  function seisColour(a, style) { // a from -1 to 1
    var u = Math.abs(a), end = style === 'grey' ? (a > 0 ? [0, 0, 0] : [255, 255, 255]) : style === 'rwk' ? (a > 0 ? [200, 30, 30] : [0, 0, 0]) : (a > 0 ? [190, 24, 24] : [20, 70, 170]);
    var base = style === 'grey' ? [150, 150, 150] : [255, 255, 255];
    return [0, 1, 2].map(function (i) { return base[i] + (end[i] - base[i]) * u; });
  }
  function dropTex(t) { if (t && t.tex && gl) { gl.deleteTexture(t.tex); drop(t); } }
  function dropSeis() { dropTex(seisTex.il); dropTex(seisTex.xl); seisTex = {}; }
  function loadSeis(dir) {
    var key = seisKey(dir), vol = API.seis.vol;
    if (!key || !gl || !G.td) return;
    if (seisTex[dir] && seisTex[dir].key === key) return;
    dropTex(seisTex[dir]);
    var slot = seisTex[dir] = { key: key }, number = +st()[dir], k = dir === 'il' ? vol.aOf(number) : vol.bOf(number), n = dir === 'il' ? vol.nXl : vol.nIl, max = dir === 'il' ? vol.nIl : vol.nXl;
    if (!(k >= 0 && k < max)) { slot.note = (dir === 'il' ? 'Inline ' : 'Crossline ') + number + ' is not in this survey.'; return; }
    var at = function (q) { return dir === 'il' ? vol.xy(k, q) : vol.xy(q, k); }, p0 = at(0), p1 = at(n - 1), t0 = 0, t1 = 1;
    [[0, G.x0, G.x0 + G.nx * G.dx], [1, G.y0, G.y0 + G.ny * G.dy]].forEach(function (a) { // keep the part inside the model area
      var d = p1[a[0]] - p0[a[0]];
      if (Math.abs(d) < 1e-9) { if (p0[a[0]] < a[1] || p0[a[0]] > a[2]) t1 = -1; return; }
      var u = (a[1] - p0[a[0]]) / d, v = (a[2] - p0[a[0]]) / d; t0 = Math.max(t0, Math.min(u, v)); t1 = Math.min(t1, Math.max(u, v));
    });
    var q0 = Math.ceil(t0 * (n - 1)), q1 = Math.floor(t1 * (n - 1));
    if (!(q1 > q0)) { slot.note = (dir === 'il' ? 'Inline ' : 'Crossline ') + number + ' does not cross the model area.'; return; }
    var pad = (G.zmax - G.zmin) * .25 + 20, za = G.zmin - pad, zb = G.zmax + pad, style = st().colours;
    Promise.all([vol.section(dir, k), window.OHSegy.loud(vol)]).then(function (r) {
      if (seisTex[dir] !== slot) return;
      var sec = r[0], clip = r[1], w = Math.min(1024, q1 - q0 + 1), h = 512, c = document.createElement('canvas'); c.width = w; c.height = h;
      var g = c.getContext('2d'), img = g.createImageData(w, h), rows = [];
      for (var y = 0; y < h; y++) rows.push(vol.sample(G.td.t(za + (zb - za) * y / (h - 1))));
      for (var x = 0; x < w; x++) {
        var q = q0 + Math.round((q1 - q0) * x / (w - 1)), off = q * sec.ns;
        for (y = 0; y < h; y++) {
          var s = rows[y], i = Math.floor(s), v = i >= 0 && i < sec.ns - 1 ? sec.data[off + i] + (sec.data[off + i + 1] - sec.data[off + i]) * (s - i) : NaN, m = (y * w + x) * 4;
          if (v !== v) continue;
          var col = seisColour(Math.max(-1, Math.min(1, v / clip)), style); img.data[m] = col[0]; img.data[m + 1] = col[1]; img.data[m + 2] = col[2]; img.data[m + 3] = 255;
        }
      }
      g.putImageData(img, 0, 0);
      var tex = gl.createTexture(); gl.bindTexture(gl.TEXTURE_2D, tex); gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, gl.RGBA, gl.UNSIGNED_BYTE, c);
      [[gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE], [gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_MAG_FILTER, gl.LINEAR]].forEach(function (p) { gl.texParameteri(gl.TEXTURE_2D, p[0], p[1]); });
      var o = mid(), A = at(q0), B = at(q1), xa = A[0] - G.x0 - o.x, ya = A[1] - G.y0 - o.y, xb = B[0] - G.x0 - o.x, yb = B[1] - G.y0 - o.y, top = za - o.z, bot = zb - o.z;
      slot.tex = tex; slot.p = buffer(new Float32Array([xa, ya, top, xb, yb, top, xb, yb, bot, xa, ya, top, xb, yb, bot, xa, ya, bot])); slot.t = buffer(new Float32Array([0, 0, 1, 0, 1, 1, 0, 0, 1, 1, 0, 1]));
      slot.end = [xa, ya, top]; slot.label = (dir === 'il' ? 'Inline ' : 'Crossline ') + number;
      render();
    }).catch(function (e) { slot.note = e.message; API.say('Seismic line: ' + e.message, true); });
  }

  /* ---------- camera and drawing ---------- */
  function ve() { var s = st(); if (s.ve !== '') return +s.ve; var span = Math.max(G.nx * G.dx, G.ny * G.dy), h = Math.max(1, G.zmax - G.zmin); return Math.max(1, Math.min(50, Math.round(.3 * span / h))); }
  function basis() {
    var a = cam.az * Math.PI / 180, e = cam.el * Math.PI / 180, f = [Math.sin(a), Math.cos(a)];
    return { r: [Math.cos(a), -Math.sin(a), 0], u: [f[0] * Math.sin(e), f[1] * Math.sin(e), Math.cos(e)], d: [f[0] * Math.cos(e), f[1] * Math.cos(e), -Math.sin(e)], ve: ve() };
  }
  function projector(B, w, h) { // local x, y, depth -> pixel
    return function (x, y, z) { var Z = -z * B.ve; return [w / 2 + cam.panx + cam.s * (B.r[0] * x + B.r[1] * y), h / 2 + cam.pany - cam.s * (B.u[0] * x + B.u[1] * y + B.u[2] * Z)]; };
  }
  function fit(w, h) {
    var B = basis(), o = mid(), mx = 1e-9, my = 1e-9, up = (G.zmax - G.zmin) * .3;
    for (var c = 0; c < 8; c++) { var x = c & 1 ? o.x : -o.x, y = c & 2 ? o.y : -o.y, Z = -(c & 4 ? G.zmax - o.z : G.zmin - up - o.z) * B.ve; mx = Math.max(mx, Math.abs(B.r[0] * x + B.r[1] * y)); my = Math.max(my, Math.abs(B.u[0] * x + B.u[1] * y + B.u[2] * Z)); }
    cam.s = Math.min((w - 250) / 2 / mx, (h - 80) / 2 / my); if (!(cam.s > 0)) cam.s = Math.min(w / 3 / mx, h / 3 / my); cam.panx = 30; cam.pany = 6;
  }
  var asked = false; function render() { if (asked) return; asked = true; requestAnimationFrame(function () { asked = false; renderNow(); }); }
  function renderNow() {
    if (!ui || !showing) return;
    var box = ui.plate, w = box.clientWidth, h = box.clientHeight, dpr = window.devicePixelRatio || 1;
    if (!w || !h) return;
    [ui.cv, ui.over].forEach(function (c) { if (c.width !== Math.round(w * dpr) || c.height !== Math.round(h * dpr)) { c.width = Math.round(w * dpr); c.height = Math.round(h * dpr); } });
    var g = ui.over.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, h);
    if (gl) { gl.viewport(0, 0, ui.cv.width, ui.cv.height); gl.clearColor(1, 1, 1, 1); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT); }
    ui.msg.textContent = problem || glBad || building;
    ui.msg.hidden = !ui.msg.textContent;
    if (!G || G.tops === undefined || !gl) return;
    if (!cam.s || Math.abs(w - cam.w) > .12 * cam.w || Math.abs(h - cam.h) > .12 * cam.h) { fit(w, h); cam.w = w; cam.h = h; }
    var B = basis(), s = st(), R = Math.hypot(G.nx * G.dx, G.ny * G.dy, (G.zmax - G.zmin) * B.ve * 4) * 2 || 1, X = 2 * cam.s / w, Y = 2 * cam.s / h;
    var m = new Float32Array([X * B.r[0], Y * B.u[0], B.d[0] / R, 0, X * B.r[1], Y * B.u[1], B.d[1] / R, 0, 0, -B.ve * Y * B.u[2], -B.ve * B.d[2] / R, 0, 2 * cam.panx / w, -2 * cam.pany / h, 0, 1]);
    if (gl) {
      gl.enable(gl.DEPTH_TEST); gl.depthFunc(gl.LEQUAL);
      var ap, ac, ua;
      var use = function () { gl.useProgram(prog); gl.uniformMatrix4fv(gl.getUniformLocation(prog, 'm'), false, m); ap = gl.getAttribLocation(prog, 'p'); ac = gl.getAttribLocation(prog, 'c'); ua = gl.getUniformLocation(prog, 'a'); gl.enableVertexAttribArray(ap); gl.enableVertexAttribArray(ac); };
      var put = function (b, alpha) { if (!b || !b.n) return; gl.bindBuffer(gl.ARRAY_BUFFER, b.p); gl.vertexAttribPointer(ap, 3, gl.FLOAT, false, 0, 0); gl.bindBuffer(gl.ARRAY_BUFFER, b.c); gl.vertexAttribPointer(ac, 4, gl.UNSIGNED_BYTE, true, 0, 0); gl.uniform1f(ua, alpha === undefined ? 1 : alpha); gl.drawArrays(b.mode, 0, b.n); };
      use();
      gl.enable(gl.POLYGON_OFFSET_FILL); gl.polygonOffset(1, 1);
      if (s.cells && mesh) put(mesh.tri);
      if (extra && s.surfaces) put(extra.surf);
      gl.disable(gl.POLYGON_OFFSET_FILL);
      gl.enable(gl.BLEND); gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
      if (s.cells && mesh) put(mesh.edge);
      if (extra) { put(extra.box); if (s.surfaces) put(extra.lines); put(extra.sticks); }
      gl.disable(gl.BLEND);
      ['il', 'xl'].forEach(function (dir) {
        var t = seisTex[dir];
        if (!t || !t.tex || t.key !== seisKey(dir)) return;
        gl.disableVertexAttribArray(ac); gl.useProgram(tprog); gl.uniformMatrix4fv(gl.getUniformLocation(tprog, 'm'), false, m);
        var tp = gl.getAttribLocation(tprog, 'p'), tt = gl.getAttribLocation(tprog, 't'); gl.enableVertexAttribArray(tp); gl.enableVertexAttribArray(tt);
        gl.bindBuffer(gl.ARRAY_BUFFER, t.p); gl.vertexAttribPointer(tp, 3, gl.FLOAT, false, 0, 0); gl.bindBuffer(gl.ARRAY_BUFFER, t.t); gl.vertexAttribPointer(tt, 2, gl.FLOAT, false, 0, 0); gl.bindTexture(gl.TEXTURE_2D, t.tex); gl.drawArrays(gl.TRIANGLES, 0, 6);
        gl.disableVertexAttribArray(tt); use();
      });
      if (extra) { gl.enable(gl.BLEND); gl.depthMask(false); put(extra.fault); put(extra.contact); gl.depthMask(true); put(extra.contactLine); gl.disable(gl.BLEND); }
    }
    overlay(g, w, h, B);
  }

  function text(g, t, x, y, align, color, bold) {
    g.font = (bold ? '600 ' : '') + '13px ' + API.D.FONT; g.textAlign = align || 'left'; g.textBaseline = 'middle';
    g.lineWidth = 3; g.strokeStyle = 'rgba(255,255,255,.92)'; g.strokeText(t, x, y); g.fillStyle = color || '#17202e'; g.fillText(t, x, y);
  }
  function line(g, pts, color, wide) { g.strokeStyle = color; g.lineWidth = wide || 1; g.beginPath(); pts.forEach(function (p, i) { g[i ? 'lineTo' : 'moveTo'](p[0], p[1]); }); g.stroke(); }
  function overlay(g, w, h, B) {
    var s = st(), o = mid(), P = projector(B, w, h), z0 = G.zmin - o.z, z1 = G.zmax - o.z, span = G.zmax - G.zmin;
    var corner = [[-o.x, -o.y], [o.x, -o.y], [o.x, o.y], [-o.x, o.y]];
    /* depth scale on the upright edge furthest to the left */
    var left = corner.slice().sort(function (a, b) { return P(a[0], a[1], 0)[0] - P(b[0], b[1], 0)[0]; })[0], step = API.D.nice(span, 5) || 1;
    if (cam.el < 80) {
      for (var v = Math.ceil(G.zmin / step) * step; v <= G.zmax + 1e-9; v += step) { var p = P(left[0], left[1], v - o.z); line(g, [[p[0] - 5, p[1]], p], '#5a6577'); text(g, API.dep(+v.toFixed(3), step < 1 ? 1 : 0), p[0] - 8, p[1], 'right', '#5a6577'); }
      var head = P(left[0], left[1], z0); text(g, 'Depth, m below sea level', head[0] - 8, head[1] - 18, 'right', '#5a6577');
    }
    /* east and north along the two lower edges nearest to the viewer */
    var near = function (a, b) { return (B.d[0] * (a[0] + b[0]) + B.d[1] * (a[1] + b[1])); };
    var edges = [[corner[0], corner[1], 'East'], [corner[3], corner[2], 'East'], [corner[0], corner[3], 'North'], [corner[1], corner[2], 'North']];
    ['East', 'North'].forEach(function (name) {
      var e = edges.filter(function (q) { return q[2] === name; }).sort(function (a, b) { return near(a[0], a[1]) - near(b[0], b[1]); })[0];
      var a = P(e[0][0], e[0][1], z1), b = P(e[1][0], e[1][1], z1), c = P(0, 0, z1), mx = (a[0] + b[0]) / 2, my = (a[1] + b[1]) / 2, out = Math.hypot(mx - c[0], my - c[1]) || 1, dx = (mx - c[0]) / out, dy = (my - c[1]) / out;
      if (Math.hypot(b[0] - a[0], b[1] - a[1]) < 90) return;
      var len = name === 'East' ? G.nx * G.dx : G.ny * G.dy, from = name === 'East' ? G.x0 : G.y0;
      text(g, name + ' ' + API.dep(from, 0) + ' to ' + API.dep(from + len, 0) + ' m', mx + dx * 26, my + dy * 26, 'center');
    });
    if (s.surfaces && extra) extra.contours.forEach(function (c) { var p = P(c.x, c.y, c.z); text(g, c.text, p[0], p[1], 'center'); });
    if (isFinite(G.contact) && s.contactShown && G.contact >= G.zmin && G.contact <= G.zmax) { var right = corner.slice().sort(function (a, b) { return P(b[0], b[1], 0)[0] - P(a[0], a[1], 0)[0]; })[0], cp = P(right[0], right[1], G.contact - o.z); var label = 'Water contact ' + API.dep(G.contact, 1) + ' m'; g.font = '600 13px ' + API.D.FONT; text(g, label, Math.min(cp[0] + 6, w - g.measureText(label).width - 4), cp[1], 'left', '#0b5fa5', true); }
    ['il', 'xl'].forEach(function (dir) { var t = seisTex[dir]; if (t && t.tex && t.key === seisKey(dir)) { var p = P(t.end[0], t.end[1], t.end[2]); text(g, t.label, p[0], p[1] - 9, 'center'); } });
    if (s.wells) drawWells(g, P, B);
    if (extra && extra.labels && s.contactShown) extra.labels.forEach(function (c) { var p = P(c.x, c.y, c.z); text(g, c.text, p[0], p[1], 'center', '#0b5fa5', true); });
    if (picked) { var k = picked.k, q = M.corners(G, picked.i, picked.j, k), x0 = picked.i * G.dx - o.x, y0 = picked.j * G.dy - o.y, V = [[x0, y0, q[0]], [x0 + G.dx, y0, q[1]], [x0 + G.dx, y0 + G.dy, q[3]], [x0, y0 + G.dy, q[2]], [x0, y0, q[4]], [x0 + G.dx, y0, q[5]], [x0 + G.dx, y0 + G.dy, q[7]], [x0, y0 + G.dy, q[6]]].map(function (p) { return P(p[0], p[1], p[2] - o.z); });
      [[0, 1, 2, 3, 0], [4, 5, 6, 7, 4], [0, 4], [1, 5], [2, 6], [3, 7]].forEach(function (l) { line(g, l.map(function (i) { return V[i]; }), '#e600a9', 2); });
      var c = M.cell(G, picked.i, picked.j, picked.k, fvf()), rows = ['i ' + (c.i + 1) + ', j ' + (c.j + 1) + ', k ' + (c.k + 1) + ' in ' + c.zone, 'top ' + API.dep(c.top, 1) + ' m, ' + API.dep(c.base - c.top, 2) + ' m thick', 'porosity ' + API.n(c.phi, 3) + ', Sw ' + API.n(c.sw, 3), 'net to gross ' + API.n(c.ntg, 2) + ', Vsh ' + API.n(c.vsh, 2), G.wet && G.wet[(picked.k / G.nl) | 0] ? 'counted as a water zone' : c.above < 1 ? Math.round(100 * c.above) + '% above the water contact' : c.atWell ? 'a well passes through this cell' : 'filled from the wells'];
      g.fillStyle = 'rgba(255,255,255,.95)'; g.fillRect(8, 40, 208, rows.length * 18 + 8); g.strokeStyle = '#e600a9'; g.lineWidth = 1; g.strokeRect(8.5, 40.5, 207, rows.length * 18 + 7);
      rows.forEach(function (r, i) { text(g, r, 15, 53 + i * 18, 'left', '#17202e', !i); });
    }
    /* north arrow */
    var nx = B.r[1], ny = -B.u[1], nl = Math.hypot(nx, ny) || 1, ax = w - 34, ay = 36; nx /= nl; ny /= nl;
    line(g, [[ax - nx * 16, ay - ny * 16], [ax + nx * 16, ay + ny * 16]], '#17202e', 2);
    g.fillStyle = '#17202e'; g.beginPath(); g.moveTo(ax + nx * 20, ay + ny * 20); g.lineTo(ax + nx * 7 - ny * 6, ay + ny * 7 + nx * 6); g.lineTo(ax + nx * 7 + ny * 6, ay + ny * 7 - nx * 6); g.fill();
    text(g, 'N', ax + nx * 31, ay + ny * 31, 'center', '#17202e', true);
    text(g, 'Height stretched ' + API.dep(B.ve, 1) + ' times', 10, 16, 'left', '#5a6577');
    legend(g, w, h);
  }
  function legend(g, w, h) {
    var s = st(), prop = s.cells ? s.prop : 'DEPTH', title = PROPS.filter(function (p) { return p[0] === prop; })[0][1], x = 12, y = h - 46;
    if (!s.cells && !s.surfaces) return;
    if (prop === 'ZONE') { G.zones.forEach(function (z, i) { var yy = h - 20 - (G.zones.length - 1 - i) * 18; g.fillStyle = API.D.UNITS[i % API.D.UNITS.length]; g.fillRect(x, yy - 6, 14, 12); text(g, z, x + 20, yy); }); return; }
    if (prop === 'FAC') { var F = facs(), ks = G.fill && G.fill.codes || []; ks.forEach(function (c, i) { var yy = h - 20 - (ks.length - 1 - i) * 18; g.fillStyle = (F[c] || {}).color || '#999'; g.fillRect(x, yy - 6, 14, 12); text(g, facName(c), x + 20, yy); }); return; }
    var sc = s.cells && mesh ? mesh.scale : [G.zmin, G.zmax];
    if (prop === 'PERM') title = 'Permeability, mD'; if (prop === 'COL') title = 'Pure oil or gas under each cell, m';
    if (prop === 'HC') title = 'Oil or gas, share of the rock volume';
    if (prop === 'SW' && R.known(G)) title += ' (1 below the contact)';
    if (prop === 'DEPTH') title = 'Depth, m below sea level';
    text(g, title, x, y - 8, 'left', '#17202e', true);
    for (var i = 0; i < 200; i++) { var c = ramp(prop, i / 199); g.fillStyle = 'rgb(' + c.map(Math.round).join() + ')'; g.fillRect(x + i, y + 4, 1.5, 12); }
    g.strokeStyle = '#8b95a6'; g.lineWidth = 1; g.strokeRect(x + .5, y + 4.5, 200, 11);
    for (i = 0; i <= 4; i++) { var v = sc[0] + (sc[1] - sc[0]) * i / 4; text(g, prop === 'PERM' ? String(+Math.pow(10, v).toPrecision(1)) : prop === 'DEPTH' ? API.dep(v, 0) : prop === 'COL' ? API.n(v, 1) : String(+v.toFixed(3)), x + 50 * i, y + 27, i === 0 ? 'left' : i === 4 ? 'right' : 'center', '#5a6577'); }
  }
  /* The log beside a well as [depth, value 0 to 1, pay], read once per grid: turning the picture must not read every sample again. */
  var logsOf = { G: null, log: '', by: new Map() };
  function logLine(w, z0, z1, n) {
    var s = st(); if (logsOf.G !== G || logsOf.log !== s.log) logsOf = { G: G, log: s.log, by: new Map() };
    var data = API.get(w, s.log === 'GR' ? '@GR' : '=PHIE'), had = logsOf.by.get(w.id); if (had && had.calc === w.calc && had.data === data) return had;
    var o = { calc: w.calc, data: data, rows: [], bottom: M.tvdssAt(w, w.depth[w.depth.length - 1]) }, f = w.unit === 'ft' ? .3048 : 1, i = 0, pay = w.calc.PAY, zi = M.tvdssAt(w, w.depth[0]);
    if (data) for (var q = 0; q <= n; q++) {
      var z = z0 + (z1 - z0) * q / n; while (i < w.depth.length - 1 && zi < z) zi = M.tvdssAt(w, w.depth[++i]);
      var v = Math.abs(zi - z) < Math.max(w.h[i] * f, (G.zmax - G.zmin) / n) * 1.5 ? data[i] : NaN;
      o.rows.push(v === v ? [z, Math.max(0, Math.min(1, s.log === 'GR' ? v / 150 : v / .35)), pay && pay[i] === 1] : null);
    }
    o.tops = G.zones.map(function (name) { var k = (w.zones || []).filter(function (q) { return String(q.name).trim().toUpperCase() === name.toUpperCase(); })[0]; return k ? M.tvdssAt(w, k.top) : NaN; });
    logsOf.by.set(w.id, o); return o;
  }
  function drawWells(g, P, B) {
    var names = [], s = st(), o = mid(), span = G.zmax - G.zmin, stick = span * .22, deepest = G.zmax + span * .06;
    located().forEach(function (w) {
      var x = w.x - G.x0 - o.x, y = w.y - G.y0 - o.y;
      if (Math.abs(x) > o.x + 1e-6 || Math.abs(y) > o.y + 1e-6) return;
      var L = logLine(w, G.zmin - span * .06, deepest, 260), top = G.zmin - stick, bottom = Math.min(deepest, Math.max(G.zmin, L.bottom));
      var a = P(x, y, top - o.z), b = P(x, y, bottom - o.z);
      if (s.log !== 'none') {
        var last = null;
        for (var q = 0; q < L.rows.length; q++) {
          var row = L.rows[q]; if (!row) { last = null; continue; }
          var p = P(x, y, row[0] - o.z), u = row[1], px = 4 + u * 30, cur = [p[0] + px, p[1], u];
          if (last) { g.fillStyle = s.log === 'GR' ? API.D.ramp(u) : '#6fa3cc'; g.beginPath(); g.moveTo(last[0] - last[3], last[1]); g.lineTo(last[0], last[1]); g.lineTo(cur[0], cur[1]); g.lineTo(p[0], p[1]); g.fill(); line(g, [[last[0], last[1]], [cur[0], cur[1]]], '#17202e', .7); }
          last = [cur[0], cur[1], u, px];
          if (row[2]) { g.fillStyle = '#1c9a1c'; g.fillRect(p[0] - 9, p[1] - 1.5, 7, 3.5); }
        }
      }
      line(g, [a, b], '#fff', 4); line(g, [a, b], '#17202e', 2);
      L.tops.forEach(function (t) { if (t !== t) return; var p = P(x, y, t - o.z); line(g, [[p[0] - 6, p[1]], [p[0] + 6, p[1]]], '#17202e', 2); });
      g.fillStyle = '#17202e'; g.beginPath(); g.arc(a[0], a[1], 3.5, 0, 7); g.fill();
      names.push([w.name, a[0], a[1] - 12]);
    });
    /* names go on last, over every stick and log, and step up when two would collide */
    /* half a pixel more than the test asks for: with exactly 15, rounding could move a name to the same place for ever */
    names.sort(function (p, q) { return q[2] - p[2]; }).forEach(function (n, i) { for (var j = 0; j < i; j++) if (Math.abs(names[j][1] - n[1]) < 80 && Math.abs(names[j][2] - n[2]) < 15) { n[2] = names[j][2] - 15.5; j = -1; } text(g, n[0], n[1], n[2], 'center', '#17202e', true); });
  }

  /* ---------- mouse ---------- */
  function pickAt(px, py) {
    if (!G || !mesh || !st().cells) return;
    var w = ui.plate.clientWidth, h = ui.plate.clientHeight, B = basis(), sx = (px - w / 2 - cam.panx) / cam.s, sy = -(py - h / 2 - cam.pany) / cam.s;
    var O = [B.r[0] * sx + B.u[0] * sy, B.r[1] * sx + B.u[1] * sy, -(B.u[2] * sy) / B.ve], D = [B.d[0], B.d[1], -B.d[2] / B.ve], pos = mesh.pos, best = Infinity, hit = -1;
    for (var t = 0; t < pos.length; t += 9) {
      var ax = pos[t], ay = pos[t + 1], az = pos[t + 2], e1x = pos[t + 3] - ax, e1y = pos[t + 4] - ay, e1z = pos[t + 5] - az, e2x = pos[t + 6] - ax, e2y = pos[t + 7] - ay, e2z = pos[t + 8] - az;
      var qx = D[1] * e2z - D[2] * e2y, qy = D[2] * e2x - D[0] * e2z, qz = D[0] * e2y - D[1] * e2x, det = e1x * qx + e1y * qy + e1z * qz;
      if (det > -1e-9 && det < 1e-9) continue;
      var tx = O[0] - ax, ty = O[1] - ay, tz = O[2] - az, u = (tx * qx + ty * qy + tz * qz) / det;
      if (u < 0 || u > 1) continue;
      var rx = ty * e1z - tz * e1y, ry = tz * e1x - tx * e1z, rz = tx * e1y - ty * e1x, v = (D[0] * rx + D[1] * ry + D[2] * rz) / det;
      if (v < 0 || u + v > 1) continue;
      var d = (e2x * rx + e2y * ry + e2z * rz) / det;
      if (d < best) { best = d; hit = (t / 18) | 0; }
    }
    if (hit < 0) picked = null;
    else { var id = mesh.faces[2 * hit], nc = G.nx * G.ny, k = (id / nc) | 0, r = id - k * nc; picked = { i: r % G.nx, j: (r / G.nx) | 0, k: k }; }
    API.redraw(); render();
  }
  function zoom(f, x, y) {
    if (!cam.s) renderNow();
    var w = ui.plate.clientWidth, h = ui.plate.clientHeight; if (x === undefined) { x = w / 2; y = h / 2; }
    var cx = x - w / 2 - cam.panx, cy = y - h / 2 - cam.pany, s = Math.max(1e-4, cam.s * f), k = s / cam.s; cam.panx -= cx * (k - 1); cam.pany -= cy * (k - 1); cam.s = s; render();
  }
  function turn(da, de) { cam.az = (cam.az + da + 360) % 360; cam.el = Math.max(0, Math.min(90, cam.el + de)); render(); }
  function view(az, el) { cam.az = az; cam.el = el; cam.s = 0; render(); }

  function savePicture() {
    if (!G || !gl) { API.say('There is no 3D picture to save.', true); return; }
    renderNow();
    var c = document.createElement('canvas'); c.width = ui.cv.width; c.height = ui.cv.height;
    var g = c.getContext('2d'); g.drawImage(ui.cv, 0, 0); g.drawImage(ui.over, 0, 0);
    c.toBlob(function (b) { API.download('openhole-3d-model.png', b, 'image/png'); });
  }

  /* ---------- the stage ---------- */
  function propList() { var on = st().res.facies.on; return PROPS.filter(function (q) { return on || q[0] !== 'FAC'; }); }
  function fillProps() { var l = propList(), o = ui.prop; if (l.length !== o.options.length) { o.textContent = ''; l.forEach(function (q) { o.append(API.el('option', { value: q[0], text: q[1] })); }); } if (!l.some(function (q) { return q[0] === st().prop; })) st().prop = 'PHIE'; o.value = st().prop; }
  function stage(box, api) {
    API = api;
    var el = api.el;
    function b(text, fn, title) { var x = api.button(text, fn); if (title) x.title = title; return x; }
    ui = {};
    ui.move = b('Drag moves', function () { cam.move = !cam.move; ui.move.setAttribute('aria-pressed', cam.move); }, 'When on, dragging slides the picture instead of turning it'); ui.move.setAttribute('aria-pressed', 'false');
    ui.prop = api.choose('', propList(), st().prop, function (v) { st().prop = v; keep(); refreshMesh(); }); ui.prop.setAttribute('aria-label', 'Colour the cells by');
    ui.ve = el('input', { type: 'range', min: 1, max: 50, step: 1, 'aria-label': 'Height stretch', oninput: function () { st().ve = +ui.ve.value; render(); }, onchange: keep });
    ui.cv = el('canvas', { 'aria-hidden': 'true' });
    ui.over = el('canvas', { tabindex: '0', role: 'img', 'aria-label': '3D view of the model. Drag to turn, shift and drag to move, scroll to zoom, click a cell to read it.', style: 'cursor:grab' });
    ui.msg = el('p', { class: 'message', style: 'position:absolute;left:12px;right:80px;top:40px;z-index:2', hidden: true });
    ui.plate = el('div', { class: 'plate' }, [ui.cv, ui.over, ui.msg]);
    function small(text, label, fn) { var x = b(text, fn, label); x.setAttribute('aria-label', label); return x; }
    box.append(ui.bar = el('div', { class: 'sbar tight' }, [
      el('span', { text: 'Turn' }), small('\u2190', 'Turn left', function () { turn(-15, 0); }), small('\u2192', 'Turn right', function () { turn(15, 0); }), small('\u2191', 'Look from higher up', function () { turn(0, 10); }), small('\u2193', 'Look from lower down', function () { turn(0, -10); }),
      el('span', { text: 'Zoom' }), small('\u2212', 'Zoom out', function () { zoom(.8); }), small('+', 'Zoom in', function () { zoom(1.25); }),
      el('span', { text: 'View' }), b('Top', function () { view(0, 90); }, 'Look from above'), b('South', function () { view(0, 0); }, 'Look from the south'), b('Reset', function () { view(35, 30); }, 'Go back to the start view'), ui.move,
      el('label', {}, ['Colour', ui.prop]), el('label', { title: 'Height stretch' }, ['Stretch', ui.ve]),
      b('Save picture', savePicture)
    ]), ui.plate);
    var drag = null;
    ui.over.addEventListener('pointerdown', function (e) { drag = { x: e.clientX, y: e.clientY, far: 0, pan: cam.move || e.shiftKey || e.button > 0 }; ui.over.setPointerCapture(e.pointerId); });
    ui.over.addEventListener('pointermove', function (e) {
      if (!drag) return; var dx = e.clientX - drag.x, dy = e.clientY - drag.y; drag.x = e.clientX; drag.y = e.clientY; drag.far += Math.abs(dx) + Math.abs(dy);
      if (drag.pan) { cam.panx += dx; cam.pany += dy; render(); } else turn(-dx * .4, dy * .3);
    });
    ui.over.addEventListener('pointerup', function (e) { var d = drag; drag = null; if (d && d.far < 4 && e.button === 0) { var r = ui.over.getBoundingClientRect(); pickAt(e.clientX - r.left, e.clientY - r.top); } });
    ui.over.addEventListener('contextmenu', function (e) { e.preventDefault(); });
    ui.over.addEventListener('wheel', function (e) { e.preventDefault(); var r = ui.over.getBoundingClientRect(); zoom(Math.exp(-e.deltaY * .0012), e.clientX - r.left, e.clientY - r.top); }, { passive: false });
    // the graphics driver can take the 3D picture away (sleep, a driver reset, too many contexts): build it again when it is given back
    ui.cv.addEventListener('webglcontextlost', function (e) { e.preventDefault(); meshToken++; mesh = null; extra = null; seisTex = {}; });
    ui.cv.addEventListener('webglcontextrestored', function () { startGL(); if (showing && G) { refreshMesh(); if (st().il !== '') loadSeis('il'); if (st().xl !== '') loadSeis('xl'); } });
    startGL();
    api.seis.on(function (what) { if (showing) { if (what === 'faults') buildExtra(); if (!ensure()) render(); else api.redraw(); } });
  }
  function onShow(api) {
    API = api; showing = true;
    fillProps();
    var changed = ensure();
    if (G && !building) { if (!changed) { if (!mesh || mesh.prop !== st().prop) refreshMesh(); else render(); } ui.ve.value = ve(); }
    else render();
  }
  function onHide() { showing = false; }

  /* ---------- side panels, one per step ---------- */
  var U = null, uncertain = null, uncToken = 0, uncBusy = '', wellProp = 'PHIE', varioOf = 'PHIE', volBy = 'zone', wellZone = 0;
  function p(t, cls) { return API.el('p', { class: cls || 'plotnote', text: t }); }
  function frame(box, api, title, lead) { // the part all steps share. Returns an add function, or null when there is no model to show
    API = api; var s = st(), el = api.el;
    var add = function () { [].forEach.call(arguments, function (x) { [].concat(x).forEach(function (n) { if (n) box.append(n); }); }); };
    add(api.heading(title, lead));
    if (ui && ui.bar) ui.bar.hidden = !located().length;
    if (!located().length) { add(p('No open well has a map position. A model needs X and Y for at least one well. LAS files carry them as XCOORD and YCOORD.', 'lead'), el('div', { class: 'row' }, [api.button('Open files', function () { window.OHFiles.again(); }, 'b main')])); return null; }
    if (showing) ensure();
    var far = placed().filter(function (w) { return located().indexOf(w) < 0; }); if (far.length) add(p(far.map(function (w) { return w.name; }).join(', ') + (far.length > 1 ? ' lie' : ' lies') + ' more than 100 km from the other wells, so the model leaves ' + (far.length > 1 ? 'them' : 'it') + ' out.', 'plotnote no'));
    if (problem) add(p(problem, 'lead no'));
    if (building) add(p(building));
    if (ui && ui.ve && G && G.tops) ui.ve.value = ve();
    if (ui && ui.prop) fillProps();
    add.s = s; return add;
  }
  function ready() { return G && G.tops && G.fill; }
  function next(page, text) { return API.el('div', { class: 'row', style: 'margin-top:18px' }, [API.button(text + ' \u2192', function () { API.go(page); }, 'b main')]); }
  function fold(api, key, title, kids) {
    var el = api.el, d = el('details', { class: 'more' }, [el('summary', { text: title })].concat(kids.filter(Boolean)));
    if (opened[key]) d.open = true;
    d.addEventListener('toggle', function () { if (opened[key] !== d.open) { opened[key] = d.open; if (d.open && d.querySelector('canvas')) API.redraw(); } });
    return d;
  }
  /* A number box on any settings object. Empty means: work it out. */
  function box1(o, key, label, small, placeholder, after) {
    var el = API.el, i = el('input', { type: 'text', inputmode: 'decimal', value: o[key] === '' || o[key] === undefined ? '' : o[key], placeholder: placeholder === undefined ? '' : placeholder, onchange: function () {
      var v = i.value.trim().replace(',', '.');
      if (v !== '' && !isFinite(+v)) { i.setAttribute('aria-invalid', 'true'); return; }
      o[key] = v === '' ? '' : +v; keep(); (after || rebuild)();
    } });
    return API.field(label, small, i);
  }
  function typed(api, label, key, placeholder, small, after) { return box1(st(), key, label, small, placeholder, after); }
  function rebuild() { ensure(); API.redraw(); if (G && !building) { if (extra) buildExtra(); refreshMesh(); } }
  function pickOne(o, key, label, list, small, after) { return API.choose(label, list, String(o[key]), function (v) { o[key] = v; keep(); if (after) after(v); rebuild(); }, small); }
  function chosen(api, label, key, list, small) { return pickOne(st(), key, label, list, small); }
  function tick(o, key, label) { var i = API.el('input', { type: 'checkbox', onchange: function () { o[key] = i.checked; keep(); rebuild(); } }); i.checked = !!o[key]; return API.el('label', { class: 'check' }, [i, label]); }
  function tab(head, rows) { var el = API.el; return el('div', { class: 'wide' }, el('table', {}, [el('thead', {}, el('tr', {}, head.map(function (t) { return el('th', { text: t }); }))), el('tbody', {}, rows.map(function (r) { return el('tr', {}, r.map(function (t) { return t && t.nodeType ? el('td', {}, t) : el('td', { text: t }); })); }))])); }
  function big(x) { var a = x / 1e6; return a >= 100 ? API.dep(a, 0) : a >= 1 ? API.n(a, 2) : API.n(a, 3); }
  function facName(c) { var f = facs()[c]; return f ? f.name : 'Class ' + c; }
  function facs() { // names and colours of the facies in use
    if (st().res.facies.from !== 'log') return { 0: { name: 'Shale', color: '#8d8778' }, 1: { name: 'Sand', color: '#ffd84a' } };
    var o = {}, L = window.OHPages.facies && window.OHPages.facies.legend; if (L) wells().forEach(function (w) { L(w).forEach(function (c) { if (!o[c.id]) o[c.id] = c; }); }); return o;
  }

  /* 1. Structure */
  function drawStructure(box, api) {
    var el = api.el, add = frame(box, api, 'Structure', 'Surfaces from the well tops or your horizons, faults that cut them, and layers in between.'), s = st(); if (!add) return;
    var missing = wells().length - located().length, n = located().length;
    if (missing) add(p(missing + (missing > 1 ? ' wells have' : ' well has') + ' no X and Y and ' + (missing > 1 ? 'are' : 'is') + ' left out.'));
    if (ready()) add(p(G.nx + ' by ' + G.ny + ' cells of ' + api.dep(G.dx, 1) + ' by ' + api.dep(G.dy, 1) + ' m, ' + G.nk + ' layers: ' + api.dep(G.n, 0) + ' cells.', ''));
    add(p(n === 1 ? 'Only one well: every cell copies it, so this shows the method and nothing about the field.' : 'Between ' + n + ' wells this model is an idea, not a measurement.'));
    settings(add, api);
    faultPart(add);
    if (!ready()) return;
    lookPart(box, api, add, p);
    var notes = G.notes.concat(G.fill.notes);
    if (G.waiting && G.waiting.length) notes.push(API.seis.vol ? 'The picked horizons need a checkshot or a tie to turn time into depth. Until then the well tops are used.' : 'Open ' + (API.seis.state.file ? API.seis.state.file.name : 'the SEG-Y file') + ' again to use the picked horizons. Your picks are kept. Until then the well tops are used.');
    if (G.used3.length) notes.push('Horizons used: ' + G.used3.join(', ') + (API.seis.state.horizons.length && G.td ? '. Time is turned into depth ' + (G.fromMap ? 'the way the Map page is set' : 'with the average time and depth of ' + G.td.names.join(', ')) + ', then moved' : ', moved') + ' to the well tops.');
    notes.push('Wells are taken as vertical' + (wells().some(function (w) { return w.calc.TVDSS; }) ? ' for their map position; depths come from the survey where one is loaded.' : '.'));
    if (wells().some(function (w) { return w.kb === null || w.kb === undefined; })) notes.push('A well without a KB height is taken as if its depths started at sea level. Assumption: check it.');
    add(fold(api, 'notes', 'What was assumed', notes.map(function (t) { return p(t); })));
    add(next('blocked', 'Next: put the logs in the cells'));
  }
  function settings(add, api) {
    var s = st(), e = extent(), el = api.el; if (!e) return;
    var zones = M.zoneList(modelWells(located())), hs = sources();
    add(el('h4', { text: 'Grid' }),
      chosen(api, 'Area', 'area', [['wells', 'Around the wells'], ['survey', API.seis.vol && API.seis.vol.hasXY ? 'The seismic survey' : 'Seismic survey (open a SEG-Y first)']].concat(files('surface').length ? [['files', 'The depth surface']] : [])),
      s.area === 'wells' || !e.survey ? typed(api, 'Margin around wells', 'margin', String(e.margin), 'm') : null,
      typed(api, 'Cell size', 'cell', String(e.autoCell), 'm, both ways'),
      typed(api, 'Layers per zone', 'layers', '10', '', function () { s.layers = Math.max(1, Math.min(200, Math.round(+s.layers || 10))); keep(); rebuild(); }));
    var plan = M.size({ x0: e.x0, x1: e.x1, y0: e.y0, y1: e.y1, cell: e.cell, layers: s.layers, zones: e.zones });
    if (!plan.ok) add(p(api.dep(plan.n, 0) + ' cells is over the limit of ' + api.dep(M.LIMIT, 0) + '.', 'plotnote no'), el('div', { class: 'row' }, [api.button('Use the smallest cell that fits', function () { s.cell = ''; keep(); rebuild(); }, 'b main')]));
    add(el('h4', { text: 'Surfaces' }));
    var every = allZones(), on = inModel(every); if (every.length > 1) add(el('div', { class: every.length > 5 ? 'two' : '' }, every.map(function (n) { var i = el('input', { type: 'checkbox', onchange: function () { s.zones[n] = i.checked; if (!inModel(every).length) { s.zones[n] = true; api.say('The model needs at least one zone.', true); } keep(); rebuild(); } }); i.checked = on.indexOf(n) >= 0; return el('label', { class: 'check' }, [i, n + (hasPay(n) ? ', has pay' : '')]); })), p('Ticked zones are in the model. It starts with the ones that have pay.'));
    if (hs.length) zones.forEach(function (z) { ['top', 'base'].forEach(function (side) {
      var key = side + ':' + z.name, h = sourceOf(key);
      add(api.choose((side === 'top' ? 'Top ' : 'Base ') + z.name, [['', 'Well tops']].concat(hs.map(function (x) { return [x.id, (x.g ? 'File ' : 'Horizon ') + x.name]; })), h ? h.id : '', function (v) { s.sources[key] = v; keep(); rebuild(); }));
    }); });
    else add(p(zones.length ? zones.map(function (z) { return z.name; }).join(', ') + ' from the well tops. Horizons picked on the Section page can be chosen here, and so can depth surfaces from Petrel or tNavigator (IRAP or ZMAP files, use Open files).' : 'No zone tops yet, so the whole logged interval is one zone. Add tops on the Zones page.'));
    if (files('surface').length || files('sticks').length) depthPart(add);
    add(chosen(api, 'Between the wells', 'method', [['smooth', 'Smooth (thin plate)'], ['idw', 'Inverse distance']]),
      api.why(s.method === 'smooth' ? 'Passes through every well top. Three wells give a flat dipping plane. Outside the wells the trend carries on, which no data supports.' : 'Passes through every well top and never goes higher or lower than they do. It makes bumps and hollows around wells that are not geology.'));
  }
  function depthPart(add) {
    var el = API.el, d = API.seis.state.ext.depth, u = zUnit(); add(el('h4', { text: 'Files in depth' }));
    add(d.list.map(function (q) { return el('div', { class: 'filerow' }, [el('span', { text: q.name + (q.kind === 'surface' ? ', surface' : ', fault') }), API.button('Remove', function () { d.list = d.list.filter(function (x) { return x !== q; }); Object.keys(st().sources).forEach(function (k) { if (st().sources[k] === q.id) delete st().sources[k]; }); keep(); rebuild(); }, 'link')]); }));
    add(API.choose('Their depths are', Object.keys(ZS).map(function (k) { return [k, ZS[k][0]]; }), u.key, function (v) { d.z = v; keep(); rebuild(); }),
      p(d.z ? 'Set by you.' : u.guess ? 'A guess from the sign and the wells. Choose a surface for a zone and it is checked against the well tops.' : 'Picked because it fits the well tops best: ' + API.dep(u.miss, 1) + ' m apart in the middle case of ' + u.n + '.'),
      API.choose('Their X and Y are', Object.keys(XS).map(function (k) { return [k, XS[k][0]]; }), Object.keys(XS).filter(function (k) { return Math.abs(XS[k][1] - xyFactor()) < 1e-9; })[0] || 'm', function (v) { d.xy = v; keep(); rebuild(); }), p('The two kinds of foot differ by 2 parts in a million: 18 m at a northing of 9,000 km. The model itself is always in metres.'));
  }
  function faultPart(add) {
    var el = API.el, s = st(), fs = allFaults(G && G.td); add(el('h4', { text: 'Faults' }));
    if (!fs.length) { add(p('None yet. Fault sticks drawn on the Section page, or opened from a file with X, Y and Z, cut the model here.')); return; }
    add(tick(s, 'cut', 'Faults cut and shift the cells'));
    var why = G && G.faultWhy; if (why) add(p(why, 'plotnote no'));
    if (files('sticks').length) add(tick(s, 'faults', 'Show the fault planes'));
    if (!s.cut || !ready()) return;
    var hung = G.used3.length > 0;
    add(tab(['Fault', hung ? 'Offset on the horizon' : 'Offset, m'], fs.map(function (f) {
      var o = offsetOf(f.id);
      if (hung) return [f.name, o === null ? 'outside' : o < .5 ? 'none seen' : 'up to ' + API.dep(o, 0) + ' m'];
      var i = el('input', { type: 'text', inputmode: 'decimal', value: s.throws[f.id] === undefined ? '' : s.throws[f.id], placeholder: '0', 'aria-label': 'Offset of ' + f.name + ' in metres', style: 'width:70px', onchange: function () { var v = i.value.trim().replace(',', '.'); if (v === '' || !isFinite(+v)) delete s.throws[f.id]; else s.throws[f.id] = +v; keep(); rebuild(); } });
      return [f.name, o === null ? 'outside' : i];
    })));
    add(p(hung ? 'The offset comes from your horizon on both sides of the fault.' : 'Without a horizon the wells cannot say how much a fault moved the rock, so type it. Positive: the side to the right of the line, seen from its first end, is deeper. It is largest in the middle of the line and fades to 0 at both ends. Type a minus sign if the wrong side went down.'), p(G.blocks > 1 ? G.blocks + ' separate fault blocks.' : 'The faults end inside the model, so the blocks are still joined.'));
    add(API.why('Cells stay upright and the fault follows their edges, in steps. That is the simple grid many simulators start from. A dipping fault is placed where it crosses the reservoir. Keep at least four cells between two faults: wide cells lose volume in narrow blocks.', 'How a fault cuts the grid')); allan(add);
  }

  function offsetOf(id) { // largest step of the first top across a fault, or null when the fault does not cross the model
    var n = -1, m = null, T = G.cornerTop && G.cornerTop[0]; (G.lines || []).forEach(function (l, i) { if (l.id === id) n = i; }); if (n < 0 || !T) return null;
    G.fault.forEach(function (e) { if (e[2] !== n) return; var a = Math.min(e[0], e[1]), b = Math.max(e[0], e[1]), q = b - a === 1 ? [[1, 0], [3, 2]] : [[2, 0], [3, 1]]; q.forEach(function (c) { m = Math.max(m || 0, Math.abs(T[4 * a + c[0]] - T[4 * b + c[1]])); }); }); return m;
  }
  /* What touches what across a fault (Allan diagram). Sand against sand can let oil through. */
  function allan(add) {
    if (!G.lines || !G.fault || !G.fault.length) return;
    var on = G.lines.map(function (l, i) { return [String(i), l.name]; }).filter(function (l) { return G.fault.some(function (e) { return e[2] === +l[0]; }); }); if (!on.some(function (l) { return l[0] === String(allanAt); })) allanAt = +on[0][0];
    var J = M.juxtaposition(G, allanAt); if (!J.length) return;
    function net(id) { return G.NTG[id] > .5 && G.PHIE[id] > 0; }
    var x0 = Infinity, x1 = 0, z0 = Infinity, z1 = -Infinity, tot = 0, both = 0, w = Math.max(G.dx, G.dy); J.forEach(function (q) { x0 = Math.min(x0, q.along - w / 2); x1 = Math.max(x1, q.along + w / 2); z0 = Math.min(z0, q.top); z1 = Math.max(z1, q.base); tot += q.area; if (net(q.a) && net(q.b)) both += q.area; });
    var kids = [on.length > 1 ? API.choose('Fault', on, String(allanAt), function (v) { allanAt = +v; API.redraw(); }) : null, API.plot(function () { return { x: { min: x0, max: x1, label: 'Along the fault (m)' }, y: { min: z1, max: z0, label: 'Depth, m below sea level' }, over: function (g, X, Y) { J.forEach(function (q) { var a = net(q.a), b = net(q.b); g.fillStyle = a && b ? '#d2691e' : a || b ? '#f1dfb0' : '#8d8778'; g.fillRect(X(q.along - w / 2), Y(q.top), X(q.along + w / 2) - X(q.along - w / 2) + .5, Math.max(.7, Y(q.base) - Y(q.top))); }); } }; }, 'Orange: reservoir against reservoir. Pale: reservoir against shale. Grey: shale against shale.'),
      p(API.dep(both, 0) + ' of ' + API.dep(tot, 0) + ' m\u00b2 of contact is reservoir against reservoir. There the fault only holds oil back if clay or crushed rock seals it, which this model does not know.')];
    add(fold(API, 'allan', 'Can oil cross the fault?', kids));
  }
  var allanAt = 0;

  /* 2. Blocked wells */
  var wellFrom = 0;
  var LOGS = [['PHIE', 'Porosity'], ['SW', 'Water saturation'], ['VSH', 'Shale volume'], ['NTG', 'Net to gross']];
  function drawBlocked(box, api) {
    var el = api.el, add = frame(box, api, 'Blocked wells', 'Each cell a well passes through gets the average of its log samples. These cells are the only hard data the model has.'), s = st(); if (!add || !ready()) return;
    var zones = G.zones, z = wellZone = Math.min(wellZone, zones.length - 1), all = G.wellsAt, names = all.slice(wellFrom = wellFrom < all.length ? wellFrom : 0, wellFrom + 4), lim = wellProp === 'PHIE' ? .4 : 1;
    if (zones.length > 1) add(api.choose('Zone', zones.map(function (n, i) { return [String(i), n]; }), String(z), function (v) { wellZone = +v; API.redraw(); }));
    add(api.choose('Log', LOGS, wellProp, function (v) { wellProp = v; API.redraw(); }));
    if (all.length > 4) { var sets = []; for (var f = 0; f < all.length; f += 4) sets.push([String(f), all.slice(f, f + 4).map(function (w) { return w.name; }).join(', ')]); add(api.choose('Wells', sets, String(wellFrom), function (v) { wellFrom = +v; API.redraw(); })); }
    var S = G.samples.filter(function (q) { return q.z === z && names.some(function (w) { return w.name === q.w; }); }), lo = 0, hi = 0, from = {}; S.forEach(function (q) { if (from[q.w] === undefined || q.d < from[q.w]) from[q.w] = q.d; }); S.forEach(function (q) { hi = Math.max(hi, q.d - from[q.w]); });
    if (!S.length) { add(p('These wells have no log samples in this zone.')); return; }
    add(api.plot(function () {
      return { x: { min: 0, max: names.length, label: names.map(function (w) { return w.name; }).join('   |   ') }, y: { min: hi, max: lo, label: 'Below the zone top (m)' }, over: function (g, X, Y) {
        names.forEach(function (w, q) {
          var a = X(q) + 3, b = X(q + 1) - 3, wide = b - a; g.fillStyle = '#f4f5f8'; g.fillRect(a, Y(lo), wide, Y(hi) - Y(lo));
          for (var l = 0; l < G.nl; l++) { var id = ((z * G.nl + l) * G.ny + w.j) * G.nx + w.i, u = G.up[id], v = u && u[wellProp]; if (!(v === v) || v === undefined) continue; var c = M.corners(G, w.i, w.j, z * G.nl + l), t = (c[0] + c[1] + c[2] + c[3]) / 4 - from[w.name], d = (c[4] + c[5] + c[6] + c[7]) / 4 - from[w.name], k = Math.min(1, v / lim), col = ramp(wellProp, k); g.fillStyle = 'rgb(' + col.map(Math.round).join() + ')'; g.fillRect(a, Y(t), wide * k, Math.max(1, Y(d) - Y(t) - .5)); }
          g.strokeStyle = '#17202e'; g.lineWidth = 1; g.beginPath(); var on = false; S.forEach(function (r) { if (r.w !== w.name) return; var v = r[wellProp]; if (v !== v) { on = false; return; } var x = a + wide * Math.min(1, v / lim), y = Y(r.d - from[w.name]); g[on ? 'lineTo' : 'moveTo'](x, y); on = true; }); g.stroke();
        });
      } };
    }, 'Bars: the cells. Thin line: the log. Each well runs from 0 to ' + lim + '. If the bars miss the good sand, use more layers.'));
    add(el('h4', { text: 'Did averaging keep the numbers?' }), tab(['Mean', 'Logs', 'Well cells', 'Whole model'], LOGS.map(function (k) { var c = M.check(G, k[0]); return [k[1], api.n(c.logMean, 3), api.n(c.upMean, 3), api.n(modelMean(k[0]), 3)]; })));
    add(p('Logs and well cells should agree. The whole model may differ, because wells are rarely drilled in average rock.'), histogram(wellProp));
    add(api.why('Porosity and Sw are averaged over net rock only, and Sw is weighted by porosity. Vsh uses all rock. Net to gross is the net share of the thickness.', 'How the average is taken'), next('vario', 'Next: how fast does the rock change?'));
  }
  function modelMean(k) { var b = R.bulk(G), a = 0, w = 0; for (var i = 0; i < G.n; i++) { if (!b[i]) continue; var v = k === 'SW' ? G.SW[i] : G[k][i], u = b[i] * (k === 'PHIE' || k === 'SW' ? G.NTG[i] : 1) * (k === 'SW' ? G.PHIE[i] : 1); if (v === v && u > 0) { a += u * v; w += u; } } return w ? a / w : NaN; }
  function histogram(k) {
    var q = M.check(G, k), b = R.bulk(G), n = q.log.length, m = new Array(n).fill(0), w = 0; for (var i = 0; i < G.n; i++) { var v = G[k][i], u = b[i] * (k === 'PHIE' || k === 'SW' ? G.NTG[i] : 1); if (v === v && u > 0) { m[Math.max(0, Math.min(n - 1, Math.floor((v - q.lo) / (q.hi - q.lo) * n)))] += u; w += u; } }
    m = m.map(function (v) { return w ? v / w : 0; }); var top = Math.max.apply(null, q.log.concat(q.up, m, [.05])), name = LOGS.filter(function (x) { return x[0] === k; })[0][1];
    return API.plot(function () { return { x: { min: q.lo, max: q.hi, label: name }, y: { min: 0, max: Math.ceil(top * 100), label: '% of thickness' }, over: function (g, X, Y) { var d = (q.hi - q.lo) / n; q.log.forEach(function (v, i) { var a = X(q.lo + i * d), c = X(q.lo + (i + 1) * d), th = (c - a - 2) / 3; [[v, '#b7b2a6'], [q.up[i], '#1d2b45'], [m[i], '#e8a13a']].forEach(function (z, j) { g.fillStyle = z[1]; g.fillRect(a + 1 + j * th, Y(z[0] * 100), Math.max(1, th - .5), Y(0) - Y(z[0] * 100)); }); }); } }; }, 'Grey: logs. Navy: well cells. Orange: whole model.');
  }

  /* 3. Variogram */
  function drawVario(box, api) {
    var el = api.el, add = frame(box, api, 'Variogram', 'How different two points are, against the distance between them. Where the curve goes flat, one point says nothing about the other. That distance is the range.'), r = st().res; if (!add || !ready()) return;
    var from = r.facies.from, B = R.block(G, from), list = [['PHIE', 'Porosity of net rock']].concat(B.codes.length > 1 ? B.codes.map(function (c) { return ['F' + c, 'Being ' + facName(c).toLowerCase()]; }) : []);
    if (!list.some(function (x) { return x[0] === varioOf; })) varioOf = 'PHIE';
    add(api.choose('Of', list, varioOf, function (v) { varioOf = v; API.redraw(); }));
    var fac = varioOf !== 'PHIE', code = fac ? +varioOf.slice(1) : undefined, set = fac ? r.facies : r.rock, q = R.vertical(G, fac ? 'F' : 'PHIE', from, code);
    add(el('h4', { text: 'Up and down, from the logs' }));
    if (!q || !q.points.length) add(p('Too few log samples for a variogram.'));
    else {
      var fit = set.type === 'exponential' ? q.fitExp : q.fit, H = Math.max.apply(null, q.points.map(function (a) { return a.h; })), top = Math.max(q.sill, Math.max.apply(null, q.points.map(function (a) { return a.gamma; }))) * 1.15, use = +set.vert > 0 ? +set.vert : fit ? fit.range : NaN;
      add(api.plot(function () { return { x: { min: 0, max: H, label: 'Distance (m)' }, y: { min: 0, max: top, label: 'Difference (semivariance)' }, dots: q.points.map(function (a) { return { x: a.h, y: a.gamma, color: '#ffd91a' }; }), over: function (g, X, Y) {
        g.setLineDash([4, 4]); g.strokeStyle = '#8b95a6'; g.beginPath(); g.moveTo(X(0), Y(q.sill)); g.lineTo(X(H), Y(q.sill)); g.stroke(); g.setLineDash([]); if (!(use > 0)) return;
        var f = GEO.model({ type: set.type, major: use, minor: use, vert: use, azimuth: 0, nugget: fit && !(+set.vert > 0) ? fit.nugget : +set.nugget || 0 }); g.strokeStyle = '#1d2b45'; g.lineWidth = 2; g.beginPath(); for (var i = 1; i <= 80; i++) { var x = H * i / 80; g[i > 1 ? 'lineTo' : 'moveTo'](X(x), Y(q.sill * (1 - f(0, 0, x)))); } g.stroke();
      } }; }, 'Dots: pairs of log samples. Line: the model. Dashed: the spread of all samples. When the dots level off below it, the rest is difference from well to well.'));
      if (fit) add(p('Best fit: range ' + api.n(fit.range, 1) + ' m.' + (+set.vert > 0 ? ' You typed ' + set.vert + ' m, so that is used.' : ' This is used' + (fac && !r.facies.on ? ' once facies are on.' : '.')), '')); else add(p('No clear range in these logs. A fifth of the zone thickness is used.'));
    }
    add(el('h4', { text: 'Sideways, between the wells' })); var n = G.wellsAt.length, pairs = n * (n - 1) / 2;
    add(p(n + (n === 1 ? ' well gives' : ' wells give') + ' ' + pairs + (pairs === 1 ? ' pair' : ' pairs') + '. ' + (pairs < 30 ? 'A sideways variogram needs around 30 pairs per distance, so here it cannot be measured. It has to come from geology: how wide are the sand bodies?' : ''), ''));
    if (pairs >= 30) {
      var P2 = Object.keys(G.up).map(function (id) { id = +id; var k = (id / (G.nx * G.ny)) | 0, c = id - k * G.nx * G.ny, v = fac ? (B.at[id] === undefined ? NaN : B.at[id] === code ? 1 : 0) : G.up[id].PHIE; return { x: (c % G.nx + .5) * G.dx, y: (((c / G.nx) | 0) + .5) * G.dy, z: k * 1e6, v: v }; }).filter(function (a) { return a.v === a.v; }), far = Math.hypot(G.nx * G.dx, G.ny * G.dy) / 2, e = GEO.experimental(P2, { dir: 'horizontal', lag: far / 12, nlags: 12 }), sill = GEO.variance(P2);
      if (e.length) add(api.plot(function () { return { x: { min: 0, max: far, label: 'Distance (m)' }, y: { min: 0, max: Math.max(sill, Math.max.apply(null, e.map(function (a) { return a.gamma; }))) * 1.15, label: 'Difference (semivariance)' }, dots: e.map(function (a) { return { x: a.h, y: a.gamma, color: '#ffd91a' }; }), over: function (g, X, Y) { g.setLineDash([4, 4]); g.strokeStyle = '#8b95a6'; g.beginPath(); g.moveTo(X(0), Y(sill)); g.lineTo(X(far), Y(sill)); g.stroke(); g.setLineDash([]); } }; }, 'Pairs of well cells in the same layer.'));
    }
    add(rangeFields(set, fac ? 'facies' : 'rock'));
    add(next('mfacies', 'Next: where is the sand?'));
  }
  function rangeFields(set, kind) {
    var auto = R.autoRange(G), V = G.vr || {}, key = Object.keys(V).filter(function (k) { return k.indexOf(kind === 'rock' ? 'rock,' : 'fac,') === 0; })[0], el = API.el;
    return [el('h4', { text: kind === 'rock' ? 'Ranges for porosity' : 'Ranges for facies' }),
      box1(set, 'major', 'Long direction', 'm, assumption', String(auto)), box1(set, 'minor', 'Across it', 'm, assumption', String(+set.major > 0 ? set.major : auto)),
      box1(set, 'azimuth', 'Long direction points to', 'degrees from north', '0'), box1(set, 'vert', 'Up and down', 'm, from the logs', key ? API.n(V[key], 1) : 'from logs'),
      pickOne(set, 'type', 'Shape', [['spherical', 'Spherical'], ['exponential', 'Exponential'], ['gaussian', 'Gaussian']]), box1(set, 'nugget', 'Nugget', 'share, 0 to 1', '0'),
      p('For a channel, make the long direction several times the other one and turn it along the flow. The start value is ' + (G.wellsAt.length < 10 ? '1.5 times' : 'a third of') + ' the largest distance between wells.')];
  }

  /* 4. Facies */
  function another() { var r = st().res; return API.button('Show another version', function () { r.seed = (+r.seed || 1) + 1; keep(); rebuild(); }); }
  function drawFacies(box, api) {
    var el = api.el, add = frame(box, api, 'Facies', 'First decide which rock is where. Then porosity is filled inside each rock on its own.'), r = st().res, f = r.facies; if (!add) return;
    add(API.choose('Between the wells', [['off', 'No facies'], ['sis', 'Simulate (SIS)'], ['krige', 'Most likely (kriging)']], f.on ? f.method : 'off', function (v) { f.on = v !== 'off'; if (f.on) { f.method = v; if (r.rock.method === 'layers') r.rock.method = 'sgs'; st().prop = 'FAC'; } else if (st().prop === 'FAC') st().prop = 'PHIE'; keep(); rebuild(); }));
    if (!f.on) { add(p('Without facies, sand and shale blend into each other between wells. Real reservoirs have edges: a cell is one or the other.'), next('mrock', 'Next: porosity')); return; }
    add(pickOne(f, 'from', 'Rock classes', [['cut', 'Sand and shale (net cutoffs)']].concat(window.OHPages.facies ? [['log', 'Classes of the Facies page']] : [])), tick(f, 'trend', 'Follow the vertical trend of the wells'));
    add(api.why(f.method === 'sis' ? 'Sequential indicator simulation visits the cells in a random order. At each one it works out the chance of every rock from the cells already known, then draws one. Each seed gives another map that fits the wells equally well.' : 'Every cell gets the rock with the highest chance. The result is smooth and the common rock takes over, so do not use it for volumes.', f.method === 'sis' ? 'What SIS does' : 'What this does'));
    if (!ready() || !G.fill.codes) return;
    add(el('div', { class: 'row' }, [f.method === 'sis' ? another() : null, p('Version ' + r.seed)]));
    var cmp = R.compare(G, f.from); add(tab(['', 'Logs', 'Well cells', 'Model'], cmp.map(function (c) { var i = el('i', { class: 'sw' }); i.style.background = (facs()[c.code] || {}).color || '#999'; return [el('span', {}, [i, facName(c.code)]), pc(c.log), pc(c.cells), pc(c.model)]; })), p('The shares should stay close. A large gap means the wells do not cover the area evenly, or the range is too long.'));
    if (f.from === 'log' && wells().some(function (w) { return ((w.ext && w.ext.facies) || {}).source === 'kmeans'; })) add(p('Classes made by log groups are numbered for each well on their own, so class 1 in one well need not be class 1 in the next. Use rules or a facies curve for a model.', 'plotnote no'));
    add(trendPlot(f)); add(rangeFields(f, 'facies')); add(next('mrock', 'Next: porosity inside the facies'));
  }
  function pc(v) { return v === v ? Math.round(100 * v) + '%' : ''; }
  function trendPlot(f) {
    var B = R.block(G, f.from), z = Math.min(wellZone, G.zones.length - 1), N = G.nx * G.ny * G.nl, d = Object.keys(B.at).map(Number).filter(function (id) { return id >= z * N && id < (z + 1) * N; }).map(function (id) { return { id: id - z * N, v: B.at[id] }; });
    if (!d.length || B.codes.length < 2) return null;
    var P = GEO.proportions(d, { nx: G.nx, ny: G.ny, nk: G.nl, dx: G.dx, dy: G.dy, dz: 1, act: null }, B.codes);
    return [API.el('h4', { text: 'Share of each rock by layer' }), G.zones.length > 1 ? API.choose('Zone', G.zones.map(function (n, i) { return [String(i), n]; }), String(z), function (v) { wellZone = +v; API.redraw(); }) : null, API.plot(function () { return { x: { min: 0, max: 100, label: '% of the wells' }, y: { min: G.nl, max: 0, label: 'Layer, from the top' }, over: function (g, X, Y) { for (var k = 0; k < G.nl; k++) { var x = 0; B.codes.forEach(function (c, q) { var v = P.share[c][k]; g.fillStyle = (facs()[B.codes[q]] || {}).color || '#999'; g.fillRect(X(x), Y(k), X(x + 100 * v) - X(x), Y(k + 1) - Y(k) - .5); x += 100 * v; }); } } }; }, 'From the well cells. Layers with few wells borrow from their neighbours.')];
  }

  /* 5. Porosity and permeability */
  function drawRock(box, api) {
    var el = api.el, add = frame(box, api, 'Porosity', 'Fill porosity, net to gross and permeability between the wells.'), r = st().res, k = r.rock; if (!add) return;
    var list = [['sgs', 'Simulate (SGS)'], ['krige', 'Kriging']]; if (!r.facies.on) list.unshift(['layers', 'Inverse distance']);
    add(pickOne(k, 'method', 'Method', list, '', function () { st().prop = 'PHIE'; }));
    if (k.method === 'layers') add(typed(api, 'Power', 'power', '2', 'assumption'));
    add(api.why({ layers: 'Each layer is an average of the wells, weighted by distance. Quick and smooth. Cells never leave the range of the wells.', krige: 'The best single guess for each cell from the variogram. It is smoother than real rock, so high and low porosity are both underrated.', sgs: 'Sequential Gaussian simulation draws each cell from the range that kriging allows. The model keeps the spread and the variogram of the logs. Each seed is another equally likely version.' }[k.method], 'What this does'));
    if (!ready()) return;
    if (k.method === 'sgs') add(el('div', { class: 'row' }, [another(), p('Version ' + r.seed)]));
    if (r.facies.on) add(tab(['', 'Mean porosity of net rock'], R.compare(G, r.facies.from).map(function (c) { return [facName(c.code), api.n(c.phi, 3)]; })));
    add(histogram('PHIE')); if (k.method !== 'layers') add(rangeFields(k, 'rock'));
    add(p('Net to gross, Vsh and log Sw are kriged with the same ranges.'));
    add(el('h4', { text: 'Permeability from porosity' })); var f = R.permFit(G), L = R.permLine(G, r.perm);
    add(box1(r.perm, 'a', 'Start of the line a', 'log10 mD', f ? api.n(f.a, 2) : 'no data'), box1(r.perm, 'b', 'Slope b', '', f ? api.n(f.b, 2) : 'no data'));
    if (L) {
      var dots = G.samples.filter(function (s) { return s.NTG === 1 && s.K > 0 && s.PHIE > 0; }); var every = Math.max(1, Math.ceil(dots.length / 500));
      add(api.plot(function () { return { x: { min: 0, max: .4, label: 'Porosity' }, y: { min: .01, max: 1e4, log: true, label: 'Permeability (mD)' }, over: function (g, X, Y) { g.fillStyle = 'rgba(111,163,204,.6)'; dots.forEach(function (s, i) { if (i % every) return; g.fillRect(X(s.PHIE) - 1.5, Y(Math.max(.01, Math.min(1e4, s.K))) - 1.5, 3, 3); }); g.strokeStyle = '#1d2b45'; g.lineWidth = 2; g.beginPath(); for (var i = 0; i <= 40; i++) { var x = .4 * i / 40, y = Math.max(.01, Math.min(1e4, Math.pow(10, L.a + L.b * x))); g[i ? 'lineTo' : 'moveTo'](X(x), Y(y)); } g.stroke(); } }; }, 'Dots: net samples of all wells. Line: log10 k = a + b \u00d7 porosity.'));
      add(p('k = 10^(' + api.n(L.a, 2) + ' + ' + api.n(L.b, 2) + ' \u00d7 porosity). At porosity 0.20: ' + API.n(Math.pow(10, L.a + L.b * .2), 1) + ' mD.' + (f && !L.typed ? ' Fitted to ' + f.n + ' samples, r\u00b2 ' + api.n(f.r2, 2) + '.' : ''), ''), p('The dots are the estimate of the Permeability page. Without core this only repeats that formula.'));
    } else add(p('No permeability in these wells. Type both numbers, for example from core of a nearby field.'));
    add(next('msat', 'Next: water saturation'));
  }

  /* 6. Saturation */
  function drawSat(box, api) {
    var el = api.el, add = frame(box, api, 'Saturation', 'Below the contact the rock is full of water. Above it, oil or gas pushes more water out the higher you go.'), s = st(), r = s.res, w = r.sw; if (!add) return;
    var low = M.lowestPay(wells());
    add(pickOne(s, 'contactBy', 'Water contact', [['one', 'One depth for the whole field'], ['area', 'A depth for each area']]));
    if (s.contactBy === 'area') areaPart(add);
    else add(typed(api, 'Depth', 'contact', 'none', 'm below sea level', rebuild));
    if (s.contactBy !== 'area' && low) add(el('div', { class: 'row' }, [api.button('Use the lowest pay, ' + api.dep(low.z, 1) + ' m in ' + low.well, function () { s.contact = +low.z.toFixed(1); keep(); rebuild(); }), s.contact !== '' ? api.button('No contact', function () { s.contact = ''; keep(); rebuild(); }, 'link') : null]), p('Lowest pay is only the deepest oil or gas seen in a well. The real contact is there or deeper.'));
    if (ready() && G.zones.length > 1) add(el('h4', { text: 'Zones with oil or gas' }), G.zones.map(function (n, z) { var i = el('input', { type: 'checkbox', onchange: function () { (r.holds || (r.holds = {}))[n] = i.checked; keep(); rebuild(); } }); i.checked = !G.wet[z]; return el('label', { class: 'check' }, [i, n + (hasPay(n) ? '' : ' (no pay in any well)')]); }), p('An unticked zone counts as full of water, also above the contact.'));
    add(pickOne(w, 'method', 'Sw above it', [['logs', 'From the logs, between wells'], ['j', 'From height (Leverett J)'], ['one', 'One number']], '', function () { s.prop = 'SW'; }));
    if (!ready()) return;
    if (w.method === 'one') { add(box1(w, 'value', 'Water saturation', 'v/v, assumption', '0 to 1'), G.fill.why ? p(G.fill.why, 'plotnote no') : p('The same Sw in every net cell' + (hasContact() ? ' above the contact.' : '.')), next('mvol', 'Next: volumes')); return; }
    if (w.method === 'logs') { if (G.fill.why) add(p(G.fill.why, 'plotnote no')); add(p(!hasContact() ? 'No contact is set, so every net cell counts with its own Sw from the logs.' : 'Sw above ' + (G.cmap ? 'each contact' : api.dep(+s.contact, 1) + ' m') + ' is averaged only from log above it.'), api.why('Log Sw spread sideways ignores height: a cell just above the contact can get the dry Sw of a well high on the structure. The J function fixes that, but it needs a contact and permeability.', 'What is weak about this')); add(next('mvol', 'Next: volumes')); return; }
    if (G.fill.why) add(p(G.fill.why, 'plotnote no'));
    var f = G.fill.jfit, a = G.fill.ja, b = G.fill.jb;
    if (f && f.pts && f.pts.length) {
      var mx = Math.max.apply(null, f.pts.map(function (q) { return q[0]; })), mn = Math.min.apply(null, f.pts.map(function (q) { return q[0]; })), lo = Math.pow(10, Math.floor(Math.log10(mn))), hi = Math.pow(10, Math.ceil(Math.log10(mx)));
      add(api.plot(function () { return { x: { min: 0, max: 1, label: 'Water saturation' }, y: { min: lo, max: hi, log: true, label: 'J (no unit)' }, over: function (g, X, Y) { g.fillStyle = 'rgba(111,163,204,.6)'; var e = Math.max(1, Math.ceil(f.pts.length / 500)); f.pts.forEach(function (q, i) { if (!(i % e)) g.fillRect(X(q[1]) - 1.5, Y(q[0]) - 1.5, 3, 3); }); if (!(a > 0)) return; g.strokeStyle = '#1d2b45'; g.lineWidth = 2; g.beginPath(); for (var i = 0; i <= 60; i++) { var J = lo * Math.pow(hi / lo, i / 60); g[i ? 'lineTo' : 'moveTo'](X(Math.min(1, a * Math.pow(J, -b))), Y(J)); } g.stroke(); } }; }, 'Dots: net samples above the contact. Line: Sw = a \u00d7 J^\u2212b.'));
      if (f.a) add(p('Fit: a = ' + api.n(f.a, 3) + ', b = ' + api.n(f.b, 3) + ', r\u00b2 ' + api.n(f.r2, 2) + ' from ' + f.n + ' samples.' + (f.r2 < .3 ? ' That is a weak fit: height and rock quality explain little of the log Sw here.' : ''), f.r2 < .3 ? 'plotnote no' : ''));
    }
    add(box1(w, 'a', 'a', '', f && f.a ? api.n(f.a, 3) : ''), box1(w, 'b', 'b', '', f && f.a ? api.n(f.b, 3) : ''));
    add(fold(api, 'fluids', 'Fluids (assumptions)', [box1(w, 'rhow', 'Water density', 'g/cc', '1.05', function () { if (!(+w.rhow > 0)) w.rhow = 1.05; keep(); rebuild(); }), box1(w, 'rhoh', 'Oil or gas density', 'g/cc', '0.8', function () { if (w.rhoh === '') w.rhoh = .8; keep(); rebuild(); }), box1(w, 'ift', 'Tension \u00d7 cos angle', 'dyn/cm', '26', function () { if (!(+w.ift > 0)) w.ift = 26; keep(); rebuild(); }), p('Start values are for a light oil and brine. For gas use about 0.2 g/cc and 50 dyn/cm. When a and b are fitted here, these cancel out of the result; they matter when a and b come from a lab.')]));
    var c = cellHere(), H = c && R.known(G) ? R.height(G, c.i, c.j, c.k) : NaN, kk = c && G.PERM[c.id];
    if (a > 0 && c && H > 0 && kk > 0) { var J = R.jOf(H, kk, c.phi, w), Pc = .433 * (w.rhow - w.rhoh) * H / .3048; add(el('div', { class: 'work' }, [el('b', { text: 'Worked at cell i ' + (c.i + 1) + ', j ' + (c.j + 1) + ', k ' + (c.k + 1) }), p('H = ' + api.n(H, 1) + ' m = ' + api.n(H / .3048, 1) + ' ft above the contact', ''), p('Pc = 0.433 \u00d7 (' + w.rhow + ' \u2212 ' + w.rhoh + ') \u00d7 ' + api.n(H / .3048, 1) + ' = ' + api.n(Pc, 2) + ' psi', ''), p('J = 0.21645 \u00d7 ' + api.n(Pc, 2) + ' / ' + w.ift + ' \u00d7 \u221a(' + api.n(kk, 1) + ' / ' + api.n(c.phi, 3) + ') = ' + api.n(J, 3), ''), p('Sw = ' + api.n(a, 3) + ' \u00d7 ' + api.n(J, 3) + '^\u2212' + api.n(b, 3) + ' = ' + api.n(Math.min(1, a * Math.pow(J, -b)), 3), '')])); }
    add(next('mvol', 'Next: volumes'));
  }
  /* A contact for each area: what the wells say, the areas, and which well is in which. */
  function areaPart(add) {
    if (!ready()) return; var el = API.el, s = st(), names = G.zones.filter(function (n, z) { return !G.wet[z]; }); if (!names.length) { add(p('No zone holds oil or gas here.')); return; }
    if (G.wet[wellZone] || wellZone >= G.zones.length) wellZone = G.zones.indexOf(names[0]);
    if (names.length > 1) add(API.choose('Zone', names.map(function (n) { return [String(G.zones.indexOf(n)), n]; }), String(wellZone), function (v) { wellZone = +v; API.redraw(); buildExtra(); render(); }));
    var name = G.zones[wellZone], key = name.toUpperCase(), ev = R.evidence(modelWells(located()), name), con = s.con[key], any = ev.some(function (e) { return isFinite(e.low) || isFinite(e.high); });
    function suggest() { var at = {}; G.wellsAt.forEach(function (w) { at[w.name] = G.block ? G.block[w.j * G.nx + w.i] : 0; }); names.forEach(function (n) { s.con[n.toUpperCase()] = R.areas(R.evidence(modelWells(located()), n), 1, function (w) { return at[w]; }); }); s.prop = 'SW'; keep(); rebuild(); }
    if (!any) { add(p('No well shows pay or water in ' + name + ', so its contact cannot be read from the logs.')); return; }
    add(el('div', { class: 'row' }, [API.button(con ? 'Suggest the areas again' : 'Suggest areas from the logs', suggest, con ? 'link' : 'b main')]));
    if (!con) { add(p('Neighbouring wells go into one area for as long as no oil in it lies deeper than water in it. The start value of each contact is the deepest pay of the area. All zones are done at once.')); return; }
    var groups = con.at.map(function (v, a) { var l = ev.filter(function (e) { return con.of[e.name] === a; }), low = Math.max.apply(null, l.map(function (e) { return isFinite(e.low) ? e.low : -Infinity; })), high = Math.min.apply(null, l.map(function (e) { return isFinite(e.high) ? e.high : Infinity; })); return { a: a, wells: l, low: low, high: high }; }).filter(function (q) { return q.wells.length; });
    function depth(v) { return isFinite(v) ? API.dep(v, 1) : '\u2013'; }
    add(tab(['Area', 'Wells', 'Oil or gas down to', 'Water up to', 'Contact, m'], groups.map(function (q) {
      var i = el('input', { type: 'text', style: 'width:76px', 'aria-label': 'Contact of area ' + letter(q.a), value: con.at[q.a] === 'water' ? 'water' : con.at[q.a], placeholder: 'none', onchange: function () { var v = i.value.trim().replace(',', '.').replace('\u2212', '-'); if (/water/i.test(v)) v = 'water'; else if (v !== '' && !isFinite(+v)) { i.setAttribute('aria-invalid', 'true'); return; } con.at[q.a] = v === '' || v === 'water' ? v : +v; keep(); rebuild(); } });
      return [letter(q.a), String(q.wells.length), depth(q.low), depth(q.high), i];
    })));
    var bad = groups.filter(function (q) { return q.low > q.high + 1; }); if (bad.length) add(p('In area ' + bad.map(function (q) { return letter(q.a); }).join(', ') + ' there is pay deeper than water, so one contact cannot fit. Move a well to another area, or check its Rw.', 'plotnote no'));
    add(p('Depths are in m below sea level, so a minus sign means above it. Type \u201cwater\u201d for an area without oil or gas. Water here means net rock above the Sw cutoff of the Pay page.'));
    var free = con.at.length; for (var a0 = 0; a0 < con.at.length; a0++) if (!groups.some(function (q) { return q.a === a0; })) { free = a0; break; }
    add(fold(API, 'areas', 'Which well is in which area', [tab(['Well', 'Oil or gas to', 'Water from', 'Area'], ev.slice().sort(function (a, b) { return con.of[a.name] - con.of[b.name] || (a.name < b.name ? -1 : 1); }).map(function (e) {
      var sel = el('select', { 'aria-label': 'Area of ' + e.name, onchange: function () { var n = +sel.value; if (con.at[n] === undefined || n === free) con.at[n] = isFinite(e.low) ? +e.low.toFixed(1) : isFinite(e.high) ? 'water' : ''; con.of[e.name] = n; keep(); rebuild(); } }, groups.map(function (q) { return el('option', { value: q.a, text: letter(q.a) }); }).concat(el('option', { value: free, text: 'New, ' + letter(free) }))); sel.value = con.of[e.name] === undefined ? '' : con.of[e.name];
      return [e.name, depth(e.low), depth(e.high), sel];
    }))]));
    add(API.why('A map cell takes the area of its nearest well, and of its own fault block when faults close one off. So the borders between areas are only halfway lines. For the contacts to differ, something must hold the oil apart: a sealing fault, shale, or water that flows and tilts the contact. The logs show that the depths differ, not why.', 'What is weak about this'));
  }
  function cellHere() { // the clicked cell, or the richest one at the first well
    if (picked) return M.cell(G, picked.i, picked.j, picked.k, fvf()); var a = G.wellsAt[0], c = null, best = -1;
    if (a) for (var k = 0; k < G.nk; k++) { var x = M.cell(G, a.i, a.j, k, fvf()); if (x.hcpv > best) { best = x.hcpv; c = x; } } return c;
  }

  /* 7. Volumes */
  function fvf() { var r = st().res; return r.fluid === 'gas' ? (+r.bg > 0 ? +r.bg : .005) : +st().bo > 0 ? +st().bo : 1.2; }
  function place(v) { // [text, unit] of a volume in place in m3 at surface
    return st().res.fluid === 'gas' ? [big(v * R.SCF / 1e3), 'billion scf'] : [big(v * M.BBL), 'million STB'];
  }
  function drawVolumes(box, api) {
    var el = api.el, add = frame(box, api, 'Volumes', ''), s = st(), r = s.res; if (!add) return;
    if (!ready()) return;
    var gas = r.fluid === 'gas', water = r.fluid === 'water', nm = {}; Object.keys(facs()).forEach(function (c) { nm[c] = facName(c); });
    var V = R.table(G, volBy === 'facies' && !r.facies.on || volBy === 'block' && !(G.blocks > 1) ? 'zone' : volBy, fvf(), nm), T = place(V.total.place);
    if (G.fill.why) { add(p(G.fill.why, 'lead no'), el('div', { class: 'row' }, [api.button('Open Saturation', function () { api.go('msat'); }, 'b main')])); return; }
    if (!water) add(el('h3', {}, [el('em', { text: T[0] + ' ' + T[1] }), gas ? ' of gas in place' : ' of oil in place']));
    var pool = G.poolCells > 0; add(p(pool ? 'In ' + (G.cmap ? 'pools' : 'one pool') + ' of ' + api.n(G.poolCells * G.dx * G.dy / 1e6, 2) + ' km\u00b2 around the wells with pay.' + (G.open ? '' : ' It is closed on all sides at this contact.') : 'For the whole box drawn here, ' + api.n(G.nx * G.dx / 1000, 2) + ' by ' + api.n(G.ny * G.dy / 1000, 2) + ' km. A wider box adds more without any new data.'));
    if (pool && G.open) add(p('The pool runs into the edge of the model, so its size is set by the box and not by the trap. Make the area larger, or check the contact.', 'plotnote no'));
    if (hasContact() && G.payAt.length) { var tb = el('input', { type: 'checkbox', onchange: function () { s.trap = tb.checked; keep(); rebuild(); } }); tb.checked = s.trap; add(el('label', { class: 'check' }, [tb, 'Count only what is joined to a well with pay'])); }
    add(api.choose('Fluid', [['oil', 'Oil'], ['gas', 'Gas'], ['water', 'Water only']], r.fluid, function (v) { r.fluid = v; keep(); API.redraw(); }));
    if (!water) add(gas ? box1(r, 'bg', 'Gas volume factor Bg', 'rm\u00b3/Sm\u00b3, assumption', '0.005', function () { if (!(+r.bg > 0)) r.bg = .005; keep(); API.redraw(); }) : typed(api, 'Oil volume factor Bo', 'bo', '1.2', 'assumption', function () { if (!(+s.bo > 0)) s.bo = 1.2; keep(); API.redraw(); render(); }));
    var by = [['zone', 'Zone']]; if (r.facies.on) by.push(['facies', 'Facies']); if (G.blocks > 1) by.push(['block', 'Fault block']); if (by.length > 1) add(api.choose('Split by', by, volBy, function (v) { volBy = v; API.redraw(); }));
    var rows = V.rows.concat(V.rows.length > 1 ? [V.total] : []), lines = [['Bulk', 'bulk'], ['Net', 'net'], ['Pore', 'pore']].concat(water ? [] : [[gas ? 'Gas' : 'Oil', 'hcpv']]);
    add(tab(['million m\u00b3'].concat(lines.map(function (l) { return l[0]; }), water ? [] : [gas ? 'bscf' : 'MMstb']), rows.map(function (q) { return [q.name].concat(lines.map(function (l) { return big(q[l[1]]); }), water ? [] : [place(q.place)[0]]); })));
    var dry = water || volBy !== 'zone' ? [] : V.rows.filter(function (q) { return q.hcpv > 0 && !hasPay(q.name); }).map(function (q) { return q.name; });
    if (dry.length) add(p('No well has pay in ' + dry.join(' or ') + ', so do not count what is shown there. It only comes from Sw a little below 1.', 'plotnote no'));
    if (!hasContact() && !water) add(p('No contact is set, so nothing stops the oil at the bottom. Set one on the Saturation page.', 'plotnote no'));
    if (water) return;
    var c = cellHere(), B = fvf();
    if (c) add(el('div', { class: 'work' }, [el('b', { text: 'Worked at cell i ' + (c.i + 1) + ', j ' + (c.j + 1) + ', k ' + (c.k + 1) }), p('bulk = ' + api.n(G.dx, 2) + ' \u00d7 ' + api.n(G.dy, 2) + ' \u00d7 ' + api.n(c.base - c.top, 3) + ' = ' + api.dep(c.bulk, 0) + ' m\u00b3', ''), p('pore with ' + (gas ? 'gas' : 'oil') + ' = bulk \u00d7 N/G \u00d7 porosity \u00d7 (1 \u2212 Sw)' + (c.above < 1 ? ' \u00d7 share above contact' : ''), ''), p('  = ' + api.dep(c.bulk, 0) + ' \u00d7 ' + api.n(c.ntg, 3) + ' \u00d7 ' + api.n(c.phi, 3) + ' \u00d7 (1 \u2212 ' + api.n(c.sw === c.sw ? c.sw : 1, 3) + ')' + (c.above < 1 ? ' \u00d7 ' + api.n(c.above, 3) : '') + ' = ' + api.dep(c.hcpv, 0) + ' m\u00b3', ''), p('in place = ' + api.dep(c.hcpv, 0) + ' / ' + B + ' = ' + api.dep(c.hcpv / B, 0) + ' Sm\u00b3', ''), p(picked ? 'The total is this sum over every cell.' : 'The richest cell at ' + G.wellsAt[0].name + '. Click any cell in the picture to work that one.', 't plotnote')]));
    drillPart(add); add(next('mrange', 'Next: how sure is this number?'));
  }
  /* What a well would find if it were drilled in a column of the model. */
  function drillPart(add) {
    var el = API.el, far = Math.max(200, 3 * G.dx), best = R.richest(G, far), at = picked || best; add(el('h4', { text: 'Try a new well' }));
    if (!best && !picked) { add(p('No column with oil away from the wells.')); return; }
    if (best) add(el('div', { class: 'row' }, [API.button(st().res.fluid === 'gas' ? 'Go to the thickest gas' : 'Go to the thickest oil', function () { picked = { i: best.i, j: best.j, k: richCell(best.i, best.j) }; st().prop = 'COL'; keep(); refreshMesh(); API.redraw(); })]));
    var c = R.columns(G)[at.j * G.nx + at.i], x = G.x0 + (at.i + .5) * G.dx, y = G.y0 + (at.j + .5) * G.dy, near = G.wellsAt.map(function (w) { return [w.name, Math.hypot(w.x - x, w.y - y)]; }).sort(function (a, b) { return a[1] - b[1]; })[0];
    add(p('At X ' + API.dep(x, 0) + ', Y ' + API.dep(y, 0) + ': ' + API.n(c, 2) + ' m of pure ' + (st().res.fluid === 'gas' ? 'gas' : 'oil') + ', ' + API.dep(near[1], 0) + ' m from ' + near[0] + '.', ''));
    var rows = []; for (var k = 0; k < G.nk; k++) { var q = M.cell(G, at.i, at.j, k, 1); if (q.active && !(G.wet && G.wet[(k / G.nl) | 0])) rows.push(q); } if (!rows.length) return;
    var z0 = rows[0].top, z1 = rows[rows.length - 1].base;
    add(API.plot(function () { return { x: { min: 0, max: 2, label: 'porosity 0 to 0.4   |   Sw 1 to 0' }, y: { min: z1, max: z0, label: 'Depth, m below sea level' }, over: function (g, X, Y) { rows.forEach(function (q) { var y0 = Y(q.top), h = Math.max(1, Y(q.base) - y0), sw = q.sw === q.sw ? q.above * q.sw + 1 - q.above : 1, net = q.ntg > .5; if (G.FAC && st().res.facies.on) { g.fillStyle = (facs()[G.FAC[q.id]] || {}).color || '#ddd'; g.globalAlpha = .35; g.fillRect(X(0), y0, X(1) - X(0) - 3, h); g.globalAlpha = 1; } if (q.phi === q.phi && q.ntg > 0) { g.fillStyle = net ? '#6fa3cc' : '#c9d3df'; g.fillRect(X(0), y0, (X(1) - X(0) - 3) * Math.min(1, q.phi / .4), h - .5); g.fillStyle = sw < .6 && net ? '#1c9a1c' : '#a9c8e6'; g.fillRect(X(1) + (X(2) - X(1)) * sw, y0, (X(2) - X(1)) * (1 - sw), h - .5); } }); } }; }, 'What this well would find, if this version is right. Green: Sw under 0.6 in net rock.'));
    add(p('Click another cell to move the well. One version is not proof: look at a few seeds first.'));
  }
  function richCell(i, j) { var b = 0, m = -1; for (var k = 0; k < G.nk; k++) { var v = M.cell(G, i, j, k, 1).hcpv; if (v > m) { m = v; b = k; } } return b; }

  /* 8. Range */
  function drawRange(box, api) {
    var el = api.el, add = frame(box, api, 'Range', 'Build many versions, each with its own rock and its own guesses, and see how far the answer moves.'), s = st(), u = s.unc, r = s.res; if (!add || !ready()) return;
    if (r.fluid === 'water') { add(p('The fluid is set to water only on the Volumes page, so there is nothing in place to count.')); return; }
    add(box1(u, 'n', 'Versions', '', '50', function () { u.n = Math.max(5, Math.min(500, Math.round(+u.n || 50))); keep(); API.redraw(); }), !hasContact() ? null : box1(u, 'contact', 'Contact up or down', 'm, assumption', '5', function () { u.contact = Math.abs(+u.contact || 0); keep(); }), box1(u, 'phi', 'Porosity up or down', 'v/v, assumption', '0.01', function () { u.phi = Math.abs(+u.phi || 0); keep(); }), box1(u, 'b', 'Volume factor up or down', '%, assumption', '5', function () { u.b = Math.min(90, Math.abs(+u.b || 0)); keep(); }));
    var rnd = r.rock.method === 'sgs' || r.facies.on && r.facies.method === 'sis'; if (!rnd) add(p('The rock itself stays the same in every version, because nothing is simulated. Choose SIS facies or SGS porosity first, or the range comes out too narrow.', 'plotnote no'));
    var fresh = uncertain && uncertain.sig === fillSig && uncertain.f === fvf() && uncertain.fluid === r.fluid;
    add(el('div', { class: 'row' }, uncBusy ? [API.el('p', { class: 'plotnote', id: 'mversions', text: uncBusy }), api.button('Stop', function () { uncToken++; uncBusy = ''; API.redraw(); })] : [api.button('Run ' + u.n + ' versions', runRange, 'b main')]));
    if (!uncertain) return; if (!fresh) { add(p('The model has changed since the last run. Run it again.')); return; }
    var Q = uncertain.q, un = place(Q.p50)[1], conv = r.fluid === 'gas' ? R.SCF / 1e9 : M.BBL / 1e6, val = function (v) { return place(v)[0]; };
    add(el('h3', {}, [el('em', { text: val(Q.p50) + ' ' + un }), ' in the middle (P50)']), tab(['', un], [['P90, low', val(Q.p90)], ['P50', val(Q.p50)], ['P10, high', val(Q.p10)]]), p('P90 means 90% of the versions hold at least this much. The limits you typed decide most of this range.'));
    var v = Q.sorted.map(function (x) { return x * conv; }), lo = v[0], hi = v[v.length - 1]; if (hi - lo < 1e-9 * hi) { add(p('All versions give the same volume.')); return; }
    add(api.plot(function () { return { x: { min: lo, max: hi, label: 'In place (' + un + ')' }, y: { min: 0, max: 100, label: '% of versions with at least this' }, over: function (g, X, Y) { g.strokeStyle = '#1d2b45'; g.lineWidth = 2; g.beginPath(); v.forEach(function (x, i) { g[i ? 'lineTo' : 'moveTo'](X(x), Y(100 * (1 - i / (v.length - 1)))); }); g.stroke(); [[Q.p90, 90], [Q.p50, 50], [Q.p10, 10]].forEach(function (a) { g.fillStyle = '#ffd91a'; g.strokeStyle = '#1d2b45'; g.lineWidth = 1; g.beginPath(); g.arc(X(a[0] * conv), Y(a[1]), 4, 0, 7); g.fill(); g.stroke(); }); } }; }, 'Dots: P90, P50 and P10.'));
    var b0 = Q.base * conv, L = Math.min.apply(null, Q.bars.map(function (b) { return Math.min(b.lo, b.hi) * conv; }).concat(b0)), Hh = Math.max.apply(null, Q.bars.map(function (b) { return Math.max(b.lo, b.hi) * conv; }).concat(b0));
    if (Q.bars.length && Hh > L) add(el('h4', { text: 'What moves it most' }), api.plot(function () { return { x: { min: L, max: Hh, label: 'In place (' + un + ')' }, y: { min: 0, max: Q.bars.length, label: ' ' }, over: function (g, X, Y) { Q.bars.forEach(function (b, i) { var y = Y(Q.bars.length - i), h = (Y(0) - Y(Q.bars.length)) / Q.bars.length, a = X(Math.min(b.lo, b.hi) * conv), c = X(Math.max(b.lo, b.hi) * conv); g.fillStyle = '#a9bdd6'; g.fillRect(a, y + h * .45, Math.max(2, c - a), h * .4); g.fillStyle = '#17202e'; g.font = '13px ' + API.D.FONT; g.textAlign = 'left'; g.textBaseline = 'middle'; g.fillText(b.name, X(L) + 4, y + h * .24); }); g.strokeStyle = '#1d2b45'; g.setLineDash([4, 3]); g.beginPath(); g.moveTo(X(b0), Y(0)); g.lineTo(X(b0), Y(Q.bars.length)); g.stroke(); g.setLineDash([]); } }; }, 'Each bar changes one thing only. Dashed: the model on screen. The seeds bar runs from P90 to P10.'));
    if (rnd) { var mid = Q.runs.slice().sort(function (a, b) { return Math.abs(a.v - Q.p50) - Math.abs(b.v - Q.p50); })[0]; add(el('div', { class: 'row' }, [api.button('Show the rock of the middle version', function () { r.seed = mid.seed; keep(); rebuild(); })])); }
    add(p('Not in this range: another map of the top, another idea of the sand bodies, or a trap that leaks.'), next('mout', 'Next: take it to other software'));
  }
  function runRange() {
    var s = st(), u = s.unc, token = ++uncToken, sig = fillSig, f = fvf(), it = R.range(G, props(), { n: u.n, contact: !hasContact() ? 0 : +u.contact, phi: +u.phi, b: u.b / 100 }, f);
    uncBusy = 'Version 0 of ' + u.n; API.redraw(); var last = 0;
    (function step() {
      if (token !== uncToken) return; if (sig !== fillSig) { uncBusy = ''; API.redraw(); return; }
      var t = Date.now(), r; try { do { r = it.next(); } while (!r.done && Date.now() - t < 14); } catch (e) { uncBusy = ''; API.say(e.message, true); API.redraw(); return; }
      if (r.done) { uncertain = { q: r.value, sig: sig, f: f, fluid: s.res.fluid }; uncBusy = ''; API.redraw(); return; }
      uncBusy = 'Version ' + Math.floor(r.value * u.n) + ' of ' + u.n; if (Date.now() - last > 400) { last = Date.now(); var said = document.getElementById('mversions'); if (said) said.textContent = uncBusy; else API.redraw(); } later(step);
    })();
  }

  /* 9. Export */
  function drawOut(box, api) {
    var el = api.el, add = frame(box, api, 'Export', 'Take the grid, the tables and the picture with you.'), s = st(); if (!add || !ready()) return;
    add(el('div', { class: 'row' }, [api.button('Save as GRDECL', function () { api.download('openhole-model.grdecl', M.grdecl(G), 'text/plain'); }, 'b main')]), p('The Eclipse text format that Petrel and tNavigator can import: COORD, ZCORN, ACTNUM, PORO, NTG, PERMX, SWAT' + (s.res.facies.on ? ', FACIES' : '') + (G.fault && G.fault.length ? ', FAULTS' : '') + '. Openhole reads its own file back with the same volumes. It has not been opened in Petrel or tNavigator yet, so compare the volumes there first.'));
    add(el('div', { class: 'row' }, [api.button('Save cells as CSV', function () { api.download('openhole-cells.csv', M.csv(G), 'text/csv'); })]), p('One line per cell, for Excel or Python.'));
    add(el('div', { class: 'row' }, [api.button('Save volume table', function () { var o = ['split,name,bulk_m3,net_m3,pore_m3,hc_pore_m3,in_place_Sm3'], nm = {}; Object.keys(facs()).forEach(function (c) { nm[c] = facName(c); }); ['zone'].concat(s.res.facies.on ? ['facies'] : [], G.blocks > 1 ? ['block'] : []).forEach(function (by) { var V = R.table(G, by, fvf(), nm); V.rows.concat(V.total).forEach(function (q) { o.push([by, '"' + q.name.replace(/"/g, '""') + '"', q.bulk, q.net, q.pore, q.hcpv, q.place].map(function (v) { return typeof v === 'number' ? v.toFixed(0) : v; }).join(',')); }); }); api.download('openhole-volumes.csv', o.join('\r\n') + '\r\n', 'text/csv'); }), uncertain && uncertain.sig === fillSig ? api.button('Save the versions', function () { api.download('openhole-range.csv', ['seed,contact_m_bsl,porosity_shift,volume_factor,in_place_Sm3'].concat(uncertain.q.runs.map(function (x) { return [x.seed, isFinite(x.contact) ? x.contact.toFixed(2) : '', x.dphi.toFixed(4), x.factor.toFixed(4), x.v.toFixed(0)].join(','); })).join('\r\n') + '\r\n', 'text/csv'); }) : null, api.button('Save picture', savePicture)]));
  }

  function lookPart(box, api, add, p) {
    var el = api.el, s = st();
    function check(label, on, set) { var i = el('input', { type: 'checkbox', onchange: function () { set(i.checked); keep(); buildExtra(); render(); } }); i.checked = on; return el('label', { class: 'check' }, [i, label]); }
    var kids = [
      check('Cells', s.cells, function (v) { s.cells = v; }),
      check('Zone surfaces with depth contours', s.surfaces, function (v) { s.surfaces = v; if (v && s.cells) { s.cells = false; API.redraw(); } }),
      s.surfaces ? api.choose('Surface', [['-1', 'All']].concat(G.zones.map(function (z, i) { return [String(i), 'Top ' + z]; }), [[String(G.zones.length), 'Base ' + G.zones[G.zones.length - 1]]]), String(s.surfaceAt), function (v) { s.surfaceAt = +v; keep(); buildExtra(); render(); }) : null,
      s.surfaces && extra && extra.step ? p('Contours every ' + extra.step + ' m.') : null,
      check('Wells and their logs (drawn on top, so they stay visible)', s.wells, function (v) { s.wells = v; }),
      api.choose('Log beside each well', [['GR', 'Gamma ray, 0 to 150'], ['PHIE', 'Porosity, 0 to 0.35'], ['none', 'None']], s.log, function (v) { s.log = v; keep(); render(); }),
      p('Green ticks left of a well are its pay.'),
      check('Water contact plane', s.contactShown, function (v) { s.contactShown = v; }),
      (function () { var i = el('input', { type: 'checkbox', onchange: function () { s.edges = i.checked; keep(); refreshMesh(); } }); i.checked = s.edges; return el('label', { class: 'check' }, [i, 'Cell outlines']); })()
    ];
    ['i', 'j', 'k'].forEach(function (a) {
      var max = { i: G.nx, j: G.ny, k: G.nk }[a] - 1, out = el('small');
      function show() { out.textContent = (vis[a][0] + 1) + ' to ' + (Math.min(max, vis[a][1]) + 1); }
      function slider(end, label) { var i = el('input', { type: 'range', min: 0, max: max, step: 1, value: Math.min(max, vis[a][end]), 'aria-label': label, oninput: function () { vis[a][end] = +i.value; if (vis[a][0] > vis[a][1]) vis[a][1 - end] = +i.value; show(); refreshMesh(); } }); return i; }
      show();
      kids.push(el('div', { class: 'f' }, [el('label', {}, [{ i: 'Cut west to east, i ', j: 'Cut south to north, j ', k: 'Layers from the top, k ' }[a], out]), el('div', {}, [slider(0, 'First ' + a + ' shown'), slider(1, 'Last ' + a + ' shown')])]));
    });
    var fc = el('input', { type: 'checkbox', onchange: function () { vis.on = fc.checked; refreshMesh(); } }); fc.checked = vis.on;
    var lo = el('input', { type: 'text', inputmode: 'decimal', value: vis.lo, placeholder: 'from', 'aria-label': 'Filter from', onchange: function () { vis.lo = lo.value.trim().replace(',', '.'); vis.on = true; fc.checked = true; refreshMesh(); } });
    var hi = el('input', { type: 'text', inputmode: 'decimal', value: vis.hi, placeholder: 'to', 'aria-label': 'Filter to', onchange: function () { vis.hi = hi.value.trim().replace(',', '.'); vis.on = true; fc.checked = true; refreshMesh(); } });
    kids.push(el('label', { class: 'check' }, [fc, 'Show only cells with a value in a range']), api.choose('Value', PROPS.slice(0, 4).concat([['HC', 'Oil or gas in the rock']]), vis.prop, function (v) { vis.prop = v; refreshMesh(); }), el('div', { class: 'row pair' }, [lo, hi]), p('For example porosity from 0.1 shows where porosity is at least 0.1.'));
    kids.push(el('div', { class: 'row' }, [api.button('Show everything again', function () { vis.i = [0, G.nx - 1]; vis.j = [0, G.ny - 1]; vis.k = [0, G.nk - 1]; vis.on = false; API.redraw(); refreshMesh(); }, 'link')]));
    seisKids(api, kids, p, check);
    add(fold(api, 'look', 'Look inside, surfaces and seismic', kids));
  }
  function seisKids(api, kids, p, check) {
    var el = api.el, s = st(), seis = api.seis, vol = seis.vol;
    kids.push(el('h4', { text: 'Seismic and faults' }));
    if (!vol) {
      var file = seis.state.file;
      kids.push(p(file ? 'Open ' + file.name + ' again to see the seismic here. Your picks are kept.' : 'Open a SEG-Y file to stand a seismic line inside the model. The model works without it.'), el('div', { class: 'row' }, [api.button('Open a SEG-Y file', function () { window.OHFiles.again(); }), window.OHPractice && !file ? api.button('Use the practice volume', function () { window.OHPractice.start(api); }) : null]));
      return;
    }
    if (!vol.hasXY) { kids.push(p('This seismic file has no map coordinates, so it cannot be placed with the wells.')); return; }
    if (!G.td) { kids.push(p('No well has a checkshot or a tie, so seismic time cannot be turned into depth. Load a checkshot on the Depth page.')); return; }
    ['il', 'xl'].forEach(function (dir) {
      var lo = dir === 'il' ? vol.il(0) : vol.xl(0), hi = dir === 'il' ? vol.il(vol.nIl - 1) : vol.xl(vol.nXl - 1);
      var i = el('input', { type: 'number', min: lo, max: hi, step: dir === 'il' ? vol.ilStep : vol.xlStep, value: s[dir], placeholder: 'none', onchange: function () { s[dir] = i.value === '' ? '' : +i.value; keep(); loadSeis(dir); render(); API.redraw(); } });
      kids.push(api.field(dir === 'il' ? 'Inline' : 'Crossline', lo + ' to ' + hi, i));
      if (s[dir] !== '') { loadSeis(dir); var t = seisTex[dir]; if (t && t.note) kids.push(p(t.note)); }
    });
    var w = located()[0], at = w && seis.wellAt(w);
    if (at && at[0] >= 0 && at[1] >= 0 && at[0] < vol.nIl && at[1] < vol.nXl) kids.push(el('div', { class: 'row' }, [api.button('Lines through ' + w.name, function () { s.il = vol.il(Math.round(at[0])); s.xl = vol.xl(Math.round(at[1])); keep(); loadSeis('il'); loadSeis('xl'); API.redraw(); }), s.il !== '' || s.xl !== '' ? api.button('No seismic', function () { s.il = s.xl = ''; keep(); dropSeis(); API.redraw(); render(); }, 'link') : null]));
    kids.push(api.choose('Seismic colours', [['rwb', 'Positive red, negative blue'], ['grey', 'Positive black, negative white'], ['rwk', 'Positive red, negative black']], s.colours, function (v) { s.colours = v; keep(); loadSeis('il'); loadSeis('xl'); render(); }));
    kids.push(p('Positive amplitude means ' + (seis.state.file.polarity === -1 ? 'a decrease' : 'an increase') + ' in acoustic impedance (the setting from the tie page' + (seis.state.file.polarity === -1 ? '' : ', the usual start value') + '). The lines are stretched from time to depth with the average of the wells\u2019 time and depth, assuming seismic time 0 is at ' + (seis.datum() ? seis.datum() + ' m above sea level' : 'sea level') + '. Away from the wells that depth can be far off.'));
    if (seis.state.faults.length) kids.push(check('Picked faults', s.faults, function (v) { s.faults = v; }), null);
  }

  /* One 3D picture for all steps: the page that is shown borrows it. */
  function page(label, drawIt, colour) {
    var home = null;
    return { label: label, bare: true, stage: function (box, api) { home = box; if (!ui) stage(box, api); }, onShow: function (api) {
      if (ui.bar.parentNode !== home) home.append(ui.bar, ui.plate);
      if (colour && last !== label) { var c = colour(); if (c) st().prop = c; } last = label; onShow(api);
    }, onHide: onHide, draw: drawIt };
  }
  var last = '';
  function facOr(x) { return function () { return st().res.facies.on ? 'FAC' : x; }; }
  window.OHPages = window.OHPages || {};
  window.OHPages.model = page('Structure', drawStructure);
  window.OHPages.blocked = page('Blocked wells', drawBlocked);
  window.OHPages.vario = page('Variogram', drawVario);
  window.OHPages.mfacies = page('Facies', drawFacies, facOr(''));
  window.OHPages.mrock = page('Porosity', drawRock, function () { return 'PHIE'; });
  window.OHPages.msat = page('Saturation', drawSat, function () { return 'SW'; });
  window.OHPages.mvol = page('Volumes', drawVolumes, function () { return 'HC'; });
  window.OHPages.mrange = page('Range', drawRange);
  window.OHPages.mout = page('Export', drawOut);
})();
