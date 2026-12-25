/* Depth shift: line up logs from different runs, and core plugs with logs.
   Settings are in w.ext.shift = {curves: {NAME: {s, ties}}, core: {s, ties}}. s is positive downward.
   ties are [from, to] pairs: what was logged at "from" is moved to "to". */
(function () {
  'use strict';

  function ties(m) { return (m && m.ties) || []; }
  function isSet(m) { return !!m && (ties(m).length > 0 || !!m.s); }

  /* Piecewise linear through the pairs [x, y] (x ascending), the end difference held outside them. */
  function along(pairs, z) {
    var n = pairs.length, a = pairs[0], b = pairs[n - 1];
    if (z <= a[0]) return z + a[1] - a[0];
    if (z >= b[0]) return z + b[1] - b[0];
    var i = 1; while (pairs[i][0] < z) i++;
    a = pairs[i - 1]; b = pairs[i];
    return a[1] + (b[1] - a[1]) * (z - a[0]) / (b[0] - a[0]);
  }
  /* Where the thing logged at z ends up, and the other way round. */
  function moved(m, z) { return ties(m).length ? along(ties(m), z) : z + ((m && m.s) || 0); }
  function source(m, z) { return ties(m).length ? along(ties(m).map(function (t) { return [t[1], t[0]]; }), z) : z - ((m && m.s) || 0); }

  /* A new tie list with [from, to] added, or null when it would cross or repeat another. */
  function addTie(list, from, to) {
    if (!isFinite(from) || !isFinite(to)) return null;
    var out = (list || []).concat([[from, to]]).sort(function (a, b) { return a[0] - b[0]; });
    for (var i = 1; i < out.length; i++) if (!(out[i][0] > out[i - 1][0] && out[i][1] > out[i - 1][1])) return null;
    return out;
  }

  function typical(depth) {
    var d = []; for (var i = 1; i < depth.length && d.length < 2000; i++) d.push(depth[i] - depth[i - 1]);
    d.sort(function (a, b) { return a - b; });
    return d.length ? d[d.length >> 1] : 1;
  }
  /* Value at depth z, straight line between samples. j: a sample at or above z. No values across holes. */
  function valueAt(depth, data, z, j, gap) {
    var a = depth[j], b = depth[j + 1], eps = 1e-6;
    if (Math.abs(z - a) < eps) return data[j];
    if (b === undefined) return NaN;
    if (Math.abs(z - b) < eps) return data[j + 1];
    if (z < a || z > b || b - a > gap) return NaN;
    return data[j] + (data[j + 1] - data[j]) * (z - a) / (b - a);
  }
  function below(depth, z) { var lo = 0, hi = depth.length - 1; while (lo < hi) { var m = (lo + hi + 1) >> 1; if (depth[m] <= z) lo = m; else hi = m - 1; } return lo; }
  function sample(depth, data, z) { return depth.length ? valueAt(depth, data, z, below(depth, z), 2.5 * typical(depth)) : NaN; }

  /* The curve after the move, on the same depths. */
  function shiftData(depth, data, m) {
    var n = depth.length, out = new Float64Array(n), gap = 2.5 * typical(depth), j = 0;
    var back = ties(m).length ? ties(m).map(function (t) { return [t[1], t[0]]; }) : null, s = (m && m.s) || 0;
    for (var i = 0; i < n; i++) {
      var z = back ? along(back, depth[i]) : depth[i] - s; // z rises with i because ties cannot cross
      while (j + 1 < n && depth[j + 1] <= z + 1e-6) j++;
      out[i] = valueAt(depth, data, z, j, gap);
    }
    return out;
  }

  function prepareCurve(w, c, m) {
    if (!c.raw) c.raw = c.data;
    var input = c.shiftOut && c.data === c.shiftOut ? c.shiftIn : c.data;
    if (!isSet(m)) { c.data = input; c.shiftOut = c.shiftIn = null; return; }
    var key = JSON.stringify([m.s || 0, ties(m)]);
    if (!c.shiftOut || c.shiftIn !== input || c.shiftKey !== key) { c.shiftIn = input; c.shiftKey = key; c.shiftOut = shiftData(w.depth, input, m); }
    c.data = c.shiftOut;
  }
  /* r.ds is how far this page has moved a plug, so d - ds is the depth before the move. */
  function prepareCore(core, m) {
    (core || []).forEach(function (r) {
      if (!isSet(m)) { if (r.ds !== undefined) { r.d = +(r.d - r.ds).toFixed(6); delete r.ds; } return; }
      var base = r.ds === undefined ? r.d : +(r.d - r.ds).toFixed(6), d = +moved(m, base).toFixed(6);
      r.d = d; r.ds = +(d - base).toFixed(6);
    });
  }
  function prepare(w) {
    var s = (w.ext && w.ext.shift) || {}, set = s.curves || {};
    w.curves.forEach(function (c) { prepareCurve(w, c, set[c.name]); });
    prepareCore(w.core, s.core);
  }

  function pearson(x, y) {
    var n = x.length, sx = 0, sy = 0, xx = 0, yy = 0, xy = 0, i;
    for (i = 0; i < n; i++) { sx += x[i]; sy += y[i]; }
    sx /= n; sy /= n;
    for (i = 0; i < n; i++) { var a = x[i] - sx, b = y[i] - sy; xx += a * a; yy += b * b; xy += a * b; }
    return xx > 1e-20 && yy > 1e-20 ? xy / Math.sqrt(xx * yy) : NaN;
  }
  function logv(v, log) { return !log ? v : v > 0 ? Math.log(v) / Math.LN10 : NaN; }

  /* Correlation of two logs over [from, to] with the moving one shifted by lag. */
  function corrAt(depth, ref, mov, lag, o) {
    var x = [], y = [], gap = 2.5 * typical(depth), j = 0, n = depth.length;
    for (var i = below(depth, o.from); i < n && depth[i] <= o.to + 1e-6; i++) {
      if (depth[i] < o.from - 1e-6) continue;
      var z = depth[i] - lag; if (!j) j = below(depth, z);
      while (j + 1 < n && depth[j + 1] <= z + 1e-6) j++;
      var a = logv(ref[i], o.refLog), b = logv(valueAt(depth, mov, z, j, gap), o.movLog);
      if (a === a && b === b) { x.push(a); y.push(b); }
    }
    return { r: x.length >= 10 ? pearson(x, y) : NaN, n: x.length };
  }
  /* Same for plugs: points [{d, v}] against the reference read at d + lag. */
  function corrPoints(depth, ref, pts, lag, o) {
    var x = [], y = [];
    pts.forEach(function (p) { var z = p.d + lag; if (z < o.from || z > o.to) return; var a = logv(sample(depth, ref, z), o.refLog); if (a === a && isFinite(p.v)) { x.push(a); y.push(p.v); } });
    return { r: x.length >= 6 ? pearson(x, y) : NaN, n: x.length };
  }
  /* The shift within ±o.max with the largest |r|. Shifts that lose more than a fifth of the overlap are not allowed. */
  function best(score, o) {
    var all = [], top = 0, k = Math.floor(o.max / o.step + 1e-6), found = null;
    for (var i = -k; i <= k; i++) { var lag = +(i * o.step).toFixed(6), s = score(lag); s.lag = lag; all.push(s); top = Math.max(top, s.n); }
    all.forEach(function (s) { if (s.r === s.r && s.n >= .8 * top && (!found || Math.abs(s.r) > Math.abs(found.r) + 1e-12 || (Math.abs(s.r) > Math.abs(found.r) - 1e-12 && Math.abs(s.lag) < Math.abs(found.lag)))) found = s; });
    if (found) found.edge = Math.abs(found.lag) > (k - .5) * o.step;
    return found;
  }
  function suggest(depth, ref, mov, o) { return best(function (lag) { return corrAt(depth, ref, mov, lag, o); }, { max: o.max, step: typical(depth) }); }
  function suggestPoints(depth, ref, pts, o) { return best(function (lag) { return corrPoints(depth, ref, pts, lag, o); }, { max: o.max, step: typical(depth) }); }

  var calc = { moved: moved, source: source, addTie: addTie, sample: sample, shiftData: shiftData, prepare: prepare, pearson: pearson, corrAt: corrAt, corrPoints: corrPoints, suggest: suggest, suggestPoints: suggestPoints };
  if (typeof module !== 'undefined' && module.exports) { module.exports = calc; return; }

  var CORE = '\u0001core', states = {};
  function settings(w) { if (!w.ext.shift) w.ext.shift = { curves: {}, core: null }; if (!w.ext.shift.curves) w.ext.shift.curves = {}; return w.ext.shift; }
  function getSet(w, name) { var s = w.ext.shift; if (!s) return null; return name === CORE ? s.core : (s.curves || {})[name]; }
  function putSet(w, name, m) {
    var s = settings(w), v = isSet(m) ? { s: m.s || 0, ties: ties(m).map(function (t) { return t.slice(); }) } : null;
    if (name === CORE) s.core = v; else if (v) s.curves[name] = v; else delete s.curves[name];
  }
  function curveNamed(w, name) { return w.curves.filter(function (c) { return c.name === name; })[0]; }
  function refOfName(w, name) { if (name[0] === '=') return name; var role = Object.keys(w.roles).filter(function (r) { return w.roles[r] === name; })[0]; return role ? '@' + role : '#' + name; }
  /* The curve before this page moved it (after any data check fix). */
  function unshifted(w, name) { var c = curveNamed(w, name); return c.shiftOut && c.data === c.shiftOut ? c.shiftIn : c.data; }

  function state(w) {
    var s = states[w.id];
    if (!s) {
      var span = w.unit === 'm' ? 30 : 100, mid = (w.depth[0] + w.depth[w.depth.length - 1]) / 2, p = (w.list || []).slice().sort(function (a, b) { return b.hpt - a.hpt; })[0];
      if (p) mid = (p.top + p.base) / 2;
      s = states[w.id] = { mov: null, ref: null, from: Math.round(mid - span / 2), to: Math.round(mid + span / 2), max: w.unit === 'm' ? 3 : 10, together: {}, msg: null };
    }
    var names = w.curves.map(function (c) { return c.name; });
    if (s.mov === CORE ? !w.core : names.indexOf(s.mov) < 0) s.mov = w.roles.RHOB || names.filter(function (n) { return n !== w.roles.GR; })[0] || names[0];
    var okRef = s.ref && (s.ref[0] === '=' ? w.calc[s.ref.slice(1)] : names.indexOf(s.ref) >= 0);
    if (!okRef || s.ref === s.mov) s.ref = w.roles.GR && w.roles.GR !== s.mov ? w.roles.GR : names.filter(function (n) { return n !== s.mov; })[0] || '=PHIT';
    return s;
  }

  function draw(box, api) {
    var w = api.well(), el = api.el, D = api.D, u = ' ' + w.unit;
    function add() { for (var i = 0; i < arguments.length; i++) if (arguments[i]) box.append(arguments[i]); }
    api.heading('Depth shift', 'Logs from different runs can be off by a few feet or metres. Move one until its beds sit at the same depth as the other.').forEach(function (x) { add(x); });
    if (w.curves.length < 2 || w.depth.length < 2) { add(el('p', { text: 'This needs at least two curves.' })); return; }
    var s = state(w), core = s.mov === CORE, names = w.curves.map(function (c) { return c.name; });
    var opts = names.map(function (n) { return [n, n]; }), movOpts = opts.concat(w.core ? [[CORE, 'Core plugs']] : []);
    var refOpts = opts.filter(function (o) { return o[0] !== s.mov; }).concat(core ? [['=PHIT', 'Total porosity']] : []);
    var movName = core ? 'the core plugs' : s.mov, refName = s.ref[0] === '=' ? 'total porosity' : s.ref;
    if (!core && isSet(getSet(w, s.mov))) names.forEach(function (n) { if (s.together[n] === undefined && JSON.stringify(getSet(w, n)) === JSON.stringify(getSet(w, s.mov))) s.together[n] = true; });
    var group = core ? [CORE] : [s.mov].concat(names.filter(function (n) { return n !== s.mov && n !== s.ref && s.together[n]; }));

    add(api.choose('Move', movOpts, s.mov, function (v) { s.mov = v; if (v === CORE) s.ref = '=PHIT'; s.together = {}; s.msg = null; api.redraw(); }),
      api.choose('Line it up with', refOpts, s.ref, function (v) { s.ref = v; s.msg = null; api.redraw(); }));
    if (!core) {
      var others = names.filter(function (n) { return n !== s.mov && n !== s.ref; });
      if (others.length) add(el('details', { class: 'more', open: group.length > 1 ? true : false }, [el('summary', { text: 'Move other curves with it' + (group.length > 1 ? ' (' + (group.length - 1) + ')' : '') }),
        el('p', { class: 'plotnote', text: 'Tick the curves measured in the same tool run. They get the same move.' })].concat(others.map(function (n) {
        return el('label', { class: 'check' }, [el('input', { type: 'checkbox', checked: !!s.together[n], onchange: function () { s.together[n] = this.checked; if (isSet(getSet(w, s.mov))) { putSet(w, n, this.checked ? getSet(w, s.mov) : null); api.changed(); } else api.redraw(); } }), n]);
      }))));
    }

    function apply(m) { group.forEach(function (n) { putSet(w, n, m); }); }
    function current() { var m = getSet(w, s.mov); return { s: (m && m.s) || 0, ties: ties(m).map(function (t) { return t.slice(); }) }; }
    function nudged(m, d) { var q = +(d).toFixed(2); return m.ties.length ? { s: 0, ties: m.ties.map(function (t) { return [t[0], +(t[1] + q).toFixed(2)]; }) } : { s: +(m.s + q).toFixed(2), ties: [] }; }

    var cv = el('canvas', { role: 'img', 'aria-label': movName + ' and ' + refName + ' against depth', style: 'display:block;width:100%;height:420px;touch-action:none;cursor:ns-resize;border:1px solid #8b95a6;box-sizing:border-box;margin-top:8px' });
    var H = 420, TOP = 20, LEFT = 50;
    var movLook = api.look(core ? '=PHIT' : refOfName(w, s.mov)), refLook = api.look(refOfName(w, s.ref));
    if (core) movLook = Object.assign({}, movLook, { color: '#17202e' });
    if (movLook.color === refLook.color) movLook = Object.assign({}, movLook, { color: '#7a00c2' });
    /* Scale each curve to what it reads in this interval, so the beds are easy to see. Left stays left as on the log. */
    function fit(look, data) {
      var v = []; for (var i = D.find(w.depth, s.from); i < w.depth.length && w.depth[i] <= s.to; i++) if (isFinite(data[i]) && !(look.log && data[i] <= 0)) v.push(data[i]);
      var lo = api.P.quantile(v, .01), hi = api.P.quantile(v, .99); if (!(hi > lo)) return look;
      var room = look.log ? Math.pow(hi / lo, .08) : (hi - lo) * .08; lo = look.log ? lo / room : lo - room; hi = look.log ? hi * room : hi + room;
      return Object.assign({}, look, look.min > look.max ? { min: hi, max: lo } : { min: lo, max: hi });
    }
    function paint() {
      var width = cv.clientWidth || 320, r = window.devicePixelRatio || 1, g;
      cv.width = Math.round(width * r); cv.height = Math.round(H * r); g = cv.getContext('2d'); g.setTransform(r, 0, 0, r, 0, 0);
      g.fillStyle = '#fff'; g.fillRect(0, 0, width, H);
      var ph = H - TOP, pw = width - LEFT - 6, ppu = ph / (s.to - s.from), step = D.nice(s.to - s.from, 8);
      g.font = '13px ' + D.FONT; g.textBaseline = 'middle';
      g.strokeStyle = '#e0e3ea'; g.lineWidth = 1; g.fillStyle = '#17202e'; g.textAlign = 'right';
      for (var z = Math.ceil(s.from / step) * step; z <= s.to; z += step) { var y = Math.round(TOP + (z - s.from) * ppu) + .5; g.beginPath(); g.moveTo(LEFT, y); g.lineTo(width - 6, y); g.stroke(); if (y < H - 6 && y > TOP + 6) g.fillText(api.dep(z, step < 1 ? 1 : 0), LEFT - 4, y); }
      g.textAlign = 'left'; g.fillStyle = refLook.color; g.fillText(refName, LEFT, 10); g.textAlign = 'right'; g.fillStyle = movLook.color; g.fillText(movName, width - 6, 10);
      g.save(); g.beginPath(); g.rect(LEFT, TOP, pw, ph); g.clip();
      function line(data, look, alpha) {
        var pen = false, i0 = Math.max(0, D.find(w.depth, s.from) - 1); g.globalAlpha = alpha; g.strokeStyle = look.color; g.lineWidth = 1.5; g.beginPath();
        for (var i = i0; i < w.depth.length; i++) {
          var v = data[i];
          if (!isFinite(v) || (look.log && v <= 0)) pen = false;
          else { var x = LEFT + pw * Math.max(-.02, Math.min(1.02, D.frac(v, look))), y = TOP + (w.depth[i] - s.from) * ppu; if (pen) g.lineTo(x, y); else g.moveTo(x, y); pen = true; }
          if (w.depth[i] > s.to) break;
        }
        g.stroke(); g.globalAlpha = 1;
      }
      var m = getSet(w, s.mov), ref = api.get(w, refOfName(w, s.ref)), rl = fit(refLook, ref), ml = core ? rl : fit(movLook, unshifted(w, s.mov));
      line(ref, rl, 1);
      if (core) w.core.forEach(function (p) {
        var x = LEFT + pw * D.frac(p.por, ml);
        function dot(d, fill, edge) { var y = TOP + (d - s.from) * ppu; g.beginPath(); g.arc(x, y, 3.5, 0, 7); g.fillStyle = fill; g.fill(); g.strokeStyle = edge; g.lineWidth = 1; g.stroke(); }
        if (p.ds) dot(p.d - p.ds, '#fff', '#b9c0cb'); dot(p.d, '#ffd91a', '#000');
      });
      else { if (isSet(m)) line(unshifted(w, s.mov), ml, .25); line(curveNamed(w, s.mov).data, ml, 1); }
      ties(m).forEach(function (t) { var y = TOP + (t[1] - s.from) * ppu; g.strokeStyle = '#e600a9'; g.setLineDash([5, 3]); g.beginPath(); g.moveTo(LEFT, y); g.lineTo(width - 6, y); g.stroke(); g.setLineDash([]); });
      g.restore();
    }
    var grab = null;
    cv.onpointerdown = function (e) { grab = { y: e.clientY, m: current(), moved: false }; cv.setPointerCapture(e.pointerId); };
    cv.onpointermove = function (e) { if (!grab) return; var d = (e.clientY - grab.y) * (s.to - s.from) / (cv.clientHeight - TOP); if (!grab.moved && Math.abs(e.clientY - grab.y) < 3) return; grab.moved = true; s.msg = null; apply(nudged(grab.m, Math.round(d * 10) / 10)); api.live(); };
    cv.onpointerup = cv.onpointercancel = function () { var was = grab && grab.moved; grab = null; if (was) api.changed(); };
    add(cv, el('p', { class: 'plotnote', text: 'Drag the plot up or down to move ' + movName + '. ' + (core ? 'Yellow dots are the plugs now, pale circles where they were.' : 'The pale line is where it was logged.') + ' Each curve is scaled to its own range here.' }));
    api.onUpdate(paint);

    function num(label, value, done) { var i = api.numIn(value, 1, function () { }, function () { var v = parseFloat(i.value.replace(',', '.')); if (isFinite(v)) done(v); }); i.setAttribute('aria-label', label); return i; }
    var half = (s.to - s.from) / 2;
    add(el('div', { class: 'row' }, [el('div', { class: 'pair' }, [num('Interval top', s.from, function (v) { if (v < s.to) { s.from = v; s.msg = null; api.redraw(); } }), 'to', num('Interval base', s.to, function (v) { if (v > s.from) { s.to = v; s.msg = null; api.redraw(); } }), w.unit])]),
      el('div', { class: 'row' }, [
        api.button('Up', function () { s.from -= half; s.to -= half; s.msg = null; api.redraw(); }),
        api.button('Down', function () { s.from += half; s.to += half; s.msg = null; api.redraw(); }),
        api.button('Show on log', function () { api.zoomTo(s.from, s.to); })]));

    var now = current();
    if (!now.ties.length) add(api.field('Shift', w.unit + ', + is deeper', el('div', { class: 'num' }, [num('Shift', now.s, function (v) { s.msg = null; apply({ s: v, ties: [] }); api.changed(); }), w.unit])));

    add(el('h4', { text: 'Suggest a shift' }), api.field('Search up to', w.unit + ' each way', el('div', { class: 'num' }, [num('Search range', s.max, function (v) { if (v > 0) { s.max = Math.min(v, w.unit === 'm' ? 30 : 100); s.msg = null; api.redraw(); } }), w.unit])),
      el('div', { class: 'row' }, api.button('Suggest', function () {
        var o = { from: s.from, to: s.to, max: s.max, refLog: refLook.log, movLog: !core && movLook.log }, ref = api.get(w, refOfName(w, s.ref)), r, before, pts;
        if (core) {
          pts = w.core.map(function (p) { return { d: p.d - (p.ds || 0), v: p.por }; });
          before = corrPoints(w.depth, ref, w.core.map(function (p) { return { d: p.d, v: p.por }; }), 0, o);
          r = suggestPoints(w.depth, ref, pts, o);
        } else {
          before = corrAt(w.depth, ref, curveNamed(w, s.mov).data, 0, o);
          r = suggest(w.depth, ref, unshifted(w, s.mov), o);
        }
        s.msg = { r: r, before: before }; api.redraw();
      }, 'b main')));
    if (s.msg) {
      var r = s.msg.r;
      if (!r) add(el('p', { text: 'Not enough overlapping ' + (core ? 'plugs' : 'samples') + ' in this interval to compare.' }));
      else {
        add(el('p', { text: 'Best: move ' + movName + ' by ' + (r.lag > 0 ? '+' : '') + r.lag + u + ' from where ' + (core ? 'they were measured' : 'it was logged') + '. Correlation with ' + refName + ': ' + (isNaN(s.msg.before.r) ? 'none' : s.msg.before.r.toFixed(2)) + ' now, ' + r.r.toFixed(2) + ' after (' + r.n + (core ? ' plugs' : ' samples') + ').' }),
          r.edge ? el('p', { class: 'plotnote', text: 'The best value is at the edge of the search range, so there may be no real match.' }) : null,
          Math.abs(r.r) < .5 ? el('p', { class: 'plotnote', text: 'This is a weak match. Do not rely on it.' }) : null,
          el('div', { class: 'row' }, api.button('Use this shift', function () { apply({ s: r.lag, ties: [] }); s.msg = null; api.changed(); })),
          el('p', { class: 'plotnote', text: 'A high number is not proof. Check on the plot that the same beds line up, and try another interval. Correlation here runs from -1 to 1 and a negative one can be normal.' }));
      }
    }

    add(el('h4', { text: 'Stretch and squeeze with tie pairs' }), el('p', { class: 'plotnote', text: 'Pick a bed: the depth where it is logged now on ' + movName + ' (before any move), and the depth it should be at. With tie pairs the single shift is not used. Between pairs the depths are stretched evenly; outside them the end shift is held.' }));
    var a = el('input', { type: 'text', inputmode: 'decimal', 'aria-label': 'Tie from depth', style: 'width:80px' }), b = el('input', { type: 'text', inputmode: 'decimal', 'aria-label': 'Tie to depth', style: 'width:80px' });
    add(el('div', { class: 'row' }, [el('div', { class: 'pair' }, ['from', a, 'to', b]), api.button('Add pair', function () {
      var list = addTie(current().ties, parseFloat(a.value.replace(',', '.')), parseFloat(b.value.replace(',', '.')));
      if (!list) { api.say('Write both depths. Tie pairs must not cross or repeat.', true); return; }
      api.say(''); s.msg = null; apply({ s: 0, ties: list }); api.changed();
    })]));
    now.ties.forEach(function (t, i) { add(el('div', { class: 'row', style: 'justify-content:space-between' }, [el('span', { text: api.dep(t[0], 2) + ' moved to ' + api.dep(t[1], 2) + u }), api.cross('Delete tie pair ' + (i + 1), function () { var list = now.ties.slice(); list.splice(i, 1); apply({ s: 0, ties: list }); api.changed(); })])); });

    var set = w.ext.shift || {}, done = Object.keys(set.curves || {}).concat(isSet(set.core) ? [CORE] : []);
    add(el('h4', { text: 'Moves in this well' }));
    if (!done.length) add(el('p', { class: 'plotnote', text: 'None. Everything is at its logged depth.' }));
    done.forEach(function (n) {
      var m = getSet(w, n), text = (n === CORE ? 'Core plugs' : n) + ': ' + (ties(m).length ? ties(m).length + ' tie pair' + (ties(m).length > 1 ? 's' : '') : (m.s > 0 ? '+' : '') + m.s + u);
      add(el('div', { class: 'row', style: 'justify-content:space-between' }, [el('span', { text: text }), api.cross('Undo the move of ' + (n === CORE ? 'core plugs' : n), function () { putSet(w, n, null); if (n !== CORE) s.together[n] = false; s.msg = null; api.changed(); })]));
    });
    if (done.length) add(el('p', { class: 'plotnote', text: 'The file is not changed. Zones and the water zone stay at their depths. Saving results as LAS writes the moved curves.' }));
  }

  window.OHPages = window.OHPages || {};
  window.OHPages.shift = { label: 'Depth shift', prepare: function (w) { prepare(w); }, draw: draw };
})();
