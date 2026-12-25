/* Deviation survey and checkshot: true vertical depth, depth below sea level, two-way time. */
(function () {
  'use strict';
  var RAD = Math.PI / 180;

  function vec(r) { var i = r.inc * RAD, a = r.azi * RAD; return [Math.sin(i) * Math.cos(a), Math.sin(i) * Math.sin(a), Math.cos(i)]; } // north, east, down
  function rf(b) { return b < 1e-6 ? 1 : 2 / b * Math.tan(b / 2); }
  function lower(rows, md) { var a = 0, b = rows.length - 1; while (a < b) { var m = (a + b + 1) >> 1; if (rows[m].md <= md) a = m; else b = m - 1; } return a; }

  /* rows: [{md, inc, azi}] or [{md, tvd}], ascending. Returns md -> {tvd, inc, north, east, below}.
     useTvd takes the TVD column even when there are angles. */
  function path(rows, useTvd) {
    if (!rows || !rows.length) return null;
    var angles = !useTvd && rows[0].inc !== undefined, first = rows[0], last = rows[rows.length - 1];
    if (!angles && first.tvd === undefined) angles = true;
    var tvd0 = first.tvd !== undefined ? first.tvd : first.md;
    var st = [{ tvd: tvd0, north: 0, east: 0 }], i;
    function arc(k, f) { // position at fraction f of the leg from station k to k+1
      var p = vec(rows[k]), q = vec(rows[k + 1]), s = st[k], len = (rows[k + 1].md - rows[k].md) * f;
      var beta = Math.acos(Math.max(-1, Math.min(1, p[0] * q[0] + p[1] * q[1] + p[2] * q[2])));
      var a = 1 - f, c = f;
      if (beta > 1e-6) { a = Math.sin((1 - f) * beta) / Math.sin(beta); c = Math.sin(f * beta) / Math.sin(beta); }
      var t = [a * p[0] + c * q[0], a * p[1] + c * q[1], a * p[2] + c * q[2]], half = len / 2 * rf(beta * f);
      return { tvd: s.tvd + half * (p[2] + t[2]), north: s.north + half * (p[0] + t[0]), east: s.east + half * (p[1] + t[1]), inc: Math.acos(Math.max(-1, Math.min(1, t[2]))) / RAD };
    }
    if (angles) for (i = 0; i < rows.length - 1; i++) st.push(arc(i, 1));
    function slope(k) { var d = (rows[k + 1].tvd - rows[k].tvd) / (rows[k + 1].md - rows[k].md); return Math.max(-1, Math.min(1, d)); }
    var at = function (md) {
      var n = rows.length;
      if (md <= first.md) return { tvd: tvd0 - (first.md - md), inc: 0, north: 0, east: 0, below: false };
      var below = md > last.md, k = below ? n - 1 : lower(rows, md);
      if (angles) {
        if (k < n - 1) { var p = arc(k, (md - rows[k].md) / (rows[k + 1].md - rows[k].md)); p.below = false; return p; }
        var t = vec(last), e = st[n - 1], len = md - last.md; // straight on at the last angle
        return { tvd: e.tvd + len * t[2], north: e.north + len * t[0], east: e.east + len * t[1], inc: last.inc, below: below };
      }
      var j = Math.min(k, n - 2), c = j < 0 ? 1 : slope(j);
      return { tvd: rows[k].tvd + (md - rows[k].md) * c, inc: Math.acos(c) / RAD, north: NaN, east: NaN, below: below };
    };
    at.angles = angles;
    at.last = last.md;
    return at;
  }

  function interp(rows, md, key) { // only inside the measured range
    if (!rows.length || md < rows[0].md || md > rows[rows.length - 1].md) return NaN;
    var k = lower(rows, md), a = rows[k], b = rows[k + 1];
    return !b || md === a.md ? a[key] : a[key] + (b[key] - a[key]) * (md - a.md) / (b.md - a.md);
  }
  function factor(from, to) { return !from || from === to ? 1 : from === 'ft' ? .3048 : 1 / .3048; }
  function inUnit(rows, f) { return f === 1 ? rows : rows.map(function (r) { var o = Object.assign({}, r); o.md *= f; if (o.tvd !== undefined) o.tvd *= f; return o; }); }

  /* Vertical extent of each sample: TVD at its bottom minus TVD at its top. */
  function vertical(at, depth, h) {
    var out = new Float64Array(depth.length);
    for (var i = 0; i < depth.length; i++) out[i] = at(depth[i] + h[i] / 2).tvd - at(depth[i] - h[i] / 2).tvd;
    return out;
  }
  function netPay(depth, h, v, pay, top, base) {
    var md = 0, tv = 0;
    for (var i = 0; i < depth.length; i++) if (pay[i] === 1 && depth[i] >= top && depth[i] < base) { md += h[i]; tv += v[i]; }
    return { md: md, tv: tv };
  }
  function thin(rows, max) {
    if (rows.length <= max) return rows;
    var step = Math.ceil(rows.length / max), out = rows.filter(function (r, i) { return i % step === 0; });
    if (out[out.length - 1] !== rows[rows.length - 1]) out.push(rows[rows.length - 1]);
    return out;
  }
  function survey(w) { var s = w.ext && w.ext.survey; return s && s.survey; }
  function pathOf(w) { var s = survey(w); return s ? path(inUnit(s.rows, factor(s.unit, w.unit)), s.useTvd) : null; }

  function compute(w) {
    var s = w.ext && w.ext.survey;
    if (!s) return;
    var n = w.depth.length, at = pathOf(w), i;
    if (at) {
      var tvd = new Float64Array(n);
      for (i = 0; i < n; i++) tvd[i] = at(w.depth[i]).tvd;
      w.calc.TVD = tvd;
      if (w.kb !== null && w.kb !== undefined) { var kb = w.unit === 'ft' ? w.kb / .3048 : w.kb; w.calc.TVDSS = tvd.map(function (v) { return v - kb; }); }
    }
    if (s.checkshot) {
      var cs = inUnit(s.checkshot.rows, factor(s.checkshot.unit, w.unit)), twt = new Float64Array(n);
      for (i = 0; i < n; i++) twt[i] = interp(cs, w.depth[i], 'twt');
      w.calc.TWT = twt;
    }
  }

  var calc = { path: path, interp: interp, vertical: vertical, netPay: netPay, thin: thin, compute: compute };
  if (typeof module !== 'undefined' && module.exports) { module.exports = calc; return; }

  function key(s) { return String(s || '').toUpperCase().replace(/[^A-Z0-9]/g, ''); }

  /* Take the survey and checkshot of this well out of a file. */
  function load(w, file, api) {
    file.arrayBuffer().then(function (b) { return window.OHImport.read(file.name, b); }).then(function (items) {
      var got = [], notes = [];
      ['survey', 'checkshot'].forEach(function (kind) {
        var list = items.filter(function (i) { return i.kind === kind; });
        if (!list.length) return;
        var hit = list.filter(function (i) { return key(i.wellHint) === key(w.name); })[0];
        if (!hit && list.length === 1) { hit = list[0]; if (hit.wellHint) notes.push('The file names the well ' + hit.wellHint + ', not ' + w.name + '. Check that it is the right one.'); }
        if (!hit) throw new Error('The file has several wells (' + list.map(function (i) { return i.wellHint; }).join(', ') + ') and none is called ' + w.name + '.');
        w.ext.survey = w.ext.survey || {};
        w.ext.survey[kind] = { rows: thin(hit.rows, 2000), unit: hit.unit || w.unit, assumed: !hit.unit, file: file.name };
        got.push(kind === 'survey' ? 'Survey' : 'Checkshot');
      });
      if (!got.length) throw new Error('This file is not a deviation survey or a checkshot. A survey has MD with inclination and azimuth, or MD with TVD. A checkshot has MD and TWT.');
      api.changed();
      api.say(got.join(' and ') + ' loaded for ' + w.name + '. ' + notes.join(' '));
    }).catch(function (e) { api.say(file.name + ': ' + e.message, true); });
  }

  function table(api, head, rows) {
    var el = api.el;
    return el('table', {}, [el('thead', {}, el('tr', {}, head.map(function (t) { return el('th', { text: t }); }))), el('tbody', {}, rows.map(function (r) { return el('tr', {}, r.map(function (c) { return el('td', { text: c }); })); }))]);
  }

  function unitChoice(api, part) {
    var c = api.choose('Depth unit', [['m', 'metres'], ['ft', 'feet']], part.unit, function (v) { part.unit = v; part.assumed = false; api.changed(); }, 'in ' + part.file);
    return part.assumed ? [c, api.el('p', { class: 'plotnote', text: 'Assumption: the file gives no unit, so the unit of the well is used. Change it if that is wrong.' })] : [c];
  }

  function draw(box, api) {
    var el = api.el, w = api.well(), add = function (x) { [].concat(x).forEach(function (n) { box.append(n); }); };
    w.ext = w.ext || {};
    var own = w.ext.survey || {}, s = own.survey, cs = own.checkshot;
    add(api.heading('Depth', 'Logs are recorded along the hole (measured depth, MD). In a tilted well the true vertical depth (TVD) is shallower and layers are thinner than they look.'));
    var input = el('input', { type: 'file', 'aria-label': 'Load a survey or checkshot file', onchange: function () { if (input.files.length) load(w, input.files[0], api); } });
    add(el('div', { class: 'row' }, [el('span', { class: 'b filebtn' }, ['Load a survey or checkshot file', input])]));
    add(el('p', { class: 'plotnote', text: 'Survey: MD with inclination and azimuth, or MD with TVD (.dev, CSV, Excel). Checkshot: MD and two-way time.' }));
    if (!s && !cs) { add(el('p', { class: 'lead', text: 'No file loaded. This page assumes nothing about the shape of the hole, so all thicknesses elsewhere are along the hole.' })); return; }

    if (s) {
      var at = pathOf(w), f = factor(s.unit, w.unit), rows = inUnit(s.rows, f), u = ' ' + w.unit;
      add(el('h4', { text: 'Survey' }));
      add(unitChoice(api, s));
      var both = s.rows[0].inc !== undefined && s.rows[0].tvd !== undefined;
      if (both) {
        add(api.choose('TVD comes from', [['angles', 'inclination and azimuth'], ['tvd', 'the TVD column']], s.useTvd ? 'tvd' : 'angles', function (v) { s.useTvd = v === 'tvd'; api.changed(); }));
        var mc = path(rows, false), worst = 0;
        rows.forEach(function (r) { worst = Math.max(worst, Math.abs(mc(r.md).tvd - r.tvd)); });
        add(el('p', { class: 'plotnote', text: worst < (w.unit === 'ft' ? 1.6 : .5) ? 'Check: the angles and the TVD column of the file agree within ' + api.dep(worst, 2) + u + '.' : 'The angles and the TVD column of the file differ by up to ' + api.dep(worst, 1) + u + '. Ask which one to trust before you use these depths.' }));
      }
      add(el('p', { class: 'plotnote', text: (at.angles ? 'Minimum curvature between stations. ' : 'Straight lines between stations. ') + 'Assumption: the hole is vertical above the first station (' + api.dep(rows[0].md, 1) + u + ' MD).' }));
      var deepest = w.depth[w.depth.length - 1];
      if (deepest > at.last) add(el('p', { class: 'plotnote no', text: 'The logs go to ' + api.dep(deepest, 0) + u + ' but the survey stops at ' + api.dep(at.last, 0) + u + '. Below that the last angle is carried on. Treat those depths as a guess.' }));

      var step = Math.max(1, Math.ceil(rows.length / 8)), shown = rows.filter(function (r, i) { return i % step === 0 || i === rows.length - 1; });
      add(table(api, ['MD (' + w.unit + ')', 'Inclination', 'Azimuth', 'TVD (' + w.unit + ')'], shown.map(function (r) {
        var p = at(r.md);
        return [api.dep(r.md, 0), api.n(at.angles ? r.inc : p.inc, 1), at.angles ? api.n(r.azi, 0) : 'none', api.dep(p.tvd, 1)];
      })));
      if (shown.length < rows.length) add(el('p', { class: 'plotnote', text: shown.length + ' of ' + rows.length + ' stations shown.' }));

      var end = Math.max(deepest, at.last), line = [];
      for (var i = 0; i <= 200; i++) { var md = end * i / 200, p = at(md); line.push({ x: at.angles ? Math.hypot(p.north, p.east) : md, y: p.tvd, logged: md >= w.depth[0] && md <= deepest }); }
      var xMax = Math.max.apply(null, line.map(function (q) { return q.x; }).concat(end / 20)), yMax = line[line.length - 1].y;
      add(api.plot(function () {
        return { x: { min: 0, max: xMax * 1.05, label: (at.angles ? 'Distance away from the wellhead (' : 'Measured depth (') + w.unit + ')' }, y: { min: yMax * 1.03, max: 0, label: 'TVD (' + w.unit + ')' }, over: function (g, X, Y) {
          function stroke(color, wide, keep) { g.strokeStyle = color; g.lineWidth = wide; g.beginPath(); var pen = false; line.forEach(function (q) { if (!keep(q)) { pen = false; return; } g[pen ? 'lineTo' : 'moveTo'](X(q.x), Y(q.y)); pen = true; }); g.stroke(); }
          if (!at.angles) { g.setLineDash([5, 4]); g.strokeStyle = '#8b95a6'; g.lineWidth = 1; g.beginPath(); g.moveTo(X(0), Y(0)); g.lineTo(X(end), Y(end)); g.stroke(); g.setLineDash([]); }
          stroke('#9a9488', 1.5, function () { return true; });
          stroke('#17202e', 3.5, function (q) { return q.logged; });
        } };
      }, (at.angles ? 'The hole seen from the side. ' : 'Dashed: a vertical well. ') + 'Thick part: logged. The two axes have different scales, so angles look exaggerated or flattened.'));

      add(el('h4', { text: 'Net pay, along the hole and vertical' }));
      var c = w.calc.PAY, v = vertical(at, w.depth, w.h);
      var list = [['Whole well', netPay(w.depth, w.h, v, c, -Infinity, Infinity)]].concat(w.zones.map(function (z) { return [z.name, netPay(w.depth, w.h, v, c, z.top, z.base)]; }));
      add(table(api, ['', 'Along hole (' + w.unit + ')', 'Vertical (' + w.unit + ')', 'Difference'], list.map(function (r) {
        var q = r[1];
        return [r[0], api.dep(q.md, 2), api.dep(q.tv, 2), q.md ? api.n(100 * (q.md - q.tv) / q.md, 1) + '%' : 'no pay'];
      })));
      var all = list[0][1], less = all.md ? 1 - all.tv / all.md : 0;
      add(el('p', { class: 'lead', text: !all.md ? 'No pay with the present cutoffs, so there is nothing to compare.' : less < .01 ? 'The difference is under 1%, smaller than the doubt in the cutoffs. Either number will do here.' : 'Use the vertical figure for volumes and maps. Using the along-hole figure would overstate net pay by ' + api.n(100 * (all.md / all.tv - 1), 0) + '%.' }));
      add(el('p', { class: 'plotnote', text: 'Vertical thickness is about the along-hole thickness times cos(inclination): 1% less at 8 degrees, 13% less at 30 degrees, 29% less at 45 degrees. It equals true vertical thickness only for flat beds. Dipping beds need a dip correction, which is not done here.' }));
      add(el('p', { class: 'plotnote', text: w.calc.TVDSS ? 'TVDSS is TVD minus the kelly bushing height, positive below sea level. It assumes the survey depths start at the kelly bushing.' : 'This well has no kelly bushing height, so depth below sea level (TVDSS) cannot be worked out.' }));
    }

    if (cs) {
      add(el('h4', { text: 'Checkshot' }));
      add(unitChoice(api, cs));
      var r = inUnit(cs.rows, factor(cs.unit, w.unit)), a = r[0], z = r[r.length - 1];
      add(el('p', { class: 'lead', text: 'Two-way time from ' + api.n(a.twt, 0) + ' to ' + api.n(z.twt, 0) + ' ms between ' + api.dep(a.md, 0) + ' and ' + api.dep(z.md, 0) + ' ' + w.unit + ' MD. Curve TWT is filled only inside this range. Between points it is a straight line.' }));
    }
    add(el('p', { class: 'plotnote', text: 'The new curves (' + [w.calc.TVD && 'TVD', w.calc.TVDSS && 'TVDSS', w.calc.TWT && 'TWT'].filter(Boolean).join(', ') + ') can be added to a track.' }));
    add(el('div', { class: 'row' }, [s && api.button('Remove survey', function () { delete own.survey; api.changed(); }), cs && api.button('Remove checkshot', function () { delete own.checkshot; api.changed(); })].filter(Boolean)));
  }

  window.OHPages = window.OHPages || {};
  window.OHPages.survey = {
    label: 'Depth',
    curves: { TVD: ['True vertical depth', ''], TVDSS: ['True vertical depth below sea level', ''], TWT: ['Two-way time', 'ms'] },
    compute: compute,
    draw: draw
  };
})();
