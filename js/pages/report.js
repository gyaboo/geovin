/* Report: the current interpretation as an A4 document to hand in, with the log at true paper scale. */
(function () {
  'use strict';
  var MARGIN = 12, PAGE_W = 210, PAGE_H = 297, BODY_W = PAGE_W - 2 * MARGIN;
  var DPI = 200, ZOOM = 2; // canvas pixels per inch, and canvas pixels per drawing unit (so 14 px text prints at about 10 pt)

  /* ---------- pure: paper and depth ---------- */
  function metres(unit) { return unit === 'ft' ? .3048 : 1; }
  function mmPerUnit(unit, scale) { return metres(unit) * 1000 / scale; }
  /* Cut top..base into pages. Neighbours share one number, so no depth is lost or printed twice. Breaks fall on round depths. */
  function pageSlices(top, base, unit, scale, bodyMm) {
    var k = mmPerUnit(unit, scale), max = bodyMm / k, out = [], a = top, b, st;
    if (!(base > top) || !(max > 0)) return out;
    st = [100, 50, 20, 10, 5, 2, 1, .5, .2, .1].filter(function (s) { return s <= max / 8; })[0] || 0;
    while (a < base) {
      if (base - a <= max + 1e-9) b = base;
      else { b = st ? Math.floor((a + max) / st + 1e-9) * st : a + max; b = +b.toFixed(4); if (!(b > a)) b = a + max; }
      out.push({ a: a, b: b, mm: (b - a) * k }); a = b;
    }
    return out;
  }
  /* The whole interval on one page: the next whole-number scale that fits. */
  function fitScale(top, base, unit, bodyMm) { return Math.max(1, Math.ceil(metres(unit) * 1000 * (base - top) / bodyMm - 1e-9)); }
  /* Height left for the log on a page: margins, title line, footer and the track headers come off first. */
  function headMm(tracks) { var n = 1; tracks.forEach(function (t) { if (t.curves) n = Math.max(n, t.curves.length); }); return 6 + 8 * n + 6; }
  function bodyMm(head) { return PAGE_H - 2 * MARGIN - 13 - head - 8 - 2; }
  function trackWidths(tracks, width) {
    var fixed = { depth: 46, zone: 26, pay: 28 }, gap = 2, used = gap * Math.max(0, tracks.length - 1), sum = 0, x = 0;
    tracks.forEach(function (t) { if (fixed[t.type]) used += fixed[t.type]; else sum += t.w || 1; });
    return tracks.map(function (t) { var w = fixed[t.type] || (width - used) * (t.w || 1) / sum, o = { t: t, x: x, w: w }; x += w + gap; return o; });
  }

  /* ---------- pure: settings and words ---------- */
  var SONIC = /wyllie|rhg/;
  /* The settings that really enter the numbers for one set of parameters. [key, label, value] */
  function settings(p, P) {
    var s = !!SONIC.test(p.porM), o = [['vshM', 'Shale volume method', P.VSH[p.vshM].label], ['grMin', 'GR of clean rock (gAPI)', p.grMin], ['grMax', 'GR of pure shale (gAPI)', p.grMax], ['rock', 'Rock (matrix)', p.rock], ['porM', 'Porosity method', P.POR[p.porM]]];
    if (s) {
      o.push(['dtMa', 'Matrix sonic (us/ft)', p.dtMa], ['dtSh', 'Shale sonic (us/ft)', p.dtSh]);
      if (p.porM === 'wyllie') o.push(['dtF', 'Fluid sonic (us/ft)', p.dtF]);
    } else {
      if (p.porM !== 'neutron') o.push(['rhoMa', 'Matrix density (g/cc)', p.rhoMa]);
      o.push(['rhoF', 'Fluid density (g/cc)', p.rhoF], ['rhoSh', 'Shale density (g/cc)', p.rhoSh]);
      if (p.porM !== 'density') o.push(['nSh', 'Shale neutron (v/v)', p.nSh], ['nMa', 'Neutron reading of solid rock (v/v)', p.nMa]);
      o.push(['rhoDry', 'Dry clay density (g/cc)', p.rhoDry]);
    }
    o.push(['swM', 'Water saturation method', P.SW[p.swM]], ['rw', 'Rw at depth (ohm.m)', p.rw], ['a', 'a (tortuosity factor)', p.a], ['m', 'm (cementation exponent)', p.m]);
    if (p.swM !== 'simandoux') o.push(['n', 'n (saturation exponent)', p.n]);
    if (p.swM !== 'archie') o.push(['rsh', 'Shale resistivity (ohm.m)', p.rsh]);
    o.push(['cV', 'Cutoff: Vsh at most', p.cV], ['cP', 'Cutoff: PHIE at least', p.cP], ['cS', 'Cutoff: Sw at most', p.cS]);
    o.push(['bad', 'Bad hole', p.bad ? 'left out of net and pay (caliper more than ' + p.badIn + ' in over bit size, or density correction more than 0.15 g/cc off its usual level)' : 'kept in net and pay']);
    return o;
  }
  /* Settings that differ in a zone from the whole well. zones: [{name, p: merged settings}] */
  function zoneDifferences(wellP, zones, P) {
    var base = {}, out = [];
    settings(wellP, P).forEach(function (r) { base[r[0]] = r[2]; });
    zones.forEach(function (z) { settings(z.p, P).forEach(function (r) { if (base[r[0]] !== r[2]) out.push({ zone: z.name, key: r[0], label: r[1], well: r[0] in base ? base[r[0]] : 'not used', value: r[2] }); }); });
    return out;
  }
  function same(a, b) { return Math.abs(a - b) <= 6e-4 * Math.abs(b); }
  /* Where the whole-well Rw came from, in words. nowRw: what the water zone gives with today's settings. */
  function rwSource(w, nowRw) {
    var t = rwText(w, nowRw), z = w.water;
    return w.rwFrom !== 'zone' && w.rwFrom !== 'guess' && z && same(w.p.rw, nowRw) ? t + ' It equals what the water zone ' + z.top + ' to ' + z.base + ' ' + w.unit + ' gives.' : t;
  }
  function rwText(w, nowRw) {
    var v = w.p.rw, z = w.water, u = ' ' + w.unit;
    if (w.rwFrom === 'guess') return 'Rw = ' + v + ' ohm.m is a first guess made by the program (the low end of apparent Rw in clean, porous rock, or 0.1 if there is too little of it). It is not a measurement.';
    if (w.rwFrom === 'typed') return 'Rw = ' + v + ' ohm.m was set by hand (typed, or the line dragged on the Pickett plot). This report cannot say what it is based on. Write the source in the remarks.';
    if (w.rwFrom === 'sample') return 'Rw = ' + v + ' ohm.m came from a water sample, corrected to the temperature at depth with the Arps relation. The sample values are not saved in the project. Write them in the remarks.';
    if (w.rwFrom === 'copied') return 'Rw = ' + v + ' ohm.m was copied from another well. It has not been checked against a water zone in this well.';
    if (w.rwFrom === 'zone' && z) {
      var s = 'A water zone was picked from ' + z.top + ' to ' + z.base + u + ' (' + z.n + ' samples), taking Sw = 1 there and the middle value of apparent Rw.';
      if (nowRw > 0 && same(v, nowRw)) return 'Rw = ' + v + ' ohm.m. ' + s;
      return 'Rw = ' + v + ' ohm.m is used for the whole well. ' + s + (nowRw > 0 ? ' With the settings used here that zone gives ' + +nowRw.toPrecision(4) + ' ohm.m, which is not the same: the settings changed after the pick, or the pick was applied to one zone only.' : ' That zone now has no usable samples.');
    }
    return 'Rw = ' + v + ' ohm.m. Its source was not recorded.';
  }
  /* Says which numbers are still the program's starting values. */
  function assumptions(w, start) {
    var p = w.p, o = [];
    if (w.rockFrom === 'pef') o.push('The rock type was guessed from the photoelectric curve.'); else if (w.rockFrom === 'default') o.push('The rock type (' + p.rock + ') is the program\'s default, an assumption.');
    if (start && p.grMin === start.grMin && p.grMax === start.grMax) o.push('The GR limits are the starting values (5th and 95th percentile of GR). They were not adjusted.');
    if (p.a === 1 && p.m === 2 && p.n === 2) o.push('a = 1, m = 2 and n = 2 are textbook values, not measured on this rock.');
    if (p.cV === .4 && p.cP === .08 && p.cS === .6) o.push('The three cutoffs are the program\'s defaults, not taken from a test or a field study.');
    return o;
  }
  function resultText(name, s, unit, a, b, f) {
    var span = ' between ' + f.dep(a) + ' and ' + f.dep(b) + ' ' + unit;
    if (!(s.pay > 0)) return 'Well ' + name + ' has no net pay' + span + ' with the cutoffs used here (net reservoir ' + f.dep(s.net) + ' ' + unit + ').';
    return 'Well ' + name + ' has ' + f.dep(s.pay) + ' ' + unit + ' of net pay' + span + ', with average effective porosity ' + f.pct(s.phi) + ' and water saturation ' + f.pct(s.sw) + ' in the pay.';
  }
  /* The sample for the worked example: the middle of the thickest pay interval. */
  function exampleIndex(list, depth, pay, a, b) {
    var best = null; list.forEach(function (r) { if (r.base > a && r.top < b && (!best || r.pay > best.pay)) best = r; });
    var mid = best ? (Math.max(a, best.top) + Math.min(b, best.base)) / 2 : (a + b) / 2, at = -1, d = Infinity, i;
    for (i = 0; i < depth.length; i++) if (depth[i] >= a && depth[i] <= b && (!best || pay[i] === 1) && Math.abs(depth[i] - mid) < d) { d = Math.abs(depth[i] - mid); at = i; }
    return at;
  }

  var calc = { mmPerUnit: mmPerUnit, pageSlices: pageSlices, fitScale: fitScale, headMm: headMm, bodyMm: bodyMm, trackWidths: trackWidths, settings: settings, zoneDifferences: zoneDifferences, rwSource: rwSource, assumptions: assumptions, resultText: resultText, exampleIndex: exampleIndex };
  if (typeof module !== 'undefined' && module.exports) { module.exports = calc; return; }

  /* ---------- what the student chose ---------- */
  var SECTIONS = [['zones', 'Table by zone'], ['list', 'Pay intervals'], ['method', 'How it was calculated'], ['core', 'Core comparison'], ['example', 'Worked example at one depth'], ['log', 'The log at paper scale']];
  function opts(w) { return Object.assign({ title: 'Petrophysical interpretation of well ' + w.name, author: '', course: '', remarks: '', span: 'all', from: null, to: null, scale: '500', skip: [], off: {} }, w.ext.report); }
  function keep(w, k, v) { if (!w.ext.report) w.ext.report = {}; w.ext.report[k] = v; }
  /* The depth interval: a..b is printed, rows are summed over a..end (a zone leaves its base to the next one). */
  function interval(w, o) {
    var lo = w.depth[0], hi = w.depth[w.depth.length - 1], a = lo, b = hi, end = hi, z;
    if (o.span === 'range') { a = o.from === null ? lo : Math.max(lo, o.from); b = end = o.to === null ? hi : Math.min(hi, o.to); }
    else if (o.span.indexOf('zone:') === 0 && (z = w.zones.filter(function (q) { return q.name === o.span.slice(5); })[0])) { a = Math.max(lo, z.top); b = Math.min(hi, z.base); end = z.base - 1e-6; }
    return { a: a, b: b, end: end, ok: b > a };
  }
  function trackKey(t) { return t.type + ':' + (t.curves || []).map(function (c) { return c.c; }).join(','); }
  /* The ticked tracks, without the zone track when there are no zones and without curves this well does not have. */
  function chosenTracks(api, o) {
    var w = api.well();
    return api.tracks().filter(function (t) { return o.skip.indexOf(trackKey(t)) < 0 && !(t.type === 'zone' && !w.zones.length); }).map(function (t) {
      if (!t.curves || !t.curves.length) return t;
      var has = t.curves.map(function (c) { return !!api.get(w, c.c); });
      return Object.assign({}, t, { curves: t.curves.map(function (c, i) { return c.fill === 'cross' && !has[i + 1] ? Object.assign({}, c, { fill: undefined }) : c; }).filter(function (c, i) { return has[i]; }) });
    }).filter(function (t) { return !t.curves || t.curves.length; });
  }
  function layout(w, o, tracks) {
    var r = interval(w, o), head = headMm(tracks), body = bodyMm(head), scale = o.scale === 'fit' ? fitScale(r.a, r.b, w.unit, body) : +o.scale;
    return { r: r, head: head, body: body, scale: scale, slices: r.ok ? pageSlices(r.a, r.b, w.unit, scale, body) : [] };
  }

  /* ---------- the document ---------- */
  var CSS = '@page{size:A4;margin:0}*{box-sizing:border-box}html,body{margin:0;padding:0;background:#fff;color:#111;-webkit-print-color-adjust:exact;print-color-adjust:exact}' +
    'body{font:9.5pt/1.4 "Segoe UI",Arial,Helvetica,sans-serif}' +
    '.page{width:210mm;height:296.6mm;padding:' + MARGIN + 'mm;display:flex;flex-direction:column;overflow:hidden;break-after:page;background:#fff;position:relative}.page:last-child{break-after:auto}' +
    '.in{flex:1;min-height:0;overflow:hidden}.foot{display:flex;justify-content:space-between;border-top:.3mm solid #111;padding-top:1.5mm;font-size:8pt;height:6.5mm;flex:none}' +
    'h1{font-size:17pt;line-height:1.2;margin:0 0 2mm}h2{font-size:12pt;margin:5mm 0 2mm;border-bottom:.3mm solid #111;padding-bottom:.8mm}h3{font-size:10pt;margin:3.5mm 0 1.5mm}p{margin:0 0 2mm}' +
    '.who{border-top:.7mm solid #111;border-bottom:.3mm solid #111;padding:1.5mm 0;margin-bottom:4mm}.who span{display:inline-block;margin-right:7mm}.who b{font-weight:600}' +
    '.result{font-size:12.5pt;line-height:1.4;margin:0 0 3mm}.warn{border:.8mm solid #111;padding:2.5mm 3mm;font-weight:600;font-size:10.5pt;margin:0 0 3mm}' +
    '.note{font-size:8.5pt;color:#444}.eq{font-family:Consolas,"Courier New",monospace;font-size:8.8pt;margin:0 0 .6mm 4mm;white-space:pre-wrap}' +
    'table{width:100%;border-collapse:collapse;margin:0 0 2mm;font-size:8.8pt}th,td{border-bottom:.2mm solid #bbb;padding:.7mm 1.5mm;text-align:right;vertical-align:top}th{border-bottom:.35mm solid #111;font-weight:600}th:first-child,td:first-child{text-align:left;padding-left:0}tr.total td{border-top:.35mm solid #111;font-weight:600}table.text th,table.text td{text-align:left}' +
    '.cap{display:flex;justify-content:space-between;align-items:flex-end;height:13mm;padding-bottom:1.5mm;flex:none}.cap b{font-size:11pt}.bar{font-size:7.5pt;text-align:center}.bar i{display:block;width:50mm;height:1.6mm;border:.3mm solid #111;border-top:0}' +
    '.page img{display:block;flex:none}' +
    '@media screen{body{background:#8b93a1;padding:4mm 0}.page{margin:0 auto 4mm;box-shadow:0 1px 6px rgba(0,0,0,.35)}}';

  function build(api, w, o, doc) {
    var P = api.P, D = api.D, c = w.calc, u = w.unit, tracks = chosenTracks(api, o), L = layout(w, o, tracks), r = L.r, on = function (k) { return !o.off[k]; };
    var all = P.summary(w.depth, w.h, c, r.a, r.end), today = new Date().toLocaleDateString('en-GB', { day: 'numeric', month: 'long', year: 'numeric' });
    function h(tag, attrs, kids) { var e = doc.createElement(tag); if (typeof attrs === 'string') e.textContent = attrs; else Object.keys(attrs || {}).forEach(function (k) { if (k === 'text') e.textContent = attrs[k]; else e.setAttribute(k, attrs[k]); }); [].concat(kids || []).forEach(function (q) { if (q !== null && q !== undefined && q !== false) e.append(q); }); return e; }
    function p(text, cls) { return h('p', { class: cls || '', text: text }); }
    function eq(text) { return p(text, 'eq'); }
    function f(v, d) { return isNaN(v) || v === null ? '–' : api.dep(v, d); }
    function f1(v) { return f(v, 1); }
    function x(v, d) { return isNaN(v) || v === null ? 'none' : v.toFixed(d); }
    function params(i) { return api.params(w, i); }
    var doc0 = doc.body;

    /* Pages of text: add blocks until one no longer fits, then start a new page. Tables break between rows. */
    var box = null, pages = [];
    function foot() { return h('div', { class: 'foot' }, [h('span', 'Well ' + w.name), h('span', today), h('span', 'Made with Openhole'), h('span')]); } // on the page from the start, so its height is counted
    function newPage() { box = h('div', { class: 'in' }); var pg = h('div', { class: 'page' }, [box, foot()]); doc0.append(pg); pages.push(pg); }
    function over() { return box.scrollHeight > box.clientHeight + 1; }
    function carry() { // start a new page, taking a heading that would be left alone at the bottom
      var moved = [], last; while ((last = box.lastElementChild) && /^H[23]$/.test(last.tagName)) { moved.unshift(last); last.remove(); }
      newPage(); moved.forEach(function (m) { box.append(m); });
    }
    function add(el) { if (!box) newPage(); box.append(el); if (over() && box.children.length > 1) { el.remove(); carry(); box.append(el); } }
    function table(head, rows, cls, total) {
      function shell() { return h('table', { class: cls || '' }, [h('thead', {}, h('tr', {}, head.map(function (t) { return h('th', String(t)); }))), h('tbody')]); }
      var t = shell(); add(t);
      rows.forEach(function (row, i) {
        var tr = h('tr', { class: total && i === rows.length - 1 ? 'total' : '' }, row.map(function (v) { return h('td', String(v)); })); t.tBodies[0].append(tr);
        if (over()) { tr.remove(); if (!t.tBodies[0].rows.length) t.remove(); carry(); t = shell(); box.append(t); t.tBodies[0].append(tr); }
      });
    }

    /* ----- page 1: who, what, result ----- */
    add(h('h1', o.title || 'Petrophysical interpretation of well ' + w.name));
    add(h('div', { class: 'who' }, [['Well', w.name], ['Author', o.author], ['Course or client', o.course], ['Date', today], ['Interval', f1(r.a) + ' to ' + f1(r.b) + ' ' + u]].filter(function (q) { return q[1]; }).map(function (q) { return h('span', {}, [h('b', q[0] + ': '), q[1]]); })));
    var miss = ['GR', 'RT'].filter(function (k) { return !w.roles[k]; }); if (!w.roles.RHOB && !w.roles.NPHI && !w.roles.DT) miss.push('density, neutron or sonic');
    var guess = w.rwFrom === 'guess';
    if (miss.length) add(p('Net pay could not be worked out: this well has no ' + miss.join(', ') + ' curve.', 'warn'));
    else add(p(resultText(w.name, all, u, r.a, r.b, { dep: f1, pct: api.pct }) + (guess ? ' This rests on a guessed Rw.' : ''), 'result'));
    if (guess) add(p('Rw is still a guess (' + w.p.rw + ' ohm.m). Water saturation, net pay and hydrocarbon thickness in this report are not reliable until Rw comes from a water zone or a water sample.', 'warn'));

    var COLS = ['Gross', 'Net', 'N/G', 'Pay', 'PHIE', 'Sw', 'Vsh', 'HC thick.'];
    function cells(s) { return [f1(s.gross), f1(s.net), x(s.ng, 2), f1(s.pay), x(s.phi, 3), x(s.sw, 3), x(s.vsh, 3), f(s.hpt, 2)]; }
    var zones = w.zones.map(function (z, i) { return { z: z, i: i, a: Math.max(r.a, z.top), b: Math.min(r.end, z.base - 1e-6) }; }).filter(function (q) { return q.b > q.a; });
    if (on('zones')) {
      add(h('h2', 'Results by zone'));
      table(['Zone (' + u + ')'].concat(COLS), zones.map(function (q) { return [q.z.name + ', ' + f1(q.a) + ' to ' + f1(Math.min(r.b, q.z.base))].concat(cells(P.summary(w.depth, w.h, c, q.a, q.b))); }).concat([['Whole interval'].concat(cells(all))]), '', true);
      add(p((zones.length ? '' : 'No zones are defined in this interval. ') + 'Thicknesses are in ' + u + ' of measured depth. N/G is net divided by gross. PHIE, Sw and Vsh are averages over pay only (Sw weighted by porosity). HC thick. is the sum of thickness × PHIE × (1 − Sw) over pay.', 'note'));
    }
    var list = w.list.filter(function (q) { return q.base > r.a && q.top < r.b; });
    if (on('list')) {
      add(h('h2', 'Pay intervals'));
      if (list.length) table(['From to (' + u + ')', 'Pay', 'PHIE', 'Sw', 'Vsh', 'HC thick.', 'Zone'], list.map(function (q) {
        var a = Math.max(r.a, q.top), b = Math.min(r.b, q.base), s = P.summary(w.depth, w.h, c, a, b), z = w.zones.filter(function (z) { return (a + b) / 2 >= z.top && (a + b) / 2 < z.base; })[0];
        return [f1(a) + ' to ' + f1(b), f1(s.pay), x(s.phi, 3), x(s.sw, 3), x(s.vsh, 3), f(s.hpt, 2), z ? z.name : ''];
      }));
      else add(p('No pay interval is listed.'));
      add(p((w.gap > 0 ? 'Intervals closer than ' + w.gap + ' ' + u + ' are joined. ' : '') + 'Intervals with less than ' + w.minH + ' ' + u + ' of pay are not listed. The totals above count every pay sample, so the list can add up to less.', 'note'));
    }
    if (o.remarks.trim()) { add(h('h2', 'Remarks')); o.remarks.split(/\n/).forEach(function (line) { (line.match(/[\s\S]{1,600}(\s|$)|[\s\S]{1,600}/g) || []).forEach(function (part) { add(p(part)); }); }); }

    /* ----- how it was calculated ----- */
    if (on('method')) {
      newPage();
      add(h('h2', 'How it was calculated'));
      var used = Object.keys(w.roles).filter(function (k) { return w.roles[k] && /^(GR|RT|RHOB|NPHI|DT|CALI|BS|DRHO)$/.test(k); });
      add(p('Curves used from the file: ' + used.map(function (k) { return k + ' = ' + w.roles[k]; }).join(', ') + '.'));
      w.made.forEach(function (m) { if (used.some(function (k) { return w.roles[k] === m.name; })) add(p('Calculated curve ' + m.name + ' = ' + m.formula)); });
      add(h('h3', 'Water resistivity'));
      add(p(rwSource(w, w.water ? +P.snapRw(w.depth, c, w.water.top, w.water.base).rw : NaN), guess ? 'warn' : ''));
      add(h('h3', 'Settings, whole well'));
      table(['Setting', 'Value'], settings(w.p, P).map(function (q) { return [q[1], q[2]]; }), 'text');
      var diff = zoneDifferences(w.p, w.zones.map(function (z, i) { return { name: z.name, p: params(i) }; }), P);
      add(h('h3', 'Zones with their own settings'));
      if (diff.length) table(['Zone', 'Setting', 'Whole well', 'In this zone'], diff.map(function (d) { return [d.zone, d.label, d.well, d.value]; }), 'text');
      else add(p('None. Every depth uses the settings above.'));
      if (diff.some(function (d) { return d.key === 'rw'; })) add(p('The source of an Rw set for one zone is not recorded. Explain it in the remarks.', 'note'));
      var notes = assumptions(w, P.defaults(api.logs(w)));
      if (notes.length) { add(h('h3', 'Assumptions not yet checked')); notes.forEach(function (t) { add(p(t)); }); }

      add(h('h3', 'Equations'));
      var sets = [w.p].concat(zones.map(function (q) { return params(q.i); }));
      function uniq(k) { return sets.map(function (s) { return s[k]; }).filter(function (v, i, a) { return a.indexOf(v) === i; }); }
      add(eq('GR index   I = (GR − clean) / (shale − clean), limited to 0 to 1'));
      uniq('vshM').forEach(function (m) { add(eq('Shale      ' + P.VSH[m].text + '   (' + P.VSH[m].label + ')')); });
      var por = uniq('porM');
      if (por.some(function (m) { return !SONIC.test(m); })) add(eq('Density    PHID = (rho_ma − RHOB) / (rho_ma − rho_fl)\nNeutron    PHIN = NPHI − neutron reading of solid rock'));
      por.forEach(function (m) {
        add(eq({
          nd: 'PHIE = mean of (PHID − Vsh × PHID_sh) and (PHIN − Vsh × PHIN_sh)',
          gas: 'PHIE = √((D² + N²) / 2), D = PHID − Vsh × PHID_sh, N = PHIN − Vsh × PHIN_sh, negatives taken as 0',
          density: 'PHIE = PHID − Vsh × PHID_sh', neutron: 'PHIE = PHIN − Vsh × PHIN_sh',
          wyllie: 'PHIS = (DT − DT_ma) / (DT_fl − DT_ma)\nPHIE = PHIS − Vsh × PHIS_sh', rhg: 'PHIS = 0.67 (DT − DT_ma) / DT\nPHIE = PHIS − Vsh × PHIS_sh'
        }[m]));
      });
      if (por.some(function (m) { return !SONIC.test(m); })) add(eq('PHID_sh = (rho_ma − rho_sh) / (rho_ma − rho_fl)\nPHIT = PHIE + Vsh × (rho_dry − rho_sh) / (rho_dry − rho_fl)'));
      else add(eq('PHIT = PHIE (no shale porosity is added with sonic)'));
      uniq('swM').forEach(function (m) {
        add(eq({ archie: 'Archie     Sw = (a × Rw / (PHIE^m × Rt))^(1/n)', simandoux: 'Simandoux  Sw = a Rw / (2 PHIE^m) × (√((Vsh/Rsh)² + 4 PHIE^m / (a Rw Rt)) − Vsh/Rsh)', indonesia: 'Indonesia  1/√Rt = (Vsh^(1 − Vsh/2) / √Rsh + √(PHIE^m / (a Rw))) × Sw^(n/2)' }[m]));
      });
      add(eq('PHIE and Sw are limited to 0 to 1. Sw = 1 where PHIE = 0.'));
      add(eq('Net: Vsh ≤ cutoff and PHIE ≥ cutoff.   Pay: net and Sw ≤ cutoff.'));
      add(eq('Each sample stands for half the distance to each neighbour.'));
      if (w.rwFrom === 'sample') add(eq('Arps       Rw(T2) = Rw(T1) × (T1 + 6.77) / (T2 + 6.77), T in °F'));
      if (tracks.some(function (t) { return (t.curves || []).some(function (q) { return q.c === '=PERM'; }); })) uniq('kM').forEach(function (m) {
        var e = P.PERM[m]; add(eq(m === 'core' ? 'Perm       log10 k = ' + x(w.p.coreA, 3) + ' × PHIE + (' + x(w.p.coreB, 3) + '), fitted to core' : 'Perm       k = ' + e.a + ' × PHIE^' + e.b + ' / Sw^' + e.c + '   (' + e.label + ', k in mD, takes Sw as irreducible)'));
      });
      add(h('h3', 'When not to trust it'));
      add(p('No environmental, invasion or gas correction beyond the simple gas average. The neutron log is taken to be in limestone units. Depths and thicknesses are as logged, not corrected for a deviated well. Check important results in other software.'));
    }

    /* ----- core ----- */
    if (on('core') && w.core) {
      var plugs = w.core.filter(function (q) { return q.d >= r.a && q.d <= r.b; }), s = P.compare(plugs.map(function (q) { return q.por; }), plugs.map(function (q) { return P.sampleAt(w.depth, c.PHIT, q.d); }));
      add(h('h2', 'Core comparison'));
      if (s) { table(['Core plugs compared', 'R²', 'Bias (logs − core)', 'RMS difference'], [[s.n, s.r2.toFixed(2), (100 * s.bias).toFixed(2) + ' p.u.', (100 * s.rmse).toFixed(2) + ' p.u.']]); add(p('Total porosity from logs at each plug depth against plug porosity. 1 p.u. is 0.01 v/v. On average the logs read ' + (s.bias < 0 ? 'lower' : 'higher') + ' than the core. Core plugs are also circles on the porosity, permeability and saturation tracks.', 'note')); }
      else add(p('Fewer than 3 core plugs fall in this interval, so no comparison is made.'));
    }

    /* ----- one depth by hand ----- */
    var at = exampleIndex(list, w.depth, c.PAY, r.a, r.end);
    if (on('example') && at >= 0 && !miss.length) {
      var q = params(w.pick[at] - 1), zn = w.pick[at] > 0 ? w.zones[w.pick[at] - 1].name : '', raw = function (k) { var d = api.get(w, '@' + k); return d ? d[at] : NaN; }, V = c.VSH[at], E = c.PHIE[at], Rt = raw('RT'), ig = (raw('GR') - q.grMin) / (q.grMax - q.grMin);
      var head = h('h2', 'Worked example at ' + f(w.depth[at], 2) + ' ' + u); add(head);
      add(p((list.length ? 'The middle of the thickest pay interval' : 'There is no pay, so this is a depth near the middle of the interval') + (zn ? ', in zone ' + zn + '. ' : '. ') + 'Settings of this depth are used. Numbers are rounded here, so redoing it by hand can differ in the last digit.'));
      table(['Reading'].concat(used.filter(function (k) { return /^(GR|RT|RHOB|NPHI|DT)$/.test(k); }).map(function (k) { var un = api.unitOf(w, '@' + k); return k + (un ? ' (' + un + ')' : ''); })), [['From the file'].concat(used.filter(function (k) { return /^(GR|RT|RHOB|NPHI|DT)$/.test(k); }).map(function (k) { return x(raw(k), 3); }))]);
      add(h('h3', '1. Shale volume'));
      add(eq('I = (' + x(raw('GR'), 2) + ' − ' + q.grMin + ') / (' + q.grMax + ' − ' + q.grMin + ') = ' + x(ig, 3) + (ig < 0 || ig > 1 ? ', limited to ' + (ig < 0 ? 0 : 1) : '')));
      add(eq('Vsh (' + P.VSH[q.vshM].label + ') = ' + x(V, 3)));
      add(h('h3', '2. Porosity'));
      if (SONIC.test(q.porM)) { var ps = P.sonicPor(raw('DT'), q, q.porM), pss = P.sonicPor(q.dtSh, q, q.porM); add(eq('PHIS = ' + (q.porM === 'rhg' ? '0.67 × (' + x(raw('DT'), 2) + ' − ' + q.dtMa + ') / ' + x(raw('DT'), 2) : '(' + x(raw('DT'), 2) + ' − ' + q.dtMa + ') / (' + q.dtF + ' − ' + q.dtMa + ')') + ' = ' + x(ps, 3))); add(eq('PHIE = ' + x(ps, 3) + ' − ' + x(V, 3) + ' × ' + x(pss, 3) + ' = ' + x(E, 3))); }
      else {
        var ds = (q.rhoMa - q.rhoSh) / (q.rhoMa - q.rhoF), dd = c.PHID[at] - V * ds, nn = c.PHIN[at] - V * q.nSh;
        if (q.porM !== 'neutron') { add(eq('PHID = (' + q.rhoMa + ' − ' + x(raw('RHOB'), 3) + ') / (' + q.rhoMa + ' − ' + q.rhoF + ') = ' + x(c.PHID[at], 3))); add(eq('D = ' + x(c.PHID[at], 3) + ' − ' + x(V, 3) + ' × ' + x(ds, 3) + ' = ' + x(dd, 3))); }
        if (q.porM !== 'density') { add(eq('PHIN = ' + x(raw('NPHI'), 3) + ' − (' + q.nMa + ') = ' + x(c.PHIN[at], 3))); add(eq('N = ' + x(c.PHIN[at], 3) + ' − ' + x(V, 3) + ' × ' + q.nSh + ' = ' + x(nn, 3))); }
        add(eq('PHIE = ' + ({ nd: '(' + x(dd, 3) + ' + ' + x(nn, 3) + ') / 2', gas: '√((' + x(Math.max(dd, 0), 3) + '² + ' + x(Math.max(nn, 0), 3) + '²) / 2)', density: 'D', neutron: 'N' }[q.porM]) + ' = ' + x(E, 3)));
        add(eq('PHIT = ' + x(E, 3) + ' + ' + x(V, 3) + ' × ' + x(P.shalePorosity(q), 4) + ' = ' + x(c.PHIT[at], 3)));
      }
      add(h('h3', '3. Water saturation'));
      if (q.swM === 'archie') add(eq('Sw = (' + q.a + ' × ' + q.rw + ' / (' + x(E, 3) + '^' + q.m + ' × ' + x(Rt, 3) + '))^(1/' + q.n + ') = ' + x(c.SW[at], 3)));
      else add(eq(P.SW[q.swM] + ' with PHIE = ' + x(E, 3) + ', Rt = ' + x(Rt, 3) + ', Vsh = ' + x(V, 3) + ', Rsh = ' + q.rsh + ', Rw = ' + q.rw + ', a = ' + q.a + ', m = ' + q.m + (q.swM === 'indonesia' ? ', n = ' + q.n : '') + ' gives Sw = ' + x(c.SW[at], 3)));
      add(h('h3', '4. Cutoffs'));
      var test = function (ok, t) { return eq((ok ? 'pass  ' : 'fail  ') + t); };
      add(test(V <= q.cV, 'Vsh ' + x(V, 3) + ' ≤ ' + q.cV)); add(test(E >= q.cP, 'PHIE ' + x(E, 3) + ' ≥ ' + q.cP)); add(test(c.SW[at] <= q.cS, 'Sw ' + x(c.SW[at], 3) + ' ≤ ' + q.cS));
      if (q.bad && c.BAD[at]) add(test(false, 'bad hole'));
      add(p(c.PAY[at] === 1 ? 'This depth is pay. It stands for ' + x(w.h[at], 2) + ' ' + u + ', so it adds that much to net pay and ' + x(w.h[at], 2) + ' × ' + x(E, 3) + ' × (1 − ' + x(c.SW[at], 3) + ') = ' + x(w.h[at] * E * (1 - c.SW[at]), 3) + ' ' + u + ' to hydrocarbon thickness.' : c.RES[at] === 1 ? 'Reservoir rock, but too wet to be pay.' : 'Not reservoir rock with these cutoffs.'));
    }

    /* ----- the log ----- */
    if (on('log') && tracks.length) L.slices.forEach(function (s, k) {
      var pg = h('div', { class: 'page' }), label = '1:' + L.scale + (o.scale === 'fit' ? ' (fitted to one page)' : '');
      pg.append(h('div', { class: 'cap' }, [h('div', {}, [h('b', 'Well ' + w.name + '   Log ' + label), h('div', f(s.a, 1) + ' to ' + f(s.b, 1) + ' ' + u + ', measured depth. Log sheet ' + (k + 1) + ' of ' + L.slices.length + '.')]),
        h('div', { class: 'bar' }, ['This bar is 50 mm = ' + api.dep(50 * L.scale / 1000 / metres(u), 1) + ' ' + u + ' of hole', h('i')])]));
      pg.append(headImage(api, w, tracks, L.head, h), bodyImage(api, w, tracks, L, s, on('example') && at >= 0 && !miss.length ? at : -1, h));
      var ft = foot(); ft.style.marginTop = 'auto'; pg.append(ft); doc0.append(pg); pages.push(pg);
    });

    pages.forEach(function (pg, i) { pg.lastElementChild.lastElementChild.textContent = 'Page ' + (i + 1) + ' of ' + pages.length; });
    return { pages: pages.length, logPages: on('log') && tracks.length ? L.slices.length : 0, scale: L.scale };
  }

  /* A canvas of wmm by hmm millimetres, drawn in units of 1/100 inch. */
  function sheet(wmm, hmm) {
    var k = DPI / 25.4, cv = document.createElement('canvas'); cv.width = Math.round(wmm * k); cv.height = Math.ceil(hmm * k - 1e-6);
    var g = cv.getContext('2d'); g.fillStyle = '#fff'; g.fillRect(0, 0, cv.width, cv.height); g.scale(ZOOM, ZOOM);
    return { cv: cv, g: g, w: cv.width / ZOOM, h: hmm * k / ZOOM, unit: k / ZOOM, mmW: cv.width / k, mmH: cv.height / k };
  }
  function image(s, h, alt) { var e = h('img', { src: s.cv.toDataURL('image/png'), alt: alt }); e.style.width = s.mmW + 'mm'; e.style.height = s.mmH + 'mm'; return e; }

  function headImage(api, w, tracks, mm, h) {
    var D = api.D, s = sheet(BODY_W, mm), g = s.g, H = s.h;
    function text(t, x, y, width, size, color, align, bold) {
      g.font = (bold ? '600 ' : '') + size + 'px ' + D.FONT; var m = g.measureText(t).width; if (m > width) g.font = (bold ? '600 ' : '') + Math.max(7, size * width / m) + 'px ' + D.FONT;
      g.fillStyle = color || '#111'; g.textAlign = align || 'center'; g.textBaseline = 'middle'; g.fillText(t, x, y, width);
    }
    function swatch(x, y, color, name, width) { g.fillStyle = color; g.fillRect(x, y - 4, 8, 8); g.strokeStyle = '#111'; g.lineWidth = .5; g.strokeRect(x, y - 4, 8, 8); text(name, x + 11, y, width - 11, 10, '#111', 'left'); }
    trackWidths(tracks, s.w).forEach(function (o) {
      var t = o.t, x = o.x, W = o.w, mid = x + W / 2, row = 31;
      g.strokeStyle = '#111'; g.lineWidth = 1; g.strokeRect(x + .5, .5, W - 1, H - 1);
      if (t.type === 'depth' || t.type === 'zone' || t.type === 'pay') { text({ depth: 'Depth', zone: 'Zone', pay: 'Pay' }[t.type], mid, H / 2 - 7, W - 4, 13, null, null, true); if (t.type === 'depth') text(w.unit, mid, H / 2 + 9, W - 4, 12); if (t.type === 'pay') { swatch(x + 3, H - 25, D.PAYC.pay, 'pay', W - 4); swatch(x + 3, H - 11, D.PAYC.res, 'net', W - 4); } return; }
      if (t.type === 'volume') { text('Volumes', mid, 10, W - 6, 12, null, null, true); text('0', x + 4, 24, 20, 11, null, 'left'); text('1', x + W - 4, 24, 20, 11, null, 'right'); [['shale', D.VOL.shale], ['rock', D.VOL.rock], ['oil/gas', D.VOL.hc], ['water', D.VOL.water]].forEach(function (q, i) { swatch(x + 4 + (i % 2) * W / 2, 38 + Math.floor(i / 2) * 13, q[1], q[0], W / 2 - 5); }); return; }
      if (!t.curves || !t.curves.length) { text(t.title || t.type, mid, H / 2, W - 6, 12, null, null, true); return; }
      row = 8 * s.unit;
      t.curves.forEach(function (c, i) {
        var y = 10 + i * row, there = api.get(w, c.c), unit = there ? api.unitOf(w, c.c) : '';
        text(api.label(w, c.c) + (unit ? ' (' + unit + ')' : '') + (there ? '' : ' not in well'), mid, y, W - 6, 12, there ? c.color : '#777', null, true);
        g.strokeStyle = c.color; g.lineWidth = c.lw || 1.5; g.setLineDash(c.dash ? [5, 3] : []); g.beginPath(); g.moveTo(x + 4, y + 9); g.lineTo(x + W - 4, y + 9); g.stroke(); g.setLineDash([]);
        text(D.fmt(c.min), x + 4, y + 18, W / 2 - 6, 11, null, 'left'); text(D.fmt(c.max), x + W - 4, y + 18, W / 2 - 6, 11, null, 'right');
      });
      var fy = H - 10;
      if (t.curves.some(function (c, i) { return c.fill === 'cross' && t.curves[i + 1]; })) { swatch(x + 4, fy, D.SAND, 'sand or gas', W * .58); swatch(x + 4 + W * .6, fy, D.SHALE, 'shale', W * .4 - 6); }
      else if (t.curves.some(function (c) { return c.fill === 'ramp'; })) { text('clean', x + 4, fy, W / 3, 10, null, 'left'); for (var j = 0; j < W / 3; j++) { g.fillStyle = D.ramp(j / (W / 3)); g.fillRect(x + W / 3 + j, fy - 4, 1.2, 8); } text('shaly', x + W - 4, fy, W / 3 - 6, 10, null, 'right'); }
    });
    return image(s, h, 'Track headers');
  }

  function bodyImage(api, w, tracks, L, slice, mark, h) {
    var D = api.D, s = sheet(BODY_W, slice.mm), g = s.g, ppu = mmPerUnit(w.unit, L.scale) * s.unit;
    var v = api.viewport(w, slice.a, ppu, (slice.b - slice.a) * ppu); v.scope = -1;
    var list = trackWidths(tracks, s.w);
    D.tracks(g, v, list.map(function (o) { return { t: o.t.curves || /^(depth|zone|pay|volume|facies)$/.test(o.t.type) ? o.t : Object.assign({ curves: [] }, o.t), x: o.x, w: o.w }; }));
    g.strokeStyle = '#111'; g.lineWidth = 1; list.forEach(function (o) { g.strokeRect(o.x + .5, .5, o.w - 1, v.h - 1); });
    if (mark >= 0) { var y = (w.depth[mark] - slice.a) * ppu; if (y >= 0 && y < v.h) { g.lineWidth = 1.2; g.beginPath(); g.moveTo(0, y); g.lineTo(s.w, y); g.stroke(); g.fillStyle = '#111'; g.beginPath(); g.moveTo(0, y - 5); g.lineTo(7, y); g.lineTo(0, y + 5); g.fill(); } }
    return image(s, h, 'Log from ' + slice.a + ' to ' + slice.b + ' ' + w.unit);
  }

  /* ---------- the frame that holds the document ---------- */
  var holder = null;
  function close() { if (holder) holder.remove(); holder = null; }
  function open(api, preview) {
    var w = api.well(), o = opts(w); close();
    var frame = api.el('iframe', { id: 'ohreport', title: 'Report', style: 'flex:1;border:0;width:100%' });
    var bar = api.el('div', { style: 'display:flex;gap:8px;justify-content:center;align-items:center;padding:8px;background:#fff' });
    holder = api.el('div', { style: preview ? 'position:fixed;inset:0;z-index:100;display:flex;flex-direction:column;background:#8b93a1' : 'position:fixed;left:-10000px;top:0;width:210mm;height:297mm;display:flex;flex-direction:column' }, preview ? [bar, frame] : [frame]);
    document.body.append(holder);
    var win = frame.contentWindow, doc = frame.contentDocument;
    doc.open(); doc.write('<!doctype html><html lang="en"><head><meta charset="utf-8"><title></title><style>' + CSS + '</style></head><body></body></html>'); doc.close();
    doc.title = o.title;
    var made = build(api, w, o, doc);
    function print() {
      var was = document.title; document.title = o.title; // the browser offers this as the file name
      Promise.all([].map.call(doc.images, function (i) { return i.decode().catch(function () { }); })).then(function () { win.focus(); win.print(); document.title = was; });
    }
    if (preview) {
      var shut = api.button('Close preview', close), go = api.button('Print or save as PDF', print, 'b main');
      bar.append(go, shut, api.el('span', { text: made.pages + ' pages' })); go.focus();
      var esc = function (e) { if (e.key === 'Escape') { close(); document.removeEventListener('keydown', esc); } }; document.addEventListener('keydown', esc); doc.addEventListener('keydown', esc);
    } else print();
  }

  /* ---------- the page in the panel ---------- */
  function draw(box, api) {
    var w = api.well(), o = opts(w), el = api.el;
    api.heading('Report', 'An A4 document of this interpretation, to hand in and to defend.').forEach(function (x) { if (x) box.append(x); });
    function text(label, k, tag, hint) {
      var i = el(tag || 'input', tag ? { rows: 4, placeholder: hint || '' } : { type: 'text', placeholder: hint || '' }); i.value = o[k];
      i.addEventListener('input', function () { keep(w, k, i.value); o[k] = i.value; }); i.addEventListener('change', api.commit);
      if (tag) { i.setAttribute('aria-label', label); i.style.width = '100%'; return el('div', {}, [el('h4', { text: label }), i]); }
      return api.field(label, '', i);
    }
    function set(k, v) { keep(w, k, v); api.commit(); api.redraw(); }
    function check(label, on, fn) { var i = el('input', { type: 'checkbox', checked: on }); i.addEventListener('change', function () { fn(i.checked); }); return el('label', { class: 'check' }, [i, label]); }
    box.append(text('Title', 'title'), text('Author', 'author', null, 'Your name'), text('Course or client', 'course'), text('Remarks', 'remarks', 'textarea', 'What you conclude, and the source of anything typed by hand, such as Rw.'));
    var spans = [['all', 'Whole well']].concat(w.zones.map(function (z) { return ['zone:' + z.name, z.name]; }), [['range', 'Depths I type']]);
    box.append(api.choose('Depth interval', spans, o.span, function (v) { set('span', v); }));
    if (o.span === 'range') ['from', 'to'].forEach(function (k) {
      var i = api.numIn(o[k] === null ? w.depth[k === 'from' ? 0 : w.depth.length - 1] : o[k], 10, function (v) { keep(w, k, v); o[k] = v; }, function () { api.commit(); api.redraw(); });
      box.append(api.field(k === 'from' ? 'From' : 'To', w.unit, i));
    });
    box.append(api.choose('Log scale', [['200', '1:200'], ['500', '1:500'], ['1000', '1:1000'], ['fit', 'Fit one page']], o.scale, function (v) { set('scale', v); }));
    box.append(el('h4', { text: 'Tracks on the log' }));
    api.tracks().forEach(function (t) {
      var key = trackKey(t), name = { depth: 'Depth', zone: 'Zone', pay: 'Pay', volume: 'Rock and fluid volumes' }[t.type] || (t.curves && t.curves.length ? t.curves.map(function (c) { return api.label(w, c.c); }).join(', ') : t.title || t.type);
      box.append(check(name, o.skip.indexOf(key) < 0, function (on) { set('skip', on ? o.skip.filter(function (k) { return k !== key; }) : o.skip.concat(key)); }));
    });
    box.append(el('h4', { text: 'Sections' }));
    SECTIONS.forEach(function (s) {
      if (s[0] === 'core' && !w.core) return;
      box.append(check(s[1], !o.off[s[0]], function (on) { var off = Object.assign({}, o.off); if (on) delete off[s[0]]; else off[s[0]] = 1; set('off', off); }));
    });
    var tracks = chosenTracks(api, o), L = layout(w, o, tracks);
    if (!L.r.ok) { box.append(el('p', { class: 'err', text: 'The "To" depth must be below the "From" depth, inside the well.' })); return; }
    if (!o.off.log && tracks.length) {
      var wide = tracks.filter(function (t) { return !/^(depth|zone|pay)$/.test(t.type); }).length;
      box.append(el('p', { class: 'plotnote', text: 'The log takes ' + L.slices.length + (L.slices.length === 1 ? ' page' : ' pages') + ' at 1:' + L.scale + '.' + (wide > 6 ? ' With ' + wide + ' curve tracks each one is narrow. Leave some out if it is hard to read.' : '') }));
    }
    if (w.rwFrom === 'guess') box.append(el('p', { class: 'warn', text: 'Rw is still a guess. The report will say so on page 1.' }));
    box.append(el('div', { class: 'row' }, [api.button('Print or save as PDF', function () { open(api, false); }, 'b main'), api.button('Preview', function () { open(api, true); })]));
    box.append(el('p', { class: 'plotnote', text: 'In the print window choose A4 and scale 100% (Default), or the log scale will be wrong. To check, the bar on each log page is 50 mm long.' }));
  }

  window.OHPages = window.OHPages || {};
  window.OHPages.report = { label: 'Report', draw: draw };
})();
