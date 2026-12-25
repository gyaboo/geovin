/* Rock classes at every depth: from cutoff rules, from k-means on logs, or from a class curve in the file. */
(function () {
  'use strict';

  /* ---------- pure functions ---------- */
  var RULES = [
    { id: 1, name: 'Shale', color: '#9a9488' },
    { id: 2, name: 'Shaly sand', color: '#cf8a45' },
    { id: 3, name: 'Tight', color: '#6f5a99' },
    { id: 4, name: 'Reservoir, not pay', color: '#ffe873' },
    { id: 5, name: 'Pay', color: '#1c9a1c' }
  ];
  // Electrofacies and file classes: no pay green, no water blue, no selection pink
  var COLORS = ['#ffe873', '#e8912d', '#a8432f', '#6f5a99', '#0f8b8d', '#4a3426', '#b9c4cc', '#22304a'];

  /* Tested in this order: pay, shale, tight, shaly sand, and what is left is reservoir. */
  function rules(c, lim) {
    var n = c.VSH.length, out = new Float64Array(n).fill(NaN), i, v, p;
    for (i = 0; i < n; i++) {
      v = c.VSH[i]; p = c.PHIE[i];
      if (c.PAY && c.PAY[i] === 1) out[i] = 5;
      else if (v > lim.shale) out[i] = 1;
      else if (isNaN(v) || isNaN(p)) continue;
      else if (p < lim.tight) out[i] = 3;
      else if (v > lim.shaly) out[i] = 2;
      else out[i] = 4;
    }
    return out;
  }

  /* Standardise each curve to mean 0 and SD 1 over the samples where all curves have a value. */
  function standardise(curves, logs) {
    var n = curves[0].length, d = curves.length, idx = [], i, j, x, row;
    for (i = 0; i < n; i++) {
      for (j = 0; j < d; j++) { x = curves[j][i]; if (!isFinite(x) || (logs[j] && x <= 0)) break; }
      if (j === d) idx.push(i);
    }
    var m = idx.length, z = new Float64Array(m * d);
    for (j = 0; j < d; j++) {
      var sum = 0, ss = 0;
      for (i = 0; i < m; i++) { x = curves[j][idx[i]]; z[i * d + j] = x = logs[j] ? Math.log10(x) : x; sum += x; }
      var mean = sum / m;
      for (i = 0; i < m; i++) { x = z[i * d + j] - mean; ss += x * x; }
      var sd = Math.sqrt(ss / Math.max(1, m - 1)) || 1;
      for (i = 0; i < m; i++) z[i * d + j] = (z[i * d + j] - mean) / sd;
    }
    return { idx: idx, z: z, d: d };
  }

  function nearest(z, at, c, k, d) {
    var best = 0, bd = Infinity, g, j, s, t;
    for (g = 0; g < k; g++) { s = 0; for (j = 0; j < d; j++) { t = z[at + j] - c[g * d + j]; s += t * t; } if (s < bd) { bd = s; best = g; } }
    return { g: best, d: bd };
  }
  /* Lloyd's method from a fixed start: sort by a score, cut into k equal parts, take their means. */
  function lloyd(z, m, d, k, score) {
    var order = [], i, j, g, c = new Float64Array(k * d), lab = new Int16Array(m).fill(-1), dist = new Float64Array(m), count = new Array(k), it, sse = 0;
    for (i = 0; i < m; i++) order.push(i);
    order.sort(function (a, b) { return score[a] - score[b] || a - b; });
    for (g = 0; g < k; g++) { var a = Math.floor(g * m / k), b = Math.floor((g + 1) * m / k); for (i = a; i < b; i++) for (j = 0; j < d; j++) c[g * d + j] += z[order[i] * d + j] / (b - a); }
    for (it = 0; it < 60; it++) {
      var moved = 0; sse = 0;
      for (i = 0; i < m; i++) { var q = nearest(z, i * d, c, k, d); if (q.g !== lab[i]) { lab[i] = q.g; moved++; } dist[i] = q.d; sse += q.d; }
      if (!moved) break;
      c.fill(0); count.fill(0);
      for (i = 0; i < m; i++) { count[lab[i]]++; for (j = 0; j < d; j++) c[lab[i] * d + j] += z[i * d + j]; }
      for (g = 0; g < k; g++) {
        if (count[g]) { for (j = 0; j < d; j++) c[g * d + j] /= count[g]; continue; }
        var far = 0; for (i = 1; i < m; i++) if (dist[i] > dist[far]) far = i; // an empty group takes the worst-fitted sample
        dist[far] = 0; for (j = 0; j < d; j++) c[g * d + j] = z[far * d + j];
      }
    }
    return { c: c, sse: sse };
  }
  /* k-means with no random numbers. Tries one start per curve plus one along the main trend and keeps the tightest.
     Long wells are fitted on every nth sample (at most `most`), then every sample gets its nearest centre.
     order: curve used to number the classes, lowest mean first. */
  function kmeans(curves, logs, k, order, most) {
    var s = standardise(curves, logs), d = s.d, m = s.idx.length, n = curves[0].length, out = new Float64Array(n).fill(NaN);
    if (m < k) return { labels: out, k: 0, n: m };
    var step = Math.max(1, Math.ceil(m / (most || 5000))), fm = Math.ceil(m / step), fit = new Float64Array(fm * d), i, j, g;
    if (fm < k) { step = 1; fm = m; fit = new Float64Array(fm * d); }
    for (i = 0; i < fm; i++) for (j = 0; j < d; j++) fit[i * d + j] = s.z[i * step * d + j];
    // direction of the main trend, by power iteration
    var v = new Array(d).fill(0).map(function (_, a) { return 1 + a / 10; }), it;
    for (it = 0; it < 30; it++) {
      var u = new Array(d).fill(0), len = 0;
      for (i = 0; i < fm; i++) { var p = 0; for (j = 0; j < d; j++) p += fit[i * d + j] * v[j]; for (j = 0; j < d; j++) u[j] += p * fit[i * d + j]; }
      for (j = 0; j < d; j++) len += u[j] * u[j];
      if (!(len > 0)) break;
      for (j = 0; j < d; j++) v[j] = u[j] / Math.sqrt(len);
    }
    var best = null;
    for (var t = 0; t <= d; t++) {
      var score = new Float64Array(fm);
      for (i = 0; i < fm; i++) if (t < d) score[i] = fit[i * d + t]; else for (j = 0; j < d; j++) score[i] += fit[i * d + j] * v[j];
      var r = lloyd(fit, fm, d, k, score);
      if (!best || r.sse < best.sse - 1e-9) best = r;
    }
    var lab = new Int16Array(m), sum = new Array(k).fill(0), cnt = new Array(k).fill(0), x;
    for (i = 0; i < m; i++) { g = lab[i] = nearest(s.z, i * d, best.c, k, d).g; x = order[s.idx[i]]; if (isFinite(x)) { sum[g] += x; cnt[g]++; } }
    var rank = []; for (g = 0; g < k; g++) if (lab.indexOf(g) >= 0) rank.push(g);
    function mean(g) { return cnt[g] ? sum[g] / cnt[g] : Infinity; }
    rank.sort(function (a, b) { return mean(a) - mean(b) || a - b; });
    var id = []; rank.forEach(function (g, q) { id[g] = q + 1; });
    for (i = 0; i < m; i++) out[s.idx[i]] = id[lab[i]];
    return { labels: out, k: rank.length, n: m };
  }

  /* The distinct values of a curve if they are whole numbers and there are at most `most`; else null. */
  function classValues(data, most) {
    var seen = {}, out = [], i, x;
    for (i = 0; i < data.length; i++) {
      x = data[i]; if (!isFinite(x)) continue;
      if (Math.abs(x - Math.round(x)) > 1e-6) return null;
      x = Math.round(x); if (!seen[x]) { seen[x] = 1; out.push(x); if (out.length > (most || 20)) return null; }
    }
    return out.length ? out.sort(function (a, b) { return a - b; }) : null;
  }
  function fromValues(data, values) {
    var at = {}; values.forEach(function (v, i) { at[v] = i + 1; });
    return Float64Array.from(data, function (x) { return isFinite(x) ? at[Math.round(x)] || NaN : NaN; });
  }

  /* Thickness, share and thickness-weighted means of each class between top and base (base excluded). */
  function table(depth, h, labels, ids, curves, top, base) {
    var rows = ids.map(function (id) { return { id: id, thick: 0, share: NaN, mean: {} }; }), at = {}, acc = [], total = 0, i, r;
    ids.forEach(function (id, q) { at[id] = q; acc[q] = {}; });
    for (i = 0; i < depth.length; i++) {
      if (depth[i] < top || depth[i] >= base) continue;
      r = at[labels[i]]; if (r === undefined) continue;
      rows[r].thick += h[i]; total += h[i];
      for (var k in curves) if (curves[k] && isFinite(curves[k][i])) { var a = acc[r][k] || (acc[r][k] = [0, 0]); a[0] += curves[k][i] * h[i]; a[1] += h[i]; }
    }
    rows.forEach(function (row, q) { row.share = total ? row.thick / total : NaN; for (var k in curves) row.mean[k] = acc[q][k] && acc[q][k][1] ? acc[q][k][0] / acc[q][k][1] : NaN; });
    return { total: total, rows: rows };
  }

  var calc = { RULES: RULES, COLORS: COLORS, rules: rules, standardise: standardise, kmeans: kmeans, classValues: classValues, fromValues: fromValues, table: table };
  if (typeof module !== 'undefined' && module.exports) { module.exports = calc; return; }

  /* ---------- settings and calculation ---------- */
  var cache = new WeakMap(), info = new WeakMap(), whole = new WeakMap();

  function isLog(api, w, r) { return r === '@RT' || r === '@RM' || r === '@RXO' || r === '=PERM' || r === '=RWA' || /^(ohm|md$)/i.test(api.unitOf(w, r)); }
  /* Settings with their defaults filled in. Nothing is stored until the student changes something. */
  function settings(w, api) {
    var s = (w.ext && w.ext.facies) || {}, p = api.params(w, -1);
    return {
      source: s.source || 'rules', shale: s.shale === undefined ? .5 : s.shale, shaly: s.shaly === undefined ? .25 : s.shaly, tight: s.tight === undefined ? p.cP : s.tight,
      k: s.k || 4, curves: s.curves || ['@GR', '@RHOB', '@NPHI', '@DT', '@RT'].filter(function (r) { return api.get(w, r); }).slice(0, 3),
      file: s.file, names: s.names || {}, zone: s.zone === undefined ? -1 : s.zone
    };
  }
  function classCurves(w) {
    return w.curves.concat(w.made).filter(function (c) {
      var v = whole.get(c.data);
      if (v === undefined) { v = classValues(c.data); whole.set(c.data, v); }
      return v && v.length > 1;
    });
  }
  function hash(arrays) {
    var h = 2166136261, i, a;
    for (a = 0; a < arrays.length; a++) { var u = new Uint32Array(arrays[a].buffer, arrays[a].byteOffset, arrays[a].length * 2); for (i = 0; i < u.length; i++) h = Math.imul(h ^ u[i], 16777619); }
    return h >>> 0;
  }
  function named(s, key, id, fallback) { return s.names[key + ':' + id] || fallback; }

  function compute(w, api) {
    var s = settings(w, api), out = null, list = [], error = '', key = '', meta = {};
    if (s.source === 'kmeans') {
      var refs = s.curves.filter(function (r, i, a) { return r && r !== '=FACIES' && a.indexOf(r) === i && api.get(w, r); });
      if (refs.length < 2) error = 'Pick at least two different curves that this well has.';
      else {
        var data = refs.map(function (r) { return api.get(w, r); }), gr = api.get(w, '@GR') || data[0], sig = refs.join() + '|' + s.k + '|' + hash(data.concat(gr)), got = cache.get(w);
        if (!got || got.sig !== sig) { got = kmeans(data, refs.map(function (r) { return isLog(api, w, r); }), s.k, gr); got.sig = sig; cache.set(w, got); }
        key = 'k' + s.k + ':' + refs.join();
        if (!got.k) error = 'Too few depths have all these curves to make ' + s.k + ' classes.';
        else { out = got.labels; for (var i = 1; i <= got.k; i++) list.push({ id: i, name: named(s, key, i, 'Class ' + i), color: COLORS[(i - 1) % 8] }); }
        meta = { refs: refs, used: got.n, byGR: !!api.get(w, '@GR') };
      }
    } else if (s.source === 'file') {
      var found = classCurves(w), c = found.filter(function (x) { return x.name === s.file; })[0] || found.filter(function (x) { return /facies|litho|class/i.test(x.name); })[0] || found[0];
      if (!c) error = 'This well has no curve with a few whole numbers that could be a class.';
      else {
        var values = whole.get(c.data); key = 'f:' + c.name; out = fromValues(c.data, values);
        list = values.map(function (v, i) { return { id: i + 1, value: v, name: named(s, key, i + 1, c.name + ' ' + v), color: COLORS[i % 8] }; });
        meta = { curve: c.name };
      }
    } else {
      out = rules(w.calc, s);
      list = RULES.map(function (r) { return { id: r.id, name: r.name, color: r.color }; });
    }
    w.calc.FACIES = out || new Float64Array(w.depth.length).fill(NaN);
    info.set(w, { list: list, error: error, key: key, meta: meta });
  }
  function legend(w) { var x = info.get(w); return x ? x.list.map(function (c) { return { id: c.id, name: c.name, color: c.color }; }) : []; }

  /* ---------- the page ---------- */
  function draw(box, api) {
    var w = api.well(), el = api.el, s = settings(w, api);
    function store() { return w.ext.facies || (w.ext.facies = {}); }
    function put(k, v) { store()[k] = v; api.changed(); }
    box.append.apply(box, api.heading('Facies', 'Give every depth a rock class. Choose where the classes come from.').filter(Boolean));
    box.append(api.field('Classes from', '', api.choose('', [['rules', 'Cutoff rules'], ['kmeans', 'Log groups (k-means)'], ['file', 'Curve in the file']], s.source, function (v) { put('source', v); })));
    var state = info.get(w) || { list: [], error: '', meta: {} };

    if (s.source === 'rules') {
      function limit(label, k, step) { return api.field(label, 'assumption', el('div', { class: 'num' }, [api.numIn(s[k], step, function (v) { if (v >= 0 && v <= 1) { store()[k] = v; api.live(); } }), 'v/v'])); }
      box.append(limit('Shale when Vsh is above', 'shale', .05), limit('Tight when PHIE is below', 'tight', .01), limit('Shaly sand when Vsh is above', 'shaly', .05));
      box.append(el('p', { class: 'plotnote', text: 'These limits are starting guesses, not measured values.' }), api.why('Tested in this order: pay (your Pay page cutoffs), shale, tight, shaly sand. What is left is clean and porous but not pay, for example wet rock. The totals need not match net reservoir.', 'How a class is chosen'));
    } else if (s.source === 'kmeans') {
      var refs = api.refs().filter(function (r) { return api.get(w, r[0]) && !/^=(FACIES|PAY|RES|BAD)$/.test(r[0]); });
      [0, 1, 2, 3].forEach(function (i) {
        box.append(api.field('Curve ' + (i + 1), i > 1 ? 'optional' : '', api.choose('', [['', 'None']].concat(refs), s.curves[i] || '', function (v) { var a = [0, 1, 2, 3].map(function (j) { return s.curves[j] || ''; }); a[i] = v; put('curves', a); })));
      });
      box.append(api.field('Number of classes', '', api.choose('', [2, 3, 4, 5, 6, 7, 8].map(function (k) { return [String(k), String(k)]; }), String(s.k), function (v) { put('k', +v); })));
      box.append(el('p', { class: 'plotnote', text: 'The groups are only statistical (depths whose logs look alike), so a geologist has to check them and give each one a rock name.' }));
      if (!state.error) box.append(el('p', { class: 'plotnote', text: 'Classes are numbered by mean ' + (state.meta.byGR ? 'GR, so class 1 is the cleanest' : 'of the first curve (this well has no GR)') + '. ' + state.meta.used + ' depths have all the curves. Resistivity and permeability are used as log10. Changing curves, the number of classes or the data can move the groups.' }));
    } else {
      var found = classCurves(w);
      if (found.length) box.append(api.field('Class curve', '', api.choose('', found.map(function (c) { return [c.name, c.name]; }), state.meta.curve, function (v) { put('file', v); })), el('p', { class: 'plotnote', text: 'The numbers come from the file. The file does not say which rock each number is, so rename them only if you have that key.' }));
    }
    if (state.error) { box.append(el('p', { class: 'warn', text: state.error })); return; }

    var res = el('div');
    var zone = s.zone >= 0 && s.zone < w.zones.length ? s.zone : -1;
    if (api.addTrack && !api.tracks().some(function (t) { return t.type === 'facies'; })) box.append(el('div', { class: 'row' }, api.button('Show facies on the log', function () { api.addTrack('facies'); }, 'b main')));
    box.append(api.field('Class table for', '', api.choose('', [['-1', 'Whole well']].concat(w.zones.map(function (z, i) { return [String(i), z.name]; })), String(zone), function (v) { put('zone', +v); })), res);

    function num(v, d) { return isFinite(v) ? v.toFixed(d) : 'none'; }
    function swatch(color) { var i = el('i', { class: 'sw' }); i.style.background = color; i.style.border = '1px solid #8b95a6'; return i; }
    function grid(head, rows) {
      return el('div', { style: 'overflow-x:auto' }, el('table', { style: 'font-size:13px' }, [el('thead', {}, el('tr', {}, head.map(function (h) { return el('th', {}, h); }))), el('tbody', {}, rows.map(function (r) { return el('tr', {}, r.map(function (c) { return el('td', { style: 'padding-left:2px;padding-right:2px' }, c); })); }))]));
    }
    function save(label, file, rows) { return el('div', { class: 'row' }, api.button(label, function () { api.download(file, '\ufeff' + rows.map(function (r) { return r.map(function (v) { v = typeof v === 'number' ? (isFinite(v) ? String(+v.toPrecision(8)) : '') : String(v); return /[",\r\n]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; }).join(','); }).join('\r\n'), 'text/csv'); })); }

    function fill() {
      res.textContent = '';
      var now = info.get(w); if (!now || now.error) { res.append(el('p', { class: 'warn', text: now ? now.error : '' })); return; }
      var list = now.list, ids = list.map(function (c) { return c.id; }), sc = zone, zones = w.zones;
      var curves = { gr: api.get(w, '@GR'), phi: w.calc.PHIE, sw: w.calc.SW };
      var here = sc >= 0 && zones[sc], t = table(w.depth, w.h, w.calc.FACIES, ids, curves, here ? zones[sc].top : -Infinity, here ? zones[sc].base : Infinity), where = here ? zones[sc].name : 'Whole well';
      if (!t.total) { res.append(el('p', { text: 'No depth in ' + where + ' could be classed. Check that the curves have values there.' })); }
      else {
        res.append(el('h4', { text: 'Classes in ' + where }), grid(['Class', 'Thick (' + w.unit + ')', 'Share', 'GR', 'PHIE', 'Sw'], t.rows.map(function (r, q) {
          var c = list[q], nm = c.name;
          if (s.source !== 'rules') { nm = el('input', { type: 'text', value: c.name, 'aria-label': 'Name of class ' + c.id, style: 'width:104px', onchange: function () { var st = store(), v = this.value.trim(), names = st.names || (st.names = {}); if (v) names[now.key + ':' + c.id] = v; else delete names[now.key + ':' + c.id]; api.changed(); } }); }
          return [el('span', { style: 'white-space:nowrap' }, [swatch(c.color), nm]), api.dep(r.thick, 1), isFinite(r.share) ? (100 * r.share).toFixed(1) + '%' : 'none', num(r.mean.gr, 0), num(r.mean.phi, 3), num(r.mean.sw, 2)];
        })));
        res.append(el('p', { class: 'plotnote', text: 'Share is of the classed thickness (' + api.dep(t.total, 1) + ' ' + w.unit + '). GR, PHIE and Sw are averages weighted by thickness. Sw in shale or tight rock is not reliable.' + (s.source !== 'rules' ? ' Type in a name box to rename a class.' : '') }));
        res.append(save('Save class table as CSV', w.name + '_' + where + '_facies.csv', [['Well', 'Zone', 'Class', 'Name', 'Thickness (' + w.unit + ')', 'Share', 'Mean GR', 'Mean PHIE', 'Mean Sw']].concat(t.rows.map(function (r, q) { return [w.name, where, r.id, list[q].name, r.thick, r.share, r.mean.gr, r.mean.phi, r.mean.sw]; }))));
      }

      var groups = zones.map(function (z) { return { name: z.name, t: table(w.depth, w.h, w.calc.FACIES, ids, {}, z.top, z.base) }; }).concat({ name: 'Whole well', t: table(w.depth, w.h, w.calc.FACIES, ids, {}, -Infinity, Infinity) });
      res.append(el('h4', { text: 'Share of each class by zone' }));
      groups.forEach(function (g) {
        var bar = el('div', { style: 'display:flex;height:16px;flex:1;border:1px solid #8b95a6;background:#fff', role: 'img', 'aria-label': g.name + ': ' + g.t.rows.map(function (r, q) { return list[q].name + ' ' + Math.round(100 * (r.share || 0)) + '%'; }).join(', ') });
        g.t.rows.forEach(function (r, q) { if (!r.share) return; var seg = el('div', { title: list[q].name + ' ' + (100 * r.share).toFixed(1) + '%' }); seg.style.width = 100 * r.share + '%'; seg.style.background = list[q].color; bar.append(seg); });
        res.append(el('div', { style: 'display:flex;align-items:center;gap:8px;margin-top:4px' }, [el('span', { text: g.name, style: 'width:76px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;font-size:13px' }), bar]));
      });
      res.append(el('p', { class: 'plotnote' }, list.map(function (c) { return el('span', { style: 'margin-right:10px;white-space:nowrap' }, [swatch(c.color), c.name]); })));
      res.append(grid(['Zone'].concat(list.map(function (c) { return el('span', { title: c.name }, [swatch(c.color), String(c.id)]); })), groups.map(function (g) { return [g.name].concat(g.t.rows.map(function (r) { return isFinite(r.share) ? Math.round(100 * r.share) + '%' : 'none'; })); })));
      res.append(el('p', { class: 'plotnote', text: 'Percent of classed thickness. Column numbers: ' + list.map(function (c) { return c.id + ' ' + c.name; }).join(', ') + '.' }));
      res.append(save('Save zone shares as CSV', w.name + '_facies_by_zone.csv', [['Well', 'Zone', 'Class', 'Name', 'Thickness (' + w.unit + ')', 'Share']].concat([].concat.apply([], groups.map(function (g) { return g.t.rows.map(function (r, q) { return [w.name, g.name, r.id, list[q].name, r.thick, r.share]; }); })))));
    }
    fill(); api.onUpdate(fill);
  }

  window.OHPages = window.OHPages || {};
  window.OHPages.facies = { label: 'Facies', curves: { FACIES: ['Facies', ''] }, looks: { '=FACIES': [0, 8, '#17202e'] }, compute: compute, draw: draw, legend: legend };
})();
