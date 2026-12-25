/* Statistics per zone: summary table, histograms, frequency table and correlation. */
(function () {
  'use strict';

  /* ---------- pure functions ---------- */
  /* Sample indexes with top <= depth < base. */
  function between(depth, top, base) { var a = [], i; for (i = 0; i < depth.length; i++) if (depth[i] >= top && depth[i] < base) a.push(i); return a; }
  /* One group per zone, then the whole well (zone -1). */
  function groups(w) {
    var all = []; for (var i = 0; i < w.depth.length; i++) all.push(i);
    return (w.zones || []).map(function (z, k) { return { zone: k, name: z.name, idx: between(w.depth, z.top, z.base) }; }).concat({ zone: -1, name: 'Whole well', idx: all });
  }
  /* SD uses n - 1. Skewness is the adjusted Fisher-Pearson G1 = n / ((n-1)(n-2)) * sum(((x-mean)/SD)^3). */
  function describe(data, idx) {
    var v = [], miss = 0, i, x, n = idx ? idx.length : data.length;
    for (i = 0; i < n; i++) { x = data[idx ? idx[i] : i]; if (isFinite(x)) v.push(x); else miss++; }
    var c = v.length, o = { n: c, missing: miss, min: NaN, mean: NaN, median: NaN, max: NaN, sd: NaN, cv: NaN, skew: NaN, gmean: NaN, positive: 0 };
    if (!c) return o;
    var s = Float64Array.from(v).sort(), sum = 0, ss = 0, s3 = 0, lg = 0;
    for (i = 0; i < c; i++) { sum += s[i]; if (s[i] > 0) { lg += Math.log(s[i]); o.positive++; } }
    o.min = s[0]; o.max = s[c - 1]; o.median = c % 2 ? s[(c - 1) / 2] : (s[c / 2 - 1] + s[c / 2]) / 2;
    o.mean = o.min === o.max ? o.min : sum / c;
    if (o.positive) o.gmean = Math.exp(lg / o.positive);
    for (i = 0; i < c; i++) { x = s[i] - o.mean; ss += x * x; s3 += x * x * x; }
    if (c > 1) o.sd = Math.sqrt(ss / (c - 1));
    if (o.sd >= 0 && o.mean > 0) o.cv = o.sd / o.mean;
    if (c > 2 && o.sd > 0) o.skew = c / ((c - 1) * (c - 2)) * s3 / (o.sd * o.sd * o.sd);
    return o;
  }
  /* n + 1 class edges, equal in width, or equal in ratio when log. Null when there is nothing to class. */
  function edges(data, n, log) {
    var lo = Infinity, hi = -Infinity, i, x;
    for (i = 0; i < data.length; i++) { x = data[i]; if (isFinite(x) && (!log || x > 0)) { if (x < lo) lo = x; if (x > hi) hi = x; } }
    if (lo > hi) return null;
    if (lo === hi) { if (log) { lo /= 2; hi *= 2; } else { lo -= .5; hi += .5; } }
    var out = [];
    for (i = 0; i <= n; i++) out.push(log ? lo * Math.pow(hi / lo, i / n) : lo + (hi - lo) * i / n);
    out[0] = lo; out[n] = hi;
    return out;
  }
  /* A value on an edge goes to the class above it. The last class also holds its top edge. */
  function frequency(data, idx, e) {
    var n = e.length - 1, count = new Array(n).fill(0), total = 0, i, x, lo, hi, m;
    for (i = 0; i < idx.length; i++) {
      x = data[idx[i]]; if (!(x >= e[0] && x <= e[n])) continue;
      lo = 0; hi = n; while (hi - lo > 1) { m = (lo + hi) >> 1; if (x >= e[m]) lo = m; else hi = m; }
      count[lo]++; total++;
    }
    var run = 0;
    return { total: total, rows: count.map(function (c, k) { run += c; return { from: e[k], to: e[k + 1], count: c, p: total ? c / total : NaN, cum: total ? run / total : NaN }; }) };
  }
  /* Pearson r over samples where both curves have a value. logX / logY take log10 first. */
  function correlation(x, y, idx, logX, logY) {
    var a = [], b = [], i, u, v, mx = 0, my = 0, xx = 0, yy = 0, xy = 0;
    for (i = 0; i < idx.length; i++) {
      u = x[idx[i]]; v = y[idx[i]];
      if (logX) u = u > 0 ? Math.log10(u) : NaN;
      if (logY) v = v > 0 ? Math.log10(v) : NaN;
      if (isFinite(u) && isFinite(v)) { a.push(u); b.push(v); mx += u; my += v; }
    }
    var n = a.length, o = { n: n, r: NaN, r2: NaN };
    if (n < 3) return o;
    mx /= n; my /= n;
    for (i = 0; i < n; i++) { u = a[i] - mx; v = b[i] - my; xx += u * u; yy += v * v; xy += u * v; }
    if (xx > 1e-20 * n && yy > 1e-20 * n) { o.r = Math.max(-1, Math.min(1, xy / Math.sqrt(xx * yy))); o.r2 = o.r * o.r; }
    return o;
  }
  function csv(rows) {
    return rows.map(function (r) { return r.map(function (v) { if (typeof v === 'number') return isFinite(v) ? String(+v.toPrecision(8)) : ''; v = String(v); return /[",\r\n]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; }).join(','); }).join('\r\n');
  }

  var calc = { between: between, groups: groups, describe: describe, edges: edges, frequency: frequency, correlation: correlation, csv: csv };
  if (typeof module !== 'undefined' && module.exports) { module.exports = calc; return; }

  /* ---------- the page ---------- */
  var SMALL = 30; // below this many samples a correlation is flagged; a rule of thumb, not a test
  function draw(box, api) {
    var w = api.well(), el = api.el, D = api.D;
    var refs = api.refs().filter(function (r) { return api.get(w, r[0]); });
    function has(r) { return refs.some(function (o) { return o[0] === r; }); }
    function first() { for (var i = 0; i < arguments.length; i++) if (has(arguments[i])) return arguments[i]; return refs[0] && refs[0][0]; }
    function isPerm(r) { return r === '=PERM' || /^md$/i.test(api.unitOf(w, r)); }
    function isLog(r) { return isPerm(r) || r === '@RT' || r === '@RM' || r === '@RXO' || r === '=RWA' || /^ohm/i.test(api.unitOf(w, r)); }
    box.append.apply(box, api.heading('Statistics', 'The numbers of one curve, zone by zone.').filter(Boolean));
    if (!refs.length) { box.append(el('p', { text: 'This well has no curve with values.' })); return; }
    var s = w.ext.stats || (w.ext.stats = {});
    if (!has(s.curve)) s.curve = first('@GR', '=PHIE');
    if (!has(s.x)) s.x = first('@NPHI', '=PHIE');
    if (!has(s.y)) s.y = first('@RHOB', '=SW');
    if (!(s.classes >= 2)) s.classes = 10;
    if (!(s.zone >= -1 && s.zone < w.zones.length)) s.zone = -1;
    if (s.useLog === undefined) s.useLog = true;
    var logClasses = s.logOf && s.logOf[s.curve] !== undefined ? s.logOf[s.curve] : isLog(s.curve);
    var name = api.label(w, s.curve), unit = api.unitOf(w, s.curve), withUnit = name + (unit ? ' (' + unit + ')' : '');
    var fileName = w.name + '_' + name;

    function num(v) { if (!isFinite(v)) return 'none'; var a = Math.abs(v); return a >= 1000 ? Math.round(v).toLocaleString('en-US') : a && a < .001 ? v.toExponential(1) : String(+v.toPrecision(3)); }
    function dot(zone) { var i = el('i', { class: 'sw' }); i.style.background = zone < 0 ? '#17202e' : D.UNITS[zone % 8]; return i; }
    function table(head, rows) {
      var t = el('table', { style: 'font-size:13px' }, [el('thead', {}, el('tr', {}, head.map(function (h) { return el('th', { text: h }); }))), el('tbody', {}, rows.map(function (r) { return el('tr', {}, r.map(function (c) { return el('td', { style: 'padding-left:2px;padding-right:2px' }, c); })); }))]);
      return el('div', { style: 'overflow-x:auto' }, t);
    }
    function save(label, file, make) { return el('div', { class: 'row' }, api.button(label, function () { api.download(file, '\ufeff' + csv(make()), 'text/csv'); })); }
    function zoneName(g) { return el('span', { style: 'white-space:nowrap' }, [dot(g.zone), g.name]); }

    function pickCurve(label, key) { return api.field(label, '', api.choose('', refs, s[key], function (v) { s[key] = v; api.changed(); })); }
    box.append(pickCurve('Curve', 'curve'));

    var sum = el('div'), plotBox = el('div'), freq = el('div'), corr = el('div');
    var G, E, F; // groups, class edges, frequency per group
    function gather() {
      var data = api.get(w, s.curve);
      G = groups(w);
      G.forEach(function (g) { g.d = describe(data, g.idx); });
      E = edges(data, s.classes, logClasses);
      F = E ? G.map(function (g) { return frequency(data, g.idx, E); }) : null;
    }

    function fillSummary() {
      sum.textContent = '';
      sum.append(el('h4', { text: withUnit + ': count and centre' }), table(['Zone', 'Samples', 'Min', 'Mean', 'Median', 'Max'], G.map(function (g) { var d = g.d; return [zoneName(g), String(d.n), num(d.min), num(d.mean), num(d.median), num(d.max)]; })));
      var perm = isPerm(s.curve), head = ['Zone', 'SD', 'CV', 'Skewness'].concat(perm ? ['Geometric mean'] : []);
      sum.append(el('h4', { text: 'Spread and shape' }), table(head, G.map(function (g) { var d = g.d; return [zoneName(g), num(d.sd), isFinite(d.cv) ? Math.round(100 * d.cv) + '%' : 'none', isFinite(d.skew) ? d.skew.toFixed(2) : 'none'].concat(perm ? [num(d.gmean)] : []); }))); var miss = G.filter(function (g) { return g.d.missing; }).map(function (g) { return g.d.missing + ' in ' + g.name; }); sum.append(el('p', { class: 'plotnote', text: 'Missing values: ' + (miss.join(', ') || 'none') + '.' }));
      sum.append(api.why('SD is the sample standard deviation (divides by n − 1). CV = SD / mean, the spread compared with the size of the values. Skewness = n / ((n−1)(n−2)) × Σ((x − mean) / SD)³, the same as SKEW in Excel. Above 0 means a long tail of high values.', 'What SD, CV and skewness mean'));
      if (perm) sum.append(el('p', { class: 'plotnote', text: 'Permeability has a few very large values that pull the mean up. The geometric mean (of values above 0) is usually closer to a typical rock.' }));
      if (!w.zones.length) sum.append(el('p', { class: 'plotnote', text: 'Add zones on the Zones page to compare layers.' }));
      sum.append(save('Save statistics as CSV', fileName + '_statistics.csv', function () {
        return [['Well', 'Curve', 'Unit', 'Zone', 'Samples', 'Missing', 'Min', 'Mean', 'Median', 'Max', 'SD (n-1)', 'CV', 'Skewness (adjusted G1)', 'Geometric mean']].concat(G.map(function (g) { var d = g.d; return [w.name, name, unit, g.name, d.n, d.missing, d.min, d.mean, d.median, d.max, d.sd, d.cv, d.skew, perm ? d.gmean : '']; }));
      }));
    }

    /* Histograms: one step line per zone, as a share of that zone's samples. */
    function shown() { var z = G.filter(function (g) { return g.zone >= 0 && g.d.n; }); return z.length ? z : G.filter(function (g) { return g.zone < 0 && g.d.n; }); }
    function histogramPlot() {
      return api.plot(function () {
        var list = E ? shown() : [], top = 0;
        list.forEach(function (g) { F[G.indexOf(g)].rows.forEach(function (r) { if (r.p > top) top = r.p; }); });
        return {
          x: { min: E ? E[0] : 0, max: E ? E[E.length - 1] : 1, log: logClasses, label: withUnit }, y: { min: 0, max: top ? Math.min(1, top * 1.08) : 1, label: 'Probability' },
          over: function (g, X, Y) {
            list.forEach(function (q) {
              g.strokeStyle = q.zone < 0 ? '#17202e' : D.UNITS[q.zone % 8]; g.lineWidth = q.zone === s.zone ? 3 : 1.6; g.beginPath(); g.moveTo(X(E[0]), Y(0));
              F[G.indexOf(q)].rows.forEach(function (r) { var y = Y(r.p || 0); g.lineTo(X(r.from), y); g.lineTo(X(r.to), y); });
              g.lineTo(X(E[E.length - 1]), Y(0)); g.stroke();
            });
          }
        };
      }, 'Each line is the share of one zone’s samples in each class, so thick and thin zones compare fairly.');
    }

    function fillFreq() {
      freq.textContent = '';
      if (!E) { freq.append(el('p', { text: logClasses ? 'No value above zero, so there are no log classes. Untick the log box.' : 'This curve has no values.' })); return; }
      var at = G.findIndex(function (g) { return g.zone === s.zone; }), g = G[at], f = F[at];
      if (!f.total) { freq.append(el('p', { text: g.name + ' has no values of this curve.' })); return; }
      freq.append(table(['Class' + (unit ? ' (' + unit + ')' : ''), 'Count', 'Probability', 'Cumulative'], f.rows.map(function (r) { return [num(r.from) + ' to ' + num(r.to), String(r.count), (100 * r.p).toFixed(1) + '%', (100 * r.cum).toFixed(1) + '%']; })));
      freq.append(el('p', { class: 'plotnote', text: f.total + ' samples. Probability is count / total. A value exactly on a class edge goes to the higher class.' + (f.total < g.d.n ? ' ' + (g.d.n - f.total) + ' values at or below zero are left out of the log classes.' : '') }));
      freq.append(save('Save frequency table as CSV', fileName + '_' + g.name + '_frequency.csv', function () {
        return [['Well', 'Curve', 'Unit', 'Zone', 'From', 'To', 'Count', 'Probability', 'Cumulative']].concat(f.rows.map(function (r) { return [w.name, name, unit, g.name, r.from, r.to, r.count, r.p, r.cum]; }));
      }));
    }

    function fillCorr() {
      corr.textContent = '';
      var x = api.get(w, s.x), y = api.get(w, s.y), lx = s.useLog && isLog(s.x), ly = s.useLog && isLog(s.y);
      var nx = (lx ? 'log10 ' : '') + api.label(w, s.x), ny = (ly ? 'log10 ' : '') + api.label(w, s.y);
      var rows = groups(w).map(function (g) { g.c = correlation(x, y, g.idx, lx, ly); return g; });
      corr.append(table(['Zone', 'Samples', 'r', 'R²', ''], rows.map(function (g) { var c = g.c; return [zoneName(g), String(c.n), isFinite(c.r) ? c.r.toFixed(2) : 'none', isFinite(c.r2) ? c.r2.toFixed(2) : 'none', c.n < SMALL ? el('span', { class: 'no', text: 'too few' }) : '']; })));
      corr.append(el('p', { class: 'plotnote', text: ny + ' against ' + nx + '. r runs from −1 to 1: the sign shows the direction, the size shows how close the points are to a straight line. R² is r squared. “Too few” means under ' + SMALL + ' samples (a rule of thumb). Neighbouring depths are alike, so even a large count is less proof than it looks, and r does not show cause.' }));
      corr.append(save('Save correlation as CSV', w.name + '_correlation.csv', function () {
        return [['Well', 'X', 'Y', 'Zone', 'Samples', 'r', 'R2']].concat(rows.map(function (g) { return [w.name, nx, ny, g.name, g.c.n, g.c.r, g.c.r2]; }));
      }));
    }

    gather(); fillSummary(); fillFreq(); fillCorr();
    box.append(sum);

    var cn = api.numIn(s.classes, 1, function (v) { v = Math.round(v); if (v >= 2 && v <= 50) { s.classes = v; gather(); fillFreq(); api.redraw(); } });
    var lc = el('input', { type: 'checkbox', checked: logClasses, onchange: function () { (s.logOf || (s.logOf = {}))[s.curve] = this.checked; api.changed(); } });
    plotBox.append(el('h4', { text: 'Histograms' }), histogramPlot());
    if (w.zones.length) plotBox.append(el('p', { class: 'plotnote' }, w.zones.map(function (z, i) { return el('span', { style: 'margin-right:10px;white-space:nowrap' }, [dot(i), z.name]); })));
    plotBox.append(api.field('Number of classes', '2 to 50', el('div', { class: 'num' }, [cn])), el('label', { class: 'check' }, [lc, 'Classes on a log scale']));
    box.append(plotBox);

    box.append(el('h4', { text: 'Frequency and probability' }), api.field('Table for', '', api.choose('', [['-1', 'Whole well']].concat(w.zones.map(function (z, i) { return [String(i), z.name]; })), String(s.zone), function (v) { s.zone = +v; api.changed(); })), freq);

    var use = el('input', { type: 'checkbox', checked: s.useLog, onchange: function () { s.useLog = this.checked; api.changed(); } });
    box.append(el('h4', { text: 'Correlation of two curves' }), pickCurve('First curve (x)', 'x'), pickCurve('Second curve (y)', 'y'), el('label', { class: 'check' }, [use, 'Use log10 for resistivity and permeability']), corr);

    api.onUpdate(function () { gather(); fillSummary(); fillFreq(); fillCorr(); });
  }

  window.OHPages = window.OHPages || {};
  window.OHPages.stats = { label: 'Statistics', draw: draw };
})();
