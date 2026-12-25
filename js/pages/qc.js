/* Data check: look at the logs before trusting anything worked out from them.
   Fixes are kept in w.ext.qc and applied to a copy of curve.raw. */
(function () {
  'use strict';

  var ROLES = ['GR', 'RT', 'RM', 'RXO', 'RHOB', 'NPHI', 'DT', 'CALI', 'DRHO', 'PEF', 'SP'];
  // Limits are assumptions about what rock and tools normally read. jump: smallest step that counts as a spike.
  var RULES = {
    GR: { lo: 0, hi: 300, jump: 20, unit: 'gAPI' }, RT: { lo: .1, hi: 20000, jump: .3, log: true, unit: 'ohm.m' },
    RM: { lo: .1, hi: 20000, jump: .3, log: true, unit: 'ohm.m' }, RXO: { lo: .1, hi: 20000, jump: .3, log: true, unit: 'ohm.m' },
    RHOB: { lo: 1.5, hi: 3.1, jump: .1, unit: 'g/cc' }, NPHI: { lo: -.15, hi: .8, jump: .06, unit: 'v/v' },
    DT: { lo: 40, hi: 200, jump: 10, unit: 'us/ft' }, CALI: { lo: 4, hi: 30, jump: 1, unit: 'in' },
    DRHO: { jump: .05 }, PEF: { lo: .5, hi: 15, jump: 1, unit: '' }, SP: { lo: -500, hi: 500, jump: 15, unit: 'mV' }
  };
  var HALF = 3, MADS = 8;

  function middle(a) { if (!a.length) return NaN; a.sort(function (x, y) { return x - y; }); var m = a.length >> 1; return a.length % 2 ? a[m] : (a[m - 1] + a[m]) / 2; }
  function asLog(v, log) { return !log ? v : v > 0 ? Math.log(v) / Math.LN10 : NaN; }

  /* Indexes of isolated spikes: one or two samples far from the running median and from both neighbours. */
  function spikes(data, rule) {
    rule = rule || {};
    var n = data.length, x = new Float64Array(n), res = new Float64Array(n).fill(NaN), all = [], win = [], i, j, k;
    for (i = 0; i < n; i++) x[i] = asLog(data[i], rule.log);
    for (i = 0; i < n; i++) {
      if (x[i] !== x[i]) continue;
      var c = 0;
      for (j = i < HALF ? 0 : i - HALF; j <= i + HALF && j < n; j++) { var v = x[j]; if (v !== v) continue; for (k = c++; k > 0 && win[k - 1] > v; k--) win[k] = win[k - 1]; win[k] = v; }
      if (c < 4) continue;
      res[i] = x[i] - (c % 2 ? win[c >> 1] : (win[(c >> 1) - 1] + win[c >> 1]) / 2);
      all.push(Math.abs(res[i]));
    }
    if (!all.length) return [];
    var s = Float64Array.from(all).sort(), thr = Math.max(MADS * 1.4826 * s[s.length >> 1], rule.jump || 0), out = [];
    if (!(thr > 0)) return [];
    for (i = 1; i < n - 1; i++) {
      if (!(Math.abs(res[i]) > thr)) continue;
      for (j = i; j + 1 < n - 1 && Math.abs(res[j + 1]) > thr && (res[j + 1] > 0) === (res[i] > 0); j++) { /* run */ }
      var a = x[i - 1], b = x[j + 1];
      if (j - i < 2) {
        var ok = true;
        for (k = i; k <= j; k++) if (!(Math.abs(x[k] - a) > thr / 2 && Math.abs(x[k] - b) > thr / 2 && (x[k] - a > 0) === (x[k] - b > 0))) ok = false;
        if (ok) for (k = i; k <= j; k++) out.push(k);
      }
      i = j;
    }
    return out;
  }

  /* Straight line over samples i0..i1 from the good samples on each side. Resistivity uses a straight line on a log scale. */
  function bridge(out, i0, i1, log) {
    var a = out[i0 - 1], b = out[i1 + 1], geo = log && a > 0 && b > 0;
    for (var i = i0; i <= i1; i++) { var t = (i - i0 + 1) / (i1 - i0 + 2); out[i] = geo ? a * Math.pow(b / a, t) : a + (b - a) * t; }
  }
  function despike(data, rule) {
    var list = spikes(data, rule), out = Float64Array.from(data);
    for (var k = 0; k < list.length; k++) { var j = k; while (list[j + 1] === list[j] + 1) j++; bridge(out, list[k], list[j], rule && rule.log); k = j; }
    return out;
  }
  /* Fill holes of up to maxN samples. Holes at the top or bottom of a curve stay empty. */
  function fillGaps(data, maxN, log) {
    var out = Float64Array.from(data), n = data.length, i = 0;
    while (i < n) {
      if (data[i] === data[i]) { i++; continue; }
      var j = i; while (j < n && data[j] !== data[j]) j++;
      if (i > 0 && j < n && j - i <= maxN) bridge(out, i, j - 1, log);
      i = j;
    }
    return out;
  }
  /* Running mean of N samples, centred. Empty samples stay empty. */
  function smooth(data, N) {
    var half = Math.max(0, Math.floor((N - 1) / 2)), n = data.length, out = Float64Array.from(data);
    if (!half) return out;
    var sum = new Float64Array(n + 1), cnt = new Int32Array(n + 1), i;
    for (i = 0; i < n; i++) { var ok = data[i] === data[i]; sum[i + 1] = sum[i] + (ok ? data[i] : 0); cnt[i + 1] = cnt[i] + (ok ? 1 : 0); }
    for (i = 0; i < n; i++) { if (data[i] !== data[i]) continue; var a = Math.max(0, i - half), b = Math.min(n, i + half + 1); out[i] = (sum[b] - sum[a]) / (cnt[b] - cnt[a]); }
    return out;
  }

  var ORDER = { spikes: 0, gaps: 1, smooth: 2 };
  function applyFixes(raw, fixes, role) {
    var rule = RULES[role] || {}, out = raw;
    fixes.filter(function (f) { return f.on; }).sort(function (a, b) { return ORDER[a.type] - ORDER[b.type]; }).forEach(function (f) {
      if (f.type === 'spikes') out = despike(out, rule);
      else if (f.type === 'gaps') out = fillGaps(out, f.n, rule.log);
      else if (f.type === 'smooth') out = smooth(out, f.n);
    });
    return out;
  }

  var cache = new WeakMap(); // raw array -> {key, out}
  function roleOf(w, name) { for (var i = 0; i < ROLES.length; i++) if (w.roles[ROLES[i]] === name) return ROLES[i]; return null; }
  function prepare(w) {
    var fixes = (w.ext && w.ext.qc && w.ext.qc.fixes) || [];
    w.curves.forEach(function (c) {
      if (!c.raw) c.raw = c.data;
      var mine = fixes.filter(function (f) { return f.curve === c.name && f.on; });
      if (!mine.length) { c.data = c.raw; return; }
      var role = roleOf(w, c.name), key = role + JSON.stringify(mine), hit = cache.get(c.raw);
      if (!hit || hit.key !== key) cache.set(c.raw, hit = { key: key, out: applyFixes(c.raw, mine, role) });
      c.data = hit.out;
    });
  }

  /* Runs of samples where test(i) is true, as [{i0, i1}]. */
  function runs(n, test) { var out = [], i; for (i = 0; i < n; i++) { if (!test(i)) continue; var j = i; while (j + 1 < n && test(j + 1)) j++; out.push({ i0: i, i1: j }); i = j; } return out; }

  /* Everything that can be said about one curve on its own. */
  function analyse(depth, h, data, role, unit) {
    var n = data.length, rule = RULES[role] || {}, count = 0, first = -1, last = -1, i;
    for (i = 0; i < n; i++) if (data[i] === data[i]) { count++; if (first < 0) first = i; last = i; }
    function thick(r) { var s = 0; for (var k = r.i0; k <= r.i1; k++) s += h[k]; return s; }
    var out = { count: count, present: n ? count / n : 0, from: first < 0 ? NaN : depth[first], to: last < 0 ? NaN : depth[last], gaps: [], flats: [], spikes: [], out: [], longest: 0, shortestN: 0 };
    if (first < 0) return out;
    out.gaps = runs(n, function (k) { return k > first && k < last && data[k] !== data[k]; });
    out.gaps.forEach(function (r) { r.thk = thick(r); out.longest = Math.max(out.longest, r.thk); });
    var limit = unit === 'm' ? 3 : 10;
    for (i = first; i <= last; i++) {
      var j = i; while (j < last && data[j + 1] === data[i]) j++;
      if (j > i) { var r = { i0: i, i1: j, value: data[i] }; r.thk = thick(r); if (r.thk > limit) out.flats.push(r); }
      i = j;
    }
    out.spikes = spikes(data, rule);
    if (rule.lo !== undefined) out.out = runs(n, function (k) { return data[k] < rule.lo || data[k] > rule.hi; });
    return out;
  }

  /* A sentence when the numbers suggest wrong units, else null. */
  function unitProblem(role, data) {
    var v = []; for (var i = 0; i < data.length; i++) if (data[i] === data[i]) v.push(data[i]);
    if (!v.length) return null;
    var m = middle(v), say = function (x) { return String(+x.toPrecision(3)); };
    if (role === 'NPHI' && m > 1) return 'The neutron middle value is ' + say(m) + '. That looks like percent, not v/v.';
    if (role === 'RHOB' && (m < 1.5 || m > 3.2)) return 'The density middle value is ' + say(m) + '. That does not look like g/cc.';
    if (role === 'DT' && (m < 35 || m > 200)) return 'The sonic middle value is ' + say(m) + '. That does not look like us/ft.';
    if (role === 'CALI' && m > 30) return 'The caliper middle value is ' + say(m) + '. That looks like cm or mm, not inches.';
    if (role === 'DRHO' && Math.abs(m) > .1) return 'The density correction sits around ' + say(m) + ' g/cc through the well. It should sit near 0, so it has a constant offset or another unit. The bad hole flag takes the middle value off first.';
    return null;
  }

  function payCurves(w, p) {
    var m = (p || w.p || {}).porM, use = { GR: 1, RT: 1 };
    if (m === 'wyllie' || m === 'rhg') use.DT = 1; else { if (m !== 'neutron') use.RHOB = 1; if (m !== 'density') use.NPHI = 1; }
    return use;
  }
  function curveNamed(w, name) { for (var i = 0; i < w.curves.length; i++) if (w.curves[i].name === name) return w.curves[i]; return null; }

  /* The ranked list. level 0: wrong units in a pay curve. 1: touches net pay. 2: in a curve pay needs. 3: the rest. */
  function findings(w) {
    var list = [], cover = [], use = payCurves(w), c = w.calc || {}, u = ' ' + w.unit, pad = w.unit === 'm' ? 3 : 10;
    function f(v, d) { return v.toFixed(d === undefined ? 1 : d); }
    function inPay(r) { var s = 0; if (c.PAY) for (var k = r.i0; k <= r.i1; k++) if (c.PAY[k] === 1) s += w.h[k]; return s; }
    function add(o, places) {
      var pay = 0, thk = 0, best = null;
      (places || []).forEach(function (r) { var p = inPay(r), t = 0; for (var k = r.i0; k <= r.i1; k++) t += w.h[k]; pay += p; thk += t; if (!best || p > best.p || (p === best.p && t > best.t)) best = { p: p, t: t, r: r }; });
      o.pay = pay; o.thk = thk;
      if (best) { o.top = w.depth[best.r.i0] - pad / 2; o.base = w.depth[best.r.i1] + pad / 2; }
      var mine = use[o.role] || o.role === 'BAD';
      if (o.level === undefined) o.level = !mine ? 3 : pay > 0 ? 1 : 2;
      if (pay > 0 && mine) o.text += ' ' + f(pay) + u + ' of net pay is affected.';
      list.push(o);
    }
    ROLES.forEach(function (role) {
      var name = w.roles[role], k = name && curveNamed(w, name);
      if (!k) return;
      var a = analyse(w.depth, w.h, k.data, role, w.unit), rule = RULES[role], who = name + ': ';
      a.name = name; a.role = role; cover.push(a);
      if (!a.count) { add({ role: role, curve: name, kind: 'empty', text: who + 'the curve has no values at all.' }); return; }
      var up = unitProblem(role, k.data);
      if (up) add({ role: role, curve: name, kind: 'units', level: use[role] ? 0 : 3, text: who + up });
      if (a.gaps.length) add({ role: role, curve: name, kind: 'gaps', text: who + a.gaps.length + (a.gaps.length > 1 ? ' gaps' : ' gap') + ', the longest ' + f(a.longest) + u + '.' + (use[role] ? ' No pay can be worked out inside a gap.' : '') }, a.gaps);
      if (use[role] && a.present < .995) {
        var ends = runs(w.depth.length, function (i) { return w.depth[i] < a.from || w.depth[i] > a.to; });
        if (ends.length) add({ role: role, curve: name, kind: 'short', text: who + 'only logged from ' + f(a.from) + ' to ' + f(a.to) + u + '. No pay can be worked out outside that.' }, ends);
      }
      if (a.spikes.length) add({ role: role, curve: name, kind: 'spikes', text: who + a.spikes.length + ' spike sample' + (a.spikes.length > 1 ? 's' : '') + '.' }, runs(w.depth.length, (function (set) { return function (i) { return set[i] === 1; }; })(a.spikes.reduce(function (s, i) { s[i] = 1; return s; }, {}))));
      if (a.flats.length) {
        var worst = a.flats.reduce(function (x, y) { return y.thk > x.thk ? y : x; });
        add({ role: role, curve: name, kind: 'flat', text: who + 'the same value repeats over long stretches (' + a.flats.length + ', longest ' + f(worst.thk) + u + ' at ' + +worst.value.toPrecision(4) + '). The tool may be stuck or at the end of its range.' }, a.flats);
      }
      if (a.out.length) {
        var lo = Infinity, hi = -Infinity, num = 0; a.out.forEach(function (r) { for (var i = r.i0; i <= r.i1; i++) { num++; lo = Math.min(lo, k.data[i]); hi = Math.max(hi, k.data[i]); } });
        add({ role: role, curve: name, kind: 'range', text: who + num + ' samples outside ' + rule.lo + ' to ' + rule.hi + (rule.unit ? ' ' + rule.unit : '') + ' (they read ' + +lo.toPrecision(3) + ' to ' + +hi.toPrecision(3) + ').' }, a.out);
      }
    });
    if (c.BAD) {
      var bad = runs(w.depth.length, function (i) { return c.BAD[i] === 1 && c.PAY[i] === 1; });
      if (bad.length) add({ role: 'BAD', curve: null, kind: 'badhole', level: 1, text: 'Bad hole (washed out or a large density correction) overlaps pay. Density and neutron may be wrong there.' }, bad);
    }
    list.sort(function (a, b) { return a.level - b.level || b.pay - a.pay || (b.role === 'BAD') - (a.role === 'BAD') || b.thk - a.thk; });
    return { list: list, cover: cover };
  }

  var calc = { RULES: RULES, spikes: spikes, despike: despike, fillGaps: fillGaps, smooth: smooth, applyFixes: applyFixes, prepare: prepare, analyse: analyse, unitProblem: unitProblem, findings: findings };
  if (typeof module !== 'undefined' && module.exports) { module.exports = calc; return; }

  function settings(w) { if (!w.ext.qc) w.ext.qc = { fixes: [] }; return w.ext.qc; }
  var want = { gap: 4, smooth: 5, curve: null };

  function draw(box, api) {
    var w = api.well(), el = api.el, u = ' ' + w.unit;
    if (!w.curves.length) return;
    function add() { for (var i = 0; i < arguments.length; i++) if (arguments[i]) box.append(arguments[i]); }
    api.heading('Data check', 'Look at the logs before you trust any result. The worst problems for net pay are first.').forEach(function (x) { add(x); });
    var found = findings(w), fixes = (w.ext.qc && w.ext.qc.fixes) || [];
    function addFix(curve, type, n) {
      var s = settings(w), old = s.fixes.filter(function (f) { return f.curve === curve && f.type === type; })[0];
      if (old) { old.on = true; if (n) old.n = n; } else s.fixes.push(n ? { curve: curve, type: type, n: n, on: true } : { curve: curve, type: type, on: true });
      api.changed();
    }
    var gapN = api.numIn(want.gap, 1, function (v) { want.gap = Math.max(1, Math.round(v)); }, function () { });
    var hasGaps = false;
    if (!found.list.length) add(el('p', { text: 'No gaps, spikes, stuck readings, odd units or bad hole in pay were found in the main curves.' }));
    else add(el('ol', { class: 'qc-list', style: 'padding-left:20px;margin:8px 0' }, found.list.map(function (o) {
      var acts = [];
      if (o.top !== undefined) acts.push(api.button('Show', function () { api.zoomTo(o.top, o.base); }, 'link'));
      if (o.kind === 'spikes') acts.push(' ', api.button('Fix: remove spikes', function () { addFix(o.curve, 'spikes'); }, 'link'));
      if (o.kind === 'gaps') { hasGaps = true; acts.push(' ', api.button('Fix: fill short gaps', function () {
        var data = curveNamed(w, o.curve).data;
        if (!fillGaps(data, want.gap).some(function (v, i) { return v === v && data[i] !== data[i]; })) api.say('Every gap in ' + o.curve + ' is longer than ' + want.gap + ' samples. Raise the number under the list to fill it.', true);
        else { api.say(''); addFix(o.curve, 'gaps', want.gap); }
      }, 'link')); }
      return el('li', { style: 'margin-bottom:8px' }, [o.text, acts.length ? el('div', {}, acts) : null]);
    })));
    if (hasGaps) add(api.field('Fill gaps of up to', 'samples', el('div', { class: 'num' }, [gapN, 'x ' + +w.step.toFixed(3) + u])));
    if (found.list.length) add(el('p', { class: 'plotnote', text: 'A finding is a place to look, not proof of an error. A thin coal or a tight streak can look like a spike.' }));

    add(el('h4', { text: 'Fixes' }));
    if (!fixes.length) add(el('p', { class: 'plotnote', text: 'None. The logs are used as they are in the file.' }));
    else fixes.forEach(function (f, i) {
      var text = f.curve + ': ' + (f.type === 'spikes' ? 'spikes removed' : f.type === 'gaps' ? 'gaps of up to ' + f.n + ' samples filled with a straight line' : 'smoothed over ' + f.n + ' samples');
      var tick = el('input', { type: 'checkbox', checked: f.on, onchange: function () { f.on = this.checked; api.changed(); } });
      add(el('div', { class: 'row', style: 'justify-content:space-between' }, [el('label', { class: 'check', style: 'margin:0' }, [tick, text]), api.cross('Delete fix: ' + text, function () { fixes.splice(i, 1); api.changed(); })]));
    });
    if (fixes.length) add(el('p', { class: 'plotnote', text: 'Untick a fix to switch it off. The file is never changed. Saving results as LAS writes the fixed curves.' }));

    var names = w.curves.map(function (c) { return c.name; });
    if (names.indexOf(want.curve) < 0) want.curve = w.roles.GR || names[0];
    var sn = api.numIn(want.smooth, 2, function (v) { want.smooth = Math.max(3, Math.round(v)); }, function () { });
    add(el('h4', { text: 'Smooth a curve' }),
      api.choose('Curve', names.map(function (n) { return [n, n]; }), want.curve, function (v) { want.curve = v; }),
      api.field('Running mean of', 'samples', el('div', { class: 'num' }, [sn, 'x ' + +w.step.toFixed(3) + u])),
      el('div', { class: 'row' }, api.button('Smooth it', function () { addFix(want.curve, 'smooth', want.smooth % 2 ? want.smooth : want.smooth + 1); })),
      el('p', { class: 'plotnote', text: 'Smoothing blurs thin beds and can change net pay. Use it only when the curve is noisy.' }));

    add(el('h4', { text: 'What each curve covers' }), el('table', {}, [
      el('thead', {}, el('tr', {}, ['Curve', 'Has values', 'From', 'To', 'Longest gap'].map(function (t) { return el('th', { text: t }); }))),
      el('tbody', {}, found.cover.map(function (a) { return el('tr', {}, [el('td', { text: a.name }), el('td', { text: a.present === 1 ? '100%' : (Math.floor(1000 * a.present) / 10) + '%' }), el('td', { text: a.count ? api.dep(a.from, 1) : '' }), el('td', { text: a.count ? api.dep(a.to, 1) : '' }), el('td', { text: a.longest ? api.dep(a.longest, 1) + u : 'none' })]); }))]));
    var missing = ['GR', 'RT', 'RHOB', 'NPHI'].filter(function (r) { return !w.roles[r]; });
    if (missing.length) add(el('p', { class: 'plotnote', text: 'Not in this well, or not picked on the Curves page: ' + missing.join(', ') + '.' }));
    if (!(w.roles.CALI && w.roles.BS) && !w.roles.DRHO) add(el('p', { class: 'plotnote', text: 'Bad hole cannot be checked: it needs a caliper with bit size, or a density correction.' }));
    else if (w.p.bad) add(el('p', { class: 'plotnote', text: 'Bad hole is already left out of pay (the tick on the Pay page).' }));

    add(el('details', { class: 'more' }, [el('summary', { text: 'Limits used (assumptions)' }),
      el('table', {}, el('tbody', {}, Object.keys(RULES).filter(function (r) { return RULES[r].lo !== undefined; }).map(function (r) { return el('tr', {}, [el('td', { text: r }), el('td', { text: RULES[r].lo + ' to ' + RULES[r].hi + ' ' + RULES[r].unit })]); }))),
      el('p', { class: 'plotnote', text: 'Stuck: the same value for more than ' + (w.unit === 'm' ? '3 m' : '10 ft') + '. Spike: one or two samples more than ' + MADS + ' times the usual scatter (from the median of ' + (2 * HALF + 1) + ' samples), and at least a set size for that curve.' })]));
  }

  window.OHPages = window.OHPages || {};
  window.OHPages.qc = { label: 'Data check', prepare: function (w) { prepare(w); }, draw: draw };
})();
