/* Confidence: how much can a net pay number be trusted? Cutoff sweeps, one-at-a-time ranges, Monte Carlo. */
(function () {
  'use strict';
  var RUNS = 500, SEED = 1, CUTS = ['cV', 'cP', 'cS'];

  /* ---------- pure calculations (tested in tests/sure.test.js) ---------- */
  /* The inputs that are varied. d is the starting half-range, an assumption, not a measurement.
     rel means d is in percent of the value; otherwise d is added and subtracted. */
  function inputs(all) {
    function any(test) { return all.some(test); }
    var sonic = any(function (p) { return p.porM === 'wyllie' || p.porM === 'rhg'; }), dens = any(function (p) { return p.porM !== 'wyllie' && p.porM !== 'rhg'; });
    var out = [
      { k: 'rw', label: 'Rw', d: 20, unit: '%', rel: true }, { k: 'a', label: 'a', d: .1, unit: '' }, { k: 'm', label: 'm (cementation)', d: .1, unit: '' }
    ];
    if (any(function (p) { return p.swM !== 'simandoux'; })) out.push({ k: 'n', label: 'n (saturation)', d: .1, unit: '' });
    if (any(function (p) { return p.swM !== 'archie'; })) out.push({ k: 'rsh', label: 'Shale resistivity', d: 30, unit: '%', rel: true });
    out.push({ k: 'grMin', label: 'GR clean', d: 5, unit: 'gAPI' }, { k: 'grMax', label: 'GR shale', d: 5, unit: 'gAPI' });
    if (dens) out.push({ k: 'rhoMa', label: 'Matrix density', d: .02, unit: 'g/cc' }, { k: 'rhoSh', label: 'Shale density', d: .02, unit: 'g/cc' }, { k: 'nSh', label: 'Shale neutron', d: .02, unit: 'v/v' });
    if (sonic) out.push({ k: 'dtMa', label: 'Matrix sonic', d: 2, unit: 'us/ft' }, { k: 'dtSh', label: 'Shale sonic', d: 5, unit: 'us/ft' });
    out.push({ k: 'cV', label: 'Shale cutoff', d: .05, unit: 'v/v' }, { k: 'cP', label: 'Porosity cutoff', d: .01, unit: 'v/v' }, { k: 'cS', label: 'Water saturation cutoff', d: .05, unit: 'v/v' });
    return out;
  }

  /* One settings object for "no zone" and one per zone, exactly as app.js run() builds them. */
  function settings(w) { return [w.p].concat(w.zones.map(function (z) { return Object.assign({}, w.p, z.p); })); }

  /* Shift every settings set by the same offsets, then keep the values physical. */
  function shifted(p, list, off) {
    var q = Object.assign({}, p);
    list.forEach(function (x) { var d = off[x.k]; if (d) q[x.k] = x.rel ? q[x.k] * (1 + d / 100) : q[x.k] + d; });
    q.rw = Math.max(q.rw, 1e-4); q.rsh = Math.max(q.rsh, .1); q.a = Math.max(q.a, .05); q.m = Math.max(q.m, 1); q.n = Math.max(q.n, 1);
    if (off.grMin || off.grMax) q.grMax = Math.max(q.grMax, q.grMin + 1);
    CUTS.forEach(function (k) { if (off[k]) q[k] = Math.min(1, Math.max(0, q[k])); });
    return q;
  }

  /* Only the samples that can count: inside the scope, with the logs, and not thrown out as bad hole.
     Thickness comes from the whole well, so sums are the same as P.summary on the whole well. */
  function subset(w, c, scope) {
    var z = scope >= 0 ? w.zones[scope] : null, top = z ? z.top : -Infinity, base = z ? z.base - 1e-6 : Infinity, ps = settings(w), keep = [], i;
    for (i = 0; i < w.depth.length; i++) {
      if (w.depth[i] < top || w.depth[i] > base) continue;
      if (ps[w.pick[i]].bad && w.calc.BAD[i] === 1) continue;
      if ((c.GR && isNaN(c.GR[i]) && ps[w.pick[i]].vshM !== 'nd') || (c.RT && !(c.RT[i] > 0))) continue;
      keep.push(i);
    }
    var n = keep.length, s = { n: n, c: {}, h: new Float64Array(n), pick: new Int16Array(n) };
    ['depth', 'GR', 'RT', 'RHOB', 'NPHI', 'DT'].forEach(function (k) {
      if (!c[k]) return;
      var a = s.c[k] = new Float64Array(n); for (var j = 0; j < n; j++) a[j] = c[k][keep[j]];
    });
    for (i = 0; i < n; i++) { s.h[i] = w.h[keep[i]]; s.pick[i] = w.pick[keep[i]]; }
    return s;
  }

  function compute(P, s, ps) { return P.compute(s.c, function (i) { return ps[s.pick[i]]; }); }
  /* Net pay and hydrocarbon thickness for one set of settings, using the engine as it is. */
  function evaluate(P, s, ps) {
    var t = P.summary(s.c.depth, s.h, compute(P, s, ps), -Infinity, Infinity);
    return { pay: t.pay, hpt: t.hpt };
  }

  /* Net pay as a function of one cutoff. o is compute() at the current settings (cutoffs do not change it).
     Only the settings that dragging would change follow x, so zones with their own value keep it. */
  function sweeper(s, o, w, scope, k) {
    var ps = settings(w), follow = ps.map(function (p, j) { return scope >= 0 ? j === scope + 1 : j === 0 || !(k in w.zones[j - 1].p); });
    var val = o[{ cV: 'VSH', cP: 'PHIE', cS: 'SW' }[k]], at = [];
    /* Keep only the samples that pass the two cutoffs that stay put, so moving x is quick. */
    for (var i = 0; i < s.n; i++) {
      var p = ps[s.pick[i]];
      if ((k === 'cV' || o.VSH[i] <= p.cV) && (k === 'cP' || o.PHIE[i] >= p.cP) && (k === 'cS' || o.SW[i] <= p.cS)) at.push(i);
    }
    return function (x) {
      var pay = 0;
      for (var n = 0; n < at.length; n++) {
        var i = at[n], j = s.pick[i], cut = follow[j] ? x : ps[j][k];
        if (k === 'cP' ? val[i] >= cut : val[i] <= cut) pay += s.h[i];
      }
      return pay;
    };
  }

  /* One input at a time, low and high, everything else as it is now. Sorted by the size of the swing. */
  function tornadoCases(list, ranges) {
    var out = [];
    list.forEach(function (x) { [-1, 1].forEach(function (sign) { var off = {}; off[x.k] = sign * ranges[x.k]; out.push(off); }); });
    return out;
  }
  function tornadoRows(list, results, metric) {
    return list.map(function (x, i) {
      var lo = results[2 * i][metric], hi = results[2 * i + 1][metric];
      return { k: x.k, label: x.label, lo: lo, hi: hi, swing: Math.max(lo, hi) - Math.min(lo, hi) };
    }).sort(function (a, b) { return b.swing - a.swing; });
  }

  /* mulberry32: a small seeded generator, so a run can be repeated. */
  function random(seed) {
    var a = seed >>> 0;
    return function () {
      a = (a + 0x6D2B79F5) >>> 0; var t = a;
      t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }
  /* An offset between -d and +d. Triangular has its peak at 0, the current value. */
  function offset(u, d, shape) {
    if (shape === 'uni') return d * (2 * u - 1);
    return u < .5 ? d * (Math.sqrt(2 * u) - 1) : d * (1 - Math.sqrt(2 * (1 - u)));
  }
  /* All offsets for all runs, drawn independently. */
  function draws(list, ranges, shape, runs, seed) {
    var rnd = random(seed), out = [];
    for (var r = 0; r < runs; r++) { var off = {}; list.forEach(function (x) { off[x.k] = offset(rnd(), ranges[x.k], shape); }); out.push(off); }
    return out;
  }
  /* Oil-industry convention: P90 is the value that 90% of runs reach or beat, so it is the low one. */
  function percentiles(P, values) { return { p90: P.quantile(values, .1), p50: P.quantile(values, .5), p10: P.quantile(values, .9) }; }

  /* Flat or steep: how much net pay moves when the cutoff moves by step either way. */
  function steepness(f, x, step) {
    var now = f(x), move = Math.max(Math.abs(f(Math.max(0, x - step)) - now), Math.abs(f(Math.min(1, x + step)) - now));
    return { now: now, move: move, share: now > 0 ? move / now : NaN, flat: now > 0 ? move <= .05 * now : move === 0 };
  }

  var calc = { RUNS: RUNS, SEED: SEED, inputs: inputs, settings: settings, shifted: shifted, subset: subset, compute: compute, evaluate: evaluate, sweeper: sweeper, tornadoCases: tornadoCases, tornadoRows: tornadoRows, random: random, offset: offset, draws: draws, percentiles: percentiles, steepness: steepness };
  if (typeof module !== 'undefined' && module.exports) { module.exports = calc; return; }

  /* ---------- the page ---------- */
  var tor = { key: '', res: null, timer: 0, job: 0 }, mc = { key: '', res: null, done: 0, running: false, job: 0 }, cache = { key: '', o: null }, open = { r: false, t: false }, show = function () { };

  function ext(w) { return w.ext.sure || {}; }
  function save(w, key, val) { var e = w.ext.sure || (w.ext.sure = {}); if (key === 'r') e.r = Object.assign({}, e.r, val); else e[key] = val; }
  function ranges(w, list) { var r = {}, own = ext(w).r || {}; list.forEach(function (x) { r[x.k] = own[x.k] >= 0 ? own[x.k] : x.d; }); return r; }
  function sum(a) { var s = 0; for (var i = 0; i < a.length; i++) if (a[i] === a[i]) s += a[i] * (i % 97 + 1); return s; }

  /* Everything a result depends on. If key changes, the old result is no longer shown. */
  function context(api) {
    var w = api.well(), scope = api.scope(), ps = settings(w), c = api.logs(w), s = subset(w, c, scope), list = inputs(ps), r = ranges(w, list);
    var data = [s.n, sum(s.h), sum(s.pick)].concat(Object.keys(s.c).map(function (k) { return sum(s.c[k]); }));
    var key = JSON.stringify([w.id, scope, ps, w.zones.map(function (z) { return [z.top, z.base, Object.keys(z.p)]; }), r, data]);
    var noCut = JSON.stringify([data, ps.map(function (p) { return Object.assign({}, p, { cV: 0, cP: 0, cS: 0 }); })]);
    if (cache.key !== noCut) { cache.key = noCut; cache.o = compute(api.P, s, ps); }
    return { line: {}, w: w, scope: scope, ps: ps, s: s, list: list, r: r, key: key, o: cache.o, now: api.P.summary(w.depth, w.h, w.calc, scope >= 0 ? w.zones[scope].top : -Infinity, scope >= 0 ? w.zones[scope].base - 1e-6 : Infinity) };
  }

  /* Runs step(i) for i in 0..n-1 in slices of about 20 ms, so the page stays usable. */
  function chunks(n, step, alive, tick, end) {
    var i = 0;
    (function slice() {
      if (!alive()) return;
      var t = Date.now(); while (i < n && Date.now() - t < 20) step(i++);
      tick(i); if (i < n) setTimeout(slice, 0); else end();
    })();
  }

  function canvas(cv, height) {
    var dpr = window.devicePixelRatio || 1, W = cv.clientWidth, g = cv.getContext('2d');
    cv.style.height = height + 'px'; cv.width = Math.round(W * dpr); cv.height = Math.round(height * dpr); g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, W, height);
    return { g: g, W: W };
  }

  function tornadoChart(cv, rows, base, F, fmt) {
    var row = 36, top = 20, c = canvas(cv, top + rows.length * row + 4), g = c.g, W = c.W;
    var lo = base, hi = base; rows.forEach(function (r) { lo = Math.min(lo, r.lo, r.hi); hi = Math.max(hi, r.lo, r.hi); });
    var pad = (hi - lo) * .04 || 1; lo -= pad; hi += pad;
    function X(v) { return 2 + (W - 4) * (v - lo) / (hi - lo); }
    g.textBaseline = 'middle';
    rows.forEach(function (r, i) {
      var y = top + i * row;
      g.fillStyle = '#17202e'; g.font = '14px ' + F; g.textAlign = 'left'; g.fillText(r.label, 2, y + 8);
      g.fillStyle = '#5a6577'; g.textAlign = 'right'; g.fillText(fmt(r.lo) + ' / ' + fmt(r.hi), W - 2, y + 8);
      [[r.lo, '#aeb8c8'], [r.hi, '#1d2b45']].forEach(function (b) { g.fillStyle = b[1]; var a = X(base), z = X(b[0]); if (Math.abs(z - a) > .2) g.fillRect(Math.min(a, z), y + 18, Math.max(1, Math.abs(z - a)), 11); });
      /* both ends on the same side: keep the shorter bar visible on top */
      if ((r.lo - base) * (r.hi - base) > 0) { var near = Math.abs(r.lo - base) < Math.abs(r.hi - base); g.fillStyle = near ? '#aeb8c8' : '#1d2b45'; var v = near ? r.lo : r.hi; g.fillRect(Math.min(X(base), X(v)), y + 18, Math.abs(X(v) - X(base)), 11); }
    });
    var x = Math.round(X(base)) + .5; g.strokeStyle = '#17202e'; g.lineWidth = 1; g.setLineDash([4, 3]); g.beginPath(); g.moveTo(x, 16); g.lineTo(x, top + rows.length * row); g.stroke(); g.setLineDash([]);
    g.font = '600 13px ' + F; g.fillStyle = '#17202e'; var t = 'now ' + fmt(base), tw = g.measureText(t).width; g.textAlign = 'left'; g.fillText(t, Math.max(2, Math.min(W - tw - 2, x - tw / 2)), 8);
  }

  function draw(box, api) {
    var el = api.el, w = api.well(), P = api.P, D = api.D, u = ' ' + w.unit;
    function add() { [].forEach.call(arguments, function (x) { [].concat(x).forEach(function (y) { if (y) box.append(y); }); }); }
    add(api.heading('Confidence', 'How much can you trust the net pay number? Three checks, from simple to complete.'));
    if (!w.roles.GR || !w.roles.RT || !(w.roles.RHOB || w.roles.NPHI || w.roles.DT)) { add(el('p', { text: 'This needs gamma ray, deep resistivity and a porosity log. Pick them on the Curves page.' })); show = function () { }; return; }
    add(api.scopePicker('Check'));
    var ctx = context(api);
    if (!ctx.s.n) { add(el('p', { text: 'There are no usable samples here: the logs are missing or bad over this whole interval.' })); show = function () { }; return; }
    function ft(v) { return api.dep(v, 1); }

    /* 1. cutoffs */
    add(el('h4', { text: '1. Cutoffs: is the number sensitive to them?' }), el('p', { class: 'plotnote', text: 'Net pay as one cutoff moves and the other two stay. Drag the black line to change the cutoff' + (ctx.scope >= 0 ? ' for ' + w.zones[ctx.scope].name + ' only' : '') + '. "Flat" means 5% or less change, our own rule of thumb.' }));
    var texts = [];
    [['cV', 'Shale volume cutoff', 1, .05, 'Shale volume at most'], ['cP', 'Porosity cutoff', .35, .01, 'Porosity at least'], ['cS', 'Water saturation cutoff', 1, .05, 'Water saturation at most']].forEach(function (q) {
      var k = q[0], step = q[3];
      var plot = api.plot(function () {
        var cur = api.params(ctx.w, ctx.scope)[k], max = Math.min(1, Math.max(q[2], Math.ceil(cur * 12) / 10)), made = ctx.line[k];
        if (!made) { // kept until the next recalculation: this runs on every repaint
          var f = sweeper(ctx.s, ctx.o, ctx.w, ctx.scope, k); made = ctx.line[k] = { pts: [], hi: 0, here: f(cur) };
          for (var i = 0; i <= 120; i++) { var x = max * i / 120, y = f(x); made.pts.push([x, y]); made.hi = Math.max(made.hi, y); }
        }
        var pts = made.pts, here = made.here, hi = made.hi; hi = Math.max(hi, here) * 1.08 || 1;
        return {
          x: { min: 0, max: max, label: q[4] + ' (v/v)' }, y: { min: 0, max: hi, label: 'Net pay (' + w.unit + ')' },
          over: function (g, X, Y) {
            g.strokeStyle = '#147a14'; g.lineWidth = 2; g.beginPath(); pts.forEach(function (p, i) { g[i ? 'lineTo' : 'moveTo'](X(p[0]), Y(p[1])); }); g.stroke();
            g.beginPath(); g.arc(X(cur), Y(here), 4.5, 0, 7); g.fillStyle = '#147a14'; g.fill();
          },
          handles: [{ axis: 'x', v: cur, color: '#17202e', label: String(+cur.toFixed(3)), set: function (v) { var x = +v.toFixed(k === 'cP' ? 3 : 2); if (ctx.scope >= 0) w.zones[ctx.scope].p[k] = x; else w.p[k] = x; } }]
        };
      });
      plot.querySelector('canvas').style.height = '180px';
      var say = el('p'), own = ctx.scope < 0 ? w.zones.filter(function (z) { return k in z.p; }).map(function (z) { return z.name; }) : [];
      add(el('h4', { text: q[1] }), plot, say, own.length ? el('p', { class: 'plotnote', text: own.join(', ') + ' has its own value and does not move with this line.' }) : null);
      texts.push(function () {
        var s = steepness(sweeper(ctx.s, ctx.o, ctx.w, ctx.scope, k), api.params(ctx.w, ctx.scope)[k], step);
        say.textContent = s.now > 0 ? (s.flat ? 'Flat here: ' : 'Steep here: ') + 'moving it by ' + step + ' changes net pay by up to ' + ft(s.move) + u + ' (' + Math.round(100 * s.share) + '% of ' + ft(s.now) + u + ').' : s.move > 0 ? 'No pay now, but moving it by ' + step + ' gives up to ' + ft(s.move) + u + '.' : 'No pay now, and moving it by ' + step + ' does not change that.';
      });
    });

    /* 2. tornado */
    var metric = ext(w).metric === 'hpt' ? 'hpt' : 'pay';
    function name() { return metric === 'hpt' ? 'hydrocarbon thickness' : 'net pay'; }
    function fmt(v) { return api.dep(v, metric === 'hpt' ? 2 : 1); }
    add(el('h4', { text: '2. What matters most' }), el('p', { class: 'plotnote', text: 'One input at a time is set low, then high, with everything else as it is now. The longest bar is the input worth checking first. Light bar: input lowered. Dark bar: input raised. Numbers are low / high results.' }));
    add(api.choose('Show', [['pay', 'Net pay'], ['hpt', 'HC thickness']], metric, function (v) { metric = v; save(w, 'metric', v); api.commit(); show(); }));
    add(el('p', { class: 'plotnote', text: 'HC (hydrocarbon) thickness is pay × porosity × (1 − Sw): the thickness of oil or gas alone.' }));
    var tcv = el('canvas', { class: 'plot', role: 'img', 'aria-label': 'Tornado chart' }), tsay = el('p'), tnote = el('p', { class: 'plotnote' });
    tcv.style.cursor = 'default'; add(tcv, tsay, tnote);

    var rbox = el('details', { class: 'more', open: open.r, ontoggle: function () { open.r = this.open; } }, [el('summary', { text: 'Ranges (assumptions, change them)' }), el('p', { class: 'plotnote', text: 'These are starting guesses, not measurements of your well. Use what you can defend: the spread of your Rw picks, core m and n, and so on. Each is plus or minus. 0 holds that input fixed. Zones with their own settings are shifted by the same amount.' })]);
    ctx.list.forEach(function (x) {
      var i = api.numIn(ctx.r[x.k], x.d / 4 || .01, function (v) { if (v < 0 || (x.rel && v >= 100)) { i.setAttribute('aria-invalid', 'true'); return; } var o = {}; o[x.k] = v; save(w, 'r', o); show(); });
      rbox.append(api.field(x.label, '±', el('div', { class: 'num' }, [i, x.unit])));
    });
    rbox.append(el('div', { class: 'row' }, api.button('Back to the starting ranges', function () { if (w.ext.sure) delete w.ext.sure.r; api.commit(); api.redraw(); })));
    var tbox = el('div'), tdet = el('details', { class: 'more', open: open.t, ontoggle: function () { open.t = this.open; } }, [el('summary', { text: 'The numbers behind the chart' }), tbox]);
    add(rbox, tdet);

    /* 3. Monte Carlo */
    var shape = ext(w).dist === 'uni' ? 'uni' : 'tri';
    add(el('h4', { text: '3. Range of outcomes (Monte Carlo)' }), el('p', { class: 'plotnote', text: 'All inputs are changed at once, ' + RUNS + ' times, each picked at random inside its range above. Triangular: values near the current one come up more often. Uniform: every value in the range is equally likely.' }));
    add(api.choose('Picked', [['tri', 'Triangular'], ['uni', 'Uniform']], shape, function (v) { shape = v; save(w, 'dist', v); api.commit(); show(); }));
    var go = api.button('Run ' + RUNS + ' times', start, 'b main'), msay = el('p', { role: 'status' }), mcv = el('canvas', { class: 'plot', role: 'img', 'aria-label': 'Histogram of the Monte Carlo runs' }), mres = el('div');
    mcv.style.cursor = 'default'; mcv.style.height = '200px';
    add(el('div', { class: 'row' }, go), msay, mcv, mres);
    add(el('p', { class: 'plotnote', text: 'P90 means 90% of runs are at least this much (the careful figure). P50 is the middle. P10 means only 10% of runs reach it (the hopeful figure).' }),
      el('h4', { text: 'When not to trust this' }),
      el('p', { class: 'plotnote', text: 'The inputs are treated as independent, but in real rock some move together (a and m, for example). The result is only as good as the ranges. It does not include errors in the logs, depth or zone picks, the choice of method, or anything else not listed above. A narrow range does not prove the number is right.' }));

    function mcKey() { return ctx.key + shape; }
    function start() {
      var c = ctx, key = mcKey(), list = draws(c.list, c.r, shape, RUNS, SEED), res = [], job = ++mc.job;
      mc.key = key; mc.well = c.w.id; mc.res = null; mc.done = 0; mc.running = true; show();
      chunks(RUNS, function (i) { res.push(evaluate(P, c.s, c.ps.map(function (p) { return shifted(p, c.list, list[i]); }))); },
        function () { return job === mc.job; }, function (i) { mc.done = i; paintMc(); },
        function () { mc.running = false; mc.res = res; paintMc(); });
    }

    function paintMc() { if (show.paintMc) show.paintMc(); }
    function mine() {
      if (!mcv.isConnected) return;
      var current = mc.key === mcKey();
      if (mc.running && !current) { mc.job++; mc.running = false; } // settings changed under a running job
      go.disabled = mc.running;
      mcv.hidden = !(current && mc.res); mres.textContent = '';
      if (mc.running) { msay.textContent = 'Running: ' + mc.done + ' of ' + RUNS + '.'; return; }
      if (!current || !mc.res) { msay.textContent = mc.key && mc.well === w.id ? 'Settings, ranges or the zone changed since the last run, so it is no longer shown. Run again.' : 'Not run yet.'; return; }
      var v = mc.res.map(function (r) { return r[metric]; }), q = percentiles(P, v), now = ctx.now[metric], lo = Math.min(now, P.quantile(v, 0)), hi = Math.max(now, P.quantile(v, 1)), pad = (hi - lo) * .04 || 1;
      var atLeast = v.filter(function (x) { return x >= now - 1e-9; }).length;
      msay.textContent = 'With these ranges, ' + name() + ' is at least ' + fmt(q.p90) + u + ' in 90% of runs. The middle is ' + fmt(q.p50) + '. Only 10% reach ' + fmt(q.p10) + '.';
      D.plot(mcv, {
        x: { min: lo - pad, max: hi + pad, label: (metric === 'hpt' ? 'Hydrocarbon thickness' : 'Net pay') + ' (' + w.unit + ')' }, y: { min: 0, max: 1, label: 'Number of runs' }, hist: v, binColor: function () { return '#8b95a6'; },
        over: function (g, X, Y, F) {
          [['P90', q.p90, 0], ['P50', q.p50, 18], ['P10', q.p10, 36]].forEach(function (m) {
            var x = X(m[1]); g.strokeStyle = '#17202e'; g.lineWidth = 1.5; g.beginPath(); g.moveTo(x, Y(0)); g.lineTo(x, Y(1)); g.stroke();
            g.font = '600 13px ' + F; var t = m[0], tw = g.measureText(t).width + 8, lx = m[2] === 36 ? x : x - tw; if (m[2] === 18) lx = x - tw / 2;
            lx = Math.max(X(lo - pad), Math.min(X(hi + pad) - tw, lx)); g.fillStyle = '#17202e'; g.fillRect(lx, Y(1) + m[2] + 1, tw, 17); g.fillStyle = '#fff'; g.textAlign = 'left'; g.textBaseline = 'middle'; g.fillText(t, lx + 4, Y(1) + m[2] + 10);
          });
        }
      });
      mres.append(el('table', {}, [el('thead', {}, el('tr', {}, ['', 'P90', 'P50', 'P10', 'Now'].map(function (t) { return el('th', { text: t }); }))), el('tbody', {}, [['pay', 'Net pay (' + w.unit + ')', 1], ['hpt', 'Hydrocarbon (' + w.unit + ')', 2]].map(function (m) { var p = percentiles(P, mc.res.map(function (r) { return r[m[0]]; })); return el('tr', {}, [el('td', { text: m[1] })].concat([p.p90, p.p50, p.p10, ctx.now[m[0]]].map(function (x) { return el('td', { text: api.dep(x, m[2]) }); }))); }))]),
        el('p', { class: 'plotnote', text: Math.round(100 * atLeast / v.length) + '% of runs give at least your current ' + fmt(now) + u + '.' }));
    }

    function paintTornado() {
      if (!tcv.isConnected) return;
      var ready = tor.key === ctx.key && tor.res;
      tcv.hidden = !ready; tbox.textContent = ''; tnote.textContent = '';
      if (!ready) { tsay.textContent = 'Calculating…'; return; }
      var rows = tornadoRows(ctx.list, tor.res, metric), base = ctx.now[metric], moving = rows.filter(function (r) { return r.swing > 1e-9; }), still = rows.filter(function (r) { return !(r.swing > 1e-9); });
      if (!moving.length) { tcv.hidden = true; tsay.textContent = 'None of these ranges changes ' + name() + '.'; return; }
      var shown = moving.slice(0, 8).map(function (r) { var x = ctx.list.filter(function (q) { return q.k === r.k; })[0]; return { label: r.label + ' ±' + ctx.r[r.k] + (x.rel ? '%' : ''), lo: r.lo, hi: r.hi }; });
      tornadoChart(tcv, shown, base, D.FONT, fmt);
      tsay.textContent = 'Biggest effect: ' + moving[0].label + '. ' + name().charAt(0).toUpperCase() + name().slice(1) + ' runs from ' + fmt(Math.min(moving[0].lo, moving[0].hi)) + ' to ' + fmt(Math.max(moving[0].lo, moving[0].hi)) + u + ' over its range.';
      tnote.textContent = (moving.length > 8 ? 'Top 8 shown. ' : '') + (still.length ? 'No effect here: ' + still.map(function (r) { return r.label; }).join(', ') + '.' : '');
      var own = api.params(w, ctx.scope);
      tbox.append(el('table', {}, [el('thead', {}, el('tr', {}, ['Input', 'Low', 'High', 'Result low', 'Result high'].map(function (t) { return el('th', { text: t }); }))), el('tbody', {}, rows.map(function (r) {
        var x = ctx.list.filter(function (q) { return q.k === r.k; })[0], a = {}, b = {}; a[x.k] = -ctx.r[x.k]; b[x.k] = ctx.r[x.k];
        function val(o) { return String(+shifted(own, ctx.list, o)[x.k].toPrecision(4)); }
        return el('tr', {}, [el('td', { text: r.label }), el('td', { text: val(a) }), el('td', { text: val(b) }), el('td', { text: fmt(r.lo) }), el('td', { text: fmt(r.hi) })]);
      }))]));
    }

    function runTornado() {
      if (tor.key === ctx.key) return;
      var c = ctx, job = ++tor.job, cases = tornadoCases(c.list, c.r), res = [];
      tor.key = c.key; tor.res = null; clearTimeout(tor.timer);
      tor.timer = setTimeout(function () { // wait until a slider or a typed number settles
        chunks(cases.length, function (i) { res.push(evaluate(P, c.s, c.ps.map(function (p) { return shifted(p, c.list, cases[i]); }))); },
          function () { return job === tor.job; }, function () { }, function () { tor.res = res; if (show.paintTornado) show.paintTornado(); });
      }, 120);
    }

    show = function () { if (api.well() !== w || !box.isConnected) return; ctx = context(api); texts.forEach(function (f) { f(); }); runTornado(); paintTornado(); mine(); };
    show.paintTornado = paintTornado; show.paintMc = mine;
    api.onUpdate(function () { show(); });
    show();
  }

  window.OHPages = window.OHPages || {};
  window.OHPages.sure = { label: 'Confidence', draw: draw };
})();
