/* The petrophysics. Pure functions on arrays, no DOM, so every number can be tested. */
(function (root) {
  'use strict';
  var ROCKS = {
    sandstone: { rhoMa: 2.65, nMa: -.04, dtMa: 55.5 },
    limestone: { rhoMa: 2.71, nMa: 0, dtMa: 47.5 },
    dolomite: { rhoMa: 2.87, nMa: .04, dtMa: 43.5 }
  };
  var VSH = {
    linear: { label: 'Linear', text: 'Vsh = I', f: function (i) { return i; } },
    tertiary: { label: 'Larionov, young rock', text: 'Vsh = 0.083 (2^(3.7 I) − 1)', f: function (i) { return .083 * (Math.pow(2, 3.7 * i) - 1); } },
    older: { label: 'Larionov, older rock', text: 'Vsh = 0.33 (2^(2 I) − 1)', f: function (i) { return .33 * (Math.pow(2, 2 * i) - 1); } },
    clavier: { label: 'Clavier', text: 'Vsh = 1.7 − √(3.38 − (I + 0.7)²)', f: function (i) { return 1.7 - Math.sqrt(3.38 - (i + .7) * (i + .7)); } },
    steiber: { label: 'Steiber', text: 'Vsh = I / (3 − 2 I)', f: function (i) { return i / (3 - 2 * i); } },
    nd: { label: 'Neutron and density', text: 'Vsh = (PHIN − PHID) / (PHIN shale − PHID shale)', nd: true, f: function (i) { return i; } }
  };
  var POR = { nd: 'Density and neutron, mean', gas: 'Density and neutron, gas', density: 'Density only', neutron: 'Neutron only', wyllie: 'Sonic, Wyllie', rhg: 'Sonic, Raymer' };
  var SW = { archie: 'Archie', simandoux: 'Simandoux', indonesia: 'Indonesia' };
  var PERM = { timur: { label: 'Timur', a: 8581, b: 4.4, c: 2 }, tixier: { label: 'Tixier', a: 62500, b: 6, c: 2 }, core: { label: 'Fit to core' } };

  function clip(v, a, b) { return v < a ? a : v > b ? b : v; }
  function finite(a) { return Float64Array.from(a).filter(function (v) { return isFinite(v); }).sort(); }
  function quantile(a, q) {
    var s = finite(a); if (!s.length) return NaN;
    var p = (s.length - 1) * q, lo = Math.floor(p), hi = Math.ceil(p);
    return s[lo] + (s[hi] - s[lo]) * (p - lo);
  }
  /* Thickness each sample stands for: half way to its neighbours, never across a gap. */
  function thickness(depth) {
    var n = depth.length, d = [], out = new Float64Array(n), i;
    for (i = 1; i < n; i++) d.push(depth[i] - depth[i - 1]);
    var st = quantile(d, .5);
    for (i = 0; i < n; i++) out[i] = (i ? Math.min(depth[i] - depth[i - 1], 1.5 * st) / 2 : 0) + (i < n - 1 ? Math.min(depth[i + 1] - depth[i], 1.5 * st) / 2 : 0);
    return out;
  }

  function setRock(p, rock) { p.rock = rock; Object.keys(ROCKS[rock]).forEach(function (k) { p[k] = ROCKS[rock][k]; }); return p; }

  /* First settings for a new well. GR limits are the 5th and 95th percentile; Rw is refined by firstRw. */
  function defaults(c) {
    var p = {
      grMin: c.GR ? +quantile(c.GR, .05).toFixed(1) : 20, grMax: c.GR ? +quantile(c.GR, .95).toFixed(1) : 120, vshM: 'linear',
      porM: c.RHOB && c.NPHI ? 'nd' : c.RHOB ? 'density' : c.NPHI ? 'neutron' : 'wyllie',
      rhoF: 1, dtF: 189, rhoSh: 2.5, nSh: .3, dtSh: 100, rhoDry: 2.78,
      swM: 'archie', rw: .1, a: 1, m: 2, n: 2, rsh: 5, kM: 'timur', coreA: null, coreB: null,
      cV: .4, cP: .08, cS: .6, bad: 0, badIn: 2, minH: 0
    };
    return setRock(p, 'sandstone');
  }

  function shalePorosity(p) { return p.porM === 'wyllie' || p.porM === 'rhg' ? 0 : (p.rhoDry - p.rhoSh) / (p.rhoDry - p.rhoF); }
  function sonicPor(dt, p, m) { return m === 'rhg' ? .67 * (dt - p.dtMa) / dt : (dt - p.dtMa) / (p.dtF - p.dtMa); }

  function saturation(rt, phi, v, p) {
    if (!(rt > 0) || isNaN(phi) || isNaN(v)) return NaN;
    if (phi <= 0) return 1;
    var ph = Math.pow(phi, p.m), s;
    if (p.swM === 'simandoux') { // quadratic form, n = 2
      var g = v / p.rsh; s = p.a * p.rw / (2 * ph) * (Math.sqrt(g * g + 4 * ph / (p.a * p.rw * rt)) - g);
    } else if (p.swM === 'indonesia') {
      s = Math.pow(1 / Math.sqrt(rt) / (Math.pow(v, 1 - v / 2) / Math.sqrt(p.rsh) + Math.sqrt(ph / (p.a * p.rw))), 2 / p.n);
    } else s = Math.pow(p.a * p.rw / (ph * rt), 1 / p.n);
    return clip(s, 0, 1);
  }
  function permeability(phi, sw, p) {
    if (isNaN(phi)) return NaN;
    if (p.kM === 'core') return p.coreA === null ? NaN : Math.pow(10, p.coreA * phi + p.coreB);
    var e = PERM[p.kM]; return isNaN(sw) || sw <= 0 ? NaN : e.a * Math.pow(phi, e.b) / Math.pow(sw, e.c);
  }

  /* Every sample from raw logs to pay. at(i) gives the settings for sample i, so zones can differ. */
  function compute(c, at) {
    var n = c.depth.length, names = ['VSH', 'PHID', 'PHIN', 'PHIS', 'PHIT', 'PHIE', 'SW', 'BVW', 'PERM', 'RWA', 'RO', 'RES', 'PAY', 'BAD'], o = {};
    names.forEach(function (k) { o[k] = new Float64Array(n).fill(NaN); });
    function g(k, i) { return c[k] ? c[k][i] : NaN; }
    var drMid = c.DRHO ? quantile(c.DRHO, .5) : 0; // some files carry a constant offset in DRHO
    // curves already worked out in another program, used only when the raw log for that step is missing
    // or when the setting vF or pF is 'file'
    var noV = c.VSHF && !c.GR, noP = c.PHIF && !c.RHOB && !c.NPHI && !c.DT, useS = c.SWF && !c.RT;
    for (var i = 0; i < n; i++) {
      var p = at(i), gr = g('GR', i), rb = g('RHOB', i), nn = g('NPHI', i), dt = g('DT', i), rt = g('RT', i);
      var ig = clip((gr - p.grMin) / (p.grMax - p.grMin), 0, 1), v = NaN;
      var d = o.PHID[i] = (p.rhoMa - rb) / (p.rhoMa - p.rhoF), q = o.PHIN[i] = nn - p.nMa, s = o.PHIS[i] = sonicPor(dt, p, p.porM), dSh = (p.rhoMa - p.rhoSh) / (p.rhoMa - p.rhoF);
      if (VSH[p.vshM].nd) { if (!isNaN(q - d)) v = clip((q - d) / (p.nSh - dSh), 0, 1); } else if (!isNaN(gr)) v = clip(VSH[p.vshM].f(ig), 0, 1);
      if (noV || c.VSHF && p.vF === 'file') v = isNaN(c.VSHF[i]) ? NaN : clip(c.VSHF[i], 0, 1);
      o.VSH[i] = v;
      var dc = d - v * dSh, qc = q - v * p.nSh, sc = s - v * sonicPor(p.dtSh, p, p.porM), phi;
      if (p.porM === 'nd') phi = (dc + qc) / 2;
      else if (p.porM === 'gas') phi = Math.sqrt((Math.max(dc, 0) * Math.max(dc, 0) + Math.max(qc, 0) * Math.max(qc, 0)) / 2);
      else phi = p.porM === 'density' ? dc : p.porM === 'neutron' ? qc : sc;
      if (noP || c.PHIF && p.pF === 'file') phi = c.PHIF[i];
      phi = isNaN(phi) ? NaN : clip(phi, 0, 1);
      o.PHIE[i] = phi; o.PHIT[i] = clip(phi + v * shalePorosity(p), 0, 1);
      o.RWA[i] = rt > 0 ? Math.pow(o.PHIT[i], p.m) * rt / p.a : NaN;
      o.RO[i] = phi > .01 ? p.a * p.rw / Math.pow(phi, p.m) : NaN;
      var sw = o.SW[i] = useS ? (isNaN(c.SWF[i]) ? NaN : clip(c.SWF[i], 0, 1)) : saturation(rt, phi, v, p); o.BVW[i] = phi * sw; o.PERM[i] = permeability(phi, sw, p);
      var cal = g('CALI', i), bs = g('BS', i), dr = g('DRHO', i);
      o.BAD[i] = (cal - bs > p.badIn || Math.abs(dr - drMid) > .15) ? 1 : 0;
      var ok = v <= p.cV && phi >= p.cP && !(p.bad && o.BAD[i]);
      o.RES[i] = isNaN(v) || isNaN(phi) ? NaN : ok ? 1 : 0;
      o.PAY[i] = isNaN(o.RES[i]) || isNaN(sw) ? NaN : ok && sw <= p.cS ? 1 : 0;
    }
    return o;
  }

  /* Pay intervals. Gaps up to `gap` are bridged; intervals thinner than minH are dropped. */
  function intervals(depth, h, o, gap, minH) {
    var out = [], cur = null, i;
    for (i = 0; i < depth.length; i++) {
      if (o.PAY[i] !== 1) continue;
      if (cur && depth[i] - depth[cur.i1] <= gap + 1.6 * (h[i] + h[cur.i1]) / 2) cur.i1 = i; else out.push(cur = { i0: i, i1: i });
    }
    return out.map(function (r) { var s = summary(depth, h, o, depth[r.i0] - 1e-9, depth[r.i1] + 1e-9); s.top = depth[r.i0] - h[r.i0] / 2; s.base = depth[r.i1] + h[r.i1] / 2; s.i0 = r.i0; s.i1 = r.i1; return s; })
      .filter(function (s) { return s.pay >= minH && s.pay > 0; });
  }

  function summary(depth, h, o, top, base) {
    var r = { top: top, base: base, gross: 0, net: 0, pay: 0, hpt: 0, kh: 0 }, a = { v: 0, p: 0, pv: 0, w: 0, rp: 0 };
    for (var i = 0; i < depth.length; i++) {
      if (depth[i] < top || depth[i] > base) continue;
      r.gross += h[i];
      if (o.RES[i] === 1) { r.net += h[i]; a.rp += o.PHIE[i] * h[i]; }
      if (o.PAY[i] === 1) { r.pay += h[i]; a.p += o.PHIE[i] * h[i]; a.v += o.VSH[i] * h[i]; a.w += o.SW[i] * o.PHIE[i] * h[i]; if (o.PERM[i] > 0) r.kh += o.PERM[i] * h[i]; }
    }
    r.ng = r.gross ? r.net / r.gross : 0; r.netPhi = r.net ? a.rp / r.net : NaN;
    r.phi = r.pay ? a.p / r.pay : NaN; r.vsh = r.pay ? a.v / r.pay : NaN; r.sw = a.p ? a.w / a.p : NaN; r.hpt = a.p - a.w;
    return r;
  }

  /* Rw from a water zone: with Sw = 1, Archie gives Rw = phi^m Rt / a. The middle value ignores outliers. */
  function snapRw(depth, o, top, base) {
    var v = [], i; for (i = 0; i < depth.length; i++) if (depth[i] >= top && depth[i] <= base && isFinite(o.RWA[i]) && o.RWA[i] > 0) v.push(o.RWA[i]);
    return { rw: quantile(v, .5), n: v.length };
  }
  /* A starting Rw when no water zone is picked: the low end of apparent Rw in clean, porous rock. */
  function firstRw(o) { var v = []; for (var i = 0; i < o.RWA.length; i++) if (o.VSH[i] < .3 && o.PHIE[i] > .1 && o.RWA[i] > 0) v.push(o.RWA[i]); return v.length > 20 ? +quantile(v, .1).toPrecision(3) : .1; }
  function shaleRt(c, o) { var v = []; for (var i = 0; i < o.VSH.length; i++) if (o.VSH[i] > .8 && c.RT && c.RT[i] > 0) v.push(c.RT[i]); return v.length > 10 ? +quantile(v, .5).toPrecision(3) : 5; }

  function toF(cel) { return cel * 1.8 + 32; }
  function arps(rw, t1, t2) { return rw * (toF(t1) + 6.77) / (toF(t2) + 6.77); }
  function salinityRw(ppm, t) { return arps(.0123 + 3647.5 / Math.pow(ppm, .955), (75 - 32) / 1.8, t); }

  function sampleAt(depth, a, d) {
    var lo = 0, hi = depth.length - 1; if (d < depth[0] || d > depth[hi]) return NaN;
    while (hi - lo > 1) { var m = (lo + hi) >> 1; if (depth[m] <= d) lo = m; else hi = m; }
    return a[lo] + (a[hi] - a[lo]) * (d - depth[lo]) / (depth[hi] - depth[lo]);
  }
  function compare(x, y) { // y measured against x reference
    var n = 0, sx = 0, sy = 0, xx = 0, yy = 0, xy = 0, e = 0;
    for (var i = 0; i < x.length; i++) if (isFinite(x[i]) && isFinite(y[i])) { n++; sx += x[i]; sy += y[i]; xx += x[i] * x[i]; yy += y[i] * y[i]; xy += x[i] * y[i]; e += (y[i] - x[i]) * (y[i] - x[i]); }
    if (n < 3) return null;
    var cxy = xy - sx * sy / n, cxx = xx - sx * sx / n, cyy = yy - sy * sy / n, b = cxy / cxx;
    return { n: n, r2: cxy * cxy / (cxx * cyy), bias: (sy - sx) / n, rmse: Math.sqrt(e / n), slope: b, cut: (sy - b * sx) / n };
  }

  /* Flow units (Amaefule 1993): group core plugs by log FZI. The split is the exact best one, not a random start. */
  function flowUnits(core, k) {
    var s = core.filter(function (r) { return r.k > 0 && r.por > 0 && r.por < 1; }).map(function (r) { var rqi = .0314 * Math.sqrt(r.k / r.por), pz = r.por / (1 - r.por); return { r: r, rqi: rqi, pz: pz, fzi: rqi / pz }; }).sort(function (a, b) { return a.fzi - b.fzi; });
    var n = s.length; if (n < k) return null;
    var y = s.map(function (r) { return Math.log10(r.fzi); }), c1 = [0], c2 = [0], i, j, g;
    y.forEach(function (v, i) { c1.push(c1[i] + v); c2.push(c2[i] + v * v); });
    function cost(a, b) { var q = c1[b] - c1[a]; return c2[b] - c2[a] - q * q / (b - a); }
    var best = [new Float64Array(n + 1).fill(Infinity)], from = []; best[0][0] = 0;
    for (g = 1; g <= k; g++) { best.push(new Float64Array(n + 1).fill(Infinity)); from[g] = []; for (j = g; j <= n; j++) for (i = g - 1; i < j; i++) { var t = best[g - 1][i] + cost(i, j); if (t < best[g][j]) { best[g][j] = t; from[g][j] = i; } } }
    var groups = [], e = n; for (g = k; g > 0; g--) { groups.unshift(s.slice(from[g][e], e)); e = from[g][e]; }
    groups.forEach(function (gr, u) { gr.forEach(function (r) { r.unit = u + 1; }); });
    return { plugs: s, groups: groups.map(function (gr, u) { var m = gr.reduce(function (a, r) { return a + Math.log10(r.fzi); }, 0) / gr.length; return { unit: u + 1, n: gr.length, fzi: Math.pow(10, m), lo: gr[0].fzi, hi: gr[gr.length - 1].fzi, por: gr.reduce(function (a, r) { return a + r.r.por; }, 0) / gr.length }; }) };
  }

  /* Log calculator: a small formula language on whole curves. Never uses eval. */
  function formula(text, lookup, n) {
    var re = /\s*(\[[^\]]+\]|\d*\.?\d+(?:e[-+]?\d+)?|[A-Za-z_][\w:]*|<=|>=|==|!=|[-+*\/^(),<>])/iy, tok = [], pos = 0, m;
    while (pos < text.length) { if (!text.slice(pos).trim()) break; re.lastIndex = pos; m = re.exec(text); if (!m) throw new Error('I can’t read “' + text.slice(pos).trim().slice(0, 12) + '”.'); tok.push(m[1]); pos = re.lastIndex; }
    if (!tok.length) throw new Error('Write a formula first.');
    var i = 0;
    function isA(x) { return typeof x === 'object'; }
    function map(f) { var a = [].slice.call(arguments, 1); if (!a.some(isA)) return f.apply(null, a); var out = new Float64Array(n), v = []; for (var k = 0; k < n; k++) { for (var j = 0; j < a.length; j++) v[j] = isA(a[j]) ? a[j][k] : a[j]; out[k] = v.some(isNaN) && f !== pick ? NaN : f.apply(null, v); } return out; }
    function pick(c, a, b) { return isNaN(c) ? NaN : c ? a : b; }
    function smooth(a, w) { if (!isA(a)) return a; var half = Math.max(0, Math.round(w) - 1) >> 1; return a.map(function (_, k) { var s = 0, c = 0; for (var j = Math.max(0, k - half); j <= Math.min(n - 1, k + half); j++) if (!isNaN(a[j])) { s += a[j]; c++; } return c && !isNaN(a[k]) ? s / c : NaN; }); }
    var F = { sqrt: [1, Math.sqrt], log: [1, Math.log10], ln: [1, Math.log], exp: [1, Math.exp], abs: [1, Math.abs], min: [2, Math.min], max: [2, Math.max] };
    function eat(t) { if (tok[i] !== t) throw new Error(tok[i] ? 'I expected “' + t + '” before “' + tok[i] + '”.' : 'The formula stops too early.'); i++; }
    function cmp() { var a = add(); while (/^(<|>|<=|>=|==|!=)$/.test(tok[i] || '')) { var o = tok[i++], b = add(); a = map({ '<': function (x, y) { return +(x < y); }, '>': function (x, y) { return +(x > y); }, '<=': function (x, y) { return +(x <= y); }, '>=': function (x, y) { return +(x >= y); }, '==': function (x, y) { return +(x === y); }, '!=': function (x, y) { return +(x !== y); } }[o], a, b); } return a; }
    function add() { var a = mul(); while (tok[i] === '+' || tok[i] === '-') { var o = tok[i++], b = mul(); a = map(o === '+' ? function (x, y) { return x + y; } : function (x, y) { return x - y; }, a, b); } return a; }
    function mul() { var a = neg(); while (tok[i] === '*' || tok[i] === '/') { var o = tok[i++], b = neg(); a = map(o === '*' ? function (x, y) { return x * y; } : function (x, y) { return x / y; }, a, b); } return a; }
    function neg() { if (tok[i] === '-') { i++; return map(function (x) { return -x; }, neg()); } if (tok[i] === '+') i++; return pow(); }
    function pow() { var a = atom(); if (tok[i] === '^') { i++; return map(Math.pow, a, neg()); } return a; }
    function atom() {
      var t = tok[i++], a, low;
      if (t === undefined) throw new Error('The formula stops too early.');
      if (t === '(') { a = cmp(); eat(')'); return a; }
      if (/^[\d.]/.test(t)) return parseFloat(t);
      if (!/^[A-Za-z_\[]/.test(t)) throw new Error('“' + t + '” is in the wrong place.');
      if (tok[i] === '(') {
        low = t.toLowerCase(); i++; var args = [cmp()]; while (tok[i] === ',') { i++; args.push(cmp()); } eat(')');
        var need = low === 'if' ? 3 : low === 'smooth' ? 2 : F[low] ? F[low][0] : 0;
        if (!need) throw new Error('There is no function called ' + t + '.');
        if (args.length !== need) throw new Error(t + ' needs ' + need + ' value' + (need > 1 ? 's' : '') + '.');
        return low === 'if' ? map(pick, args[0], args[1], args[2]) : low === 'smooth' ? smooth(args[0], args[1]) : map.apply(null, [F[low][1]].concat(args));
      }
      a = lookup(t.replace(/^\[|\]$/g, '')); if (!a) throw new Error('This well has no curve called ' + t.replace(/^\[|\]$/g, '') + '.');
      return a;
    }
    var r = cmp(); if (i < tok.length) throw new Error('“' + tok[i] + '” is in the wrong place.');
    r = isA(r) ? r : new Float64Array(n).fill(r);
    return r.map(function (v) { return isFinite(v) ? v : NaN; });
  }

  var api = { ROCKS: ROCKS, VSH: VSH, POR: POR, SW: SW, PERM: PERM, quantile: quantile, thickness: thickness, setRock: setRock, defaults: defaults, compute: compute, intervals: intervals, summary: summary, snapRw: snapRw, firstRw: firstRw, shaleRt: shaleRt, arps: arps, salinityRw: salinityRw, sampleAt: sampleAt, compare: compare, flowUnits: flowUnits, formula: formula, shalePorosity: shalePorosity, sonicPor: sonicPor, saturation: saturation, permeability: permeability };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.OHPetro = api;
})(typeof window === 'undefined' ? globalThis : window);
