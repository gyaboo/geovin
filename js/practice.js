/* A practice field made by a formula: layered earth, a dome, faults, a fluid contact, wells and a seismic volume.
   Nothing here is a real place. Because the earth is made up, every answer is known and work can be marked. No DOM. */
(function (root) {
  'use strict';
  var node = typeof module !== 'undefined' && module.exports;
  var S = node ? require('./segy.js') : root.OHSegy, L = node ? require('./las.js') : root.OHLas;

  var NIL = 120, NXL = 160, BIN = 25, DT = 4, NS = 501, KB = 25, FREQ = 30, FINE = 5, IL0 = 1001, XL0 = 2001;
  var RAD = Math.PI / 180, C = Math.cos(20 * RAD), Sn = Math.sin(20 * RAD), OX = 500000, OY = 9200000;
  var G = { c: [OX, OY], ux: [BIN * C, BIN * Sn], ui: [-BIN * Sn, BIN * C] };
  var LEVELS = { 1: 'Starter', 2: 'Standard', 3: 'Hard' };
  var ABOUT = { 1: 'One fault and little noise.', 2: 'Two faults and more noise.', 3: 'Two faults, a buried channel that can mislead you, and much noise.' };
  var NOISE = { 1: .005, 2: .012, 3: .02 };
  var BO = 1.2, BG = .006, ZREF = 1300; // formation volume factors are assumptions, stated in the brief

  function rng(seed) { // mulberry32
    var a = seed >>> 0;
    return function () { a = a + 0x6D2B79F5 | 0; var t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; };
  }
  function gauss(r) { return Math.sqrt(-2 * Math.log(r() || 1e-12)) * Math.cos(2 * Math.PI * r()); }
  function xyOf(u, v) { return [OX + u * C - v * Sn, OY + u * Sn + v * C]; } // u runs along crosslines, v along inlines
  function uvOf(x, y) { var dx = x - OX, dy = y - OY; return [dx * C + dy * Sn, -dx * Sn + dy * C]; }
  function ricker(ms) { var a = Math.PI * FREQ * ms / 1000; a *= a; return (1 - 2 * a) * Math.exp(-a); }

  /* ---------- the earth ---------- */
  /* Layers from the top down. s is the depth of the layer top before folding and faulting. */
  function stack(r, m) {
    var out = [{ s: 0, v: 1650, rho: 2.05, kind: 'shale' }], s = 110;
    function bed(to) { while (s < to - 12) { var v = (1750 + .85 * s) * (1 + .045 * gauss(r)); out.push({ s: s, v: v, rho: .31 * Math.pow(v, .25) + .2 + .025 * gauss(r), kind: 'shale' }); s = Math.min(to, s + 18 + 40 * r()); } s = to; }
    function unit(to, v, rho, kind, extra) { out.push(Object.assign({ s: s, v: v, rho: rho, kind: kind }, extra)); s = to; }
    bed(800); unit(835, 3350, 2.5, 'lime', { name: 'lime' });
    if (m.channel) { bed(950); unit(950.001, 2380, 2.18, 'channel'); s = 950; unit(1000, 2560, 2.46, 'shale', { chBase: true }); }
    bed(1240); unit(1300, 2900, 2.45, 'shale');
    var H = m.H;
    unit(1300 + .62 * H, 0, 0, 'sand', { name: 'rt' });
    unit(1300 + .62 * H + 3.5, 2900, 2.45, 'shale', { name: 'streak' });
    unit(1300 + H, 0, 0, 'sand', { name: 'sb' });
    unit(1430, 2950, 2.46, 'shale', { name: 'rb' });
    bed(1720); unit(1790, 4300, 2.62, 'lime'); bed(2900);
    return out;
  }
  function weight(s) { return .35 + .65 * Math.min(1, s / 1300); } // folding grows with depth
  function struct(m, u, v) {
    var d = m.dome, x = u - d.u, y = v - d.v, p = x * d.c + y * d.s, q = -x * d.s + y * d.c;
    var w = m.wob;
    return w.h * Math.sin(u / w.lu + w.pu) * Math.sin(v / w.lv + w.pv) + d.g * (x * d.gc + y * d.gs) - d.A * Math.exp(-(p * p / (d.su * d.su) + q * q / (d.sv * d.sv)));
  }
  /* A normal fault: dist is positive on the downthrown side, strike is the distance along it from its middle. */
  function fdist(f, u, v) { return f.n[0] * (u - f.u) + f.n[1] * (v - f.v); }
  function fthrow(f, u, v) { var s = (f.e[0] * (u - f.u) + f.e[1] * (v - f.v)) / f.L; return f.T * Math.max(0, 1 - s * s); }
  /* Depth of one surface (flat depth s) at a place. In the fault's gap the surface lies on the fault plane. */
  function zOf(m, s, u, v) {
    var z = s + struct(m, u, v) * weight(s);
    for (var i = 0; i < m.faults.length; i++) {
      var f = m.faults[i], T = fthrow(f, u, v) * Math.max(0, Math.min(1, (s - 450) / 450));
      if (T > 0) z = Math.min(Math.max(ZREF + fdist(f, u, v) * f.tan, z), z + T);
    }
    return z;
  }
  function inGap(m, s, u, v) { // the surface is cut out here by a fault
    var z = zOf(m, s, u, v);
    return m.faults.some(function (f) { return fthrow(f, u, v) > 2 && Math.abs(z - (ZREF + fdist(f, u, v) * f.tan)) < .01; });
  }
  function chThick(m, u, v) {
    var c = m.channel; if (!c) return 0;
    var d = (v - (c.v + c.amp * Math.sin(u / c.len * 2 * Math.PI + c.ph))) / c.half;
    d /= Math.sqrt(1 + Math.pow(c.amp * 2 * Math.PI / c.len * Math.cos(u / c.len * 2 * Math.PI + c.ph), 2)); // width across the channel, not along v
    return d * d < 1 ? c.thick * (1 - d * d) : 0;
  }
  function inPool(m, u, v) {
    var k = m.mask; if (!k) return false;
    var j = Math.max(0, Math.min(m.fnx - 2, Math.floor(u / FINE))), i = Math.max(0, Math.min(m.fny - 2, Math.floor(v / FINE))), a = i * m.fnx + j;
    return !!(k[a] || k[a + 1] || k[a + m.fnx] || k[a + m.fnx + 1]);
  }
  /* The rock under one place: segments from the top, each {z, t (two-way ms at its top), v, rho, kind, fluid}. */
  function column(m, u, v) {
    var lay = m.layers, n = lay.length, z = new Float64Array(n + 1), i, prev = 0;
    for (i = 0; i < n; i++) { var q = lay[i].chBase ? z[i - 1] + chThick(m, u, v) : i ? zOf(m, lay[i].s, u, v) : 0; z[i] = prev = Math.max(prev, q); }
    z[n] = 4000;
    var seg = [], pool = inPool(m, u, v), t = 0;
    function push(a, b, p, fluid) {
      if (b - a < .01) return;
      var x = fluid ? m.fluids[fluid] : p;
      seg.push({ z: a, base: b, t: t, v: x.v, rho: x.rho, kind: p.kind, fluid: fluid || null });
      t += 2000 * (b - a) / x.v;
    }
    for (i = 0; i < n; i++) {
      var p = lay[i], a = z[i], b = z[i + 1];
      if (p.kind !== 'sand') push(a, b, p);
      else if (pool && a < m.contact) { push(a, Math.min(b, m.contact), p, m.fluid); push(Math.max(a, m.contact), b, p, 'water'); }
      else push(a, b, p, 'water');
    }
    return seg;
  }
  function segAt(seg, z) { var lo = 0, hi = seg.length - 1; while (lo < hi) { var mid = (lo + hi + 1) >> 1; if (seg[mid].z <= z) lo = mid; else hi = mid - 1; } return seg[lo]; }
  function timeAt(seg, z) { var s = segAt(seg, z); return s.t + 2000 * (z - s.z) / s.v; }
  function depthAt(seg, t) { var i = 0; while (i < seg.length - 1 && seg[i + 1].t <= t) i++; return seg[i].z + (t - seg[i].t) * seg[i].v / 2000; }

  /* Connected area of the reservoir top that is shallower than `level`, grown from the crest. */
  function flood(z, nx, ny, start, level) {
    var mask = new Uint8Array(nx * ny), q = new Int32Array(nx * ny), head = 0, tail = 0, edge = false;
    if (z[start] < level) { mask[start] = 1; q[tail++] = start; }
    function add(k) { if (!mask[k] && z[k] < level) { mask[k] = 1; q[tail++] = k; } }
    while (head < tail) {
      var k = q[head++], j = k % nx, i = (k - j) / nx;
      if (!i || !j || i === ny - 1 || j === nx - 1) edge = true;
      if (j) add(k - 1); if (j < nx - 1) add(k + 1); if (i) add(k - nx); if (i < ny - 1) add(k + nx);
    }
    return { mask: mask, n: tail, edge: edge };
  }

  function draw(seed, level, attempt) {
    var r = rng(seed * 7919 + level * 131 + attempt * 104729), pick = function (a, b) { return a + (b - a) * r(); };
    var side = r() < .5 ? -1 : 1, gang = (side > 0 ? 0 : Math.PI) + pick(-.3, .3), axis = pick(-.35, .35);
    var m = {
      seed: seed, level: level, H: 70,
      fluid: r() < (level === 1 ? .75 : .5) ? 'oil' : 'gas', phi: +pick(.22, .27).toFixed(3), sw: +pick(.18, .3).toFixed(2), rw: +pick(.06, .12).toFixed(3), a: 1, m: +pick(1.85, 2.05).toFixed(2), n: 2,
      dome: { u: 2000 - side * pick(0, 200), v: pick(1350, 1600), A: pick(105, 135), su: pick(750, 900), sv: pick(560, 680), c: Math.cos(axis), s: Math.sin(axis), g: pick(.03, .042), gc: -Math.cos(gang), gs: -Math.sin(gang) },
      wob: { h: pick(4, 7), lu: pick(260, 380), pu: pick(0, 6.3), lv: pick(240, 360), pv: pick(0, 6.3) },
      faults: [], channel: null, mask: null
    };
    function fault(du, strike, dipSide, T, len) {
      var ang = strike * RAD, dip = pick(55, 65);
      m.faults.push({ u: m.dome.u + du, v: m.dome.v + pick(-250, 250), e: [Math.cos(ang), Math.sin(ang)], n: [Math.sin(ang) * dipSide, -Math.cos(ang) * dipSide], dip: dip, tan: Math.tan(dip * RAD), T: T, L: len });
    }
    var where = r() < .5 ? -1 : 1;
    fault(where * pick(250, 450), pick(72, 108), where, pick(42, 60), pick(1300, 1800));
    if (level > 1) fault(-where * pick(550, 750), pick(75, 105), -where, pick(26, 40), pick(900, 1400));
    if (level > 2) m.channel = { v: pick(800, 2200), amp: pick(200, 400), len: pick(1800, 2800), ph: pick(0, 6.3), half: pick(140, 210), thick: pick(26, 34) };
    var rhoh = m.fluid === 'oil' ? .8 : .25;
    function sand(sw, v) { var rhof = sw + (1 - sw) * rhoh; return { v: v, rho: 2.65 - m.phi * (2.65 - rhof), sw: sw, rhof: rhof }; }
    m.fluids = { water: sand(1, 2850), oil: sand(m.sw, 2580), gas: sand(m.sw, 2320) };
    m.layers = stack(rng(seed * 31 + 5), m);
    return m;
  }

  var cache = {};
  /* The whole earth for one seed and level, with the closure worked out. */
  function model(seed, level) {
    seed = Math.max(0, Math.round(seed)) || 0; level = LEVELS[level] ? +level : 1;
    var key = seed + ':' + level; if (cache[key]) return cache[key];
    var m, i, j, k;
    for (var attempt = 0; attempt < 40; attempt++) {
      m = draw(seed, level, attempt);
      var z = new Float64Array(NIL * NXL), crest = -1, hi = 0;
      for (i = 0; i < NIL; i++) for (j = 0; j < NXL; j++) {
        k = i * NXL + j; z[k] = zOf(m, 1300, j * BIN, i * BIN); hi = Math.max(hi, z[k]);
        if (Math.hypot(j * BIN - m.dome.u, i * BIN - m.dome.v) < 700 && (crest < 0 || z[k] < z[crest])) crest = k;
      }
      var lo = z[crest], top = hi;
      for (var it = 0; it < 30; it++) { var mid = (lo + top) / 2; if (flood(z, NXL, NIL, crest, mid).edge) top = mid; else lo = mid; }
      m.crest = z[crest]; m.crestAt = [Math.floor(crest / NXL), crest % NXL]; m.spill = lo;
      if (m.spill - m.crest >= 40) break;
    }
    m.contact = +(m.crest + Math.min(52, .8 * (m.spill - m.crest))).toFixed(1);
    // the pool on a fine grid
    var nx = m.fnx = Math.floor((NXL - 1) * BIN / FINE) + 1, ny = m.fny = Math.floor((NIL - 1) * BIN / FINE) + 1, fz = new Float64Array(nx * ny);
    for (i = 0; i < ny; i++) for (j = 0; j < nx; j++) fz[i * nx + j] = zOf(m, 1300, j * FINE, i * FINE);
    var start = m.crestAt[0] * BIN / FINE * nx + m.crestAt[1] * BIN / FINE;
    m.mask = flood(fz, nx, ny, start, m.contact).mask;
    volumes(m, fz);
    m.wells = placeWells(m);
    return cache[key] = m;
  }
  /* Net sand above the contact in one column, metres. */
  function netAt(m, u, v) {
    if (!inPool(m, u, v)) return 0;
    var H = m.H, c = m.contact, a = zOf(m, 1300, u, v), b = zOf(m, 1300 + .62 * H, u, v), d = zOf(m, 1300 + .62 * H + 3.5, u, v), e = zOf(m, 1300 + H, u, v);
    return Math.max(0, Math.min(b, c) - a) + Math.max(0, Math.min(e, c) - d);
  }
  function inUnits(m, net) { // cubic metres of net rock to stock-tank barrels (millions) or standard cubic feet (billions)
    var std = net * m.phi * (1 - m.sw) / (m.fluid === 'oil' ? BO : BG);
    return m.fluid === 'oil' ? std * 6.28981 / 1e6 : std * 35.3147 / 1e9;
  }
  function volumes(m, fz) {
    var sum = 0, cells = 0, nx = m.fnx;
    for (var k = 0; k < m.mask.length; k++) if (m.mask[k]) { cells++; sum += netAt(m, (k % nx) * FINE, Math.floor(k / nx) * FINE); }
    m.area = cells * FINE * FINE / 1e6; m.netRock = sum * FINE * FINE; m.volume = inUnits(m, m.netRock);
    var check;
    Object.defineProperty(m, 'volumeCheck', { get: function () { return check === undefined ? check = secondVolume(m) : check; } });
  }
  function secondVolume(m) { // the same volume from points thrown at random over the survey, asked for only when marking
    var r = rng(m.seed + 17), N = 250000, W = (NXL - 1) * BIN, H = (NIL - 1) * BIN, s = 0;
    for (var i = 0; i < N; i++) s += netAt(m, r() * W, r() * H);
    return inUnits(m, s / N * W * H);
  }

  /* ---------- wells ---------- */
  function placeWells(m) {
    var r = rng(m.seed * 101 + 3), col = m.contact - m.crest, all = [], wells = [];
    for (var a = 8; a < NIL - 8; a += 2) for (var b = 8; b < NXL - 8; b += 2) {
      var u = b * BIN, v = a * BIN, z = zOf(m, 1300, u, v), near = m.faults.some(function (f) { return fthrow(f, u, v) > 0 && Math.abs(fdist(f, u, v) - (z - ZREF) / f.tan) < 150; });
      if (!near) all.push({ a: a, b: b, u: u, v: v, z: z, pool: inPool(m, u, v) && z < m.contact, far: Math.hypot(u - m.dome.u, v - m.dome.v) });
    }
    function take(tests) {
      for (var t = 0; t < tests.length; t++) {
        var list = all.filter(function (c) { return tests[t](c) && wells.every(function (w) { return Math.hypot(w.u - c.u, w.v - c.v) >= 350; }); });
        if (list.length) { wells.push(list[Math.floor(r() * list.length)]); return; }
      }
    }
    take([function (c) { var h = (m.contact - c.z) / col; return c.pool && h > .5 && h < .75; }, function (c) { return c.pool; }, function () { return true; }]);
    take([function (c) { var h = (m.contact - c.z) / col; return c.pool && h > .12 && h < .35; }, function (c) { return c.pool; }, function () { return true; }]);
    take([function (c) { return !c.pool && c.z > m.contact + 15 && c.far > 700 && c.far < 1300; }, function (c) { return !c.pool; }, function () { return true; }]);
    return wells.map(function (c, i) { var xy = xyOf(c.u, c.v); return { name: 'MADEUP-' + (i + 1), a: c.a, b: c.b, x: +xy[0].toFixed(2), y: +xy[1].toFixed(2), u: c.u, v: c.v }; });
  }
  /* LAS text, zone table and checkshot for every well. */
  function wellData(m) {
    return m.wells.map(function (w, wi) {
      var seg = column(m, w.u, w.v), r = rng(m.seed * 977 + wi), top = zOf(m, 1300, w.u, w.v), base = zOf(m, 1300 + m.H, w.u, w.v), limeT = zOf(m, 800, w.u, w.v), limeB = zOf(m, 835, w.u, w.v);
      var step = .25, md0 = 150, n = Math.round((Math.min(1880, base + 200) + KB - md0) / step) + 1;
      var depth = new Float64Array(n), names = [['GR', 'API', 'Gamma ray'], ['RHOB', 'g/cc', 'Density'], ['NPHI', 'v/v', 'Neutron, limestone units'], ['DT', 'us/ft', 'Sonic'], ['RT', 'ohm.m', 'Deep resistivity'], ['CALI', 'in', 'Caliper']];
      var cur = names.map(function (c) { return { name: c[0], unit: c[1], about: c[2] + ' (made up)', data: new Float64Array(n) }; });
      var drift = wi === 1 ? 1.007 : 1; // one well has a sonic that reads a little slow, so it drifts from the checkshot
      for (var i = 0; i < n; i++) {
        var md = md0 + i * step, s = segAt(seg, md - KB), gr, rb = s.rho, np, rt;
        depth[i] = md;
        if (s.kind === 'sand') {
          var fl = m.fluids[s.fluid], phi = m.phi + .007 * gauss(r), phid = phi * (2.65 - fl.rhof) / 1.65;
          gr = 33 + 4 * gauss(r); rb = 2.65 - 1.65 * phid; np = 2 * phi - phid - .04; rt = m.a * m.rw / (Math.pow(phi, m.m) * Math.pow(fl.sw, m.n)) * Math.exp(.04 * gauss(r));
        } else if (s.kind === 'channel') { gr = 42 + 5 * gauss(r); np = .27 + .01 * gauss(r); rt = 1.5 * Math.exp(.08 * gauss(r)); }
        else if (s.kind === 'lime') { gr = 22 + 3 * gauss(r); np = .03 + .008 * gauss(r); rt = 15 * Math.exp(.1 * gauss(r)); }
        else { gr = 104 + 7 * gauss(r); np = .31 + .015 * gauss(r); rt = 3 * Math.exp(.1 * gauss(r)); }
        cur[0].data[i] = gr; cur[1].data[i] = rb + .008 * gauss(r); cur[2].data[i] = np + .004 * gauss(r); cur[3].data[i] = 304800 / s.v * drift + .7 * gauss(r); cur[4].data[i] = rt; cur[5].data[i] = 8.6 + (s.kind === 'shale' ? .25 : 0) + .08 * gauss(r);
      }
      var text = L.writeLas({ name: w.name, unit: 'm', depth: depth, kb: KB, x: w.x, y: w.y }, cur).replace('~Well', '# MADE UP practice data from a formula. Not a real well.\n~Well');
      var zones = [{ name: 'LIME MARKER', top: limeT + KB, base: limeB + KB }, { name: 'RES', top: top + KB, base: base + KB }];
      var stations = []; for (var d = 200; d < md0 + (n - 1) * step; d += 200) stations.push(d);
      stations.push(+(limeT + KB).toFixed(2), +(top + KB).toFixed(2), +(md0 + (n - 1) * step).toFixed(2));
      stations.sort(function (a, b) { return a - b; });
      var cs = stations.map(function (d) { return { md: d, twt: +timeAt(seg, d - KB).toFixed(2) }; });
      return {
        name: w.name, text: text, zones: zones, checkshot: cs, x: w.x, y: w.y,
        zonesText: 'Name,Top (m),Base (m)\n' + zones.map(function (z) { return z.name + ',' + z.top.toFixed(2) + ',' + z.base.toFixed(2); }).join('\n') + '\n',
        checkshotText: 'MD (m),TWT (ms)\n' + cs.map(function (c) { return c.md + ',' + c.twt; }).join('\n') + '\n'
      };
    });
  }

  /* ---------- seismic ---------- */
  function trace(m, a, b, out, o) { // zero-phase reflections placed at their exact times; a rise in impedance is a peak
    var seg = column(m, b * BIN, a * BIN);
    for (var i = 1; i < seg.length; i++) {
      var p = seg[i - 1], q = seg[i], z1 = p.v * p.rho, z2 = q.v * q.rho, rc = (z2 - z1) / (z2 + z1) * 10000, t = q.t;
      if (t > (NS - 1) * DT + 50) break;
      for (var s = Math.max(0, Math.ceil((t - 50) / DT)), e = Math.min(NS - 1, Math.floor((t + 50) / DT)); s <= e; s++) out[o + s] += rc * ricker(s * DT - t);
    }
  }
  function noiseBank(r, len) { // white noise passed through the wavelet, scaled to rms 1
    var w = [], x = new Float32Array(len + 24), out = new Float32Array(len), i, k, e = 0;
    for (k = -12; k <= 12; k++) w.push(ricker(k * DT));
    for (i = 0; i < x.length; i++) x[i] = gauss(r);
    for (i = 0; i < len; i++) { var s = 0; for (k = 0; k < 25; k++) s += w[k] * x[i + k]; out[i] = s; e += s * s; }
    e = Math.sqrt(e / len); for (i = 0; i < len; i++) out[i] /= e;
    return out;
  }
  function tick() { return new Promise(function (ok) { setTimeout(ok, 0); }); }

  /* Build the field. Returns {vol, wells, model, data}. opts.noise overrides the noise of the level (0 for none). */
  async function make(seed, level, progress, opts) {
    var say = progress || function () { };
    say(0, 'Folding the layers'); await tick();
    var m = model(seed, level);
    say(.2, 'Drilling the wells'); await tick();
    var wells = wellData(m); await tick(); var data = new Float32Array(NIL * NXL * NS), r = rng(m.seed * 13 + m.level);
    var noise = opts && opts.noise !== undefined ? opts.noise : NOISE[m.level], bank = noise ? noiseBank(r, 1 << 18) : null, amp = noise * 10000;
    say(.4, 'Shooting the seismic'); await tick();
    var last = Date.now();
    for (var a = 0; a < NIL; a++) {
      for (var b = 0; b < NXL; b++) {
        var o = (a * NXL + b) * NS;
        trace(m, a, b, data, o);
        if (bank) { var at = Math.floor(r() * (bank.length - NS)); for (var s = 0; s < NS; s++) data[o + s] += amp * bank[at + s]; }
      }
      if (Date.now() - last > 40) { say(.4 + .6 * a / NIL, 'Shooting the seismic'); await tick(); last = Date.now(); }
    }
    var vol = S.memory({ name: fileName(m.seed, m.level), ns: NS, dt: DT, t0: 0, nIl: NIL, nXl: NXL, il0: IL0, xl0: XL0, G: { c: G.c.slice(), ui: G.ui.slice(), ux: G.ux.slice() }, data: data, text: 'C 1 MADE UP PRACTICE DATA FROM A FORMULA. NOT A REAL SURVEY.' });
    say(1, 'Done');
    return { vol: vol, wells: wells, model: m, data: data };
  }
  function fileName(seed, level) { return 'MADEUP_practice_' + seed + '_level' + level + '.sgy'; }
  function segy(made) { var v = made.vol; return S.write({ ns: NS, dt: DT, t0: 0, nIl: NIL, nXl: NXL, il0: IL0, xl0: XL0, G: G, data: made.data, text: v.text }); }

  /* ---------- the true answers on the survey grid ---------- */
  function surface(m, what) { // two-way time in ms at every trace; NaN where the surface is missing
    var out = new Float32Array(NIL * NXL).fill(NaN);
    for (var a = 0; a < NIL; a++) for (var b = 0; b < NXL; b++) {
      var u = b * BIN, v = a * BIN, z;
      if (what === 'contact') { if (!inPool(m, u, v)) continue; z = m.contact; if (!(zOf(m, 1300, u, v) < z && zOf(m, 1300 + m.H, u, v) > z)) continue; }
      else { var s = what === 'lime' ? 800 : 1300; if (inGap(m, s, u, v)) continue; z = zOf(m, s, u, v); }
      out[a * NXL + b] = timeAt(column(m, u, v), z);
    }
    return out;
  }
  function faultSticks(m, i) { // points on the true fault plane, one stick every ten inlines
    var f = m.faults[i], sticks = [];
    for (var a = 5; a < NIL; a += 10) {
      var v = a * BIN, stick = [];
      for (var z = 800; z <= 1900; z += 100) {
        var u = f.u + ((z - ZREF) / f.tan - f.n[1] * (v - f.v)) / f.n[0];
        if (u < 0 || u > (NXL - 1) * BIN || fthrow(f, u, v) < 8) continue;
        var t = timeAt(column(m, u, v), z); if (t < (NS - 1) * DT) stick.push([a, +(u / BIN).toFixed(2), +t.toFixed(1)]);
      }
      if (stick.length > 1) sticks.push(stick);
    }
    return sticks;
  }
  /* Distance in metres from a pick (grid a, b and time t) to true fault i, at right angles to the plane. */
  function faultDistance(m, i, a, b, t) {
    var f = m.faults[i], u = b * BIN, v = a * BIN, z = depthAt(column(m, u, v), t);
    var d = Math.abs(fdist(f, u, v) - (z - ZREF) / f.tan) * Math.sin(f.dip * RAD), s = Math.abs(f.e[0] * (u - f.u) + f.e[1] * (v - f.v));
    return Math.hypot(d, Math.max(0, s - f.L)); // beyond the tip there is no fault
  }

  /* ---------- marking ---------- */
  function ramp(err, full, zero) { return !isFinite(err) ? 0 : err <= full ? 1 : err >= zero ? 0 : (zero - err) / (zero - full); }
  function markHorizon(truth, grid) {
    var n = 0, total = 0, sq = 0, sum = 0, ok = 0;
    for (var i = 0; i < truth.length; i++) {
      if (!isFinite(truth[i])) continue; total++;
      if (!grid || !isFinite(grid[i])) continue;
      var e = grid[i] - truth[i]; n++; sq += e * e; sum += e; if (Math.abs(e) <= 8) ok++;
    }
    return { n: n, rms: n ? Math.sqrt(sq / n) : NaN, bias: n ? sum / n : NaN, within: total ? 100 * ok / total : 0, covered: total ? 100 * n / total : 0, score: total ? Math.max(0, Math.min(1, (100 * ok / total - 20) / 70)) : 0 };
  }
  function markFaults(m, faults) {
    var per = m.faults.map(function () { return { d: 0, n: 0 }; }), sticks = 0, wrong = 0;
    (faults || []).forEach(function (x) {
      x.sticks.forEach(function (st) {
        if (st.length < 2) return; sticks++;
        var d = m.faults.map(function (f, i) { return st.reduce(function (s, p) { return s + faultDistance(m, i, p[0], p[1], p[2]); }, 0) / st.length; }), best = d.indexOf(Math.min.apply(null, d));
        if (d[best] > 150) wrong++; else { per[best].d += d[best] * st.length; per[best].n += st.length; }
      });
    });
    var list = per.map(function (p) { return { dist: p.n ? p.d / p.n : NaN, found: p.n > 0 }; });
    var score = list.reduce(function (s, p) { return s + (p.found ? ramp(p.dist, 40, 150) : 0); }, 0) / list.length;
    return { list: list, sticks: sticks, wrong: wrong, score: sticks ? score * (1 - wrong / sticks) : 0 };
  }
  /* toT(md) is the student's tie. The true time is checked at the two markers. */
  function markTie(m, i, toT) {
    var w = m.wells[i], seg = column(m, w.u, w.v), e = [800, 1300].map(function (s) { var z = zOf(m, s, w.u, w.v); return toT(z + KB) - timeAt(seg, z); });
    var err = (Math.abs(e[0]) + Math.abs(e[1])) / 2;
    return { err: err, score: ramp(err, 4, 20) };
  }
  function truePay(m, i) { var w = m.wells[i]; return netAt(m, w.u, w.v); }
  function markPay(m, i, pay) { var t = truePay(m, i), e = Math.abs(pay - t); return { truth: t, score: ramp(e, Math.max(2, .1 * t), Math.max(8, .5 * t)) }; }
  function rel(x, t) { return Math.abs(x - t) / t; }
  function markNumber(x, t, kind) {
    if (x === null || x === undefined || x === '' || !isFinite(x)) return 0;
    return kind === 'contact' ? ramp(Math.abs(x - t), 6, 25) : kind === 'area' ? ramp(rel(+x, t), .15, .5) : ramp(rel(+x, t), .15, .6);
  }
  /* The next well, given as inline and crossline numbers. */
  function markWell(m, il, xl) {
    var a = il - IL0, b = xl - XL0;
    if (!(a >= 0 && b >= 0 && a < NIL && b < NXL)) return { inside: false, on: false, net: 0, near: NaN, score: 0 };
    var net = netAt(m, b * BIN, a * BIN), near = Math.min.apply(null, m.wells.map(function (w) { return Math.hypot(w.u - b * BIN, w.v - a * BIN); }));
    return { inside: true, on: net > 0, net: net, near: near, score: net <= 0 ? 0 : net >= 10 && near >= 200 ? 1 : .5 };
  }

  var api = {
    LEVELS: LEVELS, ABOUT: ABOUT, NIL: NIL, NXL: NXL, BIN: BIN, DT: DT, NS: NS, KB: KB, IL0: IL0, XL0: XL0, BO: BO, BG: BG, FREQ: FREQ,
    model: model, make: make, segy: segy, fileName: fileName, wellData: wellData, column: column, timeAt: timeAt, depthAt: depthAt, zOf: zOf, netAt: netAt, inPool: inPool, xyOf: xyOf, uvOf: uvOf,
    surface: surface, faultSticks: faultSticks, faultDistance: faultDistance, markHorizon: markHorizon, markFaults: markFaults, markTie: markTie, markPay: markPay, truePay: truePay, markNumber: markNumber, markWell: markWell
  };
  if (node) module.exports = api; else root.OHPractice = api;
})(typeof window === 'undefined' ? globalThis : window);
