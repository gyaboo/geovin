/* Static reservoir model: surfaces, layered grid, upscaling, property fill, volumes, GRDECL. No DOM here.
   Axes: x east, y north (metres), z depth below sea level in metres, positive down.
   Grid: i eastwards, j northwards, k downwards, all counted from 0. Cell number = (k * ny + j) * nx + i. */
(function (root) {
  'use strict';
  var BBL = 6.28981, LIMIT = 500000;

  function fin(v) { return typeof v === 'number' && isFinite(v); }
  function factor(w) { return w.unit === 'ft' ? 0.3048 : 1; }

  /* ---------- wells ---------- */
  /* Depth below sea level (m) at a measured depth given in the well unit. Uses the survey curve when there is one. */
  function tvdssAt(w, md) {
    var f = factor(w), t = w.calc && w.calc.TVDSS, d = w.depth;
    if (!t || !d || !d.length) return md * f - (fin(w.kb) ? w.kb : 0);
    var lo = 0, hi = d.length - 1;
    if (md <= d[lo]) return t[lo] * f + (md - d[lo]) * f;
    if (md >= d[hi]) return t[hi] * f + (md - d[hi]) * f;
    while (hi - lo > 1) { var m = (lo + hi) >> 1; if (d[m] <= md) lo = m; else hi = m; }
    return (t[lo] + (t[hi] - t[lo]) * (md - d[lo]) / (d[hi] - d[lo])) * f;
  }
  /* Zone names of all wells, shallowest first (mean depth below sea level of their tops). */
  function zoneList(wells) {
    var by = {}, list = [];
    wells.forEach(function (w) {
      (w.zones || []).forEach(function (z) {
        var key = String(z.name).trim().toUpperCase(), o = by[key];
        if (!o) { o = by[key] = { name: String(z.name).trim(), picks: [] }; list.push(o); }
        if (o.picks.some(function (p) { return p.w === w; }) || !(z.base > z.top)) return;
        o.picks.push({ w: w, x: w.x, y: w.y, mdTop: z.top, mdBase: z.base, top: tvdssAt(w, z.top), base: tvdssAt(w, z.base) });
      });
    });
    list = list.filter(function (z) { return z.picks.length; });
    list.forEach(function (z) { z.mean = z.picks.reduce(function (a, p) { return a + p.top; }, 0) / z.picks.length; });
    return list.sort(function (a, b) { return a.mean - b.mean; });
  }

  /* ---------- small linear algebra ---------- */
  /* LU with row pivoting. Returns a solver, or null when the matrix is singular. */
  function lu(A) {
    var n = A.length, a = A.map(function (r) { return r.slice(); }), p = [], i, j, k, big = 0;
    for (i = 0; i < n; i++) { p.push(i); for (j = 0; j < n; j++) big = Math.max(big, Math.abs(a[i][j])); }
    for (k = 0; k < n; k++) {
      var m = k; for (i = k + 1; i < n; i++) if (Math.abs(a[i][k]) > Math.abs(a[m][k])) m = i;
      if (!(Math.abs(a[m][k]) > 1e-10 * (big || 1))) return null;
      var t = a[k]; a[k] = a[m]; a[m] = t; var q = p[k]; p[k] = p[m]; p[m] = q;
      for (i = k + 1; i < n; i++) { a[i][k] /= a[k][k]; for (j = k + 1; j < n; j++) a[i][j] -= a[i][k] * a[k][j]; }
    }
    return function (b) {
      var x = new Array(n), r, c, s;
      for (r = 0; r < n; r++) { s = b[p[r]]; for (c = 0; c < r; c++) s -= a[r][c] * x[c]; x[r] = s; }
      for (r = n - 1; r >= 0; r--) { s = x[r]; for (c = r + 1; c < n; c++) s -= a[r][c] * x[c]; x[r] = s / a[r][r]; }
      return x;
    };
  }

  /* ---------- weights and surfaces ---------- */
  function variogram(h, v) { // spherical; sill is the total, nugget part of it
    if (h <= 0) return 0;
    if (h >= v.range) return v.sill;
    var r = h / v.range; return v.nugget + (v.sill - v.nugget) * (1.5 * r - 0.5 * r * r * r);
  }
  /* pts [{x, y}]. Returns f(x, y) -> weights that add up to 1. o: {method: 'idw'|'kriging', power, range, sill, nugget}.
     f.singular is true when kriging could not be solved and the plain mean is used instead. */
  function weighter(pts, o) {
    var n = pts.length, f, mean = function () { var w = new Array(n); for (var i = 0; i < n; i++) w[i] = 1 / n; return w; };
    if (o.method === 'kriging' && n > 1) {
      var v = { range: Math.max(1e-6, o.range || 1000), sill: o.sill > 0 ? o.sill : 1, nugget: Math.max(0, o.nugget || 0) };
      v.nugget = Math.min(v.nugget, v.sill);
      var A = [], i, j;
      for (i = 0; i <= n; i++) { A.push(new Array(n + 1)); for (j = 0; j <= n; j++) A[i][j] = i === n || j === n ? (i === j ? 0 : 1) : variogram(Math.hypot(pts[i].x - pts[j].x, pts[i].y - pts[j].y), v); }
      var solve = lu(A);
      if (!solve) { f = mean; f.singular = true; return f; }
      return function (x, y) { var b = new Array(n + 1); for (var q = 0; q < n; q++) b[q] = variogram(Math.hypot(pts[q].x - x, pts[q].y - y), v); b[n] = 1; var s = solve(b); s.length = n; return s; };
    }
    var p = o.power > 0 ? o.power : 2;
    return function (x, y) {
      var w = new Array(n), sum = 0, i;
      for (i = 0; i < n; i++) {
        var d = Math.hypot(pts[i].x - x, pts[i].y - y);
        if (d < 1e-6) { for (var q = 0; q < n; q++) w[q] = 0; var same = []; for (q = 0; q < n; q++) if (Math.hypot(pts[q].x - x, pts[q].y - y) < 1e-6) same.push(q); same.forEach(function (s) { w[s] = 1 / same.length; }); return w; }
        w[i] = Math.pow(d, -p); sum += w[i];
      }
      for (i = 0; i < n; i++) w[i] /= sum;
      return w;
    };
  }
  /* Depth surface through points [{x, y, z}]. 'smooth': thin plate spline with a plane (a plane stays a plane).
     'idw': inverse distance, never outside the range of the points. 1 point: flat. 2 or a line of points: dips along the line only. */
  function surface(pts, method, power) {
    var n = pts.length;
    if (!n) return null;
    var cx = 0, cy = 0, cz = 0; pts.forEach(function (p) { cx += p.x / n; cy += p.y / n; cz += p.z / n; });
    function flat() { return cz; }
    if (n === 1) { flat.kind = 'flat'; return flat; }
    if (method === 'idw') { var W = weighter(pts, { method: 'idw', power: power || 2 }), g = function (x, y) { var w = W(x, y), s = 0; for (var i = 0; i < n; i++) s += w[i] * pts[i].z; return s; }; g.kind = 'idw'; return g; }
    var sxx = 0, syy = 0, sxy = 0; pts.forEach(function (p) { var a = p.x - cx, b = p.y - cy; sxx += a * a; syy += b * b; sxy += a * b; });
    var tr = sxx + syy, det = sxx * syy - sxy * sxy;
    if (!(tr > 1e-9)) { flat.kind = 'flat'; return flat; }
    if (n === 2 || det < 1e-6 * tr * tr) { // all on one line
      var ang = 0.5 * Math.atan2(2 * sxy, sxx - syy), ux = Math.cos(ang), uy = Math.sin(ang);
      var q = pts.map(function (p) { return [(p.x - cx) * ux + (p.y - cy) * uy, p.z]; }).sort(function (a, b) { return a[0] - b[0]; });
      var h = function (x, y) { var t = (x - cx) * ux + (y - cy) * uy, i = 1; while (i < q.length - 1 && q[i][0] < t) i++; var a = q[i - 1], b = q[i]; return b[0] - a[0] > 1e-9 ? a[1] + (b[1] - a[1]) * (t - a[0]) / (b[0] - a[0]) : (a[1] + b[1]) / 2; };
      h.kind = 'line'; return h;
    }
    var L = Math.sqrt(tr / n), u = pts.map(function (p) { return [(p.x - cx) / L, (p.y - cy) / L]; });
    function phi(dx, dy) { var r2 = dx * dx + dy * dy; return r2 > 1e-18 ? r2 * Math.log(r2) : 0; }
    var A = [], b = [], i, j;
    for (i = 0; i < n + 3; i++) { A.push(new Array(n + 3).fill(0)); b.push(i < n ? pts[i].z - cz : 0); }
    for (i = 0; i < n; i++) { for (j = 0; j < n; j++) A[i][j] = phi(u[i][0] - u[j][0], u[i][1] - u[j][1]); A[i][n] = A[n][i] = 1; A[i][n + 1] = A[n + 1][i] = u[i][0]; A[i][n + 2] = A[n + 2][i] = u[i][1]; }
    var solve = lu(A);
    if (!solve) return surface(pts, 'idw', power);
    var c = solve(b), s = function (x, y) { var a = (x - cx) / L, bb = (y - cy) / L, z = cz + c[n] + c[n + 1] * a + c[n + 2] * bb; for (var i = 0; i < n; i++) z += c[i] * phi(a - u[i][0], bb - u[i][1]); return z; };
    s.kind = n === 3 ? 'plane' : 'thin plate'; return s;
  }

  /* ---------- time and depth, average of the wells ---------- */
  /* list: [{md: [..], t: [..], z: [..]}] pairs of two-way time (ms) and depth below sea level (m), ascending. */
  function timeDepth(list) {
    var good = list.filter(function (p) { return p.t.length > 1; });
    if (!good.length) return null;
    function along(xs, ys, v) { var lo = 0, hi = xs.length - 1; while (hi - lo > 1) { var m = (lo + hi) >> 1; if (xs[m] <= v) lo = m; else hi = m; } return ys[lo] + (ys[hi] - ys[lo]) * (v - xs[lo]) / ((xs[hi] - xs[lo]) || 1e-9); }
    function z(t) { var s = 0; for (var i = 0; i < good.length; i++) s += along(good[i].t, good[i].z, t); return s / good.length; }
    function t(d) { var a = -1000, b = 10000; for (var i = 0; i < 40; i++) { var m = (a + b) / 2; if (z(m) < d) a = m; else b = m; } return (a + b) / 2; }
    return { z: z, t: t, n: good.length };
  }

  /* ---------- grid ---------- */
  /* o: {x0, x1, y0, y1, cell, layers, zones: number}. Cell size is adjusted so whole cells fill the area. */
  function size(o) {
    var w = Math.max(1, o.x1 - o.x0), h = Math.max(1, o.y1 - o.y0), cell = Math.max(1, o.cell);
    var nx = Math.max(1, Math.min(4000, Math.round(w / cell))), ny = Math.max(1, Math.min(4000, Math.round(h / cell)));
    var nk = Math.max(1, Math.round(o.layers)) * Math.max(1, o.zones), n = nx * ny * nk;
    // 4 properties, the share above contact (4 bytes each), a flag, and the surfaces
    return { nx: nx, ny: ny, nk: nk, n: n, dx: w / nx, dy: h / ny, bytes: n * 21 + (nx + 1) * (ny + 1) * o.zones * 8, ok: n <= LIMIT };
  }
  function cellFor(o) { var c = Math.max(1, o.cell); for (var i = 0; i < 200 && !size(Object.assign({}, o, { cell: c })).ok; i++) c *= 1.08; return Math.ceil(c); }

  /* Depth of layer boundary l (0..nl) of zone z at node (i, j). */
  function nodeZ(G, z, l, i, j) { var p = j * (G.nx + 1) + i, t = G.tops[z][p]; return t + (G.bases[z][p] - t) * l / G.nl; }
  /* The same for corner c (0 sw, 1 se, 2 nw, 3 ne) of cell (i, j), which differs between cells across a fault. */
  function cornerZ(G, z, l, i, j, c) {
    if (!G.cornerTop) return nodeZ(G, z, l, i + (c & 1), j + (c >> 1));
    var q = 4 * (j * G.nx + i) + c, t = G.cornerTop[z][q];
    return t + (G.cornerBase[z][q] - t) * l / G.nl;
  }
  /* 8 corner depths of a cell: top (sw, se, nw, ne) then bottom. */
  function corners(G, i, j, k) {
    var z = (k / G.nl) | 0, l = k % G.nl;
    return [cornerZ(G, z, l, i, j, 0), cornerZ(G, z, l, i, j, 1), cornerZ(G, z, l, i, j, 2), cornerZ(G, z, l, i, j, 3),
      cornerZ(G, z, l + 1, i, j, 0), cornerZ(G, z, l + 1, i, j, 1), cornerZ(G, z, l + 1, i, j, 2), cornerZ(G, z, l + 1, i, j, 3)];
  }
  /* Exact for a cell with upright pillars: area times the mean of the four corner thicknesses. */
  function volume(G, i, j, k) { var c = corners(G, i, j, k); return G.dx * G.dy * (c[4] - c[0] + c[5] - c[1] + c[6] - c[2] + c[7] - c[3]) / 4; }
  /* Share of the cell volume above a flat contact (depth). */
  function above(c, contact) {
    var t0 = Math.min(c[0], c[1], c[2], c[3]), b1 = Math.max(c[4], c[5], c[6], c[7]);
    if (contact >= b1) return 1;
    if (contact <= t0) return 0;
    var n = 8, up = 0, all = 0;
    for (var a = 0; a < n; a++) for (var b = 0; b < n; b++) {
      var u = (a + 0.5) / n, v = (b + 0.5) / n;
      var t = (c[0] * (1 - u) + c[1] * u) * (1 - v) + (c[2] * (1 - u) + c[3] * u) * v, d = (c[4] * (1 - u) + c[5] * u) * (1 - v) + (c[6] * (1 - u) + c[7] * u) * v;
      all += d - t; up += Math.max(0, Math.min(d, contact) - t);
    }
    return all > 0 ? up / all : 0;
  }

  /* Fill holes (NaN) of a node grid from the neighbours. Returns the number of holes. */
  function fillHoles(g, nx, ny) {
    var todo = [], i, j, k;
    for (k = 0; k < g.length; k++) if (!isFinite(g[k])) todo.push(k);
    var holes = todo.length;
    if (holes === g.length) return holes;
    while (todo.length) {
      var set = [], rest = [];
      for (var q = 0; q < todo.length; q++) {
        k = todo[q]; i = k % nx; j = (k / nx) | 0; var s = 0, c = 0;
        if (i > 0 && isFinite(g[k - 1])) { s += g[k - 1]; c++; } if (i < nx - 1 && isFinite(g[k + 1])) { s += g[k + 1]; c++; }
        if (j > 0 && isFinite(g[k - nx])) { s += g[k - nx]; c++; } if (j < ny - 1 && isFinite(g[k + nx])) { s += g[k + nx]; c++; }
        if (c) set.push([k, s / c]); else rest.push(k);
      }
      if (!set.length) break;
      for (q = 0; q < set.length; q++) g[set[q][0]] = set[q][1];
      todo = rest;
    }
    return holes;
  }

  /* ---------- faults ---------- */
  /* Stair stepped faults: pillars stay upright and the grid regular, and a fault follows cell edges. The edge between
     two neighbouring cells is closed when the line between their centres crosses the map trace an odd number of times.
     Nothing is extended, so a trace that ends inside the model is a fault tip. Surfaces of a faulted grid are held per
     cell corner (order sw, se, nw, ne; index 4 * (j * nx + i) + corner): the cells around a node share a depth only
     when they can reach each other around that node without crossing a closed edge.
     input.faults[n] = {name, trace: [[x, y], ...] in the coordinates of x0 and y0, throw}. throw is in metres: how much
     deeper the right hand side (walking from the first point to the last) is than the left, largest in the middle of
     the trace and falling in a straight line to 0 at both ends. It is used only for surfaces that have no horizon.

     Surfaces from well tops alone: the throws are taken off the tops, a smooth surface is made, and the throws are put
     back, so the wells are honoured and the step at the fault is the throw given. A fault without a throw that separates
     blocks completely also separates their wells: each block is made from its own wells, and the wells alone give the
     offset. A fault without a throw that ends inside the model has no effect on such a surface. */
  function nearest(f, x, y) { // distance, distance along the trace, and side (+1 right, -1 left)
    var t = f.trace, best = Infinity, s = 0, side = 1, sharp = 0;
    for (var k = 1; k < t.length; k++) {
      var ax = t[k - 1][0], ay = t[k - 1][1], vx = t[k][0] - ax, vy = t[k][1] - ay, len = f.cum[k] - f.cum[k - 1];
      if (!(len > 0)) continue;
      var u = Math.max(0, Math.min(1, ((x - ax) * vx + (y - ay) * vy) / (len * len))), d = Math.hypot(x - ax - u * vx, y - ay - u * vy), cross = (vx * (y - ay) - vy * (x - ax)) / len;
      if (d < best - 1e-9 || (d < best + 1e-9 && Math.abs(cross) > sharp)) { best = Math.min(d, best); s = f.cum[k - 1] + u * len; side = cross < 0 ? 1 : -1; sharp = Math.abs(cross); }
    }
    return { d: best, s: s, side: side };
  }
  function crosses(p, q, r, s) { // segment p-q against segment r-s
    function o(a, b, c) { return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]) > 0; }
    return o(p, q, r) !== o(p, q, s) && o(r, s, p) !== o(r, s, q);
  }
  /* Everything about the faults that does not depend on a surface. null when no edge is closed. */
  function faultPlan(input, nx, ny, dx, dy, notes) {
    var nc = nx * ny, np = (nx + 1) * (ny + 1), x0 = input.x0, y0 = input.y0;
    var closedX = new Uint8Array(nc), closedY = new Uint8Array(nc), edges = [], list = [], info = [];
    // centres are moved by a hair, so a trace running exactly through them still puts each on one side
    var ox = 1.3e-7 * dx, oy = 2.9e-7 * dy;
    function cx(i) { return x0 + (i + 0.5) * dx; }
    function cy(j) { return y0 + (j + 0.5) * dy; }
    function local(i, j) { return [(i + 0.5) * dx + ox, (j + 0.5) * dy + oy]; }
    (input.faults || []).forEach(function (f, n) {
      var trace = (f.trace || []).filter(function (p) { return p && fin(p[0]) && fin(p[1]); }), cum = [0], k;
      for (k = 1; k < trace.length; k++) cum.push(cum[k - 1] + Math.hypot(trace[k][0] - trace[k - 1][0], trace[k][1] - trace[k - 1][1]));
      var one = { n: n, name: f.name || 'F' + (n + 1), trace: trace, cum: cum, len: cum[cum.length - 1] || 0, move: fin(f.throw) ? f.throw : 0 };
      info[n] = one;
      var X = new Uint8Array(nc), Y = new Uint8Array(nc), found = 0;
      for (k = 1; k < trace.length; k++) {
        var p = [trace[k - 1][0] - x0, trace[k - 1][1] - y0], q = [trace[k][0] - x0, trace[k][1] - y0];
        var i0 = Math.max(0, Math.floor(Math.min(p[0], q[0]) / dx) - 2), i1 = Math.min(nx - 1, Math.ceil(Math.max(p[0], q[0]) / dx) + 1);
        var j0 = Math.max(0, Math.floor(Math.min(p[1], q[1]) / dy) - 2), j1 = Math.min(ny - 1, Math.ceil(Math.max(p[1], q[1]) / dy) + 1);
        for (var j = j0; j <= j1; j++) for (var i = i0; i <= i1; i++) {
          if (i < nx - 1 && crosses(p, q, local(i, j), local(i + 1, j))) X[j * nx + i] ^= 1;
          if (j < ny - 1 && crosses(p, q, local(i, j), local(i, j + 1))) Y[j * nx + i] ^= 1;
        }
      }
      for (var c = 0; c < nc; c++) {
        if (X[c]) { closedX[c] = 1; edges.push([c, c + 1, n]); found++; }
        if (Y[c]) { closedY[c] = 1; edges.push([c, c + nx, n]); found++; }
      }
      if (found) list.push(one); else notes.push(one.name + ' does not separate any cells inside the model area, so it has no effect.');
    });
    if (!edges.length) return null;

    // the areas that closed edges separate completely
    function areas(shutX, shutY) {
      var of = new Uint16Array(nc), count = 0, seen = new Uint8Array(nc), stack = [];
      function visit(c) { if (!seen[c]) { seen[c] = 1; of[c] = count; stack.push(c); } }
      for (var start = 0; start < nc; start++) {
        if (seen[start]) continue;
        visit(start);
        while (stack.length) {
          var c = stack.pop(), i = c % nx, j = (c / nx) | 0;
          if (i < nx - 1 && !shutX[c]) visit(c + 1);
          if (i > 0 && !shutX[c - 1]) visit(c - 1);
          if (j < ny - 1 && !shutY[c]) visit(c + nx);
          if (j > 0 && !shutY[c - nx]) visit(c - nx);
        }
        count++;
      }
      return { of: of, count: count };
    }
    var blocksFound = areas(closedX, closedY), block = blocksFound.of, count = blocksFound.count;
    // for surfaces from well tops alone, a fault with a throw does not part the wells: the throw links its two sides
    var openX = new Uint8Array(nc), openY = new Uint8Array(nc);
    edges.forEach(function (e) { if (!info[e[2]].move) (e[1] === e[0] + 1 && e[0] % nx < nx - 1 ? openX : openY)[e[0]] = 1; });
    var reach = areas(openX, openY);
    // next cell in a direction (0 east, 1 west, 2 north, 3 south), or -1 at the model edge or a fault
    function step(c, d) {
      var i = c % nx;
      if (d === 0) return i < nx - 1 && !closedX[c] ? c + 1 : -1;
      if (d === 1) return i > 0 && !closedX[c - 1] ? c - 1 : -1;
      if (d === 2) return c + nx < nc && !closedY[c] ? c + nx : -1;
      return c >= nx && !closedY[c - nx] ? c - nx : -1;
    }

    /* For each cell corner: which of the four cells at its node share its depth (bits: sw, se, nw, ne cell of the node). */
    var mask = new Uint8Array(4 * nc);
    (function () {
      var g = [0, 0, 0, 0], id = [0, 0, 0, 0];
      function join(a, b) { var m = g[a] | g[b]; for (var q = 0; q < 4; q++) if (m >> q & 1) g[q] = m; }
      for (var j = 0; j <= ny; j++) for (var i = 0; i <= nx; i++) {
        var q;
        for (q = 0; q < 4; q++) { var a = i - 1 + (q & 1), b = j - 1 + (q >> 1); id[q] = a >= 0 && b >= 0 && a < nx && b < ny ? b * nx + a : -1; g[q] = id[q] < 0 ? 0 : 1 << q; }
        if (id[0] >= 0 && id[1] >= 0 && !closedX[id[0]]) join(0, 1);
        if (id[2] >= 0 && id[3] >= 0 && !closedX[id[2]]) join(2, 3);
        if (id[0] >= 0 && id[2] >= 0 && !closedY[id[0]]) join(0, 2);
        if (id[1] >= 0 && id[3] >= 0 && !closedY[id[1]]) join(1, 3);
        for (q = 0; q < 4; q++) if (id[q] >= 0) mask[4 * id[q] + 3 - q] = g[q];
      }
    })();
    /* Corner values from a value per cell (and, when given, its slope per cell width). */
    function share(V, gx, gy) {
      var out = new Float64Array(4 * nc);
      for (var c = 0; c < nc; c++) for (var k = 0; k < 4; k++) {
        var i = c % nx + (k & 1), j = ((c / nx) | 0) + (k >> 1), m = mask[4 * c + k], sum = 0, n = 0;
        for (var q = 0; q < 4; q++) {
          if (!(m >> q & 1)) continue;
          var a = i - 1 + (q & 1), b = j - 1 + (q >> 1), d = b * nx + a;
          sum += gx ? V[d] + gx[d] * (i - a - 0.5) + gy[d] * (j - b - 0.5) : V[d]; n++;
        }
        out[4 * c + k] = sum / n;
      }
      return out;
    }
    function nodeOf(q) { var c = q >> 2; return (((c / nx) | 0) + ((q >> 1) & 1)) * (nx + 1) + c % nx + (q & 1); }
    function spread(g) { var out = new Float64Array(4 * nc); for (var q = 0; q < out.length; q++) out[q] = g[nodeOf(q)]; return out; }
    function toNodes(a) {
      var out = new Float64Array(np), n = new Uint8Array(np), q, p;
      for (q = 0; q < a.length; q++) { p = nodeOf(q); out[p] += a[q]; n[p]++; }
      for (p = 0; p < np; p++) out[p] /= n[p];
      return out;
    }

    /* The cell a well belongs to: the nearest one whose centre is on the same side of every trace as the well. */
    function wellCell(x, y) {
      var i = Math.max(0, Math.min(nx - 1, Math.floor((x - x0) / dx))), j = Math.max(0, Math.min(ny - 1, Math.floor((y - y0) / dy)));
      var best = j * nx + i, far = Infinity;
      for (var b = Math.max(0, j - 2); b <= Math.min(ny - 1, j + 2); b++) for (var a = Math.max(0, i - 2); a <= Math.min(nx - 1, i + 2); a++) {
        var d = Math.hypot(cx(a) - x, cy(b) - y);
        if (d >= far) continue;
        var cut = list.some(function (f) { var hit = false; for (var k = 1; k < f.trace.length; k++) if (crosses(f.trace[k - 1], f.trace[k], [x, y], [cx(a) + ox, cy(b) + oy])) hit = !hit; return hit; });
        if (!cut) { far = d; best = b * nx + a; }
      }
      return best;
    }
    /* One surface function per block, from the points in that block; a block without points uses all of them. */
    var lonely = {};
    function perBlock(pts, method, power, blockOf, blockCount) {
      var all = surface(pts, method, power), own = [];
      for (var b = 0; b < blockCount; b++) {
        var mine = pts.filter(function (p) { return p.block === b; });
        own.push(mine.length ? surface(mine, method, power) : all);
        if (!mine.length) lonely[b] = 1;
      }
      return function (c, k) { return own[blockOf[c]](x0 + (c % nx + (k & 1)) * dx, y0 + (((c / nx) | 0) + (k >> 1)) * dy); };
    }

    /* Surface from well tops alone: take the throws off the tops, make each block's surface, put them back. */
    var thrown = list.filter(function (f) { return f.move; }), sides = null;
    function taper(f, s) { return f.move * (1 - Math.abs(2 * s / f.len - 1)) / 2; }
    function prepare() {
      sides = thrown.map(function (f) {
        var side = new Float64Array(nc), half = new Float64Array(np), c, i, j;
        for (c = 0; c < nc; c++) side[c] = nearest(f, cx(c % nx), cy((c / nx) | 0)).side;
        for (j = 0; j <= ny; j++) for (i = 0; i <= nx; i++) half[j * (nx + 1) + i] = taper(f, nearest(f, x0 + i * dx, y0 + j * dy).s);
        return { side: share(side), half: half };
      });
    }
    function fromWells(picks, method, power) {
      if (!sides) prepare();
      var pts = picks.map(function (p) {
        var z = p.top;
        thrown.forEach(function (f) { var at = nearest(f, p.x, p.y); z -= at.side * taper(f, at.s); });
        return { x: p.x, y: p.y, z: z, block: reach.of[wellCell(p.x, p.y)] };
      });
      var at = perBlock(pts, method, power, reach.of, reach.count), out = new Float64Array(4 * nc);
      for (var q = 0; q < out.length; q++) {
        var z = at(q >> 2, q & 3);
        for (var t = 0; t < sides.length; t++) z += sides[t].side[q] * sides[t].half[nodeOf(q)];
        out[q] = z;
      }
      return out;
    }

    /* Cells whose centre is so close to a trace that a picked horizon is smeared there. */
    var smeared = new Uint8Array(nc), blur = 0.75 * Math.sqrt(dx * dy);
    for (var c2 = 0; c2 < nc; c2++) for (var t2 = 0; t2 < list.length; t2++) if (nearest(list[t2], cx(c2 % nx), cy((c2 / nx) | 0)).d < blur) { smeared[c2] = 1; break; }

    /* A horizon sampled at the cell centres, with the smeared and missing cells filled from their own side of the faults. */
    function field(h) {
      var raw = new Float64Array(nc), V = new Float64Array(nc).fill(NaN), has = new Uint8Array(count), missing = 0, c, d, m, g;
      for (c = 0; c < nc; c++) {
        raw[c] = h(cx(c % nx), cy((c / nx) | 0));
        if (!fin(raw[c])) { raw[c] = NaN; missing++; } else if (!smeared[c]) { V[c] = raw[c]; has[block[c]] = 1; }
      }
      if (missing === nc) return null;
      for (c = 0; c < nc; c++) if (!has[block[c]]) V[c] = raw[c];
      // the steepest step that extrapolation may take in each direction: three times the usual one
      var limit = [0, 2].map(function (dir) {
        var diffs = [];
        for (var c = 0; c < nc; c++) { var e = step(c, dir); if (e >= 0 && fin(V[c]) && fin(V[e])) diffs.push(Math.abs(V[e] - V[c])); }
        diffs.sort(function (a, b) { return a - b; });
        return diffs.length ? 3 * diffs[diffs.length >> 1] + 1e-9 : 0;
      });
      var away = new Uint16Array(nc), todo = [], set, rest;
      for (c = 0; c < nc; c++) if (!fin(V[c])) todo.push(c);
      while (todo.length) {
        set = []; rest = [];
        for (var t = 0; t < todo.length; t++) {
          c = todo[t];
          var slopeSum = 0, slopeN = 0, flatSum = 0, flatN = 0, near = 0;
          for (d = 0; d < 4; d++) {
            var f = step(c, d);
            if (f < 0 || !fin(V[f])) continue;
            var back = f, span = 0;
            for (m = 0; m < 4; m++) { g = step(back, d); if (g < 0 || !fin(V[g])) break; back = g; span++; }
            var lim = limit[d >> 1], slope = span && away[f] < 4 ? Math.max(-lim, Math.min(lim, (V[f] - V[back]) / span)) : 0;
            if (span) { slopeSum += V[f] + slope; slopeN++; } else { flatSum += V[f]; flatN++; }
            near = Math.max(near, away[f] + 1);
          }
          if (slopeN) set.push([c, slopeSum / slopeN, near]); else if (flatN) set.push([c, flatSum / flatN, near]); else rest.push(c);
        }
        if (!set.length) break;
        for (t = 0; t < set.length; t++) { V[set[t][0]] = set[t][1]; away[set[t][0]] = set[t][2]; }
        todo = rest;
      }
      var cut = 0;
      for (c = 0; c < nc; c++) if (!fin(V[c])) cut++;
      if (cut) fillHoles(V, nx, ny); // a whole block without a pick: only the other blocks can fill it
      var gx = new Float64Array(nc), gy = new Float64Array(nc);
      for (c = 0; c < nc; c++) for (d = 0; d < 4; d += 2) {
        var e = step(c, d), w = step(c, d + 1), sum = 0, n = 0;
        if (e >= 0) { sum += V[e] - V[c]; n++; }
        if (w >= 0) { sum += V[c] - V[w]; n++; }
        (d ? gy : gx)[c] = n ? sum / n : 0;
      }
      return {
        missing: missing / nc, cut: cut, corners: share(V, gx, gy),
        at: function (x, y) { // the filled field at a well, on the well's side of the faults
          var c = wellCell(x, y);
          return V[c] + gx[c] * ((x - cx(c % nx)) / dx) + gy[c] * ((y - cy((c / nx) | 0)) / dy);
        }
      };
    }
    return { edges: edges, info: info, list: list, block: block, blocks: count, closedX: closedX, closedY: closedY, spread: spread, toNodes: toNodes, wellCell: wellCell, perBlock: perBlock, fromWells: fromWells, field: field, lonely: lonely, thrown: thrown };
  }

  /* ---------- build ---------- */
  /* input: {wells, x0, x1, y0, y1, cell, layers, surface: 'smooth'|'idw', power, fill: 'idw'|'kriging', range, sill, nugget,
             contact (m, or NaN), bo, horizons: {'top:NAME' | 'base:NAME': function (x, y) -> depth m or NaN},
             faults: [{name, trace: [[x, y], ...], throw}] (optional, see faultPlan)}
     A generator so a page can show progress; build() runs it in one go. */
  function* steps(input) {
    var notes = [], wells = input.wells.filter(function (w) { return fin(w.x) && fin(w.y); });
    input.wells.forEach(function (w) { if (wells.indexOf(w) < 0) notes.push(w.name + ' has no X and Y, so it is left out.'); });
    if (!wells.length) throw new Error('No well has X and Y. A model needs the position of at least one well (XCOORD and YCOORD in the LAS header).');
    var zones = zoneList(wells), whole = false;
    if (!zones.length) {
      whole = true;
      zones = zoneList(wells.map(function (w) { return Object.assign({}, w, { zones: [{ name: 'All logged', top: w.depth[0], base: w.depth[w.depth.length - 1] }], source: w }); }));
      zones[0].picks.forEach(function (p) { p.w = p.w.source; });
      notes.push('No zone tops are loaded, so the whole logged interval of each well is used as one zone. Its top and base only say where logging started and stopped.');
    }
    var S = size({ x0: input.x0, x1: input.x1, y0: input.y0, y1: input.y1, cell: input.cell, layers: input.layers, zones: zones.length });
    if (!S.ok) throw new Error('This grid would have ' + S.n + ' cells. The limit is ' + LIMIT + '. Use larger cells or fewer layers.');
    var nx = S.nx, ny = S.ny, nl = Math.max(1, Math.round(input.layers)), nk = nl * zones.length, nc = nx * ny, n = nc * nk, np = (nx + 1) * (ny + 1);
    var G = { nx: nx, ny: ny, nk: nk, nl: nl, n: n, x0: input.x0, y0: input.y0, dx: S.dx, dy: S.dy, bytes: S.bytes, tops: [], bases: [], zones: zones.map(function (z) { return z.name; }), notes: notes, wholeLog: whole, singular: false, constant: 0, empty: 0 };
    var method = input.surface || 'smooth', hz = input.horizons || {}, i, j, k, z, prev = null, hung = false;
    var F = faultPlan(input, nx, ny, G.dx, G.dy, notes), ns = F ? 4 * nc : np; // ns: depths held per surface
    G.fault = F ? F.edges : []; G.faultInfo = F ? F.info : []; G.block = F ? F.block : new Uint16Array(nc); G.blocks = F ? F.blocks : 1;
    if (F) G.bytes += zones.length * ns * 16;
    function spread(g) { return F ? F.spread(g) : g; }
    function wellSample(pts) { return spread(sample(surface(pts, method, input.power))); }

    function sample(f) { var g = new Float64Array(np); for (var b = 0; b <= ny; b++) for (var a = 0; a <= nx; a++) g[b * (nx + 1) + a] = f(input.x0 + a * G.dx, input.y0 + b * G.dy); return g; }
    function fromHorizon(key, picks, field, label) { // horizon shape, moved to honour the well tops
      var h = hz[key], res = [];
      if (F) return faultedHorizon(h, picks, field, label);
      picks.forEach(function (p) { var v = h(p.x, p.y); if (isFinite(v)) res.push({ x: p.x, y: p.y, z: p[field] - v }); });
      var grid = sample(h), holes = fillHoles(grid, nx + 1, ny + 1);
      if (holes === grid.length) { notes.push(label + ': the horizon has no picks inside the model area, so the well tops alone are used.'); return null; }
      if (holes) notes.push(label + ': the horizon is missing on ' + Math.round(100 * holes / grid.length) + '% of the grid nodes. Those are filled from the neighbouring picks.');
      var fix = res.length ? surface(res, method, input.power) : null;
      if (!res.length) notes.push(label + ': the horizon does not reach any well, so it could not be tied to the well tops.');
      else notes.push(label + ': horizon moved by ' + Math.min.apply(null, res.map(function (r) { return r.z; })).toFixed(1) + ' to ' + Math.max.apply(null, res.map(function (r) { return r.z; })).toFixed(1) + ' m to match the well tops.');
      if (fix) for (var b = 0; b <= ny; b++) for (var a = 0; a <= nx; a++) grid[b * (nx + 1) + a] += fix(input.x0 + a * G.dx, input.y0 + b * G.dy);
      return grid;
    }
    function faultedHorizon(h, picks, field, label) {
      var V = F.field(h);
      if (!V) { notes.push(label + ': the horizon has no picks inside the model area, so the well tops alone are used.'); return null; }
      if (V.missing) notes.push(label + ': the horizon is missing on ' + Math.round(100 * V.missing) + '% of the grid cells. Those are filled from the neighbouring picks on the same side of the faults.');
      if (V.cut) notes.push(label + ': a fault block has no pick of this horizon, so it is filled from the other blocks and its offset there is not real.');
      var res = [];
      picks.forEach(function (p) {
        var v = h(p.x, p.y), inside = p.x >= input.x0 && p.x <= input.x1 && p.y >= input.y0 && p.y <= input.y1;
        if (isFinite(v)) res.push({ x: p.x, y: p.y, z: p[field] - (inside ? V.at(p.x, p.y) : v), block: F.block[F.wellCell(p.x, p.y)] });
      });
      var out = V.corners;
      if (!res.length) { notes.push(label + ': the horizon does not reach any well, so it could not be tied to the well tops.'); return out; }
      notes.push(label + ': horizon moved by ' + Math.min.apply(null, res.map(function (r) { return r.z; })).toFixed(1) + ' to ' + Math.max.apply(null, res.map(function (r) { return r.z; })).toFixed(1) + ' m to match the well tops.');
      var fix = F.perBlock(res, method, input.power, F.block, F.blocks);
      for (var q = 0; q < out.length; q++) out[q] += fix(q >> 2, q & 3);
      return out;
    }
    /* Picks of zone z and the zone above, from the wells that have both. */
    function pairs(z) { var out = []; zones[z].picks.forEach(function (p) { var q = zones[z - 1].picks.filter(function (r) { return r.w === p.w; })[0]; if (q) out.push({ x: p.x, y: p.y, z: Math.max(0, p.top - q.base) }); }); return out; }
    function thick(picks) { return picks.map(function (p) { return { x: p.x, y: p.y, z: p.base - p.top }; }); }
    var own = [];
    for (z = 0; z < zones.length; z++) {
      var picks = zones[z].picks, name = zones[z].name;
      var missing = wells.filter(function (w) { return !picks.some(function (p) { return p.w === w; }); });
      if (missing.length) notes.push(name + ' is not picked in ' + missing.map(function (w) { return w.name; }).join(', ') + '. Its surfaces come from the other wells only. This is not the same as the zone being absent there.');
      var top = null, base = null, tried = false;
      if (hz['top:' + name]) top = fromHorizon('top:' + name, picks, 'top', 'Top ' + name);
      own.push(!!top || !!hz['base:' + name]);
      var gaps = !top && z && hung ? pairs(z) : [];
      if (gaps.length) { // below a horizon: hang the zone from the surface above, so the two keep the thickness seen in the wells
        var gs = wellSample(gaps); top = new Float64Array(ns); for (k = 0; k < ns; k++) top[k] = prev[k] + Math.max(0, gs[k]);
        notes.push('Top ' + name + ' has no horizon of its own, so it follows the zone above, at the distance the wells show.');
      } else if (top) hung = true;
      if (F && !top && hz['base:' + name]) { // the base carries the fault offset, so the top follows it at the thickness in the wells
        tried = true; base = fromHorizon('base:' + name, picks, 'base', 'Base ' + name);
        if (base) { hung = true; var tb = wellSample(thick(picks)); top = new Float64Array(ns); for (k = 0; k < ns; k++) top[k] = base[k] - Math.max(0, tb[k]); }
      }
      if (!top) top = F ? F.fromWells(picks, method, input.power) : sample(surface(picks.map(function (p) { return { x: p.x, y: p.y, z: p.top }; }), method, input.power));
      if (!tried && hz['base:' + name]) { base = fromHorizon('base:' + name, picks, 'base', 'Base ' + name); if (base) hung = true; }
      if (!base) { var th = wellSample(thick(picks)); base = new Float64Array(ns); for (k = 0; k < ns; k++) base[k] = top[k] + Math.max(0, th[k]); }
      G.tops.push(top); G.bases.push(base); prev = base;
    }
    /* Zones above the first horizon hang from it the same way, upwards. */
    var first = own.indexOf(true);
    for (z = first - 1; z >= 0; z--) {
      var up = pairs(z + 1);
      if (!up.length) break;
      var ug = wellSample(up), ut = wellSample(thick(zones[z].picks));
      for (k = 0; k < ns; k++) { G.bases[z][k] = G.tops[z + 1][k] - Math.max(0, ug[k]); G.tops[z][k] = G.bases[z][k] - Math.max(0, ut[k]); }
      notes.push(zones[z].name + ' has no horizon of its own, so it follows the zone below, at the distance the wells show.');
    }
    for (z = 0; z < zones.length; z++) {
      var crossed = 0, T = G.tops[z], Bs = G.bases[z];
      for (k = 0; k < ns; k++) { if (z && T[k] < G.bases[z - 1][k] - 1e-6) { T[k] = G.bases[z - 1][k]; crossed++; } if (Bs[k] < T[k]) Bs[k] = T[k]; }
      if (crossed > 0) notes.push(zones[z].name + ': its top crossed the zone above on ' + crossed + (F ? ' cell corners' : ' grid nodes') + ' and was pushed down there.');
    }
    if (F) {
      if (Object.keys(F.lonely).length) notes.push('A fault block has no well. Its depths lean on the wells of the other blocks' + (F.thrown.length ? ' and on the throws given.' : ', and on the horizons where there are any.'));
      if (F.thrown.length && own.every(Boolean)) notes.push('The throws given are not used on surfaces that have a horizon: the horizon carries the offset there.');
    }
    yield 0.15;

    /* Upscale: each log sample goes to the column the well stands in, and to the layer at the same proportional position in its zone. */
    var acc = {}, outside = [];
    G.wellsAt = []; G.samples = [];
    var zoneSum = zones.map(function () { return blank(); });
    function blank() { return { h: 0, net: 0, hp: 0, p: 0, hs: 0, s: 0, hv: 0, v: 0 }; }
    function add(a, h, phi, sw, vsh, res) {
      if (res === 0 || res === 1) { a.h += h; if (res === 1) a.net += h; }
      if (res === 1 && isFinite(phi)) { a.hp += h; a.p += phi * h; if (isFinite(sw) && phi > 0) { a.hs += phi * h; a.s += sw * phi * h; } }
      if (isFinite(vsh)) { a.hv += h; a.v += vsh * h; }
    }
    function value(a) { return { PHIE: a.hp > 0 ? a.p / a.hp : NaN, SW: a.hs > 0 ? a.s / a.hs : NaN, VSH: a.hv > 0 ? a.v / a.hv : NaN, NTG: a.h > 0 ? a.net / a.h : NaN }; }
    wells.forEach(function (w) {
      i = Math.floor((w.x - input.x0) / G.dx); j = Math.floor((w.y - input.y0) / G.dy);
      if (i === nx && w.x - input.x1 < 1e-6) i = nx - 1; if (j === ny && w.y - input.y1 < 1e-6) j = ny - 1;
      if (i < 0 || j < 0 || i >= nx || j >= ny) { outside.push(w.name); return; }
      G.wellsAt.push({ name: w.name, i: i, j: j, x: w.x, y: w.y });
      var f = factor(w), c = w.calc, d = w.depth;
      zones.forEach(function (zn, z) {
        var p = zn.picks.filter(function (q) { return q.w === w; })[0];
        if (!p || !(p.base > p.top)) return;
        for (var s = 0; s < d.length; s++) {
          if (d[s] < p.mdTop || d[s] > p.mdBase || (d[s] === p.mdBase && !whole)) continue;
          var h = w.h[s] * f; if (!(h > 0)) continue;
          var l = Math.max(0, Math.min(nl - 1, Math.floor((tvdssAt(w, d[s]) - p.top) / (p.base - p.top) * nl)));
          var key = ((z * nl + l) * ny + j) * nx + i, a = acc[key] || (acc[key] = blank());
          var phi = c.PHIE ? c.PHIE[s] : NaN, sw = c.SW ? c.SW[s] : NaN, vsh = c.VSH ? c.VSH[s] : NaN, res = c.RES ? c.RES[s] : NaN;
          var wc = input.contactAt ? input.contactAt(w.name, zn.name) : input.contact;
          if (fin(wc) && tvdssAt(w, d[s]) > wc) sw = NaN; // water below the contact is taken out by the contact, so its Sw must not thin the oil above
          add(a, h, phi, sw, vsh, res); add(zoneSum[z], h, phi, sw, vsh, res);
          G.samples.push({ z: z, cell: key, w: w.name, d: tvdssAt(w, d[s]), K: c.PERM ? c.PERM[s] : NaN, F: c.FACIES ? c.FACIES[s] : NaN, h: h, PHIE: phi, SW: sw, VSH: vsh, NTG: res === 1 ? 1 : res === 0 ? 0 : NaN });
        }
      });
    });
    if (outside.length) notes.push(outside.join(', ') + (outside.length > 1 ? ' stand' : ' stands') + ' outside the model area, so the logs there are not used.');
    G.up = {};
    Object.keys(acc).forEach(function (key) { var v = value(acc[key]); v.h = acc[key].h; v.net = acc[key].net; G.up[key] = v; });
    G.zoneLog = zoneSum.map(value);
    yield 0.3;

    /* Fill between wells, one layer at a time. */
    var P = ['PHIE', 'SW', 'VSH', 'NTG'], opt = { method: input.fill || 'idw', power: input.power, range: input.range, sill: input.sill, nugget: input.nugget }, cache = {};
    P.forEach(function (p) { G[p] = new Float32Array(n).fill(NaN); });
    var keys = Object.keys(G.up).map(Number).sort(function (a, b) { return a - b; }), byLayer = [];
    for (k = 0; k < nk; k++) byLayer.push([]);
    keys.forEach(function (key) { byLayer[(key / nc) | 0].push(key); });
    function weightsFor(cols) {
      var id = cols.join(',');
      if (cache[id]) return cache[id];
      var pts = cols.map(function (c) { return { x: (c % nx + 0.5) * G.dx, y: (((c / nx) | 0) + 0.5) * G.dy }; }), f = weighter(pts, opt), m = new Float64Array(nc * cols.length);
      if (f.singular) G.singular = true;
      for (var c = 0; c < nc; c++) { var w = f((c % nx + 0.5) * G.dx, (((c / nx) | 0) + 0.5) * G.dy); for (var q = 0; q < cols.length; q++) m[c * cols.length + q] = w[q]; }
      return (cache[id] = m);
    }
    for (k = 0; k < nk; k++) {
      z = (k / nl) | 0;
      for (var pi = 0; pi < P.length; pi++) {
        var prop = P[pi], cols = [], vals = [], out = G[prop], off = k * nc;
        for (var q = 0; q < byLayer[k].length; q++) { var v = G.up[byLayer[k][q]][prop]; if (isFinite(v)) { cols.push(byLayer[k][q] - off); vals.push(v); } }
        if (!cols.length) { var zv = G.zoneLog[z][prop]; if (prop === 'NTG' && !isFinite(zv)) zv = 0; out.fill(zv, off, off + nc); if (prop === 'NTG') G.constant++; continue; }
        var m = cols.length, lo = Math.min.apply(null, vals), hi = Math.max.apply(null, vals);
        if (m === 1) { out.fill(vals[0], off, off + nc); continue; }
        var W = weightsFor(cols);
        for (var c = 0; c < nc; c++) { var s = 0; for (q = 0; q < m; q++) s += W[c * m + q] * vals[q]; out[off + c] = s < lo ? lo : s > hi ? hi : s; }
      }
      if (k % 4 === 3) yield 0.3 + 0.55 * (k + 1) / nk;
    }
    G.act = new Uint8Array(n);
    var zmin = Infinity, zmax = -Infinity;
    for (k = 0; k < nk; k++) {
      z = (k / nl) | 0;
      for (j = 0; j < ny; j++) for (i = 0; i < nx; i++) {
        var p0 = j * (nx + 1) + i, p1 = p0 + 1, p2 = p0 + nx + 1, p3 = p2 + 1, T = G.tops[z], B = G.bases[z];
        if (F) { p0 = 4 * (j * nx + i); p1 = p0 + 1; p2 = p0 + 2; p3 = p0 + 3; }
        var th = (B[p0] - T[p0] + B[p1] - T[p1] + B[p2] - T[p2] + B[p3] - T[p3]) / 4;
        G.act[(k * ny + j) * nx + i] = th > 1e-4 ? 1 : 0;
      }
    }
    G.tops.forEach(function (t) { for (var q = 0; q < t.length; q++) if (t[q] < zmin) zmin = t[q]; });
    G.bases.forEach(function (t) { for (var q = 0; q < t.length; q++) if (t[q] > zmax) zmax = t[q]; });
    G.zmin = zmin; G.zmax = zmax;
    // with faults the depths are per cell corner; tops and bases stay as the node averages of them, for maps
    if (F) { G.cornerTop = G.tops; G.cornerBase = G.bases; G.tops = G.cornerTop.map(F.toNodes); G.bases = G.cornerBase.map(F.toNodes); }
    setContact(G, input.contact);
    G.used = wells.length - outside.length;
    yield 1;
    return G;
  }
  function build(input) { var it = steps(input), r; do { r = it.next(); } while (!r.done); return r.value; }

  /* The contact in map cell p of zone z. G.cmap holds one per zone and map cell when the contact differs between areas. */
  function contactOf(G, z, p) { return G.cmap ? G.cmap[z * G.nx * G.ny + p] : G.contact; }
  /* G.up[n] = share of cell n above the water contact; all 1 when there is no contact. */
  function setContact(G, contact) {
    G.contact = fin(contact) ? contact : NaN;
    var a = G.above = new Float32Array(G.n).fill(1);
    if (!fin(contact) && !G.cmap) return;
    for (var k = 0; k < G.nk; k++) for (var j = 0; j < G.ny; j++) for (var i = 0; i < G.nx; i++) { var c = contactOf(G, (k / G.nl) | 0, j * G.nx + i); if (fin(c)) a[(k * G.ny + j) * G.nx + i] = above(corners(G, i, j, k), c); }
  }
  /* The deepest depth below sea level with a pay sample, in any well. */
  function lowestPay(wells) {
    var best = null;
    wells.forEach(function (w) { var p = w.calc && w.calc.PAY; if (!p) return; for (var i = w.depth.length - 1; i >= 0; i--) if (p[i] === 1) { var z = tvdssAt(w, w.depth[i] + w.h[i] / 2); if (!best || z > best.z) best = { z: z, well: w.name }; break; } });
    return best;
  }

  /* One cell: everything a student needs to redo its volume by hand. */
  function cell(G, i, j, k, bo) {
    var id = (k * G.ny + j) * G.nx + i, c = corners(G, i, j, k), V = volume(G, i, j, k), ntg = G.NTG[id], phi = G.PHIE[id], sw = G.SW[id], f = G.above[id];
    var hc = fin(phi) && fin(sw) && fin(ntg) ? V * f * ntg * phi * (1 - sw) : 0;
    return { id: id, i: i, j: j, k: k, zone: G.zones[(k / G.nl) | 0], x: G.x0 + (i + 0.5) * G.dx, y: G.y0 + (j + 0.5) * G.dy, top: (c[0] + c[1] + c[2] + c[3]) / 4, base: (c[4] + c[5] + c[6] + c[7]) / 4, bulk: V, ntg: ntg, phi: phi, sw: sw, vsh: G.VSH[id], above: f, hcpv: hc, stoiip: hc / (bo || 1), block: G.block[j * G.nx + i], atWell: !!G.up[id], active: !!G.act[id] };
  }
  /* Volumes per zone and in total, m3. stoiip is at surface conditions (hcpv / bo). blocks holds the same per fault block. */
  function volumes(G, bo) {
    function row(name) { return { zone: name, cells: 0, bulk: 0, net: 0, pore: 0, hcBulk: 0, hcpv: 0, stoiip: 0, stb: 0, noData: 0 }; }
    function table() { return { zones: G.zones.map(row), total: row('All zones') }; }
    var all = table(), blocks = [];
    for (var b = 0; b < G.blocks; b++) blocks.push(table());
    function count(r, V, ntg, phi, sw, f) {
      r.cells++; r.bulk += V; r.net += V * ntg; r.hcBulk += V * f;
      if (ntg > 0 && !(fin(phi) && fin(sw))) r.noData++;
      if (fin(phi)) r.pore += V * ntg * phi;
      if (fin(phi) && fin(sw)) r.hcpv += V * ntg * f * phi * (1 - sw);
    }
    for (var k = 0; k < G.nk; k++) {
      var z = (k / G.nl) | 0;
      for (var j = 0; j < G.ny; j++) for (var i = 0; i < G.nx; i++) {
        var id = (k * G.ny + j) * G.nx + i;
        if (!G.act[id]) continue;
        var V = volume(G, i, j, k), ntg = G.NTG[id] || 0, phi = G.PHIE[id], sw = G.SW[id], f = G.above[id];
        count(all.zones[z], V, ntg, phi, sw, f); count(blocks[G.block[j * G.nx + i]].zones[z], V, ntg, phi, sw, f);
      }
    }
    [all].concat(blocks).forEach(function (t) { t.zones.forEach(function (r) { r.stoiip = r.hcpv / (bo || 1); r.stb = r.stoiip * BBL; ['cells', 'bulk', 'net', 'pore', 'hcBulk', 'hcpv', 'stoiip', 'stb', 'noData'].forEach(function (q) { t.total[q] += r[q]; }); }); });
    return { zones: all.zones, total: all.total, blocks: blocks };
  }
  /* Upscaled against log, per property: thickness means and histograms over the cells the wells pass through. */
  function check(G, prop, bins) {
    var lo = 0, hi = prop === 'PHIE' ? 0.4 : 1, nb = bins || 16, log = new Float64Array(nb), up = new Float64Array(nb), ls = 0, lw = 0, us = 0, uw = 0;
    function bin(v) { return Math.max(0, Math.min(nb - 1, Math.floor((v - lo) / (hi - lo) * nb))); }
    function weight(s) { // the same weights the upscaling used, so the two means can match
      if (prop === 'NTG' || prop === 'VSH') return s.h;
      if (s.NTG !== 1) return 0;
      return prop === 'PHIE' ? s.h : isFinite(s.PHIE) ? s.h * s.PHIE : 0;
    }
    var cellW = {};
    G.samples.forEach(function (s) { var v = s[prop], w = weight(s); if (!isFinite(v) || !(w > 0)) return; log[bin(v)] += s.h; ls += v * w; lw += w; var c = cellW[s.cell] || (cellW[s.cell] = [0, 0]); c[0] += w; c[1] += s.h; });
    Object.keys(cellW).forEach(function (key) { var v = G.up[key][prop]; if (!isFinite(v)) return; up[bin(v)] += cellW[key][1]; us += v * cellW[key][0]; uw += cellW[key][0]; });
    var lt = log.reduce(function (a, b) { return a + b; }, 0), ut = up.reduce(function (a, b) { return a + b; }, 0);
    return { lo: lo, hi: hi, log: Array.from(log, function (v) { return lt ? v / lt : 0; }), up: Array.from(up, function (v) { return ut ? v / ut : 0; }), logMean: lw ? ls / lw : NaN, upMean: uw ? us / uw : NaN, cells: Object.keys(cellW).length };
  }

  /* ---------- outer faces of the cells that are shown ---------- */
  /* show: Uint8Array(n). Returns faces [cell, side]; sides: 0 top, 1 bottom, 2 west, 3 east, 4 south, 5 north. */
  function faces(G, show, k0, k1, out) {
    var nx = G.nx, ny = G.ny, nc = nx * ny;
    out = out || [];
    function gap(k) { // true when layer k does not start where layer k - 1 ends
      if (k % G.nl) return false;
      var z = k / G.nl, a = (G.cornerBase || G.bases)[z - 1], b = (G.cornerTop || G.tops)[z];
      for (var q = 0; q < a.length; q += 1) if (b[q] - a[q] > 0.01) return true;
      return false;
    }
    // beside a fault the neighbour may sit higher or lower and leave this side open
    function open(i, j, k, di, dj) {
      if (!G.cornerTop) return false;
      var a = corners(G, i, j, k), b = corners(G, i + di, j + dj, k), mine = di < 0 ? [0, 2] : di > 0 ? [1, 3] : dj < 0 ? [0, 1] : [2, 3], theirs = di < 0 ? [1, 3] : di > 0 ? [0, 2] : dj < 0 ? [2, 3] : [0, 1];
      for (var q = 0; q < 2; q++) if (Math.abs(a[mine[q]] - b[theirs[q]]) > 0.01 || Math.abs(a[mine[q] + 4] - b[theirs[q] + 4]) > 0.01) return true;
      return false;
    }
    for (var k = k0 === undefined ? 0 : k0; k < (k1 === undefined ? G.nk : k1); k++) {
      var gu = k > 0 && gap(k), gd = k < G.nk - 1 && gap(k + 1);
      for (var j = 0; j < ny; j++) for (var i = 0; i < nx; i++) {
        var id = k * nc + j * nx + i;
        if (!show[id]) continue;
        if (k === 0 || gu || !show[id - nc]) out.push(id, 0);
        if (k === G.nk - 1 || gd || !show[id + nc]) out.push(id, 1);
        if (i === 0 || !show[id - 1] || open(i, j, k, -1, 0)) out.push(id, 2);
        if (i === nx - 1 || !show[id + 1] || open(i, j, k, 1, 0)) out.push(id, 3);
        if (j === 0 || !show[id - nx] || open(i, j, k, 0, -1)) out.push(id, 4);
        if (j === ny - 1 || !show[id + nx] || open(i, j, k, 0, 1)) out.push(id, 5);
      }
    }
    return out;
  }
  /* The four corners of a face as [x, y, z] relative to the grid origin, going round. */
  function quad(G, id, side) {
    var nc = G.nx * G.ny, k = (id / nc) | 0, r = id - k * nc, j = (r / G.nx) | 0, i = r - j * G.nx, c = corners(G, i, j, k);
    var x0 = i * G.dx, x1 = x0 + G.dx, y0 = j * G.dy, y1 = y0 + G.dy;
    var P = [[x0, y0, c[0]], [x1, y0, c[1]], [x0, y1, c[2]], [x1, y1, c[3]], [x0, y0, c[4]], [x1, y0, c[5]], [x0, y1, c[6]], [x1, y1, c[7]]];
    var Q = [[0, 1, 3, 2], [4, 5, 7, 6], [0, 2, 6, 4], [1, 3, 7, 5], [0, 1, 5, 4], [2, 3, 7, 6]][side];
    return [P[Q[0]], P[Q[1]], P[Q[2]], P[Q[3]]];
  }
  /* Contour segments of node values (nx+1 by ny+1). Returns [x0, y0, x1, y1, level, ...] in node units. */
  function contours(g, nx, ny, levels) {
    var out = [];
    levels.forEach(function (lv) {
      for (var j = 0; j < ny; j++) for (var i = 0; i < nx; i++) {
        var p = j * (nx + 1) + i, v = [g[p] - lv, g[p + 1] - lv, g[p + nx + 2] - lv, g[p + nx + 1] - lv], at = [[i, j], [i + 1, j], [i + 1, j + 1], [i, j + 1]], cut = [];
        for (var e = 0; e < 4; e++) { var a = v[e], b = v[(e + 1) % 4]; if ((a < 0) !== (b < 0)) { var t = a / (a - b), P = at[e], Q = at[(e + 1) % 4]; cut.push([P[0] + (Q[0] - P[0]) * t, P[1] + (Q[1] - P[1]) * t]); } }
        for (var c = 0; c + 1 < cut.length; c += 2) out.push(cut[c][0], cut[c][1], cut[c + 1][0], cut[c + 1][1], lv);
      }
    });
    return out;
  }

  /* The same from corner depths (4 * nx * ny, order sw, se, nw, ne), each cell on its own, so nothing is drawn
     across a fault. For a faulted grid: contoursCells(G.cornerTop[z], G.nx, G.ny, levels). */
  function contoursCells(a, nx, ny, levels) {
    var out = [], one = new Float64Array(4);
    for (var j = 0; j < ny; j++) for (var i = 0; i < nx; i++) {
      var q = 4 * (j * nx + i);
      for (var c = 0; c < 4; c++) one[c] = a[q + c];
      var cut = contours(one, 1, 1, levels);
      for (var t = 0; t < cut.length; t += 5) out.push(cut[t] + i, cut[t + 1] + j, cut[t + 2] + i, cut[t + 3] + j, cut[t + 4]);
    }
    return out;
  }
  /* Who touches whom across fault number n (the index in input.faults), for an Allan diagram. One entry for each closed
     edge and each pair of active cells that overlap in depth across it. along: metres from the start of the trace to the
     edge. top and base: the overlap, mean of the two ends of the edge. area = edge length * (base - top), m2. */
  function juxtaposition(G, n) {
    var out = [], nx = G.nx, nc = nx * G.ny, f = G.faultInfo && G.faultInfo[n];
    (G.fault || []).forEach(function (e, edge) {
      if (e[2] !== n) return;
      var a = e[0], b = e[1], ai = a % nx, aj = (a / nx) | 0, east = b === a + 1 && ai < nx - 1; // b is east of a, else north
      var mine = east ? [1, 3] : [2, 3], theirs = east ? [0, 2] : [0, 1], length = east ? G.dy : G.dx;
      var along = nearest(f, G.x0 + (ai + (east ? 1 : 0.5)) * G.dx, G.y0 + (aj + (east ? 0.5 : 1)) * G.dy).s;
      var B = [], k;
      for (k = 0; k < G.nk; k++) B.push(G.act[k * nc + b] ? corners(G, b % nx, (b / nx) | 0, k) : null);
      for (var ka = 0; ka < G.nk; ka++) {
        if (!G.act[ka * nc + a]) continue;
        var A = corners(G, ai, aj, ka);
        for (k = 0; k < G.nk; k++) {
          if (!B[k]) continue;
          var top = 0, thick = 0;
          for (var q = 0; q < 2; q++) {
            var t = Math.max(A[mine[q]], B[k][theirs[q]]), d = Math.min(A[mine[q] + 4], B[k][theirs[q] + 4]);
            top += t / 2; thick += Math.max(0, d - t) / 2;
          }
          if (thick > 1e-6) out.push({ edge: edge, along: along, a: ka * nc + a, b: k * nc + b, top: top, base: top + thick, area: length * thick });
        }
      }
    });
    return out;
  }

  /* ---------- export ---------- */
  function csv(G) {
    var out = ['i,j,k,zone,x_m,y_m,top_m_bsl,base_m_bsl,bulk_m3,NTG,PHIE,SW,VSH,share_above_contact,hcpv_m3'];
    function f(v, d) { return isFinite(v) ? v.toFixed(d) : ''; }
    for (var k = 0; k < G.nk; k++) for (var j = 0; j < G.ny; j++) for (var i = 0; i < G.nx; i++) {
      if (!G.act[(k * G.ny + j) * G.nx + i]) continue;
      var c = cell(G, i, j, k, 1), name = /[",]/.test(c.zone) ? '"' + c.zone.replace(/"/g, '""') + '"' : c.zone;
      out.push([i + 1, j + 1, k + 1, name, f(c.x, 2), f(c.y, 2), f(c.top, 3), f(c.base, 3), f(c.bulk, 2), f(c.ntg, 4), f(c.phi, 4), f(c.sw, 4), f(c.vsh, 4), f(c.above, 4), f(c.hcpv, 2)].join(','));
    }
    return out.join('\r\n') + '\r\n';
  }
  /* Corner point grid for Eclipse style readers. SWAT includes the water below the contact. */
  function grdecl(G) {
    var nx = G.nx, ny = G.ny, nk = G.nk, out = ['-- Openhole static model. Units metres, depth positive down. I east, J north, K down.', '-- Depths are below sea level. SWAT is water below the contact and log Sw above it.', 'SPECGRID', nx + ' ' + ny + ' ' + nk + ' 1 F /', '', 'COORD'];
    var line = [];
    function put(s) { line.push(s); if (line.length === 8) { out.push(line.join(' ')); line = []; } }
    function end() { if (line.length) { out.push(line.join(' ')); line = []; } out.push('/', ''); }
    var i, j, k, a, b, l;
    for (j = 0; j <= ny; j++) for (i = 0; i <= nx; i++) { var x = (G.x0 + i * G.dx).toFixed(3), y = (G.y0 + j * G.dy).toFixed(3); put(x); put(y); put(G.zmin.toFixed(3)); put(x); put(y); put(G.zmax.toFixed(3)); }
    end(); out.push('ZCORN');
    for (k = 0; k < nk; k++) for (l = 0; l < 2; l++) for (j = 0; j < ny; j++) for (b = 0; b < 2; b++) for (i = 0; i < nx; i++) for (a = 0; a < 2; a++) put(cornerZ(G, (k / G.nl) | 0, k % G.nl + l, i, j, a + 2 * b).toFixed(4));
    end();
    function prop(name, fn) { out.push(name); for (var q = 0; q < G.n; q++) put(fn(q)); end(); }
    prop('ACTNUM', function (q) { return G.act[q] ? '1' : '0'; });
    if (G.fault && G.fault.length) faultRecords(G, out);
    prop('PORO', function (q) { return isFinite(G.PHIE[q]) ? G.PHIE[q].toFixed(4) : '0'; });
    prop('NTG', function (q) { return isFinite(G.NTG[q]) ? G.NTG[q].toFixed(4) : '0'; });
    if (G.PERM) prop('PERMX', function (q) { return G.PERM[q] > 0 ? G.PERM[q].toPrecision(4) : '0'; });
    if (G.fill && G.fill.codes && G.fill.codes.length > 1) prop('FACIES', function (q) { return G.FAC[q] === 255 ? '0' : String(G.FAC[q]); });
    prop('SWAT', function (q) { var f = G.above[q], s = isFinite(G.SW[q]) ? G.SW[q] : 1; return (f * s + 1 - f).toFixed(4); });
    return out.join('\n') + '\n';
  }
  /* FAULTS records: name, I1, I2, J1, J2, K1, K2, face, counted from 1. Face X or Y: the side of the cell towards
     larger I or J. Item order as read by OPM Flow (opm-common, FaultCollection.cpp). Names are cut to 8 characters. */
  function faultRecords(G, out) {
    var used = {};
    out.push('FAULTS');
    G.faultInfo.forEach(function (f, n) {
      var runs = { X: {}, Y: {} }, any = false;
      G.fault.forEach(function (e) {
        if (e[2] !== n) return;
        var i = e[0] % G.nx, j = (e[0] / G.nx) | 0, face = e[1] === e[0] + 1 && i < G.nx - 1 ? 'X' : 'Y', key = face === 'X' ? i : j;
        (runs[face][key] || (runs[face][key] = [])).push(face === 'X' ? j : i); any = true;
      });
      if (!any) return;
      var name = String(f.name).replace(/[^A-Za-z0-9_]+/g, '_').slice(0, 8), base = name.slice(0, 6);
      for (var t = 1; used[name]; t++) name = base + '_' + t;
      used[name] = 1;
      ['X', 'Y'].forEach(function (face) {
        Object.keys(runs[face]).forEach(function (key) {
          var list = runs[face][key].sort(function (a, b) { return a - b; });
          for (var a = 0, b = 0; a < list.length; a = ++b) {
            while (b + 1 < list.length && list[b + 1] === list[b] + 1) b++;
            var line = +key + 1, from = list[a] + 1, to = list[b] + 1;
            out.push("'" + name + "' " + (face === 'X' ? [line, line, from, to] : [from, to, line, line]).join(' ') + ' 1 ' + G.nk + " '" + face + "' /");
          }
        });
      });
    });
    out.push('/', '');
  }
  function readGrdecl(text) {
    var tok = text.replace(/--[^\n]*/g, ' ').split(/\s+/).filter(Boolean), o = {};
    function bare(s) { return s.replace(/'/g, ''); }
    for (var t = 0; t < tok.length;) { var key = tok[t++], v = [];
      if (key === 'FAULTS') { // records each ended by a slash, the block by one more
        while (t < tok.length && tok[t] !== '/') { var rec = []; while (t < tok.length && tok[t] !== '/') rec.push(tok[t++]); t++; v.push([bare(rec[0])].concat(rec.slice(1, 7).map(Number), bare(rec[7]))); }
        t++; o.FAULTS = v; continue;
      }
      while (t < tok.length && tok[t] !== '/') { var m = /^(\d+)\*(.+)$/.exec(tok[t]); if (m) for (var r = 0; r < +m[1]; r++) v.push(m[2]); else v.push(tok[t]); t++; } t++; o[key] = key === 'SPECGRID' ? v : v.map(Number); }
    var nx = +o.SPECGRID[0], ny = +o.SPECGRID[1], nk = +o.SPECGRID[2];
    function pillar(i, j) { var p = (j * (nx + 1) + i) * 6; return [o.COORD[p], o.COORD[p + 1]]; }
    o.nx = nx; o.ny = ny; o.nk = nk;
    o.volume = function (i, j, k) { // upright pillars
      var a = pillar(i, j), b = pillar(i + 1, j), c = pillar(i, j + 1), area = Math.abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])), s = 0;
      for (var dj = 0; dj < 2; dj++) for (var di = 0; di < 2; di++) { var at = (2 * j + dj) * 2 * nx + 2 * i + di, top = o.ZCORN[2 * k * 4 * nx * ny + at], bot = o.ZCORN[(2 * k + 1) * 4 * nx * ny + at]; s += (bot - top) / 4; }
      return area * s;
    };
    return o;
  }

  var api = { LIMIT: LIMIT, BBL: BBL, tvdssAt: tvdssAt, zoneList: zoneList, lu: lu, variogram: variogram, weighter: weighter, surface: surface, timeDepth: timeDepth, size: size, cellFor: cellFor, corners: corners, volume: volume, above: above, fillHoles: fillHoles, steps: steps, build: build, setContact: setContact, contactOf: contactOf, lowestPay: lowestPay, cell: cell, volumes: volumes, check: check, faces: faces, quad: quad, contours: contours, contoursCells: contoursCells, juxtaposition: juxtaposition, csv: csv, grdecl: grdecl, readGrdecl: readGrdecl };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.OHModel = api;
})(typeof window === 'undefined' ? globalThis : window);
