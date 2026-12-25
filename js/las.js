/* Reading and writing LAS 1.2/2.0 files, plus small CSV helpers. No DOM in here. */
(function (root) {
  'use strict';

  // Curve roles and the mnemonics that usually carry them, best choice first.
  var ALIASES = {
    GR: ['GR', 'GRC', 'SGR', 'HGR', 'ECGR', 'GRD', 'GRS', 'CGR', 'GAMMA', 'GAPI'],
    RT: ['RT', 'RDEP', 'HLLD', 'LLD', 'RLA5', 'AT90', 'AHT90', 'ILD', 'RESD', 'HRD', 'HDRS', 'P40H', 'RILD', 'RD'],
    RM: ['RMED', 'HLLS', 'LLS', 'RLA3', 'AT30', 'AHT30', 'ILM', 'RESM', 'HRM', 'HMRS', 'P28H', 'RILM', 'RS', 'HRS', 'RM'],
    RXO: ['RXO', 'RXOZ', 'MSFL', 'RMIC', 'LL8', 'SFLU', 'SFL', 'RESS', 'SN', 'AT10'],
    RHOB: ['RHOB', 'RHOZ', 'ZDEN', 'DEN', 'DENS', 'ROBB'],
    NPHI: ['NPHI', 'TNPH', 'NPOR', 'TNPHI', 'HNPO', 'CNC', 'CNCF', 'NPHILS', 'NEU', 'SNP', 'NPHISS', 'NPHIE'],
    DT: ['DT', 'DTC', 'DTCO', 'DT4P', 'AC', 'HAC', 'BHC', 'SONIC'],
    CALI: ['CALI', 'HCAL', 'CAL', 'CALS', 'CALD', 'HDAR', 'C1'],
    BS: ['BS', 'BIT', 'BITSIZE'],
    DRHO: ['DRHO', 'HDRA', 'ZCOR', 'DENC'],
    PEF: ['PEF', 'PEFZ', 'PE', 'PEF8', 'PHOTOE'],
    SP: ['SP', 'SSP']
  };

  function isFeet(u) { return /^(f|ft|feet|foot)$/i.test((u || '').trim().replace(/\.$/, '')); }

  /* The letter of a section. LAS 3.0 names its log sections ~Log_..., and its core, tops and other tables are left out. */
  function sectionOf(t) {
    var word = (t.slice(1).split(/[\s|]+/)[0] || '').toUpperCase();
    if (/^LOG_DEF/.test(word)) return 'C';
    if (/^LOG_DATA/.test(word)) return 'A';
    if (/^LOG_PARAM/.test(word)) return 'P';
    if (/^(?!ASCII|CURVE|PARAMETER|WELL|VERSION)[A-Z0-9]+_(DEF|DATA|PARAM)/.test(word)) return 'O';
    return word[0] || '';
  }
  /* The values on one data line. Commas and tabs can leave a value empty; some files write decimals with a comma. */
  function values(t, n, wrapped, dlm) {
    var sep = dlm === 'TAB' ? '\t' : t.indexOf(',') >= 0 ? ',' : null;
    if (!wrapped && sep) {
      var f = t.split(sep).map(function (x) { return x.trim(); });
      if (f.length === n + 1 && f[n] === '') f.pop();
      if (f.length === n && !f.some(function (x) { return /\s/.test(x); })) return f.map(function (x) { return x || 'NaN'; });
      f = t.split(/\s+/);
      if (n > 1 && f.length === n && f.every(function (x) { return /^[-+]?\d+(,\d+)?$/.test(x); })) return f.map(function (x) { return x.replace(',', '.'); });
    }
    return t.split(/[\s,]+/).filter(function (x) { return x !== ''; });
  }

  function parseLas(text) {
    var section = '', curves = [], info = {}, wrapped = false, nul = -999.25, data = [], used = {};
    text.split(/\r\n|\n|\r/).forEach(function (line) {
      var t = line.trim();
      if (!t || t[0] === '#') return;
      if (t[0] === '~') { section = sectionOf(t); return; }
      if (section === 'A') { values(t, curves.length, wrapped, info.DLM && info.DLM.value).forEach(function (p) { data.push(p); }); return; }
      if (section === 'O') return;
      var m = /^\s*([^.]*?)\s*\.(\S*)\s*(.*)$/.exec(line);
      if (!m) return;
      var name = m[1].trim(), cut = m[3].lastIndexOf(':'), value = (cut >= 0 ? m[3].slice(0, cut) : m[3]).trim();
      if (section === 'C') {
        var key = name.toUpperCase(); used[key] = (used[key] || 0) + 1;
        curves.push({ name: used[key] > 1 ? name + ':' + used[key] : name, unit: m[2].replace(/:$/, ''), about: cut >= 0 ? m[3].slice(cut + 1).trim() : '' });
      } else {
        name = name.toUpperCase();
        if (name === 'WRAP') wrapped = /^Y/i.test(value);
        if (name === 'NULL' && isFinite(parseFloat(value))) nul = parseFloat(value);
        // LAS 1.2 writes the well name after the colon: "WELL.  WELL: NAME"
        if (name === 'WELL' && cut >= 0 && info.VERS && /^1/.test(info.VERS.value)) value = m[3].slice(cut + 1).trim() || value;
        if (!(name in info)) info[name] = { unit: m[2], value: value };
      }
    });
    if (!curves.length) throw new Error('This does not look like a LAS file. It has no curve section (~C).');
    if (!data.length) throw new Error('The file has curve names but no log values.');
    var n = curves.length;
    if (data.length % n) throw new Error('The log values do not fit ' + n + ' curves. The file may be cut off or damaged.');
    curves.forEach(function (c) { c.data = new Float64Array(data.length / n); });
    for (var k = 0; k < data.length; k++) {
      var v = Number(data[k]);
      curves[k % n].data[(k / n) | 0] = (Math.abs(v - nul) < 1e-6 || v <= -999 || !isFinite(v)) ? NaN : v;
    }
    return { curves: curves, info: info, wrapped: wrapped };
  }

  function hasData(c) { for (var i = 0; i < c.data.length; i++) if (!isNaN(c.data[i])) return true; return false; }

  function findRoles(curves) {
    var out = {}, taken = {};
    Object.keys(ALIASES).forEach(function (role) {
      out[role] = null;
      ALIASES[role].some(function (a) {
        var hit = curves.filter(function (c) { return !taken[c.name] && c.name.toUpperCase().split(':')[0].replace(/_(RAW|EDIT|ED|1|2)$/, '') === a && hasData(c); })[0];
        if (hit) { out[role] = hit.name; taken[hit.name] = 1; }
        return !!hit;
      });
    });
    return out;
  }

  function median(a) { var s = Float64Array.from(a).filter(function (v) { return !isNaN(v); }).sort(); return s.length ? s[s.length >> 1] : NaN; }

  /* One well ready to use: depth ascending, density in g/cc, neutron in v/v, sonic in us/ft. */
  function toWell(text, file) {
    var las = parseLas(text), d = las.curves[0].data, idx = [], i;
    for (i = 0; i < d.length; i++) if (!isNaN(d[i])) idx.push(i);
    idx.sort(function (a, b) { return d[a] - d[b]; });
    idx = idx.filter(function (v, k) { return !k || d[v] !== d[idx[k - 1]]; });
    if (idx.length < 2) throw new Error('The file has no usable depths.');
    if (las.curves.length < 2) throw new Error('The file has a depth curve but no logs.');
    var curves = las.curves.slice(1).map(function (c) { return { name: c.name, unit: c.unit, about: c.about, data: Float64Array.from(idx, function (k) { return c.data[k]; }) }; });
    var roles = findRoles(curves), notes = [];
    function get(n) { return curves.filter(function (c) { return c.name === n; })[0]; }
    function scale(c, f, unit) { c.data = c.data.map(function (v) { return v * f; }); notes.push(c.name + ' converted from ' + (c.unit || 'its file unit') + ' to ' + unit); c.unit = unit; }
    var c = get(roles.RHOB); if (c && median(c.data) > 100) scale(c, .001, 'g/cc');
    c = get(roles.NPHI); if (c && median(c.data) > 1.5) scale(c, .01, 'v/v');
    c = get(roles.DT); if (c && /^us(ec)?\/m$/i.test(c.unit.replace(/[\u00b5\u03bc]/g, 'u'))) scale(c, .3048, 'us/ft');
    c = get(roles.CALI); if (c && /^mm$/i.test(c.unit)) scale(c, 1 / 25.4, 'in');
    c = get(roles.BS); if (c && /^mm$/i.test(c.unit)) scale(c, 1 / 25.4, 'in');
    c = get(roles.DRHO); if (c && /^k(g)?\/m\^?3$/i.test(c.unit)) scale(c, .001, 'g/cc');
    var du = las.curves[0].unit || (las.info.STRT && las.info.STRT.unit) || '';
    if (!du) notes.push('The file gives no depth unit, so metres are assumed. Check this before you use the thicknesses');
    var kb = null;
    ['KB', 'EKB', 'EREF', 'EDF', 'ELEV'].some(function (k) { var e = las.info[k], v = e && parseFloat(e.value); if (e && isFinite(v)) kb = isFeet(e.unit) ? v * .3048 : v; return kb !== null; });
    function where(l) { var v = NaN; l.some(function (k) { var e = las.info[k]; v = e ? parseFloat(e.value) : NaN; return isFinite(v) && v !== 0; }); return v; }
    var nm = las.info.WELL && las.info.WELL.value;
    return { name: nm && !/^well$/i.test(nm) ? nm : (file || 'Well').replace(/\.[^.]+$/, ''), file: file, unit: isFeet(du) ? 'ft' : 'm', depth: Float64Array.from(idx, function (k) { return d[k]; }), curves: curves, roles: roles, kb: kb, x: where(['XCOORD', 'X', 'XWELL', 'EASTING', 'UTMX', 'SURX']), y: where(['YCOORD', 'Y', 'YWELL', 'NORTHING', 'UTMY', 'SURY']), notes: notes };
  }

  function writeLas(well, curves) {
    function pad(s, n) { s = String(s); while (s.length < n) s = ' ' + s; return s; }
    var d = well.depth, st = d.length > 1 ? d[1] - d[0] : 0, even = true;
    for (var i = 2; i < d.length; i++) if (Math.abs(d[i] - d[i - 1] - st) > 1e-3) { even = false; break; }
    var out = ['~Version', 'VERS. 2.0 : CWLS LAS VERSION 2.0', 'WRAP. NO : ONE LINE PER DEPTH', '~Well',
      'STRT.' + well.unit + ' ' + d[0] + ' : START', 'STOP.' + well.unit + ' ' + d[d.length - 1] + ' : STOP',
      'STEP.' + well.unit + ' ' + (even ? +st.toFixed(6) : 0) + ' : STEP', 'NULL. -999.25 : NULL VALUE', 'WELL. ' + well.name + ' : WELL'];
    if (well.kb !== null && well.kb !== undefined) out.push('KB.m ' + well.kb + ' : KELLY BUSHING'); if (isFinite(well.x) && isFinite(well.y)) out.push('XCOORD.m ' + well.x + ' : X COORDINATE', 'YCOORD.m ' + well.y + ' : Y COORDINATE');
    out.push('~Curve', 'DEPT.' + well.unit + ' : DEPTH');
    curves.forEach(function (c) { out.push(c.name + '.' + (c.unit || '').replace(/\s/g, '') + ' : ' + (c.about || '')); });
    out.push('~Ascii');
    for (i = 0; i < d.length; i++) {
      var row = pad(d[i].toFixed(4), 12);
      for (var k = 0; k < curves.length; k++) { var v = curves[k].data[i]; row += ' ' + pad(isNaN(v) ? '-999.25' : +v.toPrecision(6), 11); }
      out.push(row);
    }
    return out.join('\n') + '\n';
  }

  function parseCsv(text) {
    var lines = text.replace(/^\ufeff/, '').split(/\r\n|\n|\r/).filter(function (l) { return l.trim(); });
    if (lines.length < 2) throw new Error('The table has no rows.');
    var sep = [',', ';', '\t'].sort(function (a, b) { return lines[0].split(b).length - lines[0].split(a).length; })[0];
    var rows = lines.map(function (l) { return l.split(sep).map(function (x) { return x.trim().replace(/^"|"$/g, ''); }); });
    return { head: rows[0], rows: rows.slice(1) };
  }
  function column(head, tests) {
    for (var t = 0; t < tests.length; t++) for (var i = 0; i < head.length; i++) if (tests[t].test(head[i])) return i;
    return -1;
  }
  function unitFactor(head, unit) { // depth column unit to well unit
    var m = /\b(ft|feet)\b/i.test(head) ? 'ft' : /\((m|meter|metre)s?\)|\bm\b/i.test(head) ? 'm' : unit;
    return m === unit ? 1 : m === 'ft' ? .3048 : 1 / .3048;
  }

  /* Zones: Name, Top, Base. Without a base column each zone ends at the next top. */
  function readZones(text, unit, last) {
    var t = parseCsv(text), n = column(t.head, [/name|zone|marker|surface|formation/i]), a = column(t.head, [/^top|top.*depth|^from/i, /top|^md|depth/i]), b = column(t.head, [/base|bottom|^to\b/i]);
    if (n < 0 || a < 0) throw new Error('A zone table needs the columns Name and Top.');
    var f = unitFactor(t.head[a], unit);
    var z = t.rows.map(function (r) { return { name: r[n], top: parseFloat(r[a]) * f, base: b < 0 ? NaN : parseFloat(r[b]) * f }; }).filter(function (r) { return isFinite(r.top); }).sort(function (x, y) { return x.top - y.top; });
    z.forEach(function (r, i) { if (!isFinite(r.base)) r.base = i + 1 < z.length ? z[i + 1].top : last; });
    return z.filter(function (r) { return r.base > r.top; });
  }

  function readCore(text, unit) {
    var t = parseCsv(text), h = t.head, d = column(h, [/^dep|^md|depth/i]), p = column(h, [/^cpor/i, /por|phi/i]), k = column(h, [/kair|^k|perm/i]), s = column(h, [/sw/i]);
    if (d < 0 || p < 0) throw new Error('A core table needs a depth column and a porosity column.');
    var f = unitFactor(h[d], unit);
    var rows = t.rows.map(function (r) { return { d: parseFloat(r[d]) * f, por: parseFloat(r[p]), k: k < 0 ? NaN : parseFloat(r[k]), sw: s < 0 ? NaN : parseFloat(r[s]) }; }).filter(function (r) { return isFinite(r.d) && isFinite(r.por); });
    if (median(rows.map(function (r) { return r.por; })) > 1) rows.forEach(function (r) { r.por /= 100; });
    return rows.sort(function (a, b) { return a.d - b.d; });
  }

  function csvKind(text) {
    var h = parseCsv(text).head;
    if (column(h, [/por|phi/i]) >= 0 && column(h, [/dep|^md/i]) >= 0) return 'core';
    if (column(h, [/top|depth|^md/i]) >= 0 && column(h, [/name|zone|marker|surface|formation/i]) >= 0) return 'zones';
    return null;
  }

  var api = { ALIASES: ALIASES, parseLas: parseLas, toWell: toWell, writeLas: writeLas, parseCsv: parseCsv, readZones: readZones, readCore: readCore, csvKind: csvKind, findRoles: findRoles };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.OHLas = api;
})(typeof window === 'undefined' ? globalThis : window);
