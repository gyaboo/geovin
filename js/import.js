/* Reading Excel, CSV and text tables: logs, zones, core, deviation surveys and checkshots. No DOM. */
(function (root) {
  'use strict';
  var node = typeof module !== 'undefined' && module.exports;
  var L = node ? require('./las.js') : root.OHLas;
  var S = node ? require('./surfaces.js') : root.OHSurf;

  var NULLS = [-999, -999.25, -9999, -9999.25, -99999];
  var NUM = /^[-+]?(\d+([.,]\d*)?|[.,]\d+)([eE][-+]?\d+)?$/;
  var WELLCOL = /^(well|well[ _]?name|borehole|uwi|sumur)$/i;
  var NAMECOL = /^(name|zone|marker|surface|formation|horizon|top[ _]?name|(zone|marker|surface|formation|horizon)[ _]?name)$/i;
  var TOPCOL = /^(top([ _]?(md|depth))?|(md|depth)[ _]?top|from)$/i;
  var BASECOL = /^((base|bottom|bot)([ _]?(md|depth))?|(md|depth)[ _]?(base|bottom|bot)|to)$/i;
  var DEPTHCOL = /^(dept|depth|md|tdep|dmea|measured[ _]?depth|depth[ _]?md|md[ _]?depth)$/i;
  var INCCOL = /^(inc|incl|inclination|devi|deviation|dev|drift)$/i;
  var AZICOL = /^(azi|azim|azimuth|az|hazi)$/i;
  var TVDCOL = /^(tvd|tvd[ _]?(md|kb))$/i;
  var TWTCOL = /^(twt|owt)([ _]?(picked|time|auto))?$|^twtauto$/i;
  var CORESTRONG = /^(cpor|kair|swcore|ckh|core.*)$/i;
  var PORCOL = /por|phi/i;
  var UNITTEXT = /^[(\[]?(m|ft|f|feet|foot|meters?|metres?|gapi|api|in|inch|mm|g\/cc|g\/cm3|g\/c3|kg\/m3|v\/v|%|pct|frac|fraction|dec|dimensionless|unitless|ohm[.\- ]?m|ohmm|us\/f|us\/ft|us\/m|[\u00b5\u03bc]s\/ft|[\u00b5\u03bc]s\/m|mv|b\/e|barns?\/electron|m\/s|m\/h|m\/hr|md|millidarcy|s|sec|ms|deg|degrees?|-+)[)\]]?$/i;

  function num(v) {
    if (typeof v !== 'number') {
      var s = String(v === undefined || v === null ? '' : v).trim();
      if (!NUM.test(s)) return NaN;
      v = Number(s.replace(',', '.'));
    }
    return !isFinite(v) || NULLS.indexOf(v) >= 0 ? NaN : v;
  }
  function str(v) { return v === undefined || v === null ? '' : String(v).trim(); }
  function isNull(s) { return s === '' || /^(nan|null|n\/a|na|-)$/i.test(s) || NULLS.indexOf(Number(s.replace(',', '.'))) >= 0; }
  function median(a) { var s = Float64Array.from(a).filter(function (v) { return !isNaN(v); }).sort(); return s.length ? s[s.length >> 1] : NaN; }
  function depthUnit(u) {
    u = str(u).replace(/[()\[\].]/g, '').toLowerCase();
    return /^(ft|f|feet|foot|usft|us-ft|ftus)$/.test(u) ? 'ft' : /^(m|meter|meters|metre|metres)$/.test(u) ? 'm' : null;
  }

  /* "GR (gAPI)" -> name GR, unit gAPI. "twt_s", "depth_ft" -> the unit is in the name. */
  function column(h) {
    var s = str(h).replace(/^"|"$/g, ''), unit = '', m = /^(.*?)\s*[(\[]([^)\]]*)[)\]]\s*$/.exec(s);
    if (m && m[1]) { s = m[1]; unit = m[2].trim(); }
    else if ((m = /^(dept|depth|md|tvd|top|base|twt|owt)[ _](ft|feet|m|ms|s|sec)$/i.exec(s))) { s = m[1]; unit = m[2]; }
    return { name: s.trim(), unit: unit };
  }

  function split(line, sep) {
    var out = [], m, re;
    if (sep === ' ') {
      re = /"([^"]*)"|(\S+)/g;
      while ((m = re.exec(line))) out.push(m[1] !== undefined ? m[1] : m[2]);
      return out.reduce(function (a, c) { if (a.length && /^[(\[].*[)\]]$/.test(c)) a[a.length - 1] += ' ' + c; else a.push(c); return a; }, []);
    }
    if (line.indexOf('"') < 0) return line.split(sep).map(function (x) { return x.trim(); });
    var cur = '', q = false;
    for (var i = 0; i < line.length; i++) {
      var c = line[i];
      if (c === '"') { if (q && line[i + 1] === '"') { cur += '"'; i++; } else q = !q; }
      else if (c === sep && !q) { out.push(cur.trim()); cur = ''; }
      else cur += c;
    }
    out.push(cur.trim()); return out;
  }
  function sepOf(line) { var bare = line.replace(/"[^"]*"/g, 'x').trim(); return bare.indexOf('\t') >= 0 ? '\t' : bare.indexOf(';') >= 0 ? ';' : bare.indexOf(',') >= 0 ? ',' : ' '; }

  function depthLike(n) { return DEPTHCOL.test(n) || TOPCOL.test(n) || /depth|^dept|^md$/i.test(n); }
  function isHeader(cells) {
    var full = cells.map(str).filter(Boolean);
    return full.length >= 2 && !full.some(function (c) { return NUM.test(c); }) && full.some(function (c) { return depthLike(column(c).name); });
  }

  /* A grid is a list of rows. Finds the header, the units under it and the data. */
  function tableFromGrid(grid, head) {
    var at = -1, i;
    if (!head) for (i = 0; i < Math.min(30, grid.length); i++) if (isHeader(grid[i])) { at = i; head = grid[i]; break; }
    if (!head) return null;
    var cols = head.map(column), rows = grid.slice(at + 1);
    if (rows.length) {
      var u = rows[0].map(str), full = u.filter(Boolean);
      if (full.length && full.every(function (c) { return UNITTEXT.test(c); })) {
        cols.forEach(function (c, k) { if (!c.unit && u[k]) c.unit = u[k].replace(/^[(\[]|[)\]]$/g, ''); if (/^-+$/.test(c.unit)) c.unit = ''; });
        rows = rows.slice(1);
      }
    }
    return { cols: cols, rows: rows.filter(function (r) { return r.some(function (c) { return str(c) !== ''; }); }) };
  }

  function textTable(text) {
    var comments = [], lines = [], head = null, names = null, meta = {};
    text.replace(/^\ufeff/, '').split(/\r\n|\n|\r/).forEach(function (l) {
      var t = l.trim();
      if (!t) return;
      if (/^(#|--|\/\/)/.test(t)) { comments.push(t.replace(/^(#+|--|\/\/)\s*/, '')); return; }
      if (/^BEGIN HEADER$/i.test(t)) { names = []; return; }
      if (/^END HEADER$/i.test(t)) { head = names; names = null; lines = []; return; }
      if (names) { names.push(t); return; }
      if (/^VERSION\s+\d+$/i.test(t)) return;
      lines.push(l);
    });
    if (!lines.length) return null;
    comments.forEach(function (c) {
      var m = /(?:unit in depth|depth[^:]*are given in|depth unit)\s*:?\s*([a-z\-]+)/i.exec(c);
      if (m && depthUnit(m[1])) meta.depthUnit = depthUnit(m[1]);
      if ((m = /^well[ _]?name\s*:\s*(.+)$/i.exec(c))) meta.well = m[1].trim();
    });
    var sep = null, at = -1, i;
    if (head) sep = sepOf(lines[0]);
    else {
      for (i = 0; i < Math.min(30, lines.length); i++) if (isHeader(split(lines[i], sepOf(lines[i])))) { at = i; sep = sepOf(lines[i]); head = split(lines[i], sep); break; }
      if (!head) {
        sep = sepOf(lines[0]); var n = split(lines[0], sep).length;
        for (i = comments.length - 1; i >= 0 && !head; i--) { var c = split(comments[i], sepOf(comments[i])); if (c.length === n && isHeader(c)) head = c; }
      }
    }
    if (!head) return null;
    var t = tableFromGrid(lines.slice(at + 1).map(function (l) { return split(l, sep); }), head);
    t.meta = meta; return t;
  }

  /* ---------- what kind of table ---------- */
  function find(cols, re) { for (var i = 0; i < cols.length; i++) if (re.test(cols[i].name)) return i; return -1; }
  function logRole(name) {
    var n = name.toUpperCase().replace(/_(RAW|EDIT|ED|1|2)$/, '');
    return Object.keys(L.ALIASES).some(function (r) { return L.ALIASES[r].indexOf(n) >= 0; });
  }
  function classify(t) {
    var c = t.cols, well = find(c, WELLCOL), name = find(c, NAMECOL), md = find(c, DEPTHCOL), top = find(c, TOPCOL);
    if (md < 0) md = find(c, /depth/i);
    if (name < 0) for (var i = 0; i < c.length && name < 0; i++) if (i !== well && /name|zone|marker|surface|formation/i.test(c[i].name)) name = i;
    var logs = c.some(function (x) { return logRole(x.name); }), at = { well: well, name: name, md: md, top: top >= 0 ? top : md };
    if (md >= 0 && find(c, CORESTRONG) >= 0 && find(c, PORCOL) >= 0) return { kind: 'core', at: at };
    if (name >= 0 && at.top >= 0 && !logs) return { kind: 'zones', at: at };
    if (md >= 0 && logs) return { kind: 'well', at: at };
    if (md >= 0 && find(c, PORCOL) >= 0 && find(c, TWTCOL) < 0) return { kind: 'core', at: at };
    if (md >= 0 && find(c, TWTCOL) >= 0) return { kind: 'checkshot', at: at };
    if (md >= 0 && (find(c, TVDCOL) >= 0 || (find(c, INCCOL) >= 0 && find(c, AZICOL) >= 0))) return { kind: 'survey', at: at };
    if (md >= 0 && /^(dept|depth)$/i.test(c[md].name) && c.length >= 2 && t.rows.length >= 20) return { kind: 'well', at: at };
    return null;
  }

  /* Rows grouped by the WELL column, in the order the wells first appear. */
  function byWell(t, k) {
    var out = {}, order = [];
    t.rows.forEach(function (r) { var n = k < 0 ? '' : str(r[k]); if (!Object.prototype.hasOwnProperty.call(out, n)) { out[n] = []; order.push(n); } out[n].push(r); });
    return { rows: out, names: order };
  }
  function tableUnit(t, k) { return depthUnit(t.cols[k].unit) || (t.meta && t.meta.depthUnit) || null; }
  function noUnit(notes) { notes.push('The table gives no depth unit, so it is read in the unit of the well. Check it.'); }

  function zonesItem(t, at) {
    var base = find(t.cols, BASECOL), unit = tableUnit(t, at.top), g = byWell(t, at.well), out = {}, notes = [];
    if (!unit) noUnit(notes);
    g.names.forEach(function (w) {
      var z = g.rows[w].map(function (r) { return { name: str(r[at.name]), top: num(r[at.top]), base: base < 0 ? NaN : num(r[base]), unit: unit }; })
        .filter(function (r) { return r.name && !isNaN(r.top); }).sort(function (a, b) { return a.top - b.top; });
      // "BASE X" below "TOP X" (or "X") only closes a zone. Alone, it is a marker name like any other.
      var seen = {}, list = [];
      z.forEach(function (r, i) {
        var bare = r.name.replace(/^(top|base)[ _]+|[ _]+(top|base)$/ig, '').toUpperCase(), isBase = /^base[ _]|[ _]base$/i.test(r.name), closer = isBase && seen[bare];
        seen[bare] = true;
        if (closer && isNaN(r.base)) return;
        if (isNaN(r.base)) r.base = i + 1 < z.length ? z[i + 1].top : null;
        r.name = r.name.replace(/^top[ _]+|[ _]+top$/ig, '') || r.name;
        if (r.base === null || r.base > r.top) list.push(r);
      });
      if (list.length) out[w] = list;
    });
    if (!Object.keys(out).length) throw new Error('This looks like a zone table, but it has no rows with a name and a top depth.');
    return [{ kind: 'zones', byWell: out, notes: notes }];
  }

  function coreItem(t, at) {
    var c = t.cols, por = find(c, /^cpor|^core.*(por|phi)/i), k = find(c, /^kair|^ckh|^k$|perm/i), s = find(c, /sw|water/i);
    if (por < 0) por = find(c, PORCOL);
    var unit = tableUnit(t, at.md), g = byWell(t, at.well), out = {}, notes = [];
    if (!unit) noUnit(notes);
    var all = t.rows.map(function (r) { return num(r[por]); }), pf = median(all) > 1 || /%/.test(c[por].unit) ? .01 : 1;
    var sf = s >= 0 && (median(t.rows.map(function (r) { return num(r[s]); })) > 1 || /%/.test(c[s].unit)) ? .01 : 1;
    if (pf !== 1) notes.push('Core porosity was in percent and is now a fraction.');
    g.names.forEach(function (w) {
      var rows = g.rows[w].map(function (r) { return { d: num(r[at.md]), por: num(r[por]) * pf, k: k < 0 ? NaN : num(r[k]), sw: s < 0 ? NaN : num(r[s]) * sf }; })
        .filter(function (r) { return !isNaN(r.d) && !isNaN(r.por); }).sort(function (a, b) { return a.d - b.d; });
      if (rows.length) out[w] = rows;
    });
    if (!Object.keys(out).length) throw new Error('This looks like a core table, but no row has both a depth and a porosity.');
    return [{ kind: 'core', byWell: out, unit: unit, notes: notes }];
  }

  function pathItems(t, at, kind) {
    var c = t.cols, inc = find(c, INCCOL), azi = find(c, AZICOL), tvd = find(c, TVDCOL), tw = find(c, TWTCOL), unit = tableUnit(t, at.md), g = byWell(t, at.well);
    var scale = 1, notes = [];
    if (kind === 'checkshot') {
      var u = c[tw].unit.toLowerCase(), max = t.rows.reduce(function (m, r) { var v = num(r[tw]); return v > m ? v : m; }, 0);
      // A two-way time in seconds is never near 20; in milliseconds it passes 20 within a few metres.
      var sec = /^s(ec)?$/.test(u) || (!u && max < 20);
      scale = sec ? 1000 : 1;
      if (sec) notes.push('Two-way time was in seconds and is now in milliseconds.');
      if (/^owt/i.test(c[tw].name)) { scale *= 2; notes.push('One-way time was doubled to give two-way time.'); }
    }
    if (!unit) noUnit(notes);
    var out = [];
    g.names.forEach(function (w) {
      var rows = [];
      g.rows[w].forEach(function (r) {
        var md = num(r[at.md]), o = { md: md };
        if (isNaN(md)) return;
        if (kind === 'checkshot') { o.twt = num(r[tw]) * scale; if (!isNaN(o.twt)) rows.push(o); return; }
        if (inc >= 0 && azi >= 0) { o.inc = num(r[inc]); o.azi = num(r[azi]); if (isNaN(o.inc) || isNaN(o.azi)) return; if (tvd >= 0 && !isNaN(num(r[tvd]))) o.tvd = num(r[tvd]); }
        else { o.tvd = num(r[tvd]); if (isNaN(o.tvd)) return; }
        rows.push(o);
      });
      rows.sort(function (a, b) { return a.md - b.md; });
      rows = rows.filter(function (r, i) { return !i || r.md !== rows[i - 1].md; });
      if (rows.length) out.push({ kind: kind, rows: rows, unit: unit, wellHint: w || (t.meta && t.meta.well) || null, notes: notes });
    });
    if (!out.length) throw new Error(kind === 'checkshot' ? 'This looks like a checkshot, but no row has both a depth and a time.' : 'This looks like a deviation survey, but no row has a depth with inclination and azimuth, or with TVD.');
    return out;
  }

  function clean(s) { return str(s).replace(/[.:]/g, '_').replace(/[\r\n~#]/g, ' ').trim(); }

  /* A log table is written as LAS text and read by the LAS reader, so units and roles work the same way. */
  function wellItems(t, at, fileName, mnemonicUnits) {
    var g = byWell(t, at.well), stem = str(fileName).replace(/^.*[\/\\]/, '').replace(/\.[^.]+$/, '') || 'Well';
    var md = at.md, dc = t.cols[md], unit = depthUnit(dc.unit) || depthUnit((mnemonicUnits || {})[dc.name.toUpperCase()]) || (t.meta && t.meta.depthUnit), notes = [];
    if (!unit) { unit = 'm'; notes.push('The table gives no depth unit, so metres are assumed. Check this before you use the thicknesses.'); }
    var cols = [], dropped = [];
    t.cols.forEach(function (c, k) {
      if (k === md || k === at.well || !c.name) return;
      var filled = 0, good = 0;
      for (var i = 0; i < t.rows.length; i++) { var s = str(t.rows[i][k]); if (isNull(s)) continue; filled++; if (NUM.test(s) || typeof t.rows[i][k] === 'number') good++; }
      if (filled && good < .8 * filled) { dropped.push(c.name); return; }
      cols.push({ k: k, name: clean(c.name).replace(/\s+/g, '_'), unit: (c.unit || (mnemonicUnits || {})[c.name.toUpperCase()] || '').replace(/\s/g, '').replace(/:/g, '') });
    });
    if (dropped.length) notes.push('Left out because it holds text, not numbers: ' + dropped.join(', ') + '.');
    if (!cols.length) throw new Error('This table has a depth column but no log columns with numbers.');
    var items = [], bad = null;
    g.names.forEach(function (w) {
      var name = clean(w) || clean(stem);
      var out = ['~Version', 'VERS. 2.0 : from a table', 'WRAP. NO : one line per depth', '~Well', 'NULL. -999.25 : NULL VALUE', 'WELL. ' + name + ' : WELL', '~Curve', 'DEPT.' + unit + ' : DEPTH'];
      cols.forEach(function (c) { out.push(c.name + '.' + c.unit + ' : '); });
      out.push('~Ascii');
      g.rows[w].forEach(function (r) {
        var d = num(r[md]); if (isNaN(d)) return;
        var line = String(d);
        for (var i = 0; i < cols.length; i++) { var v = num(r[cols[i].k]); line += ' ' + (isNaN(v) ? '-999.25' : v); }
        out.push(line);
      });
      var text = out.join('\n') + '\n';
      try {
        var well = L.toWell(text, fileName);
        well.name = name; well.text = text; well.notes = notes.concat(well.notes);
        items.push({ kind: 'well', well: well, notes: well.notes });
      } catch (e) { bad = e; }
    });
    if (!items.length) throw bad || new Error('The table has no rows with a depth.');
    return items;
  }

  function itemsFrom(t, what, fileName, units) {
    if (what.kind === 'zones') return zonesItem(t, what.at);
    if (what.kind === 'core') return coreItem(t, what.at);
    if (what.kind === 'well') return wellItems(t, what.at, fileName, units);
    return pathItems(t, what.at, what.kind);
  }
  var EXPECTED = 'Expected one of: a log table (a depth column and curves such as GR), a zone table (Name, Top, Base), a core table (Depth, Porosity), a deviation survey (MD with inclination and azimuth, or TVD), a checkshot (MD, TWT), a depth surface (IRAP classic or ZMAP+ grid) or fault sticks (X, Y, Z with a line of 999 between sticks).';

  /* ---------- xlsx ---------- */
  function unzip(bytes) {
    var v = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength), end = -1, i;
    for (i = bytes.length - 22; i >= 0 && i >= bytes.length - 65558; i--) if (v.getUint32(i, true) === 0x06054b50) { end = i; break; }
    if (end < 0) throw new Error('This Excel file is damaged or cut off.');
    var n = v.getUint16(end + 10, true), p = v.getUint32(end + 16, true), files = {}, utf = new TextDecoder();
    for (i = 0; i < n; i++) {
      var len = v.getUint16(p + 28, true);
      files[utf.decode(bytes.subarray(p + 46, p + 46 + len))] = { method: v.getUint16(p + 10, true), size: v.getUint32(p + 20, true), at: v.getUint32(p + 42, true) };
      p += 46 + len + v.getUint16(p + 30, true) + v.getUint16(p + 32, true);
    }
    return function (name) {
      var f = files[name]; if (!f) return Promise.resolve(null);
      var from = f.at + 30 + v.getUint16(f.at + 26, true) + v.getUint16(f.at + 28, true), data = bytes.subarray(from, from + f.size);
      if (!f.method) return Promise.resolve(utf.decode(data));
      return new Response(new Blob([data]).stream().pipeThrough(new DecompressionStream('deflate-raw'))).arrayBuffer().then(function (a) { return utf.decode(a); });
    };
  }
  function unxml(s) {
    return s.indexOf('&') < 0 ? s : s.replace(/&(#x?[0-9a-f]+|amp|lt|gt|quot|apos);/gi, function (m, e) {
      if (e[0] === '#') return String.fromCodePoint(e[1] === 'x' || e[1] === 'X' ? parseInt(e.slice(2), 16) : parseInt(e.slice(1), 10));
      return { amp: '&', lt: '<', gt: '>', quot: '"', apos: "'" }[e.toLowerCase()];
    });
  }
  function bare(xml) { return xml && xml.replace(/<(\/?)[A-Za-z0-9]+:(?=(worksheet|sheetData|row|c|v|is|t|r|rPh|si|sst|sheet)\b)/g, '<$1'); }
  function texts(xml) { var out = '', re = /<t\b[^>]*?(?:\/>|>([\s\S]*?)<\/t>)/g, m; xml = xml.replace(/<rPh\b[\s\S]*?<\/rPh>/g, ''); while ((m = re.exec(xml))) out += m[1] || ''; return unxml(out); }
  function attr(s, name) { var m = new RegExp('(?:^|\\s)' + name + '="([^"]*)"').exec(s); return m ? m[1] : null; }

  function sheetGrid(xml, shared) {
    var grid = [], rows = /<row\b[^>]*?(?:\/>|>([\s\S]*?)<\/row>)/g, r, m;
    while ((r = rows.exec(xml))) {
      if (!r[1]) continue;
      var cells = /<c\b([^>]*?)(?:\/>|>([\s\S]*?)<\/c>)/g, row = [], next = 0, any = false;
      while ((m = cells.exec(r[1]))) {
        var ref = /(?:^|\s)r="([A-Z]+)/.exec(m[1]), k = next;
        if (ref) { k = 0; for (var i = 0; i < ref[1].length; i++) k = k * 26 + ref[1].charCodeAt(i) - 64; k--; }
        next = k + 1;
        if (!m[2]) continue;
        var type = attr(m[1], 't'), v = /<v\b[^>]*>([\s\S]*?)<\/v>/.exec(m[2]), val = '';
        if (type === 'inlineStr') val = texts(m[2]);
        else if (v) val = type === 's' ? shared[+v[1]] : type === 'str' ? unxml(v[1]) : type === 'e' || type === 'b' ? '' : Number(v[1]);
        while (row.length < k) row.push('');
        row[k] = val; any = true;
      }
      if (any) grid.push(row);
    }
    return grid;
  }

  /* A second sheet that lists Mnemonic and Unit. */
  function unitList(grid) {
    for (var i = 0; i < Math.min(5, grid.length); i++) {
      var h = grid[i].map(str), a = -1, b = -1;
      h.forEach(function (c, k) { if (/^(mnemonic|curve|log)$/i.test(c)) a = k; if (/^(unit|units|satuan( umum)?)$/i.test(c)) b = k; });
      if (a >= 0 && b >= 0) { var out = {}; grid.slice(i + 1).forEach(function (r) { if (str(r[a]) && str(r[b])) out[str(r[a]).toUpperCase()] = str(r[b]); }); return out; }
    }
    return null;
  }

  function readXlsx(fileName, bytes) {
    var get = unzip(bytes);
    return Promise.all([get('xl/workbook.xml'), get('xl/_rels/workbook.xml.rels'), get('xl/sharedStrings.xml')]).then(function (x) {
      var book = bare(x[0]), rels = x[1];
      if (!book || !rels) throw new Error('This is a zip file but not an Excel workbook. Expected .xlsx, .csv or .las.');
      var shared = [], si = /<si\b[^>]*?(?:\/>|>([\s\S]*?)<\/si>)/g, m, sst = bare(x[2]) || '';
      while ((m = si.exec(sst))) shared.push(texts(m[1] || ''));
      var target = {}, rel = /<Relationship\b([^>]*?)\/?>/g;
      while ((m = rel.exec(rels))) target[attr(m[1], 'Id')] = attr(m[1], 'Target');
      var sheets = [], sh = /<sheet\b([^>]*?)\/?>/g;
      while ((m = sh.exec(book))) { var t = target[attr(m[1], 'r:id')]; if (t) sheets.push({ name: unxml(attr(m[1], 'name') || ''), path: t[0] === '/' ? t.slice(1) : 'xl/' + t }); }
      var grids = sheets.map(function () { return null; });
      function grid(i) { return grids[i] || (grids[i] = get(sheets[i].path).then(function (s) { return s ? sheetGrid(bare(s), shared) : []; })); }
      function scan(i) {
        if (i >= sheets.length) throw new Error('No sheet in this workbook has a table I know. ' + EXPECTED);
        return grid(i).then(function (g) {
          var t = tableFromGrid(g), what = t && classify(t);
          if (!what) return scan(i + 1);
          var others = what.kind === 'well' ? Promise.all(sheets.map(function (_, k) { return k === i ? [] : grid(k); })) : Promise.resolve([]);
          return others.then(function (all) {
            var units = {}; all.forEach(function (o) { Object.assign(units, unitList(o)); });
            var items = itemsFrom(t, what, fileName, units);
            if (sheets.length > 1) items.forEach(function (it) { var s = 'Read from the sheet "' + sheets[i].name + '".'; if (it.notes.indexOf(s) < 0) it.notes.push(s); });
            return items;
          });
        });
      }
      return scan(0);
    });
  }

  function read(fileName, buffer) {
    return new Promise(function (done) {
      var bytes = ArrayBuffer.isView(buffer) ? new Uint8Array(buffer.buffer, buffer.byteOffset, buffer.byteLength) : new Uint8Array(buffer);
      if (!bytes.length) throw new Error('The file is empty.');
      if (bytes[0] === 0xd0 && bytes[1] === 0xcf && bytes[2] === 0x11 && bytes[3] === 0xe0) throw new Error('This is an old Excel file (.xls) or one with a password. Open it in Excel and save it as .xlsx or CSV.');
      if (bytes[0] === 0x50 && bytes[1] === 0x4b) return done(readXlsx(fileName, bytes));
      var text;
      try { text = new TextDecoder(bytes[0] === 0xff && bytes[1] === 0xfe ? 'utf-16le' : 'utf-8', { fatal: true }).decode(bytes); }
      catch (e) { text = new TextDecoder('windows-1252').decode(bytes); }
      if (text.slice(0, 2000).indexOf('\u0000') >= 0) throw new Error('This is not a text or Excel file. ' + EXPECTED);
      if (/\.las$/i.test(fileName) || /^\s*~\s*[VWCA]/im.test(text.slice(0, 4000))) return done([{ kind: 'las', text: text }]);
      var made = S.read(fileName, text); if (made) return done([made]);
      var t = textTable(text), what = t && classify(t);
      if (!what) throw new Error('I could not tell what this file is. ' + EXPECTED);
      var items = itemsFrom(t, what, fileName), hd = what.kind === 'survey' && S.head(text); if (hd && items.length === 1) items[0].head = hd; done(items);
    });
  }

  /* ---------- merging two files of one well ---------- */
  function isFlag(d) {
    var seen = {}, n = 0;
    for (var i = 0; i < d.length; i++) { var v = d[i]; if (v !== v) continue; if (v !== Math.round(v) || Math.abs(v) > 20) return false; if (!seen[v]) { seen[v] = 1; if (++n > 12) return false; } }
    return n > 0;
  }
  /* Adds the curves of `other` that `well` lacks, on the depths of `well`. Returns the names added. */
  function mergeInto(well, other) {
    var have = {}, added = [], f = other.unit === well.unit ? 1 : other.unit === 'ft' ? .3048 : 1 / .3048;
    well.curves.forEach(function (c) { have[c.name.toUpperCase()] = true; });
    var xs = other.depth, steps = [];
    for (var i = 1; i < xs.length; i++) steps.push((xs[i] - xs[i - 1]) * f);
    var step = median(steps) || 0, gap = 3 * step * (1 + 1e-6), tol = step * 1e-3;
    other.curves.forEach(function (c) {
      if (have[c.name.toUpperCase()]) return;
      var x = [], y = [], flag = isFlag(c.data);
      for (var i = 0; i < xs.length; i++) if (!isNaN(c.data[i])) { x.push(xs[i] * f); y.push(c.data[i]); }
      var j = 0, any = false, data = new Float64Array(well.depth.length).fill(NaN);
      for (var k = 0; k < well.depth.length && x.length; k++) {
        var d = well.depth[k];
        while (j + 1 < x.length && x[j + 1] <= d) j++;
        if (Math.abs(x[j] - d) <= tol) data[k] = y[j];
        else if (j + 1 < x.length && Math.abs(x[j + 1] - d) <= tol) data[k] = y[j + 1];
        else if (d > x[j] && j + 1 < x.length && x[j + 1] - x[j] <= gap) {
          var w = (d - x[j]) / (x[j + 1] - x[j]);
          data[k] = flag ? y[w < .5 ? j : j + 1] : y[j] + w * (y[j + 1] - y[j]);
        }
        if (!isNaN(data[k])) any = true;
      }
      if (!any) return;
      well.curves.push({ name: c.name, unit: c.unit, about: c.about || '', data: data, raw: data });
      have[c.name.toUpperCase()] = true; added.push(c.name);
    });
    if (added.length) {
      var roles = L.findRoles(well.curves);
      Object.keys(roles).forEach(function (r) { if (!well.roles[r] && added.indexOf(roles[r]) >= 0) well.roles[r] = roles[r]; });
      if (well.text !== undefined) well.text = L.writeLas(well, well.curves.map(function (c) { return { name: c.name, unit: c.unit, about: c.about, data: c.raw || c.data }; }));
    }
    return added;
  }

  var api = { read: read, mergeInto: mergeInto };
  if (node) module.exports = api; else root.OHImport = api;
})(typeof window === 'undefined' ? globalThis : window);
