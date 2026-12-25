'use strict';
const test = require('node:test'), assert = require('node:assert'), zlib = require('node:zlib');
const I = require('../js/import.js'), L = require('../js/las.js');

const read = (name, s) => I.read(name, new TextEncoder().encode(s).buffer);
const near = (a, b, e) => assert.ok(Math.abs(a - b) <= (e || 1e-6), a + ' is not ' + b);

/* A tiny zip writer, enough for an xlsx. */
function zip(files, store) {
  const parts = [], central = []; let at = 0;
  for (const [name, text] of Object.entries(files)) {
    const n = Buffer.from(name), raw = Buffer.from(text), data = store ? raw : zlib.deflateRawSync(raw);
    const h = Buffer.alloc(30); h.writeUInt32LE(0x04034b50, 0); h.writeUInt16LE(store ? 0 : 8, 8); h.writeUInt32LE(data.length, 18); h.writeUInt32LE(raw.length, 22); h.writeUInt16LE(n.length, 26);
    const c = Buffer.alloc(46); c.writeUInt32LE(0x02014b50, 0); c.writeUInt16LE(store ? 0 : 8, 10); c.writeUInt32LE(data.length, 20); c.writeUInt32LE(raw.length, 24); c.writeUInt16LE(n.length, 28); c.writeUInt32LE(at, 42);
    parts.push(h, n, data); central.push(c, n); at += 30 + n.length + data.length;
  }
  const dir = Buffer.concat(central), end = Buffer.alloc(22);
  end.writeUInt32LE(0x06054b50, 0); end.writeUInt16LE(central.length / 2, 8); end.writeUInt16LE(central.length / 2, 10); end.writeUInt32LE(dir.length, 12); end.writeUInt32LE(at, 16);
  return Buffer.concat([...parts, dir, end]);
}
/* Sheets as [name, rows]. Text goes to sharedStrings unless it starts with "inline:". */
function xlsx(sheets, store) {
  const shared = [], files = {}, col = i => String.fromCharCode(65 + i);
  const cell = (v, ref) => {
    if (v === null) return '';
    if (typeof v === 'number') return `<c r="${ref}"><v>${v}</v></c>`;
    if (v.startsWith('inline:')) return `<c r="${ref}" t="inlineStr"><is><t>${v.slice(7)}</t></is></c>`;
    shared.push(v); return `<c r="${ref}" s="1" t="s"><v>${shared.length - 1}</v></c>`;
  };
  sheets.forEach(([, rows], k) => {
    files[`xl/worksheets/sheet${k + 1}.xml`] = '<worksheet><sheetData>' + rows.map((r, i) => `<row r="${i + 1}">` + r.map((v, j) => cell(v, col(j) + (i + 1))).join('') + '</row>').join('') + '</sheetData></worksheet>';
  });
  files['xl/workbook.xml'] = '<workbook><sheets>' + sheets.map(([n], k) => `<sheet name="${n}" sheetId="${k + 1}" r:id="rId${k + 1}"/>`).join('') + '</sheets></workbook>';
  files['xl/_rels/workbook.xml.rels'] = '<Relationships>' + sheets.map((s, k) => `<Relationship Id="rId${k + 1}" Target="worksheets/sheet${k + 1}.xml"/>`).join('') + '</Relationships>';
  files['xl/sharedStrings.xml'] = '<sst>' + shared.map(s => `<si><t>${s}</t></si>`).join('') + '</sst>';
  return zip(files, store);
}

test('LAS text passes through', async () => {
  const [it] = await read('a.las', '~Version\nVERS. 2.0 :\n');
  assert.equal(it.kind, 'las');
});

test('CSV log table: units in names, nulls, one well per WELL value', async () => {
  const items = await read('set.csv', 'WELL,DEPTH (ft),GR (gAPI),DEN (kg/m3),NEU (%),LITH\nA-1,100,50,2500,20,sand\nA-1,101,-999.25,2400,25,sand\nB-2,500,60,2300,,shale\nB-2,501,NaN,-9999,30,shale\n');
  assert.deepEqual(items.map(i => i.well.name), ['A-1', 'B-2']);
  const a = items[0].well;
  assert.equal(a.unit, 'ft'); assert.deepEqual([...a.depth], [100, 101]);
  assert.equal(a.roles.GR, 'GR'); assert.equal(a.roles.RHOB, 'DEN'); assert.equal(a.roles.NPHI, 'NEU');
  near(a.curves[1].data[0], 2.5); near(a.curves[2].data[1], .25);
  assert.ok(isNaN(a.curves[0].data[1]));
  assert.ok(a.notes.some(n => /LITH/.test(n)));
  const again = L.toWell(a.text, a.file);
  assert.equal(again.name, 'A-1'); assert.deepEqual([...again.curves[1].data], [...a.curves[1].data]);
});

test('semicolon table, units row, decimal comma, no depth unit means metres and a note', async () => {
  const [a] = await read('w.csv', 'DEPTH;GR\n;gAPI\n10,5;40,5\n11;41\n');
  assert.equal(a.well.unit, 'm'); near(a.well.depth[0], 10.5); near(a.well.curves[0].data[0], 40.5);
  assert.equal(a.well.curves[0].unit, 'gAPI'); assert.ok(a.notes.some(n => /metres are assumed/.test(n)));
  const [b] = await read('w.txt', 'DEPTH GR\nft gAPI\n1 40\n2 41\n');
  assert.equal(b.well.unit, 'ft');
});

for (const store of [false, true]) test('xlsx ' + (store ? 'stored' : 'deflated') + ': shared and inline strings, units from a second sheet', async () => {
  const book = xlsx([
    ['About', [['inline:notes only', 'x']]],
    ['Data', [['DEPTH', 'GR', 'inline:RDEP'], [100, 45.5, '2,5'], [101, -999, 3], [102, null, 4]]],
    ['Curve Information', [['Mnemonic', 'Unit'], ['DEPTH', 'FT'], ['GR', 'gAPI'], ['RDEP', 'ohm.m']]]
  ], store);
  const [it] = await I.read('My well.xlsx', book);
  const w = it.well;
  assert.equal(w.name, 'My well'); assert.equal(w.unit, 'ft'); assert.deepEqual([...w.depth], [100, 101, 102]);
  near(w.curves[0].data[0], 45.5); assert.ok(isNaN(w.curves[0].data[1])); assert.ok(isNaN(w.curves[0].data[2]));
  near(w.curves[1].data[0], 2.5); assert.equal(w.curves[1].unit, 'ohm.m'); assert.equal(w.roles.RT, 'RDEP');
  assert.ok(w.notes.some(n => /sheet "Data"/.test(n)));
});

test('old xls and junk give plain errors', async () => {
  await assert.rejects(I.read('a.xls', new Uint8Array([0xd0, 0xcf, 0x11, 0xe0, 0, 0]).buffer), /save it as \.xlsx or CSV/);
  await assert.rejects(read('a.txt', 'hello there\nnothing here\n'), /Expected one of/);
  await assert.rejects(read('a.txt', ''), /empty/);
});

test('zones: Name, Top, Base', async () => {
  const [z] = await read('z.csv', 'Name,Top (ft),Base (ft)\nRES,3955,4095\nHOR-1,4095,4275\n');
  assert.deepEqual(z.byWell[''], [{ name: 'RES', top: 3955, base: 4095, unit: 'ft' }, { name: 'HOR-1', top: 4095, base: 4275, unit: 'ft' }]);
});

test('zones: Petrel style with WELL, BASE marker closes the zone, unknown unit stays unknown', async () => {
  const [z] = await I.read('Marker.xlsx', xlsx([['Sheet1', [['WELL', 'Surface', 'X', 'Z', 'MD', 'TWTAUTO'], ['1', 'TOP RES', 5, 9, 3955, 1117], ['1', 'BASE RES', 5, 9, 4275, 1170], ['1', 'TOP HOR', 5, 9, 4095, 1141], ['2', 'TOP RES', 5, 9, 4386, 1207]]]]));
  assert.equal(z.kind, 'zones');
  assert.deepEqual(z.byWell['1'].map(r => [r.name, r.top, r.base]), [['RES', 3955, 4095], ['HOR', 4095, 4275]]);
  assert.deepEqual(z.byWell['2'].map(r => [r.name, r.top, r.base, r.unit]), [['RES', 4386, null, null]]);
  assert.ok(z.notes.some(n => /no depth unit/.test(n)));
});

test('zones: tNavigator Well Marker MD, with # header and a lone Base marker kept', async () => {
  const [a] = await read('markers.txt', '# well marker md\nTEST-1 "Base Marker A" 1500.25\nTEST-1 "L. Sand" 2100.50\nTEST-2 "q" 120.00\n');
  assert.deepEqual(a.byWell['TEST-1'].map(r => [r.name, r.top, r.base]), [['Base Marker A', 1500.25, 2100.50], ['L. Sand', 2100.50, null]]);
  assert.equal(a.byWell['TEST-2'].length, 1);
  const [b] = await read('set', '-- made by tNavigator\n\nWell  Marker  MD\n"TEST-3"  "Top C"    1234.560  \n');
  assert.equal(b.byWell['TEST-3'][0].top, 1234.56);
});

test('Petrel BEGIN HEADER tops', async () => {
  const [z] = await read('tops', '# Petrel well tops\n# Unit in depth: ft\nVERSION 2\nBEGIN HEADER\nX\nY\nZ\nMD\nSurface\nWell\nEND HEADER\n1 2 -3 100 "Top A" "W 1"\n1 2 -4 150 "Top B" "W 1"\n');
  assert.deepEqual(z.byWell['W 1'], [{ name: 'A', top: 100, base: 150, unit: 'ft' }, { name: 'B', top: 150, base: null, unit: 'ft' }]);
});

test('core per well, percent becomes fraction', async () => {
  const [c] = await read('core.csv', 'WELL,DEPTH (ft),CPOR (%),KAIR (mD),SWCORE (%),VCLGR (frac)\nA,10,12,1.5,40,0.1\nB,20,15,2,50,0.1\nA,9,10,,30,0.1\n');
  assert.equal(c.kind, 'core'); assert.equal(c.unit, 'ft');
  assert.deepEqual(c.byWell.A.map(r => r.d), [9, 10]); near(c.byWell.A[1].por, .12); near(c.byWell.A[1].sw, .4); assert.ok(isNaN(c.byWell.A[0].k));
});

test('survey: .dev layout with comment unit and well name', async () => {
  const [s] = await read('A.dev', '# Well Name : A-1\n# Depth (Z, TVD) are given in ft\n# =====\n  MD X Y Z TVD DX DY AZIM INCL DLS\n# =====\n0 1 2 3 0 0 0 0 0 0\n100 1 2 3 99.9 0 0 90 3 1\n');
  assert.equal(s.kind, 'survey'); assert.equal(s.unit, 'ft'); assert.equal(s.wellHint, 'A-1');
  assert.deepEqual(s.rows[1], { md: 100, inc: 3, azi: 90, tvd: 99.9 });
  const [t] = await read('t.csv', 'MD (m),TVD (m)\n0,0\n10,9\n');
  assert.deepEqual(t.rows, [{ md: 0, tvd: 0 }, { md: 10, tvd: 9 }]);
});

test('checkshot: seconds and milliseconds both come back as ms', async () => {
  const [a] = await read('TEST-2', '# md twt_s\n0 0\n800 0.900\n');
  assert.equal(a.kind, 'checkshot'); near(a.rows[1].twt, 900); assert.equal(a.unit, null);
  const [b] = await read('c.txt', 'MD\tTWT\n41\t0\n1600\t520\n');
  near(b.rows[1].twt, 520);
  const [c] = await read('c.csv', 'MD,OWT (s)\n100,0.05\n200,0.1\n');
  near(c.rows[1].twt, 200);
});

const well = (unit, depth, curves) => ({ name: 'w', unit, kb: null, depth: Float64Array.from(depth), roles: L.findRoles(curves), curves });
const curve = (name, v) => ({ name, unit: '', about: '', data: Float64Array.from(v) });

test('mergeInto: interpolates, keeps gaps, nearest for flags, leaves existing curves', () => {
  const w = well('m', [0, .5, 1, 1.5, 2, 6, 11], [curve('GR', [1, 1, 1, 1, 1, 1, 1])]);
  const o = well('m', [0, 1, 2, 3, 4, 5, 10], [curve('GR', [9, 9, 9, 9, 9, 9, 9]), curve('RHOB', [2, 2.2, 2.4, NaN, NaN, NaN, 2.6]), curve('FLAG', [0, 1, 1, 0, 0, 0, 1])]);
  assert.deepEqual(I.mergeInto(w, o), ['RHOB', 'FLAG']);
  const r = w.curves[1].data;
  [2, 2.1, 2.2, 2.3, 2.4].forEach((v, i) => near(r[i], v));
  assert.ok(isNaN(r[5])); assert.ok(isNaN(r[6]));
  assert.deepEqual([...w.curves[2].data].slice(0, 5), [0, 1, 1, 1, 1]);
  assert.ok(isNaN(w.curves[2].data[5])); assert.equal(w.roles.RHOB, 'RHOB'); assert.equal(w.curves[0].data[0], 1);
});

test('mergeInto: feet source into a metre well, and the saved text holds the new curve', () => {
  const w = well('m', [0, .3048, .6096], [curve('GR', [1, 2, 3])]); w.text = 'old';
  I.mergeInto(w, well('ft', [0, 2], [curve('DT', [100, 120])]));
  [100, 110, 120].forEach((v, i) => near(w.curves[1].data[i], v));
  assert.equal(L.toWell(w.text, 'x').curves.length, 2);
});
