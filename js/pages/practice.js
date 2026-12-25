/* The Practice page: open a made-up field, do the interpretation, and have it marked against the known earth. */
(function () {
  'use strict';
  var MAX = { horizon: 30, faults: 20, tie: 15, pay: 10, contact: 6, area: 4, volume: 10, next: 5 };
  /* What the student has done so far, from the app's own state. No truth is used here. */
  function progress(wells, state, ans) {
    var tied = wells.filter(function (w) { var t = w.ext && w.ext.tie; return t && t.td && t.td.length > 1; }).length;
    var hz = state.horizons.filter(function (h) { return !/^truth/i.test(h.name); }), cover = 0;
    hz.forEach(function (h) { var n = 0; for (var i = 0; i < h.grid.length; i++) if (h.grid[i] === h.grid[i]) n++; cover = Math.max(cover, h.grid.length ? 100 * n / h.grid.length : 0); });
    var sticks = state.faults.filter(function (f) { return !/^truth/i.test(f.name); }).reduce(function (s, f) { return s + f.sticks.filter(function (x) { return x.length > 1; }).length; }, 0);
    var rw = wells.filter(function (w) { return w.rwFrom && w.rwFrom !== 'guess'; }).length, has = function (k) { return ans[k] !== undefined && ans[k] !== null && ans[k] !== ''; };
    return [
      ['Tie the wells', tied + ' of ' + wells.length + ' tied'],
      ['Map the reservoir top', hz.length ? Math.round(cover) + '% of the area picked' : 'no horizon yet'],
      ['Pick the faults', sticks ? sticks + ' stick' + (sticks > 1 ? 's' : '') : 'none yet'],
      ['Net pay at the wells', rw ? 'Rw set in ' + rw + ' of ' + wells.length + ' wells' : 'Rw not set yet'],
      ['Contact and closure area', (has('contact') ? 'contact typed' : 'no contact') + ', ' + (has('area') ? 'area typed' : 'no area')],
      ['Oil or gas in place', has('volume') && has('fluid') ? 'typed' : 'not typed'],
      ['Next well', has('il') && has('xl') ? 'IL ' + ans.il + ', XL ' + ans.xl : 'not chosen']
    ];
  }
  if (typeof module !== 'undefined' && module.exports) { module.exports = { progress: progress, MAX: MAX }; return; }

  var P = window.OHPractice, ui = { seed: null, level: null, busy: false, ask: null, showAsk: false, marks: null };
  function kept(api) { var e = api.seis.state.ext.practice; return e && e.answers ? e : null; }
  function mine(api) { return api.wells().filter(function (w) { return /^MADEUP-\d/.test(w.name); }); }
  function file(text, name) { return new File([text], name); }

  /* Wait until openFiles has finished; it reports nothing back. */
  function until(test) { return new Promise(function (ok, no) { var t0 = Date.now(); (function look() { if (test()) return ok(); if (Date.now() - t0 > 30000) return no(new Error('The practice files did not open.')); setTimeout(look, 50); })(); }); }

  /* Open the practice field as an example project. start(api) with no more reopens the field in use. */
  var goBack = null;
  function start(api, seed, level, sure) {
    if (ui.busy) return;
    var st = api.seis.state, e = kept(api);
    if (seed === undefined) { seed = e ? e.seed : 1; level = e ? e.level : 1; }
    var same = e && e.seed === seed && e.level === level && mine(api).length === 3, name = P.fileName(seed, level);
    if (same && api.seis.vol && api.seis.vol.name === name) { api.go('practice'); return; }
    var picks = st.horizons.length || st.faults.some(function (f) { return f.sticks.length; });
    if (!same && picks && !sure && e) { ui.ask = { seed: seed, level: level }; api.go('practice'); api.redraw(); return; }
    var back = same && api.page ? api.page() : 'practice'; ui.ask = null; ui.busy = true; api.say('Building the practice field.');
    return P.make(seed, level, function (q, t) { api.say(t + ' ' + Math.round(100 * q) + '%'); }).then(function (made) {
      var list = [], other = api.wells().some(function (w) { return !w.example && !/^MADEUP-\d/.test(w.name); }) || (st.file && !/^MADEUP_practice/.test(st.file.name)); goBack = null;
      if (!same) {
        if (other) { goBack = api.startNew(); st = api.seis.state; } // never mix it with real work
        made.wells.forEach(function (w) { list.push(file(w.text, w.name + '.las'), file(w.zonesText, w.name + '_zones.csv'), file(w.checkshotText, w.name + '_checkshot.txt')); });
        var ws = api.wells(); for (var i = ws.length - 1; i >= 0; i--) if (/^MADEUP-\d/.test(ws[i].name)) ws.splice(i, 1);
        api.seis.load(null); ui.marks = null;
      }
      list.push(file(P.segy(made), made.vol.name));
      api.openFiles(list);
      return until(function () { return api.seis.vol && api.seis.vol.name === name && mine(api).length === 3; }).then(function () {
        return new Promise(function (ok) { setTimeout(ok, 60); }); // let openFiles save and show its own message first
      }).then(function () {
        if (!same) api.seis.state.ext.practice = { seed: seed, level: level, answers: {}, shown: false };
        api.store(); ui.busy = false;
        api.go(back);
        api.say('Practice field ' + seed + ' is open. It is made up by a formula: no real place, no real data.' + (goBack ? ' It is a project of its own, so yours was put aside.' : ''), false, goBack);
      });
    }).catch(function (err) { ui.busy = false; api.say('The practice field could not be built: ' + err.message, true); });
  }

  /* ---------- marking ---------- */
  function mark(api) {
    var e = kept(api), m = P.model(e.seed, e.level), a = e.answers, st = api.seis.state, wells = mine(api), rows = [], n = api.n;
    function row(key, title, share, yours, truth, learn) { rows.push({ title: title, max: MAX[key], score: Math.round(share * MAX[key] * 10) / 10, yours: yours, truth: truth, learn: learn }); }
    var hz = st.horizons.filter(function (h) { return !/^truth/i.test(h.name); }), top = P.surface(m, 'top'), h = hz.filter(function (x) { return x.id === a.horizon; })[0];
    if (!h) h = hz.filter(function (x) { return /res/i.test(x.name); })[0] || hz.slice().sort(function (x, y) { return P.markHorizon(top, y.grid).score - P.markHorizon(top, x.grid).score; })[0];
    var q = P.markHorizon(top, h && h.grid);
    row('horizon', 'Reservoir top', q.score, q.n ? h.name + ': RMS error ' + n(q.rms, 1) + ' ms, ' + n(q.within, 0) + '% of the area within 8 ms, ' + n(q.covered, 0) + '% picked.' : 'No horizon picked.', 'The true top is the trough where impedance drops into the sand.',
      !q.n ? 'Start at a well: find the RES time from your tie, then follow that event outwards.' : q.covered < 80 ? 'Picked parts count only where you have them, so finish the map before you trust a volume from it.' : Math.abs(q.bias) > 8 ? 'Your surface sits ' + n(Math.abs(q.bias), 0) + ' ms ' + (q.bias > 0 ? 'below' : 'above') + ' the truth on average: check which peak or trough you are following.' : q.within < 80 ? 'Most misses are usually next to faults and at the contact, so check those lines again.' : 'A consistent pick on one event, checked at the wells, is what makes a map you can use.');
    var f = P.markFaults(m, st.faults.filter(function (x) { return !/^truth/i.test(x.name); }));
    row('faults', 'Faults', f.score, f.list.filter(function (x) { return x.found; }).length + ' of ' + m.faults.length + ' found. ' + f.list.map(function (x, i) { return x.found ? 'Fault ' + (i + 1) + ': ' + n(x.dist, 0) + ' m from the true plane on average.' : 'Fault ' + (i + 1) + ': missed.'; }).join(' ') + (f.wrong ? ' ' + f.wrong + ' stick' + (f.wrong > 1 ? 's are' : ' is') + ' more than 150 m from any fault.' : ''), m.faults.length + ' normal fault' + (m.faults.length > 1 ? 's' : '') + ', dipping ' + m.faults.map(function (x) { return n(x.dip, 0); }).join(' and ') + ' degrees.',
      !f.sticks ? 'Look for reflectors that stop and start again higher or lower; a time slice shows the trace of the fault.' : 'Pick the same fault on every few lines and check it on a time slice; one stick alone can be noise.');
    var tied = 0, sum = 0, errs = [];
    wells.forEach(function (w) {
      var i = +w.name.slice(7) - 1, t = w.ext.tie;
      if (!(t && t.td && t.td.length > 1) || !m.wells[i]) { errs.push(w.name + ' not tied.'); return; }
      var td = api.seis.td(w), r = P.markTie(m, i, td.toT); tied++; sum += r.score; errs.push(w.name + ': ' + n(r.err, 1) + ' ms off.');
    });
    row('tie', 'Well ties', sum / 3, errs.join(' '), 'The checkshot times are exact in this field. Real ones have errors.', !tied ? 'Tie each well before you pick: it tells you which wiggle is the reservoir top.' : 'The sonic in MADEUP-2 reads a little slow, so integrated sonic alone drifts from the checkshot.');
    var ps = 0, lines = [], tl = [], done = 0;
    wells.forEach(function (w) {
      var i = +w.name.slice(7) - 1, z = w.zones.filter(function (x) { return /^res/i.test(x.name); })[0], truth = P.truePay(m, i);
      tl.push(w.name + ' ' + n(truth, 1) + ' m');
      if (w.rwFrom === 'guess' || !z) { lines.push(w.name + ': not counted, ' + (z ? 'Rw is still the first guess.' : 'it has no RES zone.')); return; }
      var pay = api.P.summary(w.depth, w.h, w.calc, z.top, z.base - 1e-6).pay; done++; ps += P.markPay(m, i, pay).score; lines.push(w.name + ': ' + n(pay, 1) + ' m.');
    });
    row('pay', 'Net pay in RES', ps / 3, lines.join(' '), tl.join(', ') + '.', !done ? 'Set Rw from the value given in the brief or from a water zone, then check the cutoffs.' : 'Pay depends on Rw, m and the cutoffs; change one and see how far the number moves.');
    var got = function (k) { return a[k] !== undefined && a[k] !== null && a[k] !== ''; };
    row('contact', 'Fluid contact', P.markNumber(a.contact, m.contact, 'contact'), got('contact') ? n(+a.contact, 0) + ' m below sea level.' : 'Not typed.', n(m.contact, 0) + ' m below sea level (' + (m.fluid === 'oil' ? 'oil' : 'gas') + ' over water).', 'A flat event that cuts across the dipping reflectors is the contact; turn its time into depth with a well.');
    row('area', 'Closure area', P.markNumber(a.area, m.area, 'area'), got('area') ? a.area + ' km2.' : 'Not typed.', n(m.area, 2) + ' km2 inside the contact. The structure could hold down to ' + n(m.spill, 0) + ' m, its spill point.', 'The closure is where the top of the reservoir is higher than the contact; it is not filled to the spill point here.');
    var right = a.fluid === m.fluid, vunit = m.fluid === 'oil' ? 'million stock-tank barrels of oil' : 'billion standard cubic feet of gas';
    row('volume', 'Volume in place', right ? P.markNumber(a.volume, m.volume, 'volume') : 0, got('volume') && a.fluid ? a.volume + ' for ' + a.fluid + '.' + (right ? '' : ' The fluid is wrong, so no marks.') : 'Fluid or volume not typed.', n(m.volume, 1) + ' ' + vunit + ' (a second way of adding it up gives ' + n(m.volumeCheck, 1) + '). Porosity ' + n(m.phi, 3) + ', Sw ' + n(m.sw, 2) + '.', right ? 'Most of the error in a volume comes from the area and the net thickness, not the arithmetic.' : 'Neutron reading far below density porosity points to gas; a small gap points to oil.');
    var nx = got('il') && got('xl') ? P.markWell(m, +a.il, +a.xl) : null;
    row('next', 'Next well', nx ? nx.score : 0, nx ? 'IL ' + a.il + ', XL ' + a.xl + (nx.inside ? '' : ' is outside the survey.') : 'Not chosen.', !nx || !nx.inside ? 'Anywhere with sand above the contact, ' + n(m.area, 2) + ' km2 in all.' : nx.on ? 'It finds ' + n(nx.net, 0) + ' m of net sand above the contact, ' + n(nx.near, 0) + ' m from the nearest well.' : 'It misses: no sand above the contact there.', 'A new well should test thick pay where you have no well yet, inside the closure.');
    ui.marks = { rows: rows, total: rows.reduce(function (s, r) { return s + r.score; }, 0), shown: e.shown, horizons: hz, used: h && h.id, key: e.seed + ':' + e.level };
  }

  function reveal(api) {
    var e = kept(api), m = P.model(e.seed, e.level), s = api.seis, f = s.state.file;
    if (!f) return;
    s.state.horizons = s.state.horizons.filter(function (h) { return !/^Truth /.test(h.name); });
    s.state.faults = s.state.faults.filter(function (h) { return !/^Truth /.test(h.name); });
    [['top', 'Truth reservoir top'], ['lime', 'Truth lime marker'], ['contact', 'Truth contact']].forEach(function (x) { var h = s.addHorizon(x[1]); h.grid = P.surface(m, x[0]); });
    m.faults.forEach(function (_, i) { s.addFault('Truth fault ' + (i + 1)).sticks = P.faultSticks(m, i); });
    e.shown = true; ui.showAsk = false; s.emit('horizons'); s.emit('faults'); api.store();
    api.say('The true surfaces and faults are now in your list, with names that start with Truth.'); api.redraw();
  }

  function table(api, head, rows) {
    var el = api.el;
    return el('table', {}, [el('thead', {}, el('tr', {}, head.map(function (t) { return el('th', { text: t }); }))), el('tbody', {}, rows.map(function (r) { return el('tr', {}, r.map(function (c) { return el('td', { text: c }); })); }))]);
  }

  function draw(box, api) {
    var el = api.el, add = function (x) { [].concat(x).forEach(function (q) { if (q) box.append(q); }); }, e = kept(api);
    if (ui.seed === null || e && ui.from !== e.seed + ':' + e.level) { ui.seed = e ? e.seed : 1; ui.level = e ? e.level : 1; ui.from = e ? e.seed + ':' + e.level : ''; }
    add(api.heading('Practice field', 'Train on a field with known answers. It is made up by a formula: not a real place.'));
    var main = box, more = e ? el('details', { class: 'more' }, el('summary', { text: 'Open another field' })) : null; if (more) box = more;
    add(api.choose('Level', Object.keys(P.LEVELS).map(function (k) { return [k, P.LEVELS[k]]; }), String(ui.level), function (v) { ui.level = +v; api.redraw(); }));
    add(el('p', { class: 'plotnote', text: P.ABOUT[ui.level] }));
    add(api.field('Field number', '', api.numIn(ui.seed, 1, function (v) { ui.seed = Math.max(0, Math.round(v)); })));
    add(el('div', { class: 'row' }, [api.button(e ? 'New field' : 'Open the field', function () { start(api, ui.seed, ui.level); }, 'b main'), e && api.button('Pick another number', function () { ui.seed = 1 + Math.floor(Math.random() * 9999); api.redraw(); })]));
    add(el('p', { class: 'plotnote', text: 'The same number and level always give the same field, so friends can compete on one.' }));
    box = main;
    if (ui.ask) add([el('p', { class: 'warn', text: 'Opening a new field throws away the horizons and faults you have picked now.' }), el('div', { class: 'row' }, [api.button('Throw them away and open it', function () { start(api, ui.ask.seed, ui.ask.level, true); }), api.button('Keep my picks', function () { ui.ask = null; api.redraw(); })])]);
    if (!e) return;

    var a = e.answers, wells = mine(api), m = P.model(e.seed, e.level);
    function setup() { if (ui.ask) more.open = true; add(more); }
    if (!api.seis.vol) add([el('p', { class: 'lead', text: 'The seismic is not saved in the browser. Build it again; your picks are kept.' }), el('div', { class: 'row' }, [api.button('Rebuild the seismic', function () { start(api); }, 'b main')])]);
    if (wells.length < 3) add(el('p', { class: 'plotnote', text: 'A practice well has been closed. Open the field again with another number, or undo the close.' }));

    add(el('h4', { text: 'Your task (field ' + e.seed + ', level ' + e.level + ')' }));
    add(el('p', { class: 'lead', text: 'A dome has been drilled by three wells. Say how much oil or gas it holds and where to drill next.' }));
    add(el('ol', { style: 'padding-left:20px;margin-top:6px' }, ['Tie the three wells to the seismic.', 'Map the top of the reservoir, zone RES, over the whole survey.', 'Pick the faults as sticks.', 'Work out net pay in RES in each well.', 'Find the fluid contact and the area inside it.', 'Estimate the oil or gas in place.', 'Choose the next well.'].map(function (t) { return el('li', { text: t }); })));
    add(el('h4', { text: 'What you are given' }));
    add(table(api, ['', 'Value'], [['Rw at the reservoir', m.rw + ' ohm.m'], ['Archie a, m, n', m.a + ', ' + m.m + ', ' + m.n], ['Rock', 'sandstone, grain density 2.65'], ['Kelly bushing', P.KB + ' m above sea level'], ['Bo if oil (assumed)', P.BO + ' rm3/sm3'], ['Bg if gas (assumed)', P.BG + ' rm3/sm3']]));
    add(el('p', { class: 'plotnote', text: 'Seismic time 0 is sea level and the wells are vertical. A rise in impedance is a peak. Volume in place = net rock volume × porosity × (1 − Sw) / B.' }));
    add(el('div', { class: 'row' }, [api.button('Download the SEG-Y file', function () { api.say('Building the file.'); P.make(e.seed, e.level).then(function (made) { api.download(made.vol.name, P.segy(made), 'application/octet-stream'); api.say(''); }); }, 'link')]));

    add(el('h4', { text: 'Your answers' }));
    function num(label, small, k, step) {
      var i = api.numIn(a[k], step, function (v) { a[k] = v; api.store(); });
      i.addEventListener('change', function () { if (!i.value.trim()) { delete a[k]; api.store(); } api.redraw(); });
      return api.field(label, small, i);
    }
    add(num('Contact depth', 'm below sea level', 'contact', 5));
    add(num('Area inside it', 'km2', 'area', .1));
    add(api.choose('Fluid above the water', [['', 'not decided'], ['oil', 'oil'], ['gas', 'gas']], a.fluid || '', function (v) { a.fluid = v; api.store(); api.redraw(); }));
    add(num('Volume in place', a.fluid === 'gas' ? 'billion scf' : a.fluid === 'oil' ? 'million stb' : 'oil: million stb, gas: billion scf', 'volume', 1));
    add(num('Next well, inline', P.IL0 + ' to ' + (P.IL0 + P.NIL - 1), 'il', 1));
    add(num('Next well, crossline', P.XL0 + ' to ' + (P.XL0 + P.NXL - 1), 'xl', 1));

    add(el('h4', { text: 'Progress' }));
    add(table(api, ['Task', 'So far'], progress(wells, api.seis.state, a)));

    add(el('div', { class: 'row' }, [api.button('Mark my work', function () { mark(api); api.redraw(); }, 'b main'), api.button('Show the answers', function () { ui.showAsk = true; api.redraw(); })]));
    if (ui.showAsk) add([el('p', { class: 'warn', text: 'This adds the true surfaces and faults to your project. A mark taken after that is not a fair test.' }), el('div', { class: 'row' }, [api.button('Yes, show them', function () { reveal(api); }), api.button('Not yet', function () { ui.showAsk = false; api.redraw(); })])]);

    var k = ui.marks;
    if (!k || k.key !== e.seed + ':' + e.level) { setup(); return; }
    add(el('h4', { text: 'Your mark: ' + api.n(k.total, 0) + ' out of 100' }));
    add(el('p', { class: 'plotnote', text: (k.shown ? 'The answers had been shown when this was marked. ' : '') + 'Marking shows the true values, so a later mark is practice, not a fresh test. The points per task were chosen for this trainer; a real competition has its own.' }));
    if (k.horizons.length > 1) add(api.choose('Horizon marked as top', k.horizons.map(function (h) { return [h.id, h.name]; }), k.used, function (v) { a.horizon = v; api.store(); mark(api); api.redraw(); }));
    k.rows.forEach(function (r) {
      add(el('div', { class: 'work' }, [el('b', { text: r.title + ': ' + r.score + ' of ' + r.max }), el('p', { class: 't', text: 'You: ' + r.yours }), el('p', { class: 't', text: 'Truth: ' + r.truth }), el('p', { class: 't plotnote', text: r.learn })]));
    });
    setup();
  }

  P.start = start;
  window.OHPages = window.OHPages || {};
  window.OHPages.practice = { label: 'Practice', bare: true, draw: draw };
})();
