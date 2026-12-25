/* Opening, saving in place and the recent list. The browser keeps a link to each file, not the file itself.
   Chrome and Edge can do this. Other browsers download on save, and keep a copy of saved projects for the recent list. */
(function () {
  'use strict';
  var KEEP = 10, db = null, can = !!(window.showOpenFilePicker && window.showSaveFilePicker), TYPES = [{ description: 'Openhole project', accept: { 'application/json': ['.openhole', '.json'] } }];
  var ready = new Promise(function (ok) { try { var r = indexedDB.open('openhole-files', 1); r.onupgradeneeded = function () { r.result.createObjectStore('recent', { keyPath: 'id' }); r.result.createObjectStore('seismic'); }; r.onsuccess = function () { db = r.result; ok(); }; r.onerror = function () { ok(); }; } catch (e) { ok(); } });
  function run(store, mode, f) { return ready.then(function () { if (!db) return undefined; return new Promise(function (ok) { try { var t = db.transaction(store, mode), q = f(t.objectStore(store)); t.oncomplete = function () { ok(q && q.result); }; t.onerror = t.onabort = function () { ok(undefined); }; } catch (e) { ok(undefined); } }); }); }
  async function allowed(h, mode, ask) { var o = { mode: mode || 'read' }; try { return await h.queryPermission(o) === 'granted' || !!ask && await h.requestPermission(o) === 'granted'; } catch (e) { return false; } }
  async function fileOf(h) { var f = await h.getFile(); f.handle = h; return f; }
  function gone(e) { return e && e.name === 'AbortError'; } // the person closed the window
  async function same(a, b) { if (!a.handles || !b.handles || a.handles.length !== b.handles.length) return !a.handles && !b.handles && a.name === b.name; for (var i = 0; i < a.handles.length; i++) { try { if (!await a.handles[i].isSameEntry(b.handles[i])) return false; } catch (e) { return false; } } return true; }
  var shell = window.chrome && window.chrome.webview; // set when running as the Windows program
  var me = window.OHFiles = {
    shell: !!shell, tell: function (what) { if (shell) shell.postMessage(what); },
    /* Files that Windows hands to the program: a double-click, or dropped on its icon. */
    listen: function (f) { if (!shell) return; shell.addEventListener('message', function (e) { if (e.data !== 'open') return; Promise.all([].slice.call(e.additionalObjects || []).map(fileOf)).then(f); }); shell.postMessage('ready'); },
    can: can,
    /* Files chosen by the person, each with its handle. Null when the browser cannot; [] when they cancelled. */
    pick: async function () { if (!can) return null; try { return await Promise.all((await window.showOpenFilePicker({ multiple: true })).map(fileOf)); } catch (e) { if (gone(e)) return []; throw e; } },
    /* Handle of a new project file; null when cancelled. */
    place: async function (name) { try { return await window.showSaveFilePicker({ suggestedName: name, types: TYPES }); } catch (e) { if (gone(e)) return null; throw e; } },
    write: async function (h, text) { if (!await allowed(h, 'readwrite', true)) throw new Error('the browser was not allowed to write to ' + h.name); var w = await h.createWritable(); await w.write(text); await w.close(); },
    /* e: {kind: 'project' or 'files', name, handles} or {kind: 'project', name, text} */
    remember: async function (e) { var l = await me.recent(), out = []; for (var i = 0; i < l.length; i++) if (await same(l[i], e)) out.push(l[i].id); e = Object.assign({ id: Date.now() + Math.random(), when: Date.now() }, e); await run('recent', 'readwrite', function (s) { out.concat(l.filter(function (x) { return out.indexOf(x.id) < 0; }).slice(KEEP - 1).map(function (x) { return x.id; })).forEach(function (k) { s.delete(k); }); return s.put(e); }); },
    recent: async function () { return (await run('recent', 'readonly', function (s) { return s.getAll(); }) || []).sort(function (a, b) { return b.when - a.when; }); },
    clear: function () { return run('recent', 'readwrite', function (s) { return s.clear(); }); }, drop: function (id) { return run('recent', 'readwrite', function (s) { return s.delete(id); }); },
    /* The files of one line in the list. missing: names that were moved, deleted or not allowed. */
    reopen: async function (e) { if (!e.handles) return { files: [new File([e.text], e.name)], missing: [] }; var files = [], missing = []; for (var i = 0; i < e.handles.length; i++) { try { if (!await allowed(e.handles[i], 'read', true)) throw 0; files.push(await fileOf(e.handles[i])); } catch (x) { missing.push(e.handles[i].name); } } return { files: files, missing: missing }; },
    keepSeismic: function (f) { if (f.handle) return run('seismic', 'readwrite', function (s) { return s.put(f.handle, f.name + '|' + f.size); }); },
    /* The seismic file a project was made with, if the browser still has its link. ask: may show the permission question (needs a click). */
    seismic: async function (o, ask) { var h = o && await run('seismic', 'readonly', function (s) { return s.get(o.name + '|' + o.size); }); if (!h || !await allowed(h, 'read', ask)) return null; try { var f = await fileOf(h); return f.size === o.size ? f : null; } catch (e) { return null; } }
  };
})();
