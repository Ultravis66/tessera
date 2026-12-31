// SPDX-License-Identifier: GPL-3.0-or-later
// Steps on a finished mesh (make it 2D, scale, mirror, refine, thin walls, join, ...), meshes from other programs and
// from blocks: the group "Mesh steps" on the Mesh tab. The server side is tools/solver/meshsteps.py; it also says which
// fields each step has, so that a new step needs nothing here.
//
// formHtml, formRead and formWire draw such a list of fields in a dialog; programs.js and outline.js use them too.

export function createForms({ $, esc, api, toast, S, uploadFile, pickPart, PICKED, TOKEN }) {
  // is a field shown, given the values of the others?
  const shown = (f, v) => Object.entries(f.when || {}).every(([k, want]) => (Array.isArray(want) ? want : [want]).includes(v[k]));
  const pair = (o) => (Array.isArray(o) ? o : [o, o]);

  function row(f) {
    const id = 'ff_' + f.path, tip = f.help ? ' title="' + esc(f.help) + '"' : '';
    const label = '<label for="' + esc(id) + '"' + tip + '>' + esc(f.label) + '</label>';
    const unit = f.unit ? '<span class="muted small">' + esc(f.unit) + '</span>' : '';
    const v = f.value === null || f.value === undefined ? '' : f.value;
    const at = ' id="' + esc(id) + '" data-ff="' + esc(f.path) + '"' + tip;
    let h;
    if (f.type === 'choice') {
      h = label + '<select class="grow"' + at + '>' + (f.options || []).map((o) => { const [a, b] = pair(o); return '<option value="' + esc(a) + '"' + (String(a) === String(v) ? ' selected' : '') + '>' + esc(b) + '</option>'; }).join('') + '</select>'
        + (f.pick ? '<button class="btn ghost" data-ffpick="' + esc(f.path) + '" title="Then click the patch in the 3D view">Click it…</button>' : '');
    } else if (f.type === 'bool') {
      h = label + '<input type="checkbox"' + at + (v ? ' checked' : '') + '>' + (f.about ? '<span class="small muted grow">' + esc(f.about) + '</span>' : '');
    } else if (f.type === 'vector') {
      h = label + '<span class="vec grow"' + ' data-ffvec="' + esc(f.path) + '">' + [0, 1, 2].map((i) => '<input type="text" inputmode="decimal" spellcheck="false" data-i="' + i + '" aria-label="' + esc(f.label + ' ' + 'xyz'[i]) + '" value="' + esc((v || [0, 0, 0])[i]) + '"' + tip + '>').join('') + '</span>' + unit;
    } else if (f.type === 'patches') {
      const on = new Set(v || []);
      h = label + '<span class="checks grow" data-ffset="' + esc(f.path) + '">' + ((f.options || []).map((o) => { const [a, b] = pair(o); return '<label class="check"><input type="checkbox" value="' + esc(a) + '"' + (on.has(a) ? ' checked' : '') + '> ' + esc(b) + '</label>'; }).join('') || '<span class="muted small">none</span>') + '</span>';
    } else if (f.type === 'code') {
      h = '<div class="grow"><div' + tip + '>' + esc(f.label) + '</div><textarea spellcheck="false" rows="' + (f.rows || 8) + '" class="wide ffcode"' + at + '>' + esc(v) + '</textarea></div>';
    } else if (f.type === 'case') {
      h = label + '<input class="grow" list="ffcases" spellcheck="false" placeholder="choose a case"' + at + ' value="' + esc(v) + '"><datalist id="ffcases">' + (S.cases || []).filter((c) => c.case !== S.case).map((c) => '<option value="' + esc(c.case) + '">').join('') + '</datalist>';
    } else if (f.type === 'file') {
      h = label + '<input class="grow" type="text" spellcheck="false" placeholder="a file on this machine"' + at + ' value="' + esc(v) + '"><button class="btn" data-ffbrowse="' + esc(f.path) + '">Browse…</button>'
        + (f.upload === false ? '' : '<label class="btn" title="Send a file from this computer (when the page runs on another one)" style="width:auto">Send…<input type="file" data-ffupload="' + esc(f.path) + '" hidden></label>');
    } else {
      h = label + '<input class="grow" type="text"' + (f.type === 'number' || f.type === 'int' ? ' inputmode="decimal"' : '') + ' spellcheck="false"' + (f.about ? ' placeholder="' + esc(f.about) + '"' : '') + (f.optionsFrom ? ' list="ffl_' + esc(f.path) + '"' : '') + at + ' value="' + esc(v) + '">'
        + (f.optionsFrom ? '<datalist id="ffl_' + esc(f.path) + '"></datalist>' : '') + unit;
    }
    return '<div class="row ffrow" data-ffrow="' + esc(f.path) + '">' + h + '</div>' + (f.note ? '<p class="small muted ffnote" data-ffrow="' + esc(f.path) + '">' + esc(f.note) + '</p>' : '');
  }

  function formHtml(fields) { return '<div class="ffform">' + fields.map(row).join('') + '<p class="small muted" id="ffhelp"></p></div>'; }

  function formRead(root, fields) {
    const out = {};
    for (const f of fields) {
      if (f.type === 'vector') out[f.path] = [...root.querySelectorAll('[data-ffvec="' + CSS.escape(f.path) + '"] input')].map((i) => i.value.trim());
      else if (f.type === 'patches') out[f.path] = [...root.querySelectorAll('[data-ffset="' + CSS.escape(f.path) + '"] input:checked')].map((i) => i.value);
      else {
        const el = root.querySelector('[data-ff="' + CSS.escape(f.path) + '"]');
        if (el) out[f.path] = f.type === 'bool' ? el.checked : el.value;
        if (el && el.dataset.upload) out.upload = el.dataset.upload;
      }
    }
    return out;
  }

  function formSet(root, fields, values) {
    for (const f of fields) {
      if (!(f.path in values)) continue;
      const v = values[f.path];
      if (f.type === 'vector') root.querySelectorAll('[data-ffvec="' + CSS.escape(f.path) + '"] input').forEach((i, k) => { i.value = v[k]; });
      else if (f.type === 'patches') root.querySelectorAll('[data-ffset="' + CSS.escape(f.path) + '"] input').forEach((i) => { i.checked = v.includes(i.value); });
      else { const el = root.querySelector('[data-ff="' + CSS.escape(f.path) + '"]'); if (el) { if (f.type === 'bool') el.checked = !!v; else el.value = v === null ? '' : v; } }
    }
  }

  // a list of folders and files to choose from, above the dialog
  function browseFile(start, exts, folderToo) {
    return new Promise((resolve) => {
      const ov = document.createElement('div'); ov.className = 'overlay2';
      ov.innerHTML = '<div class="box"><div class="fbody">Reading…</div><div class="row buttons">' + (folderToo ? '<button class="btn" data-use>Use this folder</button>' : '') + '<button class="btn" data-no>Cancel</button></div></div>';
      document.body.appendChild(ov);
      let here = '';
      const done = (v) => { ov.remove(); resolve(v); };
      ov.querySelector('[data-no]').onclick = () => done(null);
      if (folderToo) ov.querySelector('[data-use]').onclick = () => done(here);
      const show = async (dir) => {
        let r; try { r = await api('mesh/browse', { dir, ext: (exts || []).join(',') }); } catch (e) { toast(e.message, 5000); if (dir) return show(''); return done(null); }
        here = r.dir;
        const base = r.dir.replace(/\/$/, '');
        const rows = (r.parent ? ['<div class="dir" data-dir="' + esc(r.parent) + '"><span>↑ up</span></div>'] : [])
          .concat(r.folders.map((f) => '<div class="dir" data-dir="' + esc(base + '/' + f) + '"><span>' + esc(f) + '/</span></div>'))
          .concat(r.files.map((f) => '<div data-file="' + esc(base + '/' + f.name) + '"><span>' + esc(f.name) + '</span><span class="muted small">' + (f.size > 1e6 ? (f.size / 1e6).toFixed(1) + ' MB' : Math.ceil(f.size / 1e3) + ' kB') + '</span></div>'));
        const body = ov.querySelector('.fbody');
        body.innerHTML = '<b>Choose a file</b><div class="row"><input class="wide fdir" value="' + esc(r.dir) + '" spellcheck="false"><button class="btn fgo">Go</button></div><div class="browse">' + (rows.join('') || '<div class="off"><span>nothing here</span></div>') + '</div>'
          + '<p class="small muted">' + (exts && exts.length ? 'Files shown: ' + esc(exts.join(' ')) + '. Another one: type its whole path in the dialog.' : 'All files are shown.') + '</p>';
        body.querySelector('.fgo').onclick = () => show(body.querySelector('.fdir').value);
        body.querySelector('.fdir').onkeydown = (ev) => { if (ev.key === 'Enter') show(body.querySelector('.fdir').value); };
        body.querySelectorAll('[data-dir]').forEach((el) => { el.onclick = () => show(el.dataset.dir); });
        body.querySelectorAll('[data-file]').forEach((el) => { el.onclick = () => done(el.dataset.file); });
      };
      show(start);
    });
  }

  function formWire(root, fields, changed) {
    const update = () => {
      const v = formRead(root, fields);
      for (const f of fields) root.querySelectorAll('[data-ffrow="' + CSS.escape(f.path) + '"]').forEach((el) => { el.hidden = !shown(f, v); });
      if (changed) changed(v);
    };
    root.addEventListener('input', (ev) => { if (ev.target.dataset.upload) delete ev.target.dataset.upload; update(); });
    root.addEventListener('change', async (ev) => {
      const up = ev.target.dataset.ffupload;
      if (up && ev.target.files[0]) {
        const el = root.querySelector('[data-ff="' + CSS.escape(up) + '"]'); const file = ev.target.files[0];
        el.value = 'sending ' + file.name + '…';
        try { const r = await uploadMesh(file); el.value = file.name; el.dataset.upload = r.upload; } catch (e) { el.value = ''; toast(e.message, 6000); }
      }
      update();
    });
    // the help of the field one is in stands under the form: a tooltip alone is easily missed
    root.addEventListener('focusin', (ev) => {
      const r = ev.target.closest('[data-ffrow]'); const f = r && fields.find((x) => x.path === r.dataset.ffrow);
      const p = root.querySelector('#ffhelp'); if (p) p.textContent = f && f.help ? f.label + ': ' + f.help : '';
    });
    root.querySelectorAll('[data-ffbrowse]').forEach((b) => { b.onclick = async (ev) => {
      ev.preventDefault();
      const f = fields.find((x) => x.path === b.dataset.ffbrowse), el = root.querySelector('[data-ff="' + CSS.escape(f.path) + '"]');
      const p = await browseFile(el.value.trim() || S.workFolder || '', f.ext, f.folderToo);
      if (p) { el.value = p; delete el.dataset.upload; el.dispatchEvent(new Event('input', { bubbles: true })); }
    }; });
    // click a patch in the 3D view: the dialog steps aside until one is clicked
    root.querySelectorAll('[data-ffpick]').forEach((b) => { b.onclick = (ev) => {
      ev.preventDefault();
      const f = fields.find((x) => x.path === b.dataset.ffpick), el = root.querySelector('[data-ff="' + CSS.escape(f.path) + '"]');
      const dlg = $('#modal'); dlg.hidden = true; PICKED.clear();
      toast('Click the patch in the 3D view (Escape: back to the dialog)', 8000);
      const back = () => { clearInterval(timer); window.removeEventListener('keydown', esc_, true); dlg.hidden = false; update(); };
      const esc_ = (e) => { if (e.key === 'Escape') { e.stopPropagation(); back(); } };
      window.addEventListener('keydown', esc_, true);
      const timer = setInterval(() => {
        const p = [...PICKED][0]; if (!p) return;
        if ([...el.options].some((o) => o.value === p.name)) { el.value = p.name; el.dispatchEvent(new Event('change', { bubbles: true })); }
        else toast('"' + p.name + '" cannot be used here: ' + f.help, 6000);
        back();
      }, 150);
    }; });
    // the patches of the other case, once it is chosen
    for (const f of fields.filter((x) => x.optionsFrom)) {
      const src = root.querySelector('[data-ff="' + CSS.escape(f.optionsFrom) + '"]');
      src.addEventListener('change', async () => {
        try {
          const r = await api('mesh/patches', { case: src.value.trim() });
          const list = root.querySelector('#ffl_' + CSS.escape(f.path)), el = root.querySelector('[data-ff="' + CSS.escape(f.path) + '"]');
          list.innerHTML = r.patches.map((p) => '<option value="' + esc(p.name) + '">').join('');
          if (!el.value) el.value = (r.patches.find((p) => /in/i.test(p.name)) || r.patches[0] || {}).name || '';
        } catch (e) { toast(e.message, 5000); }
      });
    }
    update();
  }

  function uploadMesh(file) {
    return new Promise((resolve, reject) => {
      const x = new XMLHttpRequest(), token = new URLSearchParams(location.search).get('token');
      x.open('POST', '/api/upload?kind=mesh&name=' + encodeURIComponent(file.name) + (token ? '&token=' + encodeURIComponent(token) : ''));
      x.setRequestHeader('Content-Type', 'application/octet-stream');
      x.onload = () => { try { const d = JSON.parse(x.responseText); if (d.error) reject(new Error(d.error)); else resolve(d); } catch (e) { reject(e); } };
      x.onerror = () => reject(new Error('the file could not be sent'));
      x.send(file);
    });
  }
  return { formHtml, formRead, formSet, formWire, browseFile };
}

export function init(ctx) {
  const { $, esc, fmt, api, post, toast, modal, ask, S, rel, openCase, setMode, PICKED } = ctx;
  const forms = createForms(ctx);
  const { formHtml, formRead, formWire } = forms;
  const M = { steps: null, state: null };

  const box = document.createElement('details');
  box.className = 'group'; box.id = 'meshSteps'; box.open = true;
  box.innerHTML = '<summary>Mesh steps</summary><div class="body" id="meshStepsBody"></div>';
  $('#tab-mesh').appendChild(box);

  function free(name) {
    // a name no case beside this one has
    const have = new Set((S.cases || []).map((c) => String(c.case).split('/').pop()));
    let n = name, i = 2; while (have.has(n)) n = name + '_' + i++;
    return n;
  }
  const caseName = () => String(S.case || '').split('/').pop();

  async function refresh() {
    const asked = S.case;
    if (!M.steps) { try { M.steps = (await api('mesh/steps')).steps; } catch (e) { return; } }
    M.state = null;
    if (asked) { try { M.state = await api('mesh/state', { case: asked }); } catch (e) { console.error(e); } }
    if (S.case === asked) draw();
    // a mesh one cell thick is looked at along its thickness, once when it is opened and its patches are there
    const slice = M.state && M.state.slice;
    if (slice && M.viewed !== asked) {
      M.viewed = asked;
      for (let i = 0; i < 40 && S.case === asked; i++) {
        if (S.patches.size) { if (S.mode === 'mesher') ctx.fitView(new ctx.THREE.Vector3(...slice.normal.map(Math.abs))); break; }
        await new Promise((r) => { setTimeout(r, 250); });
      }
    } else if (!slice) M.viewed = null;
  }

  function sliceText(s) {
    if (!s) return '';
    return s.kind === 'flat' ? 'This mesh is one cell thick and flat: forces and flows are for a depth of ' + fmt(s.thickness, 4) + ' m.'
      : 'This mesh is a wedge of ' + fmt(s.angle, 4) + ' degrees: forces and flows are for that slice, the whole circle has ' + fmt(s.circle, 5) + ' times as much.';
  }

  function draw() {
    const st = M.state || { steps: [] }, info = S.caseInfo, mesh = !!(info && info.hasMesh), busy = !!(info && info.running);
    const list = (creates) => {
      const groups = {};
      for (const s of M.steps.filter((x) => x.creates === creates && x.id !== 'flatten')) (groups[s.group] = groups[s.group] || []).push(s);
      return Object.entries(groups).map(([g, l]) => '<optgroup label="' + esc(g) + '">' + l.map((s) => '<option value="' + esc(s.id) + '" title="' + esc(s.help) + '">' + esc(s.title) + '…</option>').join('') + '</optgroup>').join('');
    };
    let h = '';
    if (st.slice) h += '<p class="small">' + esc(sliceText(st.slice)) + '</p>';
    if (st.steps.length) {
      h += '<ol class="small mslist">' + st.steps.map((s) => '<li><b>' + esc(s.title) + '</b>' + (s.said ? ': ' + esc(s.said) : '') + '</li>').join('') + '</ol>';
      if (st.remake === 'mesh') h += '<p class="small muted">Change a setting under Setup and press Re-run mesher: the case is meshed again and the steps above are taken again.</p>';
    }
    if (st.error && info && /^(ERROR|STOPPED)/.test(info.status || 'ERROR')) h += '<p class="small warnc">The last step stopped: ' + esc(st.error) + '</p>';
    const acts = [];
    if (st.from && st.fromExists) acts.push('<button class="btn" data-ms="from" title="' + esc(st.from) + '">' + (st.steps[0] && st.steps.some((s) => s.id === 'flatten') ? 'Back to the 3D mesh' : 'Open the case it came from') + '</button>');
    if (st.undo) acts.push('<button class="btn" data-ms="undo" title="Puts back the mesh from before this step">Undo: ' + esc(st.undo) + '</button>');
    if (acts.length) h += '<div class="row buttons">' + acts.join('') + '</div>';
    const off = !mesh || busy ? ' disabled title="' + (busy ? 'Wait until the run has finished' : 'Mesh the case first') + '"' : '';
    h += '<div class="row buttons"><button class="btn" data-ms="flatten"' + (off || ' title="A one-cell-thick mesh from this slab: planar or axisymmetric (wedge)"') + '>Extract 2D mesh…</button>'
      + '<select id="msMore" class="grow"' + off + '><option value="">Another step…</option>' + list(false) + '</select></div>';
    h += '<div class="row buttons"><select id="msNew" class="grow" title="A mesh that does not come from the mesher"><option value="">New mesh from a file or blocks…</option>' + list(true) + '</select></div>';
    h += '<div id="msPrograms"></div>';
    $('#meshStepsBody').innerHTML = h;
    $('#msMore').onchange = (ev) => { const id = ev.target.value; ev.target.value = ''; if (id) open(id); };
    $('#msNew').onchange = (ev) => { const id = ev.target.value; ev.target.value = ''; if (id) open(id); };
    if (M.drawn) M.drawn($('#msPrograms'));
  }

  $('#meshStepsBody').addEventListener('click', async (ev) => {
    const b = ev.target.closest('[data-ms]'); if (!b || b.disabled) return;
    try {
      if (b.dataset.ms === 'from') return openCase(M.state.from);
      if (b.dataset.ms === 'undo') {
        const r = await post('mesh/undo', { case: S.case });
        toast('Undone: ' + r.undone); return openCase(S.case);
      }
      await open(b.dataset.ms);
    } catch (e) { toast('Error: ' + e.message, 7000); }
  });

  async function open(id) {
    const picked = [...PICKED][0];
    let f;
    try { f = await api('mesh/form', { step: id, ...(S.case ? { case: S.case } : {}) }); } catch (e) { toast(e.message, 6000); return; }
    // a patch that is selected in the view is the one meant
    for (const x of f.fields) if (x.pick && picked && (x.options || []).some((o) => (Array.isArray(o) ? o[0] : o) === picked.name)) x.value = picked.name;
    const st = M.state || {};
    const suffix = { flatten: '2D' }[id] || id;
    const name = free(f.creates ? (id === 'blocks' ? 'blocks' : 'imported') : caseName() + '_' + suffix);
    const inPlaceOk = !f.creates && id !== 'flatten' && st.inPlace;
    const inPlace = inPlaceOk && (st.steps || []).length > 0;
    const where = f.creates ? '' : '<div class="ffform"><div class="row ffrow"><label>Result</label><select id="msWhere" class="grow"' + (inPlaceOk ? '' : ' disabled') + '>'
      + '<option value="new"' + (inPlace ? '' : ' selected') + '>In a new case beside this one</option>'
      + (inPlaceOk ? '<option value="here"' + (inPlace ? ' selected' : '') + '>In this case (the mesh from before is kept for Undo)</option>' : '') + '</select></div>';
    modal('<h3>' + esc(f.title) + '</h3><p class="small muted">' + esc(f.help) + '</p>' + formHtml(f.fields)
      + (where || '<div class="ffform">') + '<div class="row ffrow" id="msNameRow"><label>Name</label><input id="msName" class="grow" spellcheck="false" value="' + esc(name) + '"></div>'
      + (f.creates ? '<div class="row ffrow"><label>In folder</label><input id="msFolder" class="grow" spellcheck="false" value="' + esc(S.workFolder || (S.info && S.info.workRoot) || '') + '" title="The new case is made in this folder"><button class="btn" data-pick="msFolder">Browse…</button></div>' : '') + '</div>',
    [[id === 'import' ? 'Read it' : 'Make it', async () => {
      const values = formRead($('#modalBody'), f.fields);
      const here = $('#msWhere') && $('#msWhere').value === 'here';
      const r = await post('mesh/step', { case: S.case, step: id, values, inPlace: here, name: here ? undefined : $('#msName').value.trim(),
        folder: $('#msFolder') ? $('#msFolder').value.trim() : undefined, threads: +($('#runThreads') || {}).value || 8 });
      if (ctx.refreshCases) await ctx.refreshCases();
      setMode('mesher');
      await openCase(r.case);
      ctx.activateTab('mesh');
    }], ['Cancel', null]]);
    let named = false;
    $('#msName').addEventListener('input', () => { named = true; });
    formWire($('#modalBody').querySelector('.ffform'), f.fields, (v) => {
      if (id === 'flatten' && !named) $('#msName').value = free(caseName() + (v.kind === 'round' ? '_wedge' : '_2D'));
      if (id === 'import' && !named && v.file) $('#msName').value = free(v.file.split('/').pop().replace(/\.[^.]*$/, '').replace(/[^A-Za-z0-9_.+-]/g, '_') || 'imported');
    });
    const w = $('#msWhere'); if (w) { w.onchange = () => { $('#msNameRow').hidden = w.value === 'here'; }; w.onchange(); }
  }

  // OpenFOAM's own programs: their buttons stand under the steps
  import('./programs.js').then((p) => { const P = p.init(ctx, forms); M.drawn = P.draw; if ($('#msPrograms')) P.draw($('#msPrograms')); }).catch((e) => console.error(e));

  refresh();
  return { refresh, caseChanged: refresh, open, forms };
}
