// SPDX-License-Identifier: GPL-3.0-or-later
// "Run a program": any program of OpenFOAM on the open case, with a form made from its own help text, its dictionary,
// a copy of what it changes, and its log. The server side is tools/solver/programs.py. The buttons stand in the
// group "Mesh steps" of the Mesh tab.

export function init(ctx, forms) {
  const { $, esc, api, post, toast, modal, ask, S, openCase, refreshCases } = ctx;
  let list = null, last = null, timer = null;

  function draw(host) {
    host.innerHTML = '<div class="row buttons"><button class="btn" id="prRun" title="Any program that comes with OpenFOAM, with its own options and dictionary">Run a program…</button>'
      + '<button class="btn" id="prExample" title="A new case from an example that comes with OpenFOAM: needed for the stand-alone solvers (dsmcFoam, mdFoam, mhdFoam, …)">New case from an example…</button></div><div id="prState"></div>';
    $('#prRun').disabled = !S.case; $('#prRun').onclick = () => choose().catch(bad);
    $('#prExample').onclick = () => example().catch(bad);
    status();
  }
  const bad = (e) => toast('Error: ' + e.message, 7000);

  async function status() {
    const box = $('#prState'); if (!box) return;
    if (!S.case) { box.innerHTML = ''; return; }
    const mine = S.case;
    let s; try { s = await api('mesh/program_state', { case: mine }); } catch (e) { return; }
    if (S.case !== mine || !$('#prState')) return;
    const r = s.last;
    let h = '';
    if (s.running) h = '<p class="small"><b>' + esc(s.running.name) + '</b> is running (' + s.running.seconds + ' s) <button class="btn ghost" id="prStop">Stop</button> <button class="btn ghost" id="prLog">Log</button></p>';
    else if (r) {
      const c = r.counts || [0, 0, 0];
      const did = c.some((x) => x) ? 'files: ' + c[0] + ' changed, ' + c[2] + ' new, ' + c[1] + ' removed' : 'no files changed';
      h = '<p class="small"><b>' + esc(r.name) + '</b> ' + (r.stopped ? 'was stopped' : r.error ? '<span class="warntext">stopped with an error: ' + esc(r.error) + '</span>' : 'finished in ' + r.seconds + ' s') + ': ' + did + '. '
        + (r.mesh ? 'The mesh was checked: ' + esc(r.mesh.split(' ')[0]) + '. ' : '') + '<button class="btn ghost" id="prLog">Log and files</button></p>';
    }
    if (!s.running && s.undo) h += '<div class="row buttons"><button class="btn" id="prBack" title="' + esc('The files as they were before ' + s.undo.name + ' (' + s.undo.when + ')') + '">Restore what ' + esc(s.undo.name) + ' changed</button></div>';
    box.innerHTML = h;
    if ($('#prStop')) $('#prStop').onclick = () => post('mesh/program_stop', { case: mine }).catch(bad);
    if ($('#prLog')) $('#prLog').onclick = () => log(s);
    if ($('#prBack')) $('#prBack').onclick = async () => {
      const u = s.undo;
      if (!(await ask('Restore the files from before ' + u.name + ' (' + u.when + ')? ' + (u.counts[0] + u.counts[1]) + ' files come back, ' + u.counts[2] + ' new ones are removed.', 'Restore'))) return;
      try { const q = await post('mesh/program_back', { case: mine }); toast('Restored: ' + q.files + ' files, ' + q.taken + ' new ones removed'); await openCase(mine); } catch (e) { bad(e); }
    };
    clearTimeout(timer);
    if (s.running) { last = s.running.name; timer = setTimeout(status, 1000); }
    else if (last) {
      last = null;
      toast(r ? r.name + (r.error ? ' stopped with an error' : ' finished') : 'finished', 5000);
      if (r && r.counts.some((x) => x)) openCase(mine).catch(bad);
    }
  }

  function log(s) {
    const r = s.last, files = r ? [['changed', r.changed], ['new', r.new], ['removed', r.removed]].filter((q) => q[1].length) : [];
    modal('<b>' + esc(r ? r.command || r.name : s.running.name) + '</b>' + (r && r.error ? '<p class="small warntext">' + esc(r.error) + '</p>' : '')
      + files.map(([k, l]) => '<details class="small"><summary>' + l.length + (l.length === 400 ? ' or more' : '') + ' files ' + k + '</summary><pre class="prfiles">' + esc(l.join('\n')) + '</pre></details>').join('')
      + '<pre class="prlog" id="prLogText">' + esc(s.log) + '</pre>', [['Close', null]]);
    const p = $('#prLogText'); p.scrollTop = p.scrollHeight;
  }

  async function programs() {
    // the first time every program is asked for its help text: on a busy machine that takes a while
    if (!list) { toast('Asking OpenFOAM for its programs...', 4000); list = (await api('mesh/programs')).programs; }
    return list;
  }

  // the list with a search box; pick(name) gets the choice
  async function choose() {
    const all = await programs();
    const st = await api('mesh/program_state', { case: S.case });
    modal('<b>Run a program of OpenFOAM</b><p class="small muted">' + all.length + ' programs. The case is copied first, so that what a program changes can be put back.</p>'
      + '<input id="prFind" class="wide" placeholder="Search by name or by what it does" spellcheck="false"><div id="prList" class="browse prlist"></div>', [['Cancel', null]]);
    const show = () => {
      const words = $('#prFind').value.toLowerCase().split(/\s+/).filter(Boolean);
      const hit = all.filter((p) => words.every((w) => (p.name + ' ' + p.about + ' ' + p.group).toLowerCase().includes(w)));
      let g = '', h = st.allrun && !words.length ? '<div data-p="Allrun"><b>Allrun</b><span class="muted small">The script of this example: runs all it needs</span></div>' : '';
      for (const p of hit) { if (p.group !== g) { g = p.group; h += '<h4>' + esc(g) + '</h4>'; } h += '<div data-p="' + esc(p.name) + '"><b>' + esc(p.name) + '</b><span class="muted small">' + esc(p.about) + '</span></div>'; }
      $('#prList').innerHTML = h || '<p class="small muted">Nothing found.</p>';
      $('#prList').querySelectorAll('[data-p]').forEach((el) => { el.onclick = () => form(el.dataset.p).catch(bad); });
    };
    $('#prFind').oninput = show; show(); $('#prFind').focus();
  }

  async function form(name) {
    const d = await api('mesh/program', { name, case: S.case });
    const gb = d.size > 1e9 ? (d.size / 1e9).toFixed(1) + ' GB' : Math.max(1, Math.round(d.size / 1e6)) + ' MB';
    // the usual few first, the rest folded away
    const args = d.fields.filter((f) => f.path.startsWith('arg') || f.path === 'parallel'), opts = d.fields.filter((f) => !args.includes(f));
    let h = '<b>' + esc(name) + '</b><p class="small prabout">' + esc(d.about) + '</p>';
    if (d.step) h += '<p class="small muted">There is a mesh step for this too ("Another step…"): it has a form of its own and works on a copy of the mesh.</p>';
    h += '<div id="prForm">' + forms.formHtml(args.concat(opts)) + '</div>';
    if (d.dict) {
      h += '<div class="row"><label title="What the program is to do stands in this file">Its dictionary</label><select id="prTemplate" class="grow">' + (d.dict.there ? '<option value="">' + esc(d.dict.path) + ' of this case</option>' : '<option value="">start from…</option>')
        + d.dict.templates.map((t) => '<option value="' + esc(t.path) + '">' + esc(t.label) + '</option>').join('') + '</select><button class="btn" id="prTest" title="Does OpenFOAM read it?">Test</button></div>'
        + '<textarea id="prDict" class="wide ffcode" rows="14" spellcheck="false" placeholder="' + esc(d.dict.path) + ': choose a template or an example above, then change it">' + esc(d.dict.text) + '</textarea><p class="small muted" id="prSaid">'
        + (d.dict.there ? '' : 'The program reads ' + esc(d.dict.path) + ', most of them always, some only with an option. Left empty, none is written. ') + (d.dict.others.length ? 'It can also read ' + esc(d.dict.others.join(', ')) + '.' : '') + '</p>';
    }
    if (d.reads) h += '<p class="small muted">It only reads the case.</p>';
    else h += '<div class="row"><label class="check"><input type="checkbox" id="prKeep" checked> keep a copy first (the case has ' + gb + '; only what the program changes stays in the copy)</label></div>';
    h += '<details class="small"><summary>' + (name === 'Allrun' ? 'The script' : 'Its help text') + '</summary><pre class="prlog">' + esc(d.help) + '</pre></details>';
    modal(h, [['Run', async () => {
      const text = d.dict ? $('#prDict').value : '';
      const values = forms.formRead($('#prForm'), d.fields);
      if (d.dict && !text.trim() && !values.opt_dict) throw new Error('its dictionary is empty: choose a template or an example, and change it');
      const other = d.dict && text.trim() && !values.opt_dict;
      await post('mesh/program_run', { case: S.case, name, values, keep: d.reads ? false : $('#prKeep').checked, ...(other ? { dictPath: d.dict.path, dictText: text } : {}) });
      last = name; toast(name + ' started'); setTimeout(status, 400);
    }], ['Back', null], ['Cancel', null]]);
    $('#modalButtons').children[1].onclick = () => choose().catch(bad);
    forms.formWire($('#prForm'), d.fields);
    if (d.dict) {
      $('#prTemplate').onchange = async () => {
        const p = $('#prTemplate').value;
        try { $('#prDict').value = p ? (await api('mesh/program_template', { path: p })).text : d.dict.text; $('#prSaid').textContent = ''; } catch (e) { bad(e); }
      };
      $('#prTest').onclick = async (ev) => {
        ev.preventDefault();
        try { const q = await post('mesh/program_test', { case: S.case, dictPath: d.dict.path, dictText: $('#prDict').value }); $('#prSaid').textContent = q.problem ? 'OpenFOAM cannot read it: ' + q.problem : 'OpenFOAM reads it.'; $('#prSaid').className = 'small ' + (q.problem ? 'warntext' : 'muted'); } catch (e) { bad(e); }
      };
    }
  }

  // a new case from an example, chosen by the program it uses
  async function example() {
    const all = await programs();
    modal('<b>New case from an example of OpenFOAM</b><p class="small muted">Choose the program, then an example that uses it. The example is copied; run its program (or its script Allrun) with "Run a program…".</p>'
      + '<div class="row"><label for="exProg">Program</label><input id="exProg" class="grow" list="exProgs" value="dsmcFoam" spellcheck="false"><datalist id="exProgs">' + all.map((p) => '<option value="' + esc(p.name) + '">' + esc(p.about) + '</option>').join('') + '</datalist></div>'
      + '<p class="small muted" id="exAbout"></p><div class="row"><label for="exCase">Example</label><select id="exCase" class="grow"></select></div>'
      + '<div class="row"><label for="exName">Name of the new case</label><input id="exName" class="grow" spellcheck="false"></div>',
    [['Make', async () => {
      if (!$('#exCase').value) throw new Error('no example uses this program');
      const r = await post('mesh/program_example', { example: $('#exCase').value, name: $('#exName').value });
      await refreshCases(); await openCase(r.case);
      toast('Made ' + r.case + (r.allrun ? '. Its script Allrun runs all that it needs.' : ''), 7000);
    }], ['Cancel', null]]);
    let typed = false;
    const fill = () => { if (!typed) $('#exName').value = $('#exCase').value.split('/').pop() || ''; };
    const load = async () => {
      const p = all.find((q) => q.name === $('#exProg').value.trim()); if (!p) return;
      $('#exAbout').textContent = p.about;
      const d = await api('mesh/program', { name: p.name });
      $('#exCase').innerHTML = d.examples.map((e) => '<option>' + esc(e) + '</option>').join('') || '<option value="">no example uses it</option>'; fill();
    };
    $('#exProg').onchange = () => load().catch(bad); $('#exCase').onchange = fill; $('#exName').oninput = () => { typed = true; };
    await load();
  }

  return { draw, status };
}
