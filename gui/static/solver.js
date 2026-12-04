// SPDX-License-Identifier: GPL-3.0-or-later
// Solver tab: physics, boundaries, numerics and run control of the open case, and the run monitor.
// The form is described by the server (tools/solver/setup.py); this module draws it, sends each
// change back, shows the boundary patches coloured by type, and plots the run as it goes.
import { lineChart, formatNumber } from './chart.js';

export function init(ctx) {
  const { THREE, $, $$, esc, api, post, toast, modal, S, groups, renderer, camera, raycaster, mouse } = ctx;
  const panel = $('#solvePanel');
  const monitor = $('#solveMonitor');
  const bar = $('#solveBar');
  groups.solve = new THREE.Group(); groups.solve.visible = false; ctx.scene.add(groups.solve);

  const SV = {
    state: null,            // what the server says about the case
    patches: new Map(),     // name -> { mesh, edges }
    selected: new Set(),
    open: new Set(['physics', 'boundaries', 'run']),
    openPatches: new Set(),
    loadedCase: null, loadedNames: '',
    view: 'boundaries',     // boundaries | monitor
    timer: null, last: null,
  };
  // residual lines keep their colour: one slot per quantity
  const SLOT = { U: 0, p: 1, p_rgh: 1, k: 2, nuTilda: 2, omega: 3, epsilon: 3, h: 4, e: 4, T: 4 };
  const slotOf = (name, i) => (SLOT[name] !== undefined ? SLOT[name] : 5 + (i % 3));

  // ------------------------------------------------------------------ form --
  // ---- conjugate heat transfer: a solid wall behind walls of this case, face to face with the fluid
  function solidDialog() {
    const here = S.case, base = here.split('/').pop();
    const walls = (SV.state.boundaries || []).filter((b) => b.role === 'wall' && b.meshType === 'wall');
    let h = '<h3>Solid wall for heat transfer</h3>'
      + '<p class="small muted">Heat conduction in a solid behind walls of this case (conjugate heat transfer). The solid is built on the '
      + 'fluid\'s own wall faces: each face is extruded outwards by the thickness, so the two meshes meet <b>face to face</b> (a conformal '
      + 'interface, nothing interpolated). Boundary layers belong on the fluid side only, where the mesher put them; the solid\'s cells are '
      + 'all of the same thickness, because conduction has no boundary layer to resolve. A new case is made; this one stays as it is.</p>';
    h += '<div class="row"><label>Walls</label><div id="csWalls" class="small">'
      + (walls.length ? walls.map((b) => '<label style="display:block"><input type="checkbox" value="' + esc(b.patch) + '"> ' + esc(b.patch)
        + ' <span class="muted">(' + Number(b.faces).toLocaleString() + ' faces)</span></label>').join('') : '<span class="warnc">this case has no wall patch</span>')
      + '</div></div>';
    h += '<div class="row"><label>Thickness</label><input id="csThick" type="number" step="any" min="0" value="0.01" style="width:100px"> <span class="muted small">m</span></div>';
    h += '<div class="row"><label>Cells across</label><input id="csLayers" type="number" step="1" min="1" max="1000" value="10" style="width:70px"> <span class="muted small">of equal thickness</span></div>';
    h += '<div class="row"><label>Material</label><select id="csMaterial">' + (SV.state.solidMaterials || [['steel', 'Stainless steel (304)']]).map((m) => '<option value="' + esc(m[0]) + '">' + esc(m[1]) + '</option>').join('') + '</select></div>';
    h += '<div class="row"><label>New case</label><input id="csName" value="' + esc(base) + '_cht" spellcheck="false" style="width:220px"></div>';
    h += '<p class="small muted">For a solid that is a wall of given thickness: a plate, a pipe or duct wall, a slab under a channel. The flow type becomes '
      + '"with energy" (a liquid keeps its constant density); material, starting temperature and the outer surfaces of the solid are set in the new case.</p>';
    modal(h, [['Add the solid', async () => {
      const patches = $$('#csWalls input:checked').map((x) => x.value);
      if (!patches.length) throw new Error('tick the walls the solid lies behind');
      const thickness = +$('#csThick').value, layers = Math.round(+$('#csLayers').value);
      if (!(thickness > 0)) throw new Error('give the thickness of the solid in metres');
      if (!(layers >= 1)) throw new Error('give the number of cells across the solid');
      const r = await post('solve/add_solid', { case: here, patches, thickness, layers, material: $('#csMaterial').value, name: $('#csName').value.trim() });
      SV.lastSolid = r;
      toast('Solid added: ' + Number(r.cells).toLocaleString() + ' cells, ' + (r.conformal ? 'face to face with ' + Number(r.fluidFaces).toLocaleString() + ' wall faces' : 'interface faces do not match'), 6000);
      await ctx.openCase(r.case);
      ctx.setMode('solve');
    }], ['Cancel']]);
  }

  // ---- a sliding-mesh case from two meshed cases: this one stands still, another turns
  function slidingDialog() {
    const here = S.case, base = here.split('/').pop();
    const others = (S.cases || []).filter((c) => c.case !== here && /^PASS/.test(c.status || ''));
    const names = (SV.state.boundaries || []).map((b) => b.patch);
    const guess = names.find((n) => /interface/i.test(n)) || '';
    const numbers = (text, what) => {
      const v = String(text).split(' ').join(',').split(',').filter((x) => x.trim() !== '').map(Number);
      if (v.length !== 3 || v.some((x) => !Number.isFinite(x))) throw new Error(what + ': give three numbers');
      return v;
    };
    let h = '<h3>Sliding mesh from two cases</h3>'
      + '<p class="small muted">The case that is open (' + esc(base) + ') is the part that stands still. The turning region is another meshed case. '
      + 'Both must have the same body of revolution about the axis (a cylinder, say) as a patch: here around a hole, there as the outside. '
      + 'Mesh both with the snapped mesher. A new case is made; the two cases stay as they are.</p>';
    h += '<div class="row"><label>Turning region</label><select id="slRotor" class="wide">'
      + others.map((c) => '<option value="' + esc(c.case) + '">' + esc(c.case.split('/').slice(-2).join('/')) + (c.cells ? ' (' + Number(c.cells).toLocaleString() + ' cells)' : '') + '</option>').join('')
      + '</select></div>';
    h += '<div class="row"><label>Interface here</label><select id="slStatorPatch">' + names.map((n) => '<option' + (n === guess ? ' selected' : '') + '>' + esc(n) + '</option>').join('') + '</select></div>';
    h += '<div class="row"><label>Interface there</label><input id="slRotorPatch" placeholder="the patch named ...interface..." spellcheck="false" style="width:220px" title="Empty: the one patch of the turning region whose name contains interface"></div>';
    h += '<div class="row"><label>Axis direction</label><input id="slAxis" value="1 0 0" spellcheck="false" style="width:110px"><label style="margin-left:10px">through</label><input id="slOrigin" value="0 0 0" spellcheck="false" style="width:110px"></div>';
    h += '<div class="row"><label>Speed</label><input id="slRpm" type="number" step="any" value="60" style="width:90px"> <span class="muted small">rpm (positive: counter-clockwise seen from the tip of the axis)</span></div>';
    h += '<div class="row"><label>New case</label><input id="slName" value="' + esc(base) + '_sliding" spellcheck="false" style="width:220px"></div>';
    if (!others.length) h += '<p class="small warnc">No other meshed case found in the case folders: mesh the turning region first.</p>';
    modal(h, [['Join', async () => {
      const rotor = $('#slRotor').value;
      if (!rotor) throw new Error('choose the case of the turning region');
      const body = { case: here, rotor, name: $('#slName').value.trim(), statorPatch: $('#slStatorPatch').value, rotorPatch: $('#slRotorPatch').value.trim(),
        axis: numbers($('#slAxis').value, 'axis'), origin: numbers($('#slOrigin').value, 'axis point'), rpm: +$('#slRpm').value || 0 };
      const r = await post('solve/assemble', body);
      SV.lastSliding = r;
      toast('Joined: ' + Number(r.cells).toLocaleString() + ' cells, interface ' + r.rotorPatch + ' / ' + r.statorPatch, 6000);
      await ctx.openCase(r.case);
      ctx.setMode('solve');
    }], ['Cancel']]);
  }

  function fieldHtml(f) {
    const help = f.help ? ' title="' + esc(f.help) + '"' : '';
    const unit = f.unit ? '<span class="unit muted small">' + esc(f.unit) + '</span>' : '';
    const label = '<label' + help + (f.help ? ' class="hashelp"' : '') + '>' + esc(f.label) + '</label>';
    const path = f.path ? ' data-path="' + esc(f.path) + '"' : '';
    if (f.type === 'add') {
      // a list that grows: choose what to add
      return '<div class="row sfield"><select class="grow" data-add="monitor"' + help + '><option value="">' + esc(f.label) + '…</option>'
        + f.options.map((o) => '<option value="' + esc(o[0]) + '">' + esc(o[1]) + '</option>').join('') + '</select></div>';
    }
    if (f.type === 'text') {
      return '<div class="row sfield">' + label + '<input class="grow" type="text" spellcheck="false"' + path + ' value="' + esc(f.value) + '"' + help + '></div>';
    }
    if (f.type === 'info' && f.heading) {
      return '<div class="row sfield mon-item-head"><b class="grow">' + esc(f.label) + '</b>'
        + (f.action ? '<button class="btn ghost" data-action="' + esc(f.action) + '">' + esc(f.actionLabel || f.action) + '</button>' : '') + '</div>';
    }
    if (f.type === 'info') {
      return '<div class="row sfield">' + label + '<span class="small muted grow">' + esc(f.value) + '</span>'
        + (f.action ? '<button class="btn ghost" data-action="' + esc(f.action) + '">' + esc(f.actionLabel || f.action) + '</button>' : '') + '</div>';
    }
    if (f.type === 'choice') {
      return '<div class="row sfield">' + label + '<select class="grow"' + path + help + '>'
        + f.options.map((o) => '<option value="' + esc(o[0]) + '"' + (o[0] === f.value ? ' selected' : '') + '>' + esc(o[1]) + '</option>').join('') + '</select></div>';
    }
    if (f.type === 'bool') {
      return '<div class="row sfield"><label class="check"' + help + '><input type="checkbox"' + path + (f.value ? ' checked' : '') + '> ' + esc(f.label) + '</label></div>';
    }
    if (f.type === 'vector') {
      const v = f.value || [0, 0, 0];
      return '<div class="row sfield">' + label + '<span class="vec grow">'
        + [0, 1, 2].map((i) => '<input type="text" inputmode="decimal" spellcheck="false"' + path + ' data-i="' + i + '" value="' + esc(v[i]) + '"' + help + '>').join('') + '</span>' + unit + '</div>';
    }
    if (f.type === 'patches') {
      const on = new Set(f.value || []);
      if (!f.options.length) return '<div class="row sfield">' + label + '<span class="small muted">no wall patches</span></div>';
      return '<div class="sfield"><div class="subhead"' + help + '>' + esc(f.label) + '</div><div class="checks">'
        + f.options.map((o) => '<label class="check"><input type="checkbox"' + path + ' data-member="' + esc(o) + '"' + (on.has(o) ? ' checked' : '') + '> ' + esc(o) + '</label>').join('') + '</div></div>';
    }
    return '<div class="row sfield">' + label + '<input class="grow" type="text" inputmode="decimal" spellcheck="false"' + path + ' value="' + esc(f.value) + '"' + help + '>' + unit + '</div>';
  }

  function savedOutputLabel(st) {
    if (!st || st.state !== 'NONE') return '';
    if (Number(st.latest) > 0) return 'saved results';
    return st.hasLog ? 'solver log available' : '';
  }

  function statusChip(st) {
    if (!st) return '';
    const cls = st.running ? 'run' : (st.state === 'FAILED' ? 'fail' : (st.state === 'FINISHED' || st.state === 'CONVERGED' ? 'ok' : 'muted'));
    const words = { NONE: 'not run yet', RUNNING: 'running', FINISHED: 'finished', CONVERGED: 'converged', FAILED: 'failed', STOPPED: 'stopped' };
    const saved = savedOutputLabel(st);
    return '<span class="chip ' + cls + '" title="' + esc(saved || st.text || '') + '">' + esc(saved || words[st.state] || st.state.toLowerCase()) + '</span>';
  }

  function render() {
    const st = SV.state;
    if (!S.case) { panel.innerHTML = '<p class="muted small">Open a case with a mesh (Mesher tab) to set up its simulation.</p>'; return; }
    if (!st) { panel.innerHTML = '<p class="muted small">Loading…</p>'; return; }
    if (!st.hasMesh) { panel.innerHTML = '<p class="muted small">This case has no mesh yet. Run the mesher first; the solver setup works on its patches.</p>'; return; }
    const keepScroll = $('#sidebar').scrollTop;
    const active = document.activeElement && panel.contains(document.activeElement) ? document.activeElement : null;
    const focusKey = active && active.dataset.path ? [active.dataset.path, active.dataset.i || '', active.dataset.member || ''] : null;

    const sum = st.summary;
    const done = st.status && !st.status.running && (Number(st.status.latest) > 0 || ['FINISHED', 'CONVERGED', 'STOPPED'].includes(st.status.state));
    let html = '<div class="row"><b>Simulation setup</b><span class="grow"></span>' + statusChip(st.status) + '</div>';
    if (done) html += '<div class="row buttons"><button class="btn primary" id="solveToResults" title="The run has saved results: look at them (surfaces, plane cuts, iso-surfaces, streamlines)">Look at the results &#8594;</button></div>';
    html += '<p class="small muted">Solver <b>' + esc(sum.solver) + '</b>' + (sum.cells ? ' · ' + Number(sum.cells).toLocaleString() + ' cells' : '')
      + ' · fields ' + esc(sum.fields.join(', ')) + '. Values are in SI units; pressure in ' + esc(sum.pressureUnit) + '.</p>';
    if (st.problems.length) {
      html += '<div class="sproblems">' + st.problems.map((p) => '<div class="small ' + (p.level === 'error' ? 'bad' : 'warnc') + '">' + (p.level === 'error' ? '&#9679; ' : '&#9650; ') + esc(p.message) + '</div>').join('') + '</div>';
    }
    const section = (id, title, body, note) => '<details class="group" data-sec="' + id + '"' + (SV.open.has(id) ? ' open' : '') + '><summary>' + esc(title)
      + (note ? ' <span class="muted small">· ' + esc(note) + '</span>' : '') + '</summary><div class="body">' + body + '</div></details>';
    const byId = {};
    for (const s of st.sections) byId[s.id] = s;
    const fields = (id) => byId[id].fields.map(fieldHtml).join('');
    const pick = (id, path) => { const f = byId[id].fields.find((x) => x.path === path); if (!f) return ''; if (f.type === 'choice') { const o = f.options.find((x) => x[0] === f.value); return o ? o[1].split(' (')[0] : ''; } return String(f.value); };

    html += section('physics', 'Physics', fields('physics'), pick('physics', 'physics.flow') + ', ' + pick('physics', 'physics.time').toLowerCase());
    html += section('fluid', 'Fluid', fields('fluid')
      + (st.solids && st.solids.length ? '' : '<div class="row buttons"><button class="btn ghost" id="solveAddSolid" title="Conjugate heat transfer: heat conduction in a solid wall behind walls of this case. The solid is built on the fluid\'s own wall faces, so the two meshes meet face to face.">Solid wall for heat transfer&hellip;</button></div>'),
      pick('fluid', 'physics.fluid'));
    // solid regions (conjugate heat transfer), and the way to add one
    for (const sec of st.sections.filter((x) => x.id.startsWith('solid_'))) {
      const mat = sec.fields.find((f) => f.path && f.path.endsWith('.material'));
      const matName = mat ? (mat.options.find((o) => o[0] === mat.value) || [0, ''])[1] : '';
      html += section(sec.id, sec.title, sec.fields.map(fieldHtml).join(''), matName);
    }
    html += section('rotation', 'Rotation', fields('rotation')
      + '<div class="row buttons"><button class="btn ghost" id="solveSliding" title="A region that really turns (blades passing a strut, a mixer): join this case, as the part that stands still, with the meshed case of the turning region">Sliding mesh from two cases&hellip;</button></div>',
      byId.rotation.fields[0].value ? (byId.rotation.fields.some((f) => f.path === 'physics.rotationMethod' && f.value === 'slidingMesh') ? 'sliding mesh' : 'rotating frame') : 'none');

    // boundaries
    const unset = st.boundaries.filter((b) => b.role === 'unassigned').length;
    let bh = '<p class="small muted">Click a patch in the view to select it (Ctrl adds). Right-click to give the selected patches a type.</p>';
    if (SV.selected.size > 1) {
      bh += '<div class="row"><label>' + SV.selected.size + ' selected</label><select id="solveRoleMany" class="grow"><option value="">set type…</option>'
        + st.roles.map((r) => '<option value="' + esc(r[0]) + '">' + esc(r[1]) + '</option>').join('') + '</select></div>';
    }
    for (const b of st.boundaries) {
      const sel = SV.selected.has(b.patch);
      const opened = SV.openPatches.has(b.patch);
      bh += '<details class="bpatch' + (sel ? ' sel' : '') + '" data-patch="' + esc(b.patch) + '"' + (opened ? ' open' : '') + '><summary>'
        + '<i class="swatch" style="background:' + esc(b.colour) + '"></i><span class="name">' + esc(b.patch) + '</span>'
        + '<span class="muted small">' + esc(b.roleLabel) + '</span></summary><div class="body">';
      if (b.fixed) {
        bh += '<p class="small muted">A ' + esc(b.meshType) + ' patch: the mesh decides its condition.</p>';
      } else {
        bh += '<div class="row sfield"><label>Type</label><select class="grow" data-path="boundaries.' + esc(b.patch) + '.role">'
          + (b.role === 'unassigned' ? '<option value="unassigned" selected>choose…</option>' : '')
          + st.roles.map((r) => '<option value="' + esc(r[0]) + '"' + (r[0] === b.role ? ' selected' : '') + '>' + esc(r[1]) + '</option>').join('') + '</select></div>';
        bh += b.fields.map(fieldHtml).join('');
      }
      bh += '<p class="small muted">' + Number(b.faces).toLocaleString() + ' faces · mesh patch type ' + esc(b.meshType) + '</p></div></details>';
    }
    html += section('boundaries', 'Boundaries', bh, unset ? unset + ' not set' : st.boundaries.length + ' patches');

    html += section('initial', 'Starting values', fields('initial'));
    html += section('numerics', 'Numerics', fields('numerics'), pick('numerics', 'numerics.accuracy'));
    html += section('run', 'Run control', fields('run'));
    html += section('monitors', 'Monitors', fields('monitors'));
    // views set up in the Results tab to be recorded during the run (small surface files at a fixed interval)
    if (byId.scenes) html += section('scenes', 'Recorded views', fields('scenes'), byId.scenes.fields.filter((f) => f.type === 'info' && f.action).length + ' view(s)');
    html += section('files', 'Case files', '<p class="small muted">The files the setup writes. Open one to read it, or to keep your own edited version (the setup then leaves that file alone).</p><div id="solveFiles" class="list"><p class="small muted">Open this section to list the files.</p></div>');

    const running = st.status && st.status.running;
    html += '<div class="sticky-actions"><div class="row buttons">'
      + '<button class="btn" id="solveWrite"' + (st.ready && !running ? '' : ' disabled') + ' title="Write the OpenFOAM files of this setup into the case">Write files</button>'
      + (running
        ? '<button class="btn primary" id="solveStop" title="Save the current state and stop">Stop and save</button><button class="btn ghost" id="solveAbort" title="Stop at once without saving">Abort</button>'
        : '<button class="btn primary" id="solveRun"' + (st.ready ? '' : ' disabled') + ' title="' + (st.ready ? 'Write the files and start the solver' : 'Fix the problems listed above first') + '">Run solver</button>')
      + '<button class="btn ghost" id="solveShowMonitor" title="Residuals, forces and mass flow of the run">Monitor</button>'
      + '</div></div>';
    panel.innerHTML = html;

    // wiring
    if ($('#solveToResults')) $('#solveToResults').onclick = () => ctx.setMode('results');
    if ($('#solveSliding')) $('#solveSliding').onclick = slidingDialog;
    $$('button[data-action="remesh"]', panel).forEach((b) => { b.onclick = async () => {
      // the meshes for the later places of a body moved by its walls: the mesher runs once per time
      b.disabled = true; b.textContent = 'Meshing…';
      try {
        const r = await post('solve/remesh', { case: S.case, action: 'meshes' });
        const made = (r.made || []).filter((q) => q.status !== 'kept');
        toast(made.length + ' mesh' + (made.length === 1 ? '' : 'es') + ' made for the body\'s later places'
          + (made.length ? ' (' + made.map((q) => q.name + ' s: ' + Number(q.cells || 0).toLocaleString() + ' cells').join(', ') + ')' : ''), 8000);
      } catch (e) { toast('Error: ' + e.message, 9000); }
      refresh();
    }; });
    if ($('#solveAddSolid')) $('#solveAddSolid').onclick = solidDialog;
    // the list of monitors: add one of a kind, remove one
    $$('select[data-add="monitor"]', panel).forEach((sel) => { sel.onchange = () => { if (sel.value) send('solve/monitor', { action: 'add', kind: sel.value }); }; });
    $$('button[data-action^="monitor-remove:"]', panel).forEach((b) => { b.onclick = () => send('solve/monitor', { action: 'remove', id: b.dataset.action.slice('monitor-remove:'.length) }); });
    $$('button[data-action^="scene-remove:"]', panel).forEach((b) => { b.onclick = async () => {
      const name = b.dataset.action.slice('scene-remove:'.length);
      try { await post('results/scene_remove', { case: S.case, name }); toast('Recorded view ' + name + ' taken out of the setup'); } catch (e) { toast('Error: ' + e.message, 8000); }
      refresh();
    }; });
    $$('details[data-sec]', panel).forEach((d) => d.ontoggle = () => {
      if (d.open) SV.open.add(d.dataset.sec); else SV.open.delete(d.dataset.sec);
      if (d.dataset.sec === 'files' && d.open) loadFiles();
    });
    $$('details.bpatch', panel).forEach((d) => {
      // a click on the row selects the patch and opens or closes its inputs (the panel is redrawn)
      d.querySelector('summary').addEventListener('click', (ev) => {
        ev.preventDefault();
        const n = d.dataset.patch;
        if (SV.openPatches.has(n)) SV.openPatches.delete(n); else SV.openPatches.add(n);
        select(n, ev.ctrlKey || ev.shiftKey || ev.metaKey, true);
      });
    });
    const many = $('#solveRoleMany');
    if (many) many.onchange = () => { if (many.value) send('solve/setmany', { patches: [...SV.selected], key: 'role', value: many.value }); };
    if ($('#solveWrite')) $('#solveWrite').onclick = writeFiles;
    if ($('#solveRun')) $('#solveRun').onclick = startRun;
    if ($('#solveStop')) $('#solveStop').onclick = () => send('solve/stop', { how: 'save' }, 'The solver saves and stops at the end of this step');
    if ($('#solveAbort')) $('#solveAbort').onclick = () => { if (confirm('Stop the solver now without saving the current state?')) send('solve/stop', { how: 'abort' }, 'Solver stopped'); };
    $('#solveShowMonitor').onclick = () => setView(SV.view === 'monitor' ? 'boundaries' : 'monitor');
    if (SV.open.has('files')) loadFiles();
    $('#sidebar').scrollTop = keepScroll;
    if (focusKey) {
      const again = $$('[data-path]', panel).find((x) => x.dataset.path === focusKey[0] && (x.dataset.i || '') === focusKey[1] && (x.dataset.member || '') === focusKey[2]);
      if (again) again.focus();
    }
    recolour();
  }

  // one delegated handler: any changed input with a data-path goes to the server
  panel.addEventListener('change', (ev) => {
    const t = ev.target;
    if (!t.dataset || !t.dataset.path) return;
    const path = t.dataset.path;
    let value;
    if (t.dataset.member !== undefined) {
      value = $$('input[data-member]', panel).filter((x) => x.dataset.path === path && x.checked).map((x) => x.dataset.member);
    } else if (t.dataset.i !== undefined) {
      value = $$('input[data-i]', panel).filter((x) => x.dataset.path === path).sort((a, b) => a.dataset.i - b.dataset.i).map((x) => x.value);
    } else if (t.type === 'checkbox') {
      value = t.checked;
    } else {
      value = t.value;
    }
    send('solve/set', { path, value });
  });

  async function send(route, body, done) {
    try {
      SV.state = await post(route, Object.assign({ case: S.case }, body));
      if (done) toast(done);
    } catch (e) {
      toast('Error: ' + e.message, 6000);
    }
    render();
    poll(true);
  }

  async function refresh() {
    if (!S.case) { SV.state = null; render(); return; }
    try { SV.state = await api('solve/state', { case: S.case }); } catch (e) { SV.state = null; panel.innerHTML = '<p class="bad small">' + esc(e.message) + '</p>'; return; }
    render();
    if (SV.state && SV.state.hasMesh) await loadMesh();
    poll(true);
  }

  // ------------------------------------------------------------- 3D patches --
  async function loadMesh() {
    const names = SV.state.boundaries.map((b) => b.patch).join('|');
    if (SV.loadedCase === S.case && SV.loadedNames === names && SV.patches.size) { recolour(); return; }
    ctx.busy(true, 'Reading the mesh surface…');
    try {
      const d = await api('patches', { case: S.case });
      groups.solve.clear(); SV.patches.clear();
      for (const p of d.patches) {
        const s = ctx.buildSurface(p, new THREE.Color(0x8b97a8));
        s.mesh.userData = { kind: 'solve', name: p.name };
        s.edges.visible = S.edgesOn;
        groups.solve.add(s.mesh); groups.solve.add(s.edges);
        SV.patches.set(p.name, s);
      }
      SV.loadedCase = S.case; SV.loadedNames = names;
      for (const n of [...SV.selected]) if (!SV.patches.has(n)) SV.selected.delete(n);
      recolour();
      if (S.mode === 'solve') ctx.fitView();
    } catch (e) { toast('Mesh surface: ' + e.message, 6000); } finally { ctx.busy(false); }
  }

  function recolour() {
    if (!SV.state || !SV.state.boundaries) return;
    const edge = new THREE.Color(ctx.themeColours().edge);
    for (const b of SV.state.boundaries) {
      const s = SV.patches.get(b.patch);
      if (!s) continue;
      const on = SV.selected.has(b.patch);
      const open = b.role !== 'wall' && b.role !== 'unassigned';      // inlets, outlets, far field: see-through
      s.mesh.material.color = new THREE.Color(b.colour);
      s.mesh.material.emissive = new THREE.Color(on ? 0x35557a : 0x000000);
      s.mesh.material.opacity = on ? 0.85 : (open ? 0.35 : 1);
      s.mesh.material.depthWrite = !open || on;
      s.mesh.userData.solid = !open;
      s.edges.material.color = on ? new THREE.Color(0xffd166) : edge;
      s.edges.material.opacity = on ? 1 : (open ? 0.5 : Math.min(0.6, s.edges.material.opacity));
    }
  }

  function select(name, add, fromList) {
    if (!add) SV.selected.clear();
    if (name) { if (add && SV.selected.has(name)) SV.selected.delete(name); else SV.selected.add(name); }
    if (name && !fromList) { SV.openPatches.add(name); SV.open.add('boundaries'); }
    render();
    if (name && !fromList) {
      const d = $$('details.bpatch', panel).find((x) => x.dataset.patch === name);
      if (d) d.scrollIntoView({ block: 'nearest' });
    }
  }

  function hit(ev) {
    const r = renderer.domElement.getBoundingClientRect();
    mouse.set(((ev.clientX - r.left) / r.width) * 2 - 1, -((ev.clientY - r.top) / r.height) * 2 + 1);
    raycaster.setFromCamera(mouse, camera);
    const meshes = [...SV.patches.values()].filter((s) => s.mesh.visible).map((s) => s.mesh);
    const hits = raycaster.intersectObjects(meshes, false);
    return hits.find((h) => h.object.userData.solid) || hits[0] || null;
  }
  let down = null;
  renderer.domElement.addEventListener('pointerdown', (ev) => { down = ev.button === 0 ? [ev.clientX, ev.clientY] : null; });
  renderer.domElement.addEventListener('pointerup', (ev) => {
    if (S.mode !== 'solve' || SV.view !== 'boundaries' || !down || ev.button !== 0) return;
    const moved = Math.abs(ev.clientX - down[0]) + Math.abs(ev.clientY - down[1]); down = null;
    if (moved > 4) return;
    const h = hit(ev);
    const add = ev.ctrlKey || ev.shiftKey || ev.metaKey;
    if (!h) { if (!add && SV.selected.size) select(null, false); return; }
    select(h.object.userData.name, add);
  });

  function contextMenu(ev) {
    if (!SV.state || !SV.state.boundaries) return;
    const h = hit(ev);
    const menu = $('#ctxmenu'); const items = [];
    if (h) {
      const name = h.object.userData.name;
      if (!SV.selected.has(name)) select(name, ev.ctrlKey || ev.shiftKey || ev.metaKey);
      const names = [...SV.selected];
      const b = SV.state.boundaries.find((x) => x.patch === name);
      items.push(['title', names.length > 1 ? names.length + ' patches selected' : name + ' · ' + (b ? b.roleLabel : '')]);
      if (b && !b.fixed) for (const r of SV.state.roles) items.push(['Set as ' + r[1], () => send('solve/setmany', { patches: names, key: 'role', value: r[0] })]);
      items.push(['Hide', () => { for (const n of names) { const s = SV.patches.get(n); if (s) { s.mesh.visible = false; s.edges.visible = false; } } }]);
    } else {
      items.push(['title', 'view'], ['Fit view', () => ctx.fitView()]);
    }
    items.push(['Show all patches', () => { for (const s of SV.patches.values()) { s.mesh.visible = true; s.edges.visible = S.edgesOn; } }]);
    menu.innerHTML = items.map((it, i) => it[0] === 'title' ? '<div class="title">' + esc(it[1]) + '</div>' : '<button data-i="' + i + '">' + esc(it[0]) + '</button>').join('');
    $$('button', menu).forEach((b) => b.onclick = () => { menu.hidden = true; items[+b.dataset.i][1](); });
    menu.style.left = Math.min(ev.clientX, window.innerWidth - 260) + 'px'; menu.style.top = Math.min(ev.clientY, window.innerHeight - 340) + 'px'; menu.hidden = false;
  }

  // ------------------------------------------------------------ write / run --
  const STATE_WORD = { new: 'new', changed: 'changed', same: 'unchanged' };
  function reviewHtml(r) {
    let h = '';
    const types = Object.entries(r.patchTypes || {});
    if (types.length) h += '<p><b>Mesh patch types to change</b> (in constant/polyMesh/boundary): ' + types.map(([n, t]) => esc(n) + ' ' + esc(t[0]) + ' → ' + esc(t[1])).join(', ') + '</p>';
    h += '<table class="sreview"><tr><th>File</th><th></th></tr>' + r.files.map((f) => '<tr><td>' + esc(f.file) + '</td><td class="' + (f.state === 'same' ? 'muted' : 'warnc') + '">' + STATE_WORD[f.state] + '</td></tr>').join('') + '</table>';
    if (r.remove && r.remove.length) h += '<p><b>Removed</b> (left from another setup): ' + esc(r.remove.join(', ')) + '</p>';
    if (r.manual && r.manual.length) h += '<p class="muted">Left alone (your own versions): ' + esc(r.manual.join(', ')) + '</p>';
    return h;
  }
  async function writeFiles() {
    try {
      const r = await api('solve/review', { case: S.case });
      modal('<h3>Write the case files</h3>' + reviewHtml(r), [['Write', async () => { await send('solve/write', {}, 'Case files written'); }], ['Cancel']]);
    } catch (e) { toast('Error: ' + e.message, 6000); }
  }
  async function startRun() {
    try {
      const r = await api('solve/review', { case: S.case });
      const earlier = (r.clear || []).filter((n) => /^[0-9.eE+-]+$/.test(n));
      let h = '<h3>Run the solver</h3>' + reviewHtml(r);
      const go = async (fresh) => { await send('solve/run', { fresh }, 'Solver started'); setView('monitor'); };
      if (earlier.length) {
        h += '<p>This case has saved results (latest ' + esc(earlier[earlier.length - 1]) + '). <b>Continue</b> goes on from the latest one; changes to boundaries take effect only on a fresh start. '
          + '<b>Start fresh</b> deletes: ' + esc(r.clear.join(', ')) + '.</p>';
        modal(h, [['Continue', () => go(false)], ['Start fresh', () => go(true)], ['Cancel']]);
      } else {
        modal(h, [['Run', () => go(false)], ['Cancel']]);
      }
    } catch (e) { toast('Error: ' + e.message, 6000); }
  }

  async function loadFiles() {
    const host = $('#solveFiles');
    if (!host) return;
    try {
      const r = await api('solve/review', { case: S.case });
      const manual = new Set(r.manual || []);
      const rows = r.files.map((f) => ({ file: f.file, state: STATE_WORD[f.state] })).concat([...manual].map((m) => ({ file: m, state: 'your version' })));
      host.innerHTML = rows.map((f) => '<div class="item" data-file="' + esc(f.file) + '"><span class="name">' + esc(f.file) + '</span><span class="meta">' + esc(f.state) + '</span></div>').join('');
      $$('.item', host).forEach((it) => it.onclick = () => openFile(it.dataset.file));
    } catch (e) { host.innerHTML = '<p class="small muted">' + esc(e.message) + '</p>'; }
  }
  async function openFile(name) {
    try {
      const f = await api('solve/file', { case: S.case, name });
      const text = f.manual ? (f.disk || '') : (f.generated !== null && f.generated !== undefined ? f.generated : (f.disk || ''));
      const note = f.manual ? 'This is your own version; the setup does not write this file.'
        : (f.diff ? 'The file on disk differs from the setup (it is replaced when the files are written).' : 'As the setup writes it.');
      const buttons = [['Keep my edited version', async () => { await send('solve/savefile', { name, text: $('#solveFileText').value }, name + ' is now your own version'); }]];
      if (f.manual) buttons.push(['Give it back to the setup', async () => { await send('solve/release', { name }, 'The setup writes ' + name + ' again'); }]);
      buttons.push(['Close']);
      modal('<h3>' + esc(name) + '</h3><p class="small muted">' + esc(note) + '</p><textarea id="solveFileText" class="sfile" spellcheck="false">' + esc(text) + '</textarea>', buttons);
    } catch (e) { toast('Error: ' + e.message, 6000); }
  }

  // ---------------------------------------------------------------- monitor --
  function setView(view) {
    SV.view = view;
    monitor.hidden = view !== 'monitor' || S.mode !== 'solve';
    $$('button', bar).forEach((b) => b.classList.toggle('on', b.dataset.view === view));
    if (view === 'monitor') { drawMonitor(); poll(true); }
  }
  bar.innerHTML = '<button class="btn ghost on" data-view="boundaries">Boundaries</button><button class="btn ghost" data-view="monitor">Monitor</button>';
  $$('button', bar).forEach((b) => b.onclick = () => setView(b.dataset.view));
  monitor.innerHTML = '<div class="mon-head"><b>Run monitor</b> <span id="monState" class="small muted"></span><span class="spacer"></span><label id="monForceWindowLabel" class="small" title="The start of a run is often many times larger than the settled values. Scaled to the settled part: every sample is drawn, the axis fits the last half of the run.">History <select id="monForceWindow"><option value="focus">All samples, scaled to the settled part</option><option value="0">All samples, full scale</option><option value="half">Last half</option><option value="100">Last 100 samples</option></select></label> <button class="btn ghost" id="monExport" title="Save every monitored history at full length as CSV files (for a spreadsheet); they are also written into the folder monitors of the case">Export CSV</button> <span id="monStats" class="small muted"></span></div>'
    + '<div class="mon-grid"><div class="chart" id="monRes"></div><div class="chart" id="monCont"></div><div class="chart" id="monForce"></div><div class="chart" id="monMoment"></div><div class="chart" id="monCoef"></div><div class="chart" id="monDragParts"></div><div class="chart" id="monSpin"></div><div class="chart" id="monBodyF"></div><div class="chart" id="monBodyM"></div><div class="chart" id="monTemp"></div><div class="chart" id="monHeat"></div><div class="chart" id="monFlow"></div><div class="chart" id="monPress"></div><div class="chart" id="monVolume"></div></div>'
    + '<details class="mon-log small" open><summary>Latest solver output</summary><pre id="monLog"></pre></details>';

  $('#monForceWindow').onchange = () => drawMonitor();
  $('#monExport').onclick = async () => {
    try {
      const r = await api('solve/monitors_csv', { case: S.case });
      if (!r.files.length) { toast('Nothing has been monitored yet'); return; }
      for (const f of r.files) {
        const a = document.createElement('a');
        a.href = URL.createObjectURL(new Blob([f.text], { type: 'text/csv' })); a.download = f.name;
        document.body.appendChild(a); a.click(); a.remove();
        setTimeout(() => URL.revokeObjectURL(a.href), 5000);
      }
      toast(r.files.length + ' CSV file' + (r.files.length === 1 ? '' : 's') + ' saved; also in ' + r.folder, 8000);
    } catch (e) { toast('Error: ' + e.message, 8000); }
  };
  // charts made as the monitors come: one host per key, in the order asked for; those no longer asked for go
  function extraCharts(keys) {
    const grid = monitor.querySelector('.mon-grid');
    const want = new Set(keys.map((k) => 'monX_' + k));
    $$('.chart[data-extra]', grid).forEach((el) => { if (!want.has(el.id)) el.remove(); });
    let before = $('#monFlow');
    const hosts = {};
    for (const k of keys) {
      let el = document.getElementById('monX_' + k);
      if (!el) { el = document.createElement('div'); el.className = 'chart'; el.id = 'monX_' + k; el.dataset.extra = '1'; }
      grid.insertBefore(el, before);
      hosts[k] = el;
    }
    return hosts;
  }

  function drawMonitor() {
    const d = SV.last;
    if (!d || monitor.hidden) return;
    const pr = d.progress, st = d.status;
    const steady = SV.state && SV.state.summary && SV.state.sections && SV.state.sections[0].fields.find((f) => f.path === 'physics.time');
    const iterating = steady ? steady.value !== 'transient' : true;
    const xLabel = iterating ? 'iteration' : 'time, s';
    $('#monState').textContent = (st.running ? 'running' : (savedOutputLabel(st) || (st.text || '').toLowerCase())) + (pr.steps ? ' · ' + pr.steps + ' steps' : '') + (pr.clock ? ' · ' + formatNumber(pr.clock) + ' s of computing' : '');
    const names = Object.keys(pr.residuals);
    // (the density-based solver's implicit step: its residual norms, each over its largest)
    const implicitRes = 'rhoU' in pr.residuals;
    lineChart($('#monRes'), { title: 'Residuals', note: implicitRes ? 'implicit step, each over its largest' : 'first solve of each step', log: true, xLabel,
      series: names.map((n, i) => ({ name: n, slot: slotOf(n, i), x: pr.time, y: pr.residuals[n] })), emptyText: 'No steps yet.' });
    const hasCo = pr.courant.some((v) => v !== null);
    if (pr.cfl) lineChart($('#monCont'), { title: 'Courant number (automatic)', note: 'used in each implicit step', xLabel, series: [{ name: 'Courant', slot: 6, x: pr.time, y: pr.cfl }] });
    else if (hasCo) lineChart($('#monCont'), { title: 'Largest Courant number', xLabel, series: [{ name: 'Courant', slot: 6, x: pr.time, y: pr.courant }]
      .concat(pr.interfaceCourant ? [{ name: 'at the interface', slot: 2, x: pr.time, y: pr.interfaceCourant }] : []) });
    else lineChart($('#monCont'), { title: 'Continuity error', note: 'sum of local errors', log: true, xLabel, series: [{ name: 'continuity', slot: 6, x: pr.time, y: pr.continuity }] });
    const f = d.monitors.forces;
    const coef = !!(f && f.coefficients);
    $('#monForce').hidden = !f; $('#monMoment').hidden = !f; $('#monCoef').hidden = !coef;
    const parts = coef ? Object.entries(f.dragComponents || {}) : [];
    $('#monDragParts').hidden = !parts.length;
    // which samples are drawn, and how the axis is fitted (the start of a run dwarfs the settled values)
    const how = $('#monForceWindow').value;
    const focus = how === 'focus' ? 0.5 : 0;
    const samples = (values) => (how === '100' ? values.slice(-100) : (how === 'half' ? values.slice(Math.floor(values.length / 2)) : values));
    const line = (name, slot, time, values) => ({ name, slot, x: samples(time), y: samples(values) });
    const forceCharts = (hostF, hostM, g, who, about) => {
      lineChart(hostF, { title: 'Force on ' + who, note: 'N', xLabel, focus,
        series: [line('Fx', 0, g.time, g.Fx), line('Fy', 1, g.time, g.Fy), line('Fz', 2, g.time, g.Fz)] });
      lineChart(hostM, { title: 'Moment on ' + who, note: 'N m, about (' + about.map(formatNumber).join(', ') + ')', xLabel, focus,
        series: [line('Mx', 0, g.time, g.Mx), line('My', 1, g.time, g.My), line('Mz', 2, g.time, g.Mz)] });
    };
    if (f) {
      forceCharts($('#monForce'), $('#monMoment'), f, (f.patches || []).length > 3 ? 'the ' + f.patches.length + ' chosen walls' : (f.patches || []).join(', ') || 'the chosen walls', f.origin || [0, 0, 0]);
      if (coef) {
        const reference = 'U = ' + formatNumber(f.referenceSpeed) + ' m/s, ρ = ' + formatNumber(f.density) + ' kg/m³, A = ' + formatNumber(f.referenceArea) + ' m²';
        lineChart($('#monCoef'), { title: 'Drag and lift coefficients', note: f.referenceIssue ? '' : reference, emptyText: f.referenceIssue, xLabel, focus,
          series: [line('Cd', 0, f.time, f.Cd), line('Cl', 1, f.time, f.Cl)] });
        if (parts.length) {
          const series = parts.map(([name, values], i) => line(name, i + 1, f.time, values));
          series.unshift(line('total Cd', 0, f.time, f.Cd));
          lineChart($('#monDragParts'), { title: 'Drag coefficient by contribution', xLabel, focus, series });
        }
      }
    }
    // the further monitors: forces on parts, values on patches, in regions and at points; y+ on the walls
    const groups = d.monitors.forceGroups || [], custom = d.monitors.custom || [];
    const yp = Object.keys(d.monitors.yPlus || {});
    const keys = [];
    for (const g of groups) keys.push('F_' + g.id, 'M_' + g.id);
    for (const c of custom) keys.push('C_' + c.id);
    if (yp.length) keys.push('yPlus');
    const hosts = extraCharts(keys);
    for (const g of groups) forceCharts(hosts['F_' + g.id], hosts['M_' + g.id], g, g.name + ' (' + g.patches.join(', ') + ')', g.origin);
    for (const c of custom) {
      lineChart(hosts['C_' + c.id], { title: c.name, note: c.what + ', ' + c.unit, xLabel, focus,
        series: c.series.map((q, i) => line(q.name, i, q.time, q.y)) });
    }
    if (yp.length) {
      const series = [];
      yp.slice(0, 4).forEach((n, i) => {
        const g = d.monitors.yPlus[n];
        series.push({ name: n + ' average', slot: i, x: g.time, y: g.average }, { name: n + ' largest', slot: i + 4, x: g.time, y: g.max });
      });
      lineChart(hosts.yPlus, { title: 'Wall y+', note: 'at each saved result' + (yp.length > 4 ? '; first 4 walls of ' + yp.length : ''), xLabel, log: true, series });
    }
    // a moving body: the force along its own axes and the moment about its centre (they turn with it)
    const ba = d.monitors.bodyAxes;
    $('#monBodyF').hidden = !ba; $('#monBodyM').hidden = !ba;
    if (ba) {
      lineChart($('#monBodyF'), { title: 'Force along the body\'s own axes', note: 'N; ' + ba.axes + ', turned with the body', xLabel,
        series: [{ name: 'x', slot: 0, x: ba.time, y: ba.Fx }, { name: 'y', slot: 1, x: ba.time, y: ba.Fy }, { name: 'z', slot: 2, x: ba.time, y: ba.Fz }] });
      lineChart($('#monBodyM'), { title: 'Moment about the ' + ba.about + ', along its own axes', note: 'N m', xLabel,
        series: [{ name: 'x', slot: 0, x: ba.time, y: ba.Mx }, { name: 'y', slot: 1, x: ba.time, y: ba.My }, { name: 'z', slot: 2, x: ba.time, y: ba.Mz }] });
    }
    // a body driven by the flow: its speed (the size of the angular velocity, signed by its largest component)
    const spin = pr.spin;
    $('#monSpin').hidden = !spin;
    if (spin) {
      const rpm = spin.map((w) => { if (!w) return null; const k = [0, 1, 2].reduce((a, i) => (Math.abs(w[i]) > Math.abs(w[a]) ? i : a), 0);
        return Math.sign(w[k]) * Math.hypot(w[0], w[1], w[2]) * 30 / Math.PI; });
      lineChart($('#monSpin'), { title: 'Speed of the turning body', note: 'rpm', xLabel, series: [{ name: 'speed', slot: 0, x: pr.time, y: rpm }] });
    }
    // conjugate heat transfer: temperatures of the solids and the shared walls, heat through those walls
    const temps = Object.keys(d.monitors.temperatures || {});
    $('#monTemp').hidden = !temps.length;
    if (temps.length) {
      lineChart($('#monTemp'), { title: 'Mean temperature', note: 'K', xLabel,
        series: temps.slice(0, 8).map((n, i) => ({ name: n, slot: i, x: d.monitors.temperatures[n].time, y: d.monitors.temperatures[n].T })) });
    }
    const heats = Object.keys(d.monitors.heat || {});
    $('#monHeat').hidden = !heats.length;
    if (heats.length) {
      lineChart($('#monHeat'), { title: 'Heat through the shared walls', note: 'W, positive into the fluid', xLabel,
        series: heats.slice(0, 8).map((n, i) => ({ name: n, slot: i, x: d.monitors.heat[n].time, y: d.monitors.heat[n].Q })) });
    }
    const flows = Object.keys(d.monitors.flows || {});
    $('#monFlow').hidden = !flows.length;
    if (flows.length) {
      lineChart($('#monFlow'), { title: 'Mass flow through open boundaries', note: 'kg/s, positive leaves', xLabel,
        series: flows.slice(0, 8).map((n, i) => ({ name: n, slot: i, x: d.monitors.flows[n].time, y: d.monitors.flows[n].massFlow })) });
    }
    const press = Object.keys(d.monitors.pressures || {});
    $('#monPress').hidden = !press.length;
    if (press.length) {
      lineChart($('#monPress'), { title: 'Average pressure', note: 'Pa', xLabel,
        series: press.slice(0, 8).map((n, i) => ({ name: n, slot: i, x: d.monitors.pressures[n].time, y: d.monitors.pressures[n].p })) });
    }
    // two fluids: the volume of fluid 1 in the domain (constant in a closed box)
    const vol = d.monitors.volume;
    $('#monVolume').hidden = !vol;
    if (vol) {
      lineChart($('#monVolume'), { title: 'Volume of ' + vol.fluid + ' in the domain', note: 'm3' + (vol.change !== null && vol.change !== undefined ? '; change since the start ' + formatNumber(vol.change) + ' %' : ''), xLabel,
        series: [{ name: vol.fluid, slot: 0, x: vol.time, y: vol.volume }] });
    }
    const b = d.monitors.balance;
    $('#monStats').textContent = b ? 'mass in ' + formatNumber(b.in) + ' kg/s, out ' + formatNumber(b.out) + ' kg/s' + (b.percent !== null ? ', imbalance ' + formatNumber(b.percent) + ' %' : '') : '';
    const log = $('#monLog'); log.textContent = pr.tail || ''; log.scrollTop = log.scrollHeight;
  }

  async function poll(now) {
    clearTimeout(SV.timer);
    if (S.mode !== 'solve' || !S.case || !SV.state || !SV.state.hasMesh) return;
    const wasRunning = SV.last && SV.last.status.running;
    if (now || wasRunning) {
      try {
        SV.last = await api('solve/status', { case: S.case });
        drawMonitor();
        const running = SV.last.status.running;
        if (SV.state.status && (SV.state.status.running !== running || SV.state.status.state !== SV.last.status.state)) {
          SV.state.status = SV.last.status; render();
          if (!running && wasRunning) toast('Solver: ' + (SV.last.status.text || 'ended'), 7000);
        }
      } catch (e) { /* the next round tries again */ }
    }
    if (SV.last && SV.last.status.running) SV.timer = setTimeout(() => poll(false), 2000);
  }

  // ------------------------------------------------------------------ mode --
  return {
    enter() { bar.hidden = false; setView(SV.view); refresh().then(() => ctx.fitView()); },
    leave() { bar.hidden = true; monitor.hidden = true; clearTimeout(SV.timer); },
    // the assistant changed this case's setup or run: read it again (at once when the tab is open)
    reload() { SV.last = null; if (S.mode === 'solve' && S.case) refresh(); else SV.state = null; },
    caseChanged() { SV.state = null; SV.last = null; SV.selected.clear(); SV.openPatches.clear(); SV.loadedCase = null; groups.solve.clear(); SV.patches.clear(); if (S.mode === 'solve') refresh(); },
    contextMenu,
    themeChanged() { recolour(); if (!monitor.hidden) drawMonitor(); },
    lastSliding: () => SV.lastSliding || null,
    lastSolid: () => SV.lastSolid || null,
  };
}
