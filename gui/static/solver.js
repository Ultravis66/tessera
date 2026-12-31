// SPDX-License-Identifier: GPL-3.0-or-later
// Solver tab: physics, boundaries, numerics and run control of the open case, and the run monitor.
// The form is described by the server (tools/solver/setup.py); this module draws it, sends each
// change back, shows the boundary patches coloured by type, and plots the run as it goes.
import { lineChart, formatNumber } from './chart.js';
import { init as initCatalogue } from './catalogue.js';
import { initFiles } from './files.js';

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
    gone: new Set(),        // standard sections the form came without: said once in the console
  };
  // models and settings beyond the form (catalogue.js)
  const catalogue = initCatalogue(ctx, { send: (...a) => send(...a), isOpen: (id) => SV.open.has(id) });
  // residual lines keep their colour: one slot per quantity
  const SLOT = { U: 0, p: 1, p_rgh: 1, k: 2, nuTilda: 2, kt: 2, omega: 3, kl: 5, gammaInt: 5, ReThetat: 6, epsilon: 3, h: 4, e: 4, T: 4 };
  // (fields of a phase, U.air, and others without a place of their own take the places the known ones leave free)
  const slotsOf = (names) => {
    const known = names.map((n) => SLOT[n]), used = new Set(known);
    let next = 0;
    return names.map((n, i) => { if (known[i] !== undefined) return known[i]; while (used.has(next)) next++; used.add(next); return next; });
  };

  // ------------------------------------------------------------------ form --
  // ---- conjugate heat transfer: a solid wall behind walls of this case, face to face with the fluid
  function solidDialog() {
    const here = S.case, base = here.split('/').pop();
    const walls = (SV.state.boundaries || []).filter((b) => b.role === 'wall' && b.meshType === 'wall');
    // the free surfaces of the solids that are there: a further layer can lie on them
    const solids = SV.state.solids || [];
    SV.state.sections.forEach((s) => s.fields.forEach((f) => {
      const m = /^solids\.([^.]+)\.boundaries\.([^.]+)\.thermal$/.exec(f.path || '');
      if (m) walls.push({ patch: m[1] + ':' + m[2], faces: +(/\((\d+) faces/.exec(f.help || '') || [0, 0])[1] });
    }));
    let region = 'solid', n = 1;
    while (solids.includes(region)) { n += 1; region = 'solid' + n; }
    let h = '<h3>Conjugate heat transfer: add a solid wall</h3>'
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
    h += '<div class="row"><label>Region name</label><input id="csRegion" value="' + esc(region) + '" spellcheck="false" style="width:120px"> <span class="muted small">letters, digits and _</span></div>';
    h += '<div class="row"><label>New case</label><input id="csName" value="' + esc(base) + '_cht" spellcheck="false" style="width:220px"></div>';
    h += '<p class="small muted">For a solid that is a wall of given thickness: a plate, a pipe or duct wall, a slab under a channel. The flow type becomes '
      + '"with energy" (a liquid keeps its constant density); material, initial temperature and the outer surfaces of the solid are set in the new case.</p>';
    modal(h, [['Add the solid', async () => {
      const patches = $$('#csWalls input:checked').map((x) => x.value);
      if (!patches.length) throw new Error('tick the walls the solid lies behind');
      const thickness = +$('#csThick').value, layers = Math.round(+$('#csLayers').value);
      if (!(thickness > 0)) throw new Error('give the thickness of the solid in metres');
      if (!(layers >= 1)) throw new Error('give the number of cells across the solid');
      const r = await post('solve/add_solid', { case: here, patches, thickness, layers, material: $('#csMaterial').value, region: $('#csRegion').value.trim(), name: $('#csName').value.trim() });
      SV.lastSolid = r;
      toast('Solid added: ' + Number(r.cells).toLocaleString() + ' cells, ' + (r.conformal ? 'face to face with ' + Number(r.fluidFaces).toLocaleString() + ' wall faces' : 'interface faces do not match'), 6000);
      await ctx.openCase(r.case);
      ctx.setMode('solve');
    }], ['Cancel']]);
  }

  // ---- some cells of this mesh as a region of their own: a cell zone, or the cells inside a shape
  function regionsDialog() {
    const here = S.case, base = here.split('/').pop();
    const zones = [];
    SV.state.sections.forEach((s) => s.fields.forEach((f) => { if (/Zone$/.test(f.path || '') && f.options) f.options.forEach((o) => { if (o[0] !== 'all' && !zones.includes(o[0])) zones.push(o[0]); }); }));
    (SV.state.cellZones || []).forEach((z) => { if (!zones.includes(z)) zones.push(z); });
    const h = '<h3>Split the mesh into regions</h3><p class="small muted">Some of the cells become a separate region: a solid block or a heater inside the flow, a second '
      + 'fluid, another material. One line per region; the cells no line takes stay the main mesh. The border follows the faces of the cells that are there: where the mesh does not '
      + 'follow the shape it is a staircase. For a border on the surface itself, mesh the parts one by one (Parts&hellip; on the Mesh page) or add a solid behind a wall. '
      + 'A new case is made; what each region is, and its material, is set there.</p>'
      + '<textarea id="rgText" rows="4" class="wide" spellcheck="false">' + (zones.length ? zones.map((z) => esc(z) + ' zone=' + esc(z)).join('\n') : 'block box 0 0 0  0.1 0.1 0.1') + '</textarea>'
      + '<p class="small muted">name zone=cellZone' + (zones.length ? ' (here: ' + zones.map(esc).join(', ') + ')' : '') + '<br>name box x y z x y z (two corners)<br>name sphere x y z radius<br>name cylinder x y z x y z radius (the ends of its axis); all in m</p>'
      + '<div class="row"><label>New case</label><input id="rgName" value="' + esc(base) + '_regions" spellcheck="false" style="width:220px"></div>';
    modal(h, [['Create the regions', async () => {
      const regions = $('#rgText').value.split('\n').map((x) => x.trim()).filter((x) => x);
      const r = await post('solve/split_regions', { case: here, regions, name: $('#rgName').value.trim() });
      toast('Regions: ' + r.regions.map((n) => n + ' (' + Number(r.cells[n].cells).toLocaleString() + ' cells)').join(', ') + (r.meshOK ? '' : '; the mesh check has remarks'), 8000);
      await ctx.openCase(r.case);
      ctx.setMode('solve');
    }], ['Cancel']]);
  }

  // ---- a sliding-mesh case from two meshed cases: this one stands still, another turns
  function slidingDialog() {
    const here = S.case, base = here.split('/').pop();
    const others = (S.cases || []).filter((c) => c.case !== here && /^(PASS|REVIEW|FAIL)/.test(c.status || ''));
    const names = (SV.state.boundaries || []).map((b) => b.patch);
    const guess = names.find((n) => /interface/i.test(n)) || '';
    const numbers = (text, what) => {
      const v = String(text).split(' ').join(',').split(',').filter((x) => x.trim() !== '').map(Number);
      if (v.length !== 3 || v.some((x) => !Number.isFinite(x))) throw new Error(what + ': give three numbers');
      return v;
    };
    let h = '<h3>Sliding mesh from two cases</h3>'
      + '<p class="small muted">The case that is open (' + esc(base) + ') is the stationary part. The turning region is another meshed case. '
      + 'Both must have the same body of revolution about the axis (a cylinder, say) as a patch: here around a hole, there as the outside. '
      + 'Mesh the stationary part with the snapped mesher; the turning region snapped, or cut cells with offset layers or the constraint planner (give it uniteSmallFacesOn on the interface). A new case is made; the two cases stay as they are.</p>';
    h += '<div class="row"><label>Rotating region</label><select id="slRotor" class="wide">'
      + others.map((c) => '<option value="' + esc(c.case) + '">' + esc(c.case.split('/').slice(-2).join('/')) + (c.cells ? ' (' + Number(c.cells).toLocaleString() + ' cells)' : '') + (/^PASS/.test(c.status) ? '' : ', mesh checks: ' + esc(c.status.split(' ')[0])) + '</option>').join('')
      + '</select></div>';
    h += '<div class="row"><label>Interface on this case</label><select id="slStatorPatch">' + names.map((n) => '<option' + (n === guess ? ' selected' : '') + '>' + esc(n) + '</option>').join('') + '</select></div>';
    h += '<div class="row"><label>Interface on the rotating region</label><input id="slRotorPatch" placeholder="the patch named ...interface..." spellcheck="false" style="width:220px" title="Empty: the one patch of the turning region whose name contains interface"></div>';
    h += '<div class="row"><label>Axis direction</label><input id="slAxis" value="1 0 0" spellcheck="false" style="width:110px"><label style="margin-left:10px">through</label><input id="slOrigin" value="0 0 0" spellcheck="false" style="width:110px"></div>';
    h += '<div class="row"><label>Speed</label><input id="slRpm" type="number" step="any" value="60" style="width:90px"> <span class="muted small">rpm (positive: counter-clockwise seen from the tip of the axis)</span></div>';
    h += '<div class="row"><label>Set up as</label><select id="slMethod"><option value="slidingMesh">sliding mesh (the region rotates; transient)</option>'
      + '<option value="frame">rotating frame (MRF, frozen rotor; steady)</option></select></div>';
    h += '<div class="row"><label>New case</label><input id="slName" value="' + esc(base) + '_sliding" spellcheck="false" style="width:220px"></div>';
    if (!others.length) h += '<p class="small warnc">No other meshed case found in the case folders: mesh the turning region first.</p>';
    modal(h, [['Join', async () => {
      const rotor = $('#slRotor').value;
      if (!rotor) throw new Error('choose the case of the turning region');
      const body = { case: here, rotor, name: $('#slName').value.trim(), statorPatch: $('#slStatorPatch').value, rotorPatch: $('#slRotorPatch').value.trim(),
        axis: numbers($('#slAxis').value, 'axis'), origin: numbers($('#slOrigin').value, 'axis point'), rpm: +$('#slRpm').value || 0,
        method: $('#slMethod').value };
      const r = await post('solve/assemble', body);
      SV.lastSliding = r;
      toast('Joined: ' + Number(r.cells).toLocaleString() + ' cells, interface ' + r.rotorPatch + ' / ' + r.statorPatch + (r.setup ? '; ' + r.setup : ''), 6000);
      await ctx.openCase(r.case);
      ctx.setMode('solve');
    }], ['Cancel']]);
  }

  // ---- a copy of this case beside it (mesh, setup, starting files; no results): a rigid-body-motion run beside the
  // rotating-frame one, say, which then starts from that one's result (Initial conditions, "Initialise from the result of")
  function copyDialog() {
    const here = S.case, base = here.split('/').pop();
    const h = '<h3>Copy this case</h3><p class="small muted">A new case beside this one with the same mesh, setup and starting files. '
      + 'When this case has saved results the copy starts from them (Initial conditions, "Initialise from the result of"): a rigid-body-motion run of a propeller starting from its rotating-frame result, say. '
      + 'With the latest result taken along, the copy goes on from it instead (Run solver, "Continue") with the iterations counted on and the monitors\' history: the same flow with another turbulence model or scheme, say.</p>'
      + '<div class="row"><label>New case</label><input id="cpName" value="' + esc(base) + '_copy" spellcheck="false" style="width:240px"></div>'
      + '<p><label><input type="checkbox" id="cpResult"> Include the latest result, to continue from it</label></p>';
    modal(h, [['Copy', async () => {
      const r = await post('solve/copy', { case: here, name: $('#cpName').value.trim(), withResult: $('#cpResult').checked });
      toast('Copied to ' + r.case + (r.result ? '; it goes on from ' + r.result : r.startFrom ? '; it starts from the result of ' + r.startFrom : ''), 8000);
      await ctx.openCase(r.case);
      ctx.setMode('solve');
    }], ['Cancel']]);
  }

  // ---- the two periodic sides of a sector (a rotor passage): joined by a rotational couple whose angle and
  // order are measured on the mesh, so they cannot be entered backwards
  async function periodicDialog(first) {
    const here = S.case;
    let info;
    try { info = await api('solve/periodic', { case: here }); } catch (e) { toast('Error: ' + e.message, 8000); return; }
    const names = info.patches || [];
    let a = '', b = '';
    if (first) {
      a = first;
      const pair = (info.pairs || []).find((p) => p.includes(first));
      b = pair ? pair.find((n) => n !== first) : '';
    } else if ((info.pairs || []).length) {
      [a, b] = info.pairs[0];
    }
    const opts = (sel) => '<option value="">choose…</option>' + names.map((n) => '<option' + (n === sel ? ' selected' : '') + '>' + esc(n) + '</option>').join('');
    const vec = (v) => (v || [0, 0, 0]).map((x) => formatNumber(x)).join(' ');
    let h = '<h3>Rotational periodicity of a sector</h3>'
      + '<p class="small muted">A sector of a rotor (one blade passage, say) meets the next sector on two sides. They are joined by a rotational couple: '
      + 'one side turned about the axis lands on the other. The angle and which side is turned onto which are <b>measured on the mesh</b>; '
      + 'the coverage of the couple is checked (each side covered by the other on average to 99.9 %; the rest stays a wall without friction). '
      + 'The mesh of this case is changed: the couple\'s patches are added.</p>';
    if ((info.joined || []).length) h += '<p class="small muted">Already paired: ' + esc(info.joined.join(', ')) + '.</p>';
    if ((info.pairs || []).length) h += '<p class="small">Suggested by their names: ' + info.pairs.map((p) => '<b>' + esc(p[0]) + '</b> and <b>' + esc(p[1]) + '</b>').join('; ') + '.</p>';
    h += '<div class="row"><label>First side</label><select id="pdA" class="grow">' + opts(a) + '</select></div>';
    h += '<div class="row"><label>Second side</label><select id="pdB" class="grow">' + opts(b) + '</select></div>';
    h += '<div class="row"><label>Axis direction</label><input id="pdAxis" value="' + esc(vec(info.axis)) + '" spellcheck="false" style="width:120px">'
      + '<label style="margin-left:10px">through</label><input id="pdOrigin" value="' + esc(vec(info.origin)) + '" spellcheck="false" style="width:120px"></div>';
    h += '<p class="small muted">' + (info.rotation ? 'The axis of the Rotation section.' : 'No rotation is set: give the axis of the sector.') + ' Its sign does not matter.</p>';
    h += '<div id="pdMeasure" class="small"></div>';
    const numbers = (text, what) => {
      const v = String(text).split(' ').join(',').split(',').filter((x) => x.trim() !== '').map(Number);
      if (v.length !== 3 || v.some((x) => !Number.isFinite(x))) throw new Error(what + ': give three numbers');
      return v;
    };
    const show = (m) => {
      const host = $('#pdMeasure');
      if (!host) return;
      if (!m) { host.innerHTML = '<span class="muted">Choose the two sides.</span>'; return; }
      const s = m.sides || {};
      host.innerHTML = '<p><b>' + esc(m.patches[1]) + '</b> turned by <b>' + formatNumber(m.angle) + '°</b> about (' + vec(m.axis) + ') lands on <b>' + esc(m.patches[0]) + '</b>'
        + (m.sectors ? ' (' + m.sectors + ' sectors in a turn; measured ' + formatNumber(m.measuredAngle) + '°)' : ' (measured ' + formatNumber(m.measuredAngle) + '°)') + '.</p>'
        + '<p class="muted">' + m.patches.map((n) => esc(n) + ': ' + Number(s[n].faces).toLocaleString() + ' faces, ' + formatNumber(s[n].area) + ' m², mean radius ' + formatNumber(s[n].radius) + ' m').join('<br>') + '</p>'
        + (m.mismatch || []).map((t) => '<p class="warnc">&#9650; ' + esc(t) + '</p>').join('');
    };
    const measure = async () => {
      const ma = $('#pdA').value, mb = $('#pdB').value;
      if (!ma || !mb || ma === mb) { show(null); return; }
      $('#pdMeasure').innerHTML = '<span class="muted">Measuring…</span>';
      try {
        const r = await api('solve/periodic', { case: here, a: ma, b: mb, axis: $('#pdAxis').value, origin: $('#pdOrigin').value });
        show(r.measure);
      } catch (e) { $('#pdMeasure').innerHTML = '<span class="bad">' + esc(e.message) + '</span>'; }
    };
    modal(h, [['Join', async () => {
      const ja = $('#pdA').value, jb = $('#pdB').value;
      if (!ja || !jb || ja === jb) throw new Error('choose two different patches');
      $('#pdMeasure').innerHTML = '<span class="muted">Joining (createNonConformalCouples)…</span>';
      const r = await post('solve/periodic', { case: here, a: ja, b: jb, axis: numbers($('#pdAxis').value, 'axis'), origin: numbers($('#pdOrigin').value, 'axis point') });
      SV.state = r;
      const p = r.periodic, cov = p.coverage || {};
      const pct = (v) => (v && v.length === 3 ? formatNumber(100 * v[1]) + ' %' : '?');
      SV.lastPeriodic = p;
      toast('Joined ' + p.measure.patches.join(' and ') + ' (' + formatNumber(p.measure.angle) + '°): covered ' + pct(cov.source) + ' / ' + pct(cov.target) + '. The mesh now has ' + p.patches.join(', ') + '.', 9000);
      SV.loadedCase = null;
      await refresh();
    }], ['Cancel']]);
    ['#pdA', '#pdB'].forEach((id) => { const el = $(id); if (el) el.onchange = measure; });
    ['#pdAxis', '#pdOrigin'].forEach((id) => { const el = $(id); if (el) el.onchange = measure; });
    measure();
  }

  function fieldHtml(f) {
    const help = f.help ? ' title="' + esc(f.help) + '"' : '';
    const unit = f.unit ? '<span class="unit muted small">' + esc(f.unit) + '</span>' : '';
    const label = '<label' + help + (f.help ? ' class="hashelp"' : '') + '>' + esc(f.label) + '</label>';
    const path = f.path ? ' data-path="' + esc(f.path) + '"' : '';
    if (f.type === 'add') {
      // a list that grows: choose what to add
      return '<div class="row sfield"><select class="grow" data-add="' + esc(f.list || 'monitor') + '"' + help + '><option value="">' + esc(f.label) + '…</option>'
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
    return '<div class="row sfield">' + label + '<input class="grow" type="text" inputmode="decimal" spellcheck="false"' + path + ' value="' + esc(typeof f.value === 'number' && Math.abs(f.value) >= 1e7 ? f.value.toExponential().replace('+', '') : f.value) + '"' + help + '>' + unit + '</div>';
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

  function startupHtml(st) {
    const busy = SV.testing === S.case;
    const large = st.summary?.cells > st.pieceLimit;
    const disabled = busy || st.status?.running ? ' disabled' : '';
    let h = '<p class="small">Check the wall-cell flux imbalance for a fresh start. The check reads the mesh without running a solver.</p>'
      + '<button class="btn" id="checkStartup"' + disabled + '>Check startup</button>';
    if (SV.startup && SV.startup.state === st) {
      const a = SV.startup.result;
      h += '<p id="startupAdvice" class="small ' + (a.recommendPotential ? 'warnc' : 'muted') + '">' + esc(a.message) + '</p>';
      if (a.recommendPotential) h += '<button class="btn" id="usePotential"' + disabled + '>Use potential-flow initialisation</button>';
    }
    h += '<p class="small">On an extracted region of up to ' + st.pieceLimit.toLocaleString() + ' cells, compare uniform and potential-flow initialisation. '
      + 'The test uses temporary cases, one core and up to 60 first-order iterations of the first stage. Saved results stay in place.</p>'
      + '<button class="btn" id="testPiece"' + (st.ready && !large ? disabled : ' disabled') + '>'
      + (busy ? 'Testing the region…' : large ? 'Stability test on an extracted region' : 'Run the stability test') + '</button>';
    const r = st.stability;
    if (!r) return h;
    if (r.stale) return h + '<p class="warnc small" id="staleStability">The previous test is out of date. Repeat it with the current mesh and setup.</p>';
    h += '<div id="pieceResults"><p class="small">OpenFOAM ' + esc(r.openfoam) + ' · ' + r.cells.toLocaleString()
      + ' cells · ' + esc(r.selectedStart) + ' start selected. A short run cannot establish convergence.</p>'
      + '<p class="small muted">Correction scheme ' + esc(r.correction) + ' · ' + r.correctors + ' correctors'
      + (r.stage?.length ? ' · ' + esc(r.stage[0].label) : '') + '</p>';
    if (r.mesh) h += '<p class="warnc small">The mesh did not pass its checks (' + esc(r.mesh.verdict) + '). ' + esc(r.mesh.text) + '</p>';
    if (r.extendedFailures) h += '<p class="warnc small">The extracted region failed ' + r.extendedFailures
      + ' extended mesh checks, including ' + r.faceTets + ' face-tet failures. Treat this as a diagnostic experiment.</p>';
    h += '<table class="small"><tr><th>Test</th><th>Peak m/s</th><th>At step</th><th>Last m/s</th></tr>';
    for (const t of r.runs) {
      h += '<tr><td>' + esc(t.name) + (t.steps ? '<br>' + esc(t.start) : '') + '</td><td>' + formatNumber(t.peakU)
        + '</td><td>' + (t.peakAt ?? '–') + '</td><td>' + formatNumber(t.finalU) + '</td></tr>';
      if (!t.complete) h += '<tr><td colspan="4" class="bad">Stopped after ' + t.history.length + ' steps. '
        + '<details><summary>Details</summary><pre style="white-space:pre-wrap">' + esc(t.error) + '</pre></details></td></tr>';
    }
    return h + '</table><div id="piecePlot"></div><p class="small muted">Speed, kinematic pressure and continuity at every step are saved in .solver/stability.json.</p></div>';
  }

  async function diagnose(test) {
    const here = S.case;
    await settled();
    if (here !== S.case || SV.testing) return;
    const st = SV.state;
    SV.testing = here;
    render();
    try {
      const result = test ? await post('solve/stability', { case: here }) : await api('solve/startup', { case: here });
      if (here !== S.case) return;
      if (test) await refresh();
      else if (st === SV.state) SV.startup = { state: st, result };
    } catch (e) { toast(e.message, 10000); }
    finally { SV.testing = null; if (S.case === here) render(); }
  }

  // the case's files, a case kept as it is, a start from a tutorial (files.js)
  const FILES = initFiles(ctx, SV, { render: () => render(), refresh: () => refresh(), settled: () => settled(), send: (...a) => send(...a) });
  const fromTutorial = '<p class="small"><a href="#" id="solveTutorial">Start from an OpenFOAM tutorial…</a></p>';
  const sectionOf = (id, title, body) => '<details class="group" data-sec="' + id + '"' + (SV.open.has(id) ? ' open' : '') + '><summary>' + esc(title) + '</summary><div class="body">' + body + '</div></details>';
  function wireKeep() {
    $$('details[data-sec]', panel).forEach((d) => { d.ontoggle = () => { if (d.open) SV.open.add(d.dataset.sec); else SV.open.delete(d.dataset.sec); if (d.open && d.dataset.sec === 'files') FILES.load(); }; });
    const on = (id, fn) => { if ($('#' + id)) $('#' + id).onclick = fn; };
    on('solveToResults', () => ctx.setMode('results')); on('solveTest', () => FILES.test()); on('solveRun', startRun);
    on('solveStop', () => send('solve/stop', { how: 'save' }, 'The solver writes the current state and stops after this time step'));
    on('solveAbort', async () => { if (await ctx.ask('Stop the solver immediately without writing the current state?', 'Abort')) send('solve/stop', { how: 'abort' }, 'Solver stopped'); });
    on('solveShowMonitor', () => setView(SV.view === 'monitor' ? 'boundaries' : 'monitor'));
    on('solveTutorial', (e) => { e.preventDefault(); FILES.tutorialDialog(); });
  }

  function render() {
    const st = SV.state;
    if (!S.case) { panel.innerHTML = '<p class="muted small">Open a case with a mesh (Mesher tab) to set up its simulation.</p>' + fromTutorial; wireKeep(); return; }
    if (!st) { panel.innerHTML = '<p class="muted small">Loading…</p>'; return; }
    if (!st.hasMesh && !st.keep) { panel.innerHTML = '<p class="muted small">This case has no mesh yet. Run the mesher first; the solver setup works on its patches.</p>' + fromTutorial; wireKeep(); return; }
    if (st.keep) { FILES.renderKeep(panel, st, sectionOf, statusChip); wireKeep(); return; }
    // a redraw while a button is pressed or a list is open would swallow the click: it waits until it is over
    if (SV.pointerDown || (SV.holdSelect && document.activeElement === SV.holdSelect)) { SV.pendingRender = true; return; }
    SV.pendingRender = false;
    const keepScroll = $('#sidebar').scrollTop;
    const keep = focusSnapshot();
    const anchor = anchorSnapshot();

    const sum = st.summary;
    const done = st.status && !st.status.running && (Number(st.status.latest) > 0 || ['FINISHED', 'CONVERGED', 'STOPPED'].includes(st.status.state));
    let html = '<div class="row"><b>Simulation setup</b><span class="grow"></span>' + statusChip(st.status) + '</div>';
    if (done) html += '<div class="row buttons"><button class="btn primary" id="solveToResults" title="The run has saved results: look at them (surfaces, plane cuts, iso-surfaces, streamlines)">View results &#8594;</button></div>';
    html += '<p class="small muted">Solver <b>' + esc(sum.solver) + '</b>' + (sum.cells ? ' · ' + Number(sum.cells).toLocaleString() + ' cells' : '')
      + ' · fields ' + esc(sum.fields.join(', ')) + '. Values are in SI units' + (sum.fields.some((f) => f === 'p' || f === 'p_rgh') ? '; pressure in ' + esc(sum.pressureUnit) : '') + '.</p>';
    if (st.problems.length) {
      html += '<div class="sproblems">' + st.problems.map((p) => '<div class="small ' + (p.level === 'error' ? 'bad' : 'warnc') + '">' + (p.level === 'error' ? '&#9679; ' : '&#9650; ') + esc(p.message) + '</div>').join('') + '</div>';
    }
    const section = (id, title, body, note) => (byId[id] || {}).gone ? '' : '<details class="group" data-sec="' + id + '"' + (SV.open.has(id) ? ' open' : '') + '><summary>' + esc(title)
      + (note ? ' <span class="muted small">· ' + esc(note) + '</span>' : '') + '</summary><div class="body">' + body + '</div></details>';
    const STANDARD = ['physics', 'fluid', 'rotation', 'initial', 'numerics', 'run', 'monitors', 'scenes'];
    const byId = {};
    for (const s of st.sections) byId[s.id] = s;
    // a module may take a standard section out: the page goes on without it
    for (const id of STANDARD) {
      if (byId[id]) continue;
      if (!SV.gone.has(id)) { SV.gone.add(id); console.warn('Simulation: the form has no section "' + id + '": left out'); }
      byId[id] = { id, title: '', fields: [], gone: true };
    }
    const fields = (id) => byId[id].fields.map(fieldHtml).join('');
    const pick = (id, path) => { const f = byId[id].fields.find((x) => x.path === path); if (!f) return ''; if (f.type === 'choice') { const o = f.options.find((x) => x[0] === f.value); return o ? o[1].split(' (')[0] : ''; } return String(f.value); };

    // the sections of the modules in tools/solver/physics (phases, species, particles): each behind the standard one it
    // follows in the server's list
    const further = (id) => {
      let out = '', on = false;
      for (const s of st.sections) {
        if (STANDARD.includes(s.id)) on = s.id === id;
        else if (on && !s.id.startsWith('solid_')) out += section(s.id, s.title, s.fields.map(fieldHtml).join(''), s.note);
      }
      return out;
    };
    html += section('physics', 'Physics', fields('physics'), pick('physics', 'physics.flow') + ', ' + pick('physics', 'physics.time').toLowerCase()) + further('physics');
    html += section('fluid', byId.fluid.plain || byId.fluid.title === 'Solid' ? byId.fluid.title : 'Fluid', fields('fluid') + (byId.fluid.plain ? '' : ''
      + '<div class="row buttons"><button class="btn ghost" id="solveAddSolid" title="Conjugate heat transfer: conduction in a solid behind walls of this case. The solid is built on the fluid\'s own wall faces, so the two meshes meet face to face.">' + (st.solids && st.solids.length ? 'Add another solid wall&hellip;' : 'Conjugate heat transfer: add a solid wall&hellip;') + '</button></div>'
      + (st.solids && st.solids.length ? '' : '<div class="row buttons"><button class="btn ghost" id="solveRegions" title="Assign some of the cells to a separate region: a cell zone, or the cells inside a box, a sphere or a cylinder. A solid block in the flow, a second fluid, another material.">Split the mesh into regions&hellip;</button></div>')),
      pick('fluid', 'physics.fluid') || pick('fluid', 'px.solid.material')) + further('fluid');
    // solid regions (conjugate heat transfer), and the way to add one
    for (const sec of st.sections.filter((x) => x.id.startsWith('solid_'))) {
      const mat = sec.fields.find((f) => f.path && f.path.endsWith('.material'));
      const matName = mat ? (mat.options.find((o) => o[0] === mat.value) || [0, ''])[1] : '';
      html += section(sec.id, sec.title, sec.fields.map(fieldHtml).join(''), matName);
    }
    if (byId.rotation && byId.rotation.fields.length) html += section('rotation', 'Rotation', fields('rotation')
      + '<div class="row buttons"><button class="btn ghost" id="solvePeriodic" title="A sector of a rotor or a blade passage: pairs its two periodic sides; the pitch angle and orientation are measured on the mesh">Rotational periodicity of a sector&hellip;</button></div>'
      + '<div class="row buttons"><button class="btn ghost" id="solveSliding" title="A rotating region (blades passing a strut, a mixer): couples this case, as the stationary part, with the meshed case of the rotating region">Sliding mesh from two cases&hellip;</button></div>',
      byId.rotation.fields[0].value ? (byId.rotation.fields.some((f) => f.path === 'physics.rotationMethod' && f.value === 'slidingMesh') ? 'sliding mesh' : 'rotating frame') : 'none');
    html += further('rotation');

    // boundaries
    const unset = st.boundaries.filter((b) => b.role === 'unassigned').length;
    let bh = '<p class="small muted">Click a patch in the view to select it (Ctrl adds). Right-click to give the selected patches a type.</p>';
    if (SV.selected.size > 1) {
      bh += '<div class="row"><label>' + SV.selected.size + ' selected</label><select id="solveRoleMany" class="grow"><option value="">set type…</option>'
        + st.roles.map((r) => '<option value="' + esc(r[0]) + '">' + esc(r[1]) + '</option>').join('') + '</select></div>';
      // walls all of them: their motion at once (blades and hub turning with the frame, say)
      const chosen = st.boundaries.filter((b) => SV.selected.has(b.patch));
      const motion = chosen.length && chosen.every((b) => b.role === 'wall' && !b.fixed)
        ? chosen.map((b) => b.fields.find((f) => f.path === 'boundaries.' + b.patch + '.motion')).find((f) => f) : null;
      if (motion) {
        bh += '<div class="row"><label>Wall motion</label><select id="solveMotionMany" class="grow"><option value="">set for all ' + chosen.length + '…</option>'
          + motion.options.map((o) => '<option value="' + esc(o[0]) + '">' + esc(o[1]) + '</option>').join('') + '</select></div>';
      }
    }
    for (const b of st.boundaries) {
      const sel = SV.selected.has(b.patch);
      const opened = SV.openPatches.has(b.patch);
      bh += '<details class="bpatch' + (sel ? ' sel' : '') + '" data-patch="' + esc(b.patch) + '"' + (opened ? ' open' : '') + '><summary>'
        + '<i class="swatch" style="background:' + esc(b.colour) + '"></i><span class="name">' + esc(b.patch) + '</span>'
        + '<span class="muted small">' + esc(b.roleLabel) + '</span></summary><div class="body">';
      if (b.fixed) {
        bh += '<p class="small muted">A ' + esc(b.meshType) + ' patch: its condition is set by the mesh.</p>';
      } else {
        bh += '<div class="row sfield"><label>Type</label><select class="grow" data-path="boundaries.' + esc(b.patch) + '.role">'
          + (b.role === 'unassigned' ? '<option value="unassigned" selected>choose…</option>' : '')
          + st.roles.map((r) => '<option value="' + esc(r[0]) + '"' + (r[0] === b.role ? ' selected' : '') + '>' + esc(r[1]) + '</option>').join('') + '</select></div>';
        bh += b.fields.map(fieldHtml).join('');
        if (b.note || b.action) {
          bh += '<div class="row sfield"><span class="small ' + (b.action ? 'warnc' : 'muted') + ' grow">' + esc(b.note || '') + '</span>'
            + (b.action ? '<button class="btn ghost" data-action="' + esc(b.action) + '">' + esc(b.actionLabel || b.action) + '</button>' : '') + '</div>';
        }
      }
      bh += '<p class="small muted">' + Number(b.faces).toLocaleString() + ' faces · mesh patch type ' + esc(b.meshType) + '</p></div></details>';
    }
    html += section('boundaries', 'Boundaries', bh, unset ? unset + ' not set' : st.boundaries.length + ' patches');

    html += section('initial', 'Initial conditions', fields('initial')
      + '<div class="row buttons"><button class="btn ghost" id="solveCopy" title="A new case beside this one with the same mesh and setup, without results; it can start from the result of this one">Copy this case&hellip;</button></div>') + further('initial');
    html += section('startup', 'Startup and stability', startupHtml(st), st.stability?.stale ? 'retest' : '');
    html += section('numerics', 'Numerics', fields('numerics') + catalogue.direct(st, ['Schemes', 'Linear solvers', 'Relaxation', 'Algorithm']), pick('numerics', 'numerics.accuracy')) + further('numerics');
    html += section('extras', 'Additional models and settings', catalogue.section(st), ((st.extras || {}).items || []).length ? st.extras.items.length + ' added' : '');
    html += section('run', 'Run control', fields('run') + catalogue.direct(st, ['Files and cores'])) + further('run');
    html += section('monitors', 'Monitors', fields('monitors')) + further('monitors');
    // views set up in the Results tab to be recorded during the run (small surface files at a fixed interval)
    html += section('scenes', 'Snapshots (recorded views)', fields('scenes'), byId.scenes.fields.filter((f) => f.type === 'info' && f.action && f.action.startsWith('scene-remove:')).length + ' view(s)');
    html += section('files', 'Case files', '<p class="small muted">All files of the case. Click a file to view or edit it. The setup does not overwrite a file you have edited.</p>' + FILES.sectionHtml());

    const running = st.status && st.status.running;
    html += '<div class="sticky-actions"><div class="row buttons">'
      + '<button class="btn" id="solveWrite"' + (st.ready && !running ? '' : ' disabled') + ' title="Write the OpenFOAM files of this setup into the case">Write files</button>'
      + '<button class="btn" id="solveTest"' + (running ? ' disabled' : '') + ' title="One time step in a copy of the case, with the files as this setup would write them now: does OpenFOAM accept them?">Validate files</button>'
      + (running
        ? '<button class="btn primary" id="solveStop" title="Save the current state and stop">Stop and save</button><button class="btn ghost" id="solveAbort" title="Stop at once without saving">Abort</button>'
        : '<button class="btn primary" id="solveRun"' + (st.ready && SV.testing !== S.case ? '' : ' disabled') + ' title="' + (st.ready ? 'Write the files and start the solver' : 'Fix the problems listed above first') + '">Run solver</button>')
      + '<button class="btn ghost" id="solveShowMonitor" title="Residuals, forces and mass flow of the run">Monitor</button>'
      + '</div></div>';
    panel.innerHTML = html;

    // wiring
    $('#checkStartup').onclick = () => diagnose(false);
    $('#testPiece').onclick = () => diagnose(true);
    if ($('#usePotential')) $('#usePotential').onclick = () =>
      send('solve/set', { path: 'initial.potentialFlow', value: true }, 'Potential-flow initialisation selected');
    if ($('#piecePlot')) {
      const series = st.stability.runs.filter((t) => t.history.length).map((t, slot) => ({
        name: t.name + ' ' + t.start, slot, x: t.history.map((r) => r.iteration), y: t.history.map((r) => r.maxU)
      }));
      if (series.length) lineChart($('#piecePlot'), { title: 'Maximum speed', note: 'm/s', log: series.every((s) => s.y.every((v) => v > 0)), xLabel: 'Iteration', series });
    }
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
    if ($('#solveRegions')) $('#solveRegions').onclick = regionsDialog;
    // the list of monitors: add one of a kind, remove one
    $$('select[data-add="monitor"]', panel).forEach((sel) => { sel.onchange = () => { if (sel.value) send('solve/monitor', { action: 'add', kind: sel.value }); }; });
    $$('button[data-action^="monitor-remove:"]', panel).forEach((b) => { b.onclick = () => send('solve/monitor', { action: 'remove', id: b.dataset.action.slice('monitor-remove:'.length) }); });
    // the lists and buttons of the modules in tools/solver/physics
    $$('select[data-add]:not([data-add="monitor"])', panel).forEach((sel) => { sel.onchange = () => {
      const [module, list] = sel.dataset.add.split('.');
      if (sel.value) send('solve/rows', { action: 'add', module, list, kind: sel.value });
    }; });
    $$('button[data-action^="row-remove:"]', panel).forEach((b) => { b.onclick = () => {
      const [module, list, row] = b.dataset.action.slice('row-remove:'.length).split('.');
      send('solve/rows', { action: 'remove', module, list, row });
    }; });
    $$('button[data-action^="px:"]', panel).forEach((b) => { b.onclick = async () => {
      const [, module, action] = b.dataset.action.split(':');
      b.disabled = true;
      await send('solve/physics', { module, action });
      if (SV.state && SV.state.done) toast(SV.state.done, 8000);
    }; });
    $$('button[data-action="scene-add"]', panel).forEach((b) => { b.onclick = () => send('solve/scene_add', {}, 'Snapshot added. The run records it; create the video on the Results page (Images and video)'); });
    // a value worked out for the user (set:<path>=<value>): the button fills it in
    $$('button[data-action^="set:"]', panel).forEach((b) => { b.onclick = () => { const m = b.dataset.action.match(/^set:([^=]+)=(.*)$/); send('solve/set', { path: m[1], value: Number(m[2]) }); }; });
    if ($('#solveCopy')) $('#solveCopy').onclick = copyDialog;
    $$('button[data-action^="scene-remove:"]', panel).forEach((b) => { b.onclick = async () => {
      const name = b.dataset.action.slice('scene-remove:'.length);
      try { await post('results/scene_remove', { case: S.case, name }); toast('Recorded view ' + name + ' removed from the setup'); } catch (e) { toast('Error: ' + e.message, 8000); }
      refresh();
    }; });
    $$('details[data-sec]', panel).forEach((d) => d.ontoggle = () => {
      if (d.open) SV.open.add(d.dataset.sec); else SV.open.delete(d.dataset.sec);
      if (d.dataset.sec === 'files' && d.open) FILES.load();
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
    const motionMany = $('#solveMotionMany');
    if (motionMany) motionMany.onchange = () => { if (motionMany.value) send('solve/setmany', { patches: [...SV.selected], key: 'motion', value: motionMany.value }); };
    // the periodic sides of a sector
    if ($('#solvePeriodic')) $('#solvePeriodic').onclick = () => periodicDialog();
    $$('button[data-action^="periodic-join:"]', panel).forEach((b) => { b.onclick = () => periodicDialog(b.dataset.action.slice('periodic-join:'.length)); });
    // the stages of a staged start
    $$('button[data-action="stage-add"]', panel).forEach((b) => { b.onclick = () => send('solve/stage', { action: 'add' }); });
    $$('button[data-action^="stage-remove:"]', panel).forEach((b) => { b.onclick = () => send('solve/stage', { action: 'remove', id: b.dataset.action.slice('stage-remove:'.length) }); });
    // the polar with the geometry turned, a mesh per angle (tools/solver/study.py)
    $$('button[data-action="study"]', panel).forEach((b) => { b.onclick = () => studyDialog(); });
    if ($('#solveWrite')) $('#solveWrite').onclick = writeFiles;
    if ($('#solveTest')) $('#solveTest').onclick = () => FILES.test();
    if ($('#solveRun')) $('#solveRun').onclick = startRun;
    if ($('#solveStop')) $('#solveStop').onclick = () => send('solve/stop', { how: 'save' }, 'The solver writes the current state and stops after this time step');
    if ($('#solveAbort')) $('#solveAbort').onclick = async () => { if (await ctx.ask('Stop the solver immediately without writing the current state?', 'Abort')) send('solve/stop', { how: 'abort' }, 'Solver stopped'); };
    $('#solveShowMonitor').onclick = () => setView(SV.view === 'monitor' ? 'boundaries' : 'monitor');
    catalogue.wire(panel, st);
    if (SV.open.has('files')) FILES.load();
    $('#sidebar').scrollTop = keepScroll;
    anchorRestore(anchor);
    focusRestore(keep);
    recolour();
  }

  // ---- the rows stay where they are on screen across a redraw: the field being worked in (else the first row in
  // sight) is put back at the height it had, so a message appearing or going above it (a problem at the top, a field
  // shown or hidden) does not move the form under the cursor
  function anchorSnapshot() {
    const sb = $('#sidebar');
    if (!sb) return null;
    const top = sb.getBoundingClientRect().top;
    let el = document.activeElement;
    if (!el || !panel.contains(el) || !focusKeyOf(el)) {
      el = $$('input, select, button, summary', panel).find((x) => { const r = x.getBoundingClientRect(); return r.height > 0 && r.top >= top && focusKeyOf(x); }) || null;
    }
    return el ? { key: focusKeyOf(el), y: el.getBoundingClientRect().top } : null;
  }
  function anchorRestore(a) {
    if (!a) return;
    const again = $$('input, select, button, summary', panel).find((x) => focusKeyOf(x) === a.key);
    if (!again) return;
    const dy = again.getBoundingClientRect().top - a.y;
    if (Math.abs(dy) >= 1) $('#sidebar').scrollTop += dy;
  }

  // ---- the field being worked in survives a redraw: focus, caret and what was typed but not yet sent
  // (Tab moves on while the change before is still on its way to the server, and the answer redraws the panel)
  function focusKeyOf(el) {
    if (!el || !panel.contains(el)) return null;
    const d = el.dataset || {};
    if (d.path) return 'p:' + d.path + '|' + (d.i || '') + '|' + (d.member || '');
    if (el.id) return 'id:' + el.id;
    if (d.action) return 'a:' + d.action;
    if (d.add) return 'add:' + d.add;
    if (el.tagName === 'SUMMARY') { const det = el.parentElement; return 's:' + (det.dataset.sec || '') + '|' + (det.dataset.patch || ''); }
    return null;
  }
  function focusSnapshot() {
    const el = document.activeElement;
    const key = focusKeyOf(el);
    if (!key) return null;
    const out = { key };
    if (el.tagName === 'INPUT' && el.type === 'text') {
      try { out.start = el.selectionStart; out.end = el.selectionEnd; } catch (e) { /* not a text field */ }
      // typed since the field was drawn, not sent yet (no change event so far): kept
      if (el.value !== el.defaultValue) out.typed = el.value;
    }
    return out;
  }
  function focusRestore(keep) {
    if (!keep) return;
    const all = $$('input, select, button, summary', panel);
    const again = all.find((x) => focusKeyOf(x) === keep.key);
    if (!again) return;
    // what was typed is put back by the script, and a browser sends no change event for a value the script set:
    // the field is marked, and sent when it is left (focusout below) unless a change event has sent it by then.
    // (Without this a value typed into the next field while the answer to the one before was on its way was shown
    // but never saved: 2026-12-10, the angle of attack typed after the speed stayed 0.)
    if (keep.typed !== undefined) { again.value = keep.typed; if (keep.typed !== again.defaultValue) again.dataset.unsent = '1'; }
    again.focus({ preventScroll: true });
    if (keep.start !== undefined && keep.start !== null) { try { again.setSelectionRange(keep.start, keep.end); } catch (e) { /* not a text field */ } }
  }
  // a press inside the panel holds redraws until it is released (and its click has run); so does an open list
  panel.addEventListener('pointerdown', (ev) => {
    SV.pointerDown = true;
    SV.holdSelect = ev.target && ev.target.tagName === 'SELECT' ? ev.target : null;
  }, true);
  const releasePointer = () => {
    if (!SV.pointerDown) return;
    SV.pointerDown = false;
    setTimeout(() => { if (SV.pendingRender) render(); }, 0);
  };
  window.addEventListener('pointerup', releasePointer, true);
  window.addEventListener('pointercancel', releasePointer, true);
  const releaseSelect = (ev) => {
    if (SV.holdSelect && ev.target === SV.holdSelect) { SV.holdSelect = null; setTimeout(() => { if (SV.pendingRender) render(); }, 0); }
  };
  panel.addEventListener('focusout', releaseSelect, true);
  panel.addEventListener('change', releaseSelect, true);
  panel.addEventListener('keydown', (ev) => { if (SV.holdSelect && ev.target === SV.holdSelect && (ev.key === 'Escape' || ev.key === 'Tab')) releaseSelect(ev); }, true);

  // one delegated handler: any changed input with a data-path goes to the server
  panel.addEventListener('focusout', (ev) => {
    const t = ev.target;
    if (t && t.dataset && t.dataset.unsent) {
      delete t.dataset.unsent;
      if (t.value !== t.defaultValue) t.dispatchEvent(new Event('change', { bubbles: true }));
    }
  }, true);
  panel.addEventListener('change', (ev) => {
    const t = ev.target;
    if (!t.dataset || !t.dataset.path) return;
    delete t.dataset.unsent;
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

  // the changes on their way to the server, in order: what reads the setup back (the review before writing or
  // running, a run) waits for them, so it never sees the value before the last edit
  SV.inflight = Promise.resolve();
  function settled() {
    // a field typed into and not left yet (no change event so far) is sent first
    const el = document.activeElement;
    if (el && panel.contains(el) && el.dataset && el.dataset.path && el.tagName === 'INPUT' && el.type === 'text' && el.value !== el.defaultValue) {
      delete el.dataset.unsent;
      el.dispatchEvent(new Event('change', { bubbles: true }));
    }
    return SV.inflight;
  }
  async function send(route, body, done) {
    let finish;
    const mine = new Promise((res) => { finish = res; });
    const before = SV.inflight;
    SV.inflight = before.then(() => mine);
    await before;
    try {
      SV.state = await post(route, Object.assign({ case: S.case }, body));
      if (done) toast(done);
    } catch (e) {
      toast('Error: ' + e.message, 6000);
    } finally { finish(); }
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
    if (moved > 4 || ctx.PIVOT.took === ev) return;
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
    if (r.keep) return '<p>The case runs as it is, with its own files.</p>';
    let h = '';
    const types = Object.entries(r.patchTypes || {});
    if (r.byHand && r.byHand.length) h += '<p class="warnc"><b>Not written by the setup, or changed since</b>: ' + esc(r.byHand.join(', ')) + '. They are replaced; a backup of each is kept (Case files, Backups…).</p>';
    if (types.length) h += '<p><b>Mesh patch types to change</b> (in constant/polyMesh/boundary): ' + types.map(([n, t]) => esc(n) + ' ' + esc(t[0]) + ' → ' + esc(t[1])).join(', ') + '</p>';
    h += '<table class="sreview"><tr><th>File</th><th></th></tr>' + r.files.map((f) => '<tr><td>' + esc(f.file) + '</td><td class="' + (f.state === 'same' ? 'muted' : 'warnc') + '">' + STATE_WORD[f.state] + '</td></tr>').join('') + '</table>';
    if (r.remove && r.remove.length) h += '<p><b>Removed</b> (left from another setup): ' + esc(r.remove.join(', ')) + '</p>';
    if (r.foreign && r.foreign.length) h += '<p class="warnc"><b>Kept</b> (not written or used by the setup; OpenFOAM may still read them): ' + esc(r.foreign.join(', ')) + '</p>';
    if (r.manual && r.manual.length) h += '<p class="muted">Not overwritten (edited by the user): ' + esc(r.manual.join(', ')) + '</p>';
    return h;
  }
  // ---- an angle-of-attack study with the geometry turned: the angles, then the study runs in the background; the
  // dialog shows its progress and record when opened again
  async function studyDialog() {
    await settled();
    let d;
    try { d = await api('solve/study', { case: S.case }); } catch (e) { toast('Error: ' + e.message, 8000); return; }
    const fmt = (x, n = 4) => (x === null || x === undefined || !Number.isFinite(+x)) ? '–' : (+x).toPrecision(n);
    const rec = d.record, st = d.state || {};
    let h = '<h3>Angle-of-attack sweep (geometry rotated)</h3>';
    if (d.checkError) h += '<p class="bad small">' + esc(d.checkError) + '</p>';
    else h += '<p class="small">For each angle the surface (' + esc(d.check.surface) + ') is pitched nose-up about (' + d.check.pivot.map((x) => fmt(x, 4)).join(', ')
      + '), the moment point, meshed with this case\'s mesher settings in <code>study/a&lt;angle&gt;</code> and solved with this setup, the stream along x, '
      + 'for the iterations of Run control. A mesh that fails checkMesh is not solved. Each angle starts from the last converged angle\'s result mapped onto its mesh (the first from potential flow). '
      + 'The numbers of each angle go into .solver/study.json; the polar is plotted under Results, External aerodynamics.</p>';
    if (d.running) h += '<p class="small"><b>Running</b>: angle ' + fmt(st.alpha, 4) + '° (' + st.number + ' of ' + st.total + '), ' + esc(st.state) + '.</p>';
    else if (st.state) h += '<p class="small muted">Last sweep: ' + esc(st.state) + '.</p>';
    if (rec && rec.rows && rec.rows.length) {
      // per angle: the numbers, how far Cl and Cd moved over the last 500 iterations, y+ (faces at 5 or more), the state
      const yp = (y) => !y ? '–' : fmt(y.max, 3) + (y.facesOver5 ? ' <span class="bad">(' + y.facesOver5 + ' ≥ 5)</span>' : '');
      const stateOf = (r) => r.meshFailed ? '<span class="bad">mesh failed checkMesh</span>'
        : r.failed ? '<span class="bad">failed</span>' : r.settled ? 'converged' + (r.kept ? ', kept' : '')
        : '<span class="warnc">not converged</span>' + (r.kept ? ', kept' : '');
      const meshNote = (r) => (r.meshWarning ? '<br><span class="warnc" title="' + esc(r.meshWarning) + '">thin layers: ' + r.layerAudit.under10 + ' columns</span>' : '')
        + (r.meshVerdict ? '<br><span class="warnc" title="' + esc(r.meshVerdict.text) + '">mesh: ' + esc(r.meshVerdict.verdict) + '</span>' : '');
      h += '<table class="small tperf"><tr><th>α</th><th>cells</th><th>Cl</th><th>Cd</th><th>Cm</th><th>ΔCl / ΔCd last 500</th><th>y+ max</th><th>start</th><th>solve s</th><th></th></tr>'
        + rec.rows.map((r) => { const a = r.aero || {}, lc = r.lastChange || {}; return '<tr><td>' + fmt(r.alpha, 3) + '</td><td>' + (r.cells || '–') + '</td><td>' + fmt(a.Cl) + '</td><td>' + fmt(a.Cd, 3)
          + '</td><td>' + fmt(a.Cm, 3) + '</td><td>' + fmt(lc.Cl, 2) + ' / ' + fmt(lc.Cd, 2) + '</td><td>' + yp(a.yPlus) + '</td><td>' + esc((r.start || '–').replace(/ \(time .*\)/, ''))
          + '</td><td>' + fmt(r.seconds, 3) + '</td><td>' + stateOf(r) + meshNote(r) + '</td></tr>'; }).join('') + '</table>';
    }
    if (d.log && d.log.length) h += '<pre class="small" style="max-height:8em;overflow:auto">' + esc(d.log.slice(-8).join('\n')) + '</pre>';
    if (!d.running && !d.checkError) {
      h += '<div class="row"><label>Angles (deg)</label><input id="stAngles" class="grow" value="' + esc((rec && rec.angles ? rec.angles.join(' ') : '0 4 8 10 12')) + '"></div>'
        + '<div class="row"><label>Mesher threads</label><input id="stThreads" type="number" min="1" value="8"></div>'
        + '<div class="row"><label>Solver cores</label><input id="stCores" type="number" min="1" value="' + (d.cores || 8) + '"></div>'
        + '<div class="row"><label>Initialise each angle from</label><select id="stStart"><option value="previous">the last converged angle\'s result (mapped)</option><option value="potential">potential flow</option></select></div>'
        + '<div class="row"><label>Images per angle</label><input id="stPictures" type="checkbox" checked> <span class="small muted">Cp and y+ along the chord, in pictures/</span></div>'
        + '<div class="row"><label>Keep</label><select id="stKeep"><option value="last">the mesh and result of the last converged angle only</option><option value="all">every angle\'s mesh and result</option></select></div>';
    }
    const buttons = d.running ? [['Stop after this angle', async () => { try { await post('solve/study', { case: S.case, action: 'stop' }); toast('The sweep stops after the current angle'); } catch (e) { toast('Error: ' + e.message, 8000); } }], ['Close']]
      : (d.checkError ? [['Close']] : [['Start', async () => {
        try {
          const r = await post('solve/study', { case: S.case, action: 'start', angles: $('#stAngles').value, threads: +$('#stThreads').value || 8, keep: $('#stKeep').value,
            cores: +$('#stCores').value || undefined, start: $('#stStart').value, pictures: $('#stPictures').checked });
          toast('Sweep started: ' + r.plan.angles.length + ' angles (progress: this dialog again, or .solver/study.out)', 9000);
        } catch (e) { toast('Error: ' + e.message, 9000); }
      }], ['Cancel']]);
    modal(h, buttons);
  }

  async function writeFiles() {
    try {
      await settled();
      const r = await api('solve/review', { case: S.case });
      modal('<h3>Write case files</h3>' + reviewHtml(r), [['Write', async () => { await send('solve/write', {}, 'Case files written'); }], ['Cancel']]);
    } catch (e) { toast('Error: ' + e.message, 6000); }
  }
  async function startRun() {
    try {
      await settled();
      const here = S.case;
      const r = await api('solve/review', { case: here, startup: 1 });
      if (here !== S.case) return;
      const earlier = (r.clear || []).filter((n) => /^[0-9.eE+-]+$/.test(n));
      let h = '<h3>Run the solver</h3>';
      if (r.startup && (r.startup.recommendPotential || r.startup.reason === 'existingPhi'))
        h += '<p class="warnc" id="freshStartup"><b>New runs only</b> · ' + esc(r.startup.message)
          + ' Review Startup and stability before starting.</p>';
      h += reviewHtml(r);
      const plan = (SV.state && SV.state.stagePlan) || [];
      if (plan.length) {
        h += '<p class="small">The run consists of <b>' + plan.length + ' stage' + (plan.length === 1 ? '' : 's') + '</b> run in sequence, each starting from the result of the previous one: '
          + plan.map((s) => esc(s.label) + ' (' + s.iterations + (s.steady ? ' or until converged' : '') + ')').join('; ')
          + '. Each finished stage is recorded in .solver/stages.json.</p>';
      }
      // what is wrong with the mesh or the setup is said here; it never holds the run back
      const mesh = r.meshWarning, risks = r.risks || [];
      let first = '';
      if (mesh) first += '<p class="warnc" id="meshWarning"><b>The mesh did not pass its checks (' + esc(mesh.verdict) + ').</b> ' + esc(mesh.text)
        + ' You can run it anyway. The locations are listed under Mesher, Quality.</p>';
      if (risks.length) first += '<div class="warnc" id="runRisks"><b>Please review before running:</b><ul>' + risks.map((x) => '<li>' + esc(x) + '</li>').join('') + '</ul></div>';
      if (first) h = '<h3>Run the solver</h3>' + first + h.replace('<h3>Run the solver</h3>', '');
      const any = first ? ' anyway' : '';
      const go = async (fresh) => { const back = fresh ? null : $('#runFrom');
        await send('solve/run', { fresh, from: back && back.value !== back.dataset.latest ? back.value : null }, 'Solver started'); setView('monitor'); };
      if (r.oldMesh) {
        h += '<p id="oldMeshResults">The case has been remeshed since its last run. The setup stays as it is; the saved results belong to the old mesh, so the run starts from the initial conditions. '
          + '<b>Start fresh</b> deletes: ' + esc(r.clear.join(', ')) + '.</p>';
        modal(h, [['Start fresh' + any, () => go(true)], ['Cancel']]);
      } else if (earlier.length) {
        h += '<p>This case has saved results (latest ' + esc(earlier.concat(r.states || []).sort((a, b) => a - b).pop()) + '). <b>Continue</b> resumes from the latest one; changes to boundary conditions take effect only with Start fresh; '
          + 'another turbulence model takes over the saved flow, and initialises its additional fields from the saved ones or from the initial conditions. '
          + '<b>Start fresh</b> deletes: ' + esc(r.clear.join(', ')) + '.</p>';
        const states = r.states || [], latest = states[states.length - 1];
        if (states.length > 1 && +latest === +earlier.concat(states).sort((a, b) => a - b).pop()) {
          h += '<div class="row"><label title="Saved state to continue from. Choose an earlier one to return to a point before a problem occurred">Continue from</label><select id="runFrom" data-latest="' + esc(latest) + '">'
            + states.slice().reverse().map((t) => '<option value="' + esc(t) + '">' + esc(t) + (t === latest ? ' (latest)' : '') + '</option>').join('') + '</select></div>'
            + '<p class="small warnc" id="runFromNote" hidden></p>';
        }
        modal(h, [['Continue' + any, () => go(false)], ['Start fresh' + any, () => go(true)], ['Cancel']]);
        const pick = $('#runFrom'), note = $('#runFromNote');
        if (pick) pick.onchange = () => {
          const gone = states.filter((t) => +t > +pick.value);
          note.hidden = !gone.length;
          note.textContent = gone.length ? 'Continue deletes the later saved results: ' + gone.join(', ') + '. The monitors continue from ' + pick.value + '.' : '';
        };
      } else {
        modal(h, [['Run' + any, () => go(false)], ['Cancel']]);
      }
    } catch (e) { toast('Error: ' + e.message, 6000); }
  }

  // ---------------------------------------------------------------- monitor --
  function setView(view) {
    SV.view = view;
    monitor.hidden = view !== 'monitor' || S.mode !== 'solve';
    if (S.mode === 'solve') ctx.logPlace('solve.' + view);
    $$('button', bar).forEach((b) => b.classList.toggle('on', b.dataset.view === view));
    if (view === 'monitor') { drawMonitor(); poll(true); }
  }
  bar.innerHTML = '<button class="btn ghost on" data-view="boundaries">Boundaries</button><button class="btn ghost" data-view="monitor">Monitor</button>';
  $$('button', bar).forEach((b) => b.onclick = () => setView(b.dataset.view));
  monitor.innerHTML = '<div class="mon-head"><b>Run monitor</b> <span id="monState" class="small muted"></span><span class="spacer"></span><span class="mon-seg"><button class="btn ghost" data-plots="all" title="Show all plots on one page">All plots</button><button class="btn ghost" data-plots="one" title="Show one plot at full size, with a tab for each (click the title of a plot to enlarge it)">Single plot</button></span> <label id="monForceWindowLabel" class="small" title="Values during start-up are often many times larger than the converged ones. Scaled to the converged range: all samples are drawn and the axis fits the last half of the run.">History <select id="monForceWindow"><option value="focus">All samples, scaled to converged range</option><option value="0">All samples, full range</option><option value="half">Last half</option><option value="100">Last 100 samples</option></select></label> <button class="btn ghost" id="monExport" title="Export the complete monitor histories as CSV files; they are also written to the folder monitors of the case">Export CSV</button> <button class="btn ghost logtoggle" id="monOutput" title="Show or hide the solver output at the bottom; drag its upper edge to resize it">Solver output</button> <span id="monStats" class="small muted"></span></div>'
    + '<div id="monStages" class="small" hidden></div>'
    + '<div class="mon-tabs" role="tablist" aria-label="Plots" hidden></div>'
    + '<div class="mon-grid"><div class="chart" id="monRes"></div><div class="chart" id="monCont"></div><div class="chart" id="monForce"></div><div class="chart" id="monMoment"></div><div class="chart" id="monCoef"></div><div class="chart" id="monDragParts"></div><div class="chart" id="monSpin"></div><div class="chart" id="monBodyF"></div><div class="chart" id="monBodyM"></div><div class="chart" id="monTemp"></div><div class="chart" id="monHeat"></div><div class="chart" id="monFlow"></div><div class="chart" id="monPress"></div><div class="chart" id="monVolume"></div></div>';

  $('#monForceWindow').onchange = () => drawMonitor();
  $('#monOutput').onclick = () => ctx.toggleLog();

  // All plots on one page, or one that fills the window with a tab for each. drawMonitor hands its charts to plot();
  // showPlots() draws them once it is known which there are.
  const PLOTS = { single: false, id: null, list: [] };
  try { PLOTS.single = localStorage.getItem('tessera.singlePlot') === '1'; } catch (e) { /* no storage */ }
  const plot = (host, opts) => { PLOTS.list.push([host, opts]); };
  function showPlots() {
    const list = PLOTS.list.filter(([host]) => !host.hidden), tabs = monitor.querySelector('.mon-tabs');
    monitor.classList.toggle('single', PLOTS.single); tabs.hidden = !PLOTS.single;
    $$('[data-plots]', monitor).forEach((b) => b.classList.toggle('on', (b.dataset.plots === 'one') === PLOTS.single));
    $$('.mon-grid .chart', monitor).forEach((c) => c.classList.remove('picked'));
    if (!PLOTS.single) { for (const [host, opts] of list) lineChart(host, opts); return; }
    const picked = list.find(([host]) => host.id === PLOTS.id) || list[0];
    const names = list.map(([host, opts]) => host.id + '|' + opts.title).join('\n') + '>' + (picked ? picked[0].id : '');
    if (tabs.dataset.names !== names) {
      tabs.dataset.names = names;
      tabs.innerHTML = list.map(([host, opts]) => '<button class="btn ghost' + (host === picked[0] ? ' on' : '') + '" role="tab" aria-selected="' + (host === picked[0]) + '" data-plot="' + esc(host.id) + '">' + esc(opts.title) + '</button>').join('');
    }
    if (!picked) return;
    const [host, opts] = picked;
    host.classList.add('picked');
    // twice: the height of the title, the legend and the table is known once they are there
    lineChart(host, { ...opts, height: 160 });
    const rest = [...host.children].filter((c) => !c.classList.contains('chart-plot')).reduce((a, c) => a + c.offsetHeight, 0);
    lineChart(host, { ...opts, height: Math.max(160, host.clientHeight - rest - 24) });
  }
  function pickPlots(single, id) {
    PLOTS.single = single; if (id) PLOTS.id = id;
    try { localStorage.setItem('tessera.singlePlot', single ? '1' : '0'); } catch (e) { /* no storage */ }
    drawMonitor(); monitor.scrollTop = 0;
  }
  monitor.addEventListener('click', (ev) => {
    const mode = ev.target.closest('[data-plots]'), tab = ev.target.closest('[data-plot]'), title = ev.target.closest('.chart-title');
    if (mode) pickPlots(mode.dataset.plots === 'one');
    else if (tab) pickPlots(true, tab.dataset.plot);
    else if (title && !PLOTS.single) pickPlots(true, title.closest('.chart').id);
    else if (PLOTS.single && ev.target.closest('.chart-table summary')) setTimeout(drawMonitor, 0);     // (its table takes room from the plot)
  });
  // the window, the side panels or the solver output changed size
  let plotTimer = null, plotSize = '';
  new ResizeObserver(() => {
    const size = monitor.clientWidth + 'x' + (PLOTS.single ? monitor.clientHeight : 0);
    if (monitor.hidden || size === plotSize) return;
    plotSize = size; clearTimeout(plotTimer); plotTimer = setTimeout(drawMonitor, 60);
  }).observe(monitor);
  showPlots();
  $('#monExport').onclick = async () => {
    try {
      const r = await api('solve/monitors_csv', { case: S.case });
      if (!r.files.length) { toast('No monitor data yet'); return; }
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
    PLOTS.list = [];
    const steady = SV.state && SV.state.summary && SV.state.sections && SV.state.sections.flatMap((s) => s.fields).find((f) => f.path === 'physics.time');
    const iterating = steady ? steady.value !== 'transient' : SV.state && SV.state.keep ? SV.state.about.steady : true;
    const xLabel = iterating ? 'iteration' : 'time, s';
    $('#monState').textContent = (st.running ? 'running' : (savedOutputLabel(st) || (st.text || '').toLowerCase()))
      + (st.running && st.stage ? ' · ' + st.stage.number + ' of ' + st.stage.total + ': ' + st.stage.label : '')
      + (pr.steps ? ' · ' + pr.steps + ' steps' : '') + (pr.clock ? ' · ' + formatNumber(pr.clock) + ' s wall-clock time' : '');
    drawStages(st);
    const names = Object.keys(pr.residuals);
    // (the density-based solver's implicit step: its residual norms, each over its largest)
    const implicitRes = 'rhoU' in pr.residuals;
    plot($('#monRes'), { title: 'Residuals', note: implicitRes ? 'implicit step, normalised by the maximum' : 'initial residual of each step', log: true, xLabel,
      series: names.map((n, i) => ({ name: n, slot: slotsOf(names)[i], x: pr.time, y: pr.residuals[n] })), emptyText: 'No steps yet.' });
    const hasCo = pr.courant.some((v) => v !== null);
    if (pr.cfl) plot($('#monCont'), { title: 'Courant number (automatic)', note: 'applied in each implicit step', xLabel, series: [{ name: 'Courant', slot: 6, x: pr.time, y: pr.cfl }] });
    else if (hasCo) plot($('#monCont'), { title: 'Maximum Courant number', xLabel, series: [{ name: 'Courant', slot: 6, x: pr.time, y: pr.courant }]
      .concat(pr.interfaceCourant ? [{ name: 'interface', slot: 2, x: pr.time, y: pr.interfaceCourant }] : []) });
    else plot($('#monCont'), { title: 'Continuity error', note: 'sum of local errors', log: true, xLabel, series: [{ name: 'continuity', slot: 6, x: pr.time, y: pr.continuity }] });
    // a mesh one cell thick: what its numbers are for
    const slice = d.monitors.slice;
    const ofSlice = slice ? (slice.kind === 'round' ? '; a ' + formatNumber(slice.angle) + '° sector, full annulus × ' + formatNumber(slice.circle) : '; for a span of ' + formatNumber(slice.thickness) + ' m') : '';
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
      plot(hostF, { title: 'Force on ' + who, note: 'N' + ofSlice, xLabel, focus,
        series: [line('Fx', 0, g.time, g.Fx), line('Fy', 1, g.time, g.Fy), line('Fz', 2, g.time, g.Fz)] });
      plot(hostM, { title: 'Moment on ' + who, note: 'N m, about (' + about.map(formatNumber).join(', ') + ')', xLabel, focus,
        series: [line('Mx', 0, g.time, g.Mx), line('My', 1, g.time, g.My), line('Mz', 2, g.time, g.Mz)] });
    };
    if (f) {
      forceCharts($('#monForce'), $('#monMoment'), f, (f.patches || []).length > 3 ? 'the ' + f.patches.length + ' chosen walls' : (f.patches || []).join(', ') || 'the selected walls', f.origin || [0, 0, 0]);
      if (coef) {
        const reference = 'U = ' + formatNumber(f.referenceSpeed) + ' m/s, ρ = ' + formatNumber(f.density) + ' kg/m³, A = ' + formatNumber(f.referenceArea) + ' m²';
        plot($('#monCoef'), { title: 'Drag and lift coefficients', note: f.referenceIssue ? '' : reference, emptyText: f.referenceIssue, xLabel, focus,
          series: [line('Cd', 0, f.time, f.Cd), line('Cl', 1, f.time, f.Cl)] });
        if (parts.length) {
          const series = parts.map(([name, values], i) => line(name, i + 1, f.time, values));
          series.unshift(line('total Cd', 0, f.time, f.Cd));
          plot($('#monDragParts'), { title: 'Drag coefficient breakdown', xLabel, focus, series });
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
      plot(hosts['C_' + c.id], { title: c.name, note: [c.what, c.unit].filter(Boolean).join(', '), xLabel, focus,
        series: c.series.map((q, i) => line(q.name, i, q.time, q.y)) });
    }
    if (yp.length) {
      const series = [];
      yp.slice(0, 4).forEach((n, i) => {
        const g = d.monitors.yPlus[n];
        series.push({ name: n + ' average', slot: i, x: g.time, y: g.average }, { name: n + ' maximum', slot: i + 4, x: g.time, y: g.max });
      });
      plot(hosts.yPlus, { title: 'Wall y+', note: 'at each saved result' + (yp.length > 4 ? '; first 4 walls of ' + yp.length : ''), xLabel, log: true, series });
    }
    // a moving body: the force along its own axes and the moment about its centre (they turn with it)
    const ba = d.monitors.bodyAxes;
    $('#monBodyF').hidden = !ba; $('#monBodyM').hidden = !ba;
    if (ba) {
      plot($('#monBodyF'), { title: 'Force in body-fixed axes', note: 'N; ' + ba.axes + ', rotating with the body', xLabel,
        series: [{ name: 'x', slot: 0, x: ba.time, y: ba.Fx }, { name: 'y', slot: 1, x: ba.time, y: ba.Fy }, { name: 'z', slot: 2, x: ba.time, y: ba.Fz }] });
      plot($('#monBodyM'), { title: 'Moment about the ' + ba.about + ', body-fixed axes', note: 'N m', xLabel,
        series: [{ name: 'x', slot: 0, x: ba.time, y: ba.Mx }, { name: 'y', slot: 1, x: ba.time, y: ba.My }, { name: 'z', slot: 2, x: ba.time, y: ba.Mz }] });
    }
    // a body driven by the flow: its speed (the size of the angular velocity, signed by its largest component)
    const spin = pr.spin;
    $('#monSpin').hidden = !spin;
    if (spin) {
      const rpm = spin.map((w) => { if (!w) return null; const k = [0, 1, 2].reduce((a, i) => (Math.abs(w[i]) > Math.abs(w[a]) ? i : a), 0);
        return Math.sign(w[k]) * Math.hypot(w[0], w[1], w[2]) * 30 / Math.PI; });
      plot($('#monSpin'), { title: 'Rotational speed of the body', note: 'rpm', xLabel, series: [{ name: 'speed', slot: 0, x: pr.time, y: rpm }] });
    }
    // conjugate heat transfer: temperatures of the solids and the shared walls, heat through those walls
    const temps = Object.keys(d.monitors.temperatures || {});
    $('#monTemp').hidden = !temps.length;
    if (temps.length) {
      plot($('#monTemp'), { title: 'Mean temperature', note: 'K', xLabel,
        series: temps.slice(0, 8).map((n, i) => ({ name: n, slot: i, x: d.monitors.temperatures[n].time, y: d.monitors.temperatures[n].T })) });
    }
    const heats = Object.keys(d.monitors.heat || {});
    $('#monHeat').hidden = !heats.length;
    if (heats.length) {
      plot($('#monHeat'), { title: temps.length ? 'Heat transfer rate through the coupled walls' : 'Wall heat transfer rate', note: 'W, positive into the fluid', xLabel,
        series: heats.slice(0, 8).map((n, i) => ({ name: n, slot: i, x: d.monitors.heat[n].time, y: d.monitors.heat[n].Q })) });
    }
    const flows = Object.keys(d.monitors.flows || {});
    $('#monFlow').hidden = !flows.length;
    if (flows.length) {
      plot($('#monFlow'), { title: 'Mass flow rate at open boundaries', note: 'kg/s, positive: outflow' + ofSlice, xLabel,
        series: flows.slice(0, 8).map((n, i) => ({ name: n, slot: i, x: d.monitors.flows[n].time, y: d.monitors.flows[n].massFlow })) });
    }
    const press = Object.keys(d.monitors.pressures || {});
    $('#monPress').hidden = !press.length;
    if (press.length) {
      plot($('#monPress'), { title: 'Average pressure', note: 'Pa', xLabel,
        series: press.slice(0, 8).map((n, i) => ({ name: n, slot: i, x: d.monitors.pressures[n].time, y: d.monitors.pressures[n].p })) });
    }
    // two fluids: the volume of fluid 1 in the domain (constant in a closed box)
    const vol = d.monitors.volume;
    $('#monVolume').hidden = !vol;
    if (vol) {
      plot($('#monVolume'), { title: 'Volume of ' + vol.fluid + ' in the domain', note: 'm3' + (vol.change !== null && vol.change !== undefined ? '; change since start ' + formatNumber(vol.change) + ' %' : ''), xLabel,
        series: [{ name: vol.fluid, slot: 0, x: vol.time, y: vol.volume }] });
    }
    const b = d.monitors.balance;
    $('#monStats').textContent = b ? 'mass flow in ' + formatNumber(b.in) + ' kg/s, out ' + formatNumber(b.out) + ' kg/s' + (b.percent !== null ? ', imbalance ' + formatNumber(b.percent) + ' %' : '') : '';
    showPlots();
  }

  // a run in stages (a staged start, a sweep): one row per stage, finished ones from .solver/stages.json
  function drawStages(st) {
    const host = $('#monStages');
    const rec = st && st.stageRecord;
    host.hidden = !rec;
    if (!rec) return;
    const rows = rec.rows || [];
    const done = new Set(rows.map((r) => r.index));
    const cur = st.running && st.stage ? st.stage.number : null;
    const flow = (r) => {
      const v = Object.values(r.massFlow || {});
      return v.length ? formatNumber(-v.filter((x) => x < 0).reduce((s, x) => s + x, 0)) : '';
    };
    const perf = (r) => {
      const p = r.performance;
      if (!p) return r.performanceError ? '<span class="muted" title="' + esc(r.performanceError) + '">–</span>' : '';
      const keys = ['pressureRatio', 'totalPressureRatio', 'efficiency', 'isentropicEfficiency'].filter((k) => typeof p[k] === 'number');
      return keys.length ? keys.map((k) => esc(k) + ' ' + formatNumber(p[k])).join(', ') : '<span class="muted">recorded</span>';
    };
    let h = '<table class="small"><tr><th></th><th>stage</th><th>iterations</th><th>result</th><th>converged</th><th>mass flow in, kg/s</th><th>performance</th></tr>';
    for (const s of rec.plan || []) {
      const r = rows.find((x) => x.index === s.index);
      const state = r ? (r.failed ? '<span class="bad">failed</span>' : (r.stopped ? 'stopped' : '&#10003;')) : (s.index === cur ? '<span class="warnc">running</span>' : '');
      h += '<tr><td>' + state + '</td><td>' + esc(s.label) + '</td><td>' + (r ? r.iterations : '') + ' / ' + s.iterations + (s.steady ? ' or steady' : '') + '</td><td>'
        + (r && r.time ? esc(r.time) : '') + '</td><td>' + (r ? (r.converged ? 'yes' : 'no') : '') + '</td><td>' + (r ? flow(r) : '') + '</td><td>' + (r ? perf(r) : '') + '</td></tr>';
    }
    host.innerHTML = '<b>Stages</b> <span class="muted">' + done.size + ' of ' + (rec.plan || []).length + ' completed; recorded in .solver/stages.json</span>' + h + '</table>';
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
    caseChanged() { FILES.caseChanged(); SV.state = null; SV.last = null; SV.selected.clear(); SV.openPatches.clear(); SV.loadedCase = null; groups.solve.clear(); SV.patches.clear(); if (S.mode === 'solve') refresh(); },
    contextMenu,
    tutorial: () => FILES.tutorialDialog(),
    themeChanged() { recolour(); if (!monitor.hidden) drawMonitor(); },
    lastSliding: () => SV.lastSliding || null,
    lastSolid: () => SV.lastSolid || null,
  };
}
