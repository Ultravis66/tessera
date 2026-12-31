// SPDX-License-Identifier: GPL-3.0-or-later
// Results tab, "Turbomachinery": pictures drawn by the server (tools/post/turbo.py, matplotlib) from the solved case:
// blade-to-blade surfaces at span fractions, the meridional (pitch-averaged) view, spanwise profiles at an axial
// station, the performance numbers and the speed line of a staged run; and the 3D view repeated round the axis.
// The hub, casing, blade, inflow and outflow patches are guessed (solver roles, names, geometry) and confirmed here
// (kept in system/turboPost.json).
export function init(ctx, getTime) {
  const { $, $$, esc, api, post, toast, modal, S } = ctx;
  const T = {
    case: null, time: null, setup: null, quantities: [], stages: null, error: null, loading: false, editing: false,
    view: 'b2b', perf: null, busy: false, img: null, csv: null, drawn: null, note: '',
    o: {
      b2b: { spans: '10 50 90', quantity: 'MaRel', passages: 3, contours: '', edges: false, range: '', xrange: '', yrange: '', xaxis: 'a' },
      meridional: { quantities: 'MaRel p', weight: 'area', xrange: '' },
      profiles: { station: '', inflow: '', reference: '', referenceLabel: '', label: '', band: '' },
      speedline: { reference: '', rows: '', referenceLabel: '', label: '', recompute: false },
      section: { where: 'tip', at: '', quantity: 'mesh', arrows: false, edges: false, range: '', across: '', radius: '' },
      tipleakage: { count: 90, references: '18 vortex core measured by laser, about 18° (Chima, NASA TM-107216); 16.7 Chen\'s model, 16.7°' },
      planes: { stations: '', quantity: 'loss', range: '', sectors: 1 },
    },
    common: { title: '', note: '', name: '' },
    repeat: 1,
  };
  const VIEWS = [['b2b', 'Blade-to-blade'], ['meridional', 'Meridional average'], ['profiles', 'Spanwise profiles'], ['speedline', 'Performance map'],
    ['section', 'Blade section'], ['tipleakage', 'Tip leakage'], ['planes', 'Axial planes']];
  const nums = (s) => String(s || '').split(/[\s,;]+/).filter((x) => x).map(Number).filter((x) => Number.isFinite(x));
  const fmt = (x, d = 4) => (x === null || x === undefined || !Number.isFinite(+x)) ? '–' : (+x).toPrecision(d);

  async function load(host) {
    const time = getTime();
    if (T.loading || (T.case === S.case && T.time === time && (T.setup || T.error))) return;
    T.loading = true; T.error = null;
    try {
      const d = await api('results/turbo_setup', { case: S.case, time: time || '' });
      T.case = S.case; T.time = time; T.setup = d.setup; T.quantities = d.quantities || []; T.stages = d.stages || null;
    } catch (e) { T.case = S.case; T.time = time; T.error = e.message; }
    T.loading = false;
    render(host);
  }
  function caseChanged() {
    Object.assign(T, { case: null, setup: null, error: null, perf: null, img: null, csv: null, drawn: null, editing: false, note: '' });
  }
  function patchPicker(key, all, chosen) {
    return `<div class="tpatch" data-key="${key}">` + all.map((p) => `<label class="check small"><input type="checkbox" value="${esc(p)}"${chosen.includes(p) ? ' checked' : ''}> ${esc(p)}</label>`).join(' ') + '</div>';
  }
  function setupHtml() {
    const s = T.setup;
    if (!s) return '';
    const list = (k) => (s[k] || []).length ? (s[k] || []).map(esc).join(', ') : '<span class="bad">none</span>';
    if (!T.editing) {
      return `<p class="small">${s.rotating ? 'Rotational speed ' + fmt(s.rpm, 6) + ' rpm about (' + s.axis.map((x) => fmt(x, 3)).join(', ') + ')' : 'Stationary'}
        · sector ${fmt(s.sectorAngle, 4)}° (${s.sectors} per full annulus) · ${(s.blades || []).length ? (s.bladeCount || '?') + ' blades' : 'no blades found'}</p>
        <p class="small">Hub: ${list('hub')} · casing: ${list('casing')}<br>Blades: ${list('blades')}<br>Inflow: ${list('inflow')} · outflow: ${list('outflow')}</p>
        <div class="row buttons"><button class="btn ghost" id="tuEdit">Edit…</button>
        <span class="muted small">${(s.saved || []).length ? 'confirmed: ' + s.saved.map(esc).join(', ') : 'detected from the setup, names and geometry: please verify'}</span></div>`;
    }
    const all = s.walls ? [...new Set([...(s.patches || []), ...s.walls])] : (s.patches || []);
    return ['hub', 'casing', 'blades', 'inflow', 'outflow'].map((k) => `<div class="subhead">${k}</div>` + patchPicker(k, all, s[k] || [])).join('')
      + `<div class="row"><label>Sector (°)</label><input type="number" id="tuSector" step="any" value="${esc(s.sectorAngle)}"></div>
         <div class="row"><label>Blades</label><input type="number" id="tuBlades" step="1" value="${esc(s.bladeCount || '')}" title="Number of blades on the full annulus"></div>
         <div class="row"><label>Axial flow direction</label><input id="tuAxial" value="${esc((s.axialDirection || []).map((x) => fmt(x, 4)).join(', '))}" title="Axial direction of the main flow (x, y, z)"></div>
         <div class="row"><label>Stations (m)</label><input id="tuStations" value="${esc([s.inflowStation, s.outflowStation].map((x) => (x === undefined || x === null ? '' : x)).join(' ').trim())}" placeholder="inflow outflow (axial positions; empty: by the patches)" title="axial positions of the performance stations, inflow then outflow"></div>
         <div class="row"><label>Station thickness (m)</label><input id="tuSlab" value="${esc(s.slab || '')}" placeholder="auto (two cells)" title="Axial thickness of the averaging stations"></div>
         <div class="row buttons"><button class="btn primary" id="tuSave">Save</button><button class="btn ghost" id="tuGuess">Reset to detected</button><button class="btn ghost" id="tuCancel">Cancel</button></div>`;
  }
  function optionsHtml() {
    const o = T.o[T.view];
    const q = T.quantities;
    const qsel = (id, cur, mesh) => `<select id="${id}">${mesh ? `<option value="mesh"${cur === 'mesh' ? ' selected' : ''}>mesh (edges only)</option>` : ''}`
      + q.map((x) => `<option value="${esc(x.id)}"${x.id === cur ? ' selected' : ''}>${esc(x.label || x.id)}${x.group ? ' · ' + esc(x.group) : ''}</option>`).join('') + '</select>';
    if (T.view === 'b2b') {
      return `<div class="row"><label>Span (%)</label><input id="tuSpans" value="${esc(o.spans)}" title="one or more span positions between hub (0) and casing (100)"></div>
        <div class="row"><label>Colour by</label>${qsel('tuQ', o.quantity, true)}</div>
        <div class="row"><label>Passages</label><input type="number" id="tuPass" min="1" max="12" value="${esc(o.passages)}"></div>
        <div class="row"><label>Contours</label><input id="tuLevels" value="${esc(o.contours)}" placeholder="12, or step 5" title="Number of contour lines, or 'step 0.05' for a fixed interval (pressure in kPa)"></div>
        <div class="row"><label>Range</label><input id="tuRange" value="${esc(o.range)}" placeholder="auto" title="Minimum and maximum of the colour scale"></div>
        <div class="row"><label>Axial range</label><input id="tuX" value="${esc(o.xrange)}" placeholder="auto" title="mm (or m for a large machine), as on the axis of the plot"></div>
        <div class="row"><label>Circumferential range</label><input id="tuY" value="${esc(o.yrange)}" placeholder="auto" title="Circumferential range r·θ (mm), as on the vertical axis of the plot, for example to zoom in on the leading edge"></div>
        <div class="row"><label>Vectors</label><input type="checkbox" id="tuArr"${o.arrows ? ' checked' : ''} title="Relative velocity in the surface">
          <input id="tuOut" value="${esc(o.outline || '')}" placeholder="blade outline at span (%)" title="White outline of the blade at this span, for example 99 for a surface in the tip gap" style="width:11em"></div>
        <div class="row"><label>Mesh edges</label><input type="checkbox" id="tuEdges"${o.edges ? ' checked' : ''}>
          <select id="tuXaxis" title="Horizontal axis"><option value="a"${o.xaxis === 'a' ? ' selected' : ''}>axial position</option><option value="m"${o.xaxis === 'm' ? ' selected' : ''}>meridional distance</option></select></div>`;
    }
    if (T.view === 'meridional') {
      return `<div class="row"><label>Quantities</label><input id="tuMq" value="${esc(o.quantities)}" title="names, e.g. MaRel p pTotal entropy"></div>
        <div class="row"><label>Averaging weight</label><select id="tuW"><option value="area"${o.weight !== 'mass' ? ' selected' : ''}>volume</option><option value="mass"${o.weight === 'mass' ? ' selected' : ''}>mass flow</option></select></div>
        <div class="row"><label>Axial range</label><input id="tuX" value="${esc(o.xrange)}" placeholder="whole domain"></div>
        <p class="muted small">Names: ${T.quantities.map((x) => esc(x.id)).join(', ')}</p>`;
    }
    if (T.view === 'profiles') {
      return `<div class="row"><label>Station (m)</label><input id="tuSt" value="${esc(o.station)}" placeholder="outflow station" title="axial position of the profiles"></div>
        <div class="row"><label>Reference station (m)</label><input id="tuIn" value="${esc(o.inflow)}" placeholder="inflow station" title="Axial position of the reference for the ratios"></div>
        <div class="row"><label>Reference</label><input id="tuRef" class="grow" value="${esc(o.reference)}" placeholder="path of a CSV or FILE.xlsx#sheet#table (optional)" title="CSV columns: span (% or 0-1), total_pressure_ratio, total_temperature_ratio, efficiency, flow_angle; or a table in a spreadsheet: data.xlsx#sheet#heading above the table"></div>
        <div class="row"><label>Reference label</label><input id="tuRefL" class="grow" value="${esc(o.referenceLabel)}" placeholder="the file's name"></div>
        <div class="row"><label>CFD label</label><input id="tuLab" class="grow" value="${esc(o.label)}" placeholder="computed"></div>
        <div class="row"><label>Highlight span (%)</label><input id="tuBand" value="${esc(o.band)}" placeholder="e.g. 90 100" title="Span range to highlight, for example the outer 10 %"></div>`;
    }
    if (T.view === 'section') {
      return `<div class="row"><label>Location</label><select id="tuWh"><option value="tip"${o.where === 'tip' ? ' selected' : ''}>blade tip gap</option><option value="hub"${o.where === 'hub' ? ' selected' : ''}>blade root</option><option value="mid"${o.where === 'mid' ? ' selected' : ''}>mid-span</option></select></div>
        <div class="row"><label>Axial position (m)</label><input id="tuAt" value="${esc(o.at)}" placeholder="mid-chord" title="Axial position of the section plane"></div>
        <div class="row"><label>Show</label>${qsel('tuQ', o.quantity, true).replace('</select>', `<option value="Wacross"${o.quantity === 'Wacross' ? ' selected' : ''}>relative velocity normal to the blade</option></select>`)}</div>
        <div class="row"><label>Vectors</label><input type="checkbox" id="tuArr"${o.arrows ? ' checked' : ''} title="in-plane relative velocity"><label class="check small"><input type="checkbox" id="tuEdges"${o.edges ? ' checked' : ''}> show mesh edges</label></div>
        <div class="row"><label>Range</label><input id="tuRange" value="${esc(o.range)}" placeholder="auto"></div>
        <div class="row"><label>Width (mm)</label><input id="tuAc" value="${esc(o.across)}" placeholder="-5 5" title="Range normal to the blade"></div>
        <div class="row"><label>Radius (mm)</label><input id="tuRad" value="${esc(o.radius)}" placeholder="near the casing or hub" title="Radial range"></div>`;
    }
    if (T.view === 'tipleakage') {
      return `<div class="row"><label>Streamlines</label><input type="number" id="tuCount" min="4" max="400" value="${esc(o.count)}"></div>
        <div class="row"><label>Reference angles</label><input id="tuRefA" class="grow" value="${esc(o.references)}" title="angle and label, separated by ;"></div>
        <p class="muted small">Streamlines of the relative velocity seeded in the tip gap of one blade (40 % and 70 % of the gap height), with the mean leakage path from the leading part of the tip and its angle to the blade.</p>`;
    }
    if (T.view === 'planes') {
      return `<div class="row"><label>Axial positions (m)</label><input id="tuSts" value="${esc(o.stations)}" placeholder="inflow and outflow stations" title="up to four planes"></div>
        <div class="row"><label>Colour by</label>${qsel('tuQ', o.quantity, false)}</div>
        <div class="row"><label>Range</label><input id="tuRange" value="${esc(o.range)}" placeholder="auto"></div>
        <div class="row"><label>Sectors</label><input type="number" id="tuSecs" min="1" max="36" value="${esc(o.sectors)}"></div>`;
    }
    const n = T.stages && T.stages.rows ? T.stages.rows.length : 0;
    return `<p class="small muted">${n ? n + ' operating points in ' + esc(T.stages.file || '') : 'No operating points recorded yet (they are recorded by a run with a back-pressure sweep).'}</p>
      <div class="row"><label>Operating points file</label><input id="tuRows" class="grow" value="${esc(o.rows)}" placeholder="from the run (default)"></div>
      <div class="row"><label>Reference</label><input id="tuRef" class="grow" value="${esc(o.reference)}" placeholder="path of a CSV (optional)" title="columns: mass flow, total pressure ratio, efficiency"></div>
      <div class="row"><label>Reference label</label><input id="tuRefL" class="grow" value="${esc(o.referenceLabel)}" placeholder="the file's name"></div>
      <div class="row"><label>CFD label</label><input id="tuLab" class="grow" value="${esc(o.label)}" placeholder="computed"></div>
      <div class="row"><label>Recompute</label><input type="checkbox" id="tuRec"${o.recompute ? ' checked' : ''} title="Recompute the operating points from the saved fields at the current stations"></div>`;
  }
  function commonHtml() {
    const c = T.common;
    return `<div class="row"><label>Title</label><input id="tuTitle" class="grow" value="${esc(c.title)}" placeholder="automatic (\\n: new line; a space: none)"></div>
      <div class="row"><label>Note</label><input id="tuNote" class="grow" value="${esc(c.note)}" placeholder="a note in the corner (optional)"></div>
      <div class="row"><label>Save as</label><input id="tuName" class="grow" value="${esc(c.name)}" placeholder="file name in pictures/ (automatic)"></div>`;
  }
  function readCommon(opts) {
    const v = (id) => ($('#' + id) ? $('#' + id).value : '');
    if ($('#tuTitle')) Object.assign(T.common, { title: v('tuTitle'), note: v('tuNote').trim(), name: v('tuName').trim() });
    if (T.common.title) opts.title = T.common.title.trim() ? T.common.title.trim() : '';
    if (T.common.note && ['b2b', 'section'].includes(T.view)) opts.note = T.common.note;
    return opts;
  }
  function readOptions() {
    const o = T.o[T.view], v = (id) => ($('#' + id) ? $('#' + id).value.trim() : '');
    if (T.view === 'b2b') {
      Object.assign(o, { spans: v('tuSpans'), quantity: v('tuQ'), passages: +v('tuPass') || 1, contours: v('tuLevels'), range: v('tuRange'),
        xrange: v('tuX'), yrange: v('tuY'), edges: $('#tuEdges').checked, arrows: $('#tuArr').checked, outline: v('tuOut'), xaxis: v('tuXaxis') || 'a' });
      const opts = { spans: nums(o.spans).map((x) => (x > 1 ? x / 100 : x)), quantity: o.quantity, passages: o.passages, edges: o.edges, xaxis: o.xaxis };
      if (o.arrows) opts.arrows = true;
      if (nums(o.outline).length) opts.outline = nums(o.outline)[0] > 1 ? nums(o.outline)[0] / 100 : nums(o.outline)[0];
      const step = /step\s*([\d.eE+-]+)/.exec(o.contours);
      if (step) opts.levels = { step: +step[1] }; else if (nums(o.contours).length) opts.levels = nums(o.contours)[0];
      if (nums(o.range).length === 2) opts.range = nums(o.range);
      if (nums(o.xrange).length === 2) opts.xrange = nums(o.xrange);
      if (nums(o.yrange).length === 2) opts.yrange = nums(o.yrange);
      return opts;
    }
    if (T.view === 'section') {
      Object.assign(o, { where: v('tuWh'), at: v('tuAt'), quantity: v('tuQ'), arrows: $('#tuArr').checked, edges: $('#tuEdges').checked,
        range: v('tuRange'), across: v('tuAc'), radius: v('tuRad') });
      const opts = { where: o.where, quantity: o.quantity, arrows: o.arrows, edges: o.edges };
      if (nums(o.at).length) opts.at = nums(o.at)[0];
      if (nums(o.range).length === 2) opts.range = nums(o.range);
      if (nums(o.across).length === 2) opts.across = nums(o.across);
      if (nums(o.radius).length === 2) opts.radius = nums(o.radius);
      return opts;
    }
    if (T.view === 'tipleakage') {
      Object.assign(o, { count: +v('tuCount') || 90, references: v('tuRefA') });
      const refs = o.references.split(';').map((x) => x.trim()).filter((x) => x).map((x) => {
        const m = /^([-\d.eE+]+)\s*(.*)$/.exec(x); return m ? [+m[1], m[2] || m[1] + '°'] : null;
      }).filter((x) => x);
      return { count: o.count, references: refs };
    }
    if (T.view === 'planes') {
      Object.assign(o, { stations: v('tuSts'), quantity: v('tuQ'), range: v('tuRange'), sectors: +v('tuSecs') || 1 });
      const opts = { quantity: o.quantity, sectors: o.sectors };
      if (nums(o.stations).length) opts.stations = nums(o.stations);
      if (nums(o.range).length === 2) opts.range = nums(o.range);
      return opts;
    }
    if (T.view === 'meridional') {
      Object.assign(o, { quantities: v('tuMq'), weight: v('tuW'), xrange: v('tuX') });
      const opts = { quantities: o.quantities.split(/[\s,;]+/).filter((x) => x), weight: o.weight };
      if (nums(o.xrange).length === 2) opts.xrange = nums(o.xrange);
      return opts;
    }
    if (T.view === 'profiles') {
      Object.assign(o, { station: v('tuSt'), inflow: v('tuIn'), reference: v('tuRef'), referenceLabel: v('tuRefL'), label: v('tuLab'), band: v('tuBand') });
      const opts = {};
      if (nums(o.station).length) opts.station = nums(o.station)[0];
      if (nums(o.inflow).length) opts.inflow = nums(o.inflow)[0];
      if (o.reference) opts.reference = o.reference;
      if (o.referenceLabel) opts.referenceLabel = o.referenceLabel;
      if (o.label) opts.label = o.label;
      if (nums(o.band).length === 2) opts.band = nums(o.band);
      return opts;
    }
    Object.assign(o, { reference: v('tuRef'), rows: v('tuRows'), referenceLabel: v('tuRefL'), label: v('tuLab'), recompute: !!($('#tuRec') && $('#tuRec').checked) });
    return { ...(o.reference ? { reference: o.reference } : {}), ...(o.rows ? { rows: o.rows } : {}),
      ...(o.referenceLabel ? { referenceLabel: o.referenceLabel } : {}), ...(o.label ? { label: o.label } : {}), ...(o.recompute ? { recompute: true } : {}) };
  }
  function perfHtml() {
    const p = T.perf;
    if (!p) return '';
    return `<table class="small tperf"><tr><td>mass flow rate (full annulus)</td><td>${fmt(p.massFlow, 5)} kg/s</td></tr>
      <tr><td>total-pressure ratio</td><td>${fmt(p.totalPressureRatio, 5)}</td></tr>
      <tr><td>total-temperature ratio</td><td>${fmt(p.totalTemperatureRatio, 5)}</td></tr>
      <tr><td>adiabatic efficiency</td><td>${fmt(p.efficiency, 4)}</td></tr>
      <tr><td>outflow / inflow mass flow ratio</td><td>${fmt(p.imbalance !== undefined ? 1 + p.imbalance : null, 4)}</td></tr></table>
      <p class="muted small">Stations at ${Object.entries(p.stations || {}).map(([n, s]) => esc(n) + ' ' + fmt(s.axial, 4) + ' m').join(', ')}; ${esc(p.weighting || '')}; time ${esc(p.time)}.</p>`;
  }
  function render(host) {
    if (!host || !host.isConnected) host = document.getElementById('resTurbo');     // (the Results panel may have been drawn again meanwhile)
    if (!host) return;
    if (!S.case) { host.innerHTML = ''; return; }
    if (T.case !== S.case || T.time !== getTime()) { host.innerHTML = '<p class="muted small">Loading…</p>'; load(host); return; }
    if (T.error) {
      host.innerHTML = `<p class="small bad">${esc(T.error)}</p><div class="row buttons"><button class="btn ghost" id="tuRetry">Refresh</button></div>`;
      $('#tuRetry').onclick = () => { T.case = null; render(host); };
      return;
    }
    host.innerHTML = '<p class="small muted">For axial machines with a hub and a casing: compressors, turbines, fans and stationary cascades. The ratios and the efficiency need a compressible gas.</p><div class="subhead">Machine</div>' + setupHtml()
      + '<div class="subhead">Performance</div><div class="row buttons"><button class="btn" id="tuPerf">Compute</button>'
      + '<button class="btn ghost" id="tuPerfSave" title="data as JSON in <case>/pictures/">Save to case</button></div>' + perfHtml()
      + '<div class="subhead">Plots</div><div class="row"><span class="seg" id="tuView">'
      + VIEWS.map(([k, l]) => `<button data-v="${k}" class="${k === T.view ? 'active' : ''}">${l}</button>`).join('') + '</span></div>'
      + optionsHtml() + commonHtml()
      + `<div class="row buttons"><button class="btn primary" id="tuDraw"${T.busy ? ' disabled' : ''}>${T.busy ? 'Plotting…' : 'Plot'}</button>
         <button class="btn ghost" id="tuPng"${T.img ? '' : ' disabled'}>Save PNG</button><button class="btn ghost" id="tuCsv"${T.csv ? '' : ' disabled'}>Save CSV</button>
         <button class="btn ghost" id="tuSaveCase"${T.img ? '' : ' disabled'} title="PNG and CSV into <case>/pictures/">Save to case</button></div>`
      + (T.note ? `<p class="small muted">${esc(T.note)}</p>` : '')
      + (T.img ? `<img id="tuImg" src="data:image/png;base64,${T.img}" style="width:100%;cursor:zoom-in;background:#fff;border-radius:4px" title="Click to enlarge">` : '')
      + `<div class="subhead">3D view</div><div class="row"><label>Repeat sector</label><input type="number" id="tuRepeat" min="1" max="360" value="${T.repeat}" style="width:5em" title="Number of sector copies about the axis (1: the sector only)">
         <button class="btn ghost" id="tuWheel">Full annulus</button><button class="btn ghost" id="tuOne">Off</button></div>`;
    bind(host);
  }
  async function draw(host, save) {
    const opts = readCommon(readOptions());
    const time = getTime();
    if (T.view !== 'speedline' && time) opts.time = time;
    T.busy = true; render(host);
    const t0 = performance.now();
    try {
      const d = await post('results/turbo', { case: S.case, view: T.view, options: opts, save: save || null });
      T.img = d.png || null; T.csv = d.csv || null; T.drawn = { view: T.view, opts };
      T.note = (save && d.saved ? 'Saved: ' + Object.values(d.saved).join(', ') + ' · ' : '') + 'plotted in ' + ((performance.now() - t0) / 1000).toFixed(1) + ' s';
      if (save && d.saved) toast('Saved: ' + Object.values(d.saved).join(', '), 10000);
    } catch (e) { T.note = ''; toast('Error: ' + e.message, 10000); }
    T.busy = false; render(host);
  }
  function nameOf() {
    const d = T.drawn || { view: T.view, opts: {} };
    if (T.common.name) return T.common.name.replace(/\.(png|csv)$/i, '');
    if (d.view === 'section') return 'section_' + (d.opts.where || 'tip') + '_' + (d.opts.quantity || 'mesh');
    if (d.view === 'tipleakage') return 'tip_leakage_paths';
    if (d.view === 'planes') return 'planes_' + (d.opts.quantity || 'loss');
    if (d.view === 'b2b') return 'b2b_' + (d.opts.quantity || 'MaRel') + '_' + (d.opts.spans || [0.5]).map((s) => Math.round(100 * s)).join('_');
    if (d.view === 'meridional') return 'meridional_' + (d.opts.quantities || []).join('_');
    if (d.view === 'profiles') return 'profiles_' + (d.opts.station !== undefined ? Math.round(d.opts.station * 1e4) / 10 + 'mm' : 'outflow');
    return 'speedline';
  }
  function download(href, name) { const a = document.createElement('a'); a.href = href; a.download = name; a.click(); }
  function bind(host) {
    const s = T.setup;
    if ($('#tuEdit')) $('#tuEdit').onclick = () => { T.editing = true; render(host); };
    if ($('#tuCancel')) $('#tuCancel').onclick = () => { T.editing = false; render(host); };
    if ($('#tuGuess')) $('#tuGuess').onclick = async () => {
      try {
        const vals = Object.fromEntries(['hub', 'casing', 'blades', 'inflow', 'outflow', 'sectorAngle', 'bladeCount', 'axialDirection'].map((k) => [k, null]));
        T.setup = (await post('results/turbo_setup', { case: S.case, values: vals })).setup; T.editing = false; T.perf = null; render(host);
      } catch (e) { toast('Error: ' + e.message, 8000); }
    };
    if ($('#tuSave')) $('#tuSave').onclick = async () => {
      const vals = {};
      $$('.tpatch', host).forEach((d) => { vals[d.dataset.key] = $$('input:checked', d).map((i) => i.value); });
      const sec = +$('#tuSector').value, nb = Math.round(+$('#tuBlades').value), ax = nums($('#tuAxial').value);
      if (sec > 0 && Math.abs(sec - s.sectorAngle) > 1e-9) vals.sectorAngle = sec;
      if (nb > 0 && nb !== s.bladeCount) vals.bladeCount = nb;
      if (ax.length === 3 && ax.some((x, i) => Math.abs(x - s.axialDirection[i]) > 1e-4)) vals.axialDirection = ax;
      const stn = nums($('#tuStations').value), slab = +$('#tuSlab').value;
      vals.inflowStation = stn.length === 2 ? stn[0] : null; vals.outflowStation = stn.length === 2 ? stn[1] : null;
      vals.slab = slab > 0 ? slab : null;
      try { T.setup = (await post('results/turbo_setup', { case: S.case, values: vals })).setup; T.editing = false; T.perf = null; render(host); } catch (e) { toast('Error: ' + e.message, 8000); }
    };
    $('#tuPerf').onclick = async () => {
      $('#tuPerf').disabled = true; $('#tuPerf').textContent = 'Computing…';
      try { T.perf = await post('results/turbo', { case: S.case, view: 'performance', options: { time: getTime() } }); } catch (e) { toast('Error: ' + e.message, 8000); }
      render(host);
    };
    $('#tuPerfSave').onclick = async () => {
      try {
        T.perf = await post('results/turbo', { case: S.case, view: 'performance', options: { time: getTime() }, save: 'performance_' + (getTime() || 'latest') });
        toast('Saved: ' + Object.values(T.perf.saved || {}).join(', '), 8000);
      } catch (e) { toast('Error: ' + e.message, 8000); }
      render(host);
    };
    $$('#tuView button', host).forEach((b) => b.onclick = () => { readCommon(readOptions()); T.view = b.dataset.v; render(host); });
    $('#tuDraw').onclick = () => draw(host, null);
    $('#tuSaveCase').onclick = () => { readCommon({}); draw(host, nameOf()); };
    $('#tuPng').onclick = () => T.img && download('data:image/png;base64,' + T.img, nameOf() + '.png');
    $('#tuCsv').onclick = () => {
      if (!T.csv) return;
      const u = URL.createObjectURL(new Blob([T.csv], { type: 'text/csv' })); download(u, nameOf() + '.csv'); setTimeout(() => URL.revokeObjectURL(u), 60000);
    };
    if ($('#tuImg')) $('#tuImg').onclick = () => modal(`<img src="data:image/png;base64,${T.img}" style="max-width:min(92vw,1600px);max-height:80vh;background:#fff">`, [['Close', null]]);
    const rep = (n) => {
      T.repeat = n; if ($('#tuRepeat')) $('#tuRepeat').value = n;
      if (ctx.picture) ctx.picture.repeat(n, s).catch((e) => toast('Error: ' + e.message, 6000));
    };
    $('#tuRepeat').onchange = () => rep(Math.max(1, Math.round(+$('#tuRepeat').value || 1)));
    $('#tuWheel').onclick = () => rep(s.sectors || 1);
    $('#tuOne').onclick = () => rep(1);
  }
  return { render, caseChanged, state: T };
}
