// SPDX-License-Identifier: GPL-3.0-or-later
// Results tab, "Propeller": open-water performance (tools/post/propeller.py, drawn by the server). The settings
// (diameter, density, speed, rpm, axis; each taken from the setup unless given, kept in system/propellerPost.json),
// J, KT, 10KQ and eta0 of the result shown (the mean over the last revolution of a transient run, over the last tenth
// of a steady one), thrust and torque against time with a running mean over one revolution, and the open-water curve
// of the recorded points of a sweep of the inlet speed against a reference, with the differences.
export function init(ctx, getTime) {
  const { $, $$, esc, api, post, toast, modal, S } = ctx;
  const P = { case: null, info: null, error: null, loading: false, view: 'history', point: null, img: null, csv: null, rows: null,
    busy: false, note: '', reference: 'marine', custom: '', drawn: null, given: {} };
  const fmt = (x, d = 4) => (x === null || x === undefined || !Number.isFinite(+x)) ? '–' : (+x).toPrecision(d);
  const SETTINGS = [['diameter', 'Diameter D', 'm', 'leave empty to measure from the walls'], ['density', 'Density', 'kg/m3', ''],
    ['speed', 'Inflow speed V', 'm/s', ''], ['rpm', 'Rotational speed', 'rpm', ''], ['axis', 'Axis', '', 'x y z'],
    ['origin', 'Point on axis', 'm', 'x y z'], ['flowDirection', 'Inflow direction', '', 'x y z (thrust acts opposite to it)'],
    ['patches', 'Walls', '', 'patch names, separated by commas']];

  async function load(host) {
    if (P.loading) return;
    P.loading = true; P.error = null;
    try {
      P.info = await api('results/propeller_info', { case: S.case }); P.case = S.case;
      P.given = Object.assign({}, P.info.config || {});
      if (P.info.config && P.info.config.reference) {
        if (P.info.config.reference === 'marine') P.reference = 'marine'; else { P.reference = 'custom'; P.custom = P.info.config.reference; }
      }
    } catch (e) { P.case = S.case; P.error = e.message; }
    P.loading = false;
    render(host);
  }
  function caseChanged() { Object.assign(P, { case: null, info: null, error: null, point: null, img: null, csv: null, rows: null, note: '', drawn: null, given: {} }); }
  function refOption() { return P.reference === 'custom' ? P.custom.trim() : P.reference; }
  const shown = (v) => (Array.isArray(v) ? v.map((x) => (typeof x === 'number' ? fmt(x, 4) : x)).join(typeof v[0] === 'string' ? ', ' : ' ') : (v === null || v === undefined ? '' : String(v)));
  function settingsHtml() {
    const s = (P.info && P.info.settings) || {};
    const from = s.from || {};
    return SETTINGS.map(([k, label, unit, hint]) => {
      const given = P.given[k];
      const setupValue = k === 'diameter' ? '' : shown(s[k]);
      return `<div class="row"><label title="${esc(hint || '')}">${esc(label)}</label><input class="grow" data-pk="${k}" spellcheck="false" value="${esc(given === undefined ? '' : shown(given))}"`
        + ` placeholder="${esc(setupValue ? setupValue + ' (' + (from[k] === 'given' ? 'user-defined' : 'from the setup') + ')' : hint)}">`
        + (unit ? `<span class="unit muted small">${esc(unit)}</span>` : '') + '</div>';
    }).join('');
  }
  function pointHtml() {
    const p = P.point;
    if (!p) return '';
    const y = p.yPlus;
    return `<table class="small tperf"><tr><td>advance ratio J</td><td>${fmt(p.J, 4)}</td></tr>
      <tr><td>thrust T</td><td>${fmt(p.thrust, 5)} N (change over the averaging window ${fmt(p.thrustChangePercent, 2)} %)</td></tr>
      <tr><td>torque Q</td><td>${fmt(p.torque, 5)} N m (change ${fmt(p.torqueChangePercent, 2)} %)</td></tr>
      <tr><td>KT</td><td>${fmt(p.KT, 4)}</td></tr><tr><td>10 KQ</td><td>${fmt(p.tenKQ, 4)}</td></tr>
      <tr><td>open-water efficiency η₀</td><td>${fmt(p.eta0, 4)}</td></tr>
      <tr><td>reference values</td><td>D ${fmt(p.diameter, 4)} m (${esc((p.from || {}).diameter || '')}), ρ ${fmt(p.density, 5)} kg/m³, V ${fmt(p.speed, 4)} m/s, ${fmt(p.rpm, 5)} rpm (n ${fmt(p.n, 4)} 1/s)</td></tr>
      <tr><td>averaged</td><td>${esc(p.averaged)}: ${fmt(p.window[0], 5)} to ${fmt(p.window[1], 5)}, ${p.records} records${p.revolutions ? ', ' + fmt(p.revolutions, 3) + ' revolutions computed' : ''}</td></tr>
      <tr><td>wall y+</td><td>${y ? `max ${fmt(y.max, 3)} · 95 % ${fmt(y.p95, 3)} · mean ${fmt(y.mean, 3)}` : '<span class="muted">no y+ field in this result</span>'}</td></tr></table>
      <p class="muted small">Time ${esc(p.time)}. Thrust is the force opposite to the inflow direction on ${esc((p.patches || []).join(', '))}; torque is the shaft torque about the rotation axis.</p>`;
  }
  function rowsHtml() {
    const rows = P.rows;
    if (!rows || !rows.length) return '';
    const head = ['J', 'KT', '10KQ', 'η₀', 'KT ref', '10KQ ref', 'ΔKT', 'Δ10KQ', 'converged'];
    const pc = (v) => (v === null || v === undefined ? '–' : fmt(v, 3) + ' %');
    return '<div style="overflow-x:auto"><table class="small tperf"><tr>' + head.map((h) => '<th>' + h + '</th>').join('') + '</tr>'
      + rows.map((r) => '<tr><td>' + fmt(r.J, 4) + '</td><td>' + fmt(r.KT, 4) + '</td><td>' + fmt(r.tenKQ, 4) + '</td><td>' + fmt(r.eta0, 3) + '</td><td>' + fmt(r.KTRef, 4)
        + '</td><td>' + fmt(r.tenKQRef, 4) + '</td><td>' + pc(r.dKTPercent) + '</td><td>' + pc(r.dtenKQPercent) + '</td><td>' + (r.settled ? 'yes' : (r.settled === false ? 'no' : '–')) + '</td></tr>').join('')
      + '</table></div>';
  }
  function render(host) {
    if (!host || !host.isConnected) host = document.getElementById('resProp');
    if (!host) return;
    if (!S.case) { host.innerHTML = ''; return; }
    if (P.case !== S.case) { host.innerHTML = '<p class="muted small">Loading…</p>'; load(host); return; }
    if (P.error) {
      host.innerHTML = `<p class="small bad">${esc(P.error)}</p><div class="row buttons"><button class="btn ghost" id="prRetry">Refresh</button></div>`;
      $('#prRetry').onclick = () => { P.case = null; render(host); };
      return;
    }
    const i = P.info || {};
    let h = '<p class="small muted">For open rotors, in water or air: marine propellers, aircraft propellers and drone rotors. Gives thrust, torque, advance ratio J, KT, KQ and efficiency.</p>';
    if (!i.propeller) h += '<p class="small warnc">No open rotor detected: this needs a rotating frame or region, a velocity inlet or far field, and walls selected under Monitors, "Force and moment on". To use the report anyway, enter the values below and save them.</p>';
    if (i.settingsError) h += `<p class="small bad">${esc(i.settingsError)}</p>`;
    h += `<p class="small muted">${(i.records || []).length} recorded operating point(s).</p>`;
    h += '<div class="subhead">Settings</div><p class="small muted">Empty fields use the value from the setup (shown in grey). Once saved, a sweep of the inlet speed records the coefficients at every operating point.</p>'
      + settingsHtml() + '<div class="row buttons"><button class="btn ghost" id="prKeep" title="system/propellerPost.json">Save settings</button></div>';
    h += '<div class="subhead">Current result</div><div class="row buttons"><button class="btn" id="prPoint">Compute</button>'
      + '<button class="btn ghost" id="prPointSave" title="the numbers as JSON into <case>/pictures/">Save to case</button></div>' + pointHtml();
    h += '<div class="subhead">Plots</div><div class="row"><span class="seg" id="prView">'
      + [['history', 'Thrust and torque history'], ['curve', 'Open-water curve (KT, 10KQ, η₀ vs J)']].map(([k, l]) => `<button data-v="${k}" class="${k === P.view ? 'active' : ''}">${l}</button>`).join('') + '</span></div>'
      + (P.view === 'curve' ? `<div class="row"><label>Reference</label><select id="prRef" class="grow"><option value="">none</option>`
        + `<option value="marine"${P.reference === 'marine' ? ' selected' : ''}>Marine propeller, published CFD (J 0.4155)</option><option value="custom"${P.reference === 'custom' ? ' selected' : ''}>a file…</option></select></div>`
        + (P.reference === 'custom' ? `<div class="row"><label>File</label><input id="prRefFile" class="grow" value="${esc(P.custom)}" placeholder="CSV: J, KT, 10KQ (or KQ), eta"></div>` : '') : '')
      + `<div class="row buttons"><button class="btn primary" id="prDraw"${P.busy ? ' disabled' : ''}>${P.busy ? 'Plotting…' : 'Plot'}</button>
         <button class="btn ghost" id="prPng"${P.img ? '' : ' disabled'}>Save PNG</button><button class="btn ghost" id="prCsv"${P.csv ? '' : ' disabled'}>Save CSV</button>
         <button class="btn ghost" id="prSaveCase"${P.img ? '' : ' disabled'} title="PNG and CSV into <case>/pictures/">Save to case</button></div>`
      + (P.note ? `<p class="small muted">${esc(P.note)}</p>` : '')
      + (P.drawn === 'curve' ? rowsHtml() : '')
      + (P.img ? `<img id="prImg" src="data:image/png;base64,${P.img}" style="width:100%;cursor:zoom-in;background:#fff;border-radius:4px" title="Click to enlarge">` : '');
    host.innerHTML = h;
    bind(host);
  }
  function options(extra) {
    const o = Object.assign({}, P.given, extra || {});
    const ref = refOption();
    if (ref && P.view === 'curve') o.reference = ref;
    return o;
  }
  // the file name of a view: the one drawn (Save PNG/CSV) or the one chosen (Into the case draws it again)
  const nameOf = (view) => ((view || P.drawn) === 'curve' ? 'open_water_curve' : 'thrust_torque_history');
  async function draw(host, save) {
    P.busy = true; render(host);
    const t0 = performance.now();
    try {
      const d = await post('results/propeller', { case: S.case, view: P.view, options: options(), save: save || null });
      P.img = d.png || null; P.csv = d.csv || null; P.rows = d.rows || null; P.drawn = P.view;
      if (d.point) P.point = d.point;
      P.note = (save && d.saved ? 'Saved: ' + Object.values(d.saved).join(', ') + ' · ' : '') + 'plotted in ' + ((performance.now() - t0) / 1000).toFixed(1) + ' s'
        + (d.reference ? ' · reference ' + d.reference.split('/').pop() : '') + ((d.notes || []).length ? ' · ' + d.notes.join(' ') : '');
      if (save && d.saved) toast('Saved: ' + Object.values(d.saved).join(', '), 10000);
    } catch (e) { P.note = ''; toast('Error: ' + e.message, 10000); }
    P.busy = false; render(host);
  }
  function download(href, name) { const a = document.createElement('a'); a.href = href; a.download = name; a.click(); }
  function bind(host) {
    $$('input[data-pk]', host).forEach((el) => el.onchange = () => {
      const k = el.dataset.pk, v = el.value.trim();
      if (!v) delete P.given[k]; else P.given[k] = v;
    });
    $('#prKeep').onclick = async () => {
      try {
        const ref = refOption();
        const o = Object.assign({}, P.given, ref ? { reference: ref } : {}, { keep: true });
        await post('results/propeller', { case: S.case, view: 'point', options: o });
        toast('Saved in system/propellerPost.json', 6000);
        P.case = null; render(host);
      } catch (e) { toast('Error: ' + e.message, 9000); }
    };
    $('#prPoint').onclick = async () => {
      $('#prPoint').disabled = true; $('#prPoint').textContent = 'Computing…';
      try { P.point = await post('results/propeller', { case: S.case, view: 'point', options: options({ time: getTime() }) }); } catch (e) { toast('Error: ' + e.message, 8000); }
      render(host);
    };
    $('#prPointSave').onclick = async () => {
      try {
        P.point = await post('results/propeller', { case: S.case, view: 'point', options: options({ time: getTime() }), save: 'propeller_' + (getTime() || 'latest') });
        toast('Saved: ' + Object.values(P.point.saved || {}).join(', '), 8000);
      } catch (e) { toast('Error: ' + e.message, 8000); }
      render(host);
    };
    $$('#prView button', host).forEach((b) => b.onclick = () => { P.view = b.dataset.v; render(host); });
    if ($('#prRef')) $('#prRef').onchange = () => { P.reference = $('#prRef').value; render(host); };
    if ($('#prRefFile')) $('#prRefFile').onchange = () => { P.custom = $('#prRefFile').value; };
    $('#prDraw').onclick = () => draw(host, null);
    $('#prSaveCase').onclick = () => draw(host, nameOf(P.view));
    $('#prPng').onclick = () => P.img && download('data:image/png;base64,' + P.img, nameOf() + '.png');
    $('#prCsv').onclick = () => {
      if (!P.csv) return;
      const u = URL.createObjectURL(new Blob([P.csv], { type: 'text/csv' })); download(u, nameOf() + '.csv'); setTimeout(() => URL.revokeObjectURL(u), 60000);
    };
    if ($('#prImg')) $('#prImg').onclick = () => modal(`<img src="data:image/png;base64,${P.img}" style="max-width:min(92vw,1600px);max-height:80vh;background:#fff">`, [['Close', null]]);
  }
  return { render, caseChanged, state: P };
}
