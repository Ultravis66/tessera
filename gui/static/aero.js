// SPDX-License-Identifier: GPL-3.0-or-later
// Results tab, "External aero": a wing section or body in a far field (tools/post/aero.py, drawn by the server).
// The numbers of the time shown (lift, drag and its pressure and friction parts, moment, wall y+ statistics), the
// pressure coefficient and y+ along the chord, and the polar of the recorded points (an angle sweep on one mesh,
// .solver/stages.json; a study of turned geometries, .solver/study.json) against reference data, with differences.
export function init(ctx, getTime) {
  const { $, $$, esc, api, post, toast, modal, S } = ctx;
  const A = { case: null, info: null, error: null, loading: false, view: 'polar', point: null, img: null, csv: null, rows: null,
    busy: false, note: '', reference: 'ladson', custom: '', drawn: null };
  const fmt = (x, d = 4) => (x === null || x === undefined || !Number.isFinite(+x)) ? '–' : (+x).toPrecision(d);
  const pct = (x) => (x === null || x === undefined || !Number.isFinite(+x)) ? '–' : (100 * x).toFixed(1) + ' %';

  async function load(host) {
    if (A.loading) return;
    A.loading = true; A.error = null;
    try { A.info = await api('results/aero_info', { case: S.case }); A.case = S.case; } catch (e) { A.case = S.case; A.error = e.message; }
    A.loading = false;
    render(host);
  }
  function caseChanged() { Object.assign(A, { case: null, info: null, error: null, point: null, img: null, csv: null, rows: null, note: '', drawn: null }); }
  function refOption() { return A.reference === 'custom' ? A.custom.trim() : A.reference; }
  function yplusHtml(y) {
    if (!y) return '<span class="muted">no y+ field in this result</span>';
    return `max ${fmt(y.max, 3)} · 95 % ${fmt(y.p95, 3)} · mean ${fmt(y.mean, 3)} · area under 1: ${pct(y.below1)}, under 5: ${pct(y.below5)}`;
  }
  function pointHtml() {
    const p = A.point;
    if (!p) return '';
    return `<table class="small tperf"><tr><td>angle of attack</td><td>${fmt(p.alpha, 4)}°</td></tr>
      <tr><td>lift coefficient Cl</td><td>${fmt(p.Cl, 5)}</td></tr>
      <tr><td>drag coefficient Cd</td><td>${fmt(p.Cd, 5)} (pressure ${fmt(p.CdPressure, 4)}, friction ${fmt(p.CdFriction, 4)})</td></tr>
      <tr><td>moment coefficient Cm</td><td>${fmt(p.Cm, 4)} (positive nose-up)</td></tr>
      <tr><td>change over the last 20 % of samples</td><td>Cl ${fmt(p.ClChange, 2)}, Cd ${fmt(p.CdChange, 2)}</td></tr>
      <tr><td>wall y+</td><td>${yplusHtml(p.yPlus)}</td></tr></table>`
      + (p.yPlusPatches ? '<p class="muted small">' + Object.entries(p.yPlusPatches).map(([n, y]) => esc(n) + ': ' + yplusHtml(y)).join('<br>') + '</p>' : '')
      + `<p class="muted small">Time ${esc(p.time)}.</p>`;
  }
  function rowsHtml() {
    const rows = A.rows;
    if (!rows || !rows.length) return '';
    const head = ['α', 'Cl', 'Cd', 'Cl ref', 'Cd ref', 'ΔCl', 'ΔCd', 'y+ max', 'y+ 95 %', '<1'];
    return '<div style="overflow-x:auto"><table class="small tperf"><tr>' + head.map((h) => '<th>' + h + '</th>').join('') + '</tr>'
      + rows.map((r) => '<tr><td>' + fmt(r.alpha, 3) + '</td><td>' + fmt(r.Cl, 4) + '</td><td>' + fmt(r.Cd, 3) + '</td><td>' + fmt(r.ClRef, 4) + '</td><td>' + fmt(r.CdRef, 3)
        + '</td><td>' + (r.dClPercent !== null && r.dClPercent !== undefined ? fmt(r.dClPercent, 2) + ' %' : fmt(r.dCl, 2)) + '</td><td>' + (r.dCdPercent !== null && r.dCdPercent !== undefined ? fmt(r.dCdPercent, 2) + ' %' : '–')
        + '</td><td>' + fmt((r.yPlus || {}).max, 3) + '</td><td>' + fmt((r.yPlus || {}).p95, 3) + '</td><td>' + pct((r.yPlus || {}).below1) + '</td></tr>').join('')
      + '</table></div>';
  }
  function render(host) {
    if (!host || !host.isConnected) host = document.getElementById('resAero');
    if (!host) return;
    if (!S.case) { host.innerHTML = ''; return; }
    if (A.case !== S.case) { host.innerHTML = '<p class="muted small">Loading…</p>'; load(host); return; }
    if (A.error) {
      host.innerHTML = `<p class="small bad">${esc(A.error)}</p><div class="row buttons"><button class="btn ghost" id="aeRetry">Refresh</button></div>`;
      $('#aeRetry').onclick = () => { A.case = null; render(host); };
      return;
    }
    const i = A.info || {};
    let h = '<p class="small muted">For bodies in a free stream: airfoils, wings and vehicles. Gives lift, drag and moment coefficients, polars, and Cp and y+ along the chord.</p>';
    if (!i.external) {
      h += `<p class="small warnc">${i.farField ? 'Select the walls under Monitors, "Force and moment on", to obtain lift and drag.' : 'No far-field boundary: this report needs one.'}</p>`;
    } else {
      h += `<p class="small">Far field <b>${esc(i.farField)}</b>${i.given === 'angle' ? ' at ' + fmt(i.alpha, 4) + '° (' + esc(i.plane) + ' plane)' : ''} · walls ${i.walls.map(esc).join(', ')}`
        + (i.reference ? ` · q ${fmt(i.reference.q, 4)}, area ${fmt(i.reference.area, 4)} m², length ${fmt(i.reference.length, 4)} m` : '') + '</p>'
        + (i.referenceError ? `<p class="small bad">${esc(i.referenceError)}</p>` : '')
        + `<p class="small muted">${(i.records || []).length} recorded operating point(s)</p>`;
    }
    h += '<div class="subhead">Current result</div><div class="row buttons"><button class="btn" id="aePoint">Compute</button>'
      + '<button class="btn ghost" id="aePointSave" title="data as JSON in <case>/pictures/">Save to case</button></div>' + pointHtml();
    h += '<div class="subhead">Plots</div><div class="row"><span class="seg" id="aeView">'
      + [['polar', 'Polar (Cl, Cd vs angle of attack)'], ['surface', 'Cp and y+ distribution']].map(([k, l]) => `<button data-v="${k}" class="${k === A.view ? 'active' : ''}">${l}</button>`).join('') + '</span></div>'
      + `<div class="row"><label>Reference</label><select id="aeRef" class="grow"><option value="">none</option>`
      + `<option value="ladson"${A.reference === 'ladson' ? ' selected' : ''}>NACA 0012, Ladson (Re 6 million)</option><option value="custom"${A.reference === 'custom' ? ' selected' : ''}>a file…</option></select></div>`
      + (A.reference === 'custom' ? `<div class="row"><label>File</label><input id="aeRefFile" class="grow" value="${esc(A.custom)}" placeholder="${A.view === 'polar' ? 'rows: alpha cl cd' : 'rows: x/c cp (zones with alpha=)'}"></div>` : '')
      + `<div class="row buttons"><button class="btn primary" id="aeDraw"${A.busy ? ' disabled' : ''}>${A.busy ? 'Plotting…' : 'Plot'}</button>
         <button class="btn ghost" id="aePng"${A.img ? '' : ' disabled'}>Save PNG</button><button class="btn ghost" id="aeCsv"${A.csv ? '' : ' disabled'}>Save CSV</button>
         <button class="btn ghost" id="aeSaveCase"${A.img ? '' : ' disabled'} title="PNG and CSV into <case>/pictures/">Save to case</button></div>`
      + (A.note ? `<p class="small muted">${esc(A.note)}</p>` : '')
      + (A.drawn === 'polar' ? rowsHtml() : '')
      + (A.img ? `<img id="aeImg" src="data:image/png;base64,${A.img}" style="width:100%;cursor:zoom-in;background:#fff;border-radius:4px" title="Click to enlarge">` : '');
    host.innerHTML = h;
    bind(host);
  }
  // the file name of a view: the one drawn (Save PNG/CSV) or the one chosen (Into the case draws it again)
  const nameOf = (view) => ((view || A.drawn) === 'surface' ? 'cp_yplus_' + (getTime() || 'latest') : 'polar');
  async function draw(host, save) {
    const opts = {};
    const ref = refOption();
    if (ref) opts.reference = ref;
    if (A.view === 'surface' && getTime()) opts.time = getTime();
    A.busy = true; render(host);
    const t0 = performance.now();
    try {
      const d = await post('results/aero', { case: S.case, view: A.view, options: opts, save: save || null });
      A.img = d.png || null; A.csv = d.csv || null; A.rows = d.rows || null; A.drawn = A.view;
      A.note = (save && d.saved ? 'Saved: ' + Object.values(d.saved).join(', ') + ' · ' : '') + 'plotted in ' + ((performance.now() - t0) / 1000).toFixed(1) + ' s'
        + (d.reference ? ' · reference ' + d.reference : '');
      if (save && d.saved) toast('Saved: ' + Object.values(d.saved).join(', '), 10000);
    } catch (e) { A.note = ''; toast('Error: ' + e.message, 10000); }
    A.busy = false; render(host);
  }
  function download(href, name) { const a = document.createElement('a'); a.href = href; a.download = name; a.click(); }
  function bind(host) {
    $('#aePoint').onclick = async () => {
      $('#aePoint').disabled = true; $('#aePoint').textContent = 'Computing…';
      try { A.point = await post('results/aero', { case: S.case, view: 'point', options: { time: getTime() } }); } catch (e) { toast('Error: ' + e.message, 8000); }
      render(host);
    };
    $('#aePointSave').onclick = async () => {
      try {
        A.point = await post('results/aero', { case: S.case, view: 'point', options: { time: getTime() }, save: 'aero_' + (getTime() || 'latest') });
        toast('Saved: ' + Object.values(A.point.saved || {}).join(', '), 8000);
      } catch (e) { toast('Error: ' + e.message, 8000); }
      render(host);
    };
    $$('#aeView button', host).forEach((b) => b.onclick = () => { A.view = b.dataset.v; render(host); });
    $('#aeRef').onchange = () => { A.reference = $('#aeRef').value; render(host); };
    if ($('#aeRefFile')) $('#aeRefFile').onchange = () => { A.custom = $('#aeRefFile').value; };
    $('#aeDraw').onclick = () => draw(host, null);
    $('#aeSaveCase').onclick = () => draw(host, nameOf(A.view));
    $('#aePng').onclick = () => A.img && download('data:image/png;base64,' + A.img, nameOf() + '.png');
    $('#aeCsv').onclick = () => {
      if (!A.csv) return;
      const u = URL.createObjectURL(new Blob([A.csv], { type: 'text/csv' })); download(u, nameOf() + '.csv'); setTimeout(() => URL.revokeObjectURL(u), 60000);
    };
    if ($('#aeImg')) $('#aeImg').onclick = () => modal(`<img src="data:image/png;base64,${A.img}" style="max-width:min(92vw,1600px);max-height:80vh;background:#fff">`, [['Close', null]]);
  }
  return { render, caseChanged, state: A };
}
