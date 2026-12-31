// SPDX-License-Identifier: GPL-3.0-or-later
// A slab from an outline (Pre-processor, "an outline..."): ready-made outlines with their dimensions, or a table of
// lines, arcs, curves and circles, or a file of x y columns, with a drawing that follows what is typed. The server
// side is tools/preprocess/outline.py. Also: a patch cut in two along a line.

import { createForms } from './meshsteps.js';

const KINDS = [['start', 'Start at'], ['line', 'Line to'], ['arc', 'Arc to'], ['curve', 'Smooth curve to'], ['points', 'Straight pieces to'], ['circle', 'Circle about']];
const COLOURS = ['#4aa3ff', '#ff9d3c', '#58c26b', '#d66bd0', '#e2c73b', '#4fd0d0', '#ef6464', '#9a8cff', '#a9b665', '#d3869b'];

export function init(ctx) {
  const { $, esc, api, post, toast, modal, S, PREP, prepOpRaw, prepNumbers, renderPrep, prepHighlight, uploadFile } = ctx;
  const forms = createForms(ctx);
  let shapes = null;
  // what was typed stays for the next time: change one dimension and make it again
  const last = { from: 'ball', values: {}, rows: null, thickness: '', plane: 'xy', place: '0', segments: '128' };

  function svg(d) {
    const pts = d.loops.flatMap((l) => l.xy);
    if (!pts.length) return '<p class="small muted">Nothing to draw yet.</p>';
    const X = pts.map((p) => p[0]), Y = pts.map((p) => p[1]);
    const x0 = Math.min(...X), x1 = Math.max(...X), y0 = Math.min(...Y), y1 = Math.max(...Y);
    const W = 560, H = 230, m = 14, k = Math.min((W - 2 * m) / ((x1 - x0) || 1), (H - 2 * m) / ((y1 - y0) || 1));
    const ox = (W - k * (x1 - x0)) / 2, oy = (H - k * (y1 - y0)) / 2;
    const at = (p) => (ox + k * (p[0] - x0)).toFixed(2) + ' ' + (H - oy - k * (p[1] - y0)).toFixed(2);
    const names = [...new Set(d.loops.flatMap((l) => l.patch))];
    const colour = (n) => COLOURS[names.indexOf(n) % COLOURS.length];
    const fill = d.problem ? '' : '<path d="' + d.loops.map((l) => 'M' + l.xy.map(at).join('L') + 'Z').join('') + '" fill="currentColor" fill-opacity="0.08" fill-rule="evenodd"/>';
    let lines = '';
    for (const l of d.loops) {
      // one path per run of pieces of the same patch
      let i = 0;
      while (i < l.xy.length) {
        let j = i; while (j + 1 < l.xy.length && l.patch[j + 1] === l.patch[i]) j++;
        const p = []; for (let q = i; q <= j + 1; q++) p.push(at(l.xy[q % l.xy.length]));
        if (l.patch[i]) lines += '<path d="M' + p.join('L') + '" fill="none" stroke="' + colour(l.patch[i]) + '" stroke-width="2" vector-effect="non-scaling-stroke"><title>' + esc(l.patch[i]) + '</title></path>';
        i = j + 1;
      }
    }
    return '<svg id="olSvg" viewBox="0 0 ' + W + ' ' + H + '" style="width:100%;height:230px;display:block">' + fill + lines + '</svg>'
      + '<p class="small" id="olLegend">' + names.map((n) => '<span class="ollegend"><i style="background:' + colour(n) + '"></i>' + esc(n) + (d.types && d.types[n] ? ' <span class="muted">' + esc(d.types[n]) + '</span>' : '') + '</span>').join(' ') + '</p>'
      + '<p class="small muted">x ' + short(x0) + ' to ' + short(x1) + ', y ' + short(y0) + ' to ' + short(y1) + ' m' + (d.area ? ', area ' + short(d.area) + ' m²' : '') + '</p>';
  }
  const short = (v) => String(+(+v).toPrecision(5));

  function rowHtml(r, i) {
    const num = (k, title) => '<input data-k="' + k + '" value="' + esc(r[k] === undefined || r[k] === null ? '' : r[k]) + '" spellcheck="false" inputmode="decimal" title="' + title + '">';
    const own = r.kind === 'arc' ? num('u', 'The arc goes through this point: x') + num('v', 'The arc goes through this point: y')
      : r.kind === 'circle' ? num('r', 'Radius') + '<span></span>'
        : r.kind === 'curve' || r.kind === 'points' ? '<input class="ol2" data-k="points" value="' + esc(Array.isArray(r.points) ? r.points.map((p) => p.join(' ')).join('; ') : r.points || '') + '" spellcheck="false" title="The points on the way, x y; x y; … (this end is the point at the left)">'
          : '<span></span><span></span>';
    return '<div class="olrow" data-i="' + i + '"><select data-k="kind">' + KINDS.map(([a, b]) => '<option value="' + a + '"' + (a === r.kind ? ' selected' : '') + '>' + b + '</option>').join('') + '</select>'
      + num('x', 'x') + num('y', 'y') + own + (r.kind === 'start' ? '<span></span>' : '<input data-k="patch" value="' + esc(r.patch || '') + '" spellcheck="false" placeholder="as above" title="The patch this part belongs to">')
      + '<button class="btn ghost" data-add title="A new row below this one">+</button><button class="btn ghost" data-del title="Take this row out">×</button></div>';
  }

  async function dialog() {
    if (!shapes) shapes = (await api('mesh/outlines')).shapes;
    const open = !!(PREP.state && PREP.state.loaded);
    const S0 = (id) => shapes.find((s) => s.id === id);
    modal('<b>A slab from an outline</b><p class="small muted">The outline is drawn in a plane and gets a thickness: the shape for a 2D mesh. Mesh the slab, then use "Extract 2D mesh" on the Mesh tab: flat, or round about the patch "axis".</p>'
      + '<div class="row"><label for="olFrom">Outline</label><select id="olFrom" class="grow">' + shapes.map((s) => '<option value="' + s.id + '">' + esc(s.title) + '</option>').join('') + '<option value="table">My own table of lines, arcs and curves</option></select></div>'
      + '<div id="olBody"></div><div id="olView" class="olview"></div><p class="small warntext" id="olProblem"></p>'
      + '<div class="row"><label for="olT" title="Of the slab that is meshed. The 2D mesh gets its own thickness later. At least four cells of the largest size in it, or the snapped mesher cannot hold the two sides apart.">Thickness of the slab</label><input id="olT" style="width:90px" spellcheck="false" value="' + esc(last.thickness) + '"><span class="small muted">m; at least 4 of the largest cells</span></div>'
      + '<details class="small"><summary>Plane and fineness</summary><div class="row"><label for="olPlane">The outline lies in</label><select id="olPlane"><option value="xy">x y (thick along z)</option><option value="xz">x z (thick along y)</option><option value="yz">y z (thick along x)</option></select></div>'
      + '<div class="row"><label for="olPlace">Its back side at</label><input id="olPlace" style="width:90px" value="' + esc(last.place) + '"><span class="muted">m</span></div>'
      + '<div class="row"><label for="olSeg" title="Straight pieces of a full circle; curves are divided as finely where they bend. Usual: 64 to 256; the wall cells should not be smaller than the pieces.">Pieces per circle</label><input id="olSeg" style="width:90px" value="' + esc(last.segments) + '"></div></details>'
      + (open ? '<div class="row"><label class="check"><input type="checkbox" id="olAdd"> add it to the geometry that is open (else it takes its place; Undo brings the other one back)</label></div>' : ''),
    [['Make', make], ['Cancel', null]]);
    const from = $('#olFrom'), body = $('#olBody');
    from.value = last.from; $('#olPlane').value = last.plane;
    let rows = last.rows, thick = !!last.thickness, timer = null, n = 0;

    function body_() {
      const s = S0(from.value);
      if (s) {
        body.innerHTML = forms.formHtml(s.fields) + '<div class="row buttons"><button class="btn" id="olEdit" title="The same outline as rows that you can change">Edit it as a table</button></div>';
        const root = body.querySelector('.ffform');
        if (last.values[s.id]) forms.formSet(root, s.fields, last.values[s.id]);
        forms.formWire(root, s.fields, () => { last.values[s.id] = forms.formRead(root, s.fields); later(); });
        $('#olEdit').onclick = async (ev) => {
          ev.preventDefault();
          try { rows = (await post('mesh/outline', { shape: s.id, values: forms.formRead(root, s.fields) })).rows; from.value = 'table'; body_(); } catch (e) { toast(e.message, 6000); }
        };
      } else {
        if (!rows || !rows.length) rows = [{ kind: 'start', x: 0, y: 0 }, { kind: 'line', x: 1, y: 0, patch: 'walls' }, { kind: 'line', x: 1, y: 0.5, patch: 'outlet' }, { kind: 'line', x: 0, y: 0.5, patch: 'walls' }, { kind: 'line', x: 0, y: 0, patch: 'inlet' }];
        table();
      }
      later(0);
    }
    function table() {
      body.innerHTML = '<div class="olrow olhead small muted"><span></span><span>x</span><span>y</span><span title="An arc: a point it goes through. A circle: its radius. A curve: the points on the way.">through x</span><span>through y</span><span>patch</span><span></span><span></span></div><div id="olRows">' + rows.map(rowHtml).join('') + '</div>'
        + '<div class="row buttons"><button class="btn" id="olRead" title="x y columns: a wing section, a measured contour. An empty line begins a new loop.">Read a file…</button><button class="btn" id="olClear">Empty the table</button></div>'
        + '<p class="small muted">Each row goes on from the point before it. The first loop is the outside; a loop inside it is a hole. A part named "axis" is the axis of a round mesh.</p>';
      const box = $('#olRows');
      const read = (el) => { const r = rows[+el.closest('.olrow').dataset.i]; r[el.dataset.k] = el.value; };
      box.oninput = (ev) => { if (ev.target.dataset.k) { read(ev.target); later(); } };
      box.onchange = (ev) => { if (ev.target.dataset.k === 'kind') { read(ev.target); table(); later(); } };
      box.onclick = (ev) => {
        const b = ev.target.closest('button'); if (!b) return;
        ev.preventDefault();
        const i = +b.closest('.olrow').dataset.i;
        if (b.dataset.add !== undefined) rows.splice(i + 1, 0, { kind: 'line', x: rows[i].x, y: rows[i].y, patch: '' });
        else rows.splice(i, 1);
        table(); later();
      };
      $('#olClear').onclick = (ev) => { ev.preventDefault(); rows = [{ kind: 'start', x: 0, y: 0 }]; table(); later(); };
      $('#olRead').onclick = async (ev) => {
        ev.preventDefault();
        const p = await forms.browseFile(S.workFolder || '', ['.dat', '.txt', '.csv', '.xy']);
        if (!p) return;
        try { rows = rows.length > 1 && confirmAdd() ? rows.concat((await post('mesh/outline', { file: p })).rows) : (await post('mesh/outline', { file: p })).rows; table(); later(0); } catch (e) { toast(e.message, 6000); }
      };
    }
    // a file read into a table that already holds an outline: a hole or body in it
    const confirmAdd = () => window.confirm('Add the loops of the file to the rows that are there? (Cancel: they take their place.)');

    const spec = () => (from.value === 'table' ? { rows } : { shape: from.value, values: forms.formRead(body.querySelector('.ffform'), S0(from.value).fields) });
    function later(ms) { clearTimeout(timer); timer = setTimeout(draw, ms === undefined ? 250 : ms); }
    async function draw() {
      const mine = ++n;
      let d;
      try { d = await post('mesh/outline', { ...spec(), segments: $('#olSeg').value }); } catch (e) { d = { loops: null, problem: e.message }; }
      if (mine !== n || !$('#olView')) return;
      if (d.loops) $('#olView').innerHTML = svg(d);
      $('#olProblem').textContent = d.problem ? d.problem.charAt(0).toUpperCase() + d.problem.slice(1) + '.' : '';
      if (!thick && d.thickness) $('#olT').value = short(d.thickness);
    }
    $('#olT').oninput = () => { thick = $('#olT').value.trim() !== ''; };
    $('#olSeg').oninput = () => later();
    from.onchange = () => { thick = false; body_(); };
    body_();

    async function make() {
      const a = { ...spec(), thickness: $('#olT').value, plane: $('#olPlane').value, place: $('#olPlace').value, segments: $('#olSeg').value, fresh: !($('#olAdd') && $('#olAdd').checked) };
      await prepOpRaw('add_outline', a, true);
      Object.assign(last, { from: from.value, rows, thickness: thick ? a.thickness : '', plane: a.plane, place: a.place, segments: a.segments });
      if (!$('#prepExpName').value) $('#prepExpName').value = from.value === 'table' ? 'outline' : from.value;
    }
  }
  // patches cut in two along the line where a plane meets them
  function splitPlane(p) {
    const b = (PREP.state && PREP.state.bounds) || [[0, 0, 0], [1, 1, 1]];
    const mid = b[0].map((v, i) => +((v + b[1][i]) / 2).toPrecision(4));
    modal('<h3>Cut ' + esc(p.name) + ' along a line</h3><p class="small muted">A plane cuts the patch in two: the part on the side the direction points to becomes a patch of its own. Exactly along the line, also across a flat face made of two triangles.</p>'
      + '<div class="row"><label for="spO">A point of the plane</label><input id="spO" class="wide" spellcheck="false" value="' + mid.join(' ') + '"></div>'
      + '<div class="row"><label for="spN">Direction it faces</label><input id="spN" class="wide" spellcheck="false" value="1 0 0" title="1 0 0: the new patch is the part with x above the point"></div>'
      + '<div class="row"><label for="spName">New patch</label><input id="spName" class="wide" spellcheck="false" value="' + esc(p.name) + '_2"></div>',
    [['Cut', async () => {
      const name = $('#spName').value.trim();
      if (!name) throw new Error('type a name for the new patch');
      await prepOpRaw('split_by_plane', { patches: [p.name], origin: prepNumbers($('#spO').value, 3), normal: prepNumbers($('#spN').value, 3), name });
      PREP.selected.clear(); if (PREP.patches.has(name)) PREP.selected.add(name); prepHighlight(); renderPrep();
    }], ['Cancel', null]]);
    $('#spO').focus();
  }

  const link = $('#prepOutline');
  if (link) link.onclick = (ev) => { ev.preventDefault(); dialog().catch((e) => toast('Error: ' + e.message, 6000)); };
  return { dialog, splitPlane };
}
