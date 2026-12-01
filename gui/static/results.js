// SPDX-License-Identifier: GPL-3.0-or-later
// Results tab: the saved solution drawn as layers (coloured boundary surfaces, plane cuts,
// iso-surfaces, streamlines, vector arrows), one colour scale per quantity, a probe on click,
// and a report of surface averages. The geometry and values come from the server
// (tools/post/fields.py); this module keeps the list of layers and draws them.

import { lineChart } from './chart.js';

export function init(ctx) {
  const { THREE, $, $$, esc, api, post, toast, S, groups, renderer, camera, raycaster, mouse, decode } = ctx;
  const panel = $('#resultsPanel');
  const legend = $('#resLegend');
  groups.res = new THREE.Group(); groups.res.visible = false; ctx.scene.add(groups.res);
  groups.resOutline = new THREE.Group(); groups.resOutline.visible = false; ctx.scene.add(groups.resOutline);

  const RS = {
    info: null, time: null, loadedCase: null,
    layers: [], selected: null, seq: 0,
    ranges: {},             // field id -> { auto, min, max }
    cmap: 'turbo', levels: 0, reverse: false,
    play: null, fps: 5,
    report: null, busy: 0,
    // what is shown: the saved results ('saved') or a view recorded during the run (its name; tools/post/scenes.py)
    source: 'saved', scenes: [], savedLayers: null, sceneLoaded: null,
    // the picture: the solution time drawn on it (corner or 'none'), a title, the image format of saved frames
    label: { pos: 'top-left', title: '', format: 'png' },
    // the form of "Record this view during the run"
    rec: { name: 'view1', every: 'steps', steps: 10, interval: 0.01, note: '' },
  };
  const KIND_NAME = { patches: 'Surface', slice: 'Plane cut', iso: 'Iso-surface', streamlines: 'Streamlines', vectors: 'Vectors' };

  // ----------------------------------------------------------- colour maps --
  function turbo(t) {
    const r = 0.13572138 + t * (4.61539260 + t * (-42.66032258 + t * (132.13108234 + t * (-152.94239396 + t * 59.28637943))));
    const g = 0.09140261 + t * (2.19418839 + t * (4.84296658 + t * (-14.18503333 + t * (4.27729857 + t * 2.82956604))));
    const b = 0.10667330 + t * (12.64194608 + t * (-60.58204836 + t * (110.36276771 + t * (-89.90310912 + t * 27.34824973))));
    return [Math.min(1, Math.max(0, r)), Math.min(1, Math.max(0, g)), Math.min(1, Math.max(0, b))];
  }
  const STOPS = {
    viridis: ['#440154', '#472d7b', '#3b528b', '#2c728e', '#21918c', '#28ae80', '#5ec962', '#addc30', '#fde725'],
    coolwarm: ['#3b4cc0', '#6f92f3', '#aac7fd', '#dddddd', '#f7b89c', '#e7745b', '#b40426'],
    grey: ['#16181c', '#f2f4f6'],
    jet: ['#00007f', '#0000ff', '#007fff', '#00ffff', '#7fff7f', '#ffff00', '#ff7f00', '#ff0000', '#7f0000'],
    plasma: ['#0d0887', '#5c01a6', '#9c179e', '#cc4778', '#ed7953', '#fdb42f', '#f0f921'],
    inferno: ['#000004', '#320a5e', '#781c6d', '#bc3754', '#ed6925', '#fbb61a', '#fcffa4'],
    magma: ['#000004', '#2c115f', '#721f81', '#b73779', '#f1605d', '#feb078', '#fcfdbf'],
    cividis: ['#00224e', '#35456c', '#666970', '#948e77', '#c8b866', '#fee838'],
    bwr: ['#0000ff', '#ffffff', '#ff0000'],
    spectral: ['#5e4fa2', '#3288bd', '#66c2a5', '#abdda4', '#e6f598', '#ffffbf', '#fee08b', '#fdae61', '#f46d43', '#d53e4f', '#9e0142'],
    blackbody: ['#000000', '#7f0000', '#e60000', '#ff8c00', '#ffe14d', '#ffffff'],
  };
  const CMAPS = [['turbo', 'Turbo (rainbow)'], ['jet', 'Jet (classic rainbow)'], ['spectral', 'Spectral'], ['viridis', 'Viridis'], ['plasma', 'Plasma'],
    ['inferno', 'Inferno'], ['magma', 'Magma'], ['cividis', 'Cividis'], ['coolwarm', 'Blue to red'], ['bwr', 'Blue, white, red'],
    ['blackbody', 'Black body'], ['grey', 'Grey']];
  const hex = (h) => [parseInt(h.slice(1, 3), 16) / 255, parseInt(h.slice(3, 5), 16) / 255, parseInt(h.slice(5, 7), 16) / 255];
  function mapColour(t) {
    t = Math.min(1, Math.max(0, t));
    if (RS.levels > 1) t = Math.min(RS.levels - 1, Math.floor(t * RS.levels)) / (RS.levels - 1);
    if (RS.reverse) t = 1 - t;
    if (RS.cmap === 'turbo') return turbo(t);
    const stops = STOPS[RS.cmap] || STOPS.viridis;
    const x = t * (stops.length - 1); const i = Math.min(stops.length - 2, Math.floor(x)); const f = x - i;
    const a = hex(stops[i]), b = hex(stops[i + 1]);
    return [a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f, a[2] + (b[2] - a[2]) * f];
  }
  const css = (c) => 'rgb(' + Math.round(c[0] * 255) + ',' + Math.round(c[1] * 255) + ',' + Math.round(c[2] * 255) + ')';
  let texture = null;
  function colourTexture() {
    const n = 256; const data = new Uint8Array(n * 4);
    for (let i = 0; i < n; i++) {
      const c = mapColour(i / (n - 1));
      data[4 * i] = Math.round(c[0] * 255); data[4 * i + 1] = Math.round(c[1] * 255); data[4 * i + 2] = Math.round(c[2] * 255); data[4 * i + 3] = 255;
    }
    if (texture) texture.dispose();
    texture = new THREE.DataTexture(data, n, 1, THREE.RGBAFormat);
    texture.colorSpace = THREE.SRGBColorSpace;
    texture.magFilter = RS.levels > 1 ? THREE.NearestFilter : THREE.LinearFilter;
    texture.minFilter = texture.magFilter;
    texture.wrapS = THREE.ClampToEdgeWrapping;
    texture.needsUpdate = true;
    return texture;
  }

  // ---------------------------------------------------------------- fields --
  const fieldOf = (id) => (RS.info && RS.info.fields.find((f) => f.id === id)) || { id, label: id, unit: '' };
  const fieldTitle = (id) => { const f = fieldOf(id); return f.label + (f.unit && f.unit !== '-' ? ' [' + f.unit + ']' : ''); };
  function fieldOptions(current) {
    if (!RS.info) return '';
    const by = {};
    for (const f of RS.info.fields) (by[f.group] = by[f.group] || []).push(f);
    const title = { solution: 'Solution', derived: 'Derived', 'computed on request': 'Computed on request' };
    return Object.keys(by).map((g) => '<optgroup label="' + esc(title[g] || g) + '">'
      + by[g].map((f) => '<option value="' + esc(f.id) + '"' + (f.id === current ? ' selected' : '') + '>' + esc(f.label) + '</option>').join('') + '</optgroup>').join('');
  }
  const has = (id) => !!(RS.info && RS.info.fields.some((f) => f.id === id));
  const num = (v) => {
    if (v === null || v === undefined || !isFinite(v)) return '–';
    const a = Math.abs(v);
    if (a === 0) return '0';
    if (a >= 1e5 || a < 1e-3) return v.toExponential(3);
    return String(+v.toPrecision(5));
  };

  // ---------------------------------------------------------------- layers --
  function clearObjects(L) {
    for (const p of L.parts || []) {
      groups.res.remove(p.obj);
      p.obj.geometry.dispose(); p.obj.material.dispose();
    }
    L.parts = [];
  }
  function bounds() { return RS.info && RS.info.bounds ? RS.info.bounds : [[0, 0, 0], [1, 1, 1]]; }
  function planeOf(L) {
    const b = bounds();
    const axis = { x: [1, 0, 0], y: [0, 1, 0], z: [0, 0, 1] }[L.axis] || [0, 0, 1];
    const normal = L.axis === 'custom' ? L.normal : axis;
    const k = { x: 0, y: 1, z: 2 }[L.axis];
    const origin = [0, 1, 2].map((i) => (b[0][i] + b[1][i]) / 2);
    if (k !== undefined) origin[k] = b[0][k] + L.pos * (b[1][k] - b[0][k]);
    else {
      // custom direction: move along the normal through the middle of the domain
      const len = Math.hypot(normal[0], normal[1], normal[2]) || 1;
      const size = Math.hypot(b[1][0] - b[0][0], b[1][1] - b[0][1], b[1][2] - b[0][2]);
      for (let i = 0; i < 3; i++) origin[i] += (L.pos - 0.5) * size * normal[i] / len;
    }
    return { origin, normal };
  }
  function requestOf(L) {
    const body = { case: S.case, time: RS.time, field: L.field, kind: L.kind };
    if (L.kind === 'patches') body.patches = L.patches;
    if (L.kind === 'slice' || L.kind === 'vectors') Object.assign(body, planeOf(L));
    if (L.kind === 'vectors') { body.count = L.count; body.scale = L.scale; }
    if (L.kind === 'iso') { body.of = L.of; body.value = L.value; }
    if (L.kind === 'streamlines') { body.seed = L.seedPatch ? { patch: L.seedPatch } : { from: L.from, to: L.to }; body.count = L.count; }
    return body;
  }
  function buildPart(L, p) {
    if (!p.n) return null;
    const g = new THREE.BufferGeometry();
    g.setAttribute('position', new THREE.BufferAttribute(decode(p.positions, Float32Array), 3));
    g.setIndex(new THREE.BufferAttribute(decode(p.index, Uint32Array), 1));
    const scalars = decode(p.scalars, Float32Array);
    let obj;
    if (p.kind === 'tri') {
      g.setAttribute('uv', new THREE.BufferAttribute(new Float32Array(scalars.length * 2), 2));
      const lit = L.kind === 'patches' || L.kind === 'iso';
      if (lit) g.computeVertexNormals();
      const Mat = lit ? THREE.MeshLambertMaterial : THREE.MeshBasicMaterial;
      const mat = new Mat({ color: 0xffffff, map: texture || colourTexture(), side: THREE.DoubleSide, transparent: true, opacity: L.opacity });
      obj = new THREE.Mesh(g, mat);
    } else {
      g.setAttribute('color', new THREE.BufferAttribute(new Float32Array(scalars.length * 3), 3));
      obj = new THREE.LineSegments(g, new THREE.LineBasicMaterial({ vertexColors: true, transparent: true, opacity: L.opacity }));
    }
    obj.visible = L.visible;
    obj.userData = { kind: 'res', layer: L.id };
    groups.res.add(obj);
    return { obj, scalars, kind: p.kind, range: p.range, name: p.name };
  }
  async function loadLayer(L) {
    if (!RS.time || !S.case) return;
    if (L.scene) { await loadSceneFrame(RS.time); return; }
    L.error = null; L.loading = true; RS.busy++; ctx.busy(true, 'Reading ' + (KIND_NAME[L.kind] || 'layer').toLowerCase() + '…');
    try {
      const d = await post('results/surface', requestOf(L));
      clearObjects(L);
      for (const p of d.parts) { const part = buildPart(L, p); if (part) L.parts.push(part); }
      L.count_ = d.parts.reduce((a, p) => a + (p.n || 0), 0);
      if (d.parts[0] && d.parts[0].isoRange) L.isoRange = d.parts[0].isoRange;
      if (!L.parts.length) L.error = L.kind === 'iso' ? 'nothing at this value' : 'nothing to show here';
    } catch (e) { L.error = e.message; clearObjects(L); }
    L.loading = false; RS.busy--; if (RS.busy <= 0) { RS.busy = 0; ctx.busy(false); }
    applyColours(); renderLayers(); renderScale();
  }
  const timers = {};
  function loadSoon(L, ms) { clearTimeout(timers[L.id]); timers[L.id] = setTimeout(() => loadLayer(L), ms === undefined ? 160 : ms); }

  // the range of each shown quantity: given by hand, the span of what is on screen, or that
  // span without its extreme 1 percent at each end (a few outlying cells otherwise use up the colours)
  function rangeOf(fid) {
    const r = RS.ranges[fid];
    if (r && r.mode === 'fixed' && isFinite(r.min) && isFinite(r.max) && r.max > r.min) return [r.min, r.max];
    if (r && r.mode === 'robust') {
      const parts = [];
      for (const L of RS.layers) if (L.field === fid && L.visible) for (const p of L.parts) parts.push(p.scalars);
      const total = parts.reduce((a, s) => a + s.length, 0);
      if (total > 20) {
        const stride = Math.max(1, Math.floor(total / 40000));
        const sample = [];
        for (const s of parts) for (let i = 0; i < s.length; i += stride) sample.push(s[i]);
        sample.sort((a, b) => a - b);
        const a = sample[Math.floor(0.01 * (sample.length - 1))], b = sample[Math.ceil(0.99 * (sample.length - 1))];
        if (b > a) return [a, b];
      }
    }
    let lo = Infinity, hi = -Infinity;
    for (const L of RS.layers) {
      if (L.field !== fid || !L.visible) continue;
      for (const p of L.parts) if (p.range) { lo = Math.min(lo, p.range[0]); hi = Math.max(hi, p.range[1]); }
    }
    if (!(hi > lo)) { if (lo === Infinity) return [0, 1]; const d = Math.abs(lo) > 0 ? Math.abs(lo) * 0.01 : 1; return [lo - d, hi + d]; }
    return [lo, hi];
  }
  function applyColours() {
    if (!texture) colourTexture();
    const lin = new THREE.Color();
    for (const L of RS.layers) {
      const r = rangeOf(L.field); const span = Math.max(r[1] - r[0], 1e-300);
      for (const p of L.parts) {
        p.obj.visible = L.visible;
        p.obj.material.opacity = L.opacity;
        if (p.kind === 'tri') {
          const uv = p.obj.geometry.getAttribute('uv'); const a = uv.array; const s = p.scalars;
          // keep clear of the texture's edge texels so the extremes are not blended away
          for (let i = 0; i < s.length; i++) { a[2 * i] = 0.002 + 0.996 * Math.min(1, Math.max(0, (s[i] - r[0]) / span)); a[2 * i + 1] = 0.5; }
          uv.needsUpdate = true;
          p.obj.material.map = texture; p.obj.material.needsUpdate = true;
        } else {
          const col = p.obj.geometry.getAttribute('color'); const a = col.array; const s = p.scalars;
          for (let i = 0; i < s.length; i++) {
            const c = mapColour((s[i] - r[0]) / span);
            lin.setRGB(c[0], c[1], c[2], THREE.SRGBColorSpace);
            a[3 * i] = lin.r; a[3 * i + 1] = lin.g; a[3 * i + 2] = lin.b;
          }
          col.needsUpdate = true;
        }
      }
    }
    drawLegend();
  }
  function drawLegend() {
    drawTimeLabel();
    const L = RS.layers.find((x) => x.id === RS.selected) || RS.layers.find((x) => x.visible);
    if (!L || S.mode !== 'results') { legend.hidden = true; return; }
    const r = rangeOf(L.field);
    const n = RS.levels > 1 ? RS.levels : 32;
    const stops = [];
    for (let i = 0; i < n; i++) {
      const c = css(mapColour(RS.levels > 1 ? (i + 0.5) / n : i / (n - 1)));
      if (RS.levels > 1) stops.push(c + ' ' + (100 * i / n) + '%', c + ' ' + (100 * (i + 1) / n) + '%'); else stops.push(c + ' ' + (100 * i / (n - 1)) + '%');
    }
    const ticks = [0, 0.25, 0.5, 0.75, 1].map((t) => '<span>' + esc(num(r[0] + t * (r[1] - r[0]))) + '</span>').join('');
    legend.innerHTML = '<div class="title">' + esc(fieldTitle(L.field)) + '</div><div class="bar" style="background:linear-gradient(to right,' + stops.join(',') + ')"></div><div class="ticks">' + ticks + '</div>'
      + '<div class="small muted">' + ({ fixed: 'fixed range', robust: 'range without the extreme 1 %' }[(RS.ranges[L.field] || {}).mode] || 'range of what is shown')
      + (RS.label.pos === 'none' ? ' · time ' + esc(RS.time) : '') + '</div>';
    legend.hidden = false;
  }

  // ------------------------------------------------------ the time label --
  // The solution time as it is drawn on every frame: a fixed number of decimals for the whole list of times (so the
  // label does not jump about from frame to frame), with its unit; iterations for a steady run.
  const timeLabelBox = document.createElement('div');
  timeLabelBox.id = 'resTimeLabel'; timeLabelBox.hidden = true;
  Object.assign(timeLabelBox.style, { position: 'absolute', zIndex: 3, padding: '4px 10px', borderRadius: '6px', pointerEvents: 'none',
    font: '600 20px ui-monospace, SFMono-Regular, Menlo, Consolas, monospace', background: 'color-mix(in srgb, var(--panel) 82%, transparent)',
    border: '1px solid var(--line)', whiteSpace: 'pre' });
  (legend.parentElement || document.body).appendChild(timeLabelBox);
  function timesNow() {
    if (RS.source !== 'saved') { const sc = currentScene(); return sc ? sc.times : []; }
    return RS.info ? RS.info.times : [];
  }
  function timeDigits(times) {
    let d = 0;
    for (const t of times) {
      const str = String(t);
      if (/e/i.test(str)) { const v = Math.abs(Number(str)); if (v > 0) d = Math.max(d, Math.ceil(-Math.log10(v)) + 2); continue; }
      const k = str.indexOf('.'); if (k >= 0) d = Math.max(d, str.length - k - 1);
    }
    return Math.min(d, 6);
  }
  function timeText(t) {
    if (t === null || t === undefined) return '';
    if (RS.info && RS.info.iterating) return 'iteration ' + Math.round(Number(t));
    return 't = ' + Number(t).toFixed(timeDigits(timesNow())) + ' s';
  }
  function drawTimeLabel() {
    const pos = RS.label.pos;
    if (S.mode !== 'results' || !RS.layers.length || !RS.time || pos === 'none') { timeLabelBox.hidden = true; return; }
    timeLabelBox.textContent = (RS.label.title ? RS.label.title + '\n' : '') + timeText(RS.time);
    const st = timeLabelBox.style; st.top = st.bottom = st.left = st.right = '';
    if (pos.startsWith('top')) st.top = '52px'; else st.bottom = pos.endsWith('right') ? '150px' : '34px';
    if (pos.endsWith('left')) st.left = '12px'; else st.right = '12px';
    timeLabelBox.hidden = false;
  }

  // -------------------------------------------------------- adding layers --
  // two fluids: the phase fraction (alpha.<fluid 1>)
  function alphaField() { const f = RS.info && RS.info.fields.find((x) => /^alpha\.[A-Za-z]\w*$/.test(x.id)); return f ? f.id : null; }
  function defaultField() { return has('U') ? 'U' : (has('p') ? 'p' : (RS.info.fields[0] ? RS.info.fields[0].id : 'p')); }
  function newLayer(kind, extra) {
    const L = Object.assign({ id: ++RS.seq, kind, field: defaultField(), visible: true, opacity: 1, parts: [], open: true }, extra || {});
    L.name = L.name || KIND_NAME[kind] + ' ' + L.id;
    RS.layers.push(L); RS.selected = L.id;
    return L;
  }
  async function addLayer(kind, preset) {
    if (!RS.info || !RS.time) { toast('No saved results to show yet'); return; }
    const names = RS.info.patches.map((p) => p.name);
    let L;
    if (kind === 'patches') {
      const walls = names.filter((n) => !/inlet|outlet|farfield|far_field|freestream|symm|periodic|cyclic/i.test(n));
      L = newLayer('patches', { patches: walls.length ? walls : names, field: has('p') ? 'p' : defaultField() });
    } else if (kind === 'slice') {
      L = newLayer('slice', { axis: 'z', pos: 0.5, normal: [0, 0, 1] });
    } else if (kind === 'vectors') {
      L = newLayer('vectors', { axis: 'z', pos: 0.5, normal: [0, 0, 1], count: 1500, scale: 1 });
    } else if (kind === 'streamlines') {
      const seed = names.find((n) => /inlet|inflow/i.test(n)) || names[0];
      L = newLayer('streamlines', { seedPatch: seed, from: bounds()[0], to: bounds()[1], count: 80 });
    } else if (kind === 'iso') {
      const of = (preset && preset.of) || (has('Q') ? 'Q' : defaultField());
      L = newLayer('iso', { of, value: 0, name: preset && preset.name });
      renderLayers();
      try {
        const st = await api('results/stats', { case: S.case, time: RS.time, field: of });
        L.stats = st; L.value = (preset && preset.value !== undefined) ? preset.value : ((preset && preset.percentile) ? st.percentiles[preset.percentile] : st.percentiles['50']);
      } catch (e) { L.error = e.message; }
    }
    renderLayers();
    await loadLayer(L);
    if (RS.layers.length === 1) ctx.fitView();
  }
  function removeLayer(L) {
    clearObjects(L); RS.layers = RS.layers.filter((x) => x !== L);
    if (RS.selected === L.id) RS.selected = RS.layers.length ? RS.layers[RS.layers.length - 1].id : null;
    applyColours(); renderLayers(); renderScale();
  }

  // ----------------------------------------------------------------- panel --
  function render() {
    if (!S.case) { panel.innerHTML = '<p class="muted small">Open a case to look at its results.</p>'; legend.hidden = true; drawTimeLabel(); return; }
    const info = RS.info;
    if (!info) { panel.innerHTML = '<p class="muted small">Loading…</p>'; return; }
    const scene = RS.source !== 'saved';
    if (!scene && !RS.scenes.length && (!info.times.length || (info.times.length === 1 && info.times[0] === '0' && !info.fields.length))) {
      panel.innerHTML = '<p class="muted small">This case has no saved results yet.</p><div class="row buttons"><button class="btn primary" id="resSetup">Open Simulation</button><button class="btn" id="resReload">Look again</button></div>';
      $('#resSetup').onclick = () => ctx.setMode('solve');
      $('#resReload').onclick = () => refresh(null);
      legend.hidden = true; drawTimeLabel(); return;
    }
    const times = timesNow();
    let h = '<div class="row"><b>Results</b><span class="grow"></span>' + (info.running ? '<span class="chip run">solver running</span>' : '') + '</div>';
    if (RS.scenes.length) {
      // the saved results, or one of the views recorded during the run (many more times, read from small files)
      h += '<div class="row"><label>Show</label><select id="resSource" class="grow" title="The saved results, or a view recorded during the run">'
        + '<option value="saved"' + (scene ? '' : ' selected') + '>Saved results (' + info.times.length + ' times)</option>'
        + RS.scenes.map((x) => '<option value="' + esc(x.name) + '"' + (x.name === RS.source ? ' selected' : '') + '>Recorded view ' + esc(x.name) + ' (' + x.times.length + ' times)</option>').join('')
        + '</select></div>';
    }
    h += '<div class="row timerow"><label>Time</label><button class="btn ghost" id="resPrev" title="Earlier time">&#9664;</button><select id="resTime" class="grow">'
      + times.map((t) => '<option value="' + esc(t) + '"' + (t === RS.time ? ' selected' : '') + '>' + esc(t) + '</option>').join('') + '</select>'
      + '<button class="btn ghost" id="resNext" title="Later time">&#9654;</button><button class="btn ghost" id="resLatest" title="Look for new results and go to the latest">Latest</button></div>';
    if (times.length > 1) {
      h += '<div class="row timerow"><label>Animate</label>'
        + '<button class="btn ghost" id="resPlay" title="Step through the times, from the first">' + (RS.play ? 'Stop' : 'Play') + '</button>'
        + '<button class="btn ghost" id="resRecord" title="Step through the times and save every frame: numbered image files in the case folder (images/), and a video of them"' + (RS.play ? ' disabled' : '') + '>Record</button>'
        + '<select id="resFps" title="Frames per second" class="grow">' + [1, 2, 5, 10, 15, 24, 30].map((f) => '<option value="' + f + '"' + (f === RS.fps ? ' selected' : '') + '>' + f + ' per second</option>').join('') + '</select></div>'
        + (RS.play ? '<div class="small muted" id="resPlayNote">' + esc(RS.play.note || '') + '</div>' : '');
    }
    if (scene) {
      const sc = currentScene();
      h += '<p class="small muted">Recorded during the run' + (sc ? ' every ' + (sc.every === 'time' ? esc(sc.interval) + ' s' : esc(sc.steps) + (info.iterating ? ' iterations' : ' time steps')) + ', ' + esc(fmtBytes(sc.bytes)) + ' on disk' : '')
        + '. It shows what was recorded; to change the picture, show the saved results, set it up and save it again under the same name.</p>';
    } else {
      h += '<div class="subhead">Add to the view</div><div class="row buttons">'
        + '<button class="btn" data-add="patches" title="Boundary surfaces coloured by a quantity">Surface</button>'
        + '<button class="btn" data-add="slice" title="A plane through the flow">Plane cut</button>'
        + '<button class="btn" data-add="iso" title="The surface where a quantity has one value">Iso-surface</button>'
        + '<button class="btn" data-add="streamlines" title="Lines that follow the velocity">Streamlines</button>'
        + '<button class="btn" data-add="vectors" title="Velocity arrows on a plane">Vectors</button></div>'
        + '<div class="row buttons"><button class="btn ghost" id="resVortexQ" title="Iso-surface of the Q criterion coloured by speed: shows vortices">Vortices (Q)</button>'
        + '<button class="btn ghost" id="resVortexL" title="Iso-surface of the lambda-2 criterion coloured by speed">Vortices (lambda-2)</button>'
        + (alphaField() ? '<button class="btn ghost" id="resFreeSurface" title="Two fluids: the surface where the phase fraction is 0.5, coloured by speed">Free surface</button>' : '') + '</div>';
    }
    h += '<div id="resLayers"></div>';
    h += '<details class="group" id="resScaleGroup"' + (RS.scaleOpen ? ' open' : '') + '><summary>Colour scale</summary><div class="body" id="resScale"></div></details>';
    h += '<details class="group" id="resPicGroup"' + (RS.picOpen ? ' open' : '') + '><summary>Pictures and video</summary><div class="body" id="resPic"></div></details>';
    if (!scene) {
      h += '<details class="group" id="resRecGroup"' + (RS.recOpen ? ' open' : '') + '><summary>Record this view during the run</summary><div class="body" id="resRec"></div></details>';
      h += '<details class="group" id="resReportGroup"' + (RS.reportOpen ? ' open' : '') + '><summary>Surface report</summary><div class="body" id="resReport"></div></details>';
      h += '<details class="group" id="resLineGroup"' + (RS.lineOpen ? ' open' : '') + '><summary>Plot along a line</summary><div class="body" id="resLine"></div></details>';
    }
    h += '<div class="row buttons"><label class="check small"><input type="checkbox" id="resOutlineOn"' + (RS.outlineOff ? '' : ' checked') + '> outline of the geometry</label>'
      + (scene ? '' : '<button class="btn ghost" id="resClear">Remove all</button>') + '</div>';
    panel.innerHTML = h;
    if ($('#resSource')) $('#resSource').onchange = () => setSource($('#resSource').value);
    $('#resTime').onchange = () => goTo($('#resTime').value);
    const step = (d) => { const i = times.indexOf(RS.time) + d; if (i >= 0 && i < times.length) goTo(times[i]); };
    $('#resPrev').onclick = () => step(-1); $('#resNext').onclick = () => step(1);
    $('#resLatest').onclick = async () => {
      if (!scene) { refresh(null); return; }
      await loadScenes(); const sc = currentScene();
      render(); if (sc && sc.times.length) await loadSceneFrame(sc.times[sc.times.length - 1]);
    };
    if ($('#resPlay')) {
      $('#resPlay').onclick = () => { if (RS.play) RS.play.stop = true; else playTimes(false); };
      $('#resRecord').onclick = () => playTimes(true);
      $('#resFps').onchange = () => { RS.fps = +$('#resFps').value; };
    }
    $$('[data-add]', panel).forEach((b) => b.onclick = () => addLayer(b.dataset.add));
    if ($('#resVortexQ')) $('#resVortexQ').onclick = () => addLayer('iso', { of: 'Q', percentile: '95', name: 'Vortices (Q)' });
    if ($('#resVortexL')) $('#resVortexL').onclick = () => addLayer('iso', { of: 'Lambda2', percentile: '5', name: 'Vortices (lambda-2)' });
    if ($('#resFreeSurface')) $('#resFreeSurface').onclick = () => addLayer('iso', { of: alphaField(), value: 0.5, name: 'Free surface' });
    $('#resScaleGroup').ontoggle = () => { RS.scaleOpen = $('#resScaleGroup').open; };
    $('#resPicGroup').ontoggle = () => { RS.picOpen = $('#resPicGroup').open; };
    if (!scene) {
      $('#resRecGroup').ontoggle = () => { RS.recOpen = $('#resRecGroup').open; };
      $('#resLineGroup').ontoggle = () => { RS.lineOpen = $('#resLineGroup').open; drawLineMarker(); };
      renderLine();
      $('#resReportGroup').ontoggle = () => { RS.reportOpen = $('#resReportGroup').open; };
      $('#resClear').onclick = () => { for (const L of RS.layers.slice()) clearObjects(L); RS.layers = []; RS.selected = null; applyColours(); renderLayers(); renderScale(); };
    }
    $('#resOutlineOn').onchange = () => { RS.outlineOff = !$('#resOutlineOn').checked; groups.resOutline.visible = !RS.outlineOff && S.mode === 'results'; };
    renderLayers(); renderScale(); renderPictures(); if (!scene) { renderRecord(); renderReport(); }
  }
  const fmtBytes = (n) => { n = +n || 0; for (const u of ['bytes', 'kB', 'MB', 'GB']) { if (n < 1000 || u === 'GB') return u === 'bytes' ? n + ' bytes' : (+n.toPrecision(3)) + ' ' + u; n /= 1000; } return ''; };

  // the time label, the title and the image format of the saved pictures; a single picture; the video of a recording
  function renderPictures() {
    const host = $('#resPic'); if (!host) return;
    const lb = RS.label, m = RS.lastMovie;
    host.innerHTML = '<div class="row"><label>Time label</label><select id="resLabelPos" class="grow">'
      + [['top-left', 'Top left'], ['top-right', 'Top right'], ['bottom-left', 'Bottom left'], ['bottom-right', 'Bottom right, above the scale'], ['none', 'Small, under the colour scale']]
        .map((o) => '<option value="' + o[0] + '"' + (o[0] === lb.pos ? ' selected' : '') + '>' + o[1] + '</option>').join('') + '</select></div>'
      + '<div class="row"><label>Title</label><input type="text" id="resLabelTitle" class="grow" placeholder="(none)" value="' + esc(lb.title) + '"></div>'
      + '<div class="row"><label>Images</label><select id="resImageFormat" class="grow"><option value="png"' + (lb.format === 'png' ? ' selected' : '') + '>PNG (exact colours)</option>'
      + '<option value="jpg"' + (lb.format === 'jpg' ? ' selected' : '') + '>JPEG (smaller files)</option></select></div>'
      + '<div class="row buttons"><button class="btn" id="resSnapshot" title="The view now, with its time and colour scale, as the next numbered image in images/snapshots of the case">Snapshot</button>'
      + '<button class="btn ghost" id="resMakeVideo"' + (m && m.frames > 1 ? '' : ' disabled') + ' title="The frames of the last recording as an animated GIF and WebP (and an MP4 when ffmpeg is installed), made by the server next to the frames">Make video</button></div>'
      + (m ? '<p class="small muted">Last recording: ' + m.frames + ' frames in ' + esc(m.folder) + (m.stitched ? '; ' + esc(Object.values(m.stitched.written).join(', ')) : '') + '</p>' : '')
      + '<p class="small muted">Record saves every frame as images/&lt;name&gt;/frame_0001.' + (lb.format === 'jpg' ? 'jpg' : 'png') + ', frame_0002 ... in the case folder: any tool can stitch them (guide, Movies).</p>';
    $('#resLabelPos').onchange = () => { lb.pos = $('#resLabelPos').value; drawLegend(); };
    $('#resLabelTitle').onchange = () => { lb.title = $('#resLabelTitle').value.trim(); drawTimeLabel(); };
    $('#resImageFormat').onchange = () => { lb.format = $('#resImageFormat').value; renderPictures(); };
    $('#resSnapshot').onclick = snapshotToFile;
    $('#resMakeVideo').onclick = makeVideo;
  }

  // "Record this view during the run": the visible layers, the camera and the colours, saved with the solver setup
  function renderRecord() {
    const host = $('#resRec'); if (!host) return;
    const r = RS.rec, it = RS.info && RS.info.iterating;
    let h = '<p class="small muted">The run writes the surfaces of the visible layers (not the whole flow) every N ' + (it ? 'iterations' : 'time steps or every given interval of solution time')
      + ': small files, so many more frames than saved results. Streamlines cannot be recorded.</p>'
      + '<div class="row"><label>Name</label><input type="text" id="resRecName" class="grow" spellcheck="false" value="' + esc(r.name) + '"></div>';
    if (!it) {
      h += '<div class="row"><label>Every</label><select id="resRecEvery" class="grow"><option value="steps"' + (r.every === 'steps' ? ' selected' : '') + '>N time steps</option>'
        + '<option value="time"' + (r.every === 'time' ? ' selected' : '') + '>interval of solution time</option></select></div>';
    }
    h += (it || r.every === 'steps'
      ? '<div class="row"><label>N</label><input type="number" id="resRecSteps" min="1" step="1" class="grow" value="' + esc(r.steps) + '"><span class="small muted">' + (it ? 'iterations' : 'time steps') + '</span></div>'
      : '<div class="row"><label>Interval</label><input type="text" id="resRecInterval" class="grow" value="' + esc(r.interval) + '"><span class="small muted">s</span></div>')
      + '<div class="row buttons"><button class="btn" id="resRecSave" title="Keep this view in the case\'s solver setup; the run records it">Save for the run</button></div>'
      + (r.note ? '<p class="small">' + esc(r.note) + '</p>' : '');
    if (RS.scenes.length) {
      h += '<table class="sreview"><tr><th>View</th><th>Every</th><th>Recorded</th><th></th></tr>' + RS.scenes.map((x) => '<tr><td>' + esc(x.name) + (x.record ? '' : ' (off)') + '</td><td>'
        + (x.every === 'time' && !it ? esc(x.interval) + ' s' : esc(x.steps) + (it ? ' it.' : ' steps')) + '</td><td>' + x.times.length + ' times, ' + esc(fmtBytes(x.bytes)) + '</td>'
        + '<td><a href="#" data-scene-show="' + esc(x.name) + '">show</a> · <a href="#" data-scene-use="' + esc(x.name) + '" title="Fill in the name and interval above to save the view again under this name">edit</a> · <a href="#" data-scene-del="' + esc(x.name) + '">remove</a></td></tr>').join('') + '</table>';
    }
    host.innerHTML = h;
    $('#resRecName').onchange = () => { r.name = $('#resRecName').value.trim(); };
    if ($('#resRecEvery')) $('#resRecEvery').onchange = () => { r.every = $('#resRecEvery').value; renderRecord(); };
    if ($('#resRecSteps')) $('#resRecSteps').onchange = () => { r.steps = Math.max(1, Math.round(+$('#resRecSteps').value || 1)); };
    if ($('#resRecInterval')) $('#resRecInterval').onchange = () => { const v = parseFloat($('#resRecInterval').value); if (v > 0) r.interval = v; };
    $('#resRecSave').onclick = () => { r.name = $('#resRecName').value.trim(); if ($('#resRecSteps')) r.steps = Math.max(1, Math.round(+$('#resRecSteps').value || 1));
      if ($('#resRecInterval')) { const v = parseFloat($('#resRecInterval').value); if (v > 0) r.interval = v; } saveScene(); };
    $$('[data-scene-show]', host).forEach((a) => a.onclick = (ev) => { ev.preventDefault(); setSource(a.dataset.sceneShow); });
    $$('[data-scene-del]', host).forEach((a) => a.onclick = (ev) => { ev.preventDefault(); removeScene(a.dataset.sceneDel); });
    $$('[data-scene-use]', host).forEach((a) => a.onclick = (ev) => {
      ev.preventDefault(); const x = RS.scenes.find((q) => q.name === a.dataset.sceneUse); if (!x) return;
      Object.assign(r, { name: x.name, every: x.every, steps: x.steps, interval: x.interval }); renderRecord();
    });
  }

  const slider = (id, v) => '<input type="range" min="0" max="1000" value="' + Math.round(1000 * v) + '" data-k="' + id + '" class="grow">';
  function layerBody(L) {
    if (L.scene) {
      // a layer of a recorded view: what was recorded, shown as it is (its colours can still be changed)
      const what = L.kind === 'iso' ? 'Surface where ' + fieldOf(L.of).label + ' = ' + num(L.value)
        : (L.kind === 'patches' ? 'Patches ' + (L.patches || []).join(', ') : 'Plane through (' + (L.origin || []).map(num).join(', ') + '), normal (' + (L.normal || []).map(num).join(', ') + ')');
      return '<p class="small muted">' + esc(what) + '; coloured by ' + esc(fieldTitle(L.field)) + '.</p>'
        + '<div class="row"><label>Opacity</label>' + slider('opacity', L.opacity) + '</div>' + (L.error ? '<p class="small bad">' + esc(L.error) + '</p>' : '');
    }
    let b = '<div class="row"><label>' + (L.kind === 'streamlines' || L.kind === 'vectors' ? 'Coloured by' : (L.kind === 'iso' ? 'Coloured by' : 'Quantity')) + '</label><select class="grow" data-k="field">' + fieldOptions(L.field) + '</select></div>';
    if (L.kind === 'patches') {
      const on = new Set(L.patches);
      b += '<div class="subhead">Patches</div><div class="checks">' + RS.info.patches.map((p) => '<label class="check"><input type="checkbox" data-k="patch" data-name="' + esc(p.name) + '"' + (on.has(p.name) ? ' checked' : '') + '> ' + esc(p.name) + '</label>').join('') + '</div>';
    }
    if (L.kind === 'slice' || L.kind === 'vectors') {
      b += '<div class="row"><label>Plane</label><select data-k="axis" class="grow">' + [['x', 'Normal to X'], ['y', 'Normal to Y'], ['z', 'Normal to Z'], ['custom', 'Given normal']].map((o) => '<option value="' + o[0] + '"' + (o[0] === L.axis ? ' selected' : '') + '>' + o[1] + '</option>').join('') + '</select></div>';
      if (L.axis === 'custom') b += '<div class="row"><label>Normal</label><span class="vec grow">' + [0, 1, 2].map((i) => '<input type="text" data-k="normal" data-i="' + i + '" value="' + esc(L.normal[i]) + '">').join('') + '</span></div>';
      const p = planeOf(L); const k = { x: 0, y: 1, z: 2 }[L.axis];
      b += '<div class="row"><label>Position</label>' + slider('pos', L.pos) + (k !== undefined ? '<input type="text" data-k="posValue" class="short" value="' + esc(num(p.origin[k])) + '">' : '') + '</div>';
    }
    if (L.kind === 'vectors') {
      b += '<div class="row"><label>Arrows</label><input type="text" data-k="count" class="short" value="' + esc(L.count) + '"><label class="tight">Length</label><input type="text" data-k="scale" class="short" value="' + esc(L.scale) + '"></div>';
    }
    if (L.kind === 'iso') {
      b += '<div class="row"><label>Surface of</label><select class="grow" data-k="of">' + fieldOptions(L.of) + '</select></div>';
      b += '<div class="row"><label>Value</label><input type="text" data-k="value" class="grow" value="' + esc(num(L.value)) + '"></div>';
      if (L.stats) {
        const q = L.stats.percentiles;
        b += '<div class="row"><label>Pick</label><span class="small">' + ['5', '25', '50', '75', '95', '99'].map((k) => '<a href="#" data-k="pct" data-p="' + k + '" title="' + esc(num(q[k])) + '">' + k + '%</a>').join(' · ') + '</span></div>'
          + '<p class="small muted">Spans ' + esc(num(L.stats.min)) + ' to ' + esc(num(L.stats.max)) + '. The links set the value below which that share of the volume lies.</p>';
      }
    }
    if (L.kind === 'streamlines') {
      b += '<div class="row"><label>Start from</label><select data-k="seedPatch" class="grow"><option value="">a line between two points</option>' + RS.info.patches.map((p) => '<option value="' + esc(p.name) + '"' + (p.name === L.seedPatch ? ' selected' : '') + '>patch ' + esc(p.name) + '</option>').join('') + '</select></div>';
      if (!L.seedPatch) {
        b += '<div class="row"><label>From</label><span class="vec grow">' + [0, 1, 2].map((i) => '<input type="text" data-k="from" data-i="' + i + '" value="' + esc(num(L.from[i])) + '">').join('') + '</span></div>'
          + '<div class="row"><label>To</label><span class="vec grow">' + [0, 1, 2].map((i) => '<input type="text" data-k="to" data-i="' + i + '" value="' + esc(num(L.to[i])) + '">').join('') + '</span></div>';
      }
      b += '<div class="row"><label>Lines</label><input type="text" data-k="count" class="short" value="' + esc(L.count) + '"></div>';
    }
    b += '<div class="row"><label>Opacity</label>' + slider('opacity', L.opacity) + '</div>';
    if (L.error) b += '<p class="small bad">' + esc(L.error) + '</p>';
    return b;
  }
  function renderLayers() {
    const host = $('#resLayers');
    if (!host) return;
    if (!RS.layers.length) { host.innerHTML = '<p class="small muted">Nothing in the view yet. Add a surface, a plane cut or an iso-surface above. Click a coloured surface in the view to read the value there.</p>'; drawLegend(); return; }
    host.innerHTML = RS.layers.map((L) => '<details class="group rlayer' + (L.id === RS.selected ? ' sel' : '') + '" data-id="' + L.id + '"' + (L.open ? ' open' : '') + '><summary>'
      + '<input type="checkbox" data-k="visible"' + (L.visible ? ' checked' : '') + ' title="Show or hide"> <span class="name">' + esc(L.name) + '</span> <span class="muted small">' + esc(fieldOf(L.field).label) + (L.loading ? ' · reading…' : '') + '</span>'
      + '<button class="btn ghost small rdel" data-k="remove" title="Remove this layer">&#10005;</button></summary><div class="body">' + layerBody(L) + '</div></details>').join('');
    $$('details.rlayer', host).forEach((d) => {
      const L = RS.layers.find((x) => x.id === +d.dataset.id);
      d.ontoggle = () => { L.open = d.open; };
      d.querySelector('summary').addEventListener('click', () => { if (RS.selected !== L.id) { RS.selected = L.id; $$('details.rlayer', host).forEach((x) => x.classList.toggle('sel', x === d)); drawLegend(); renderScale(); } });
    });
    drawLegend();
  }
  // one delegated handler for the layer inputs
  panel.addEventListener('click', (ev) => {
    const t = ev.target;
    const d = t.closest ? t.closest('details.rlayer') : null;
    if (!d || !t.dataset) return;
    const L = RS.layers.find((x) => x.id === +d.dataset.id);
    if (!L) return;
    if (t.dataset.k === 'remove') { ev.preventDefault(); removeLayer(L); }
    if (t.dataset.k === 'pct') { ev.preventDefault(); L.value = L.stats.percentiles[t.dataset.p]; renderLayers(); loadLayer(L); }
    if (t.dataset.k === 'visible') { ev.stopPropagation(); }
  });
  panel.addEventListener('input', (ev) => {
    const t = ev.target;
    const d = t.closest ? t.closest('details.rlayer') : null;
    if (!d || t.type !== 'range') return;
    const L = RS.layers.find((x) => x.id === +d.dataset.id);
    if (!L) return;
    const v = +t.value / 1000;
    if (t.dataset.k === 'opacity') { L.opacity = Math.max(0.05, v); applyColours(); }
    if (t.dataset.k === 'pos') {
      L.pos = v;
      const box = d.querySelector('[data-k="posValue"]'); const k = { x: 0, y: 1, z: 2 }[L.axis];
      if (box && k !== undefined) box.value = num(planeOf(L).origin[k]);
      loadSoon(L);
    }
  });
  panel.addEventListener('change', (ev) => {
    const t = ev.target;
    const d = t.closest ? t.closest('details.rlayer') : null;
    if (!d || !t.dataset || !t.dataset.k || t.type === 'range') return;
    const L = RS.layers.find((x) => x.id === +d.dataset.id);
    if (!L) return;
    const k = t.dataset.k;
    const number = (text, fallback) => { const v = parseFloat(text); return isFinite(v) ? v : fallback; };
    if (k === 'visible') { L.visible = t.checked; applyColours(); return; }
    if (L.scene) return;                    // (a recorded layer shows what was recorded)
    if (k === 'field') { L.field = t.value; RS.selected = L.id; }
    else if (k === 'patch') { L.patches = $$('input[data-k="patch"]', d).filter((x) => x.checked).map((x) => x.dataset.name); }
    else if (k === 'axis') { L.axis = t.value; }
    else if (k === 'normal' || k === 'from' || k === 'to') { L[k] = $$('input[data-k="' + k + '"]', d).sort((a, b) => a.dataset.i - b.dataset.i).map((x) => number(x.value, 0)); }
    else if (k === 'posValue') {
      const b = bounds(); const i = { x: 0, y: 1, z: 2 }[L.axis];
      if (i !== undefined && b[1][i] > b[0][i]) L.pos = Math.min(1, Math.max(0, (number(t.value, b[0][i]) - b[0][i]) / (b[1][i] - b[0][i])));
    }
    else if (k === 'count') { L.count = Math.max(2, Math.round(number(t.value, L.count))); }
    else if (k === 'scale') { L.scale = Math.max(0.01, number(t.value, L.scale)); }
    else if (k === 'value') { L.value = number(t.value, L.value); }
    else if (k === 'seedPatch') { L.seedPatch = t.value; }
    else if (k === 'of') {
      L.of = t.value; L.stats = null;
      api('results/stats', { case: S.case, time: RS.time, field: L.of }).then((st) => { L.stats = st; L.value = st.percentiles['50']; renderLayers(); loadLayer(L); }).catch((e) => { L.error = e.message; renderLayers(); });
      renderLayers(); return;
    }
    renderLayers(); renderScale(); loadLayer(L);
  });

  function renderScale() {
    const host = $('#resScale');
    if (!host) return;
    const L = RS.layers.find((x) => x.id === RS.selected);
    let h = '<div class="row"><label>Colours</label><select id="resCmap" class="grow">' + CMAPS.map((o) => '<option value="' + o[0] + '"' + (o[0] === RS.cmap ? ' selected' : '') + '>' + o[1] + '</option>').join('') + '</select></div>'
      + '<div class="row"><label></label><label class="check small"><input type="checkbox" id="resReverse"' + (RS.reverse ? ' checked' : '') + '> reversed</label></div>'
      + '<div class="row"><label>Bands</label><select id="resLevels" class="grow">' + [[0, 'Smooth'], [8, '8'], [12, '12'], [16, '16'], [24, '24'], [32, '32']].map((o) => '<option value="' + o[0] + '"' + (o[0] === RS.levels ? ' selected' : '') + '>' + o[1] + '</option>').join('') + '</select></div>';
    if (L) {
      const r = RS.ranges[L.field] || { mode: 'all' }; const shown = rangeOf(L.field); const fixed = r.mode === 'fixed';
      h += '<div class="subhead">Range of ' + esc(fieldOf(L.field).label) + '</div>'
        + '<div class="row"><label>Range</label><select id="resRange" class="grow">' + [['all', 'Everything shown'], ['robust', 'Without the extreme 1 %'], ['fixed', 'Fixed']].map((o) => '<option value="' + o[0] + '"' + (o[0] === (r.mode || 'all') ? ' selected' : '') + '>' + o[1] + '</option>').join('') + '</select></div>'
        + '<div class="row"><label>From</label><input type="text" id="resMin" class="grow" value="' + esc(num(shown[0])) + '"' + (fixed ? '' : ' disabled') + '></div>'
        + '<div class="row"><label>To</label><input type="text" id="resMax" class="grow" value="' + esc(num(shown[1])) + '"' + (fixed ? '' : ' disabled') + '></div>';
    } else h += '<p class="small muted">Select a layer to set its range.</p>';
    host.innerHTML = h;
    $('#resCmap').onchange = () => { RS.cmap = $('#resCmap').value; colourTexture(); applyColours(); };
    $('#resReverse').onchange = () => { RS.reverse = $('#resReverse').checked; colourTexture(); applyColours(); };
    $('#resLevels').onchange = () => { RS.levels = +$('#resLevels').value; colourTexture(); applyColours(); };
    if (L) {
      const set = () => {
        const mode = $('#resRange').value; const shown = rangeOf(L.field);
        const lo = parseFloat($('#resMin').value), hi = parseFloat($('#resMax').value);
        RS.ranges[L.field] = { mode, min: isFinite(lo) ? lo : shown[0], max: isFinite(hi) ? hi : shown[1] };
        applyColours(); renderScale();
      };
      $('#resRange').onchange = set; $('#resMin').onchange = set; $('#resMax').onchange = set;
    }
  }

  function renderReport() {
    const host = $('#resReport');
    if (!host || !RS.info) return;
    const rp = RS.report || { field: has('p') ? 'p' : defaultField(), patches: RS.info.patches.map((p) => p.name), rows: null };
    RS.report = rp;
    const on = new Set(rp.patches);
    let h = '<div class="row"><label>Quantity</label><select id="resRepField" class="grow">' + fieldOptions(rp.field) + '</select></div>'
      + '<div class="checks">' + RS.info.patches.map((p) => '<label class="check"><input type="checkbox" data-rep="' + esc(p.name) + '"' + (on.has(p.name) ? ' checked' : '') + '> ' + esc(p.name) + '</label>').join('') + '</div>'
      + '<div class="row buttons"><button class="btn" id="resRepRun">Report</button></div>';
    if (rp.rows) {
      h += '<table class="sreview"><tr><th>Patch</th><th>Area, m2</th><th>Min</th><th>Mean</th><th>Max</th></tr>'
        + rp.rows.map((r) => '<tr><td>' + esc(r.patch) + '</td><td>' + esc(num(r.area)) + '</td><td>' + esc(num(r.min)) + '</td><td><b>' + esc(num(r.mean)) + '</b></td><td>' + esc(num(r.max)) + '</td></tr>').join('') + '</table>'
        + '<p class="small muted">' + esc(fieldTitle(rp.shown)) + ' at time ' + esc(rp.time) + '. The mean is weighted by area.</p>';
    }
    host.innerHTML = h;
    $('#resRepField').onchange = () => { rp.field = $('#resRepField').value; };
    $('#resRepRun').onclick = async () => {
      rp.patches = $$('input[data-rep]', host).filter((x) => x.checked).map((x) => x.dataset.rep);
      try {
        const d = await post('results/report', { case: S.case, time: RS.time, field: rp.field, patches: rp.patches });
        rp.rows = d.rows; rp.shown = rp.field; rp.time = RS.time;
      } catch (e) { toast('Error: ' + e.message, 6000); }
      renderReport();
    };
  }

  // ------------------------------------------------------ recorded views --
  // A view recorded during the run: its layers are read from the small surface files the run wrote at each recorded
  // time (results/sceneframe); no volume data is read. The layers of the saved results are kept aside meanwhile.
  const currentScene = () => RS.scenes.find((x) => x.name === RS.source) || null;
  async function loadScenes() {
    if (!S.case) { RS.scenes = []; return; }
    try {
      const d = await api('results/scenes', { case: S.case });
      RS.scenes = d.scenes || [];
      if (RS.info) RS.info.running = d.running;
    } catch (e) { RS.scenes = []; }
  }
  function applyCamera(cam) {
    if (!cam || !cam.position || !cam.target) return false;
    camera.position.fromArray(cam.position); ctx.controls.target.fromArray(cam.target);
    if (cam.up) camera.up.fromArray(cam.up);
    if (cam.fov) { camera.fov = cam.fov; camera.updateProjectionMatrix(); }
    ctx.controls.update();
    return true;
  }
  function cameraNow() {
    return { position: camera.position.toArray(), target: ctx.controls.target.toArray(), up: camera.up.toArray(), fov: camera.fov, aspect: camera.aspect };
  }
  // the layers of a scene, with the colours and the camera it was saved with
  function sceneLayers(sc) {
    for (const L of RS.layers) clearObjects(L);
    const v = sc.view || {};
    const shown = v.layers || [];
    RS.layers = sc.layers.map((d, i) => Object.assign({}, d, {
      id: ++RS.seq, parts: [], open: false, scene: i + 1,
      name: d.name || (KIND_NAME[d.kind] || 'Layer') + ' ' + (i + 1),
      visible: shown[i] && shown[i].visible === false ? false : true,
      opacity: shown[i] && isFinite(shown[i].opacity) ? shown[i].opacity : 1,
    }));
    RS.selected = RS.layers.length ? RS.layers[0].id : null;
    if (v.cmap) RS.cmap = v.cmap;
    if (v.levels !== undefined) RS.levels = +v.levels || 0;
    if (v.reverse !== undefined) RS.reverse = !!v.reverse;
    if (v.ranges) RS.ranges = JSON.parse(JSON.stringify(v.ranges));
    if (v.label) RS.label = Object.assign({}, RS.label, v.label);
    colourTexture();
    return applyCamera(v.camera);
  }
  async function loadSceneFrame(time) {
    const sc = currentScene();
    if (!sc || !time) return;
    RS.busy++; ctx.busy(true, 'Reading the recorded view…');
    try {
      const d = await post('results/sceneframe', { case: S.case, name: sc.name, time });
      RS.time = d.time;
      for (const item of d.layers) {
        const L = RS.layers.find((x) => x.scene === item.index);
        if (!L) continue;
        clearObjects(L);
        for (const p of item.parts) { const part = buildPart(L, p); if (part) L.parts.push(part); }
        L.error = item.error || (L.parts.length ? null : 'nothing recorded here at this time');
      }
    } catch (e) { toast('Error: ' + e.message, 6000); }
    RS.busy--; if (RS.busy <= 0) { RS.busy = 0; ctx.busy(false); }
    applyColours(); renderLayers();
    const sel = $('#resTime'); if (sel && sel.value !== RS.time) sel.value = RS.time;
  }
  // choose what is shown: 'saved' or the name of a recorded view
  async function setSource(name, time) {
    if (name === RS.source && RS.sceneLoaded === name && name !== 'saved') { await loadSceneFrame(time || RS.time); render(); return; }
    if (name === 'saved') {
      for (const L of RS.layers) clearObjects(L);
      RS.layers = RS.savedLayers || []; RS.savedLayers = null; RS.source = 'saved'; RS.sceneLoaded = null;
      if (RS.savedLook) { Object.assign(RS, RS.savedLook); RS.savedLook = null; colourTexture(); }
      RS.selected = RS.layers.length ? RS.layers[RS.layers.length - 1].id : null;
      RS.time = null;                                  // (the saved layers are read again for the saved time)
      await refresh(RS.savedTime || null);
      return;
    }
    await loadScenes();
    const sc = RS.scenes.find((x) => x.name === name);
    if (!sc) { toast('No recorded view named ' + name); return; }
    if (!sc.times.length) { toast(name + ' has no recorded times yet: it is recorded while the solver runs'); render(); return; }
    if (RS.source === 'saved') {
      // the saved results' layers and colours are kept for the way back
      RS.savedLayers = RS.layers; RS.savedTime = RS.time;
      RS.savedLook = { cmap: RS.cmap, levels: RS.levels, reverse: RS.reverse, ranges: RS.ranges, label: Object.assign({}, RS.label) };
      for (const L of RS.layers) for (const p of L.parts) groups.res.remove(p.obj);
      RS.layers = [];
    }
    RS.source = name; RS.sceneLoaded = name;
    const placed = sceneLayers(sc);
    render();
    await loadSceneFrame(time && sc.times.includes(time) ? time : sc.times[sc.times.length - 1]);
    render();
    if (!placed && S.mode === 'results') ctx.fitView();
  }
  async function goTo(time) {
    if (RS.source === 'saved') await refresh(time); else await loadSceneFrame(time);
  }
  // the view as a scene for the run: its visible layers, the camera and the colours
  function sceneOfView() {
    const layers = [], shown = [];
    for (const L of RS.layers) {
      if (!L.visible) continue;
      if (L.kind === 'streamlines') throw new Error('streamlines need the whole volume: they cannot be recorded during the run (hide them, or record arrows on a plane)');
      const d = { kind: L.kind, field: L.field, name: L.name };
      if (L.kind === 'slice' || L.kind === 'vectors') Object.assign(d, planeOf(L));
      if (L.kind === 'vectors') Object.assign(d, { count: L.count, scale: L.scale });
      if (L.kind === 'iso') Object.assign(d, { of: L.of, value: L.value });
      if (L.kind === 'patches') d.patches = L.patches.slice();
      layers.push(d); shown.push({ visible: true, opacity: L.opacity });
    }
    if (!layers.length) throw new Error('nothing visible in the view to record');
    return { layers, view: { cmap: RS.cmap, levels: RS.levels, reverse: RS.reverse, ranges: JSON.parse(JSON.stringify(RS.ranges)),
      camera: cameraNow(), layers: shown, label: Object.assign({}, RS.label) } };
  }
  async function saveScene() {
    const r = RS.rec;
    let sc;
    try { sc = sceneOfView(); } catch (e) { toast(e.message, 7000); return; }
    Object.assign(sc, { every: r.every, steps: r.steps, interval: r.interval, record: true });
    try {
      ctx.busy(true, 'Saving the view for the run…');
      const d = await post('results/scene', { case: S.case, name: r.name, scene: sc, time: RS.time });
      RS.scenes = d.scenes || [];
      r.note = r.name + ': ' + d.disk + (d.problems && d.problems.length ? '. ' + d.problems.map((p) => p.message).join('; ') : '')
        + '. It is recorded from the next start of the run (Simulation lists it under Recorded views).';
    } catch (e) { toast('Error: ' + e.message, 8000); } finally { ctx.busy(false); }
    render();
  }
  async function removeScene(name) {
    try { const d = await post('results/scene_remove', { case: S.case, name }); RS.scenes = d.scenes || []; } catch (e) { toast('Error: ' + e.message, 6000); return; }
    if (RS.source === name) await setSource('saved'); else render();
  }
  // a picture of the view now, as the next numbered image in images/snapshots/
  async function snapshotToFile() {
    if (!RS.layers.length) { toast('Nothing in the view yet'); return; }
    try {
      const out = await post('results/frame', { case: S.case, name: 'snapshots', index: 'next', image: imageOf(snapshot()) });
      toast('Saved ' + out.file + ' in ' + out.folder, 6000);
    } catch (e) { toast('Error: ' + e.message, 6000); }
  }
  // the frames of the last recording as a video file, made by the server (tools/post/stitch.py)
  async function makeVideo() {
    const m = RS.lastMovie; if (!m) return;
    try {
      ctx.busy(true, 'Making the video…');
      const r = await post('results/stitch', { case: S.case, name: m.name, fps: RS.fps });
      m.stitched = r;
      toast('Written: ' + Object.values(r.written).join(', ') + (r.notes.length ? '. ' + r.notes.join(' ') : ''), 12000);
    } catch (e) { toast('Error: ' + e.message, 8000); } finally { ctx.busy(false); }
    render();
  }
  // while the solver runs: the list of recorded times grows; looked at again every few seconds
  async function poll() {
    if (S.mode !== 'results' || !S.case || RS.play || !RS.info || RS.busy) return;
    const state = () => (RS.info.running ? 'run;' : '') + RS.scenes.map((x) => x.name + ':' + x.times.length).join(',');
    const before = state();
    await loadScenes();
    if (state() === before || RS.play) return;
    // (not while something in the panel is being typed into: a new panel would take the focus away)
    const a = document.activeElement;
    if (a && panel.contains(a) && /^(INPUT|TEXTAREA)$/.test(a.tagName)) return;
    render();
  }
  let pollTimer = null;

  // ------------------------------------------------------------ loading --
  async function loadOutline() {
    groups.resOutline.clear();
    if (!RS.time) return;
    try {
      const d = await post('results/surface', { case: S.case, time: RS.time, kind: 'outline' });
      const p = d.parts[0];
      if (!p || !p.n) return;
      const g = new THREE.BufferGeometry();
      g.setAttribute('position', new THREE.BufferAttribute(decode(p.positions, Float32Array), 3));
      g.setIndex(new THREE.BufferAttribute(decode(p.index, Uint32Array), 1));
      const lines = new THREE.LineSegments(g, new THREE.LineBasicMaterial({ color: new THREE.Color(ctx.themeColours().edge), transparent: true, opacity: 0.45 }));
      groups.resOutline.add(lines);
    } catch (e) { /* the outline is only decoration */ }
  }
  async function refresh(time) {
    if (!S.case) { RS.info = null; render(); return; }
    ctx.busy(true, 'Reading results…');
    try {
      const q = { case: S.case }; if (time && RS.source === 'saved') q.time = time;
      RS.info = await api('results/info', q);
    } catch (e) { ctx.busy(false); panel.innerHTML = '<p class="bad small">' + esc(e.message) + '</p>'; return; }
    ctx.busy(false);
    if (!RS.play) await loadScenes();
    if (RS.source !== 'saved') {
      if (currentScene()) { render(); if (time) await loadSceneFrame(time); return; }
      // (the recorded view shown was removed): back to the saved results
      for (const L of RS.layers) clearObjects(L);
      RS.layers = RS.savedLayers || []; RS.savedLayers = null; RS.source = 'saved'; RS.sceneLoaded = null; RS.time = null;
      if (RS.savedLook) { Object.assign(RS, RS.savedLook); RS.savedLook = null; colourTexture(); }
    }
    const changed = RS.time !== RS.info.time || RS.loadedCase !== S.case;
    RS.time = RS.info.time; RS.loadedCase = S.case;
    // layers keep their settings; a quantity that is not in these results falls back
    for (const L of RS.layers) if (!has(L.field)) L.field = defaultField();
    render();
    if (changed) {
      await loadOutline();
      for (const L of RS.layers) await loadLayer(L);
      if (S.mode === 'results' && !RS.play) ctx.fitView();
    }
  }

  // ------------------------------------------------------------ line plot --
  // Values of up to three quantities along a straight line between two points: a chart, the line
  // drawn in the view, and the numbers as a CSV file.
  function lineDefaults() {
    const b = bounds();
    const mid = [(b[0][0] + b[1][0]) / 2, (b[0][1] + b[1][1]) / 2, (b[0][2] + b[1][2]) / 2];
    return { from: [b[0][0], mid[1], mid[2]], to: [b[1][0], mid[1], mid[2]], fields: [defaultField()], points: 200 };
  }
  function lineMarkerClear() { const old = groups.res.getObjectByName('resLineMarker'); if (old) { groups.res.remove(old); old.geometry.dispose(); old.material.dispose(); } }
  function drawLineMarker() {
    lineMarkerClear();
    if (!RS.line || !RS.lineOpen) return;
    const g = new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(...RS.line.from), new THREE.Vector3(...RS.line.to)]);
    const m = new THREE.LineBasicMaterial({ color: 0xff3df2, depthTest: false });
    const obj = new THREE.Line(g, m); obj.name = 'resLineMarker'; obj.renderOrder = 10;
    groups.res.add(obj);
  }
  function renderLine() {
    const host = $('#resLine');
    if (!host || !RS.info) return;
    if (!RS.line) RS.line = lineDefaults();
    const L = RS.line;
    const opts = (sel) => '<option value="">-</option>' + RS.info.fields.map((f) => '<option value="' + esc(f.id) + '"' + (f.id === sel ? ' selected' : '') + '>' + esc(f.label) + '</option>').join('');
    host.innerHTML = '<div class="row"><label>From x y z</label><input type="text" id="resLineFrom" class="grow" spellcheck="false" value="' + esc(L.from.map(num).join(' ')) + '"></div>'
      + '<div class="row"><label>To x y z</label><input type="text" id="resLineTo" class="grow" spellcheck="false" value="' + esc(L.to.map(num).join(' ')) + '"></div>'
      + '<div class="row"><label>Quantities</label><select id="resLineF0" class="grow">' + opts(L.fields[0]) + '</select></div>'
      + '<div class="row"><label></label><select id="resLineF1" class="grow">' + opts(L.fields[1]) + '</select></div>'
      + '<div class="row"><label></label><select id="resLineF2" class="grow">' + opts(L.fields[2]) + '</select></div>'
      + '<div class="row"><label>Points</label><input type="number" id="resLinePoints" min="2" max="2000" value="' + L.points + '" style="width:80px">'
      + '<span class="grow"></span><button class="btn" id="resLinePlot">Plot</button><button class="btn ghost" id="resLineCsv"' + (RS.lineData ? '' : ' disabled') + ' title="The plotted numbers as a CSV file">CSV</button></div>'
      + '<div id="resLineChart"></div>' + (RS.lineNote ? '<p class="small muted">' + esc(RS.lineNote) + '</p>' : '');
    const read = () => {
      const three = (id) => { const v = $(id).value.trim().split(/[\s,;]+/).map(Number); if (v.length !== 3 || v.some((x) => !isFinite(x))) throw new Error('give three numbers: x y z'); return v; };
      L.from = three('#resLineFrom'); L.to = three('#resLineTo');
      L.fields = ['#resLineF0', '#resLineF1', '#resLineF2'].map((id) => $(id).value).filter((x) => x);
      L.points = Math.max(2, Math.min(2000, +$('#resLinePoints').value || 200));
      if (!L.fields.length) throw new Error('choose a quantity');
    };
    $('#resLinePlot').onclick = async () => {
      try {
        read(); drawLineMarker();
        ctx.busy(true, 'Reading along the line…');
        RS.lineData = await post('results/line', { case: S.case, time: RS.time, fields: L.fields, from: L.from, to: L.to, points: L.points });
        RS.lineNote = RS.lineData.inside < RS.lineData.points ? (RS.lineData.points - RS.lineData.inside) + ' of ' + RS.lineData.points + ' points lie outside the mesh (gaps in the lines)' : '';
      } catch (e) { toast('Error: ' + e.message, 6000); } finally { ctx.busy(false); }
      renderLine();
    };
    $('#resLineCsv').onclick = () => {
      const d = RS.lineData; if (!d) return;
      const head = ['distance'].concat(d.series.map((q) => q.label + (q.unit && q.unit !== '-' ? ' [' + q.unit + ']' : '')));
      const rows = d.distance.map((x, i) => [x].concat(d.series.map((q) => (q.values[i] === null ? '' : q.values[i]))).join(','));
      const blob = new Blob([head.join(',') + '\n' + rows.join('\n') + '\n'], { type: 'text/csv' });
      const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = 'line_time_' + RS.time + '.csv'; a.click();
      setTimeout(() => URL.revokeObjectURL(a.href), 60000);
    };
    if (RS.lineData) {
      lineChart($('#resLineChart'), { title: 'Along the line, time ' + RS.time, xLabel: 'distance from the first point [m]',
        series: RS.lineData.series.map((q, i) => ({ name: q.label + (q.unit && q.unit !== '-' ? ' [' + q.unit + ']' : ''), slot: i, x: RS.lineData.distance, y: q.values })) });
    }
  }

  // ------------------------------------------------------------ animation --
  // The picture with its colour scale drawn in (the scale on screen is HTML, not part of the 3D canvas).
  function snapshot() {
    ctx.drawView();
    const src = renderer.domElement;
    const c = document.createElement('canvas'); c.width = src.width; c.height = src.height;
    const g = c.getContext('2d');
    const bg = getComputedStyle(document.body).backgroundColor || '#ffffff';
    g.fillStyle = bg;
    g.fillRect(0, 0, c.width, c.height);
    g.drawImage(src, 0, 0);
    const L = RS.layers.find((x) => x.id === RS.selected) || RS.layers.find((x) => x.visible);
    if (!L) return c;
    const k = src.width / Math.max(1, src.clientWidth);                 // device pixels per CSS pixel
    const cs = getComputedStyle(legend.hidden ? document.body : legend);
    const ink = cs.color || '#000000', font = cs.fontFamily || 'sans-serif';
    const w = 320 * k, x0 = c.width - w - 20 * k, y0 = c.height - 96 * k;
    const big = RS.label.pos !== 'none';
    g.fillStyle = bg; g.globalAlpha = 0.85;
    g.fillRect(x0 - 10 * k, y0 - 24 * k, w + 20 * k, (big ? 68 : 86) * k); g.globalAlpha = 1;
    g.fillStyle = ink; g.textBaseline = 'alphabetic';
    g.font = '600 ' + (13 * k) + 'px ' + font;
    g.fillText(fieldTitle(L.field), x0, y0 - 6 * k);
    const n = RS.levels > 1 ? RS.levels : 256;
    for (let i = 0; i < n; i++) {
      g.fillStyle = css(mapColour(RS.levels > 1 ? (i + 0.5) / n : i / (n - 1)));
      g.fillRect(x0 + (w * i) / n, y0, Math.ceil(w / n) + 1, 14 * k);
    }
    const r = rangeOf(L.field);
    g.fillStyle = ink; g.font = (11 * k) + 'px ' + font;
    [0, 0.25, 0.5, 0.75, 1].forEach((t) => {
      const txt = num(r[0] + t * (r[1] - r[0]));
      g.textAlign = t === 0 ? 'left' : (t === 1 ? 'right' : 'center');
      g.fillText(txt, x0 + t * w, y0 + 30 * k);
    });
    g.textAlign = 'left';
    if (!big) { g.fillText('time ' + RS.time, x0, y0 + 48 * k); return c; }
    // the solution time, large, in a fixed-width face (the digits do not shift from frame to frame); a title above it
    const lines = (RS.label.title ? [[RS.label.title, '600 ' + (20 * k) + 'px ' + font]] : []).concat([[timeText(RS.time), '600 ' + (24 * k) + 'px ui-monospace, SFMono-Regular, Menlo, Consolas, monospace']]);
    let bw = 0;
    for (const [text, f] of lines) { g.font = f; bw = Math.max(bw, g.measureText(text).width); }
    const lh = 32 * k, pad = 10 * k, bh = lines.length * lh + pad;
    const pos = RS.label.pos;
    const bx = pos.endsWith('left') ? 16 * k : c.width - bw - 2 * pad - 16 * k;
    const by = pos.startsWith('top') ? 16 * k : (pos.endsWith('right') ? y0 - 34 * k - bh : c.height - bh - 16 * k);
    g.fillStyle = bg; g.globalAlpha = 0.85; g.fillRect(bx, by, bw + 2 * pad, bh); g.globalAlpha = 1;
    g.fillStyle = ink; g.textBaseline = 'middle';
    lines.forEach(([text, f], i) => { g.font = f; g.fillText(text, bx + pad, by + pad / 2 + (i + 0.5) * lh); });
    g.textBaseline = 'alphabetic';
    return c;
  }
  const imageOf = (c) => c.toDataURL(RS.label.format === 'jpg' ? 'image/jpeg' : 'image/png', 0.92);
  // (a short wait, not an animation frame: a hidden or headless page gets no animation frames; snapshot() draws the scene itself)
  const nextFrame = () => new Promise((res) => setTimeout(res, 30));
  const wait = (ms) => new Promise((res) => setTimeout(res, ms));
  // Step through the times from the first: the saved times, or the times of the recorded view shown. record: every
  // frame is saved as a numbered image in the case folder (images/<name>/frame_0001.png ...); a short recording is
  // then also played into a video file (WebM, made by the browser) that is offered for download; any recording can be
  // made into a video by the server afterwards (Make video).
  const BROWSER_VIDEO_FRAMES = 150;          // (the browser's video keeps every frame in memory until it is made)
  async function playTimes(record) {
    const times = timesNow().slice();
    if (RS.play || !RS.info || times.length < 2) return;
    if (!RS.layers.length) { toast('Add something to the view first (a surface, a plane cut, ...)'); return; }
    const stamp = new Date().toISOString().replace(/[-:]/g, '').replace('T', '_').slice(0, 15);
    const name = (RS.source === 'saved' ? 'movie' : RS.source) + '_' + stamp;
    RS.play = { stop: false, note: (record ? 'Recording' : 'Playing') + '…' };
    render();                                 // (Stop instead of Play, and the note; a recorded view does not redraw the panel per frame)
    // One colour scale for the whole animation: a quantity whose range follows what is shown keeps
    // the range it has now (set a fixed range first for another one). Restored afterwards.
    const kept = {};
    for (const L of RS.layers) {
      if (!L.visible || L.field in kept) continue;
      const r = RS.ranges[L.field];
      if (r && r.mode === 'fixed') continue;
      const now = rangeOf(L.field);
      if (!(now[1] > now[0])) continue;
      kept[L.field] = r ? Object.assign({}, r) : null;
      RS.ranges[L.field] = { mode: 'fixed', min: now[0], max: now[1] };
    }
    const frames = [], keep = record && times.length <= BROWSER_VIDEO_FRAMES;
    let folder = null, saved = 0;
    try {
      for (let i = 0; i < times.length && !RS.play.stop; i++) {
        RS.play.note = (record ? 'Recording' : 'Playing') + ': time ' + times[i] + ' (' + (i + 1) + ' of ' + times.length + ')';
        const note = $('#resPlayNote'); if (note) note.textContent = RS.play.note;
        const t0 = performance.now();
        await goTo(times[i]);
        await nextFrame();
        if (record) {
          const c = snapshot();
          if (keep) frames.push(c);
          const out = await post('results/frame', { case: S.case, name, index: i + 1, image: imageOf(c) });
          folder = out.folder; saved++;
        } else {
          const left = 1000 / RS.fps - (performance.now() - t0);
          if (left > 0) await wait(left);
        }
      }
      if (record && saved) {
        RS.lastMovie = { name, frames: saved, folder, video: null };
        if (frames.length > 1 && !RS.play.stop) {
          RS.play.note = 'Making the video…'; render();
          RS.lastMovie.video = await video(frames, RS.fps, name);
        }
        const v = RS.lastMovie.video;
        toast(saved + ' frames saved in ' + folder + (v ? '; the video is in your downloads (' + v + ')'
          : (keep ? '; this browser cannot make the video' : '') + '; "Make video" (Pictures and video) stitches them on the server'), 9000);
      }
    } catch (e) { toast('Error: ' + e.message, 6000); console.error(e); }
    for (const f of Object.keys(kept)) { if (kept[f]) RS.ranges[f] = kept[f]; else delete RS.ranges[f]; }
    RS.play = null; render(); renderLayers(); renderScale(); applyColours();
  }
  // the frames, each shown for 1 / fps seconds, recorded from a canvas by the browser
  async function video(frames, fps, name) {
    if (typeof MediaRecorder === 'undefined' || !frames[0].captureStream) return null;
    // (not in the browser self-tests: a recorder never finishes under their virtual clock)
    if (new URLSearchParams(location.search).has('selftest')) return null;
    const type = ['video/webm;codecs=vp9', 'video/webm;codecs=vp8', 'video/webm'].find((t) => MediaRecorder.isTypeSupported(t));
    if (!type) return null;
    const c = document.createElement('canvas'); c.width = frames[0].width; c.height = frames[0].height;
    const g = c.getContext('2d'); g.drawImage(frames[0], 0, 0);
    const stream = c.captureStream(Math.max(fps, 10));
    const rec = new MediaRecorder(stream, { mimeType: type, videoBitsPerSecond: 12e6 });
    const chunks = []; rec.ondataavailable = (ev) => { if (ev.data.size) chunks.push(ev.data); };
    const done = new Promise((res) => { rec.onstop = res; });
    rec.start();
    for (const f of frames) { g.drawImage(f, 0, 0); await wait(1000 / fps); }
    await wait(1000 / fps);
    rec.stop(); await Promise.race([done, wait(5000)]);
    if (!chunks.length) return null;
    const blob = new Blob(chunks, { type: 'video/webm' });
    const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name + '.webm'; a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 60000);
    return name + '.webm';
  }

  // ---------------------------------------------------------------- probe --
  let down = null;
  renderer.domElement.addEventListener('pointerdown', (ev) => { down = ev.button === 0 ? [ev.clientX, ev.clientY] : null; });
  renderer.domElement.addEventListener('pointerup', (ev) => {
    if (S.mode !== 'results' || !down || ev.button !== 0) return;
    const moved = Math.abs(ev.clientX - down[0]) + Math.abs(ev.clientY - down[1]); down = null;
    if (moved > 4) return;
    const r = renderer.domElement.getBoundingClientRect();
    mouse.set(((ev.clientX - r.left) / r.width) * 2 - 1, -((ev.clientY - r.top) / r.height) * 2 + 1);
    raycaster.setFromCamera(mouse, camera);
    const meshes = [];
    for (const L of RS.layers) if (L.visible) for (const p of L.parts) if (p.kind === 'tri') meshes.push(p.obj);
    const h = raycaster.intersectObjects(meshes, false)[0];
    if (!h || !h.face) return;
    const L = RS.layers.find((x) => x.id === h.object.userData.layer);
    const part = L && L.parts.find((p) => p.obj === h.object);
    if (!part) return;
    // the value at the nearest corner of the triangle that was hit
    const pos = h.object.geometry.getAttribute('position');
    let best = h.face.a, bd = Infinity;
    for (const i of [h.face.a, h.face.b, h.face.c]) {
      const dx = pos.getX(i) - h.point.x, dy = pos.getY(i) - h.point.y, dz = pos.getZ(i) - h.point.z;
      const dd = dx * dx + dy * dy + dz * dz;
      if (dd < bd) { bd = dd; best = i; }
    }
    const f = fieldOf(L.field);
    toast(f.label + ' = ' + num(part.scalars[best]) + (f.unit && f.unit !== '-' ? ' ' + f.unit : '') + '   at (' + num(h.point.x) + ', ' + num(h.point.y) + ', ' + num(h.point.z) + ')' + (part.name ? '   on ' + part.name : ''), 9000);
    if (RS.selected !== L.id) { RS.selected = L.id; renderLayers(); renderScale(); }
  });

  return {
    snapshot,
    lastMovie: () => RS.lastMovie || null,
    lastLine: () => RS.lineData || null,
    enter() {
      groups.resOutline.visible = !RS.outlineOff;
      clearInterval(pollTimer); pollTimer = setInterval(poll, 5000);
      const scene = RS.source !== 'saved';
      refresh(RS.loadedCase === S.case ? RS.time : null).then(() => { drawLegend(); if (!scene) ctx.fitView(); });
    },
    leave() { legend.hidden = true; timeLabelBox.hidden = true; clearInterval(pollTimer); pollTimer = null; },
    caseChanged() {
      for (const L of RS.layers) clearObjects(L);
      for (const L of RS.savedLayers || []) clearObjects(L);
      RS.layers = []; RS.selected = null; RS.info = null; RS.time = null; RS.ranges = {}; RS.report = null; RS.loadedCase = null;
      RS.source = 'saved'; RS.scenes = []; RS.savedLayers = null; RS.savedLook = null; RS.sceneLoaded = null; RS.lastMovie = null; RS.rec.note = '';
      groups.resOutline.clear(); legend.hidden = true; timeLabelBox.hidden = true;
      if (S.mode === 'results') refresh(null);
    },
    // (for the browser self-tests)
    scenes: () => RS.scenes, source: () => RS.source, setSource, timeText: (t) => timeText(t), label: () => RS.label,
    contextMenu(ev) {
      const menu = $('#ctxmenu');
      const items = [['Fit view', () => ctx.fitView()], ['Add a surface', () => addLayer('patches')], ['Add a plane cut', () => addLayer('slice')], ['Add an iso-surface', () => addLayer('iso')]];
      menu.innerHTML = '<div class="title">results</div>' + items.map((it, i) => '<button data-i="' + i + '">' + esc(it[0]) + '</button>').join('');
      $$('button', menu).forEach((b) => b.onclick = () => { menu.hidden = true; items[+b.dataset.i][1](); });
      menu.style.left = Math.min(ev.clientX, window.innerWidth - 240) + 'px'; menu.style.top = Math.min(ev.clientY, window.innerHeight - 200) + 'px'; menu.hidden = false;
    },
    themeChanged() {
      for (const o of groups.resOutline.children) o.material.color = new THREE.Color(ctx.themeColours().edge);
    },
  };
}
