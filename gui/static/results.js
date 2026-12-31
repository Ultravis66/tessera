// SPDX-License-Identifier: GPL-3.0-or-later
// Results tab: the saved solution drawn as layers (coloured boundary surfaces, plane cuts,
// iso-surfaces, streamlines, vector arrows), one colour scale per quantity, a probe on click,
// and a report of surface averages. The geometry and values come from the server
// (tools/post/fields.py); this module keeps the list of layers and draws them.

import { lineChart } from './chart.js';
import { init as initTurbo } from './turbo.js';
import { init as initAero } from './aero.js';
import { init as initProp } from './propeller.js';

export function init(ctx) {
  const { THREE, $, $$, esc, api, post, toast, S, groups, renderer, camera, raycaster, mouse, decode } = ctx;
  const panel = $('#resultsPanel');
  const legend = $('#resLegend');
  groups.res = new THREE.Group(); groups.res.visible = false; ctx.scene.add(groups.res);
  groups.resOutline = new THREE.Group(); groups.resOutline.visible = false; ctx.scene.add(groups.resOutline);

  const RS = {
    info: null, time: null, loadedCase: null,
    layers: [], selected: null, seq: 0, cloudFields: {},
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
  const turboPanel = initTurbo(ctx, () => RS.time);      // the Turbomachinery group (turbo.js)
  const aeroPanel = initAero(ctx, () => RS.time);        // the External aero group (aero.js)
  const propPanel = initProp(ctx, () => RS.time);        // the Propeller group (propeller.js)
  const KIND_NAME = { patches: 'Surface', slice: 'Plane cut', iso: 'Iso-surface', streamlines: 'Streamlines', vectors: 'Vectors', particles: 'Particles' };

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
  // cm: a layer's own colour map ('plasma', 'magma_r' reversed), else the common one of the panel
  function mapColour(t, cm) {
    const name = cm ? cm.replace(/_r$/, '') : RS.cmap, rev = cm ? /_r$/.test(cm) : RS.reverse;
    t = Math.min(1, Math.max(0, t));
    if (RS.levels > 1) t = Math.min(RS.levels - 1, Math.floor(t * RS.levels)) / (RS.levels - 1);
    if (rev) t = 1 - t;
    if (name === 'turbo') return turbo(t);
    const stops = STOPS[name] || STOPS.viridis;
    const x = t * (stops.length - 1); const i = Math.min(stops.length - 2, Math.floor(x)); const f = x - i;
    const a = hex(stops[i]), b = hex(stops[i + 1]);
    return [a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f, a[2] + (b[2] - a[2]) * f];
  }
  const css = (c) => 'rgb(' + Math.round(c[0] * 255) + ',' + Math.round(c[1] * 255) + ',' + Math.round(c[2] * 255) + ')';
  let texture = null;
  const layerTextures = {};          // the layers' own colour maps, by name (made again with the common texture)
  function buildTexture(cm) {
    const n = 256; const data = new Uint8Array(n * 4);
    for (let i = 0; i < n; i++) {
      const c = mapColour(i / (n - 1), cm);
      data[4 * i] = Math.round(c[0] * 255); data[4 * i + 1] = Math.round(c[1] * 255); data[4 * i + 2] = Math.round(c[2] * 255); data[4 * i + 3] = 255;
    }
    const t = new THREE.DataTexture(data, n, 1, THREE.RGBAFormat);
    t.colorSpace = THREE.SRGBColorSpace;
    t.magFilter = RS.levels > 1 ? THREE.NearestFilter : THREE.LinearFilter;
    t.minFilter = t.magFilter;
    t.wrapS = THREE.ClampToEdgeWrapping;
    t.needsUpdate = true;
    return t;
  }
  function colourTexture() {
    if (texture) texture.dispose();
    for (const k of Object.keys(layerTextures)) { layerTextures[k].dispose(); delete layerTextures[k]; }
    texture = buildTexture();
    return texture;
  }
  function textureOf(cm) {
    if (!texture) colourTexture();
    if (!cm) return texture;
    return layerTextures[cm] || (layerTextures[cm] = buildTexture(cm));
  }

  // ---------------------------------------------------------------- fields --
  // (tipStart: the leakage paths over the blade tips, coloured by where they start: tools/post/turbo.py)
  const TIP_START = { id: 'tipStart', label: 'Where the path starts over the tip (% of axial chord)', unit: '' };
  // particles (tools/post/parcels.py): the clouds of the time shown, each with quantities of its own; streamlines have
  // the time under way as one more
  const PATH_TIME = { id: 'pathTime', label: 'Residence time along the streamline', unit: 's' };
  const cloudsNow = () => (RS.info && RS.info.clouds) || [];
  const cloudOf = (L) => cloudsNow().find((c) => c.name === L.cloud) || cloudsNow()[0];
  const cloudField = (id) => { for (const c of cloudsNow()) { const f = c.fields.find((x) => x.id === id); if (f) return f; } return RS.cloudFields[id] || null; };
  const cloudOptions = (L) => { const c = cloudOf(L); return c ? c.fields.map((f) => '<option value="' + esc(f.id) + '"' + (f.id === L.field ? ' selected' : '') + '>' + esc(f.label) + '</option>').join('') : ''; };
  const fieldOf = (id) => (id === 'tipStart' ? TIP_START : null) || (id === 'pathTime' ? PATH_TIME : null) || (String(id).startsWith('pt:') ? cloudField(id) : null) || (id === '@plain' ? { id, label: 'plain grey', unit: '' } : null) || (RS.info && RS.info.fields.find((f) => f.id === id)) || { id, label: id, unit: '' };
  const turboReady = () => !!(RS.info && RS.info.fields.some((f) => String(f.id).startsWith('turbo:')));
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
      if (p.lines) { p.lines.geometry.dispose(); p.lines.material.dispose(); }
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
    // (plain grey surfaces: any field gives the triangles; p, or the first one)
    const body = { case: S.case, time: RS.time, field: L.field === '@plain' ? (has('p') ? 'p' : defaultField()) : L.field, kind: L.kind };
    if (L.kind === 'patches') body.patches = L.patches;
    if (L.kind === 'slice' || L.kind === 'vectors') Object.assign(body, planeOf(L));
    if (L.kind === 'slice' && L.meshLines) body.meshLines = true;
    if (L.kind === 'vectors') { body.count = L.count; body.scale = L.scale; }
    if (L.kind === 'iso') { body.of = L.of; body.value = L.value; body.offWalls = (L.offWalls || 0) / 1000; }
    if (L.kind === 'particles') body.cloud = L.cloud || '';
    if (L.kind === 'streamlines') { body.seed = L.seedPatch === '@tipgap' ? { tipgap: true } : L.seedPatch ? { patch: L.seedPatch } : { from: L.from, to: L.to }; body.count = L.count; }
    return body;
  }
  let roundTexture = null;
  function roundPoint() {
    // a disc, so that particles are round and not square
    if (!roundTexture) {
      const c = document.createElement('canvas'); c.width = c.height = 64; const x = c.getContext('2d');
      x.fillStyle = '#fff'; x.beginPath(); x.arc(32, 32, 30, 0, 2 * Math.PI); x.fill(); roundTexture = new THREE.CanvasTexture(c);
    }
    return roundTexture;
  }
  const LINE_OPACITY = 0.5;          // the mesh lines: the colours show through (scene_frames.py draws them the same)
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
      const mat = new Mat({ color: 0xffffff, map: textureOf(L.cmap), side: THREE.DoubleSide, transparent: true, opacity: L.opacity });
      obj = new THREE.Mesh(g, mat);
    } else if (p.kind === 'point') {
      g.setIndex(null);
      g.setAttribute('color', new THREE.BufferAttribute(new Float32Array(scalars.length * 3), 3));
      obj = new THREE.Points(g, new THREE.PointsMaterial({ size: L.size || 5, sizeAttenuation: false, map: roundPoint(), alphaTest: 0.5, vertexColors: true, transparent: true, opacity: L.opacity }));
    } else {
      g.setAttribute('color', new THREE.BufferAttribute(new Float32Array(scalars.length * 3), 3));
      obj = new THREE.LineSegments(g, new THREE.LineBasicMaterial({ vertexColors: true, transparent: true, opacity: L.opacity }));
    }
    obj.visible = L.visible;
    obj.userData = { kind: 'res', layer: L.id };
    // the mesh lines of a plane cut: they lie in the surface, which is pushed back a little so that it does not hide them
    let lines = null;
    if (p.lineCount) {
      const lg = new THREE.BufferGeometry();
      lg.setAttribute('position', new THREE.BufferAttribute(decode(p.linePositions, Float32Array), 3));
      lg.setIndex(new THREE.BufferAttribute(decode(p.lines, Uint32Array), 1));
      lines = new THREE.LineSegments(lg, new THREE.LineBasicMaterial({ color: 0x21262b, transparent: true, opacity: LINE_OPACITY * L.opacity }));
      lines.userData = { kind: 'res', layer: L.id };
      Object.assign(obj.material, { polygonOffset: true, polygonOffsetFactor: 1, polygonOffsetUnits: 1 });
      obj.add(lines);
    }
    groups.res.add(obj);
    return { obj, lines, scalars, kind: p.kind, range: p.range, name: p.name };
  }
  async function loadLayer(L) {
    if (!RS.time || !S.case) return;
    if (L.scene) { await loadSceneFrame(RS.time); return; }
    L.error = null; L.loading = true; RS.busy++; if (!RS.play) ctx.busy(true, 'Reading ' + (KIND_NAME[L.kind] || 'layer').toLowerCase() + '…');
    const request = requestOf(L);
    const current = () => S.case === request.case && RS.time === request.time && RS.layers.includes(L);
    try {
      const d = await post('results/surface', request);
      if (!current()) return;
      clearObjects(L);
      for (const p of d.parts) { const part = buildPart(L, p); if (part) L.parts.push(part); }
      L.count_ = d.parts.reduce((a, p) => a + (p.n || 0), 0);
      if (L.kind === 'particles') L.shown = d.parts[0] && d.parts[0].kind === 'point' ? { n: d.parts[0].n, of: d.parts[0].of } : null;
      if (L.kind === 'streamlines') L.residence = (d.parts[0] || {}).residence || null;
      if (d.parts[0] && d.parts[0].isoRange) L.isoRange = d.parts[0].isoRange;
      if (!L.parts.length) L.error = L.kind === 'iso' ? 'no surface at this value' : 'nothing to show here';
    } catch (e) { if (current()) { L.error = e.message; clearObjects(L); } }
    finally {
      L.loading = false;
      if (--RS.busy <= 0) { RS.busy = 0; ctx.busy(false); }
    }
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
        if (p.lines && !p.lines.userData.pic) p.lines.material.opacity = LINE_OPACITY * L.opacity;       // (the picture style sets its own)
        if (p.kind === 'point') p.obj.material.size = L.size || 5;
        if (p.kind === 'tri' && L.field === '@plain') {
          // plain light grey (the walls round paths or cuts coloured by something else)
          if (p.obj.material.map) { p.obj.material.map = null; p.obj.material.color.set(0xc9ccd1); p.obj.material.needsUpdate = true; }
        } else if (p.kind === 'tri') {
          if (!p.obj.material.map) p.obj.material.color.set(0xffffff);
          // (picture style shows a copy with one point per triangle corner: the values go into the layer's own
          // geometry, then through its index into the copy, else the copy shows the colours of other points)
          const own = (p.obj.userData.pic && p.obj.userData.pic.geometry) || p.obj.geometry;
          const uv = own.getAttribute('uv'); const a = uv.array; const s = p.scalars;
          // keep clear of the texture's edge texels so the extremes are not blended away
          for (let i = 0; i < s.length; i++) { a[2 * i] = 0.002 + 0.996 * Math.min(1, Math.max(0, (s[i] - r[0]) / span)); a[2 * i + 1] = 0.5; }
          uv.needsUpdate = true;
          const shown = p.obj.geometry;
          if (shown !== own && own.index && shown.getAttribute('uv')) {
            const b = shown.getAttribute('uv'); const idx = own.index.array;
            if (b.count === idx.length) { for (let i = 0; i < idx.length; i++) { b.array[2 * i] = a[2 * idx[i]]; b.array[2 * i + 1] = 0.5; } b.needsUpdate = true; }
          }
          p.obj.material.map = textureOf(L.cmap); p.obj.material.needsUpdate = true;
        } else {
          const col = p.obj.geometry.getAttribute('color'); const a = col.array; const s = p.scalars;
          for (let i = 0; i < s.length; i++) {
            const c = mapColour((s[i] - r[0]) / span, L.cmap);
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
    const coloured = (x) => x.field !== '@plain';
    const L = [RS.layers.find((x) => x.id === RS.selected)].filter((x) => x && coloured(x))[0] || RS.layers.find((x) => x.visible && coloured(x));
    if (!L || S.mode !== 'results') { legend.hidden = true; return; }
    const r = rangeOf(L.field);
    const n = RS.levels > 1 ? RS.levels : 32;
    const stops = [];
    for (let i = 0; i < n; i++) {
      const c = css(mapColour(RS.levels > 1 ? (i + 0.5) / n : i / (n - 1), L.cmap));
      if (RS.levels > 1) stops.push(c + ' ' + (100 * i / n) + '%', c + ' ' + (100 * (i + 1) / n) + '%'); else stops.push(c + ' ' + (100 * i / (n - 1)) + '%');
    }
    const ticks = [0, 0.25, 0.5, 0.75, 1].map((t) => '<span>' + esc(num(r[0] + t * (r[1] - r[0]))) + '</span>').join('');
    legend.innerHTML = '<div class="title">' + esc(fieldTitle(L.field)) + '</div><div class="bar" style="background:linear-gradient(to right,' + stops.join(',') + ')"></div><div class="ticks">' + ticks + '</div>'
      + '<div class="small muted">' + ({ fixed: 'fixed range', robust: 'range without the outer 1 % of values' }[(RS.ranges[L.field] || {}).mode] || 'range of the visible layers')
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
  // three or more fluids: a fraction each, and a surface of each
  function alphaFields() { return RS.info ? RS.info.fields.filter((x) => /^alpha\.[A-Za-z]\w*$/.test(x.id) && x.group === 'solution').map((x) => x.id) : []; }
  function defaultField() { const own = RS.info.fields.find((x) => /^U\.\w+$/.test(x.id)); return has('U') ? 'U' : own ? own.id : (has('p') ? 'p' : (RS.info.fields[0] ? RS.info.fields[0].id : 'p')); }
  function newLayer(kind, extra) {
    const L = Object.assign({ id: ++RS.seq, kind, field: defaultField(), visible: true, opacity: 1, parts: [], open: true }, extra || {});
    L.name = L.name || KIND_NAME[kind] + ' ' + L.id;
    RS.layers.push(L); RS.selected = L.id;
    return L;
  }
  async function addLayer(kind, preset) {
    if (S.case && RS.loadedCase !== S.case) { toast('The results of this case are still loading'); return; }
    if (!RS.info || !RS.time) { toast('No saved results yet'); return; }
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
    } else if (kind === 'particles') {
      const c = cloudsNow()[0];
      if (!c) { toast('No particles are saved at this time'); return; }
      L = newLayer('particles', { cloud: c.name, field: (c.fields[0] || {}).id, size: 5, name: c.tracks ? 'Particle paths' : 'Particles' });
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
    if (!S.case) { panel.innerHTML = '<p class="muted small">Open a case to view its results.</p>'; legend.hidden = true; drawTimeLabel(); return; }
    const info = RS.info;
    if (!info) { panel.innerHTML = '<p class="muted small">Loading…</p>'; return; }
    const scene = RS.source !== 'saved';
    const flows = has('U') || !info.fields.length;                  // (a solid has no velocity: nothing to follow, no blades, no wing)
    const moves = flows || info.fields.some((f) => /^U\.\w+$/.test(f.id));      // (several phases: a velocity of each, none of all)
    if (!scene && !RS.scenes.length && (!info.times.length || (info.times.length === 1 && info.times[0] === '0' && !info.fields.length))) {
      panel.innerHTML = '<p class="muted small">This case has no saved results yet.</p><div class="row buttons"><button class="btn primary" id="resSetup">Open Simulation</button><button class="btn" id="resReload">Refresh</button></div>';
      $('#resSetup').onclick = () => ctx.setMode('solve');
      $('#resReload').onclick = () => refresh(null);
      legend.hidden = true; drawTimeLabel(); return;
    }
    const times = timesNow();
    const follow = scene && info.running && times.length > 0;
    let h = '<div class="row"><b>Results</b><span class="grow"></span>' + (info.running ? '<span class="chip run">solver running</span>' : '') + '</div>';
    if (RS.scenes.length) {
      // the saved results, or one of the views recorded during the run (many more times, read from small files)
      h += '<div class="row"><label>Show</label><select id="resSource" class="grow" title="The saved results, or a view recorded during the run"' + (RS.play ? ' disabled' : '') + '>'
        + '<option value="saved"' + (scene ? '' : ' selected') + '>Saved results (' + info.times.length + ' times)</option>'
        + RS.scenes.map((x) => '<option value="' + esc(x.name) + '"' + (x.name === RS.source ? ' selected' : '') + '>Recorded view ' + esc(x.name) + ' (' + x.times.length + ' times)</option>').join('')
        + '</select></div>';
    }
    h += '<div class="row timerow"><label>Time</label><button class="btn ghost" id="resPrev" title="Earlier time">&#9664;</button><select id="resTime" class="grow">'
      + times.map((t) => '<option value="' + esc(t) + '"' + (t === RS.time ? ' selected' : '') + '>' + esc(t) + '</option>').join('') + '</select>'
      + '<button class="btn ghost" id="resNext" title="Later time">&#9654;</button><button class="btn ghost" id="resLatest" title="Load the latest results">Latest</button></div>';
    if (times.length > 1 || follow || RS.play) {
      h += '<div class="row timerow"><label>Animate</label>'
        + '<button class="btn ghost" id="resPlay" title="Play all time steps from the first"' + (!RS.play && times.length < 2 ? ' disabled' : '') + '>' + (RS.play ? 'Stop' : 'Play') + '</button>'
        + '<button class="btn ghost" id="resRecord" title="Save numbered images of the current view' + (follow ? ' and follow new samples until the solver finishes' : '') + '"' + (RS.play ? ' disabled' : '') + '>Record</button>'
        + '<select id="resFps" title="Frames per second" class="grow">' + [1, 2, 5, 10, 15, 24, 30, 60, 120].map((f) => '<option value="' + f + '"' + (f === RS.fps ? ' selected' : '') + '>' + f + ' per second</option>').join('') + '</select></div>'
        + (RS.play ? '<div class="small muted" id="resPlayNote">' + esc(RS.play.note || '') + '</div>' : '');
    }
    if (scene) {
      const sc = currentScene();
      h += '<p class="small muted">Recorded during the run' + (sc ? ' every ' + (sc.every === 'time' ? esc(sc.interval) + ' s' : esc(sc.steps) + (info.iterating ? ' iterations' : ' time steps')) + ', ' + esc(fmtBytes(sc.bytes)) + ' on disk' : '')
        + '. To change the view, switch to the saved results, adjust it and save it again under the same name.</p>';
    } else {
      h += '<div class="subhead">Add a layer</div><div class="row buttons">'
        + '<button class="btn" data-add="patches" title="Boundary surfaces coloured by a quantity">Surface</button>'
        + '<button class="btn" data-add="slice" title="A plane through the volume mesh">Plane cut</button>'
        + '<button class="btn" data-add="iso" title="Surface of constant value">Iso-surface</button>'
        + (moves ? '<button class="btn" data-add="streamlines" title="Streamlines of the velocity field">Streamlines</button>'
          + '<button class="btn" data-add="vectors" title="Velocity arrows on a plane">Vectors</button>' : '')
        + (cloudsNow().length ? '<button class="btn" data-add="particles" title="The particles (or, in a steady run, their trajectories), coloured by velocity, diameter, temperature or residence time">Particles</button>' : '') + '</div>'
        + '<div class="row buttons">' + (flows ? '<button class="btn ghost" id="resVortexQ" title="Iso-surface of the Q-criterion coloured by velocity magnitude">Vortices (Q)</button>'
          + '<button class="btn ghost" id="resVortexL" title="Iso-surface of the lambda-2 criterion coloured by velocity magnitude">Vortices (lambda-2)</button>' : '')
        + (alphaField() && alphaFields().length < 3 ? '<button class="btn ghost" id="resFreeSurface" title="Two-phase flow: iso-surface of volume fraction 0.5, coloured by velocity magnitude">Free surface</button>' : '')
        + (alphaFields().length > 2 ? alphaFields().map((id) => '<button class="btn ghost" data-surfaceof="' + esc(id) + '" title="The surface around this fluid: where its phase fraction is 0.5, coloured by speed">Surface of ' + esc(id.slice(6)) + '</button>').join('') : '') + '</div>';
    }
    h += '<div id="resLayers"></div>';
    h += '<details class="group" id="resScaleGroup"' + (RS.scaleOpen ? ' open' : '') + '><summary>Colour scale</summary><div class="body" id="resScale"></div></details>';
    h += '<details class="group" id="resPicGroup"' + (RS.picOpen ? ' open' : '') + '><summary>Images and video</summary><div class="body" id="resPic"></div></details>';
    if (!scene) {
      h += '<details class="group" id="resRecGroup"' + (RS.recOpen ? ' open' : '') + '><summary>Record this view during the run</summary><div class="body" id="resRec"></div></details>';
      h += '<details class="group" id="resReportGroup"' + (RS.reportOpen ? ' open' : '') + '><summary>Surface report</summary><div class="body" id="resReport"></div></details>';
      h += '<details class="group" id="resLineGroup"' + (RS.lineOpen ? ' open' : '') + '><summary>Line plot</summary><div class="body" id="resLine"></div></details>';
      if (flows) h += '<div class="subhead">Application-specific reports</div>';
      if (flows) h += '<details class="group" id="resTurboGroup"' + (RS.turboOpen ? ' open' : '') + '><summary>Axial turbomachinery</summary><div class="body" id="resTurbo"></div></details>';
      if (flows) h += '<details class="group" id="resAeroGroup"' + (RS.aeroOpen ? ' open' : '') + '><summary>External aerodynamics</summary><div class="body" id="resAero"></div></details>';
      if (flows) h += '<details class="group" id="resPropGroup"' + (RS.propOpen ? ' open' : '') + '><summary>Propeller and rotor performance</summary><div class="body" id="resProp"></div></details>';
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
    if (RS.play) {
      for (const id of ['resTime', 'resPrev', 'resNext', 'resLatest']) $('#' + id).disabled = true;
    }
    if ($('#resPlay')) {
      $('#resPlay').onclick = () => { if (RS.play) RS.play.stop = true; else playTimes(false); };
      $('#resRecord').onclick = () => playTimes(true);
      $('#resFps').onchange = () => { RS.fps = +$('#resFps').value; };
    }
    $$('[data-add]', panel).forEach((b) => b.onclick = () => addLayer(b.dataset.add));
    if ($('#resVortexQ')) $('#resVortexQ').onclick = () => addLayer('iso', { of: 'Q', percentile: '95', name: 'Vortices (Q)' });
    if ($('#resVortexL')) $('#resVortexL').onclick = () => addLayer('iso', { of: 'Lambda2', percentile: '5', name: 'Vortices (lambda-2)' });
    $$('[data-surfaceof]', panel).forEach((b) => b.onclick = () => addLayer('iso', { of: b.dataset.surfaceof, value: 0.5, name: 'Surface of ' + b.dataset.surfaceof.slice(6) }));
    if ($('#resFreeSurface')) $('#resFreeSurface').onclick = () => addLayer('iso', { of: alphaField(), value: 0.5, name: 'Free surface' });
    $('#resScaleGroup').ontoggle = () => { RS.scaleOpen = $('#resScaleGroup').open; };
    $('#resPicGroup').ontoggle = () => { RS.picOpen = $('#resPicGroup').open; };
    if (!scene) {
      $('#resRecGroup').ontoggle = () => { RS.recOpen = $('#resRecGroup').open; };
      $('#resLineGroup').ontoggle = () => { RS.lineOpen = $('#resLineGroup').open; drawLineMarker(); };
      renderLine();
      $('#resReportGroup').ontoggle = () => { RS.reportOpen = $('#resReportGroup').open; };
      if (flows) {                                                  // (read when opened: the guess reads the whole mesh)
        $('#resTurboGroup').ontoggle = () => { RS.turboOpen = $('#resTurboGroup').open; if (RS.turboOpen) turboPanel.render($('#resTurbo')); };
        if (RS.turboOpen) turboPanel.render($('#resTurbo'));
        $('#resAeroGroup').ontoggle = () => { RS.aeroOpen = $('#resAeroGroup').open; if (RS.aeroOpen) aeroPanel.render($('#resAero')); };
        if (RS.aeroOpen) aeroPanel.render($('#resAero'));
        $('#resPropGroup').ontoggle = () => { RS.propOpen = $('#resPropGroup').open; if (RS.propOpen) propPanel.render($('#resProp')); };
        if (RS.propOpen) propPanel.render($('#resProp'));
      }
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
      + '<p class="small muted">Record saves every frame as images/&lt;name&gt;/frame_0001.' + (lb.format === 'jpg' ? 'jpg' : 'png') + ', frame_0002 ... in the case folder. Make video stitches them with Python.</p>';
    $('#resLabelPos').onchange = () => { lb.pos = $('#resLabelPos').value; drawLegend(); };
    $('#resLabelTitle').onchange = () => { lb.title = $('#resLabelTitle').value.trim(); drawTimeLabel(); };
    $('#resImageFormat').onchange = () => { lb.format = $('#resImageFormat').value; renderPictures(); };
    $('#resSnapshot').onclick = snapshotToFile;
    $('#resMakeVideo').onclick = makeVideo;
    renderServerVideo(host);
  }

  // "Video…": the frames of a recorded view (a snapshot) drawn by the server and stitched into a video in the case:
  // pictures/<name>/frame_0001.png ... and pictures/<name>.mp4 (with ffmpeg) or .avi, and .gif (tools/post/video.py)
  function renderServerVideo(host) {
    const v = RS.video || (RS.video = { name: '', fps: 30, every: 1, fromResults: false, meshLines: false, size: '', status: null, timer: null });
    if (!v.name && RS.scenes.length) v.name = (RS.scenes.find((x) => x.name === RS.source) || RS.scenes[0]).name;
    const div = document.createElement('div');
    let h = '<div class="subhead">Video (rendered on the server)</div>';
    if (!RS.scenes.length) {
      h += '<p class="small muted">Set up a snapshot first: Simulation tab, Snapshots ("New snapshot"), or "Record this view during the run" below. Its frames are rendered here from the recorded data or from the saved results.</p>';
    } else {
      const st = v.status;
      h += '<div class="row"><label>View</label><select id="resVidName" class="grow">' + RS.scenes.map((x) => '<option value="' + esc(x.name) + '"' + (x.name === v.name ? ' selected' : '') + '>'
          + esc(x.name) + ' (' + x.times.length + ' recorded)</option>').join('') + '</select></div>'
        + '<div class="row"><label>Frames per second</label><input type="text" id="resVidFps" class="grow" value="' + esc(v.fps) + '"></div>'
        + '<div class="row"><label>Every</label><input type="text" id="resVidEvery" class="grow" value="' + esc(v.every) + '"><span class="small muted">th frame</span></div>'
        + '<div class="row"><label>Size</label><input type="text" id="resVidSize" class="grow" placeholder="1280 wide (the view\'s shape)" value="' + esc(v.size) + '"></div>'
        + '<div class="row"><label class="check small" style="white-space:normal" title="Use every saved time instead of the frames recorded during the run, for a run without recordings or a view added afterwards">'
        + '<input type="checkbox" id="resVidResults"' + (v.fromResults ? ' checked' : '') + '> from the saved results</label></div>'
        + '<div class="row"><label class="check small" title="Draw the mesh lines on all plane cuts of the view. A view saved with mesh lines shows them without this.">'
        + '<input type="checkbox" id="resVidLines"' + (v.meshLines ? ' checked' : '') + '> Mesh lines</label></div>'
        + '<div class="row buttons"><button class="btn" id="resVidMake"' + (st && st.running ? ' disabled' : '') + '>' + (st && st.running ? 'Making…' : 'Make video') + '</button></div>';
      if (st) {
        const vids = Object.entries(st.videos || {});
        h += '<p class="small' + (st.failed ? ' bad' : ' muted') + '">' + (st.running ? 'Drawing: ' : (st.failed ? 'Failed: ' : 'Done: ')) + st.frames + ' frames in ' + esc(st.folder)
          + (vids.length ? '<br>' + vids.map(([k, p]) => esc(k.toUpperCase()) + ' ' + esc(p)).join('<br>') : '') + '</p>'
          + ((st.failed || st.running) && st.log && st.log.length ? '<p class="small muted">' + esc(st.log.slice(-3).join(' · ')) + '</p>' : '');
      }
    }
    div.innerHTML = h;
    host.appendChild(div);
    if (!RS.scenes.length) return;
    $('#resVidName').onchange = () => { v.name = $('#resVidName').value; v.status = null; renderPictures(); };
    $('#resVidFps').onchange = () => { const f = parseFloat($('#resVidFps').value); if (f > 0 && f <= 120) v.fps = f; };
    $('#resVidEvery').onchange = () => { v.every = Math.max(1, Math.round(+$('#resVidEvery').value || 1)); };
    $('#resVidSize').onchange = () => { v.size = $('#resVidSize').value.trim(); };
    $('#resVidResults').onchange = () => { v.fromResults = $('#resVidResults').checked; };
    $('#resVidLines').onchange = () => { v.meshLines = $('#resVidLines').checked; };
    $('#resVidMake').onclick = async () => {
      try {
        v.status = await post('results/video', { case: S.case, name: v.name, fps: v.fps, every: v.every, size: v.size || null, fromResults: v.fromResults, meshLines: v.meshLines });
      } catch (e) { toast('Error: ' + e.message, 9000); return; }
      renderPictures();
      const casePath = S.case;
      clearInterval(v.timer);
      v.timer = setInterval(async () => {
        if (S.case !== casePath) { clearInterval(v.timer); return; }
        try { v.status = await api('results/video_status', { case: casePath, name: v.name }); } catch (e) { clearInterval(v.timer); return; }
        if (!v.status.running) {
          clearInterval(v.timer);
          toast(v.status.failed ? 'The video failed: ' + (v.status.log || []).slice(-1).join('') : 'Video made: ' + Object.values(v.status.videos || {}).join(', '), 10000);
        }
        if ($('#resPic')) renderPictures();
      }, 2000);
    };
  }

  // "Record this view during the run": the visible layers, the camera and the colours, saved with the solver setup
  function renderRecord() {
    const host = $('#resRec'); if (!host) return;
    const r = RS.rec, it = RS.info && RS.info.iterating;
    let h = '<p class="small muted">The run writes the surfaces of the visible layers (not the full solution) every N ' + (it ? 'iterations' : 'time steps or at a fixed interval of solution time')
      + '. Open the recorded view and click Record to save its frames as images. Streamlines need saved results.</p>'
      + '<div class="row"><label>Name</label><input type="text" id="resRecName" class="grow" spellcheck="false" value="' + esc(r.name) + '"></div>';
    if (!it) {
      h += '<div class="row"><label>Every</label><select id="resRecEvery" class="grow"><option value="steps"' + (r.every === 'steps' ? ' selected' : '') + '>N time steps</option>'
        + '<option value="time"' + (r.every === 'time' ? ' selected' : '') + '>interval of solution time</option></select></div>';
    }
    h += (it || r.every === 'steps'
      ? '<div class="row"><label>N</label><input type="number" id="resRecSteps" min="1" step="1" class="grow" value="' + esc(r.steps) + '"><span class="small muted">' + (it ? 'iterations' : 'time steps') + '</span></div>'
      : '<div class="row"><label>Interval</label><input type="text" id="resRecInterval" class="grow" value="' + esc(r.interval) + '"><span class="small muted">s</span></div>')
      + '<div class="row buttons"><button class="btn" id="resRecSave" title="Store this view in the solver setup; it is recorded during the run">Save for the run</button></div>'
      + (r.note ? '<p class="small">' + esc(r.note) + '</p>' : '');
    if (RS.scenes.length) {
      h += '<table class="sreview"><tr><th>View</th><th>Every</th><th>Recorded</th><th></th></tr>' + RS.scenes.map((x) => '<tr><td>' + esc(x.name) + (x.record ? '' : ' (off)') + '</td><td>'
        + (x.every === 'time' && !it ? esc(x.interval) + ' s' : (x.every === 'degrees' && !it ? esc(x.degrees) + '°' : esc(x.steps) + (it ? ' it.' : ' steps'))) + '</td><td>' + x.times.length + ' times, ' + esc(fmtBytes(x.bytes)) + '</td>'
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
  const meshLinesRow = (L) => (L.kind !== 'slice' ? '' : '<div class="row"><label></label><label class="check small" title="Draw the edges of the cells cut by the plane"><input type="checkbox" data-k="meshLines"'
    + (L.meshLines ? ' checked' : '') + '> Mesh lines</label></div>');
  function layerBody(L) {
    if (L.scene) {
      // a layer of a recorded view: what was recorded, shown as it is (its colours can still be changed)
      const what = L.kind === 'iso' ? 'Surface where ' + fieldOf(L.of).label + ' = ' + num(L.value)
        : L.kind === 'particles' ? 'The particles' : (L.kind === 'patches' ? 'Patches ' + (L.patches || []).join(', ') : 'Plane through (' + (L.origin || []).map(num).join(', ') + '), normal (' + (L.normal || []).map(num).join(', ') + ')');
      return '<p class="small muted">' + esc(what) + '; coloured by ' + esc(fieldTitle(L.field)) + '.</p>'
        + meshLinesRow(L) + '<div class="row"><label>Opacity</label>' + slider('opacity', L.opacity) + '</div>' + (L.error ? '<p class="small bad">' + esc(L.error) + '</p>' : '');
    }
    let b = '<div class="row"><label>' + (L.kind === 'streamlines' || L.kind === 'vectors' ? 'Coloured by' : (L.kind === 'iso' ? 'Coloured by' : 'Quantity')) + '</label><select class="grow" data-k="field">'
      + (L.kind === 'patches' || L.kind === 'iso' ? '<option value="@plain"' + (L.field === '@plain' ? ' selected' : '') + '>plain grey (no colours)</option>' : '') + (L.kind === 'particles' ? cloudOptions(L) : fieldOptions(L.field) + (L.kind === 'streamlines' ? '<option value="pathTime"' + (L.field === 'pathTime' ? ' selected' : '') + '>' + PATH_TIME.label + '</option>' : '')) + '</select></div>';
    if (L.kind === 'particles') {
      if (cloudsNow().length > 1) b += '<div class="row"><label>Show</label><select class="grow" data-k="cloud">' + cloudsNow().map((c) => '<option value="' + esc(c.name) + '"' + (c === cloudOf(L) ? ' selected' : '') + '>' + (c.tracks ? 'Paths' : 'Particles') + ' (' + esc(c.name) + ', ' + c.count + ' points)</option>').join('') + '</select></div>';
      const c = cloudOf(L);
      if (c && !c.tracks) b += '<div class="row"><label title="Size of the markers on screen; the physical diameter is available as a quantity">Dot size</label>' + slider('size', ((L.size || 5) - 1) / 19) + '</div>';
      if (L.shown) b += '<p class="small muted">' + L.shown.of + ' computed particles' + (L.shown.n < L.shown.of ? ', every ' + Math.round(L.shown.of / L.shown.n) + 'th drawn' : '') + '.</p>';
    }
    if (L.kind === 'patches') {
      const on = new Set(L.patches);
      b += '<div class="subhead">Patches</div><div class="checks">' + RS.info.patches.map((p) => '<label class="check"><input type="checkbox" data-k="patch" data-name="' + esc(p.name) + '"' + (on.has(p.name) ? ' checked' : '') + '> ' + esc(p.name) + '</label>').join('') + '</div>';
    }
    if (L.kind === 'slice' || L.kind === 'vectors') {
      b += '<div class="row"><label>Plane</label><select data-k="axis" class="grow">' + [['x', 'Normal to X'], ['y', 'Normal to Y'], ['z', 'Normal to Z'], ['custom', 'User-defined normal']].map((o) => '<option value="' + o[0] + '"' + (o[0] === L.axis ? ' selected' : '') + '>' + o[1] + '</option>').join('') + '</select></div>';
      if (L.axis === 'custom') b += '<div class="row"><label>Normal</label><span class="vec grow">' + [0, 1, 2].map((i) => '<input type="text" data-k="normal" data-i="' + i + '" value="' + esc(L.normal[i]) + '">').join('') + '</span></div>';
      const p = planeOf(L); const k = { x: 0, y: 1, z: 2 }[L.axis];
      b += '<div class="row"><label>Position</label>' + slider('pos', L.pos) + (k !== undefined ? '<input type="text" data-k="posValue" class="short" value="' + esc(num(p.origin[k])) + '">' : '') + '</div>';
    }
    if (L.kind === 'vectors') {
      b += '<div class="row"><label>Vectors</label><input type="text" data-k="count" class="short" value="' + esc(L.count) + '"><label class="tight">Length</label><input type="text" data-k="scale" class="short" value="' + esc(L.scale) + '"></div>';
    }
    if (L.kind === 'iso') {
      b += '<div class="row"><label>Surface of</label><select class="grow" data-k="of">' + fieldOptions(L.of) + '</select></div>';
      b += '<div class="row"><label>Value</label><input type="text" data-k="value" class="grow" value="' + esc(num(L.value)) + '"></div>'
        + '<div class="row"><label title="Hides the part of the surface closer to a wall than this distance. Q and lambda-2 are large throughout the boundary-layer cells, which obscures the vortices and slows rendering. The boundary-layer thickness is a good initial value; 0 shows everything. Views recorded during a run are not clipped.">Wall distance</label><input type="text" data-k="offWalls" class="short" value="' + esc(num(L.offWalls || 0)) + '"><span class="small muted">mm</span></div>';
      if (L.stats) {
        const q = L.stats.percentiles;
        b += '<div class="row"><label>Pick</label><span class="small">' + ['5', '25', '50', '75', '95', '99'].map((k) => '<a href="#" data-k="pct" data-p="' + k + '" title="' + esc(num(q[k])) + '">' + k + '%</a>').join(' · ') + '</span></div>'
          + '<p class="small muted">Spans ' + esc(num(L.stats.min)) + ' to ' + esc(num(L.stats.max)) + '. The links set the value at that percentile of the volume.</p>';
      }
    }
    if (L.kind === 'streamlines') {
      b += '<div class="row"><label>Seed</label><select data-k="seedPatch" class="grow"><option value="">a line between two points</option>' + RS.info.patches.map((p) => '<option value="' + esc(p.name) + '"' + (p.name === L.seedPatch ? ' selected' : '') + '>patch ' + esc(p.name) + '</option>').join('')
        + (turboReady() || L.seedPatch === '@tipgap' ? '<option value="@tipgap"' + (L.seedPatch === '@tipgap' ? ' selected' : '') + '>blade tip gap (leakage, rotating frame)</option>' : '') + '</select></div>';
      if (L.seedPatch === '@tipgap') b += '<p class="small muted">Streamlines of the relative velocity seeded at 40 % and 70 % of the tip gap height, from 2 to 90 % of the axial chord; coloured by seed position.</p>';
      if (!L.seedPatch) {
        b += '<div class="row"><label>From</label><span class="vec grow">' + [0, 1, 2].map((i) => '<input type="text" data-k="from" data-i="' + i + '" value="' + esc(num(L.from[i])) + '">').join('') + '</span></div>'
          + '<div class="row"><label>To</label><span class="vec grow">' + [0, 1, 2].map((i) => '<input type="text" data-k="to" data-i="' + i + '" value="' + esc(num(L.to[i])) + '">').join('') + '</span></div>';
      }
      b += '<div class="row"><label>Lines</label><input type="text" data-k="count" class="short" value="' + esc(L.count) + '"></div>';
      if (L.residence) b += '<p class="small muted" title="The mean is weighted by the velocity at the seed point (flow-weighted)">Residence time along ' + L.residence.lines + ' lines: ' + esc(num(L.residence.shortest)) + ' to ' + esc(num(L.residence.longest)) + ' s, mean ' + esc(num(L.residence.mean)) + ' s.</p>';
    }
    b += meshLinesRow(L) + '<div class="row"><label>Opacity</label>' + slider('opacity', L.opacity) + '</div>';
    if (L.error) b += '<p class="small bad">' + esc(L.error) + '</p>';
    return b;
  }
  function renderLayers() {
    const host = $('#resLayers');
    if (!host) return;
    if (!RS.layers.length) { host.innerHTML = '<p class="small muted">The view is empty. Add a surface, a plane cut or an iso-surface above. Click a coloured surface to probe the value at that point.</p>'; drawLegend(); return; }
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
    if (t.dataset.k === 'size') { L.size = 1 + 19 * v; applyColours(); }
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
    if (k === 'meshLines') { L.meshLines = t.checked; loadLayer(L); return; }
    if (L.scene) return;                    // (a recorded layer shows what was recorded)
    if (k === 'field') { L.field = t.value; RS.selected = L.id; }
    else if (k === 'cloud') { L.cloud = t.value; }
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
    else if (k === 'offWalls') { L.offWalls = Math.max(0, number(t.value, L.offWalls || 0)); }
    else if (k === 'seedPatch') {
      if (t.value === '@tipgap') { L.prevField = L.field; L.field = 'tipStart'; L.name = 'Tip leakage paths'; }
      else if (L.seedPatch === '@tipgap') { L.field = L.prevField || (RS.info.fields[0] || {}).id; L.name = KIND_NAME.streamlines + ' ' + L.id; }
      L.seedPatch = t.value;
    }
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
        + '<div class="row"><label>Range</label><select id="resRange" class="grow">' + [['all', 'Visible layers'], ['robust', 'Exclude outer 1 %'], ['fixed', 'Fixed']].map((o) => '<option value="' + o[0] + '"' + (o[0] === (r.mode || 'all') ? ' selected' : '') + '>' + o[1] + '</option>').join('') + '</select></div>'
        + '<div class="row"><label>From</label><input type="text" id="resMin" class="grow" value="' + esc(num(shown[0])) + '"' + (fixed ? '' : ' disabled') + '></div>'
        + '<div class="row"><label>To</label><input type="text" id="resMax" class="grow" value="' + esc(num(shown[1])) + '"' + (fixed ? '' : ' disabled') + '></div>';
      // a colour map of its own (blades by pressure and path lines by their own quantity in one view)
      const own = (L.cmap || '').replace(/_r$/, '');
      h += '<div class="row"><label>Colour map</label><select id="resLayerCmap" class="grow" title="This layer\'s own colour map; its own scale is drawn on pictures">'
        + '<option value="">same as global</option>' + CMAPS.map((o) => '<option value="' + o[0] + '"' + (o[0] === own ? ' selected' : '') + '>' + o[1] + '</option>').join('') + '</select></div>'
        + '<div class="row"><label></label><label class="check small"><input type="checkbox" id="resLayerReverse"' + (/_r$/.test(L.cmap || '') ? ' checked' : '') + (own ? '' : ' disabled') + '> reversed</label></div>';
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
      const own = () => { const v = $('#resLayerCmap').value; L.cmap = v ? v + ($('#resLayerReverse').checked ? '_r' : '') : null; applyColours(); renderScale(); };
      $('#resLayerCmap').onchange = own; $('#resLayerReverse').onchange = own;
    }
  }

  function renderReport() {
    const host = $('#resReport');
    if (!host || !RS.info) return;
    const sides = RS.info.patches.filter((p) => !p.flat);           // (not the front and back of a mesh one cell thick)
    const rp = RS.report || { field: has('p') ? 'p' : defaultField(), patches: sides.map((p) => p.name), rows: null };
    RS.report = rp;
    const on = new Set(rp.patches);
    let h = '<div class="row"><label>Quantity</label><select id="resRepField" class="grow">' + fieldOptions(rp.field) + '</select></div>'
      + '<div class="checks">' + sides.map((p) => '<label class="check"><input type="checkbox" data-rep="' + esc(p.name) + '"' + (on.has(p.name) ? ' checked' : '') + '> ' + esc(p.name) + '</label>').join('') + '</div>'
      + '<div class="row buttons"><button class="btn" id="resRepRun">Report</button></div>';
    if (rp.rows) {
      h += '<table class="sreview"><tr><th>Patch</th><th>Area, m2</th><th>Min</th><th>Mean</th><th>Max</th></tr>'
        + rp.rows.map((r) => '<tr><td>' + esc(r.patch) + '</td><td>' + esc(num(r.area)) + '</td><td>' + esc(num(r.min)) + '</td><td><b>' + esc(num(r.mean)) + '</b></td><td>' + esc(num(r.max)) + '</td></tr>').join('') + '</table>'
        + '<p class="small muted">' + esc(fieldTitle(rp.shown)) + ' at time ' + esc(rp.time) + '. Mean values are area-weighted.</p>';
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
    const casePath = S.case;
    if (!casePath) { RS.scenes = []; return false; }
    try {
      const d = await api('results/scenes', { case: casePath });
      if (S.case !== casePath) return false;
      RS.scenes = d.scenes || [];
      if (RS.info) RS.info.running = d.running;
      return true;
    } catch (e) { return false; }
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
      meshLines: d.kind === 'slice' && !!(shown[i] && shown[i].meshLines),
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
    const sc = currentScene(), casePath = S.case;
    if (!sc || !time) return false;
    RS.busy++; if (!RS.play) ctx.busy(true, 'Reading the recorded view…');
    try {
      const d = await post('results/sceneframe', { case: casePath, name: sc.name, time, meshLines: RS.layers.filter((L) => L.scene && L.meshLines).map((L) => L.scene) });
      if (S.case !== casePath || RS.source !== sc.name) return false;
      RS.time = d.time;
      for (const item of d.layers) {
        const L = RS.layers.find((x) => x.scene === item.index);
        if (!L) continue;
        clearObjects(L);
        for (const p of item.parts) { const part = buildPart(L, p); if (part) L.parts.push(part); }
        L.error = item.error || (L.parts.length ? null : 'no data recorded at this time');
      }
      applyColours(); renderLayers();
      const sel = $('#resTime'); if (sel && sel.value !== RS.time) sel.value = RS.time;
      return true;
    } catch (e) { toast('Error: ' + e.message, 6000); return false; }
    finally { if (--RS.busy <= 0) { RS.busy = 0; ctx.busy(false); } }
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
    return RS.source === 'saved' ? refresh(time) : loadSceneFrame(time);
  }
  // the view as a scene for the run: its visible layers, the camera and the colours
  function sceneOfView() {
    const layers = [], shown = [];
    for (const L of RS.layers) {
      if (!L.visible) continue;
      if (L.kind === 'streamlines') throw new Error('streamlines require the full volume and cannot be recorded during the run (hide them, or record vectors on a plane)');
      if (L.kind === 'particles' && (cloudOf(L) || {}).tracks) throw new Error('particle trajectories of a steady run are saved with the results and cannot be recorded (hide them)');
      const d = { kind: L.kind, field: L.field, name: L.name };
      if (L.kind === 'particles') d.size = L.size || 5;
      if (L.kind === 'slice' || L.kind === 'vectors') Object.assign(d, planeOf(L));
      if (L.kind === 'vectors') Object.assign(d, { count: L.count, scale: L.scale });
      if (L.kind === 'iso') Object.assign(d, { of: L.of, value: L.value });
      if (L.kind === 'patches') d.patches = L.patches.slice();
      layers.push(d); shown.push(Object.assign({ visible: true, opacity: L.opacity }, L.kind === 'slice' && L.meshLines ? { meshLines: true } : {}));
    }
    if (!layers.length) throw new Error('no visible layer to record');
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
        + '. Recording begins at the next start of the solver (listed on the Simulation page under Snapshots).';
    } catch (e) { toast('Error: ' + e.message, 8000); } finally { ctx.busy(false); }
    render();
  }
  async function removeScene(name) {
    try { const d = await post('results/scene_remove', { case: S.case, name }); RS.scenes = d.scenes || []; } catch (e) { toast('Error: ' + e.message, 6000); return; }
    if (RS.source === name) await setSource('saved'); else render();
  }
  // a picture of the view now, as the next numbered image in images/snapshots/
  async function snapshotToFile() {
    if (!RS.layers.length) { toast('The view is empty'); return; }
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
    const casePath = S.case, time = RS.time;
    try {
      const d = await post('results/surface', { case: casePath, time, kind: 'outline' });
      if (S.case !== casePath || RS.time !== time) return;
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
    const casePath = S.case;
    if (!casePath) { RS.info = null; render(); return false; }
    if (!RS.play) ctx.busy(true, 'Reading results…');
    try {
      const q = { case: casePath }; if (time && RS.source === 'saved') q.time = time;
      const info = await api('results/info', q);
      if (S.case !== casePath) return false;
      RS.info = info; for (const c of info.clouds || []) for (const f of c.fields) RS.cloudFields[f.id] = f;
    } catch (e) {
      if (S.case === casePath) panel.innerHTML = '<p class="bad small">' + esc(e.message) + '</p>';
      return false;
    } finally { ctx.busy(false); }
    if (!RS.play) await loadScenes();
    if (S.case !== casePath) return false;
    if (RS.source !== 'saved') {
      if (currentScene()) { render(); return time ? loadSceneFrame(time) : true; }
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
    return S.case === casePath;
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
        RS.lineNote = RS.lineData.inside < RS.lineData.points ? (RS.lineData.points - RS.lineData.inside) + ' of ' + RS.lineData.points + ' points lie outside the mesh (gaps in the plot)' : '';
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
  function snapshot(opt = {}) {   // opt: background, ink (picture.js: a picture larger than the view)
    const src = renderer.domElement;
    const c = document.createElement('canvas'); c.width = src.width; c.height = src.height;
    const g = c.getContext('2d');
    const bg = opt.background || getComputedStyle(document.body).backgroundColor || '#ffffff';
    const outline = groups.resOutline, marker = groups.res.getObjectByName('resLineMarker');
    const showOutline = outline.visible, showMarker = marker?.visible;
    try {
      outline.visible = false;
      if (marker) marker.visible = false;
      renderer.setViewport(0, 0, src.width / renderer.getPixelRatio(), src.height / renderer.getPixelRatio());
      renderer.setScissorTest(false);
      renderer.render(ctx.scene, camera);
      g.fillStyle = bg; g.fillRect(0, 0, c.width, c.height);
      g.drawImage(src, 0, 0);
    } finally {
      outline.visible = showOutline;
      if (marker) marker.visible = showMarker;
    }
    // a scale for each coloured quantity shown (the selected layer's first; plain grey layers have none), stacked
    // upwards from the bottom right; the time under the lowest, unless opt.time is false (a still picture)
    const vis = RS.layers.filter((x) => x.visible && x.field !== '@plain' && x.parts.length);
    vis.sort((a, b) => (b.id === RS.selected) - (a.id === RS.selected));
    const scales = [];
    for (const x of vis) if (!scales.some((q) => q.field === x.field && (q.cmap || '') === (x.cmap || ''))) scales.push(x);
    if (!scales.length) return c;
    const k = src.width / Math.max(1, src.clientWidth);                 // device pixels per CSS pixel
    const cs = getComputedStyle(legend.hidden ? document.body : legend);
    const ink = opt.ink || cs.color || '#000000', font = cs.fontFamily || 'sans-serif';
    const w = Math.min(320 * k, c.width - 40 * k), x0 = c.width - w - 20 * k, y0 = c.height - 96 * k;
    const showTime = opt.time !== false, big = showTime && RS.label.pos !== 'none';
    const bh0 = (big || !showTime ? 68 : 86) * k, step = 68 * k + 10 * k;
    const yTop = y0 - (scales.length - 1) * step;
    scales.forEach((L, j) => {
      const yj = y0 - j * step;
      g.fillStyle = bg; g.globalAlpha = 0.85;
      g.fillRect(x0 - 10 * k, yj - 24 * k, w + 20 * k, j ? 68 * k : bh0); g.globalAlpha = 1;
      g.fillStyle = ink; g.textBaseline = 'alphabetic';
      g.font = '600 ' + (13 * k) + 'px ' + font;
      g.fillText(fieldTitle(L.field), x0, yj - 6 * k);
      const n = RS.levels > 1 ? RS.levels : 256;
      for (let i = 0; i < n; i++) {
        g.fillStyle = css(mapColour(RS.levels > 1 ? (i + 0.5) / n : i / (n - 1), L.cmap));
        g.fillRect(x0 + (w * i) / n, yj, Math.ceil(w / n) + 1, 14 * k);
      }
      const r = rangeOf(L.field);
      g.fillStyle = ink; g.font = (11 * k) + 'px ' + font;
      [0, 0.25, 0.5, 0.75, 1].forEach((t) => {
        const txt = num(r[0] + t * (r[1] - r[0]));
        g.textAlign = t === 0 ? 'left' : (t === 1 ? 'right' : 'center');
        g.fillText(txt, x0 + t * w, yj + 30 * k);
      });
      g.textAlign = 'left';
    });
    if (!big) { if (showTime) g.fillText(timeText(RS.time), x0, y0 + 48 * k); return c; }
    // the solution time, large, in a fixed-width face (the digits do not shift from frame to frame); a title above it
    const lines = (RS.label.title ? [[RS.label.title, '600 ' + (20 * k) + 'px ' + font]] : []).concat([[timeText(RS.time), '600 ' + (24 * k) + 'px ui-monospace, SFMono-Regular, Menlo, Consolas, monospace']]);
    let bw = 0;
    for (const [text, f] of lines) { g.font = f; bw = Math.max(bw, g.measureText(text).width); }
    const lh = 32 * k, pad = 10 * k, bh = lines.length * lh + pad;
    const pos = RS.label.pos;
    const bx = pos.endsWith('left') ? 16 * k : c.width - bw - 2 * pad - 16 * k;
    const by = pos.startsWith('top') ? 16 * k : (pos.endsWith('right') ? yTop - 34 * k - bh : c.height - bh - 16 * k);
    g.fillStyle = bg; g.globalAlpha = 0.85; g.fillRect(bx, by, bw + 2 * pad, bh); g.globalAlpha = 1;
    g.fillStyle = ink; g.textBaseline = 'middle';
    lines.forEach(([text, f], i) => { g.font = f; g.fillText(text, bx + pad, by + pad / 2 + (i + 0.5) * lh); });
    g.textBaseline = 'alphabetic';
    return c;
  }
  const imageOf = (c, format = RS.label.format) => c.toDataURL(format === 'jpg' ? 'image/jpeg' : 'image/png', 0.92);
  const wait = (ms) => new Promise((res) => setTimeout(res, ms));

  // A Recorded view has new times while the solver runs. Only those completed samples are read.
  async function playTimes(record) {
    const initial = timesNow().slice(), casePath = S.case, source = RS.source;
    const follow = record && source !== 'saved' && RS.info?.running;
    if (RS.play || !RS.info || !initial.length || (!follow && initial.length < 2)) return;
    if (!RS.layers.some((L) => L.visible)) { toast('Add a visible layer first'); return; }
    const stamp = new Date().toISOString().replace(/[-:.]/g, '').replace('T', '_').replace('Z', '');
    const name = (source === 'saved' ? 'movie' : source) + '_' + stamp + '_' + Math.random().toString(36).slice(2, 8);
    const format = RS.label.format;
    const play = { stop: false, note: record ? 'Starting recording…' : 'Starting playback…' };
    RS.play = play;
    const sameView = () => S.case === casePath && RS.source === source;
    const active = () => !play.stop && S.mode === 'results' && sameView();
    const note = (text) => { play.note = text; const el = $('#resPlayNote'); if (el) el.textContent = text; };
    render();

    // Keep the scale from the setup of the view for comparisons across frames.
    const ranges = RS.ranges, kept = {};
    for (const L of RS.layers) {
      if (!L.visible || L.field in kept || ranges[L.field]?.mode === 'fixed') continue;
      const now = rangeOf(L.field);
      if (!(now[1] > now[0])) continue;
      kept[L.field] = ranges[L.field] || null;
      ranges[L.field] = { mode: 'fixed', min: now[0], max: now[1] };
    }

    let folder = null, saved = 0, last = -Infinity, failure;
    let pending = initial, index = 0;
    try {
      while (active()) {
        const time = pending[index++];
        if (time === undefined) {
          if (!follow || !RS.info.running) break;
          note('Waiting for the next recorded time… (' + saved + ' images saved)');
          await wait(1000);
          if (!active()) break;
          if (!await loadScenes()) throw new Error('could not read the list of recorded times');
          pending = timesNow().filter((t) => Number(t) > last);
          index = 0;
          render();
          continue;
        }
        note((record ? 'Recording ' : 'Playing ') + timeText(time) + (record ? ' (' + saved + ' images saved)' : ''));
        const t0 = performance.now();
        const loaded = await goTo(time);
        if (!active()) break;
        if (!loaded) throw new Error('could not read ' + timeText(time));
        last = Number(time);
        if (record) {
          const out = await post('results/frame', { case: casePath, name, index: saved + 1, image: imageOf(snapshot(), format) });
          folder = out.folder; saved++;
        } else {
          const left = 1000 / RS.fps - (performance.now() - t0);
          if (left > 0) await wait(left);
        }
      }
    } catch (e) { failure = e; }
    finally {
      for (const [field, value] of Object.entries(kept)) {
        if (value) ranges[field] = value; else delete ranges[field];
      }
      RS.play = null;
      if (saved && S.case === casePath) RS.lastMovie = { name, frames: saved, folder };
      if (S.mode === 'results' && sameView()) { render(); applyColours(); }
    }
    if (failure) toast(failure.message + (saved ? ' (' + saved + ' frames saved in ' + folder + ')' : ''), 9000);
    else if (saved) toast(saved + ' frames saved in ' + folder + '. Make video stitches them with Python.', 9000);
  }

  // ---------------------------------------------------------------- probe --
  let down = null;
  renderer.domElement.addEventListener('pointerdown', (ev) => { down = ev.button === 0 ? [ev.clientX, ev.clientY] : null; });
  renderer.domElement.addEventListener('pointerup', (ev) => {
    if (S.mode !== 'results' || !down || ev.button !== 0) return;
    const moved = Math.abs(ev.clientX - down[0]) + Math.abs(ev.clientY - down[1]); down = null;
    if (moved > 4 || ctx.PIVOT.took === ev) return;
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
    leave() {
      if (RS.play) RS.play.stop = true;
      legend.hidden = true; timeLabelBox.hidden = true; clearInterval(pollTimer); pollTimer = null;
    },
    caseChanged() {
      if (RS.play) RS.play.stop = true;
      for (const L of RS.layers) clearObjects(L);
      for (const L of RS.savedLayers || []) clearObjects(L);
      RS.layers = []; RS.selected = null; RS.info = null; RS.time = null; RS.ranges = {}; RS.report = null; RS.loadedCase = null;
      RS.source = 'saved'; RS.scenes = []; RS.savedLayers = null; RS.savedLook = null; RS.sceneLoaded = null; RS.lastMovie = null; RS.rec.note = '';
      turboPanel.caseChanged();
      aeroPanel.caseChanged();
      propPanel.caseChanged(); RS.video = null;
      groups.resOutline.clear(); legend.hidden = true; timeLabelBox.hidden = true;
      if (S.mode === 'results') { render(); refresh(null); }
    },
    // the assistant's viewer action "layers": what the view shows, as the layer panels would set it. spec: {replace,
    // layers: [{kind: patches|slice|iso|streamlines|vectors, field, patches, axis, pos (0-1) or at (a coordinate),
    // normal, origin, meshLines (slice), of, value, seed: patch name | 'tipgap', count, opacity, range: [lo, hi], cmap (its own)}], cmap, levels};
    // resolves when they are read
    async layers(spec) {
      if (!RS.info || !RS.time) throw new Error('no saved results shown yet: open the Results tab of a solved case first');
      if (spec.replace !== false) for (const L of [...RS.layers]) removeLayer(L);
      if (spec.cmap) RS.cmap = spec.cmap;
      if (spec.levels !== undefined) RS.levels = +spec.levels || 0;
      if (spec.cmap || spec.levels !== undefined) colourTexture();
      const made = [];
      for (const q of spec.layers || []) {
        const kind = q.kind || 'patches';
        const extra = { field: q.field || defaultField(), opacity: q.opacity !== undefined ? +q.opacity : 1 };
        if (q.cmap) extra.cmap = String(q.cmap);       // its own colour map ('plasma', 'magma_r'), else the common one
        if (kind === 'patches') extra.patches = q.patches || RS.info.patches.map((p) => p.name).filter((n) => !/periodic|cyclic|inlet|outlet/i.test(n));
        if (kind === 'slice' || kind === 'vectors') {
          Object.assign(extra, { axis: q.axis || (q.normal ? 'custom' : 'z'), pos: q.pos !== undefined ? +q.pos : 0.5, normal: q.normal || [0, 0, 1] });
          const i = { x: 0, y: 1, z: 2 }[extra.axis], b = bounds();
          if (q.at !== undefined && i !== undefined && b[1][i] > b[0][i]) extra.pos = Math.min(1, Math.max(0, (+q.at - b[0][i]) / (b[1][i] - b[0][i])));
          if (kind === 'slice' && q.meshLines) extra.meshLines = true;
          if (kind === 'vectors') Object.assign(extra, { count: q.count || 1500, scale: q.scale || 1 });
        }
        if (kind === 'iso') Object.assign(extra, { of: q.of || extra.field, value: +q.value });
        if (kind === 'streamlines') {
          const b = bounds();
          Object.assign(extra, { seedPatch: q.seed === 'tipgap' ? '@tipgap' : (q.seed || ''), from: q.from || b[0], to: q.to || b[1], count: q.count || 80 });
          if (q.seed === 'tipgap') Object.assign(extra, { field: 'tipStart', name: 'Tip leakage paths' });
        }
        const L = newLayer(kind, extra);
        if (Array.isArray(q.range) && q.range.length === 2) RS.ranges[L.field] = { mode: 'fixed', min: +q.range[0], max: +q.range[1] };
        made.push(L);
      }
      renderLayers();
      await Promise.all(made.map((L) => loadLayer(L)));
      applyColours(); renderLayers(); renderScale();
      const bad = made.filter((L) => L.error).map((L) => L.name + ': ' + L.error);
      if (bad.length) throw new Error(bad.join('; '));
      return made.map((L) => ({ name: L.name, field: L.field, parts: L.parts.length }));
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
