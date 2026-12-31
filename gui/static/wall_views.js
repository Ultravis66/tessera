// SPDX-License-Identifier: GPL-3.0-or-later
// Input requests use the layer planner. Achieved values come from the written mesh.
export function createWallViews({ THREE, $, api, fmt, S, groups, debugGroup, scene, fitView, flyToBox, decode, renderer, camera, activateTab, selectedMesher }) {
  const overlay = new THREE.Group();
  overlay.name = 'Wall inspection';
  scene.add(overlay);
  const legend = $('#wallLegend'), summary = $('#wallSummary'), patch = $('#wallPatch'), metric = $('#wallMetric');
  const unknown = '#89939c', sequential = ['#293983', '#197fac', '#24ad8e', '#f5e75a'];
  const bands = ['#526ac1', '#73badd', '#40bb82', '#f2bd56', '#d95542'];
  const statusColors = { tagged: '#19b8a0', geometric: '#42b47b', 'no-tagged-cell': '#c2b17c', 'no-layers': '#c2b17c',
    'rolled-back': '#bc78d3', 'incomplete-prism': '#ed9a61', 'nonpositive-height': '#db5b4b', 'invalid-cell-volume': '#bf403e', 'ambiguous-spacing': '#d5ab74', 'degenerate-wall': '#c54a4b',
    'ambiguous-end': '#e8be62', 'walk-limit': '#be9070' };
  const activeBounds = new THREE.Box3(), visibility = new Map();
  let mode = '', wanted = '', generation = 0, reference = null, marker = null, cached = null, preview = null, legendWasHidden = true;
  let inspectAfter = false;
  try { inspectAfter = localStorage.getItem('tessera.inspectLayersAfterRun') === '1'; } catch { /* Browser storage may be disabled. */ }
  const isFidelity = () => ['cadDistance', 'fromInput'].includes(metric.value);
  const statusName = (s) => String(s || 'unknown').replaceAll('-', ' ');
  const num = (v, suffix = '') => Number.isFinite(v) ? fmt(v, 4) + suffix : 'unavailable';
  function clearObjects() {
    overlay.children.forEach((o) => { o.geometry.dispose(); o.material.dispose(); });
    overlay.clear(); activeBounds.makeEmpty(); reference = null; marker = null;
    $('#wallWorst').hidden = true;
  }
  function buttonState() {
    $('#wallClose').hidden = !['layers', 'fidelity'].includes(wanted);
    if ($('#wallPreview')) $('#wallPreview').textContent = wanted === 'request' ? 'Close request preview' : 'Preview layer request';
    $('#wallWireRow').hidden = !isFidelity();
  }
  function close() {
    generation++; wanted = ''; mode = ''; clearObjects(); preview = null; cached = null;
    if (visibility.size) {
      for (const [g, visible] of visibility) g.visible = visible;
      visibility.clear(); $('#legend').hidden = legendWasHidden;
    }
    legend.hidden = true; buttonState();
  }
  function isolate(next) {
    if (!visibility.size) {
      legendWasHidden = $('#legend').hidden;
      for (const g of [...Object.values(groups), debugGroup]) { visibility.set(g, g.visible); g.visible = false; }
      $('#legend').hidden = true;
    }
    clearObjects(); mode = next;
  }
  function showLegend(title, colors, text) {
    $('#wallLegendTitle').textContent = title;
    const bar = $('#wallScale');
    bar.style.background = colors.length > 1 ? 'linear-gradient(to right,' + colors.join(',') + ')' : colors[0] || unknown;
    $('#wallLegendText').textContent = text; $('#wallPicked').textContent = ''; legend.hidden = false;
  }
  function geometry(payload) {
    const g = new THREE.BufferGeometry();
    g.setAttribute('position', new THREE.BufferAttribute(decode(payload.positions, Float32Array), 3));
    g.setIndex(new THREE.BufferAttribute(decode(payload.triangles, Uint32Array), 1));
    return g;
  }
  const ramp = sequential.map(c => new THREE.Color(c));
  function rampColor(value, range, color) {
    const t = range[1] > range[0] ? Math.min(1, Math.max(0, (value - range[0]) / (range[1] - range[0]))) : 0.5;
    const pos = t * (ramp.length - 1), i = Math.min(ramp.length - 2, Math.floor(pos));
    return color.copy(ramp[i]).lerp(ramp[i + 1], pos - i);
  }
  function patchOptions() {
    const last = patch.value;
    const options = [...S.patches.values()].filter(p => p.nFaces > 0).sort((a, b) => (b.type === 'wall') - (a.type === 'wall'));
    patch.replaceChildren(...options.map(p => new Option(p.name + ' (' + p.type + ')', p.name)));
    if (options.some(p => p.name === last)) patch.value = last;
    $('#wallShow').disabled = !options.length;
    summary.textContent = options.length ? 'Choose a patch and map to inspect.' : 'Open a finished mesh to inspect its walls.';
  }
  const targetHeight = q => q?.nominalTarget ? q.targetLayerThickness : q?.stack;
  function requestMap(plan, first) {
    if (!preview || wanted !== 'request') return;
    if (first) isolate('request');
    activeBounds.makeEmpty();
    const heights = Object.values(plan.patches || {}).filter(q => !q.none && targetHeight(q) > 0).map(targetHeight);
    const range = heights.length ? [Math.min(...heights), Math.max(...heights)] : [0, 0];
    for (const [i, p] of preview.patches.entries()) {
      const q = plan.patches?.[p.name], asked = Boolean(q && !q.none && q.nLayers > 0), h = targetHeight(q);
      let mesh = overlay.children[i];
      if (!mesh) {
        mesh = new THREE.Mesh(geometry(p), new THREE.MeshBasicMaterial({ side: THREE.DoubleSide }));
        overlay.add(mesh);
      }
      const mat = mesh.material;
      if (asked && h > 0) rampColor(h, range, mat.color);
      else mat.color.set(asked ? '#bf83c3' : unknown);
      mat.transparent = !asked; mat.opacity = asked ? 1 : 0.12; mat.depthWrite = asked;
      mesh.userData.label = p.name + (asked ? ' · ' + q.nLayers + ' layers · ' + (q.nominalTarget ? 'requested' : 'planned') + ' stack ' + num(h, ' m') : ' · no active layer request');
      mesh.userData.pick = asked;
      if (asked) activeBounds.expandByObject(mesh);
    }
    if (activeBounds.isEmpty()) activeBounds.expandByObject(overlay);
    showLegend('Layer request on the input surface', sequential, heights.length ?
      num(range[0], ' m') + ' – ' + num(range[1], ' m') + ' · select a colored patch for its request. Grey patches have no active layers.' :
      plan.error_text || 'No stack height is available for this request.');
    if (first) fitView();
  }
  async function openRequest() {
    if (wanted === 'request') { close(); return; }
    close(); wanted = 'request'; buttonState(); const id = ++generation;
    const previousPlan = S.layerPlan;
    const note = $('#wallPreviewNote');
    if (S.caseInfo && S.caseInfo.hasSurface === false) { close(); if ($('#wallPreviewNote')) $('#wallPreviewNote').textContent = 'This case has no input surface to show the layers on.'; return; }
    if (note) note.textContent = 'Reading input surface and pending settings…';
    try {
      const [input, plan] = await Promise.all([api('geometry', { case: S.case }),
        api('layerplan', { case: S.case, pending: JSON.stringify(S.edits), mesher: selectedMesher() })]);
      if (id !== generation) return;
      preview = input; requestMap(S.layerPlan && S.layerPlan !== previousPlan ? S.layerPlan : plan, true);
      if ($('#wallPreviewNote')) $('#wallPreviewNote').textContent = 'Colors show the requested or planned stack before meshing.';
    } catch (e) {
      if (id === generation) { close(); if ($('#wallPreviewNote')) $('#wallPreviewNote').textContent = e.message; }
    }
  }
  function setupControls() {
    const wrap = document.createElement('div'); wrap.className = 'wallSetup';
    wrap.innerHTML = '<button type="button" class="btn" id="wallPreview"></button> <label><input type="checkbox" id="wallAfter"> Inspect layers after meshing</label><div id="wallPreviewNote" class="muted small"></div>';
    const b = wrap.querySelector('button'); b.textContent = wanted === 'request' ? 'Close request preview' : 'Preview layer request'; b.onclick = openRequest;
    const c = wrap.querySelector('input'); c.checked = inspectAfter;
    c.onchange = () => {
      inspectAfter = c.checked;
      try { localStorage.setItem('tessera.inspectLayersAfterRun', c.checked ? '1' : '0'); } catch { /* Keep the choice for this session. */ }
    };
    return wrap;
  }
  function describe(s, kind) {
    if (kind === 'fidelity') {
      if (s.status !== 'ready') return 'Surface comparison unavailable · ' + statusName(s.status) + (s.detail ? ' · ' + s.detail : '');
      return 'Input ' + s.sourceRegions.join(', ') + ' · maximum sampled distance ' + num(s.maxDistance, ' m') +
        ' · mesh area difference ' + num(s.areaErrorPct, '%') + '. Distances are unsigned.';
    }
    const target = s.targets.stack, h = s.stackNormalHeight, within = h?.within10Pct?.lowerPctOfWholePatch;
    const reasons = Object.entries(s.statuses).map(([name, v]) => statusName(name) + ' ' + v.faces.toLocaleString()).join(', ');
    return (s.settingsModifiedAfterMesh ? 'Settings were saved after this mesh was written. ' : '') + 'Saved request · ' + (s.requestedLayers ?? 'unknown') + ' layers · stack target ' + num(target, ' m') + ' · measured on ' +
      num(s.measuredAreaPct, '% of patch area') + (Number.isFinite(within) ? ' · ' + num(within, '% of the whole patch confirmed within ±10%') : '') +
      '. Faces by status · ' + reasons + '.';
  }
  function measuredMap(d, kind, first) {
    const key = isFidelity() ? 'cadDistance' : metric.value, p = d.geometry, s = d.summary, range = p.scalarRange[key];
    const ids = key === 'layerStatus', error = key.endsWith('ErrorPct'), length = key !== 'layerCount' && !error && !ids;
    const unit = length ? ' m' : error ? '%' : '';
    const values = decode(p.triScalars[key], Float32Array), missing = Math.fround(p.missingScalars[key]);
    const statuses = ids ? values : (p.triScalars.layerStatus ? decode(p.triScalars.layerStatus, Float32Array) : null);
    const label = (i) => {
      const why = statuses ? statusName(s.statusIds[statuses[i]]) : statusName(s.status);
      return ids ? why : (values[i] === missing ? 'unavailable' : num(values[i], unit)) + ' · ' + why;
    };
    const statusKeys = Object.keys(s.statuses || {});
    const indexed = geometry(p), g = indexed.toNonIndexed(); indexed.dispose();
    const colors = new Float32Array(values.length * 9), color = new THREE.Color();
    for (let i = 0; i < values.length; ++i) {
      const v = values[i];
      if (v === missing || !range) color.set(unknown);
      else if (ids) color.set(statusColors[s.statusIds[v]] || unknown);
      else if (error) color.set(bands[v < -20 ? 0 : v < -10 ? 1 : v <= 10 ? 2 : v <= 20 ? 3 : 4]);
      else rampColor(v, range, color);
      for (let j = 0; j < 3; ++j) color.toArray(colors, 9 * i + 3 * j);
    }
    g.setAttribute('color', new THREE.BufferAttribute(colors, 3));
    const mesh = new THREE.Mesh(g, new THREE.MeshBasicMaterial({ vertexColors: true, side: THREE.DoubleSide }));
    mesh.userData.pick = true; mesh.userData.faceLabel = label;
    isolate(kind); overlay.add(mesh); activeBounds.expandByObject(mesh);
    const wire = d.referenceWire;
    if (wire?.nEdges) {
      const w = new THREE.BufferGeometry();
      w.setAttribute('position', new THREE.BufferAttribute(decode(wire.positions, Float32Array), 3));
      w.setIndex(new THREE.BufferAttribute(decode(wire.edges, Uint32Array), 1));
      reference = new THREE.LineSegments(w, new THREE.LineBasicMaterial({ color: '#f4f2e4', transparent: true, opacity: 0.8 }));
      reference.visible = $('#wallWire').checked; overlay.add(reference);
    }
    summary.textContent = describe(s, kind);
    const title = patch.value + ' · ' + metric.selectedOptions[0].text;
    if (ids) {
      showLegend(title, [unknown], '');
      for (const key of statusKeys) {
        const item = document.createElement('span'); item.className = 'wallStatus';
        const swatch = document.createElement('i'); swatch.style.background = statusColors[key] || unknown;
        item.append(swatch, statusName(key)); $('#wallLegendText').append(item);
      }
    } else if (!range) showLegend(title, [unknown], 'Grey · no measured value' + (error && !s.targets?.stack ? ' with a specified target' : '') + '. See the patch summary.');
    else if (error) showLegend(title, bands, 'Below −20% · −20 to −10% · within ±10% · +10 to +20% · above +20%. Grey is unmeasured.');
    else showLegend(title, sequential, num(range[0], unit) + ' – ' + num(range[1], unit) + ' · grey is unmeasured.');
    if (kind === 'fidelity' && s.status === 'ready') {
      const peak = s.distance.max > s.vertexDistance.max ? s.distance : s.vertexDistance;
      if (peak.worstLocation) {
        const center = new THREE.Vector3(...peak.worstLocation);
        const extent = activeBounds.getSize(new THREE.Vector3()).length();
        $('#wallWorst').hidden = false;
        $('#wallWorst').onclick = () => {
          if (!marker) {
            marker = new THREE.Points(new THREE.BufferGeometry().setFromPoints([center]),
              new THREE.PointsMaterial({ color: '#ff69b4', size: 9, sizeAttenuation: false, depthTest: false }));
            marker.renderOrder = 10; overlay.add(marker);
          }
          flyToBox(new THREE.Box3(center.clone(), center.clone()).expandByScalar(Math.max(extent * 0.025, 1e-12)));
          $('#wallPicked').textContent = 'Maximum ' + num(peak.max, ' m') + ' at (' + peak.worstLocation.map(v => fmt(v, 5)).join(', ') + ') m';
        };
      }
    }
    if (first) fitView();
  }
  async function openMeasured() {
    if (!patch.value || !S.case) return;
    const kind = isFidelity() ? 'fidelity' : 'layers';
    const fromInput = metric.value === 'fromInput' ? '1' : '0';
    const key = JSON.stringify([S.case, patch.value, kind, fromInput]), id = ++generation;
    const first = !mode || cached?.key !== key;
    wanted = kind; buttonState();
    summary.textContent = 'Measuring ' + patch.value + '…';
    try {
      const data = cached?.key === key ? cached.data : await api('wall/' + kind, { case: S.case, patch: patch.value, fromInput });
      if (id !== generation) return;
      cached = { key, data }; measuredMap(data, kind, first);
    } catch (e) { if (id === generation) { close(); summary.textContent = e.message; } }
  }
  $('#wallShow').onclick = openMeasured; $('#wallClose').onclick = close;
  $('#wallWire').onchange = () => { if (reference) reference.visible = $('#wallWire').checked; };
  metric.onchange = patch.onchange = () => { buttonState(); if (wanted && wanted !== 'request') openMeasured(); };
  const ray = new THREE.Raycaster(), canvas = renderer.domElement;
  let down;
  canvas.addEventListener('pointerdown', e => { down = [e.clientX, e.clientY]; });
  canvas.addEventListener('pointerup', e => {
    if (!mode || !down || e.button !== 0 || Math.hypot(e.clientX - down[0], e.clientY - down[1]) > 4) return;
    const rect = canvas.getBoundingClientRect();
    ray.setFromCamera(new THREE.Vector2(2 * (e.clientX - rect.left) / rect.width - 1, 1 - 2 * (e.clientY - rect.top) / rect.height), camera);
    const hit = ray.intersectObjects(overlay.children.filter(o => o.userData.pick), false)[0];
    $('#wallPicked').textContent = hit ? (hit.object.userData.faceLabel?.(hit.faceIndex) || hit.object.userData.label) : '';
  });
  return {
    active: () => !!mode, bounds: () => activeBounds, close, setupControls, patchOptions,
    planChanged: plan => { if (preview && wanted === 'request') requestMap(plan, false); },
    tabChanged: name => { if (wanted && name !== (wanted === 'request' ? 'settings' : 'quality')) close(); },
    reset: () => { close(); cached = null; patch.replaceChildren(); $('#wallShow').disabled = true; summary.textContent = 'Open a finished mesh to inspect its walls.'; },
    afterRun: async () => {
      if (!inspectAfter) return;
      const casePath = S.case, id = generation;
      let plan;
      try { plan = await api('layerplan', { case: casePath, mesher: selectedMesher(), writtenNames: '1' }); } catch { return; }
      if (S.case !== casePath || generation !== id || S.mode !== 'mesher') return;
      const requests = Object.values(plan.patches || {}).filter(q => !q.none && q.nLayers > 0 && S.patches.has(q.meshPatch));
      const chosen = requests.find(q => S.patches.get(q.meshPatch).type === 'wall' && q.type === 'wall') ||
        requests.find(q => S.patches.get(q.meshPatch).type === 'wall') || requests[0];
      if (!chosen) return;
      activateTab('quality'); patch.value = chosen.meshPatch;
      metric.value = chosen.nominalTarget || chosen.method === 'offsetLayers' ? 'stackErrorPct' : 'stackNormalHeight';
      await openMeasured();
    },
  };
}
