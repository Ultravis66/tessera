// SPDX-License-Identifier: GPL-3.0-or-later
// Mesher GUI client: three.js viewer, settings from the schema, runs, assistant.
import * as THREE from 'three';
import { createWallViews } from './wall_views.js';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

// ------------------------------------------------------------------ util --
const $ = (s, el = document) => el.querySelector(s);
const $$ = (s, el = document) => [...el.querySelectorAll(s)];
const esc = (s) => String(s ?? '').replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
const fmt = (v, d = 3) => (v === null || v === undefined) ? '–' : (typeof v === 'number' ? (Math.abs(v) >= 1e4 ? v.toLocaleString() : +v.toPrecision(d) + '') : esc(v));
const TOKEN = new URLSearchParams(location.search).get('token');

async function api(path, params = {}) {
  const q = new URLSearchParams(params);
  if (TOKEN) q.set('token', TOKEN);
  const r = await fetch('/api/' + path + '?' + q);
  const d = await r.json();
  if (d && d.error) throw new Error(d.error);
  return d;
}
async function post(path, body) {
  const r = await fetch('/api/' + path + (TOKEN ? '?token=' + TOKEN : ''), {
    method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body) });
  const d = await r.json();
  if (d && d.error) throw new Error(d.error);
  return d;
}
function decode(b64, Type) {
  const bin = atob(b64); const buf = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) buf[i] = bin.charCodeAt(i);
  return new Type(buf.buffer);
}
function toast(msg, ms = 3500) {
  const t = $('#toast'); t.textContent = msg; t.hidden = false;
  clearTimeout(toast.timer); toast.timer = setTimeout(() => (t.hidden = true), ms);
}
function busy(on, text = 'Loading…') { $('#busy').textContent = text; $('#busy').hidden = !on; }
async function guarded(fn, text) {
  busy(true, text);
  try { return await fn(); } catch (e) { toast('Error: ' + e.message, 6000); console.error(e); } finally { busy(false); }
}

// turbo colour map (Google, polynomial approximation)
function turbo(t) {
  t = Math.min(1, Math.max(0, t));
  const r = 0.13572138 + t * (4.61539260 + t * (-42.66032258 + t * (132.13108234 + t * (-152.94239396 + t * 59.28637943))));
  const g = 0.09140261 + t * (2.19418839 + t * (4.84296658 + t * (-14.18503333 + t * (4.27729857 + t * 2.82956604))));
  const b = 0.10667330 + t * (12.64194608 + t * (-60.58204836 + t * (110.36276771 + t * (-89.90310912 + t * 27.34824973))));
  return [Math.min(1, Math.max(0, r)), Math.min(1, Math.max(0, g)), Math.min(1, Math.max(0, b))];
}
// muted patch colours (low saturation, evenly spaced hues)
const patchColour = (i) => new THREE.Color().setHSL(((i * 0.618034) % 1), 0.28, 0.52);

// ----------------------------------------------------------------- state --
const S = {
  info: null, schema: [], schemaIndex: new Map(), cases: [],
  case: null, caseInfo: null, meshDict: null, edits: {},
  patches: new Map(), geom: new Map(), slice: null, problems: new Map(), markers: [], tess: new Map(), sizes: null, activeShape: null, showAllShapes: false, axisLock: null,
  bounds: null, sliceAxis: 'x', sliceMode: 'crinkle', edgesOn: true, chatId: null, chatN: 0, chatTimer: null, pollTimer: null,
};
// short case names: relative to the default work root, else the folder name
// (a case folder can itself be a root)
const rel = (p) => {
  if (!S.info || !p) return p;
  if (p.startsWith(S.info.workRoot + '/')) return p.slice(S.info.workRoot.length + 1);
  for (const r of S.info.workRoots || []) {
    if (p === r) return r.split('/').pop();
    if (p.startsWith(r + '/')) return r.split('/').pop() + '/' + p.slice(r.length + 1);
  }
  return p;
};

// ---------------------------------------------------------------- viewer --
const view = $('#viewport');
const renderer = new THREE.WebGLRenderer({ antialias: true, preserveDrawingBuffer: true });
renderer.localClippingEnabled = true;
renderer.setPixelRatio(window.devicePixelRatio);
view.appendChild(renderer.domElement);
const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(35, 1, 1e-6, 1e6);
const controls = new OrbitControls(camera, renderer.domElement);
controls.enableDamping = true; controls.dampingFactor = 0.12; controls.screenSpacePanning = true;
// the wheel zooms towards the point under the cursor, and the near plane follows the distance, so a small region far
// from the middle of a large domain can be reached (G32)
controls.zoomToCursor = true;
// Rotation is done here, not by the orbit controls: those keep one axis upright and stop at its poles, so the view
// could not be turned past looking straight down that axis. A left drag turns the camera about the point looked at,
// round the screen's own two axes, without a limit; the camera's up direction turns with it. The X, Y and Z view
// buttons set it upright again. The controls still do the wheel, panning and touch zoom.
controls.enableRotate = false;
{
  const el = renderer.domElement; let drag = null; const touches = new Set();
  const end = (ev) => { touches.delete(ev.pointerId); if (drag && drag.id === ev.pointerId) drag = null; };
  el.addEventListener('pointerdown', (ev) => {
    if (ev.pointerType === 'touch') { touches.add(ev.pointerId); if (touches.size > 1) { drag = null; return; } }
    if (ev.button !== 0 || ev.ctrlKey || ev.metaKey || ev.shiftKey) return;
    drag = { id: ev.pointerId, x: ev.clientX, y: ev.clientY };
  });
  el.addEventListener('pointermove', (ev) => {
    if (!drag || drag.id !== ev.pointerId) return;
    const dx = ev.clientX - drag.x, dy = ev.clientY - drag.y; drag.x = ev.clientX; drag.y = ev.clientY;
    if (!controls.enabled || !(ev.buttons & 1)) return;
    turnView(dx, dy);
  });
  el.addEventListener('pointerup', end); el.addEventListener('pointercancel', end);
}
// the point the view turns about, picked on a surface; null: the middle of the view. `took`: the click that picked it,
// which the other uses of a click leave alone
const PIVOT = { at: null, picking: false, took: null };
function turnView(dx, dy) {
  const k = 2 * Math.PI / Math.max(1, view.clientHeight);
  camera.updateMatrixWorld();
  const right = new THREE.Vector3().setFromMatrixColumn(camera.matrixWorld, 0);
  const up = new THREE.Vector3().setFromMatrixColumn(camera.matrixWorld, 1);
  const q = new THREE.Quaternion().setFromAxisAngle(up, -dx * k).multiply(new THREE.Quaternion().setFromAxisAngle(right, -dy * k));
  // about the rotation point if one was picked (it stays where it is on the screen), else the point looked at
  const about = PIVOT.at || controls.target;
  const offset = camera.position.clone().sub(about).applyQuaternion(q);
  const target = controls.target.clone().sub(about).applyQuaternion(q).add(about);
  camera.up.copy(up.applyQuaternion(q)).normalize();
  camera.position.copy(about).add(offset); controls.target.copy(target); camera.lookAt(target);
}
// upright for a view along `d` (from the point looked at to the camera): Y up, and for a view along Y, X to the right
function uprightFor(d) { if (Math.abs(d.y) > 0.999 * d.length()) camera.up.set(0, 0, d.y > 0 ? -1 : 1); else camera.up.set(0, 1, 0); }
controls.addEventListener('change', () => {
  const n = Math.max(camera.position.distanceTo(controls.target) / 1000, 1e-9);
  if (n < camera.near * 0.5 || n > camera.near * 2) { camera.near = n; camera.updateProjectionMatrix(); }
});
scene.add(new THREE.AmbientLight(0xffffff, 0.55));
const headlight = new THREE.DirectionalLight(0xffffff, 0.9);
camera.add(headlight); headlight.position.set(0.3, 0.5, 1); scene.add(camera);
const groups = { shapes: new THREE.Group(), tess: new THREE.Group(), geom: new THREE.Group(), mesh: new THREE.Group(), slice: new THREE.Group(), problems: new THREE.Group(), markers: new THREE.Group() };
Object.values(groups).forEach((g) => scene.add(g));
const clipPlane = new THREE.Plane(new THREE.Vector3(-1, 0, 0), 0);

// axes triad in the corner
const triScene = new THREE.Scene(); const triCam = new THREE.OrthographicCamera(-1.9, 1.9, 1.9, -1.9, 0.1, 10);
// a letter that always faces the screen
function axisLetter(text, colour, depthTest = true) {
  const c = document.createElement('canvas'); c.width = c.height = 64; const g = c.getContext('2d');
  g.font = 'bold 48px sans-serif'; g.textAlign = 'center'; g.textBaseline = 'middle'; g.fillStyle = colour; g.fillText(text, 32, 34);
  const s = new THREE.Sprite(new THREE.SpriteMaterial({ map: new THREE.CanvasTexture(c), depthTest, transparent: true }));
  return s;
}
const AXIS_COLOURS = ['#ff5050', '#40d060', '#5090ff'];
['X', 'Y', 'Z'].forEach((t, i) => {
  const s = axisLetter(t, AXIS_COLOURS[i]); s.position.setComponent(i, 1.5); s.scale.setScalar(0.75); triScene.add(s);
  // an arrow: lines of WebGL are one pixel wide and get lost on a large screen
  const arrow = new THREE.Group(), m = new THREE.MeshBasicMaterial({ color: AXIS_COLOURS[i] });
  const shaft = new THREE.Mesh(new THREE.CylinderGeometry(0.045, 0.045, 0.85, 12), m); shaft.position.y = 0.425;
  const head = new THREE.Mesh(new THREE.ConeGeometry(0.13, 0.32, 16), m); head.position.y = 1.01;
  arrow.add(shaft, head); if (i === 0) arrow.rotation.z = -Math.PI / 2; if (i === 2) arrow.rotation.x = Math.PI / 2;
  triScene.add(arrow);
});
// axes at the origin (0 0 0), switched on and off in the toolbar: drawn over everything, the same size on screen
// at any zoom, and not counted when the view is fitted
const measureGroup = new THREE.Group(); scene.add(measureGroup);       // the ruler and the measured box; not counted when the view is fitted
const pivotMark = new THREE.Group(); scene.add(pivotMark);              // the rotation point; not counted when the view is fitted
const originAxes = new THREE.Group(); originAxes.visible = false; originAxes.renderOrder = 50; scene.add(originAxes);
{
  const a = new THREE.AxesHelper(1); a.material.depthTest = false; a.material.transparent = true; a.renderOrder = 50; originAxes.add(a);
  ['X', 'Y', 'Z'].forEach((t, i) => { const s = axisLetter(t, AXIS_COLOURS[i], false); s.position.setComponent(i, 1.15); s.scale.setScalar(0.22); s.renderOrder = 51; originAxes.add(s); });
}

function themeColours() {
  const cs = getComputedStyle(document.documentElement);
  return { bg: cs.getPropertyValue('--view-bg').trim(), edge: cs.getPropertyValue('--accent').trim() };
}
// Keep the preserved WebGL buffer when the mesher scene stays still. A
// software renderer can otherwise occupy many of the meshing threads.
// Track display objects, never the contents of vertex or index arrays.
let viewDirty = true;
let logHeight = 0;          // of the open log dock, px
new ResizeObserver(() => { logHeight = $('#logdock').offsetHeight; viewDirty = true; }).observe($('#logdock'));
const previousFrame = [];
controls.addEventListener('change', () => { viewDirty = true; });
renderer.domElement.addEventListener('webglcontextrestored', () => { viewDirty = true; });
function mesherChanged() {
  let i = 0;
  function track(value) {
    if (previousFrame[i] !== value) viewDirty = true;
    previousFrame[i++] = value;
  }
  track(clipPlane.constant);
  track(clipPlane.normal.x); track(clipPlane.normal.y); track(clipPlane.normal.z);
  scene.traverseVisible((o) => {
    if (!o.geometry) return;
    const m = o.material;
    // Three.js increments the material version while rendering transparent
    // double-sided surfaces. Compare the properties the viewer changes.
    track(o.id); track(o.geometry.id); track(m.id);
    track(m.visible); track(m.transparent); track(m.depthWrite); track(m.clippingPlanes?.length);
    track(m.opacity); track(m.color?.r); track(m.color?.g); track(m.color?.b);
    track(o.position.x); track(o.position.y); track(o.position.z);
    track(o.quaternion.x); track(o.quaternion.y); track(o.quaternion.z); track(o.quaternion.w);
    track(o.scale.x); track(o.scale.y); track(o.scale.z);
  });
  const changed = viewDirty || previousFrame.length !== i;
  previousFrame.length = i;
  viewDirty = false;
  return changed;
}
function applyTheme() {
  viewDirty = true;
  const c = themeColours();
  renderer.setClearColor(new THREE.Color(c.bg));
  const edge = new THREE.Color(c.edge);
  for (const p of [...S.patches.values(), ...S.geom.values()]) p.edges.material.color = edge;
  if (S.slice && !S.slice.edges.userData.dark) S.slice.edges.material.color = edge;
}
function resize() {
  viewDirty = true;
  const w = view.clientWidth, h = view.clientHeight;
  renderer.setSize(w, h); camera.aspect = w / Math.max(1, h); camera.updateProjectionMatrix();
}
new ResizeObserver(resize).observe(view);
function animate() {
  requestAnimationFrame(animate);
  drawView(true);
}
// one picture of the view (also called when a picture is saved: a hidden page gets no animation frames)
function drawView(animationFrame = false) {
  controls.update();
  // Other modes animate their own fields. Explicit picture requests
  // always draw, even if the visible objects have not changed.
  if (animationFrame && S.mode === 'mesher') {
    if (!mesherChanged()) return;
  } else viewDirty = true;
  // The range the camera sees (near to far) follows where it is: it used to be set when the view was fitted, to
  // the size of what was fitted then, and a far field 100 m across vanished when the view was zoomed out from a
  // 1 m wing. Far: beyond everything in the scene; near: a five-hundredth of the distance to what is looked at.
  {
    const dist = camera.position.distanceTo(controls.target);
    const R = S.sceneRadius || 0;
    const far = Math.max(dist * 4, dist + 4 * R, 1e-3);
    const near = Math.max(dist / 500, far / 2e7);
    if (Math.abs(far - camera.far) > 0.01 * camera.far || Math.abs(near - camera.near) > 0.01 * camera.near) { camera.near = near; camera.far = far; camera.updateProjectionMatrix(); }
  }
  // the origin axes: a seventh of the height of the view
  if (originAxes.visible) originAxes.scale.setScalar(Math.max(camera.position.length() * Math.tan(THREE.MathUtils.degToRad(camera.fov / 2)) * 0.28, 1e-12));
  const w = view.clientWidth, h = view.clientHeight;
  measureGroup.visible = S.mode === 'prep';
  renderer.setViewport(0, 0, w, h); renderer.setScissorTest(false);
  renderer.render(scene, camera);
  // triad: same orientation as the main camera
  triCam.position.copy(camera.position).sub(controls.target).normalize().multiplyScalar(4);
  triCam.quaternion.copy(camera.quaternion);
  renderer.autoClear = false; renderer.clearDepth();
  // (above the log dock while that is open: it covers the lower part of the view)
  renderer.setViewport(8, 26 + logHeight, 110, 110); renderer.render(triScene, triCam);
  renderer.autoClear = true;
}
animate();

function buildSurface(payload, colour) {
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(decode(payload.positions, Float32Array), 3));
  g.setIndex(new THREE.BufferAttribute(decode(payload.triangles, Uint32Array), 1));
  g.computeBoundingBox();
  const mat = new THREE.MeshPhongMaterial({ color: colour, flatShading: true, side: THREE.DoubleSide, shininess: 12,
    polygonOffset: true, polygonOffsetFactor: 1, polygonOffsetUnits: 1, transparent: true, opacity: 1 });
  const mesh = new THREE.Mesh(g, mat);
  const eg = new THREE.BufferGeometry();
  eg.setAttribute('position', new THREE.BufferAttribute(decode(payload.edgePositions, Float32Array), 3));
  eg.setIndex(new THREE.BufferAttribute(decode(payload.edges, Uint32Array), 1));
  // dense surfaces would turn solid with grid lines: fade them with face count
  const edgeOpacity = Math.min(0.6, Math.max(0.12, 0.6 * Math.sqrt(40000 / Math.max(1, payload.nFaces))));
  const edges = new THREE.LineSegments(eg, new THREE.LineBasicMaterial({ color: themeColours().edge, transparent: true, opacity: edgeOpacity }));
  edges.visible = S.edgesOn;
  return { mesh, edges };
}
// cell type by number of faces: categorical colours
const CELL_TYPES = [[4, 'tet', '#b07cff'], [5, 'prism / pyramid', '#3ecf8e'], [6, 'hex', '#5b7a96'], [8, 'polyhedron 7-8', '#f2cc4b'], [99, 'polyhedron 9+', '#ff7a45']];
// quality metrics on fixed scales, so colours mean the same in every case
const FIXED_RANGES = { skewness: [0, 4], nonOrtho: [0, 90], faceTets: [0, 3] };
const METRIC_TITLES = { skewness: 'skewness (target 3.5, limit 3.8)', nonOrtho: 'non-orthogonality °', faceTets: 'failing face tets per cell', logVolume: 'log10 cell volume' };
function cellTypeColour(n) { for (const [max, , c] of CELL_TYPES) if (n <= max) return new THREE.Color(c).toArray(); return new THREE.Color('#ff7a45').toArray(); }
// Further modes (Solver, Results) live in their own modules (solver.js, results.js), loaded
// after the page is up; each registers { enter, leave, caseChanged, contextMenu, themeChanged }.
// A mode's 3D content is in the groups whose name starts with its prefix.
const MODES = {};
const MODE_GROUPS = { prep: 'prep', solve: 'solve', results: 'res' };
const modeOfGroup = (k) => Object.keys(MODE_GROUPS).find((m) => k.startsWith(MODE_GROUPS[m])) || 'mesher';

// ticked: only the ticked patches of the pre-processor; only: just this object, or these
function fitView(dir = null, ticked = false, only = null) {
  // frame what is solid on screen (walls), not see-through farfield boxes
  const box = new THREE.Box3();
  if (only) {
    for (const o of [only].flat()) box.expandByObject(o);
  } else if (wallViews.active()) {
    box.copy(wallViews.bounds());
  } else if (S.mode === 'prep') {
    // pre-processor: the body (walls); while the enclosure is being set up,
    // everything including the shape drawn for it
    const all = $('#prepEncGroup').open;
    // ticked: only the ticked patches that are shown, without the enclosure's shape
    if (ticked) { for (const n of PREP.selected) { const p = PREP.patches.get(n); if (p && p.mesh.visible) box.expandByObject(p.mesh); } }
    else for (const p of PREP.patches.values()) if (p.mesh.visible && (all || p.type !== 'patch')) box.expandByObject(p.mesh);
    if (all && !ticked && groups.prepPreview.children.length) box.expandByObject(groups.prepPreview);
    if (box.isEmpty() && !ticked) for (const p of PREP.patches.values()) if (p.mesh.visible) box.expandByObject(p.mesh);
  } else if (MODE_GROUPS[S.mode]) {
    // solver, results: everything that mode shows
    for (const k of Object.keys(groups)) if (modeOfGroup(k) === S.mode && groups[k].children.length) box.expandByObject(groups[k]);
  } else {
    for (const p of [...S.patches.values(), ...S.geom.values()]) if (p.visible && p.opacity > 0.5) box.expandByObject(p.mesh);
    if (S.slice) box.expandByObject(S.slice.mesh);
    if (box.isEmpty()) for (const g of [groups.mesh, groups.geom, groups.slice]) if (g.children.length) box.expandByObject(g);
  }
  if (box.isEmpty()) return;
  // the size of everything there is, shown or not (the camera's range follows it)
  { const all = new THREE.Box3(); for (const g of Object.values(groups)) if (g.children.length) all.expandByObject(g); if (!all.isEmpty()) S.sceneRadius = all.getSize(new THREE.Vector3()).length() / 2; }
  const c = box.getCenter(new THREE.Vector3()); const r = box.getSize(new THREE.Vector3()).length() / 2;
  const d = dir ? dir.clone().normalize() : camera.position.clone().sub(controls.target).normalize();
  if (!dir && d.lengthSq() === 0) d.set(1, 0.6, 0.8).normalize();
  if (dir) uprightFor(d);
  const frame = new THREE.Matrix4().lookAt(d, new THREE.Vector3(), camera.up);
  const right = new THREE.Vector3().setFromMatrixColumn(frame, 0);
  const up = new THREE.Vector3().setFromMatrixColumn(frame, 1);
  const tanY = Math.tan(THREE.MathUtils.degToRad(camera.fov / 2));
  const tanX = tanY * view.clientWidth / Math.max(1, view.clientHeight);
  if (!(tanX > 0 && r > 0)) return;
  let distance = 0;
  for (const x of [box.min.x, box.max.x]) for (const y of [box.min.y, box.max.y]) for (const z of [box.min.z, box.max.z]) {
    const offset = new THREE.Vector3(x, y, z).sub(c);
    const clearance = Math.max(Math.abs(offset.dot(right)) / tanX, Math.abs(offset.dot(up)) / tanY);
    distance = Math.max(distance, offset.dot(d) + clearance * 1.10);
  }
  camera.near = r / 1000; camera.far = Math.max(r * 100, distance + 2 * r); camera.updateProjectionMatrix();
  camera.position.copy(c).addScaledVector(d, distance + camera.near);
  controls.target.copy(c); controls.update();
}
// least: no nearer than this (m)
function flyTo(p, fraction = 0.04, least = 0) {
  const box = new THREE.Box3().expandByObject(groups.mesh.children.length ? groups.mesh : groups.geom);
  const r = box.isEmpty() ? 1 : box.getSize(new THREE.Vector3()).length();
  const d = camera.position.clone().sub(controls.target).normalize();
  controls.target.set(p[0], p[1], p[2]);
  camera.position.copy(controls.target).addScaledVector(d, Math.max(r * fraction, least)); controls.update();
}
// A marker is a cursor. Keep the centre visible while zooming in on a
// single face in a domain that can be thousands of cells across.
const targetTexture = (() => {
  const c = document.createElement('canvas');
  c.width = c.height = 96;
  const g = c.getContext('2d');
  g.translate(48, 48);
  g.beginPath();
  g.arc(0, 0, 30, 0, 2 * Math.PI);
  for (let j = 0; j < 4; ++j) {
    g.moveTo(18, 0); g.lineTo(42, 0); g.rotate(Math.PI / 2);
  }
  g.lineCap = 'round';
  for (const [width, color] of [[11, '#1c1720'], [8, '#ffffff'], [5, '#f32d44']]) {
    g.lineWidth = width; g.strokeStyle = color; g.stroke();
  }
  const map = new THREE.CanvasTexture(c);
  map.colorSpace = THREE.SRGBColorSpace;
  return map;
})();
function setMarker(points) {
  for (const o of groups.markers.children) { o.geometry.dispose(); o.material.dispose(); }
  groups.markers.clear(); S.markers = points;
  viewDirty = true;
  if (!points.length) return;
  const geometry = new THREE.BufferGeometry().setFromPoints(points.map(p => new THREE.Vector3(...p.at)));
  const m = new THREE.Points(geometry, new THREE.PointsMaterial({
    map: targetTexture, size: 36, sizeAttenuation: false,
    depthTest: false, depthWrite: false, transparent: true,
  }));
  m.renderOrder = 10; groups.markers.add(m);
}
// Display the real sizing radius. A marker scaled to the far field can
// cover the entire blade foot. Three great circles leave the mesh visible.
function showRepairSphere(site) {
  const { centre, radius, adjacentCentre } = site;
  setMarker([]);
  S.markers = [{ at: centre, repair: site.face }];
  const at = new THREE.Vector3(...centre);
  const toward = adjacentCentre ? new THREE.Vector3(...adjacentCentre).sub(at) : new THREE.Vector3();
  if (!toward.lengthSq()) toward.copy(camera.position).sub(controls.target);
  toward.normalize();
  const points = [];
  for (let plane = 0; plane < 3; ++plane) {
    for (let i = 0; i < 96; ++i) for (const j of [i, i + 1]) {
      const angle = Math.PI * j / 48;
      points.push(new THREE.Vector3().setComponent(plane, radius * Math.cos(angle))
        .setComponent((plane + 1) % 3, radius * Math.sin(angle)));
    }
  }
  const style = { color: 0xffb852, depthTest: false, depthWrite: false, transparent: true };
  const wire = new THREE.LineSegments(new THREE.BufferGeometry().setFromPoints(points), new THREE.LineBasicMaterial(style));
  const dot = new THREE.Mesh(new THREE.SphereGeometry(radius / 40, 12, 8), new THREE.MeshBasicMaterial(style));
  wire.position.copy(at); dot.position.copy(at);
  wire.renderOrder = 10; dot.renderOrder = 11; groups.markers.add(wire, dot);
  const halfAngle = Math.atan(Math.tan(THREE.MathUtils.degToRad(camera.fov / 2)) * Math.min(1, camera.aspect));
  controls.target.copy(at);
  camera.position.copy(at).addScaledVector(toward, 1.55 * radius / Math.sin(halfAngle));
  camera.lookAt(at); controls.update();
}
function updateClipping() {
  const on = $('#clipSurfaces').checked && S.slice;
  for (const p of S.patches.values()) { p.mesh.material.clippingPlanes = on ? [clipPlane] : []; p.edges.material.clippingPlanes = on ? [clipPlane] : []; p.mesh.material.needsUpdate = true; p.edges.material.needsUpdate = true; }
}

// --------------------------------------------------------------- loading --
// the builds a run can use (OpenFOAM 13, 14): shown when there is a choice
function fillBuilds() {
  const sel = $('#runBuild'); const builds = (S.info && S.info.builds) || [];
  if (!sel) return;
  sel.innerHTML = builds.map((b) => `<option value="${esc(b.path)}"${b.default ? ' selected' : ''}>OpenFOAM ${esc(b.openfoam || '?')}</option>`).join('');
  sel.hidden = builds.length < 2;
}
async function loadInfo() {
  S.info = await api('info');
  if (S.info.cores) {
    const threads = $('#runThreads');
    threads.max = S.info.cores;
    threads.value = S.info.cores;
    threads.title = `Mesher threads (${S.info.cores} logical CPUs available to this process)`;
  }
  fillBuilds();
  S.schema = await api('schema');
  S.schemaIndex = new Map(S.schema.map((e) => [e.path + ' ' + e.key, e]));
  await refreshCases();
  showAiStatus(S.info.ai);
  await pollChat(true);
  if (!S.info.ai.ready) addChat('sys', 'The assistant is not set up yet. Click ⚙ above to choose Claude, Gemini, DeepSeek or an OpenAI-compatible provider (GPT, Azure, or a local model) and add a key. The mesher tools also work from Claude Code or Codex through the MCP server.');
}
// assistant settings (stored on the server; the key never comes back)
const AI_HINTS = {
  'claude-code': { model: 'optional: opus, sonnet … (blank = your default)', base: '', sub: true },
  codex: { model: 'optional (blank = your default)', base: '', sub: true },
  anthropic: { model: 'claude-opus-5-6', base: 'https://api.anthropic.com (default)' },
  openai: { model: 'model name, e.g. from your provider’s list', base: 'https://api.openai.com/v1 (default) · local: http://localhost:11434/v1' },
  gemini: { model: 'model name: use List models for my key', base: 'https://generativelanguage.googleapis.com/v1beta/openai (default)' },
  deepseek: { model: 'model name: use List models for my key', base: 'https://api.deepseek.com (default)' },
};
const AI_LABELS = { 'claude-code': 'Claude (subscription)', codex: 'ChatGPT (plan)', anthropic: 'Claude API', openai: 'OpenAI-compatible', gemini: 'Gemini API', deepseek: 'DeepSeek API' };
function showAiStatus(ai) {
  S.ai = ai;
  const label = ai.provider === 'openai' && ai.local ? 'local model' : (AI_LABELS[ai.provider] || ai.provider);
  $('#aiStatus').textContent = ai.ready ? label + (ai.model ? ' · ' + ai.model : '') + ({ write: ' · can run', full: ' · full access' }[ai.access] || ' · read-only') : (ai.subscription ? 'CLI not found' : 'not set up');
  $('#aiStatus').className = 'small ' + (ai.ready ? 'good' : 'warnc');
}
function openAiSettings() {
  const ai = S.ai || {};
  $('#aiProvider').value = ai.provider || 'anthropic';
  fillAiHints();
  $('#aiModel').value = ai.model || '';
  $('#aiBase').value = ai.baseUrl && !Object.values(AI_HINTS).some((h) => h.base.startsWith(ai.baseUrl)) ? ai.baseUrl : '';
  for (const r of document.querySelectorAll('input[name=aiAccess]')) { r.checked = r.value === (ai.access || 'read'); r.onchange = () => { $('#aiFullNote').hidden = aiAccess() !== 'full'; }; }
  $('#aiFullNote').hidden = aiAccess() !== 'full';
  $('#aiKey').value = ''; $('#aiKey').placeholder = ai.hasKey ? `in memory (${ai.keyHint}) — paste to replace` : 'paste key (kept in memory until the GUI closes)';
  $('#aiSettings').hidden = false;
}
function aiAccess() { const r = document.querySelector('input[name=aiAccess]:checked'); return r ? r.value : 'read'; }
function fillAiHints() {
  const h = AI_HINTS[$('#aiProvider').value]; $('#aiModel').placeholder = h.model; $('#aiBase').placeholder = h.base;
  // subscription providers need no key or endpoint
  $('#aiKeyRow').hidden = !!h.sub; $('#aiBaseRow').hidden = !!h.sub; $('#aiSubNote').hidden = !h.sub;
  $('#aiListModels').hidden = !!h.sub; $('#aiClearKey').hidden = !!h.sub; $('#aiModelPick').innerHTML = '';
}
$('#aiSettingsBtn').onclick = () => ($('#aiSettings').hidden ? openAiSettings() : ($('#aiSettings').hidden = true));
$('#aiClose').onclick = () => ($('#aiSettings').hidden = true);
$('#aiProvider').onchange = () => { fillAiHints(); if ($('#aiProvider').value !== (S.ai && S.ai.provider)) $('#aiModel').value = ''; };
$('#aiSettings').onsubmit = async (e) => {
  e.preventDefault();
  try {
    const ai = await post('ai', { provider: $('#aiProvider').value, model: $('#aiModel').value, baseUrl: $('#aiBase').value, access: aiAccess(), key: $('#aiKey').value });
    showAiStatus(ai); $('#aiSettings').hidden = true;
    addChat('sys', ai.ready ? `Assistant ready: ${ai.model} (this session only).` : 'Set, but not ready yet: a model' + (ai.local ? '' : ' and a key') + ' are needed.');
  } catch (err) { toast('Error: ' + err.message, 6000); }
};
$('#aiListModels').onclick = async () => {
  // the key must be saved first (it stays on the server): save what is typed, then ask
  try {
    const ai = await post('ai', { provider: $('#aiProvider').value, model: $('#aiModel').value, baseUrl: $('#aiBase').value, access: aiAccess(), key: $('#aiKey').value });
    showAiStatus(ai); $('#aiKey').value = ''; $('#aiKey').placeholder = ai.hasKey ? `in memory (${ai.keyHint})` : 'paste key';
    const r = await api('ai/models');
    // chat models first: drop embeddings, audio, image, moderation and similar
    const skip = /embed|whisper|tts|audio|dall-e|image|moderation|transcribe|realtime|search|davinci|babbage/i;
    const chat = r.models.filter((m) => !skip.test(m));
    $('#aiModelList').innerHTML = chat.map((m) => `<option value="${esc(m)}">`).join('');
    $('#aiModelPick').innerHTML = chat.length ? `<p class="muted">${chat.length} chat models available to your key — click one, then Save:</p>` +
      chat.map((m) => `<div class="item clickable" data-m="${esc(m)}"><span class="name">${esc(m)}</span></div>`).join('') : '<p class="warnc">No chat models returned.</p>';
    for (const el of document.querySelectorAll('#aiModelPick [data-m]')) el.onclick = () => {
      $('#aiModel').value = el.dataset.m;
      for (const x of document.querySelectorAll('#aiModelPick .item')) x.classList.toggle('sel', x === el);
    };
  } catch (err) { $('#aiModelPick').innerHTML = `<p class="bad">${esc(err.message)}</p>`; }
};
$('#aiClearKey').onclick = async () => { const ai = await post('ai', { provider: $('#aiProvider').value, model: $('#aiModel').value, baseUrl: $('#aiBase').value, access: aiAccess(), key: '-' }); showAiStatus(ai); toast('Key removed'); };
async function refreshCases() {
  if (S.info) { const i = await api('info'); S.info.workRoots = i.workRoots; }
  S.cases = (await api('cases', { limit: 1000 })).sort((a, b) => (b.modified || 0) - (a.modified || 0));   // newest first
  $('#caseList').innerHTML = S.cases.map((c) => `<option value="${esc(rel(c.case))}">${esc(c.status)}${c.cells ? ' · ' + c.cells.toLocaleString() + ' cells' : ''}</option>`).join('');
  renderRunList();
}

// Case picker: a searchable list of every case; partial names are resolved.
function caseMatches(text) {
  const t = (text || '').trim().toLowerCase();
  if (!t) return S.cases;
  return S.cases.filter((c) => rel(c.case).toLowerCase().includes(t));
}
function showCasePanel() {
  const list = caseMatches($('#caseInput').value).slice(0, 200);
  const p = $('#casePanel');
  p.innerHTML = list.length ? list.map((c, i) => `<div class="item ${i === 0 ? 'sel' : ''}" data-open="${esc(c.case)}">${statusChip(c.status)}<span class="name">${esc(rel(c.case))}</span><span class="meta">${c.cells ? (c.cells / 1e6).toFixed(2) + 'M' : ''}</span></div>`).join('')
    : '<p class="muted small" style="padding:6px">No case matches.</p>';
  p.innerHTML += '<div class="item browse" id="casePanelBrowse"><span class="name">Browse folders for a case that is not in this list…</span></div>';
  $('#casePanelBrowse').onmousedown = (e) => { e.preventDefault(); p.hidden = true; openBrowser(); };
  $$('#casePanel [data-open]').forEach((el) => el.onmousedown = (e) => { e.preventDefault(); p.hidden = true; openCase(el.dataset.open); });
  p.hidden = false;
}
function caseMessage(text, error = false) { const m = $('#caseMsg'); m.textContent = text; m.title = text; m.className = 'small ' + (error ? 'err' : 'muted'); }
async function openTyped() {
  const text = $('#caseInput').value.trim();
  if (!text) { showCasePanel(); return; }
  const exact = S.cases.find((c) => rel(c.case) === text || c.case === text);
  if (exact) return openCase(exact.case);
  const m = caseMatches(text);
  if (m.length === 1) return openCase(m[0].case);
  if (m.length > 1) { caseMessage(`${m.length} cases match “${text}” — pick one from the list`); showCasePanel(); return; }
  return openCase(text);   // maybe a case the list does not know yet
}

// Folder browser: open a case anywhere on this machine, and manage the folders the
// case list shows. A case opened from here joins the list at once (no restart).
const browser = { data: null };
// ---- Guide: docs/GUIDE.md, by section, with search ----
// A small Markdown reader: paragraphs, bullet and numbered lists, tables, **bold**, `code`.
function mdInline(t) {
  return esc(t).replace(/`([^`]+)`/g, '<code>$1</code>').replace(/\*\*([^*]+)\*\*/g, '<b>$1</b>');
}
function mdBlock(text) {
  const lines = text.split('\n'), out = [];
  let i = 0;
  while (i < lines.length) {
    const l = lines[i];
    if (!l.trim()) { i++; continue; }
    if (/^\s*\|/.test(l)) {                                   // table
      const rows = [];
      while (i < lines.length && /^\s*\|/.test(lines[i])) { rows.push(lines[i].trim().replace(/^\||\|$/g, '').split('|').map((c) => c.trim())); i++; }
      const body = rows.filter((r) => !r.every((c) => /^:?-+:?$/.test(c)));
      out.push('<table class="guideTable"><thead><tr>' + body[0].map((c) => `<th>${mdInline(c)}</th>`).join('') + '</tr></thead><tbody>'
        + body.slice(1).map((r) => '<tr>' + r.map((c) => `<td>${mdInline(c)}</td>`).join('') + '</tr>').join('') + '</tbody></table>');
      continue;
    }
    const bullet = /^\s*(-|\d+\.)\s+/;
    if (bullet.test(l)) {                                     // list (items may wrap onto indented lines)
      const ordered = /^\s*\d+\./.test(l), items = [];
      while (i < lines.length && (bullet.test(lines[i]) || (/^\s{2,}\S/.test(lines[i]) && items.length))) {
        if (bullet.test(lines[i])) items.push(lines[i].replace(bullet, '')); else items[items.length - 1] += ' ' + lines[i].trim();
        i++;
      }
      out.push(`<${ordered ? 'ol' : 'ul'}>` + items.map((t) => `<li>${mdInline(t)}</li>`).join('') + `</${ordered ? 'ol' : 'ul'}>`);
      continue;
    }
    const para = [];
    while (i < lines.length && lines[i].trim() && !/^\s*\|/.test(lines[i]) && !bullet.test(lines[i])) { para.push(lines[i].trim()); i++; }
    out.push(`<p>${mdInline(para.join(' '))}</p>`);
  }
  return out.join('');
}
const guide = { sections: [], at: 0 };
async function openGuide(search) {
  modal('<div id="guideBox"><p class="muted">Reading the guide…</p></div>', [['Close', null]]);
  await guideLoad(search || '');
}
async function guideLoad(search) {
  const box = $('#guideBox');
  let d;
  try { d = await api('guide', search ? { search } : {}); } catch (e) { if (box) box.innerHTML = `<p class="err">${esc(e.message)}</p>`; return; }
  guide.sections = d.sections.filter((x) => x.level === 2 || d.sections.length === 1);
  guide.at = 0;
  guide.search = search;
  renderGuide();
}
function renderGuide() {
  const box = $('#guideBox');
  if (!box) return;
  const s = guide.sections[guide.at];
  box.innerHTML = `<div class="guideTop"><input id="guideSearch" placeholder="Search the guide (for example: trailing edge, y+, inlet)" value="${esc(guide.search || '')}" spellcheck="false">
      <button class="btn" id="guideGo">Search</button>${guide.search ? '<button class="btn ghost" id="guideAll">All sections</button>' : ''}</div>
    <div class="guideCols"><div class="guideToc">${guide.sections.map((x, i) => `<a href="#" data-i="${i}" class="${i === guide.at ? 'on' : ''}">${esc(x.title)}</a>`).join('') || '<span class="muted small">Nothing mentions those words.</span>'}</div>
    <div class="guideText" id="guideText">${s ? `<h3>${esc(s.title)}</h3>${mdBlock(s.text)}` : ''}</div></div>`;
  const go = () => guideLoad($('#guideSearch').value.trim());
  $('#guideGo').onclick = go;
  $('#guideSearch').onkeydown = (e) => { if (e.key === 'Enter') go(); };
  const all = $('#guideAll');
  if (all) all.onclick = () => guideLoad('');
  box.querySelectorAll('.guideToc a').forEach((a) => { a.onclick = (e) => { e.preventDefault(); guide.at = +a.dataset.i; renderGuide(); }; });
}

async function openBrowser(path) {
  modal('<div id="browseBox"><p class="muted">Reading folders…</p></div>', [['Close', null]]);
  let start = path;
  if (!start) { try { start = localStorage.getItem('mesher.browsePath') || ''; } catch (e) { start = ''; } }
  if (!(await browseTo(start)) && start) await browseTo('');
}
async function browseTo(path) {
  let d;
  const seq = browser.seq = (browser.seq || 0) + 1;      // a slow answer must not replace a later one
  try { d = await api('browse', path ? { path } : {}); }
  catch (e) { if (seq !== browser.seq) return false; const m = $('#browseMsg'); if (m) { m.textContent = e.message; m.className = 'small err'; } else $('#browseBox').innerHTML = `<p class="err">${esc(e.message)}</p>`; return false; }
  if (seq !== browser.seq) return false;
  browser.data = d;
  try { localStorage.setItem('mesher.browsePath', d.path); } catch (e) { /* private mode */ }
  renderBrowser();
  return true;
}
function renderBrowser() {
  const d = browser.data, box = $('#browseBox');
  if (!box) return;
  box.dataset.path = d.path;
  const cases = d.entries.filter((e) => e.case).length;
  let here;
  if (d.isCase) here = `This folder is a case. <button class="btn primary" id="browseOpenHere">Open it</button>`;
  else if (!d.casesBelow) here = 'No cases in this folder or the two levels below it.';
  else if (d.inList) here = `${d.casesBelow} case${d.casesBelow > 1 ? 's' : ''} here, already in your case list.`;
  else here = `${d.casesBelow} case${d.casesBelow > 1 ? 's' : ''} in this folder. <button class="btn" id="browseAdd" title="Every case in this folder (and up to two levels below) appears in the case list from now on">Add ${d.casesBelow > 1 ? 'them all' : 'it'} to my case list</button>`;
  box.innerHTML = `<h3>Open a case</h3>
    <div class="row"><button class="btn" id="browseUp" ${d.parent ? '' : 'disabled'} title="Up one folder">&#8593; Up</button><input id="browsePath" class="wide" value="${esc(d.path)}" spellcheck="false" title="A folder on this machine; Enter goes there"><button class="btn" id="browseGo">Go</button></div>
    <div class="row browse-roots"><span class="muted small">Go to:</span> <a href="#" data-go="${esc(d.home)}">Home</a>${d.roots.map((r) =>
      ` <span class="root${r.missing ? ' missing' : ''}"><a href="#" data-go="${esc(r.path)}" title="${esc(r.path)}${r.missing ? ' (folder not found)' : ''}">${esc(r.path.split('/').pop() || '/')}</a>${r.default ? '' : `<button class="x" data-drop="${esc(r.path)}" title="Take this folder out of the case list (nothing is deleted)">&times;</button>`}</span>`).join('')}</div>
    <p class="small" id="browseHere">${here}</p>
    <p class="small"><a href="#" id="browseTutorial">Start from an OpenFOAM tutorial…</a></p>
    <div id="browseList">${d.entries.length ? d.entries.map((e) => e.case
      ? `<div class="item case" data-case="${esc(e.path)}" title="Open this case">${statusChip(e.status)}<span class="name">${esc(e.name)}</span><span class="meta">${e.cells ? e.cells.toLocaleString() + ' cells' : ''}${e.solved ? ' · solved' : ''}</span></div>`
      : `<div class="item dir" data-go="${esc(e.path)}"><span class="fold">&#9656;</span><span class="name">${esc(e.name)}</span><span class="meta">${e.hasCases ? 'has cases' : ''}</span></div>`).join('')
      : '<p class="muted small" style="padding:6px">No subfolders.</p>'}</div>
    <p class="small muted" id="browseMsg">${cases ? 'Click a case to open it; click a folder to look inside.' : 'Click a folder to look inside.'}${d.kept ? '' : ' Folders added now are forgotten when the GUI server stops (its case folders were given on the command line).'}</p>`;
  $('#browseUp').onclick = () => browseTo(d.parent);
  $('#browseGo').onclick = () => browseTo($('#browsePath').value.trim());
  $('#browsePath').onkeydown = (e) => { if (e.key === 'Enter') { e.preventDefault(); browseTo($('#browsePath').value.trim()); } };
  $$('#browseBox [data-go]').forEach((el) => el.onclick = (e) => { e.preventDefault(); browseTo(el.dataset.go); });
  $$('#browseBox [data-case]').forEach((el) => el.onclick = () => openBrowsed(el.dataset.case));
  $$('#browseBox [data-drop]').forEach((el) => el.onclick = async () => {
    try { await post('roots', { remove: el.dataset.drop }); } catch (e) { toast('Error: ' + e.message, 6000); return; }
    await refreshCases(); await browseTo(d.path);
  });
  if ($('#browseTutorial')) $('#browseTutorial').onclick = (e) => { e.preventDefault(); if (MODES.solve && MODES.solve.tutorial) MODES.solve.tutorial(); };
  if ($('#browseOpenHere')) $('#browseOpenHere').onclick = () => openBrowsed(d.path);
  if ($('#browseAdd')) $('#browseAdd').onclick = async () => {
    try { await post('roots', { add: d.path }); } catch (e) { toast('Error: ' + e.message, 6000); return; }
    await refreshCases(); await browseTo(d.path);
    toast(`${d.casesBelow} case${d.casesBelow > 1 ? 's' : ''} added to the case list`);
  };
}
async function openBrowsed(path) {
  // a case outside the case folders joins them (the case folder itself, nothing wider)
  const inList = (S.info.workRoots || []).some((r) => path === r || path.startsWith(r + '/'));
  if (!inList) {
    try { await post('roots', { add: path }); } catch (e) { toast('Error: ' + e.message, 6000); return; }
  }
  await refreshCases();
  $('#modal').hidden = true;
  await openCase(path);
}

async function openCase(path) {
  if (!path) return;
  const pending = Object.keys(S.edits).length;
  const sameCase = S.case && (path === S.case || rel(path) === rel(S.case));
  if (pending && !sameCase && !(await ask(`${pending} setting change${pending > 1 ? 's are' : ' is'} not saved. Open another case and drop ${pending > 1 ? 'them' : 'it'}?`, 'Open it'))) return;
  $('#casePanel').hidden = true;
  // Prevent a click from targeting the previous case, or a half-loaded one.
  S.opening = (S.opening || 0) + 1;
  renderRunButton();
  caseMessage('opening ' + rel(path) + '…');
  await guarded(async () => {
    let info;
    try { info = await api('case', { case: path }); }
    catch (e) { caseMessage(e.message, true); throw e; }
    caseMessage('');
    // reloading the same case (e.g. when a run finishes) keeps unsaved edits
    const keep = S.case === info.case ? S.edits : {};
    S.case = info.case; S.caseInfo = info; S.edits = keep;
    // the folder worked in: the one this case lies in (new cases are made there unless another is chosen)
    S.workFolder = String(info.case).replace(/\/[^/]+\/?$/, '') || S.workFolder;
    $('#caseInput').title = 'Case folder: ' + info.case + '\nWorking folder (new cases are made here): ' + S.workFolder;
    $('#caseInput').value = rel(info.case);
    const u = new URL(location); u.searchParams.set('case', rel(info.case)); history.replaceState(null, '', u);
    clearScene();
    debugGroup.clear(); S.debug = { catalog: null, isolated: null, saved: null };
    $('#catalog').innerHTML = ''; $('#inspector').innerHTML = ''; $('#exitIsolate').hidden = true; renderPins();
    S.meshDict = await api('meshdict', { case: S.case });
    renderStatus(); renderQuality(); renderSettings();
    if (info.hasMesh) await loadPatches();
    else { $('#patchList').innerHTML = '<p class="muted small">This case has no mesh yet. Set it up under Setup, then press Run mesher at the top.</p>'; if (S.meshDict) await loadGeometry(); if (!sameCase) activateTab('settings'); }
    if (info.running) { startPolling(); openLog('mesher'); } else if (!$('#logdock').hidden) { resetLog(); pollLog(); }
    $('#stopMesh').hidden = !info.running; if (!info.running) $('#runMemory').hidden = true;
  }, 'Opening case…');
  --S.opening;
  renderRunButton();
  for (const m of Object.values(MODES)) if (m.caseChanged) m.caseChanged();
}
function clearScene() {
  wallViews.reset(); setMarker([]); setPivot(null); PICKED.clear();
  S.layerPlan = null;
  // the mesher's own content; the other modes look after theirs
  for (const [k, g] of Object.entries(groups)) if (modeOfGroup(k) === 'mesher') g.clear();
  S.patches.clear(); S.geom.clear(); S.slice = null; S.problems.clear(); S.markers = []; S.tess = new Map(); S.sizes = null; S.activeShape = null;
  S.bounds = null;     // the next case's own (a case without a mesh took the last case's otherwise)
  $('#legend').hidden = true; $('#geomList').innerHTML = ''; $('#sliceInfo').textContent = '';
}
async function loadPatches() {
  const d = await api('patches', { case: S.case });
  groups.mesh.clear(); S.patches.clear(); PICKED.clear();
  const hasWalls = d.patches.some((p) => p.type === 'wall');
  d.patches.forEach((p, i) => {
    const colour = patchColour(i); const s = buildSurface(p, colour);
    s.mesh.userData = { kind: 'patch', name: p.name };
    groups.mesh.add(s.mesh); groups.mesh.add(s.edges);
    const obj = { ...s, colour, name: p.name, type: p.type, nFaces: p.nFaces, visible: true, opacity: 1 };
    S.patches.set(p.name, obj);
    // open the view on the walls: flow patches (inlet, outlet, farfield, ...) start see-through
    if (hasWalls && p.type !== 'wall') { setOpacity(obj, 0.12); s.edges.material.opacity = 0.08; }
  });
  S.bounds = d.bounds;
  renderPatchList(); wallViews.patchOptions(); updateSliceRange(); applyTheme(); fitView();
}
// a case made by mesh steps or from other cases has no input surface: nothing is asked of the server that needs one
const NO_SURFACE = 'This case has no input surface: its mesh does not come from the mesher (see Mesh steps on the Mesh tab).';
const noSurface = () => !!S.caseInfo && S.caseInfo.hasSurface === false;
async function loadGeometry() {
  if (noSurface()) { groups.geom.clear(); S.geom.clear(); S.sizes = null; renderGeomList(); $('#geomFile').textContent = NO_SURFACE; return; }
  await guarded(async () => {
    const d = await api('geometry', { case: S.case });
    groups.geom.clear(); S.geom.clear();
    d.patches.forEach((p, i) => {
      const colour = patchColour(i + 3); const s = buildSurface(p, colour);
      s.mesh.userData = { kind: 'geom', name: p.name };
      groups.geom.add(s.mesh); groups.geom.add(s.edges);
      S.geom.set(p.name, { ...s, colour, name: p.name, nFaces: p.nFaces, visible: true, opacity: 1 });
    });
    $('#geomFile').textContent = rel(d.file);
    if (!S.bounds) { S.bounds = d.bounds; updateSliceRange(); }
    groups.tess.clear(); S.tess = new Map();
    await refreshSizes();
    renderGeomList(); applyTheme(); fitView();
  }, 'Loading surface…');
}

// ------------------------------------------------ wall cell sizes per patch --
// pending target sizes (not yet applied) live in S.edits like any other edit
const sizeKey = (name) => editKey(['localRefinement', name, 'cellSize']);
function pendingSizes() {
  const o = {};
  for (const k of Object.keys(S.edits)) { const m = k.match(/^localRefinement\/(.+)\/cellSize$/); if (m) o[m[1]] = S.edits[k]; }
  return o;
}
async function refreshSizes() {
  if (noSurface()) { S.sizes = null; return; }
  try { S.sizes = await api('patchsizes', { case: S.case, pending: JSON.stringify(pendingSizes()) }); } catch (e) { S.sizes = null; }
}
const mm = (v) => v == null ? '–' : String(Number((v * 1000).toPrecision(3))) + ' mm';
function octreeSize(want, info) {
  let k = 0; while (info.maxCellSize / 2 ** k > want * (1 + 1e-9) && k < 40) k++; return [info.maxCellSize / 2 ** k, k];
}
function sizeDialog(name) {
  const info = S.sizes && S.sizes[name];
  if (!info) { toast('Cell sizes need maxCellSize in the meshDict'); return; }
  const cur = info.target ?? '';
  modal(`<h3>Target cell size: ${esc(name)}</h3>
    <div class="row"><label>Target (m)</label><input id="sizeIn" class="wide" value="${cur}" placeholder="empty: use the global size"></div>
    <p id="sizeOut" class="small"></p>
    <p class="muted small">Written as localRefinement → ${esc(name)} → cellSize. The mesher uses octree cells of
      maxCellSize / 2<sup>k</sup> (maxCellSize ${mm(info.maxCellSize)}), the largest such size not above the target.
      boundaryCellSize${info.boundaryCellSize ? ' (' + mm(info.boundaryCellSize) + ')' : ''} applies to every wall, so a target above it has no effect.
      Like every edit, it is applied with “Review changes” (Setup tab), which creates a new case folder.</p>`,
    [['Set', async () => {
      const v = $('#sizeIn').value.trim();
      const orig = getAt(S.meshDict, ['localRefinement', name, 'cellSize']);
      if (v === '') { if (orig === undefined) delete S.edits[sizeKey(name)]; else S.edits[sizeKey(name)] = null; }
      else { const x = Number(v); if (!(x > 0)) throw new Error('size must be a positive number in metres'); if (x === orig) delete S.edits[sizeKey(name)]; else S.edits[sizeKey(name)] = x; }
      await refreshSizes(); renderGeomList(); updateEditBar();
      if (S.tess.has(name)) await tessellate(name);
      toast(`${name}: ${mm(S.sizes[name].size)} cells (pending: Review changes in Setup)`, 5000);
    }], ['Cancel', null]]);
  const show = () => {
    const v = Number($('#sizeIn').value); const base = Math.min(info.maxCellSize, info.boundaryCellSize || Infinity);
    const want = v > 0 ? Math.min(v, base) : base; const [h, k] = octreeSize(want, info);
    $('#sizeOut').innerHTML = `Mesher will use <b>${mm(h)}</b> cells on this wall (level ${k})` + (v > 0 && v > base ? ' — the global size is already finer' : '');
  };
  $('#sizeIn').oninput = show; show(); $('#sizeIn').focus();
}
async function tessellate(name) {
  await guarded(async () => {
    const pend = pendingSizes()[name];
    const d = await api('tessellate', pend ? { case: S.case, patch: name, size: pend } : { case: S.case, patch: name });
    clearTess(name);
    const g = new THREE.BufferGeometry();
    g.setAttribute('position', new THREE.BufferAttribute(decode(d.segments, Float32Array), 3));
    const lines = new THREE.LineSegments(g, new THREE.LineBasicMaterial({ color: 0x9fe8ff, transparent: true, opacity: 0.95 }));
    lines.userData = { kind: 'tess', name };
    groups.tess.add(lines); S.tess.set(name, { lines, info: d });
    const p = S.geom.get(name); if (p) { p.edges.visible = false; }
    toast(`${name}: ${mm(d.size)} wall cells (level ${d.level}, from ${d.governedBy}); ${d.nSegments.toLocaleString()} grid lines`, 6000);
  }, 'Tessellating…');
}
function clearTess(name) {
  const t = S.tess.get(name); if (!t) return;
  groups.tess.remove(t.lines); t.lines.geometry.dispose(); S.tess.delete(name);
  const p = S.geom.get(name); if (p) p.edges.visible = p.visible && S.edgesOn;
}

// ------------------------------------------------------------- side lists --
const PICKED = new Set();      // the selected parts of the mesh or the input surface (Fit selected)
function itemRow(obj, kind) {
  const div = document.createElement('div'); div.className = 'item';
  const cov = kind === 'patch' ? coverageOf(obj.name) : null;
  div.innerHTML = `<input type="checkbox" ${obj.visible ? 'checked' : ''} title="Show">
    <span class="swatch" style="background:#${obj.colour.getHexString()}"></span>
    <span class="name clickable" title="${esc(obj.name)}">${esc(obj.name)}</span>
    <span class="meta" title="${cov !== null ? 'faces, and the share of the wall with layers' : 'faces'}">${kind === 'geom' && S.sizes && S.sizes[obj.name] ? `<span title="wall cell size the mesher will use${S.sizes[obj.name].source === 'pending edit' ? ' (pending edit)' : ''}" class="${S.sizes[obj.name].source === 'pending edit' ? 'warnc' : ''}">${mm(S.sizes[obj.name].size)}</span> · ` : ''}${obj.nFaces.toLocaleString()}${cov !== null ? ' · ' + cov.toFixed(1) + ' %' : ''}</span>
    <input type="range" min="0" max="100" value="${Math.round(obj.opacity * 100)}" title="Opacity">`;
  const [cb, , name, , op] = div.children;
  cb.onchange = () => { obj.visible = cb.checked; obj.mesh.visible = obj.visible; obj.edges.visible = obj.visible && S.edgesOn && !(kind === 'geom' && S.tess.has(obj.name)); syncTess(); };
  op.oninput = () => setOpacity(obj, op.value / 100);
  // a click selects the part (Ctrl or Shift: more than one), a double click shows it alone
  name.title = obj.name + ' (click: select, Ctrl+click: select more, double click: show only this one)';
  name.onclick = (ev) => pickPart(obj, ev.ctrlKey || ev.shiftKey || ev.metaKey);
  name.ondblclick = () => isolate(kind === 'patch' ? S.patches : S.geom, obj.name);
  div.shownPart = obj; div.classList.toggle('sel', PICKED.has(obj));
  return div;
}
function renderPatchList() {
  const l = $('#patchList'); l.innerHTML = '';
  if (!S.patches.size) { l.innerHTML = '<p class="muted small">No mesh loaded.</p>'; return; }
  for (const p of S.patches.values()) l.appendChild(itemRow(p, 'patch'));
}
function renderGeomList() { const l = $('#geomList'); l.innerHTML = ''; for (const p of S.geom.values()) l.appendChild(itemRow(p, 'geom')); }
// a cell preview is shown only while its patch is
function syncTess() { for (const [name, x] of S.tess) { const p = S.geom.get(name); x.lines.visible = !!(p && p.visible); } }
function setOpacity(obj, o) { obj.opacity = o; obj.mesh.material.opacity = o; obj.mesh.material.depthWrite = o > 0.99; obj.mesh.visible = obj.visible && o > 0.01; }
function isolate(map, name) {
  for (const p of map.values()) { p.visible = p.name === name; p.mesh.visible = p.visible; p.edges.visible = p.visible && S.edgesOn; }
  map === S.patches ? renderPatchList() : renderGeomList(); syncTess();
}
function showAll(map) { for (const p of map.values()) { p.visible = true; p.mesh.visible = true; p.edges.visible = S.edgesOn && !(map === S.geom && S.tess.has(p.name)); } map === S.patches ? renderPatchList() : renderGeomList(); syncTess(); }
// The share of a patch that has layers, in per cent; null where none were asked for. As measured on the finished mesh.
// Without that (the run is not over, or an old one) the mesher's own count by points: it has every patch, also those
// without layers, and patches that are meshed as one wall are in it under one of their names (the others have 0 points).
function coverageOf(name) {
  const s = S.caseInfo && S.caseInfo.summary; if (!s) return null;
  if (s.layerReport) {
    const v = s.layerReport[name];
    return v && v.areaWithLayersPct != null ? v.areaWithLayersPct : null;
  }
  if (!s.passes) return null;
  const kept = s.passes.find((p) => p.kept) || s.passes[s.passes.length - 1];
  const c = kept && kept.layerCoverage && kept.layerCoverage[name];
  return c && c.total ? c.pct : null;
}

// Walls that did not get the layers asked for, in a sentence each ('' if there are none). A note, not a verdict: the mesh
// is valid without them.
function layersShort(s) {
  const lines = Object.entries(s.layerReport || {}).map(([name, v]) => {
    const asked = v.requested && v.requested.nLayers;
    if (v.notMade) return `<b>${esc(name)}</b>: none of the ${asked} layers. ${esc(v.notMade)}.`;
    if (!(v.areaWithLayersPct >= 0.5)) return `<b>${esc(name)}</b>: none of the ${asked} layers.`;
    if (v.layersMedian < asked) return `<b>${esc(name)}</b>: ${v.layersMedian} of ${asked} layers on most of the wall, as measured${v.jumpToNextCell > 5 ? '; the cell above them is ' + fmt(v.jumpToNextCell, 2) + ' times as thick as the last one' : ''}.`;
    return v.areaWithLayersPct < 90 ? `<b>${esc(name)}</b>: layers on ${fmt(v.areaWithLayersPct, 3)} % of the wall.` : '';
  }).filter((x) => x);
  return lines.length ? '<div id="layersShort" class="small"><p class="warnc">Fewer wall layers than asked for</p><ul>' + lines.map((x) => '<li>' + x + '</li>').join('') + '</ul></div>' : '';
}

// ---------------------------------------------------------------- slices --
// The plane: its normal (X, Y, Z, or any typed direction: "n") and its position along the normal (the slider, or a
// number typed in the box next to it: the distance of the plane from the origin along the normal).
function sliceNormal() {
  if (S.sliceAxis !== 'n') { const n = [0, 0, 0]; n['xyz'.indexOf(S.sliceAxis)] = 1; return n; }
  const v = ($('#sliceNormal').value || '').split(/[\s,;]+/).filter((x) => x).map(Number);
  const l = Math.hypot(...v);
  if (v.length !== 3 || !(l > 0)) throw new Error('the normal is three numbers, e.g. 1, 0, 0');
  return v.map((x) => x / l);
}
function updateSliceRange() {
  $('#sliceNormalRow').hidden = S.sliceAxis !== 'n';
  if (!S.bounds) return;
  let n; try { n = sliceNormal(); } catch (e) { return; }
  let lo = Infinity, hi = -Infinity;
  for (const x of [S.bounds[0][0], S.bounds[1][0]]) for (const y of [S.bounds[0][1], S.bounds[1][1]]) for (const z of [S.bounds[0][2], S.bounds[1][2]]) {
    const d = n[0] * x + n[1] * y + n[2] * z; lo = Math.min(lo, d); hi = Math.max(hi, d);
  }
  $('#slicePos').dataset.lo = lo; $('#slicePos').dataset.hi = hi;
  // the arrows of the number box: a ten-thousandth of the model, rounded to 1, 2 or 5 (a metre each otherwise)
  if (hi > lo) { const x = (hi - lo) / 1e4, e = 10 ** Math.floor(Math.log10(x)); $('#slicePosNum').step = +((x / e >= 5 ? 5 : x / e >= 2 ? 2 : 1) * e).toPrecision(1); }
  $('#slicePosNum').value = +sliderPosition().toPrecision(6);
}
function sliderPosition() {
  const s = $('#slicePos'); const lo = +s.dataset.lo || 0, hi = +s.dataset.hi || 1;
  return lo + (hi - lo) * (+s.value / 1000);
}
function slicePosition() {
  const t = parseFloat($('#slicePosNum').value);
  return Number.isFinite(t) ? t : sliderPosition();
}
async function showSlice() {
  if (!S.case || !S.caseInfo.hasMesh) return toast('This case has no mesh.');
  let n; try { n = sliceNormal(); } catch (e) { return toast(e.message, 6000); }
  const o = n.map((x) => x * slicePosition());
  await guarded(async () => {
    const d = await api('slice', { case: S.case, origin: o.join(','), normal: n.join(','), mode: S.sliceMode });
    groups.slice.clear();
    const pos = decode(d.positions, Float32Array), idx = decode(d.triangles, Uint32Array);
    const g = new THREE.BufferGeometry();
    // in the picture style the cells are one neutral grey with thin dark edges, unless a quantity is chosen
    // (the cell-type colours are the default of the panel, not a choice)
    const colourBy = $('#sliceColour').value === 'faces' && PICTURE && PICTURE.state.on ? 'plain' : $('#sliceColour').value;
    if (colourBy !== 'plain' && d.triScalars && d.triScalars[colourBy]) {
      // one colour per triangle: unindexed geometry
      const sc = decode(d.triScalars[colourBy], Float32Array);
      let [lo, hi] = d.scalarRange[colourBy];
      if (colourBy === 'faces') { lo = 4; hi = 12; }
      if (colourBy in FIXED_RANGES) [lo, hi] = FIXED_RANGES[colourBy];
      const P = new Float32Array(idx.length * 3), C = new Float32Array(idx.length * 3);
      for (let t = 0; t < idx.length / 3; t++) {
        const col = colourBy === 'faces' ? cellTypeColour(sc[t]) : turbo((sc[t] - lo) / Math.max(1e-30, hi - lo));
        for (let k = 0; k < 3; k++) {
          const v = idx[3 * t + k];
          P.set(pos.subarray(3 * v, 3 * v + 3), 9 * t + 3 * k); C.set(col, 9 * t + 3 * k);
        }
      }
      g.setAttribute('position', new THREE.BufferAttribute(P, 3)); g.setAttribute('color', new THREE.BufferAttribute(C, 3));
      if (colourBy === 'faces') showCategoryLegend(); else showLegend(METRIC_TITLES[colourBy] || colourBy, lo, hi);
    } else {
      g.setAttribute('position', new THREE.BufferAttribute(pos, 3)); g.setIndex(new THREE.BufferAttribute(idx, 1));
      $('#legend').hidden = true;
    }
    const mat = new THREE.MeshPhongMaterial({ color: 0xffffff, vertexColors: !!g.getAttribute('color'), flatShading: true, side: THREE.DoubleSide,
      polygonOffset: true, polygonOffsetFactor: 1, polygonOffsetUnits: 1 });
    if (!g.getAttribute('color')) mat.color.set(0x8aa0b4);
    const mesh = new THREE.Mesh(g, mat); mesh.userData = { kind: 'slice' };
    const eg = new THREE.BufferGeometry();
    eg.setAttribute('position', new THREE.BufferAttribute(decode(d.edgePositions, Float32Array), 3));
    eg.setIndex(new THREE.BufferAttribute(decode(d.edges, Uint32Array), 1));
    // coloured cells: dark grid lines read better; plain: the theme's edge colour
    const coloured = !!g.getAttribute('color');
    const edges = new THREE.LineSegments(eg, new THREE.LineBasicMaterial({ color: coloured ? 0x05080b : themeColours().edge, transparent: true, opacity: coloured ? 0.7 : 0.8 }));
    edges.userData.dark = coloured;
    edges.visible = S.edgesOn;
    groups.slice.add(mesh); groups.slice.add(edges);
    S.slice = { mesh, edges };
    clipPlane.normal.set(-n[0], -n[1], -n[2]); clipPlane.constant = slicePosition() + 1e-9;
    updateClipping();
    $('#sliceInfo').textContent = S.sliceMode === 'crinkle' ? `${d.nCells.toLocaleString()} cells on the plane` : `${d.nFaces.toLocaleString()} section polygons`;
  }, 'Slicing…');
}
function hideSlice() { groups.slice.clear(); S.slice = null; $('#legend').hidden = true; updateClipping(); $('#sliceInfo').textContent = ''; }
function showCategoryLegend() {
  $('#legend .bar').style.background = `linear-gradient(90deg, ${CELL_TYPES.map(([, , c], i) => `${c} ${i * 20}%, ${c} ${(i + 1) * 20}%`).join(',')})`;
  $('#legMin').textContent = 'tet'; $('#legMax').textContent = 'poly 9+';
  $('#legTitle').textContent = 'prism · hex · poly 7-8'; $('#legend').hidden = false;
}
function showLegend(title, lo, hi) {
  const stops = []; for (let i = 0; i <= 10; i++) { const c = turbo(i / 10); stops.push(`rgb(${c.map((x) => Math.round(x * 255)).join(',')}) ${i * 10}%`); }
  $('#legend .bar').style.background = `linear-gradient(90deg, ${stops.join(',')})`;
  $('#legMin').textContent = fmt(lo); $('#legMax').textContent = fmt(hi); $('#legTitle').textContent = title; $('#legend').hidden = false;
}

// --------------------------------------------------------------- quality --
// Only a verified PASS enables simulation for a Tessera run.
function statusClass(st) { if (!st) return 'muted'; return st.split(' ')[0] === 'PASS' ? 'ok' : 'fail'; }
// the status of a case in a list: a case that has not been meshed yet is neither running nor wrong
function statusChip(st) {
  const cls = !st || st === 'not run' ? 'muted' : st === 'running' ? 'run' : statusClass(st);
  return `<span class="chip ${cls}">${esc(st === 'not run' ? st : (st || '').split(' ')[0])}</span>`;
}
const STATUS_HELP = [
  ['LAYERS-UNSPLIT', 'the boundary layers were not subdivided: the wall carries one thick layer cell'],
  ['NO-LAYERS', 'the mesh has no boundary layers'],
  ['FAIL', 'regular checkMesh fails'],
  ['TIMEOUT', 'the run was stopped at its time limit'],
  ['STALLED', 'the run was stopped because its log stopped changing'],
  ['STOPPED', 'the run was stopped with the Stop mesher button'],
  ['MEMORY:', 'the run was stopped because the machine ran out of memory: the cell sizes asked for give too many cells'],
  ['CRASH', 'the mesher was killed by a signal'],
  ['ERROR', 'the mesher stopped with an error'],
  ['REVIEW', 'worth a look before you run it'],
  ['PASS', 'the configured mesh checks passed'],
];
function statusHelp(st) {
  if (!st) return '';
  const word = st.split(' ')[0];
  if (word === 'FAIL(skewness)') return 'Maximum skewness reached the acceptance limit. ' + st;
  if (word === 'FAIL(boundary-acceptance)') return 'The mesh failed the requested boundary checks. ' + st;
  if (word === 'FAIL(invalid-cells)') return 'The mesher still predicts invalid cells. Review the repair history.';
  if (word === 'FAIL(wall-missing)') return 'A thin part of the geometry is missing from the mesh. ' + st;
  if (word === 'FAIL(wall-holes)') return 'The mesh has holes through a thin part of the geometry. ' + st;
  if (word === 'FAIL(wall-damage)') return 'Part of the wall is off the input surface. ' + st;
  if (word === 'REVIEW(sealed-gaps)') return 'The mesher closed gaps that flow would go through. ' + st;
  if (word === 'REVIEW(shape)') return 'The mesh does not follow the geometry everywhere: a gap is closed, a thin part has lost its edge or a part is left out. ' + st;
  const notes = STATUS_HELP.filter((x) => word.includes(x[0])).map((x) => x[1]);
  return (notes.length ? notes.join('; ') + '. ' : '') + st;
}
function renderRunButton() {
  const b = $('#runMesh'); const info = S.caseInfo;
  // the next stage: offered in the Mesher for every case with a mesh (one that did not pass its checks: the Run dialog says so)
  const next = $('#nextStep');
  next.hidden = !(info && info.hasMesh && !S.opening && !info.running && S.mode === 'mesher');
  // the mesher the case is meshed with (3D, or the experimental 2D one): taken from the case when it is opened
  const ms = $('#runMesher');
  if (ms && info && S.mesherOf !== S.case) { ms.value = info.mesher || 'cartesianMesh'; S.mesherOf = S.case; }
  renderMeshPath();
  const ex = $('#exportMesh');
  ex.disabled = !info?.hasMesh || !!info.running;
  ex.title = info?.running ? 'Wait for the mesh run to finish' : info?.hasMesh ? 'Export the finished mesh' : 'Mesh the case first';
  $('#meshSliceControls').hidden = !info?.hasMesh;
  if (S.opening) { b.disabled = true; b.textContent = 'Opening…'; b.title = 'Waiting for the selected case'; return; }
  if (!info) { b.disabled = true; b.textContent = 'Run mesher'; b.title = 'Open a case first'; return; }
  if (!S.meshDict) { b.disabled = true; b.textContent = 'Run mesher'; b.title = 'This case was not made with the mesher: it has no system/meshDict'; return; }
  if (info.running) { b.disabled = true; b.textContent = 'Running…'; b.title = 'The mesher is running (see the log under the viewer)'; return; }
  b.disabled = false; b.textContent = info.hasMesh ? 'Re-run mesher' : 'Run mesher';
  b.title = info.hasMesh ? 'Mesh this case again (overwrites its mesh, after you confirm)' : 'Mesh this case';
}
function renderStatus() {
  renderRunButton();
  const c = $('#statusChip'); const st = S.caseInfo && S.caseInfo.status;
  if (S.caseInfo && S.caseInfo.running) { c.className = 'chip run'; c.textContent = 'running…'; return; }
  c.className = 'chip ' + statusClass(st); c.textContent = st ? st.split(' ')[0] : (S.caseInfo ? (S.caseInfo.hasMesh ? 'meshed' : 'not run') : 'no case');
  c.title = statusHelp(st);
}
// Gaps the mesher filled before it made the grid. The list has those with flow first, then the largest.
const SEALED_ROWS = 12;
function sealedGapsHtml(s, count) {
  const list = Array.isArray(s.sealedGapList) ? s.sealedGapList : [];
  const flow = s.sealedPassages > 0;
  const range = (a, b) => mm(a) === mm(b) ? mm(a) : mm(a).replace(' mm', '') + '–' + mm(b);
  const rows = list.map((g, i) => {
    const at = Array.isArray(g.at) && g.at.length === 3 && g.at.every(Number.isFinite) ? g.at.join(',') : '';
    return '<tr' + (i < SEALED_ROWS ? '' : ' hidden') + (at ? ' class="clickable" tabindex="0" title="Show in the 3D view" data-fly="' + esc(at) + '"' : '') + '><td>'
      + (g.from === g.to ? 'within ' + esc(g.from) : esc(g.from) + ' and ' + esc(g.to)) + '</td><td>' + range(g.narrowest, g.widest)
      + '</td><td>' + (g.through > 0 ? mm(g.through) : '–') + '</td><td' + (g.passage ? ' class="warnc"' : '') + '>' + (g.passage ? 'yes' : 'no') + '</td></tr>';
  }).join('');
  return '<details id="sealedGaps"' + (flow ? ' open' : '') + '><summary>Sealed gaps · ' + count(s.sealedGaps)
    + (s.sealedGaps === 1 ? ' place' : ' places') + (flow ? ', ' + count(s.sealedPassages) + ' with flow' : '') + '</summary>'
    + '<p class="small">These gaps were too narrow for the cells there, or narrower than narrowGaps/sealBelow. The mesher filled them in its own copy of the surface; your geometry file is unchanged. Wall area closed off: '
    + fmt(s.sealedGapArea) + ' m².</p>'
    + (list.length ? '<table><tr><th>Between</th><th>Width</th><th>Way through</th><th>Flow</th></tr>' + rows + '</table>'
      + (list.length > SEALED_ROWS ? '<button class="btn ghost small" id="sealedAll">Show all ' + count(list.length) + '</button>' : '')
      + '<p class="small muted">Click a row to see the place. Flow: the gap is short and open at both ends, so flow would go through it. A dash: it does not come out on another side.'
      + (s.sealedGaps > list.length ? ' The list has ' + count(list.length) + ' of the ' + count(s.sealedGaps) + ' places.' : '') + '</p>' : '')
    + '</details>';
}
// Places where a wall of the mesh stands about a cell off the geometry, or wall of the geometry is missing (wallShape), the worst first.
function wallShapeHtml(shape, count) {
  if (!shape.measured) return '<p id="wallShape" class="small">The mesh was not held against the shape of the geometry: ' + esc(shape.why || 'not measured') + '.</p>';
  if (!shape.places) return '<p id="wallShape" class="small">Shape: no wall of the mesh stands more than ' + fmt(shape.limitExtra ?? shape.limit, 3) + ' cells'
    + ' off the geometry, and no wall is missing.</p>';
  const list = Array.isArray(shape.list) ? shape.list : [];
  const rows = list.map((p) => {
    const at = Array.isArray(p.at) && p.at.length === 3 && p.at.every(Number.isFinite) ? p.at.join(',') : '';
    // (where wall is missing the mesh is that far away: seen from far enough to have some of it around the mark)
    const least = 4 * p.metres * Math.max(1, 3 / p.cells);
    return '<tr' + (at ? ' class="clickable" tabindex="0" title="Show in the 3D view" data-fly="' + esc(at) + '"' + (least > 0 && Number.isFinite(least) ? ' data-least="' + least + '"' : '') : '') + '><td>'
      + esc((p.patches || []).join(', ')) + '</td><td>' + (p.kind === 'missing' ? 'wall missing' : 'wall where there is none')
      + '</td><td>' + Number(p.cells).toFixed(1) + '</td><td>' + mm(p.metres) + '</td></tr>';
  }).join('');
  return '<details id="wallShape" open><summary class="warnc">Not the shape of the geometry · ' + count(shape.places) + (shape.places === 1 ? ' place' : ' places') + '</summary>'
    + '<p class="small">A gap is closed there, a thin part has lost its edge, or a part is left out. Most often the cells are too large: use finer cells on these patches and run again. '
    + 'A gap needs 4 to 5 cells across it, a thin part cells no larger than its thickness. '
    + 'Where the flow through that place does not matter, the mesh can be run as it is.</p>'
    + '<table><tr><th>Patches</th><th>What</th><th>Cells off</th><th>Distance</th></tr>' + rows + '</table>'
    + '<p class="small muted">Click a row to see the place.' + (shape.places > list.length ? ' The list has the worst ' + count(list.length) + ' of the ' + count(shape.places) + ' places.' : '') + '</p></details>';
}
function renderQuality() {
  const b = $('#qualityBody'); const info = S.caseInfo; if (!info) return;
  const s = info.summary || {}; const cm = s.checkMesh || {}; const reg = cm.regular || {}; const ext = cm.extended;
  const kept = (s.passes || []).find((p) => p.kept);
  const count = (v) => v == null ? '–' : esc(v.toLocaleString());
  const policy = info.boundaryPolicy || {};
  let h = '<label>Boundary connectivity on the next run <select id="boundaryMode"' +
    (info.running || policy.readOnly ? ' disabled' : '') + '>' +
    [['off', 'Off'], ['whole', 'Whole boundary'], ['patches', 'Whole boundary and each patch']]
      .map(([value, label]) => `<option value="${value}" ${value === policy.mode ? 'selected' : ''}>${label}</option>`).join('') +
    '</select></label>';
  if (policy.error) h += `<p class="bad small">${esc(policy.error)}</p>`;
  h += '<h3>Run</h3>';
  if (!info.hasMesh && !info.running) h += `<p class="muted small">Not meshed yet: <b>Run mesher</b> is in the middle of the top bar.</p>`;
  if (info.change) h += `<p class="muted small">Made from <span class="clickable" data-open="${esc(info.change.from)}">${esc(rel(info.change.from))}</span>: ${esc(JSON.stringify(info.change.edits))}</p>`;
  if (!s.passes && !info.status) { b.innerHTML = h + '<p class="muted small">No run summary yet.</p>'; bindQuality(); return; }
  const stWord = (info.status || s.status || '–').split(' ')[0];
  const seconds = Math.round(s.clockTime_s);
  const duration = s.clockTime_s == null ? '–' : Math.floor(seconds / 60) + ' min ' + (seconds % 60) + ' s';
  h += `<table><tr><th>Status</th><td class="${statusClass(info.status) === 'ok' ? 'good' : statusClass(info.status) === 'fail' ? 'bad' : ''}" title="${esc(statusHelp(info.status))}">${esc(stWord)}</td></tr>
    <tr><th>Cells</th><td>${count(reg.cells ?? kept?.cells)}</td></tr>
    <tr><th>Time</th><td>${duration} ${s.threads ? '(' + s.threads + (s.threads === 1 ? ' thread)' : ' threads)') : ''}</td></tr></table>`;
  const final = info.running || stWord === 'REVIEW(stale)' ? null : s.acceptance;
  const progress = info.running || stWord === 'REVIEW(stale)' ? null : s.repairProgress;
  if (progress?.rounds?.length) {
    const seconds = (n) => n == null ? '—' : n.toFixed(2) + ' s';
    h += '<details id="repairHistory"><summary>Repair history · ' + count(progress.repairRounds) + ' retries</summary>'
      + '<p class="small">Rebuild time ' + seconds(progress.repairTime_s) + ' · octree reused ' + count(progress.octreeReuses)
      + ' times. Time without a lower damage count was ' + seconds(progress.stalledTime_s) + '.</p>'
      + '<table><tr><th>Round</th><th>Time</th><th>Wall faces</th><th>Predicted invalid</th></tr>'
      + progress.rounds.map((r) => '<tr><td>' + r.round + ' ' + esc(r.kind) + (r.repeated ? ' ↻' : '')
        + '</td><td>' + seconds(r.seconds) + '</td><td>' + (r.wallFaces == null ? '—' : count(r.wallFaces))
        + '</td><td>' + count(r.predictedInvalid) + '</td></tr>').join('')
      + '</table><p class="muted small">↻ A site repeated. A dash means no measurement. Window rounds cover part of the mesh.</p></details>';
  }
  if (!info.running && stWord !== 'REVIEW(stale)' && s.gapFill && Object.keys(s.gapFill).length) {
    const gaps = Object.entries(s.gapFill);
    let caution = false;
    const rows = gaps.map(([name, g]) => {
      if (!g || g.error != null || !g.histogram || !Number.isFinite(g.target)) {
        caution = true;
        return '<tr><th>' + esc(name) + '</th><td colspan="4">Measurement unavailable</td></tr>';
      }
      const below = Object.entries(g.histogram).reduce((sum, [n, faces]) =>
        +n < g.target ? sum + faces : sum, 0);
      if (!g.reached || g.reached !== g.faces || below) caution = true;
      const range = g.reached && g.cells
        ? count(g.cells.min) + (g.cells.max > g.cells.min ? '–' + count(g.cells.max) : '') : '—';
      const miss = Array.isArray(g.firstMiss) && g.firstMiss.length === 3 && g.firstMiss.every(Number.isFinite)
        ? '<br><button class="btn ghost small" data-fly="' + esc(g.firstMiss.join(',')) + '">View first miss</button>' : '';
      return '<tr><th>' + esc(name) + miss + '</th><td>' + count(g.target) + '</td><td>'
        + count(g.reached) + ' / ' + count(g.faces) + '</td><td>' + range + '</td><td>'
        + (g.reached ? count(below) : '—') + '</td></tr>';
    }).join('');
    h += '<details id="gapQuality"' + (caution ? ' open' : '') + '><summary>Gap resolution · '
      + (caution ? 'Review coverage' : 'Measured') + '</summary>'
      + '<table><tr><th>Gap</th><th>Target</th><th>Reached</th><th>Cells</th><th>Below target</th></tr>'
      + rows + '</table><p class="small muted">Reached counts walks from the first patch to the second. Cell counts include layers and cover only successful walks. Check missing paths and the source clearance separately.</p></details>';
  }
  if (!info.running && stWord !== 'REVIEW(stale)' && s.sealedGaps > 0) h += sealedGapsHtml(s, count);
  if (s.wallShape && !info.running && stWord !== 'REVIEW(stale)') h += wallShapeHtml(s.wallShape, count);
  if (!info.running && stWord !== 'REVIEW(stale)' && s.snappedMeasuredFaces === 0) {
    h += '<details id="snappedFidelity" class="warn" open><summary>Snapped surface · comparison needed</summary>'
      + '<p>The final snapped surface needs a new comparison with the source. Earlier patch measurements do not describe the written mesh.</p></details>';
  } else if (!info.running && stWord !== 'REVIEW(stale)' && s.snappedMeasuredFaces != null) {
    const pct = s.snappedSourceArea > 0 ? (100*s.snappedMeshArea/s.snappedSourceArea).toFixed(2) + '%' : '—';
    const flags = s.snappedPatchReviews || s.snappedWallDamagedFaces || s.snappedWallUnmeasured || s.snappedMissingPlaces;
    h += '<details id="snappedFidelity"' + (flags ? ' open' : '') + '><summary>Snapped surface · '
      + count(s.snappedMeasuredFaces) + ' faces</summary>'
      + '<table><tr><th>Largest relative area change</th><td>' + esc(s.snappedPatchWorst || '—') + '</td></tr>'
      + '<tr><th>Area relative to source</th><td>' + pct + '</td></tr>'
      + '<tr><th>Inward extent loss</th><td>' + mm(s.snappedExtentLoss || 0) + '</td></tr>'
      + '<tr><th>Largest surface distance</th><td>' + mm(s.snappedMaxDistance || 0) + '</td></tr>'
      + '<tr><th>Patch areas needing review</th><td>' + count(s.snappedPatchReviews) + '</td></tr>'
      + '<tr><th>Displaced wall faces</th><td>' + count(s.snappedWallDamagedFaces) + '</td></tr>'
      + (s.snappedWallDamagedFaces ? '<tr><th>Largest wall offset</th><td>'
        + esc(s.snappedWallWorstPatch || '—') + ' · ' + Number(s.snappedWallWorstCells).toFixed(2)
        + ' cells' + (s.snappedWallWorstDistance != null ? ' · ' + mm(s.snappedWallWorstDistance) : '') + '</td></tr>' : '')
      + '<tr><th>Unmeasured wall points</th><td>' + count(s.snappedWallUnmeasured) + '</td></tr>'
      + (s.snappedMissingPlaces != null ? '<tr><th>Places with wall left out</th><td>' + count(s.snappedMissingPlaces) + '</td></tr>' : '')
      + '</table>'
      + '<p class="small muted">Area uses the magnitude of each face area vector. The boundary audit sums triangle areas, which can differ on warped faces. Extent compares the patch bounding boxes. Inspect tips and gaps separately.</p></details>';
  }
  if (s.wallOffsetWarnings && (final || progress)) {
    h += '<h3 class="warn">Wall offsets to review</h3>' + (final?.wallOffsets || progress?.allowances || []).map((a) =>
      '<p>' + esc(a.patch) + ' · ' + (1000 * a.metres).toPrecision(3) + ' mm · ' + a.cells.toFixed(3)
      + ' cells <button class="btn ghost small" data-fly="' + esc(a.at.join(',')) + '">View at '
      + esc(a.at.join(', ')) + '</button></p>').join('');
  }
  if (final && final.faceTets != null) {
    h += '<h3>Written mesh</h3><p>Face-tet failures ' + count(final.faceTets) + ' · affected cells ' + count(final.affectedCells) + '</p>';
    const groups = s.failureGroups;
    if (groups && groups.failed === final.faceTets && final.faceTets) {
      h += '<details id="failureGroups"><summary>Failed faces by shared cell · '
        + count(groups.groups) + ' groups</summary><p>' + count(groups.singletons)
        + ' single-face groups · largest group ' + count(groups.largest) + ' faces</p>'
        + '<table><tr><th>Group contains</th><th>Failed faces</th></tr>'
        + '<tr><th>Internal faces only</th><td>' + count(groups.internalOnly) + '</td></tr>'
        + '<tr><th>Boundary faces only</th><td>' + count(groups.boundaryOnly) + '</td></tr>'
        + '<tr><th>Both kinds</th><td>' + count(groups.mixed) + '</td></tr></table>'
        + '<p class="small muted">Failures sharing a cell belong to one group. An internal face can still be next to a wall.</p></details>';
    }
    const before = kept?.quality?.faceTets;
    if (before != null && before !== final.faceTets) {
      const reason = s.validityGate === 'repaired' ? ' A final validity repair changed the mesh.'
        : s.validityGate === 'repairedSkewness' ? ' A final skewness repair changed the mesh.' : '';
      h += '<p id="writtenFaceChange" class="warn">The retained pass reported ' + count(before)
        + (before === 1 ? ' failed face.' : ' failed faces.') + reason
        + ' The written mesh has ' + count(final.faceTets) + '.</p>';
    }
    const edges = final.boundaryEdges;
    if (edges) {
      h += '<p id="boundaryEdges">Boundary edges with defects ' + count(edges.defects) + ' of ' + count(edges.total) + '</p>';
      if (edges.defects) {
        h += '<p class="bad">Open ' + count(edges.open) + ' · more than two faces ' + count(edges.shared)
          + ' · inconsistent orientation ' + count(edges.misoriented)
          + '. See boundaryEdgeFailures.csv for edge locations. '
          + '<button class="btn ghost small" data-fly="' + esc(edges.first.join(',')) + '">View first edge</button></p>';
      }
    }
    const points = final.boundaryPoints;
    if (points) {
      h += '<p id="boundaryPoints">Pinched boundary points ' + count(points.defects) + ' of '
        + count(points.total - points.atBadEdges) + ' checked</p>';
      if (points.atBadEdges)
        h += '<p class="small">The edge check covers ' + count(points.atBadEdges) + ' more points on defective edges.</p>';
      if (points.defects)
        h += '<p class="bad">Separate boundary loops meet at a single point. See boundaryPointFailures.csv for the locations. '
          + '<button class="btn ghost small" id="firstPinch" data-fly="' + esc(points.first.join(',')) + '">View first point</button></p>';
    }
    const flat = final.squashedFaces;
    if (flat) {
      h += '<p id="squashedFaces">Faces squashed to a line ' + count(flat.faces) + ' of ' + count(flat.total) + '</p>';
      if (flat.faces)
        h += '<p class="warn">' + count(flat.boundary) + ' on the boundary. Such a face has no area, and its direction is rounding error. '
          + 'See squashedFaces.csv for the locations. '
          + '<button class="btn ghost small" id="firstSquashed" data-fly="' + esc(flat.first.join(',')) + '">View first face</button></p>';
    }
    if (final.faceTets) {
      h += '<p>Reversed or flat centre triangles ' + count(final.centreFailures) + ' · no usable triangulation ' + count(final.baseFailures) + '. A face can have both.</p>';
      h += '<table><tr><th>Patch</th><th>Faces</th><th>Area (m²)</th><th>First centre (m)</th></tr>';
      for (const [name, row] of Object.entries(final.patches || {}))
        h += '<tr><td>' + esc(name) + '</td><td>' + count(row.faces) + '</td><td>' + fmt(row.area, 4) + '</td><td>' + row.first.map(x => fmt(x, 5)).join(', ') + '</td></tr>';
      h += '</table>';
    }
  }
  const rebuilt = kept?.quality?.reconstruction;
  if (final && s.isolatedRefinementRadius > 0)
    h += '<p id="isolatedRefinement">The first retry refined around one failed face within '
      + count(s.isolatedRefinementRadius) + ' local cell widths. The written mesh determines the result.</p>';
  if (final && rebuilt?.separatedEdges)
    h += '<p id="seamRepairs">Separated ' + count(rebuilt.separatedEdges)
      + ' boundary edges shared by disconnected fluid regions. The edge count above is from the written mesh.</p>';
  if (final && rebuilt?.junctionSites)
    h += '<p id="junctionTaper" class="warn">Layers end locally near a patch junction. '
      + (rebuilt.junctionSites === 1 ? 'One site needed a taper.' : count(rebuilt.junctionSites) + ' sites needed a taper.')
      + ' Check the layer coverage below.</p>';
  if (final && s.validityGateInteriorFits)
    h += '<p id="gateRefit">After validity repair, the mesher made '
      + count(s.validityGateInteriorFits) + (s.validityGateInteriorFits === 1 ? ' interior adjustment' : ' interior adjustments')
      + ' with all boundary points fixed.</p>';
  if (final && rebuilt?.refillTrials) {
    const { refills, refillCells, refillFaces, refillTrials } = rebuilt;
    h += '<p id="cavityRefill">Local remeshing · Tried ' + count(refillTrials)
      + (refillTrials === 1 ? ' partition. ' : ' partitions. ');
    if (refills)
      h += 'Rebuilt ' + count(refills) + (refills === 1 ? ' cavity' : ' cavities')
        + ' with ' + count(refillCells) + ' replacement cells and resolved '
        + count(refillFaces) + (refillFaces === 1 ? ' face failure' : ' face failures') + ' locally.';
    else
      h += 'No partition met all the repair checks.';
    h += ' The final check uses the written mesh.</p>';
  }
  if (final && rebuilt?.multiTrials) {
    const { multiTrials, multiRefills, multiParents, multiCells, multiFaces } = rebuilt;
    h += '<p id="expandedCavities">Of the trials above, ' + count(multiTrials)
      + ' involved at least three neighbouring cells. ';
    if (multiRefills)
      h += 'Replaced ' + count(multiParents) + ' original cells with ' + count(multiCells)
        + ' cells and resolved ' + count(multiFaces) + (multiFaces === 1 ? ' face failure.' : ' face failures.');
    else
      h += 'No larger cavity passed all the checks.';
    h += '</p>';
  }
  if (final && rebuilt?.clearanceSites) {
    const { clearanceSites, clearanceTargets, wallTargetsMissed, coupledFits, coupledPoints, wallSplits } = rebuilt;
    h += '<p id="constrainedRepair">Layer and surface repair · Checked ' + count(clearanceSites)
      + (clearanceSites === 1 ? ' remaining face. ' : ' remaining faces. ')
      + 'Found centre targets for ' + count(clearanceTargets) + '. '
      + 'Accepted ' + count(coupledFits) + (coupledFits === 1 ? ' interior fit' : ' interior fits')
      + ' (' + count(coupledPoints) + (coupledPoints === 1 ? ' point move' : ' point moves') + '). '
      + 'Subdivided ' + count(wallSplits) + (wallSplits === 1 ? ' wall face.' : ' wall faces.');
    if (wallTargetsMissed)
      h += ' The wall-only search found no target for ' + count(wallTargetsMissed)
        + (wallTargetsMissed === 1 ? ' face.' : ' faces.');
    h += ' The solver decision uses the written mesh.</p>';
  }
  if (final && rebuilt?.deepWallOffsets) {
    const n = rebuilt.deepWallOffsets;
    h += '<p id="deepWallOffsets" class="warn">Wall position · On ' + count(n)
      + (n === 1 ? ' unresolved face' : ' unresolved faces')
      + ', the nearest source surface projects inward by more than the local cell volume divided by face area.'
      + ' Inspect the surface and the first few layers. This estimate does not count crossed layers.</p>';
  }
  if (final && s.conformedSurfaceEdges)
    h += '<p id="surfaceEdges">Surface reconstruction · Split ' + count(s.conformedSurfaceEdges)
      + (s.conformedSurfaceEdges === 1 ? ' input edge' : ' input edges')
      + ' at existing vertices before meshing. No input points moved.</p>';
  if (final && s.seamPointsBetweenPatches)
    h += '<p id="patchSeams">Seams between patches · ' + count(s.seamPointsBetweenPatches)
      + (s.seamPointsBetweenPatches === 1 ? ' point of one patch lies' : ' points of one patch lie')
      + ' on an edge of its neighbour. The edges were joined there before meshing. No input points moved.</p>';
  if (final && rebuilt?.surfaceSites) {
    const { surfaceSites, surfaceTrials, surfaceRepairs } = rebuilt;
    h += '<p id="curvedWalls">Curved walls · Checked ' + count(surfaceSites)
      + (surfaceSites === 1 ? ' footprint. ' : ' footprints. ')
      + 'Accepted ' + count(surfaceRepairs) + ' of ' + count(surfaceTrials)
      + ' projected layouts tested with the surrounding cells.</p>';
  }
  if (final && rebuilt?.rowTrials) {
    const { rowTrials, regrownRows, rowPoints } = rebuilt;
    h += '<p id="firstRows">First layer · Accepted ' + count(regrownRows)
      + ' of ' + count(rowTrials) + ' trials. Interior point moves · ' + count(rowPoints)
      + '. The wall vertices stayed fixed.</p>';
  }
  if (final && rebuilt?.foldedCandidates) {
    h += '<p id="foldedCaps">Folded end caps · Repaired ' + count(rebuilt.foldedCaps)
      + ' of ' + count(rebuilt.foldedCandidates) + ' candidates at coincident vertices.</p>';
  }
  if (final && rebuilt?.regionalTrials) {
    const { regionalTrials, regionalRepairs, regionalBands, regionalFaces, unequalBands } = rebuilt;
    h += '<p id="regionalRepair">Neighbouring layer columns · Accepted ' + count(regionalRepairs)
      + ' of ' + count(regionalTrials) + ' trials. Rebuilt layer cells · ' + count(regionalBands)
      + (unequalBands ? '. Pairs with different layer counts · ' + count(unequalBands) : '')
      + '. Failed faces cleared locally · ' + count(regionalFaces) + '.</p>';
  }
  const hasEdgeTrials = rebuilt?.sharedTrials > 0 || rebuilt?.chainTrials > 0 || rebuilt?.frontTrials > 0;
  const hasVolumeRepair = rebuilt?.volumeSites || hasEdgeTrials;
  if (final && hasVolumeRepair) {
    h += '<p id="volumeRepair">Layer volume · Accepted ' + count(rebuilt.volumeRepairs)
      + ' of ' + count(rebuilt.volumeTrials) + ' trials'
      + (hasEdgeTrials ? ' including shared edges. Single-column sites · ' + count(rebuilt.volumeSites)
        : ' across ' + count(rebuilt.volumeSites) + ' wall sites')
      + '. Rebuilt cells · ' + count(rebuilt.volumeCells)
      + (rebuilt.sharedStrips && rebuilt.sharedTrials == null ? '. Shared strips · ' + count(rebuilt.sharedStrips) : '')
      + '. Locally cleared faces · ' + count(rebuilt.volumeFaces) + '.</p>';
  }
  if (final && (rebuilt?.sharedCandidates || rebuilt?.sharedTrials)) {
    const { sharedCandidates, sharedTrials, sharedStrips, sharedRepairedFaces, sharedFanTrials,
      sharedFanRepairs, sharedRejectSurface, sharedRejectCells, sharedWorkers,
      sharedStaggeredCandidates, sharedStaggered } = rebuilt;
    h += '<p id="sharedEdgeRepair">Shared-edge repair · ' + count(sharedCandidates)
      + (sharedCandidates === 1 ? ' eligible pair. ' : ' eligible pairs. ');
    if (sharedTrials) {
      h += 'Accepted ' + count(sharedStrips) + ' of ' + count(sharedTrials)
        + (sharedTrials === 1 ? ' trial.' : ' trials.')
        + ' Locally cleared faces · ' + count(sharedRepairedFaces) + '.'
        + ' <span id="sharedEdgeDetails">Trials with split caps · ' + count(sharedFanTrials)
        + ' (' + count(sharedFanRepairs) + ' accepted). Rejected on surface or layout · '
        + count(sharedRejectSurface) + '. Other rejections · ' + count(sharedRejectCells)
        + '. Peak threads · ' + count(sharedWorkers) + '.';
      if (sharedStaggeredCandidates > 0)
        h += ' Pairs with staggered rows · ' + count(sharedStaggered)
          + ' of ' + count(sharedStaggeredCandidates) + ' accepted.';
      h += '</span>';
    } else {
      h += 'No trials ran.';
    }
    h += '</p>';
  }
  if (final && rebuilt?.chainCandidates > 0) {
    const { chainCandidates, chainTrials, chainRepairs, chainRepairedFaces, chainStaggered,
      chainRejectSurface, chainRejectCells, chainWorkers } = rebuilt;
    h += '<p id="connectedEdgeRepair">Connected-edge repair · ' + count(chainCandidates)
      + (chainCandidates === 1 ? ' candidate chain. ' : ' candidate chains. ');
    if (chainTrials)
      h += 'Accepted ' + count(chainRepairs) + ' of ' + count(chainTrials)
        + (chainTrials === 1 ? ' trial.' : ' trials.')
        + ' Locally cleared faces · ' + count(chainRepairedFaces) + '. ';
    else
      h += 'No trials ran. ';
    h += '<span id="connectedEdgeDetails">Each chain spans three wall columns and two shared edges.';
    if (chainTrials)
      h += ' Accepted chains with staggered rows · ' + count(chainStaggered)
        + '. Rejected on surface or layout · ' + count(chainRejectSurface)
        + '. Other rejections · ' + count(chainRejectCells) + '. Peak threads · ' + count(chainWorkers) + '.';
    h += '</span></p>';
  }
  if (final && rebuilt?.frontCandidates > 0) {
    const { frontCandidates, frontMaxColumns, frontSurfaceFits, frontTrials, frontRepairs,
      frontColumns, frontRepairedFaces, frontDoubleTrials, frontDoubleRepairs,
      frontRejectSurface, frontRejectCells, frontWorkers } = rebuilt;
    h += '<p id="variableFrontRepair">Variable-length repair · ' + count(frontCandidates)
      + (frontCandidates === 1 ? ' group. ' : ' groups. ')
      + 'Longest group · ' + count(frontMaxColumns) + ' columns. '
      + 'Groups with a surface fit · ' + count(frontSurfaceFits) + '. '
      + 'Accepted ' + count(frontRepairs) + ' of ' + count(frontTrials)
      + (frontTrials === 1 ? ' trial. ' : ' trials. ')
      + 'Rebuilt columns · ' + count(frontColumns)
      + '. Locally cleared faces · ' + count(frontRepairedFaces) + '. '
      + '<span id="variableFrontDetails">Trials with two points on one edge · '
      + count(frontDoubleTrials) + ' (' + count(frontDoubleRepairs) + ' accepted). '
      + 'Rejected on surface or layout · ' + count(frontRejectSurface)
      + '. Other rejections · ' + count(frontRejectCells)
      + '. Peak threads · ' + count(frontWorkers) + '.</span></p>';
  }
  if (final && (rebuilt?.sourceSites || rebuilt?.volumeRejectedSurface != null && hasVolumeRepair)) {
    const groups = [];
    if (rebuilt.sourceSites) {
      groups.push('<p id="sourceRecuts">Source surface · Checked ' + count(rebuilt.sourceSites)
        + ' sites. No shallow cut · ' + count(rebuilt.sourceNoCut)
        + '. Layouts · ' + count(rebuilt.sourceLayouts) + '. Rejected on shape · ' + count(rebuilt.sourceShape)
        + ', distance · ' + count(rebuilt.sourceDistance) + ', clearance · ' + count(rebuilt.sourceClearance)
        + '. Fits tried · ' + count(rebuilt.sourceFits) + '. Accepted edge cuts · ' + count(rebuilt.sourceCreases)
        + ', facet centres · ' + count(rebuilt.sourceHubs) + '.</p>');
    }
    if (hasVolumeRepair) {
      const gates = {Surface: 'surface or layout', ShellError: 'cell closure', VolumeError: 'volume balance',
        Invalid: 'invalid faces', FaceTet: 'face decomposition', Weight: 'interpolation weight',
        Angle: 'non-orthogonality', Skew: 'skewness', Depth: 'layer spacing'};
      const failed = Object.entries(gates).map(([key, name]) => [name, rebuilt['volumeRejected' + key]])
        .filter(([, n]) => n > 0).sort((a,b) => b[1] - a[1]);
      if (failed.length) groups.push('<p id="volumeReasons">First failed check per volume trial · '
        + failed.map(([name,n]) => name + ' ' + count(n)).join(' · ') + '.</p>');
      if (rebuilt.volumeCrossings) groups.push('<p>The estimated offset exceeded the first row height at '
        + count(rebuilt.volumeCrossings) + ' volume repair sites.</p>');
    }
    if (groups.length) h += '<details id="repairBreakdown"><summary>Surface and volume trial details</summary>'
      + groups.join('') + '</details>';
  }
  if (final && rebuilt?.coreSites) {
    h += '<p id="coreRepair">Interior cavities · Accepted ' + count(rebuilt.coreRepairs)
      + ' of ' + count(rebuilt.coreTrials) + ' trials on ' + count(rebuilt.coreSites)
      + ' regions. Replacement cells · ' + count(rebuilt.coreCells)
      + '. Locally cleared faces · ' + count(rebuilt.coreFaces) + '.</p>';
  }
  if (final && rebuilt?.hybridTrials) {
    const { hybridTrials, hybridRepairs, hybridPyramids, hybridTets, hybridFaces } = rebuilt;
    h += '<p id="hybridRepair">Hybrid transitions · Accepted ' + count(hybridRepairs)
      + ' of ' + count(hybridTrials) + ' trials. Pyramids · ' + count(hybridPyramids)
      + '. Tetrahedra · ' + count(hybridTets) + '. Failed faces cleared locally · ' + count(hybridFaces)
      + '. The written mesh determines the verdict.</p>';
  }
  if (final && rebuilt?.jointTrials) {
    const { jointTrials, jointRepairs, jointWalls, jointInterfaces, jointPoints, jointMovedRepairs, jointMovedWalls } = rebuilt;
    h += '<p id="jointRepair">Joint wall and volume repair · Accepted ' + count(jointRepairs)
      + ' of ' + count(jointTrials) + ' trials. ';
    if (jointRepairs) {
      h += 'Subdivided ' + count(jointWalls) + (jointWalls === 1 ? ' wall face' : ' wall faces')
        + ' and ' + count(jointInterfaces) + (jointInterfaces === 1 ? ' internal face. ' : ' internal faces. ')
        + count(jointMovedRepairs) + (jointMovedRepairs === 1 ? ' repair also moved' : ' repairs also moved')
        + ' interior points (' + count(jointPoints) + (jointPoints === 1 ? ' point move).' : ' point moves).');
      if (jointWalls) h += ' Wall splits with interior movement · ' + count(jointMovedWalls) + '.';
    } else {
      h += 'No trial met all the local checks. The original geometry was kept for these trials.';
    }
    h += '</p>';
  }
  if (final && rebuilt?.adaptiveColumns)
    h += '<p id="adaptiveColumns">Kept the first layer and combined outer rows in '
      + count(rebuilt.adaptiveColumns) + (rebuilt.adaptiveColumns === 1 ? ' restored column.' : ' restored columns.') + '</p>';
  if (final && (rebuilt?.irregularStarts || rebuilt?.straightPoints || rebuilt?.planePoints || rebuilt?.weldedEdges || rebuilt?.flatTriangles)) {
    h += '<section id="irregularRepairs"><h3>Irregular regions</h3><p>'
      + count(rebuilt.irregularStarts) + ' failing faces entered the final repair. '
      + 'The verdict above uses the written mesh.</p>'
      + '<p>Rebuilt ' + count(rebuilt.irregularPanels) + ' panels in '
      + count(rebuilt.irregularRegions) + ' groups, including '
      + count(rebuilt.irregularWalls) + ' wall panels. Cell joins · '
      + count(rebuilt.irregularJoins) + '</p>';
    if (rebuilt.balancedPanels)
      h += '<p>Adjusted ' + count(rebuilt.balancedPanels)
        + ' internal panels to limit sideways movement of neighbouring cell centres.</p>';
    if (rebuilt.irregularFits)
      h += '<p>Adjusted vertices around ' + count(rebuilt.irregularFits)
        + ' failed faces. Wall points moved · ' + count(rebuilt.adjustedWallPoints) + '</p>';
    if (rebuilt.cavityGroups || rebuilt.panelFlips || rebuilt.slideFits)
      h += '<p>Wider repairs · ' + count(rebuilt.cavityGroups) + ' connected groups, '
        + count(rebuilt.panelFlips) + ' changed diagonals and '
        + count(rebuilt.slideFits) + ' additional vertex adjustments.</p>';
    if (rebuilt.straightPoints)
      h += '<p id="straightEdges">Removed '
        + (rebuilt.straightPoints === 1 ? 'one redundant point' : count(rebuilt.straightPoints) + ' redundant points')
        + ' on straight edges. All faces meeting each edge were updated together.</p>';
    if (rebuilt.planePoints)
      h += '<p id="symmetryRepair">Straightened folded rows by moving '
        + (rebuilt.planePoints === 1 ? 'one interior point' : count(rebuilt.planePoints) + ' interior points')
        + ' along the symmetry plane.</p>';
    if (rebuilt.weldedEdges || rebuilt.flatTriangles)
      h += '<p id="seamCleanup">Removed ' + count(rebuilt.weldedEdges)
        + ' zero-length edges and ' + count(rebuilt.flatTriangles)
        + ' flat triangular faces. The surrounding faces share the remaining vertices.</p>';
    if (rebuilt.thickenedFaces)
      h += '<p class="warn">Local layer resolution decreased on '
        + count(rebuilt.thickenedFaces) + ' boundary faces. The largest first-cell distance reached '
        + fmt(rebuilt.maxSpacingRatio, 2) + ' times its earlier value. Check layer coverage before solving.</p>';
    h += '<p class="muted small">Local repair took ' + fmt(rebuilt.irregularSeconds, 3)
      + ' s.</p></section>';
  }
  if (final && rebuilt?.collapsedColumns) {
    h += '<section id="restoredLayers"><h3>Collapsed layers</h3><p>Restored '
      + count(rebuilt.restoredColumns) + ' of ' + count(rebuilt.collapsedColumns)
      + ' columns with complete side panels.</p>';
    if (rebuilt.restoredColumns)
      h += '<p>Recovered ' + count(rebuilt.restoredLayers) + ' layer cells along existing edges. '
        + 'The outer faces stayed fixed. Failing faces repaired · ' + count(rebuilt.restoredFaces) + '</p>';
    h += '<p class="muted small">Search and local checks took ' + fmt(rebuilt.restoreSeconds, 3)
      + ' s. The final checks include all restored layers.</p></section>';
  }
  if (final && (rebuilt?.tested || rebuilt?.stackStarts)) {
    const afterLocal = rebuilt.stackStarts || kept.quality.faceTets;
    h += '<h3>Local reconstruction</h3><p>' + count(rebuilt.dividedFaces) + ' faces divided · '
      + count(rebuilt.cellJoins) + ' cell joins · ' + count(rebuilt.collapsedEdges) + ' edges collapsed</p>';
    if (rebuilt.connectedGroups)
      h += '<p>Groups of three or four cells joined in one step · ' + count(rebuilt.connectedGroups) + '</p>';
    h += '<p class="muted small">Checked ' + count(rebuilt.tested) + ' sites in ' + fmt(rebuilt.seconds, 3)
      + ' s on the retained pass. Failing faces in memory went from ' + count(rebuilt.before) + ' to '
      + count(afterLocal) + '.</p>';
    if (rebuilt.stackStarts) {
      h += '<h3>Layer stack repair</h3>';
      if (rebuilt.stackTrials) {
        h += '<p>Rebuilt ' + count(rebuilt.stacks) + ' of ' + count(rebuilt.stackTrials) + ' candidate stacks.';
        if (rebuilt.stacks) h += ' ' + count(rebuilt.stackCells) + ' layer cells became ' + count(rebuilt.sectors)
          + ' cells. Stacks with subdivided sides or caps · ' + count(rebuilt.panelStacks) + '.';
        else h += ' No replacement met the local checks.';
        h += '</p>';
      } else h += '<p>No matching layer stack found at the remaining sites.</p>';
      if (s.stackRejections) {
        const names = { shell: 'Closed cell', volume: 'Volume', validity: 'Pyramids or geometry',
          decomposition: 'Face decomposition', weight: 'Interpolation weight', angle: 'Non-orthogonality',
          skew: 'Skewness', thickness: 'Layer spacing', surface: 'Wall fit' };
        const counts = Object.entries(s.stackRejections).filter(([k, n]) => Object.hasOwn(names, k) && n > 0)
          .sort((a, b) => b[1] - a[1]);
        if (counts.length) {
          h += '<details id="stackRejections"><summary>Why some stacks were kept unchanged</summary>'
            + '<p class="small muted">First failed check on the full stack when no alternative passed. Each stack counts once.</p>'
            + '<table><tr><th>Check</th><th>Stacks</th></tr>'
            + counts.map(([k, n]) => '<tr><td>' + names[k] + '</td><td>' + count(n) + '</td></tr>').join('')
            + '</table></details>';
        }
      }
      h += '<p class="muted small">Stack search and checks took ' + fmt(rebuilt.stackSeconds, 3)
        + ' s. Failing faces in memory went from ' + count(rebuilt.stackStarts) + ' to '
        + count(rebuilt.neighbourStarts || kept.quality.faceTets) + '.</p>';
    }
    if (rebuilt.neighbourStarts) {
      h += '<section id="columnRepair"><h3>Neighbouring columns</h3>'
        + '<p>Rebuilt ' + count(rebuilt.columnRepairs) + ' groups together across '
        + count(rebuilt.columnCells) + ' cells. Total cell joins including single pairs · ' + count(rebuilt.pairedJoins) + '</p>'
        + '<p>Interior adjustments · ' + count(rebuilt.optimizedFaces)
        + ' &nbsp; Faces divided · ' + count(rebuilt.retiledFaces) + '</p>'
        + '<p class="muted small">Search and local checks took ' + fmt(rebuilt.neighbourSeconds, 3)
        + ' s. Failing faces in memory went from ' + count(rebuilt.neighbourStarts)
        + ' to ' + count(kept.quality.faceTets) + ' after the final repairs.</p></section>';
    }
    h += '<p class="muted small">The written mesh determines the verdict.</p>';
  }
  // the outcome in a sentence, and what to do next
  {
    const cls = statusClass(info.status);
    const nl = Object.values(s.layerReport || {}).filter((v) => !v.notMade);
    const lay = nl.length ? ' Boundary layers: on ' + fmt(Math.min(...nl.map((v) => v.areaWithLayersPct)), 3) + ' % or more of each ' + (nl.length < Object.keys(s.layerReport).length ? 'other ' : '') + 'layered patch.' : '';
    let say = '';
    if (info.running) say = 'The mesher is running; the result appears here when it ends.';
    else if (stWord === 'PASS') say = 'Regular checkMesh passed.' + (s.acceptance?.faceTets ? ' ' + count(s.acceptance.faceTets) + (s.acceptance.faceTets === 1 ? ' face fails' : ' faces fail') + ' the OpenFOAM tetrahedron check. The flow solvers do not use it; particle tracking and sampled values near these faces do. Select tesseraFaceTets below to see them.' : '') + (ext?.failedChecks ? ' Extended checkMesh reported ' + ext.failedChecks + ' failed checks. See the details below.' : '') + lay;
    else if (stWord === 'REVIEW(face-tets)') say = 'Regular checkMesh passed. The written mesh has ' + count(s.acceptance?.faceTets) + ' faces that fail the OpenFOAM tetrahedron checks. Select tesseraFaceTets below to see them. This verdict is from an earlier version: rerun the mesher, which now passes such a mesh with a note.';
    else if (stWord === 'REVIEW(boundary-points)') say = 'Separate boundary loops meet at a point. Inspect the affected wall and local cell size before simulation.';
    else if (stWord === 'REVIEW(boundary-edges)') say = 'Boundary faces do not meet in opposite pairs along every edge. Inspect the patch seams and any intended baffles before simulation.';
    else if (stWord === 'REVIEW(stale)') say = 'These checks belong to an older mesh or predate the final check. Rerun the mesher to verify the current geometry.';
    else if (stWord === 'REVIEW(snapped-patches)') say = 'A snapped patch has less than half or more than twice the source area. Inspect Snapped surface and adjust Patch sizes.';
    else if (stWord === 'REVIEW(snapped-wall)') say = s.snappedMissingPlaces && !s.snappedWallDamagedFaces && !s.snappedWallUnmeasured
      ? 'The mesh leaves out part of the wall in ' + count(s.snappedMissingPlaces) + (s.snappedMissingPlaces === 1 ? ' place' : ' places') + ': a gap or a thin part that the cells there are too large for. Use finer cells there and run again, or use cut cells.'
      : 'Snapped wall points are displaced or could not be measured. Inspect Snapped surface before remeshing.';
    else if (stWord === 'REVIEW(sealed-gaps)') say = 'The mesher closed ' + count(s.sealedPassages) + (s.sealedPassages === 1 ? ' gap' : ' gaps') + ' that flow would go through, because the cells there are too large for '
      + (s.sealedPassages === 1 ? 'it' : 'them') + ': use finer cells on those walls, or set Seal narrow gaps (narrowGaps/seal) to true under Setup, Refinement, if '
      + (s.sealedPassages === 1 ? 'it' : 'they') + ' may stay closed, and run again.';
    else if (stWord === 'REVIEW(shape)') say = 'The mesh does not follow the geometry in ' + count(s.wallShape?.places) + (s.wallShape?.places === 1 ? ' place' : ' places')
      + ': a gap is closed, a thin part has lost its edge or a part is left out. The list below shows where. Use finer cells on those patches and run again, or run the mesh as it is where the flow there does not matter.';
    else if (stWord === 'REVIEW(wall-distance)') say = count(s.wallUnmeasuredPoints) + ' wall points could not be measured against the source. Check the surface patches and their resolution.';
    else if (stWord === 'REVIEW(layers)') say = 'The mesh has missing or incomplete layers. Review the layer report before retrying.';
    else if (stWord.startsWith('REVIEW')) say = 'The final checks are incomplete or inconsistent. Check the logs and rerun before simulation.';
    else if (stWord === 'FAIL(skewness)') say = 'Maximum skewness reached the limit of ' + (s.acceptance?.skewLimit ?? s.maxAcceptableSkewness ?? 4) + '. Refine at the worst faces.';
    else if (stWord === 'FAIL(boundary-acceptance)') say = 'Regular checkMesh passed. The requested boundary checks failed.';
    else if (stWord === 'FAIL(invalid-cells)') say = 'The mesher predicts ' + count(s.wallPredictedInvalid) + ' invalid faces or cells. Review the repair history before retrying.';
    else if (stWord === 'FAIL(wall-missing)') {
      say = fmt(100*(s.wallMissingShare ?? 1), 3) + ' % of ' + (s.wallMissingPatch || 'a wall') + ' is not in the mesh: it is thinner than the cells there. Do not run a flow on it. Use cells of half its thickness or less there, and run again.';
    }
    else if (stWord === 'FAIL(wall-holes)') {
      say = 'The mesh has holes through a part that is thinner than its cells (' + count(s.wallHoles) + ' points of the surface lie in them): the flow would pass through it. Do not run a flow on it. Use cells of half its thickness or less there, and run again.';
    }
    else if (stWord === 'FAIL(wall-damage)') {
      const cellsOff = fmt(s.wallDamageCells ?? 0, 3), dist = fmt(s.wallDamageDistance ?? 0, 3);
      say = count(s.wallDamagedFaces) + ' wall faces' + (s.wallDamagePatch ? ' (the worst on ' + s.wallDamagePatch + ')' : '')
        + ' stand up to ' + cellsOff + ' grid cells (' + dist + ' m) off the geometry. Do not run a flow on it. ' + (s.wallDamageAtHole ? 'The geometry has a hole there: close it' : 'Refine the cells there, or ask for thinner or fewer layers on that patch,') + ' and run again.';
    }
    else if (/^FAIL/.test(stWord)) say = 'The mesh was made but failed ' + (reg.failedChecks || 'some') + ' of checkMesh\'s checks. The Problems tab finds the cells; or change the Setup and run again.';
    else if (/^(CRASH|ERROR|STOPPED|TIMEOUT|STALL|MEMORY)/.test(stWord)) say = 'The run did not finish (' + stWord.replace(/:$/, '') + '): there is no usable mesh from it. The log (Log, above the view) has the mesher\'s last words.';
    else if (cls === 'ok') say = 'The mesh passed.';
    else if (info.hasMesh && reg.ok === undefined) say = 'There is a mesh, but it has not been checked (it was not made by Run mesher here). Re-run the mesher to get its checks.';
    if (say && s.wallStepFaces > 0 && !info.running && /^(PASS|REVIEW\((sealed-gaps|face-tets|layers)\))/.test(stWord)) {
      say += ' ' + count(s.wallStepFaces) + (s.wallStepFaces === 1 ? ' wall face stands' : ' wall faces stand') + ' a little off the geometry, up to ' + fmt(s.wallStepDistance ?? 0, 3) + ' m'
        + (s.wallStepPatch ? ' on ' + s.wallStepPatch : '') + ', where the layers had to give way (less than half a grid cell).';
    }
    if (say && s.layersOffsetFromPass > 0 && s.keptPass >= s.layersOffsetFromPass && !info.running && /^(PASS|REVIEW)/.test(stWord)) {
      say += ' The layer method asked for left cells that are not valid, so the layers were cut with the mesh, as Offset layers does: with the same number of layers on every wall that has them.';
    } else if (say && s.layersPlannedFromPass > 0 && !info.running && /^(PASS|REVIEW)/.test(stWord)) {
      say += ' Legacy enhanced left cells that are not valid, so the layers were planned to the room there is, as Constraint planner does.';
    }
    if (say) h += `<p id="verdict" class="small ${stWord === 'PASS' ? (ext?.failedChecks || s.acceptance?.faceTets ? 'warnc' : 'good') : cls === 'fail' ? 'bad' : ''}">${esc(say)}</p>`;
    if (!info.running && stWord !== 'REVIEW(stale)') h += layersShort(s);
  }
  if (!info.running && info.repairComparison) {
    const { source, result, radius } = info.repairComparison;
    const row = (area, key) => `<tr><th>${area}</th><td>${count(source[key])}</td>
      <td class="${result[key] > source[key] ? 'bad' : ''}">${count(result[key])}</td></tr>`;
    h += `<section id="repairComparison"><h3>Local refinement results</h3>
      <p class="small">Failed face centres within the selected radius (${fmt(radius, 5)} m), within twice that radius and across both current meshes.</p>
      <table><tr><th>Region</th><th>Source</th><th>This case</th></tr>
      ${row('Inside sphere', 'inside')}${row('Twice the radius', 'nearby')}${row('Whole mesh', 'total')}</table>`;
    if (result.total > source.total || result.nearby > source.nearby || result.inside > source.inside) {
      h += '<p class="bad">Failures increased in at least one region. Check the source case and inspect both walls before using this change.</p>';
    }
    h += '</section>';
  }
  if (!info.running && info.repairSites?.length) {
    const options = info.repairSites.map((r) => `<option value="${r.face}">${esc(r.patch)} · face ${r.face} · ${r.faces} failures</option>`).join('');
    h += `<h3>Local refinement</h3>
      <label for="repairSite">Connected groups touching a boundary (${info.repairSites.length})</label>
      <select id="repairSite" style="max-width:100%">${options}</select>
      <label class="small" for="repairPoint">Find group near a point (x y z in m)</label>
      <div class="row"><input id="repairPoint" class="wide" type="text" placeholder="(x y z)" autocomplete="off">
      <button class="btn" id="findRepairSite">Find nearest</button></div>
      <div id="repairDistance" class="small" role="status"></div>
      <p class="small" id="repairDetails"></p>
      <label class="small" id="repairFinerRow" hidden><input type="checkbox" id="repairFiner"> <span></span></label>
      <div class="row"><button class="btn" id="showRepairSite">Locate</button>
      <button class="btn" id="reviewRepair">Review local refinement</button></div>
      <p class="small muted">Estimated from face area. A smaller cell can introduce failures elsewhere. Test in a new case and compare the whole mesh and wall coverage.</p>`;
  }
  const repair = s.boundaryLayerRefinement?.localRepair;
  if (repair) {
    h += `<p id="localLayerRecovery" class="small">The written mesh kept the local layer repair. The splitter selected ${count(repair.selectedWallFaces)} of ${count(repair.requestedWallFaces)} wall faces planned for multiple layers. In Wall inspection, choose Measured stack height to check the depth on each patch.</p>`;
  }
  // what the mesher itself warned about (a part missing from the mesh, layers that do not close, ...): a mesh
  // with such a warning passes checkMesh like any other
  if (s.boundaryAcceptance) {
    const check = s.boundaryAcceptance;
    h += '<h3>Boundary acceptance</h3>' + (check.passed
      ? '<p class="good small">Passed the requested boundary checks.</p>'
      : (check.failures || []).map((reason) => '<p class="bad small">' + esc(reason) + '</p>').join(''));
  }
  if (s.warnings && s.warnings.length) {
    h += `<div id="runWarnings"><h3 class="warnc">The mesher warns (${s.warnings.length})</h3>` + s.warnings.map((w) =>
      `<p class="small"><b class="warnc">${esc(w.stage)}:</b> ${esc(w.text)}</p>`).join('') + '</div>';
  }
  if (stWord.includes('LAYERS')) h += `<p class="bad small">${stWord.includes('UNSPLIT') ? 'The boundary layers were not subdivided: the wall carries one thick layer cell. Check the log for the layer refinement step.' : 'The mesh has no boundary layers.'}</p>`;
  h += `<h3>checkMesh</h3><table>
    <tr><th>Regular</th><td class="${reg.ok ? 'good' : 'bad'}">${reg.ok === undefined ? '–' : reg.ok ? 'Mesh OK' : 'FAILED ' + reg.failedChecks}</td></tr>
    <tr><th>Max skewness</th><td class="${reg.maxSkew > 3.8 ? 'bad' : reg.maxSkew > 3.5 ? 'warnc' : ''}">${fmt(reg.maxSkew, 4)} <span class="muted">(target 3.5, limit 3.8)</span></td></tr>
    <tr><th>Max non-ortho</th><td>${fmt(reg.maxNonOrtho, 3)}° · ${count(reg.severeNonOrtho)} above 70°</td></tr>`;
  if (ext) h += `<tr><th>Extended</th><td class="${ext.ok ? 'good' : 'warnc'}">${ext.ok ? 'OK' : ext.failedChecks + ' failed (reported only: these do not decide pass or fail)'}</td></tr>
    <tr><th class="muted">face tets</th><td>${count(ext.faceTets)}</td></tr><tr><th class="muted">small determinant</th><td>${count(ext.smallDeterminant)}</td></tr>
    <tr><th class="muted">concave cells</th><td>${count(ext.concave)}</td></tr><tr><th class="muted">low weight / vol ratio</th><td>${count(ext.lowWeight)} / ${count(ext.lowVolRatio)}</td></tr>`;
  h += `</table>`;
  if (s.sheetRecoveryComparison && !info.running) {
    const source = s.sheetRecoveryStandardPass;
    const standard = source == null ? 'the standard pass' : 'standard pass ' + count(source);
    const outcome = {
      'retained': 'Kept the recovery candidate after comparing it with ' + standard + '.',
      'rejected': 'Kept ' + standard + '. The recovery candidate did not meet all improvement and wall checks.',
      'candidate incomplete': 'The candidate did not finish. The mesher had saved ' + standard + '.',
      'no eligible failure': 'No eligible sheet failure required a comparison.',
      'wall damage': 'Skipped because the standard mesh still has damaged walls.',
      'wall check unavailable': 'Kept the standard mesh. Cut-cell comparison requires wall measurements. Check the wall check setting and source geometry.',
      'unmeasured wall points': 'Skipped because some wall points could not be measured.',
      'missing wall': 'Skipped because the mesh lost part of a required wall.',
      'active repair window': 'Skipped while repairing local windows of the mesh.',
      'unavailable wall profile': 'Skipped because the layer coverage or wall spacing could not be compared reliably.',
      'eligible': 'The standard mesh qualified for a comparison. No candidate result has been reported.',
      'ineligible workflow': 'Skipped for this workflow. Comparison needs a complete quality run without closed-wall recovery.',
      'size limit': 'Skipped because the standard mesh reached 200,000 cells.',
      'pass limit': 'Skipped because no quality pass remained.',
    };
    const message = Object.prototype.hasOwnProperty.call(outcome, s.sheetRecoveryComparison) ? outcome[s.sheetRecoveryComparison] : esc(s.sheetRecoveryComparison);
    h += '<p id="sheetRecoveryResult" class="small"><b>Sheet recovery</b> · ' + message + '</p>';
  }
  if (s.passes && s.passes.some((p) => p.quality)) {
    h += `<details class="group"><summary>The mesher's repair rounds</summary><div class="body"><p class="muted small">Each round is the mesh after one pass of the quality repair; the ticked one was kept.</p><table><tr><th>Pass</th><th class="num">Errors</th><th class="num">Face tets</th><th class="num">&gt; target</th><th class="num">Max skew</th><th></th></tr>`;
    for (const p of s.passes) if (p.quality) {
      const q = p.quality;
      h += `<tr class="${p.kept ? 'kept' : ''}"><td>${p.pass}${p.kept ? ' ✓' : ''}</td><td class="num">${q.validityErrors}</td><td class="num">${q.faceTets}</td><td class="num">${q.aboveTarget}</td><td class="num">${fmt(q.maxSkew, 4)}</td>
        <td>${q.aboveTarget ? `<button class="btn ghost small" data-fly="${q.worstAt.join(',')}">view</button>` : ''}</td></tr>`;
    }
    h += `</table></div></details>`;
  }
  if (s && s.layerReport && Object.keys(s.layerReport).length) {
    h += `<h3>Boundary layers made (measured)</h3>
      <p class="muted small">Estimated wall area with at least one layer and with the full requested count. The median includes only columns with detected layers. A divided or joined cell can interrupt the estimate.</p>
      <table id="layerCoverage"><tr><th>Patch</th><th class="num">Any layers</th><th class="num">Full count</th><th class="num">Median / asked</th></tr>`;
    let heights = '';
    for (const [n, v] of Object.entries(s.layerReport)) {
      const r = v.requested || {};
      const full = v.areaWithAllLayersPct;
      const measured = v.sampled == null || v.faces == null ? '' : v.sampled === v.faces
        ? `All ${count(v.sampled)} faces measured`
        : `${count(v.sampled)} of ${count(v.faces)} faces sampled`;
      const excluded = v.nonPositiveVolumeColumns ? `<div class="bad small">Excluded ${count(v.nonPositiveVolumeColumns)} of ${count(v.sampled)} columns due to non-positive layer volume.</div>` : '';
      h += `<tr><td>${esc(n)}<div class="muted small">${measured}</div>${excluded}</td>
        <td class="num ${v.areaWithLayersPct < 90 ? 'warnc' : ''}">${fmt(v.areaWithLayersPct, 3)} %</td>
        <td class="num ${full != null && full < 90 ? 'warnc' : ''}">${full == null ? '–' : fmt(full, 3) + ' %'}</td>
        <td class="num ${v.layersMedian < r.nLayers ? 'warnc' : ''}">${count(v.layersMedian)} / ${count(r.nLayers)}</td></tr>`;
      const asked = r.targetLayerThickness > 0
        ? `${count(r.nLayers)} layers, normal target ${fmt(r.targetLayerThickness, 4)} m`
        : `${count(r.nLayers)} × ${fmt(r.thicknessRatio, 3)}`;
      heights += `<p><b>${esc(n)}</b> · asked for ${asked}${r.maxFirstLayerThickness ? ', first ≤ ' + fmt(r.maxFirstLayerThickness, 3) + ' m' : ''}<br>
        First ${fmt(v.firstLayer, 3)} m · ratio ${v.ratio ? fmt(v.ratio, 3) : '–'} · stack ${fmt(v.stack, 3)} m<br>
        Cell above <span class="${v.jumpToNextCell > 5 ? 'warnc' : ''}">${v.jumpToNextCell ? fmt(v.jumpToNextCell, 2) + '×' : '–'}</span></p>`;
    }
    h += `</table><details class="group"><summary>Layer heights and growth</summary>
      <div class="body small"><p class="muted">Heights are medians estimated from cell volumes and face areas.</p>${heights}</div></details>`;
  }
  if (kept && kept.layerCoverage && Object.keys(kept.layerCoverage).length) {
    h += `<details class="group"><summary>Layer coverage counted by points</summary><div class="body"><p class="muted small">The mesher's own count, by wall points. The measured table above (by wall area) is the one to go by.</p><table><tr><th>Patch</th><th class="num">With layers</th><th class="num">%</th></tr>`;
    for (const [n, c] of Object.entries(kept.layerCoverage)) if (c.total) h += `<tr><td>${esc(n)}</td><td class="num">${c.withLayers.toLocaleString()} / ${c.total.toLocaleString()}</td><td class="num ${c.pct < 90 ? 'warnc' : ''}">${c.pct.toFixed(1)}</td></tr>`;
    h += `</table></div></details>`;
  }
  if (info.hasMesh) {
    h += `<h3>Layer coverage by wall area</h3><p class="muted small">Follows the stack of layer cells above every wall face. Counting points (above) reads high.</p>
      <div class="row buttons"><button class="btn" id="measureLayers">Measure</button></div><div id="layerArea" class="small"></div>`;
  }
  if (kept && kept.steps && kept.steps.length) {
    h += `<details class="group"><summary>Step times (kept pass)</summary><div class="body"><table>`;
    for (const st of kept.steps) h += `<tr><td>${esc(st.name)}</td><td class="num">${st.s.toFixed(1)} s</td></tr>`;
    h += `</table></div></details>`;
  }
  if (info.hasMesh) {
    h += `<h3>Show the poorest cells</h3><p class="muted small">Cells beyond a threshold are drawn in the view.</p>
      <div class="row"><label>Metric</label><select id="badMetric"><option value="skewness">skewness &gt;</option><option value="faceTets">face-tet failures &gt;</option><option value="nonOrtho">non-ortho (°) &gt;</option></select></div>
      <div class="row"><label>Threshold</label><input id="badThreshold" type="number" step="0.1" value="3.5" style="width:80px"></div>
      <div class="row buttons"><button class="btn" id="showBad">Show in 3D</button><button class="btn ghost" id="hideBad">Hide</button></div>
      <div id="badList" class="list small"></div>`;
  }
  if (info.problems.length) {
    h += `<h3>Problem faces (checkMesh)</h3><div class="list">` + info.problems.map((p) => `<label class="item"><input type="checkbox" data-problem="${esc(p)}"> <span class="name">${esc(p)}</span></label>`).join('') + `</div>`;
  }
  b.innerHTML = h; bindQuality();
}
function bindQuality() {
  const b = $('#qualityBody');
  const pick = $('#repairSite', b);
  if (pick) {
    const selected = () => S.caseInfo.repairSites.find((r) => r.face === Number(pick.value));
    const finer = $('#repairFiner', b);
    const size = (r) => finer.checked && r.finerCellSize ? r.finerCellSize : r.cellSize;
    const field = $('#repairPoint', b);
    const note = $('#repairDistance', b);
    function describe() {
      const r = selected();
      $('#repairDetails', b).textContent = `Sphere at (${r.centre.map(x => fmt(x, 7)).join(', ')}) m, radius ${fmt(r.radius, 4)} m. Target cell size ${fmt(size(r), 4)} m. Layer settings stay unchanged.`;
    }
    pick.onchange = () => {
      const r = selected();
      if (S.markers[0]?.repair != null && S.markers[0].repair !== r.face) setMarker([]);
      note.textContent = '';
      finer.checked = false;
      $('#repairFinerRow', b).hidden = !r.finerCellSize;
      if (r.finerCellSize) $('#repairFinerRow span', b).textContent =
        `Try one level finer (${fmt(r.finerCellSize, 4)} m). This can require more memory.`;
      describe();
    };
    pick.onchange();
    finer.onchange = describe;
    field.oninput = () => { note.textContent = ''; };
    function nearest() {
      const raw = field.value.trim().replace(/^\((.*)\)$/, '$1').trim();
      const tokens = raw.split(/\s*,\s*|\s+/);
      const xyz = tokens.map(Number);
      if (tokens.length !== 3 || tokens.some(t => !/^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i.test(t))
          || !xyz.every(Number.isFinite)) {
        note.textContent = 'Enter three coordinates in metres, separated by spaces or commas.';
        return;
      }
      let best, distance = Infinity;
      for (const site of S.caseInfo.repairSites) {
        const d = Math.hypot(...site.centre.map((x, i) => x - xyz[i]));
        if (d < distance) { best = site; distance = d; }
      }
      if (!best) { note.textContent = 'Coordinates are out of range.'; return; }
      pick.value = String(best.face);
      pick.onchange();
      note.textContent = `Nearest listed wall face is ${fmt(distance, 5)} m away. `
        + (distance > best.radius ? 'The point is outside the proposed sphere.' : 'The point is inside the proposed sphere.');
    }
    $('#findRepairSite', b).onclick = nearest;
    field.onkeydown = (e) => { if (e.key === 'Enter') { e.preventDefault(); nearest(); } };
    $('#showRepairSite', b).onclick = () => showRepairSphere(selected());
    $('#reviewRepair', b).onclick = async () => {
      const r = selected();
      if (!r || S.caseInfo.running) return;
      if (Object.keys(S.edits).length) { toast('Review or discard your other changes in Setup first.'); return; }
      if (shapeNames('objectRefinements').includes(r.name)) { toast('That refinement already exists.'); return; }
      const sphere = { type: 'sphere', centre: r.centre, radius: r.radius, cellSize: size(r) };
      for (const [key, value] of Object.entries(sphere)) setShape('objectRefinements', r.name, key, value);
      renderSettings();
      await reviewEdits();
    };
  }
  const mode = $('#boundaryMode', b);
  if (mode) mode.onchange = async () => {
    const selectedCase = S.case;
    const info = S.caseInfo;
    mode.disabled = true;
    try {
      const saved = await post('boundary-mode', {case: selectedCase, previous: info.boundaryPolicy.mode, mode: mode.value});
      if (S.case === selectedCase) S.caseInfo.boundaryPolicy = saved;
    } catch (error) {
      mode.value = info.boundaryPolicy.mode;
      toast(error.message);
    } finally {
      if (S.case === selectedCase) mode.disabled = !!S.caseInfo.running;
    }
  };
  $$('[data-fly]', b).forEach((el) => el.onclick = () => { const p = el.dataset.fly.split(',').map(Number); setMarker([{ at: p }]); flyTo(p, 0.012, Number(el.dataset.least) || 0); });
  $$('#sealedGaps tr[data-fly], #wallShape tr[data-fly]', b).forEach((el) => el.onkeydown = (ev) => { if (ev.key === 'Enter') el.click(); });
  const all = $('#sealedAll', b);
  if (all) all.onclick = () => { $$('#sealedGaps tr[hidden]', b).forEach((tr) => { tr.hidden = false; }); all.remove(); };
  $$('[data-open]', b).forEach((el) => el.onclick = () => openCase(el.dataset.open));
  $$('[data-problem]', b).forEach((el) => el.onchange = () => toggleProblem(el.dataset.problem, el.checked));
  const ml = $('#measureLayers', b); if (ml) ml.onclick = measureLayers;
  const m = $('#badMetric', b);
  if (m) {
    m.onchange = () => { $('#badThreshold').value = { skewness: 3.5, faceTets: 0, nonOrtho: 70 }[m.value]; };
    $('#showBad', b).onclick = showBadCells; $('#hideBad', b).onclick = () => { groups.problems.remove(...groups.problems.children.filter((o) => o.userData.bad)); $('#badList').innerHTML = ''; };
  }
}
async function measureLayers() {
  const out = $('#layerArea'); if (!out || !S.case) return;
  out.textContent = 'Measuring…';
  try {
    const r = await api('layers', { case: S.case });
    if (!Object.keys(r.patches).length) { out.textContent = 'No patches of type wall in this mesh.'; return; }
    const pct = (x) => (100 * x).toFixed(1);
    let h = `<table><tr><th>Patch</th><th class="num">1 or more %</th><th class="num">All layers %</th><th class="num">Mean</th><th class="num">First cell</th><th class="num">Stack</th></tr>`;
    for (const [n, c] of Object.entries(r.patches)) {
      h += `<tr><td>${esc(n)}</td><td class="num ${c.areaWith1 < 0.9 ? 'warnc' : ''}">${pct(c.areaWith1)}</td><td class="num" title="of ${c.layers} layers">${pct(c.areaWithAll)}</td><td class="num">${c.meanLayers.toFixed(1)}</td><td class="num">${c.firstLayerMedian.toExponential(2)}</td><td class="num">${c.stackMedian.toExponential(2)}</td></tr>`;
    }
    out.innerHTML = h + `</table><p class="muted small">Percent of wall area; first cell height and stack thickness are medians.</p>`;
  } catch (e) { out.textContent = 'Not measured: ' + e.message; }
}
async function showBadCells() {
  const metric = $('#badMetric').value, threshold = +$('#badThreshold').value;
  await guarded(async () => {
    const d = await api('badcells', { case: S.case, metric, threshold });
    groups.problems.remove(...groups.problems.children.filter((o) => o.userData.bad));
    if (!d.nCells) { $('#badList').innerHTML = `<p class="good">No cells with ${esc(metric)} above ${threshold}.</p>`; return; }
    const s = buildSurface(d, new THREE.Color(0xff5a5f));
    s.mesh.material.depthTest = false; s.mesh.material.opacity = 0.9; s.mesh.renderOrder = 5;
    s.edges.material.color.set(0xffe0e0); s.edges.material.depthTest = false; s.edges.renderOrder = 6;
    s.mesh.userData.bad = true; s.edges.userData.bad = true;
    groups.problems.add(s.mesh); groups.problems.add(s.edges);
    $('#badList').innerHTML = `<p>${d.nCells.toLocaleString()} cells (drawn on top, in red). Worst:</p>` +
      d.worst.slice(0, 10).map((w, i) => `<div class="item clickable" data-at="${w.at.join(',')}"><span class="name">${i + 1}. ${fmt(w.value, 4)}</span><span class="meta">${w.at.map((x) => x.toFixed(4)).join(', ')}</span></div>`).join('');
    $$('#badList [data-at]').forEach((el) => el.onclick = () => { const p = el.dataset.at.split(',').map(Number); setMarker([{ at: p }]); flyTo(p); });
  }, 'Finding cells (first time per mesh: computing quality fields)…');
}
async function toggleProblem(name, on) {
  const old = S.problems.get(name);
  if (old) { groups.problems.remove(old.mesh); groups.problems.remove(old.edges); S.problems.delete(name); }
  if (!on) return;
  await guarded(async () => {
    const d = await api('problem', { case: S.case, name });
    const s = buildSurface(d, new THREE.Color(0xff5a5f));
    s.mesh.material.depthTest = false; s.mesh.material.opacity = 0.85; s.mesh.renderOrder = 5;
    s.edges.material.color.set(0xffd0d0); s.edges.material.depthTest = false; s.edges.renderOrder = 6;
    groups.problems.add(s.mesh); groups.problems.add(s.edges); S.problems.set(name, s);
    toast(`${name}: ${d.nFaces.toLocaleString()} faces`);
  }, 'Loading ' + name + '…');
}
async function runMesher() {
  if (!S.case || S.opening) return;
  const requestedCase = S.case;
  const threads = $('#runThreads').valueAsNumber;
  if (!Number.isInteger(threads) || threads < 1 || threads > S.info.cores) {
    toast('Choose between 1 and ' + S.info.cores + ' mesher threads.');
    return;
  }
  const pending = Object.keys(S.edits).length;
  if (pending) {
    const savedCut = cutPath(getAt(S.meshDict, LAYER_METHOD), getAt(S.meshDict, CUT_ENABLED));
    const pathNote = selectedMesher() === 'cartesianMesh' && savedCut !== usesCutCells()
      ? '<p>Running without changes uses <b>' + (savedCut ? 'Cut cell' : 'Snapped') + '</b>.</p>' : '';
    const choice = await new Promise((resolve) => modal(
      `<h3>Unsaved setting changes</h3><p>${pending} change${pending > 1 ? 's are' : ' is'} not saved yet. The mesher reads the saved meshDict, so ${pending > 1 ? 'they' : 'it'} would not be used.</p>${pathNote}`,
      [['Save to this case, then run', () => resolve('save')], ['Run without them', () => resolve('run')], ['Cancel', () => resolve(null)]]));
    if (!choice) return;
    if (choice === 'save') {
      try {
        const p = await post('tool/propose_change', { case: S.case, edits: S.edits, reason: 'GUI edit before run' });
        await saveProposal(p.proposal);
      } catch (e) { toast('Not saved: ' + e.message, 6000); return; }
    }
  }
  // a mesh that cannot fit in memory is caught before it starts: the cells the wall sizes ask for
  try {
    const sz = await api('patchsizes', { case: S.case, pending: '{}' });
    const rows = Object.entries(sz).filter((r) => r[1].wallCells).sort((a, b) => b[1].wallCells - a[1].wallCells);
    const total = rows.reduce((a, r) => a + r[1].wallCells, 0);
    const millions = (v) => (v >= 1e6 ? fmt(v / 1e6, 3) + ' million' : Math.round(v).toLocaleString());
    if (total > 2e7) {
      const lines = rows.slice(0, 4).map((r) => r[0] + ': about ' + millions(r[1].wallCells) + ' wall cells of size ' + fmt(r[1].size, 3) + ' (set by ' + r[1].governedBy + ')').join('\n');
      if (!(await ask('These sizes ask for about ' + millions(total) + ' cells on the surface alone; the whole mesh is several times that and will probably not fit in this machine\'s memory.\n\n' + lines
        + '\n\nboundaryCellSize applies to every boundary, a far field included. To refine only the body, remove it and give the body\'s patches a cell size under Setup, Refinement.\n\nRun anyway?', 'Run anyway'))) return;
    }
  } catch (e) { /* no estimate: run as asked */ }
  // settings that will not give what they seem to ask for: said before the run, not after
  try {
    const plan = await api('layerplan', { case: requestedCase, pending: '{}', mesher: selectedMesher(), preflight: 1 });
    const warn = planWarnings(plan);
    if (S.case !== requestedCase) return;
    if (warn.length || (selectedMesher() === 'cartesianMesh' && plan.preflight?.status !== 'clear')) {
      const go = await new Promise((resolve) => modal(
        `<h3>Before you run</h3>${geometryHtml(plan)}<ul>${warn.map((w) => `<li>${esc(w)}</li>`).join('')}</ul>
         <p class="muted small">Setup, Boundary layers shows what each patch will get.</p>`,
        [['Cancel', () => resolve(false)], ['Run anyway', () => resolve(true)]]));
      if (!go) return;
    }
  } catch (e) { /* no plan: run as asked */ }
  if (S.opening || S.case !== requestedCase) { toast('The selected case changed. Run again when it has loaded.'); return; }
  const overwrite = S.caseInfo.hasMesh;
  if (overwrite && !(await ask('This case already has a mesh. Re-running overwrites it in this folder. A solver setup stays as it is; results saved with the old mesh cannot be continued on the new one. '
    + 'To keep them, cancel, change a setting and choose “Create new case” in Review changes: the copy takes the setup along. Continue?'))) return;
  await guarded(async () => {
    const sel = $('#runBuild'); const build = sel && !sel.hidden && sel.value ? sel.value : undefined;
    const mesher = $('#runMesher') ? $('#runMesher').value : undefined;
    if (S.opening || S.case !== requestedCase) return;
    await post('tool/run_mesh', { case: requestedCase, threads, extended: $('#extendedCheck').checked, overwrite, build, mesher });
    wallViews.close(); toast('Mesher started'); S.caseInfo.running = true; S.shownWhileChecking = false; renderStatus(); startPolling(); openLog('mesher');
    $('#stopMesh').hidden = false;
  });
}
// ------------------------------------------------------------- log dock --
// The mesher log at the bottom of the viewer: new lines every 1.5 s while a
// run is going. "key steps" keeps the lines that say what the mesher is doing. The Simulation and Results pages
// show the solver output in the same dock. Every place remembers whether its dock is open; the height is one for all.
const LOG = { offset: -1, file: 'log.cartesianMesh', timer: null, lines: [], case: null, kind: 'mesher', files: { mesher: 'log.cartesianMesh', solver: 'log.foamRun' },
  place: 'mesher', open: { mesher: false, 'solve.monitor': true } };
try { Object.assign(LOG.open, JSON.parse(localStorage.getItem('tessera.logOpen') || '{}'), { mesher: false }); } catch (e) { /* no storage */ }
try { const h = parseInt(localStorage.getItem('tessera.logHeight'), 10); if (h >= 80) $('#viewport').style.setProperty('--logh', 'min(' + h + 'px, 80%)'); } catch (e) { /* no storage */ }
const LOG_MAX = 6000;
function logClass(l) {
  if (/FOAM FATAL|\bERROR\b|Failed \d+ mesh|CRASH|TIMEOUT|STALL/i.test(l)) return 'err';
  if (/warning|rejected|got worse/i.test(l)) return 'warn';
  if (LOG.kind === 'solver') return /^Time = /.test(l) ? 'step' : '';
  if (/Mesh OK|PASS\b|kept pass/i.test(l)) return 'ok';
  if (/^(Quality (pass|loop)|Creating|Generating|Starting|Finished (refining|generating|creating)|gapFill|Narrow gaps|Sealed gaps|Touching parts|Root box)/.test(l)) return 'step';
  return '';
}
function logLineHtml(l) { const c = l.startsWith('… ') ? 'skip' : logClass(l); return c ? `<span class="${c}">${esc(l)}</span>` : esc(l); }
function renderLog(all) {
  const body = $('#logBody'); const f = $('#logFilter').value.trim().toLowerCase();
  const pick = (ls) => (f ? ls.filter((l) => l.toLowerCase().includes(f)) : ls);
  if (all) body.innerHTML = pick(LOG.lines).map(logLineHtml).join('\n') + '\n';
  return pick;
}
function appendLog(lines) {
  if (!lines.length) return;
  LOG.lines.push(...lines);
  const over = LOG.lines.length - LOG_MAX;
  if (over > 0) { LOG.lines.splice(0, over); renderLog(true); }
  else { const pick = renderLog(false); const add = pick(lines); if (add.length) $('#logBody').insertAdjacentHTML('beforeend', add.map(logLineHtml).join('\n') + '\n'); }
  if ($('#logFollow').checked) { const b = $('#logBody'); b.scrollTop = b.scrollHeight; }
}
function resetLog() { LOG.offset = -1; LOG.lines = []; LOG.case = S.case; $('#logBody').innerHTML = ''; }
function showDock(open) {
  $('#logdock').hidden = !open; $('#viewport').classList.toggle('logopen', open);
  for (const b of $$('.logtoggle, #toggleLog')) b.classList.toggle('on', open);
  if (open) { resetLog(); pollLog(); } else clearTimeout(LOG.timer);
}
function rememberLog(open, place) { LOG.open[place] = open; try { localStorage.setItem('tessera.logOpen', JSON.stringify(LOG.open)); } catch (e) { /* no storage */ } }
// place: opened for another page than the one shown (a mesher run found while the solver page is open) it waits there
function openLog(place = LOG.place) { rememberLog(true, place); if (place === LOG.place) showDock(true); }
function closeLog() { rememberLog(false, LOG.place); showDock(false); }
function toggleLog() { if ($('#logdock').hidden) openLog(); else closeLog(); }
// the page shown: 'mesher', 'prep', 'solve.boundaries', 'solve.monitor', 'results'
function logPlace(place) {
  if (LOG.place === place) return;
  LOG.place = place; LOG.kind = place === 'mesher' || place === 'prep' ? 'mesher' : 'solver';
  LOG.file = LOG.files[LOG.kind]; $('#logFile').innerHTML = '';
  $('#logTitle').textContent = $('#toggleLog').textContent = LOG.kind === 'solver' ? 'Solver output' : 'Log';
  $('#logKeyLabel').hidden = LOG.kind === 'solver';
  showDock(!!LOG.open[place]);
}
async function pollLog() {
  clearTimeout(LOG.timer);
  if ($('#logdock').hidden || !S.case) return;
  if (LOG.case !== S.case) resetLog();
  const asked = S.case, file = LOG.file;
  let next = 6000;
  try {
    const d = await api('log', { case: S.case, name: LOG.file, offset: LOG.offset, key: $('#logKey').checked ? 1 : 0, kind: LOG.kind });
    if (asked !== S.case || file !== LOG.file) return;
    const sel = $('#logFile'); const want = d.available.length ? d.available : [LOG.file];
    if (sel.options.length !== want.length || [...sel.options].some((o, i) => o.value !== want[i])) sel.innerHTML = want.map((n) => `<option value="${esc(n)}" ${n === LOG.file ? 'selected' : ''}>${esc(n)}</option>`).join('');
    if (d.offset < LOG.offset) { LOG.lines = []; $('#logBody').innerHTML = ''; }     // a new run rewrote the log
    LOG.offset = d.offset;
    const lines = d.skipped ? [`… ${Math.round(d.skipped / 1024).toLocaleString()} kB not shown (too far behind) …`, ...d.lines] : d.lines;
    if (!d.size && !LOG.lines.length) $('#logBody').innerHTML = `<span class="skip">${esc(LOG.file)} does not exist yet.</span>\n`;
    appendLog(lines);
    const st = $('#logState');
    st.className = 'small ' + (d.running ? 'run' : 'done');
    st.textContent = d.running ? '● running' : (d.status ? d.status.split(' ').slice(0, 2).join(' ') : 'not running');
    next = d.running ? 1500 : 6000;
  } catch (e) { $('#logState').textContent = 'log unavailable: ' + e.message; }
  LOG.timer = setTimeout(pollLog, next);
}
$('#runMesh').onclick = () => runMesher();
$('#runMesher').onchange = () => { if (S.case) { renderSettings(); scheduleLayerPlan(0); } };
$('#toggleLog').onclick = toggleLog;
$('#logClose').onclick = closeLog;
$('#logKey').onchange = () => { resetLog(); pollLog(); };
$('#logFile').onchange = (e) => { LOG.file = LOG.files[LOG.kind] = e.target.value; resetLog(); pollLog(); };
$('#logFilter').oninput = () => { renderLog(true); const b = $('#logBody'); if ($('#logFollow').checked) b.scrollTop = b.scrollHeight; };
$('#logFollow').onchange = (e) => { if (e.target.checked) { const b = $('#logBody'); b.scrollTop = b.scrollHeight; } };
// scrolling up pauses "follow"; scrolling back to the end resumes it
$('#logBody').addEventListener('wheel', () => { setTimeout(() => { const b = $('#logBody'); $('#logFollow').checked = b.scrollTop + b.clientHeight >= b.scrollHeight - 4; }, 50); });
$('#loggrip').addEventListener('pointerdown', (ev) => {
  const vp = $('#viewport'); const r = vp.getBoundingClientRect(); ev.preventDefault();
  const move = (e) => { const h = Math.min(r.height - 60, Math.max(80, r.bottom - e.clientY)); vp.style.setProperty('--logh', h + 'px'); };
  const up = () => { try { localStorage.setItem('tessera.logHeight', $('#logdock').offsetHeight); } catch (e) { /* no storage */ } window.removeEventListener('pointermove', move); window.removeEventListener('pointerup', up); };
  window.addEventListener('pointermove', move); window.addEventListener('pointerup', up);
});

// One answer of the run's status. While the mesher works: its pass and step. Once it has written the
// mesh and only the checks are left (on a mesh of millions of cells they take as long as the meshing),
// the mesh is shown at once and the chip says what is still going on.
async function onRunStatus(st) {
  const c = $('#statusChip');
  if (st.running) {
    c.className = 'chip run';
    if (st.checking) {
      c.textContent = 'mesh written · checking it…';
      c.title = 'The mesher has finished and the mesh is shown. The mesh checks are in progress. Quality will show the verdict when they finish.';
      if (!S.shownWhileChecking) {
        S.shownWhileChecking = true;
        toast('The mesh is written; it is shown while the checks run');
        await openCase(S.case);
        const c2 = $('#statusChip'); c2.className = 'chip run'; c2.textContent = 'mesh written · checking it…';
        return;
      }
    } else {
      c.textContent = 'running' + (st.pass !== undefined ? ' · pass ' + st.pass : '') + (st.lastStep ? ' · ' + st.lastStep : '');
    }
    showRunLoad(st);
  } else {
    clearInterval(S.pollTimer); showRunLoad(null);
    S.shownWhileChecking = false;
    const word = (st.status || '').split(' ')[0];
    S.caseInfo && (S.caseInfo.running = false);
    c.className = 'chip ' + statusClass(st.status || ''); c.textContent = word || 'not running'; c.title = st.status || '';
    $('#stopMesh').hidden = true;
    toast(word === 'MEMORY:' ? 'Run stopped: the machine ran out of memory. Use larger cells, or refine only the body (Setup, Refinement).' : 'Run finished: ' + word, word === 'MEMORY:' ? 12000 : 3500);
    // a run that broke off: what the mesher said, in words, not only in the log
    if (/^(CRASH|ERROR|FAIL)/.test(word)) {
      const tail = (st.logTail || []).join('\n');
      const m = tail.match(/FOAM FATAL (?:IO )?ERROR[^\n]*\n([\s\S]*?)(?:\n\s*From function|\nFOAM (?:aborting|exiting)|$)/);
      const why = st.reason || (m && m[1].trim());
      if (why) modal(`<h3>The mesher stopped: ${esc(word)}</h3><p>It is not running any more. What it said:</p><pre class="small" style="white-space:pre-wrap;max-height:40vh;overflow:auto">${esc(why.slice(0, 1500))}</pre>`, [['Close', null]]);
    }
    const finishedCase = S.case;
    try {
      await openCase(finishedCase); await refreshCases();
      if (S.case === finishedCase && S.mode === 'mesher' && S.caseInfo?.hasMesh && /^(PASS|REVIEW|FAIL)/.test(word)) wallViews.afterRun();
    } catch (e) { console.error(e); }
  }
}
function startPolling() {
  clearInterval(S.pollTimer);
  S.pollTimer = setInterval(async () => {
    // one failed answer does not end the watch (the chip would say "running" for ever)
    try { await onRunStatus(await api('status', { case: S.case })); S.pollFails = 0; }
    catch (e) {
      S.pollFails = (S.pollFails || 0) + 1; console.error(e);
      if (S.pollFails >= 5) { clearInterval(S.pollTimer); showRunLoad(null); const c = $('#statusChip'); c.className = 'chip'; c.textContent = 'status unknown'; c.title = 'The run could not be followed: ' + e.message; }
    }
  }, 3000);
}
// while a run is going: the Stop button, and the memory the mesher holds
function showRunLoad(st) {
  const on = !!st;
  $('#stopMesh').hidden = !on;
  const m = $('#runMemory');
  if (!on || st.memoryGB === undefined) { m.hidden = true; S.runSilent = null; return; }
  const share = st.memoryTotalGB ? st.memoryGB / st.memoryTotalGB : 0;
  m.hidden = false; m.classList.toggle('high', share > 0.75);
  m.textContent = fmt(st.memoryGB, 3) + ' GB of ' + fmt(st.memoryTotalGB, 3) + ' GB' + (share > 0.75 ? ' — memory is running out' : '');
  S.runSilent = st.silentSec;
  // the log dock says when the mesher has printed nothing for a while (it is still working)
  const ls = $('#logState');
  if (ls && st.silentSec !== undefined && st.silentSec >= 30) ls.textContent = 'running · no new output for ' + (st.silentSec >= 120 ? Math.round(st.silentSec / 60) + ' min' : st.silentSec + ' s') + ' · ' + fmt(st.memoryGB, 3) + ' GB in use';
}
$('#stopMesh').onclick = async () => {
  if (!S.case || !(await ask('Stop the mesher now? The mesh of this run will not be usable.', 'Stop the mesher'))) return;
  try { await post('tool/stop_mesh', { case: S.case }); toast('Stopping the mesher…'); }
  catch (e) { toast('Error: ' + e.message, 6000); }
};

// -------------------------------------------------------------- settings --
const TAB_ORDER = ['Geometry', 'Mesh size', 'Refinement', 'Cut cells', 'Boundary layers', 'Patches', 'Quality', 'Workflow'];
function getAt(obj, parts) { let o = obj; for (const p of parts) { if (o === null || typeof o !== 'object' || !(p in o)) return undefined; o = o[p]; } return o; }
function pathParts(schemaPath, names = []) {
  // '/boundaryLayers/patchBoundaryLayers/<name>' + ['zone0'] -> ['boundaryLayers','patchBoundaryLayers','zone0']
  let i = 0; return schemaPath.split('/').filter(Boolean).map((p) => (p === '<name>' ? names[i++] : p));
}
function editKey(parts) { return parts.join('/'); }
function currentValue(parts) { const k = editKey(parts); return (k in S.edits) ? S.edits[k] : getAt(S.meshDict, parts); }
function switchOn(v) { return ['1', 'true', 'on', 'yes', 'y', 't', 'any'].includes(String(v).toLowerCase()); }
function valueToText(v) { if (v === undefined || v === null) return ''; if (Array.isArray(v)) return v.map(valueToText).join(' '); if (typeof v === 'object') return JSON.stringify(v); return String(v); }
function textToValue(e, text) {
  const t = text.trim(); if (t === '') return null;
  if (e.type === 'scalar' || e.type === 'label') { const n = Number(t); return Number.isFinite(n) ? n : t; }
  if (e.type === 'vector') return t.replace(/[()]/g, ' ').trim().split(/\s+/).map(Number);
  if (e.type === 'wordList') return t.replace(/[()]/g, ' ').trim().split(/\s+/).filter(Boolean);
  return t;
}
// These repairs run in separate builders. Keep the dictionary intact across
// method changes, but only offer a repair where the chosen builder reads it.
const offsetRepairs = new Set([
  'gradualRetraction', 'preserveFirstLayer', 'openFailedColumns', 'joinFailedColumns',
  'rimOneCellBelow', 'retreatOneCellBelow', 'retreatFromFailedColumns', 'retreatRefinement',
  'retreatClear', 'repairBudget', 'rimClearCells', 'taperToBareWall', 'footSmoothingMaxTurn',
  'footSmoothingSweeps', 'minColumnAreaFraction', 'maxLayerSkewAngle',
  'outerEdgeFacesByPoints', 'junctionCells', 'cornerCells', 'followConcaveEdges',
  'concaveSeamReach', 'concaveEdgeAngle', 'minOuterCellFraction', 'tallLayerColumn',
]);
const sheetRepairs = new Set([
  'preRefBLAutoRepair', 'heightFirstQualityRepair', 'heightFirstRing1Scale', 'heightFirstRing2Scale',
  'heightFirstSeedScale', 'localLayerRepair', 'repairLayerRows', 'cfmitchV52aFrontCensus', 'compareSheetRecovery',
  'cfmitchV52bApplyFrontCaps', 'cfmitchV57QuadFanEscape', 'cappedFirstLayerGrowth',
  'useHardBLBLCapCells', 'useHardBLBLReducedCells', 'useHardBLBLCapVertexInsertion',
]);
function repairSettingApplies(e) {
  // (both act on the input surface before a snapped mesh is made on it, whatever the layers)
  if (e.path === '/' && ['protectNarrowPatches', 'joinRaggedPatches'].includes(e.key))
    return selectedMesher() === 'cartesianMesh' && !usesCutCells();
  if (e.path === '/cutCell' && e.key === 'allowIsolatedWallOffsets') {
    const check = currentValue(['cutCell', 'wallCheck']);
    return selectedMesher() === 'cartesianMesh' && usesCutCells() && (check == null || switchOn(check));
  }
  if (e.path === '/boundaryLayers' && sheetRepairs.has(e.key)) return usesSheetLayers();
  if (e.path.startsWith('/boundaryLayers/constraintPlanner') ||
      (e.path === '/boundaryLayers' && e.key === 'cfmitchV10KCrossPatchLayerSync'))
    return selectedMesher() === 'cartesianMesh' && (layerMethodNow() === 'constraintPlanner' || snappedOffsetLayers());
  if (e.path === '/cutCell' && e.key === 'optimiseVolume') return usesSheetLayers() && usesCutCells();
  if (e.path === '/boundaryLayers' && e.key === 'layerFallback')
    return selectedMesher() === 'cartesianMesh' && usesCutCells();
  if (e.path === '/boundaryLayers' && e.key === 'maxGapFraction') return supportsLayerTarget();
  if ((e.path === '/boundaryLayers' && (offsetRepairs.has(e.key) || e.key.startsWith('knifeEdge'))) ||
      (e.path === '/cutCell' && ['absorbLayerColumns', 'wallCheckRetreat'].includes(e.key)))
    return selectedMesher() === 'cartesianMesh' && layerMethodNow() === 'offsetLayers' && usesCutCells();
  return true;
}
const layerFlag = (key) => switchOn(currentValue(['boundaryLayers', key]));
const inspectFront = () => layerFlag('cfmitchV52aFrontCensus') || layerFlag('cfmitchV52bApplyFrontCaps');
function sheetPrerequisite(key) {
  if (key === 'compareSheetRecovery' && !layerFlag('preRefBLAutoRepair'))
    return 'Select Automatic retry or Height first in Setup.';
  if (key === 'cfmitchV52aFrontCensus' && layerFlag('cfmitchV52bApplyFrontCaps'))
    return 'Front inspection is required while column caps are enabled.';
  if (['useHardBLBLReducedCells', 'useHardBLBLCapVertexInsertion'].includes(key) && !layerFlag('useHardBLBLCapCells'))
    return 'Enable junction cap cells first.';
  if (key === 'useHardBLBLCapVertexInsertion' && !layerFlag('useHardBLBLReducedCells'))
    return 'Enable reduced junction cells first.';
  if (['heightFirstSeedScale', 'heightFirstRing1Scale', 'heightFirstRing2Scale'].includes(key) &&
      !(layerFlag('preRefBLAutoRepair') && layerFlag('heightFirstQualityRepair')))
    return 'Choose Height first in Setup to use this scale.';
  return '';
}
function volumeSmoothingDefault() {
  // Match cartesianMeshGenerator::layeredPatches() as closely as the input
  // allows before meshing. A patch override can cancel a positive global count.
  const global = setupGlobalLayers(), names = setupPatchNames();
  if (!names.length) return global > 0 || layerEntryKeys().some(layerBlockOn);
  return names.some((n) => +(layerResolved(n, 'nLayers')?.value ?? global) > 0);
}
function setSheetFlag(key, on) {
  const parts = ['boundaryLayers', key], orig = getAt(S.meshDict, parts);
  // Leave missing false switches absent, and preserve original Switch spelling on undo.
  setVal(parts, on === switchOn(orig) ? orig : on);
}
function setSheetRecovery(mode) {
  const saved = (key) => switchOn(getAt(S.meshDict, ['boundaryLayers', key]));
  const original = saved('preRefBLAutoRepair') ? (saved('heightFirstQualityRepair') ? 'height' : 'auto') : 'off';
  setSheetFlag('preRefBLAutoRepair', mode !== 'off');
  setSheetFlag('heightFirstQualityRepair', mode === 'height');
  // A new selection compares with the ordinary split. Returning to the saved
  // selection also restores any original direct-recovery behaviour.
  setSheetFlag('compareSheetRecovery', mode === original ? saved('compareSheetRecovery') : mode !== 'off');
}
function sheetRecoveryHint() {
  const enabled = layerFlag('preRefBLAutoRepair');
  if (!enabled && layerFlag('heightFirstQualityRepair'))
    return 'The saved height switch is inactive. Select Height first to enable the required retry.';
  if (enabled && !layerFlag('compareSheetRecovery'))
    return 'Direct recovery skips early child checks. To protect the standard result, enable Compare sheet recovery in Boundary layers.';
  const walls = currentValue(['cutCell', 'wallCheck']);
  if (usesCutCells() && walls != null && !switchOn(walls))
    return 'Enable wall checks to compare cut-cell sheets. Without wall measurements the standard mesh is kept.';
  const quality = currentValue(['meshQuality', 'enabled']);
  const passes = currentValue(['meshQuality', 'maxRefinementPasses']);
  if ((quality != null && !switchOn(quality)) || (passes != null && +passes <= 0))
    return 'Comparison is unavailable. Enable mesh quality and allow at least one refinement pass.';
  if (currentValue(['workflowControls', 'stopAfter']) || switchOn(currentValue(['workflowControls', 'restartFromLatestStep'])) ||
      currentValue(['cutCell', 'recoverClosedWall']))
    return 'Comparison requires a complete run without a workflow stop, restart or closed-wall recovery.';
  return 'For a failing sheet under 200,000 cells, try one recovery if a quality pass remains. Height first tries reducing local thickness. Keep the standard mesh unless quality improves and wall checks hold.';
}
// An old dictionary may inherit row repair from a census or cap switch.
// Preserve that behaviour while editing either switch, including across undo.
const inheritedRowPins = new WeakSet();
function settingRow(e, parts) {
  const rowKey = 'boundaryLayers/repairLayerRows', k = editKey(parts);
  const census = k === 'boundaryLayers/cfmitchV52aFrontCensus';
  const caps = k === 'boundaryLayers/cfmitchV52bApplyFrontCaps';
  if (k === rowKey) e = { ...e, default: inspectFront() };
  if (k === 'cutCell/optimiseVolume') e = { ...e, default: volumeSmoothingDefault() };
  if (e.path === '/cutCell' && e.key === 'recoverSharpEdges' && layerMethodNow() === 'offsetLayers')
    e = { ...e, default: false };
  if (k === 'joinRaggedPatches' && layerMethodNow() === 'legacy') e = { ...e, default: false };
  const v = currentValue(parts); const set = v != null; const changed = k in S.edits;
  const div = document.createElement('div'); div.className = 'setting' + (changed ? ' changed' : '') + (set ? '' : ' unset');
  let input;
  if (e.type === 'bool') {
    input = `<select><option value="">${set ? '' : 'default' + (e.default !== undefined ? ' (' + e.default + ')' : '')}</option><option value="true">true</option><option value="false">false</option></select>`;
  } else if (e.type === 'enum' && e.values) {
    input = `<select><option value="">${set ? '' : 'default' + (e.default !== undefined ? ' (' + e.default + ')' : '')}</option>${Object.entries(e.values).map(([k, x]) => `<option value="${esc(k)}">${esc(x.label || k)}</option>`).join('')}</select>`;
  } else {
    input = `<input type="text" value="${esc(valueToText(v))}" placeholder="${e.default !== undefined ? esc(valueToText(e.default)) : ''}">`;
  }
  // settings inside a sub-dictionary show it as context (e.g. constraintPlanner · maxLayerStep)
  const segs = e.path.split('/').filter((x) => x && x !== '<name>');
  const ctx = segs.length > 1 ? `<span class="units">${esc(segs[segs.length - 1])} ·</span> ` : '';
  div.innerHTML = `<span class="lbl" title="${esc(parts.join(' / '))}">${ctx}${esc(e.label || e.key)}${e.units ? `<span class="units">${esc(e.units)}</span>` : ''}</span>${input}<span class="q">?</span>`;
  const el = div.children[1];
  if (el.tagName === 'SELECT' && set) el.value = e.type === 'bool' ? String(switchOn(v)) : String(v);
  const prerequisite = e.path === '/boundaryLayers' ? sheetPrerequisite(e.key) : '';
  if (prerequisite) {
    // Do not silently turn on additional topology changes, or overwrite a
    // saved option just because its prerequisite is temporarily switched off.
    if (census) el.value = 'true';
    el.disabled = true;
    el.title = prerequisite;
    const hint = document.createElement('div');
    hint.className = 'muted small'; hint.textContent = prerequisite;
    div.children[0].appendChild(hint);
  }
  el.onchange = () => {
    const raw = el.value, priorFront = inspectFront();
    const val = el.tagName === 'SELECT' ? (raw === '' ? null : (e.type === 'bool' ? raw === 'true' : raw)) : textToValue(e, raw);
    setVal(parts, val);
    if (census || caps) {
      const row = ['boundaryLayers', 'repairLayerRows'];
      if (currentValue(row) == null || inheritedRowPins.has(S.edits)) {
        const active = inheritedRowPins.has(S.edits) ? layerFlag('repairLayerRows') : priorFront;
        setVal(row, active === inspectFront() ? null : active);
        if (active === inspectFront()) inheritedRowPins.delete(S.edits);
        else inheritedRowPins.add(S.edits);
      }
    }
    if (k === rowKey) inheritedRowPins.delete(S.edits);
    if (k === 'boundaryLayers/heightFirstQualityRepair' && val) setSheetFlag('preRefBLAutoRepair', true);
    if (k === 'boundaryLayers/preRefBLAutoRepair' && !val) {
      setSheetFlag('heightFirstQualityRepair', false);
      setSheetFlag('compareSheetRecovery', false);
    }
    if (census || caps || k === rowKey || (e.path === '/boundaryLayers' &&
        ['preRefBLAutoRepair', 'heightFirstQualityRepair', 'compareSheetRecovery', 'useHardBLBLCapCells', 'useHardBLBLReducedCells'].includes(e.key))) {
      renderSettings(); scheduleLayerPlan(); return;
    }
    const hint = $('#sheetRecoveryHint');
    if (hint) hint.textContent = sheetRecoveryHint();
    div.classList.toggle('changed', k in S.edits); updateEditBar(); scheduleLayerPlan();
  };
  const q = div.children[2];
  q.onmouseenter = (ev) => showTip(ev, e); q.onmouseleave = hideTip;
  // the same card from the name of the setting, after a short rest of the pointer
  const nameEl = div.children[0];
  if (nameEl) {
    let rest = null;
    nameEl.onmouseenter = (ev) => { rest = setTimeout(() => showTip({ target: nameEl }, e), 450); };
    nameEl.onmouseleave = () => { clearTimeout(rest); hideTip(); };
  }
  return div;
}
function showTip(ev, e) {
  const t = $('#tooltip');
  const meta = [e.type && 'type ' + e.type, e.default !== undefined && 'default ' + valueToText(e.default), e.range && ('range ' + (e.range.min !== undefined ? (e.range.exclusiveMin ? '>' : '≥') + e.range.min : '') + (e.range.max !== undefined ? ' ≤' + e.range.max : '')), e.tier].filter(Boolean).join(' · ');
  const summary = e.summary && e.summary !== 'TODO' ? e.summary : 'Not yet documented (experimental).';
  const note = (label, text) => text ? `<div class="tipNote"><span>${label}</span>${esc(text)}</div>` : '';
  const notes = note('When to use', e.use) + note('Advantage', e.pros) + note('Disadvantage', e.cons) + note('Typical', e.typical);
  t.innerHTML = `<b>${esc(e.label || e.key)}</b>${esc(summary)}${notes}${e.help ? '<div class="tipHelp">' + esc(e.help) + '</div>' : ''}<div class="meta">${esc(meta)}</div>${e.readAt && e.readAt.length ? '<div class="meta">read at ' + esc(e.readAt[0].replace(/^source\//, '')) + '</div>' : ''}`;
  t.hidden = false;
  const r = ev.target.getBoundingClientRect(); t.style.left = Math.min(window.innerWidth - 480, r.right + 8) + 'px'; t.style.top = Math.max(8, r.top - 10) + 'px';
}
function hideTip() { $('#tooltip').hidden = true; }

function renderSettings() {
  // the field being worked in survives the redraw: focus, caret, and what was typed but not yet sent (Tab moves on
  // while the change before is still being applied; the redraw comes after)
  const el = document.activeElement, host = $('#settingsBody');
  let keep = null;
  if (el && host && host.contains(el) && (el.dataset.setting || el.dataset.patch)) {
    keep = { setting: el.dataset.setting || '', patch: el.dataset.patch || '', typed: el.type === 'text' && el.value !== el.defaultValue ? el.value : undefined };
    try { keep.start = el.selectionStart; keep.end = el.selectionEnd; } catch (e) { /* not a text field */ }
  }
  renderMeshPath();
  renderSettingsInto($('#settingsBody'), false); renderSettingsInto($('#experimentalBody'), true); updateEditBar();
  if (keep) {
    const again = $$('input, select', host).find((x) => (x.dataset.setting || '') === keep.setting && (x.dataset.patch || '') === keep.patch);
    if (again) {
      // a value the script puts back raises no change event in the browser: sent when the field is left (below)
      if (keep.typed !== undefined) { again.value = keep.typed; if (keep.typed !== again.defaultValue) again.dataset.unsent = '1'; }
      again.focus({ preventScroll: true });
      if (keep.start !== undefined && keep.start !== null) { try { again.setSelectionRange(keep.start, keep.end); } catch (e) { /* not a text field */ } }
    }
  }
}
// a field whose typed text a redraw put back is sent when it is left, unless its own change event did it
document.addEventListener('change', (ev) => { if (ev.target && ev.target.dataset) delete ev.target.dataset.unsent; }, true);
document.addEventListener('focusout', (ev) => {
  const t = ev.target;
  if (!t || !t.dataset || !t.dataset.unsent || !$('#settingsBody') || !($('#settingsBody').contains(t) || ($('#experimentalBody') && $('#experimentalBody').contains(t)))) return;
  delete t.dataset.unsent;
  if (t.value !== t.defaultValue) t.dispatchEvent(new Event('change', { bubbles: true }));
}, true);
// a redraw after a change waits while a button or box in the settings is pressed, so the click is not swallowed
const settingsPress = { down: false, pending: null };
document.addEventListener('pointerdown', (ev) => { const h = $('#settingsBody'); settingsPress.down = !!(h && h.contains(ev.target)); }, true);
const settingsRelease = () => {
  if (!settingsPress.down) return;
  settingsPress.down = false;
  const f = settingsPress.pending; settingsPress.pending = null;
  if (f) setTimeout(f, 0);
};
document.addEventListener('pointerup', settingsRelease, true);
document.addEventListener('pointercancel', settingsRelease, true);
function renderSettingsWhenFree() {
  if (settingsPress.down) { settingsPress.pending = renderSettings; return; }
  renderSettings();
}
function renderSettingsInto(root, experimental) {
  root.innerHTML = '';
  if (!S.meshDict) { root.innerHTML = '<p class="muted small">' + (S.case ? 'This case was not made with the mesher: it has no system/meshDict. See its files and run it under Solver.' : 'Open a case to edit its settings.') + '</p>'; return; }
  const entries = S.schema.filter((e) => (e.tier === 'experimental') === experimental && e.tier !== 'deprecated' && e.type !== 'dict'
    && !(e.path === '/cutCell' && e.key === 'enabled') && repairSettingApplies(e));
  const byTab = new Map();
  for (const e of entries) { const tab = experimental ? (e.path.split('/')[1] || 'top level') : (e.tab || 'Other'); if (!byTab.has(tab)) byTab.set(tab, []); byTab.get(tab).push(e); }
  const tabs = [...byTab.keys()].sort((a, b) => (TAB_ORDER.indexOf(a) + 99 * (TAB_ORDER.indexOf(a) < 0)) - (TAB_ORDER.indexOf(b) + 99 * (TAB_ORDER.indexOf(b) < 0)) || a.localeCompare(b));
  const top = root;
  if (!experimental) {
    top.appendChild(setupSection());
    const all = document.createElement('details'); all.className = 'allsettings'; all.open = !!S.allSettingsOpen;
    all.addEventListener('toggle', () => { S.allSettingsOpen = all.open; });
    all.innerHTML = '<summary>Other settings <span class="muted small">geometry, cut cells, quality, workflow</span></summary><div></div>';
    top.appendChild(all);
    root = all.lastElementChild;
  }
  for (const tab of tabs) {
    const det = document.createElement('details'); det.className = 'group'; det.dataset.tab = tab;
    const group = experimental ? 'experimentalOpen' : 'groupOpen';
    det.open = S[group]?.[tab] ?? (!experimental && tab === 'Quality');
    det.addEventListener('toggle', () => { (S[group] = S[group] || {})[tab] = det.open; });
    det.innerHTML = `<summary>${esc(tab)}</summary><div class="body"></div>`;
    const body = det.lastElementChild;
    // plain paths first, then templates per existing name
    // (the method, the layer numbers and the cell rows are set once, in step 3 of Setup: not again here)
    const STEP3 = new Set(['boundaryLayerArchitecture', 'layerCellRows', 'targetLayerThickness', 'thicknessRatio', 'maxFirstLayerThickness', 'nLayers']);
    const STEP1 = new Set(['maxCellSize', 'boundaryCellSize']);
    const inStep3 = (e) => !experimental && ((e.path === '/boundaryLayers' && STEP3.has(e.key)) || (e.path === '/' || e.path === '') && STEP1.has(e.key));
    const plain = byTab.get(tab).filter((e) => !e.path.includes('<name>') && !inStep3(e));
    const templ = byTab.get(tab).filter((e) => e.path.includes('<name>'));
    const shown = plain.filter((e) => experimental ? currentValue(pathParts(e.path).concat(e.key)) !== undefined || true : (e.tier === 'basic' || currentValue(pathParts(e.path).concat(e.key)) !== undefined));
    const hidden = plain.filter((e) => !shown.includes(e));
    for (const e of shown) body.appendChild(settingRow(e, pathParts(e.path).concat(e.key)));
    if (hidden.length) {
      const more = document.createElement('details'); more.innerHTML = `<summary class="subhead">${hidden.length} more advanced settings (not set)</summary>`;
      // settings of a sub-dictionary (patchRoles, optimisationParameters, ...) get a group of
      // their own with what it is for, so that they do not read as loose entries
      const depth = Math.min(...hidden.map((e) => pathParts(e.path).length));
      const groups = new Map();
      for (const e of hidden) {
        const pp = pathParts(e.path);
        if (pp.length <= depth) { more.appendChild(settingRow(e, pp.concat(e.key))); continue; }
        const gk = '/' + pp.slice(0, depth + 1).join('/');
        if (!groups.has(gk)) groups.set(gk, []);
        groups.get(gk).push(e);
      }
      for (const [gk, list] of groups) {
        const gp = gk.split('/').filter(Boolean); const de = S.schemaIndex.get('/' + gp.slice(0, -1).join('/') + ' ' + gp[gp.length - 1]);
        const sub = document.createElement('details'); sub.className = 'subgroup';
        sub.innerHTML = `<summary><b>${esc((de && de.label) || gp[gp.length - 1])}</b> <span class="muted small">${esc(de && de.summary ? de.summary : '')} (${list.length})</span></summary>`;
        for (const e of list) sub.appendChild(settingRow(e, pathParts(e.path).concat(e.key)));
        more.appendChild(sub);
      }
      body.appendChild(more);
    }
    // named containers, e.g. patchBoundaryLayers/<patch>
    const containers = [...new Set(templ.map((e) => e.path.split('/<name>')[0]))];
    for (const c of containers) {
      if (!experimental && c === '/objectRefinements') { const p = document.createElement('p'); p.className = 'muted small'; p.textContent = 'Refinement regions (a cell size inside a box, sphere, cylinder…) are under step 4, just above.'; body.appendChild(p); continue; }
      if (!experimental && SHAPES[c.replace(/^\//, '')]) { body.appendChild(shapeSection(c.replace(/^\//, ''))); continue; }
      if (!experimental && c === '/localRefinement') continue;       // shown as the table under Patches
      const cparts = pathParts(c); const names = Object.keys(getAt(S.meshDict, cparts) || {}).concat(Object.keys(S.edits).filter((k) => k.startsWith(editKey(cparts) + '/') && k.split('/').length === cparts.length + 2).map((k) => k.split('/')[cparts.length])).filter((v, i, a) => a.indexOf(v) === i);
      const sub = document.createElement('div');
      sub.innerHTML = `<div class="subhead">${c === '/boundaryLayers/patchBoundaryLayers' ? 'Different values on a patch <span class="muted">(only where a patch needs its own; Offset layers takes one set for all)</span>' : esc(c.split('/').filter(Boolean).join(' / ')) + ' — per name'}</div>`;
      for (const n of names) {
        const box = document.createElement('div'); box.style.marginLeft = '8px';
        box.innerHTML = `<div class="ownName">${esc(n)}</div>`;
        for (const e of templ.filter((x) => x.path === c + '/<name>')) {
          if (e.key === 'targetLayerThickness' && !supportsLayerTarget()) continue;
          box.appendChild(settingRow(e, cparts.concat([n, e.key])));
        }
        sub.appendChild(box);
      }
      if (!experimental) {
        const add = document.createElement('div'); add.className = 'row';
        add.innerHTML = `<input placeholder="patch or object name" list="patchNames" style="flex:1"><button class="btn">Add</button>`;
        // several names (spaces or commas between them) give a block each: a block's name cannot hold a space
        add.children[1].onclick = () => {
          const ns = add.children[0].value.split(/[\s,;]+/).map((x) => x.replace(/[^A-Za-z0-9_.:-]/g, '_')).filter(Boolean); if (!ns.length) return;
          const first = templ.find((x) => x.path === c + '/<name>');
          for (const n of ns) if (first) S.edits[editKey(cparts.concat([n, first.key]))] = first.default ?? 0;
          renderSettings();
        };
        sub.appendChild(add);
      }
      body.appendChild(sub);
    }
    // the layer method sits in its own group, just above the Boundary layers settings
    if (!experimental && tab === 'Boundary layers') {
      const mg = methodGroup(); mg.dataset.tab = 'Boundary-layer method'; root.appendChild(mg);
      const note = document.createElement('p'); note.className = 'muted small';
      note.textContent = 'The less common layer settings, what the settings will give, and values for a single patch. The method, the number of layers, the first layer, the growth ratio and the cell rows are set above, once.';
      body.insertBefore(note, body.firstChild);
      body.insertBefore(layerPlanSection(), body.firstChild);
    }
    // cell sizes per patch: first thing in the Patches group
    root.appendChild(det);
  }
  // Each topic once: the groups that belong to a step of Setup sit right under that step ("More: ..."); the
  // rest (geometry, cut cells, quality, workflow) stay under Other settings.
  if (!experimental) {
    const slot = { 'Mesh size': 'sizes', Patches: 'patches', 'Boundary layers': 'layers', Refinement: 'regions' };
    for (const det of [...root.children]) {
      if (det.dataset.tab === 'Boundary-layer method') { top.querySelector('.smethod').appendChild(det); continue; }
      const k = slot[det.dataset.tab]; const to = k && top.querySelector('.smore[data-more="' + k + '"]');
      if (to) to.appendChild(det);
    }
  }
  let dl = $('#patchNames'); if (!dl) { dl = document.createElement('datalist'); dl.id = 'patchNames'; document.body.appendChild(dl); }
  dl.innerHTML = [...S.patches.keys(), ...S.geom.keys()].map((n) => `<option value="${esc(n)}">`).join('');
  if (!experimental) {
    const bar = document.createElement('div'); bar.className = 'sticky-actions';
    bar.innerHTML = `<div class="row buttons"><button class="btn" id="validateCase">Check settings</button><button class="btn primary" id="reviewEdits" disabled>Review changes</button><button class="btn ghost" id="discardEdits">Discard</button></div>`;
    top.appendChild(bar);
    $('#validateCase', bar).onclick = validateCase; $('#reviewEdits', bar).onclick = reviewEdits; $('#discardEdits', bar).onclick = () => { S.edits = {}; renderSettings(); };
    redrawShapes();
  }
}


// ------------------------------------------------------------------ setup --
// The common jobs in one place, in the order they are done: cell sizes, a cell size and a "layers" tick
// per patch, the layer numbers, refinement regions. Everything here is an ordinary setting (the same
// S.edits as "All settings" below); nothing is saved until Review changes.
function setVal(parts, val) {
  const k = editKey(parts); const orig = getAt(S.meshDict, parts);
  if (JSON.stringify(val ?? null) === JSON.stringify(orig === undefined ? null : orig)) delete S.edits[k];
  else if ((val === null || val === undefined) && orig === undefined) delete S.edits[k];
  else S.edits[k] = val ?? null;
}
const LAYER_BLOCK = ['boundaryLayers', 'patchBoundaryLayers'];
function layerOwnEntry(n) {
  const key = editKey(LAYER_BLOCK.concat([n]));
  if (S.edits[key] === null) return false;
  if (getAt(S.meshDict, LAYER_BLOCK.concat([n])) !== undefined) return true;
  return Object.keys(S.edits).some((k) => k.startsWith(key + '/') && S.edits[k] !== null);
}
// The entries of patchBoundaryLayers in the order the mesher reads them: those of the file, then new ones. An
// entry's name may be a pattern ("blade_.*"), which gives its numbers to every patch it matches; where several
// entries match a patch, the last one that has a setting gives it.
function layerEntryKeys() {
  const keys = Object.keys(getAt(S.meshDict, LAYER_BLOCK) || {}).filter((k) => S.edits[editKey(LAYER_BLOCK.concat([k]))] !== null);
  const prefix = editKey(LAYER_BLOCK) + '/';
  for (const k of Object.keys(S.edits)) {
    if (!k.startsWith(prefix) || S.edits[k] === null) continue;
    const name = k.slice(prefix.length).split('/')[0];
    if (!keys.includes(name)) keys.push(name);
  }
  return keys;
}
function layerEntryMatches(key, n) {
  const pattern = String(key).replace(/^"|"$/g, '');
  if (pattern === n) return true;
  try { return new RegExp('^(?:' + pattern + ')$').test(n); } catch (e) { return false; }
}
// the entry that gives patch n the setting k, and the value: { key, value }, or undefined when no entry has it
function layerResolved(n, k, except) {
  let hit;
  for (const key of layerEntryKeys()) {
    if (key === except || !layerEntryMatches(key, n)) continue;
    const v = currentValue(LAYER_BLOCK.concat([key, k]));
    if (v !== undefined && v !== null) hit = { key, value: v };
  }
  return hit;
}
// layers grow on a patch that an entry gives a number of layers above zero, be it an entry of its own or a pattern
function layerBlockOn(n) {
  const r = layerResolved(n, 'nLayers');
  return r ? +r.value > 0 : layerOwnEntry(n);
}
function setupPatchNames() {
  const names = S.sizes ? Object.keys(S.sizes) : [];
  if (names.length) return names;
  const fromDict = Object.keys(getAt(S.meshDict, ['renameBoundary', 'newPatchNames']) || {});
  return fromDict.length ? fromDict : [...new Set([...S.patches.keys(), ...S.geom.keys()])];
}
function setupPatchType(n) {
  const t = currentValue(['renameBoundary', 'newPatchNames', n, 'type']);
  if (t) return String(t);
  const q = S.layerPlan && S.layerPlan.patches && S.layerPlan.patches[n];
  if (q && q.type) return q.type;
  const info = S.patches.get(n) || S.geom.get(n);
  return (info && info.type) || '';
}
const setupGlobalLayers = () => { const g = currentValue(['boundaryLayers', 'nLayers']); return g !== undefined && g !== null && +g > 0 ? +g : 0; };
// the numbers the ticked patches share: from the first ticked patch, else the global values, else usual ones
// One set of layer numbers. The number of layers is written to every ticked patch (a number for every boundary
// would put layers on far fields and symmetry planes too); the growth ratio and the first layer are written once,
// for all layered patches. A patch that needs its own gets them under "Different values on a patch".
const LAYER_METHOD = ['boundaryLayers', 'boundaryLayerArchitecture'];
const CUT_ENABLED = ['cutCell', 'enabled'];
// The path a layer method and the switch give together. Offset layers are on cut cells unless the switch says no in
// so many words (cutCellMesher::snappedCore). Merely opening such a case must leave its dictionary alone.
function cutPath(method, enabled) {
  return method === 'offsetLayers' && enabled == null ? true : switchOn(enabled);
}
function usesCutCells() {
  return cutPath(currentValue(LAYER_METHOD), currentValue(CUT_ENABLED));
}
// Offset layers on a snapped mesh are made by the Constraint planner. The choice is not offered (availableMethod):
// this is for a dictionary that has it written, so that Setup shows what the mesher will do with it.
function snappedOffsetLayers() {
  return selectedMesher() === 'cartesianMesh' && layerMethodNow() === 'offsetLayers' && !usesCutCells();
}
function pathChanged() {
  return editKey(CUT_ENABLED) in S.edits || editKey(LAYER_METHOD) in S.edits;
}
function renderMeshPath() {
  const box = $('#meshPath');
  box.hidden = selectedMesher() !== 'cartesianMesh';
  box.disabled = !S.meshDict || !S.caseInfo || !!S.opening || !!S.caseInfo.running;
  const value = !S.meshDict ? '' : usesCutCells() ? 'cut' : 'snapped';
  for (const el of $$('input', box)) el.checked = el.value === value;
  box.classList.toggle('changed', !!S.meshDict && pathChanged());
}
// Original Legacy needs a snapped surface. Offset layers are offered with Cut cell only: on a snapped mesh they are the
// Constraint planner with a total thickness, the same mesh under a second name.
function availableMethod(method, cut) {
  return cut ? method !== 'legacy' : method !== 'offsetLayers';
}
function setPathSwitch(cut) {
  // The saved switch stays as it is where it gives this path with the layer method chosen now, absent or not.
  // Otherwise it is written: a missing one means cut cells with offset layers and snapped with the others.
  if (cutPath(currentValue(LAYER_METHOD), getAt(S.meshDict, CUT_ENABLED)) === cut)
    delete S.edits[editKey(CUT_ENABLED)];
  else setVal(CUT_ENABLED, cut);
}
// Remember only automatic fallbacks. Save, discard and opening a different
// case all replace the edit object. Explicit method choices always win.
const displacedMethod = new WeakMap();
$('#meshPath').onchange = (ev) => {
  const cut = ev.target.value === 'cut';
  const method = layerMethodNow();
  const previous = displacedMethod.get(S.edits);
  if (!availableMethod(method, cut)) {
    displacedMethod.set(S.edits, method);
    setVal(LAYER_METHOD, cut ? 'legacyEnhanced' : 'constraintPlanner');
    toast(cut ? 'Changed the layer method to Legacy enhanced to match Cut cell. Both changes can be reviewed in Setup.'
      : 'Changed the layer method to Constraint planner to match Snapped. To keep the layers as thick as they were, fill in Target total thickness.', 6500);
  } else if (previous && availableMethod(previous, cut)) {
    displacedMethod.delete(S.edits);
    setVal(LAYER_METHOD, previous);
  }
  setPathSwitch(cut);
  activateTab('settings'); renderSettings(); scheduleLayerPlan(0);
  $('#sidebar').scrollTop = 0;
};

function setupLayerNumbers() {
  const on = setupPatchNames().filter(layerBlockOn);
  const some = (v) => v !== undefined && v !== null;
  const fromPatch = (k) => { for (const n of on) { const r = layerResolved(n, k); if (r) return r.value; } return undefined; };
  const g = (k) => currentValue(['boundaryLayers', k]);
  const pick = (k, d) => (some(g(k)) ? g(k) : (some(fromPatch(k)) ? fromPatch(k) : d));
  return { on, nLayers: some(fromPatch('nLayers')) ? fromPatch('nLayers') : (some(g('nLayers')) ? g('nLayers') : 5),
    thicknessRatio: pick('thicknessRatio', 1.2), maxFirstLayerThickness: pick('maxFirstLayerThickness', null),
    targetLayerThickness: g('targetLayerThickness') ?? null };
}
// the method a case uses: the one it names; a case that asks for layers without naming one gets the mesher's own
// default; where no layers are asked for yet the tool starts with the constraint planner
function layerMethodNow() {
  const e = S.schemaIndex.get('/boundaryLayers boundaryLayerArchitecture');
  const v = currentValue(LAYER_METHOD);
  if (v !== undefined && v !== null) return v;
  const asked = setupGlobalLayers() || Object.keys(getAt(S.meshDict, LAYER_BLOCK) || {}).length;
  return asked ? (e ? e.default : 'legacyEnhanced') : 'constraintPlanner';
}
function setupLayersOn(n, on, numbers) {
  const key = editKey(LAYER_BLOCK.concat([n]));
  if (!on) {
    for (const k of Object.keys(S.edits)) if (k === key || k.startsWith(key + '/')) delete S.edits[k];
    if (getAt(S.meshDict, LAYER_BLOCK.concat([n])) !== undefined) S.edits[key] = null;
    // a pattern entry still gives this patch layers: only a number of its own takes them off
    const r = layerResolved(n, 'nLayers');
    if (r && +r.value > 0) { delete S.edits[key]; setVal(LAYER_BLOCK.concat([n, 'nLayers']), 0); }
    return;
  }
  // the first layers of a case: the method shown (the constraint planner) is written with them
  if (getAt(S.meshDict, LAYER_METHOD) === undefined && !(editKey(LAYER_METHOD) in S.edits)) setVal(LAYER_METHOD, layerMethodNow());
  if (S.edits[key] === null) delete S.edits[key];
  // a patch under a pattern entry needs no number of its own: without one it has the pattern's layers again
  const others = layerResolved(n, 'nLayers', n);
  setVal(LAYER_BLOCK.concat([n, 'nLayers']), others && +others.value > 0 ? null : numbers.nLayers);
  for (const k of ['thicknessRatio', 'maxFirstLayerThickness']) {
    const cur = currentValue(['boundaryLayers', k]);
    if ((cur === undefined || cur === null) && numbers[k] !== null && numbers[k] !== undefined) setVal(['boundaryLayers', k], numbers[k]);
  }
}
// layers on every boundary (boundaryLayers/nLayers) become layers on the walls, patch by patch
function setupLayersPerPatch(except) {
  const num = setupLayerNumbers(); const g = setupGlobalLayers();
  if (g) num.nLayers = g;
  setVal(['boundaryLayers', 'nLayers'], null);
  for (const n of setupPatchNames()) {
    if (n === except) continue;
    const type = setupPatchType(n);
    setupLayersOn(n, type ? type === 'wall' : true, num);        // a patch of unknown type keeps its layers
  }
  return num;
}
function setupSection() {
  const wrap = document.createElement('div'); wrap.className = 'setup';
  const after = async () => { await refreshSizes(); renderSettingsWhenFree(); scheduleLayerPlan(); };
  // the patches and their sizes come from the server: asked for once when they are missing, then drawn
  if (!S.sizes && S.case && !setupSection.asking) {
    setupSection.asking = true;
    refreshSizes().then(() => { setupSection.asking = false; if (S.sizes) renderSettings(); }, () => { setupSection.asking = false; });
  }
  const numInput = (parts, opt = {}) => {
    const v = currentValue(parts);
    const inp = document.createElement('input'); inp.type = 'text'; inp.inputMode = 'decimal'; inp.spellcheck = false;
    inp.value = v === undefined || v === null ? '' : v; inp.placeholder = opt.placeholder || '';
    inp.dataset.setting = editKey(parts);
    if (editKey(parts) in S.edits) inp.className = 'changed';
    inp.onchange = () => {
      const raw = inp.value.trim();
      if (raw === '') setVal(parts, null);
      else { const x = Number(raw); if (!(x > 0)) { toast('Give a positive number'); inp.value = v ?? ''; return; } setVal(parts, opt.integer ? Math.round(x) : x); }
      after();
    };
    return inp;
  };
  const row = (label, input, hint) => {
    const d = document.createElement('div'); d.className = 'srow';
    d.innerHTML = `<label>${esc(label)}</label><span class="in"></span>${hint ? `<div class="hint muted small">${hint}</div>` : ''}`;
    d.children[1].appendChild(input); return d;
  };
  const head = (n, title, text) => { const h = document.createElement('div'); h.className = 'shead'; h.innerHTML = `<span class="num">${n}</span><b>${esc(title)}</b>${text ? `<div class="muted small">${text}</div>` : ''}`; return h; };

  // First choose how the wall is made, then the compatible layer method.
  if (selectedMesher() === 'cartesianMesh') {
    const info = document.createElement('div'); info.className = 'pathNote small';
    const offset = layerMethodNow() === 'offsetLayers';
    info.innerHTML = usesCutCells()
      ? '<b>Cut cell</b> · Clip cells at ' + (offset ? 'the outer edge of the layers, and at walls without layers.' : 'the wall.')
      : '<b>Snapped</b> · Move boundary points onto the wall.' + (offset ? ' The cell there is stretched to the thickness of the layers and split.' : '');
    if (pathChanged()) info.insertAdjacentHTML('beforeend', ' <span class="warnc">Unsaved</span>');
    wrap.appendChild(info);
  }
  const mslot = document.createElement('div'); mslot.className = 'smethod'; wrap.appendChild(mslot);

  // 1 cell sizes
  wrap.appendChild(head(1, 'Cell sizes', 'In metres. Cells are halved from the largest size down to what each patch or region asks for.'));
  // what the largest size alone asks for: the domain's box filled with cells of that size
  let far = 'Far from everything.';
  const mc = Number(currentValue(['maxCellSize']));
  // the domain: the extent of all the case's patches (an outer box with an inner body: the outer box)
  const dom = caseExtent().domain;
  if (dom && mc > 0) {
    const ext = [0, 1, 2].map((i) => dom[1][i] - dom[0][i]);
    const n = ext.reduce((a, x) => a * Math.max(1, x / mc), 1);
    const big = (v) => (v >= 1e6 ? fmt(v / 1e6, 3) + ' million' : Math.round(v).toLocaleString());
    far = 'Far from everything. The domain is ' + ext.map((x) => fmt(x, 3)).join(' × ') + ' m: about ' + big(n) + ' cells of this size before any refinement.'
      + (n > 2e7 ? ' <span class="bad">That is more than this machine is likely to hold: use a larger size here and refine near the body.</span>'
        : n > 4e6 ? ' <span class="warnc">A large mesh already: a larger size here, with refinement near the body, is usually better.</span>' : '');
  }
  if (dom && mc > 0) {
    const thin = Math.min(...[0, 1, 2].map((i) => dom[1][i] - dom[0][i]));
    if (thin > 0 && mc > thin && selectedMesher() === 'cartesianMesh' && !usesCutCells()) far += ' <span class="bad">The domain is only ' + fmt(thin, 3) + ' m thick, thinner than these cells: the snapped mesher cannot keep its flat sides (the mesh check fails on them, or part of the domain is left out). Choose Cut cell at the top or use cells no larger than the thickness.</span>';
  }
  wrap.appendChild(row('Largest cell', numInput(['maxCellSize']), far));
  wrap.appendChild(row('On every boundary', numInput(['boundaryCellSize'], { placeholder: 'not set' }), 'Optional. It applies to all boundaries, a far field included: to refine the body only, leave it empty and give the body\'s patches a size below.'));
  const more = (k) => { const d = document.createElement('div'); d.className = 'smore'; d.dataset.more = k; wrap.appendChild(d); };
  more('sizes');

  // 2 patches: the size table (largest cell, smallest cell, distance) for every patch of the surface
  const names = setupPatchNames(); const g = setupGlobalLayers();
  wrap.appendChild(head(2, 'Patch sizes', 'A cell size for a patch: empty takes the sizes above. Which patches get boundary layers is chosen in step 3.'));
  wrap.appendChild(patchSizeSection());
  more('patches');

  // 3 boundary layers: patch selection and numbers
  const num = setupLayerNumbers();
  wrap.appendChild(head(3, 'Boundary layers', 'The method, the patches the layers grow on, and their numbers.'));
  {
    // which patches the layers grow on: walls, as a rule
    const pick = document.createElement('div'); pick.className = 'laypick';
    pick.innerHTML = '<div class="small"><b>Layers grow on</b> <span class="muted">(tick the walls)</span></div>';
    if (g) {
      const b = document.createElement('div'); b.className = 'snote';
      b.innerHTML = `<span class="warnc small">This case asks for ${g} layers on every boundary, far fields and symmetry planes included.</span> <button class="btn small">Walls only</button>`;
      b.lastElementChild.onclick = () => { setupLayersPerPatch(null); after(); };
      pick.appendChild(b);
    }
    if (!names.length) pick.insertAdjacentHTML('beforeend', '<p class="muted small">The patches are listed once the surface is loaded.</p>');
    for (const n of names) {
      const type = setupPatchType(n);
      const lab = document.createElement('label'); lab.className = 'small pickrow';
      // a patch that takes its layers from a pattern entry says so: its tick and numbers are that entry's
      const from = g ? null : layerResolved(n, 'nLayers'); const via = from && from.key !== n ? from.key : '';
      lab.innerHTML = `<input type="checkbox" data-patch="${esc(n)}"> ${esc(n)} <span class="muted">${esc(type)}</span>` + (via ? ` <span class="muted" data-via="${esc(via)}" title="The entry ${esc(via)} under patchBoundaryLayers covers this patch">· ${esc(via)}</span>` : '');
      const cb = lab.firstElementChild; cb.checked = g ? true : layerBlockOn(n);
      cb.onchange = () => {
        if (setupGlobalLayers()) setupLayersOn(n, cb.checked, setupLayersPerPatch(n));
        else setupLayersOn(n, cb.checked, setupLayerNumbers());
        after();
      };
      pick.appendChild(lab);
    }
    wrap.appendChild(pick);
  }
  const layerInput = (key, opt = {}) => {
    const inp = document.createElement('input'); inp.type = 'text'; inp.inputMode = 'decimal'; inp.spellcheck = false;
    inp.value = num[key] === null || num[key] === undefined ? '' : num[key]; inp.placeholder = opt.placeholder || '';
    inp.dataset.layer = key; inp.dataset.setting = 'boundaryLayers/' + key;
    inp.onchange = () => {
      const raw = inp.value.trim(); let val = null;
      if (raw !== '') { const x = Number(raw); if (!Number.isFinite(x) || !(x > 0 || (opt.zero && x === 0))) { toast(opt.zero ? 'Give a non-negative number' : 'Give a positive number'); return; } val = opt.integer ? Math.round(x) : x; }
      else if (!opt.optional) { toast('This number is needed'); inp.value = num[key]; return; }
      const cur = setupLayerNumbers();
      if (key === 'nLayers') {
        if (setupGlobalLayers()) setVal(['boundaryLayers', key], val);       // a case that has them on every boundary keeps that until "Walls only"
        else if (!cur.on.length) {
          // nothing ticked yet: the walls get them (never "every boundary", which would put layers on far fields)
          const walls = setupPatchNames().filter((n) => setupPatchType(n) === 'wall');
          if (!walls.length) { toast('Tick the patches the layers grow on first'); inp.value = num[key]; return; }
          for (const n of walls) setupLayersOn(n, true, Object.assign({}, cur, { nLayers: val }));
        }
        // written where each ticked patch has its number: its own entry, or the pattern entry that covers it
        for (const n of setupLayerNumbers().on) { const r = layerResolved(n, key); setVal(LAYER_BLOCK.concat([r ? r.key : n, key]), val); }
      } else {
        // Keep explicit per-wall height targets, including a zero that opts out.
        setVal(['boundaryLayers', key], val);
        if (key !== 'targetLayerThickness') {
          for (const n of cur.on) {
            setVal(LAYER_BLOCK.concat([n, key]), null);
            for (let r = layerResolved(n, key), i = 0; r && i < 50; r = layerResolved(n, key), i++) setVal(LAYER_BLOCK.concat([r.key, key]), null);
          }
        }
      }
      after();
    };
    return inp;
  };
  wrap.appendChild(row('Number of layers', layerInput('nLayers', { integer: true })));
  {
    // ticked patches that differ in their number of layers (a pattern entry set one of them, as a rule): the box
    // above shows one number only, so say which patches have another, and offer the number shown for all
    const counts = new Map();
    for (const n of (setupGlobalLayers() ? [] : num.on)) { const r = layerResolved(n, 'nLayers'); const v = r ? +r.value : +num.nLayers; counts.set(v, (counts.get(v) || []).concat([n])); }
    if (counts.size > 1) {
      const others = [...counts].filter(([v]) => v !== +num.nLayers).map(([v, names]) => names.join(', ') + ': ' + v).join('; ');
      const note = document.createElement('div'); note.className = 'snote'; note.id = 'layerCountsDiffer';
      note.innerHTML = `<span class="${layerMethodNow() === 'offsetLayers' && usesCutCells() ? 'warnc' : 'muted'} small">Other numbers of layers: ${esc(others)}.</span> <button class="btn small">${esc(num.nLayers)} on all</button>`;
      note.lastElementChild.onclick = () => {
        for (const n of setupLayerNumbers().on) { const r = layerResolved(n, 'nLayers'); setVal(LAYER_BLOCK.concat([r ? r.key : n, 'nLayers']), +num.nLayers); }
        after();
      };
      wrap.appendChild(note);
    }
  }
  const usesSheet = usesSheetLayers();
  const offsetNow = selectedMesher() === 'cartesianMesh' && layerMethodNow() === 'offsetLayers';
  const oneRatio = offsetNow && usesCutCells();
  const offsetTarget = offsetNow && num.targetLayerThickness > 0;
  const firstHint = usesSheet && !offsetNow
    ? 'First-cell height limit used by the splitter, in metres. The finished height can vary near a repair. Leave empty to use the growth ratio.'
    : (layerMethodNow() === 'offsetLayers'
      ? (offsetTarget ? 'First-cell height in metres. With a total thickness it is the upper limit: the growth ratio is worked out from it. Leave empty to use the growth ratio instead.' : 'Nominal first-cell height in metres.')
      : 'Maximum first-cell height in metres. Leave empty to use the growth ratio.');
  wrap.appendChild(row('First layer thickness', layerInput('maxFirstLayerThickness', { optional: true, placeholder: offsetTarget ? 'from the total and the growth ratio' : 'from the wall cell' }), firstHint));
  if (usesSheet && !offsetNow) {
    wrap.appendChild(row('Target total thickness', layerInput('targetLayerThickness', { optional: true, zero: true, placeholder: 'from the wall mesh' }),
      'Normal distance in metres for stacks of two or more layers. Empty or zero uses the mesh-based depth. A patch can set its own target below.'));
  } else if (offsetNow) {
    // Offset layers makes the stack this thick: the same number means the same in every layer method
    wrap.appendChild(row('Target total thickness', layerInput('targetLayerThickness', { optional: true, zero: true, placeholder: 'first layer × growth ratio' }),
      'Thickness of the whole stack in metres. With a first layer thickness the growth ratio is worked out from it; without one the growth ratio gives the first layer. Empty or zero: the stack is what the first layer, the ratio and the number of layers add up to. A patch can set its own target below.'));
  }
  const physicalTarget = (usesSheet && num.targetLayerThickness > 0 && num.nLayers >= 2) || (offsetTarget && num.nLayers >= 1);
  if (physicalTarget && num.maxFirstLayerThickness > 0) {
    const output = document.createElement('output');
    output.id = 'layerTargetRatio';
    output.textContent = 'No wall currently uses a derived ratio.';
    wrap.appendChild(row(offsetNow ? 'Growth ratio used' : 'Nominal growth ratio', output, oneRatio
      ? 'Calculated from the total thickness, the first layer thickness and the number of layers. Offset layers uses one ratio on all layered walls: the largest any of them needs.'
      : 'Calculated from the target depth, first-cell cap and number of layers on each wall.'));
  }
  const growthInput = row('Growth ratio', layerInput('thicknessRatio'), usesSheet && !offsetNow ? 'Applies on walls without a total target and on targeted walls without a first-cell cap.' : 'Nominal thickness of each layer relative to the one below.');
  growthInput.id = 'layerGrowthRow';
  growthInput.hidden = physicalTarget && num.maxFirstLayerThickness > 0;
  wrap.appendChild(growthInput);
  if (!physicalTarget && num.maxFirstLayerThickness > 0 && num.thicknessRatio > 0 && num.nLayers > 0) {
    const r = +num.thicknessRatio, f = +num.maxFirstLayerThickness, k = +num.nLayers;
    const stack = Math.abs(r - 1) < 1e-9 ? f * k : f * (r ** k - 1) / (r - 1);
    const p = document.createElement('div'); p.className = 'muted small sderived';
    p.textContent = 'Whole stack from these inputs ' + fmt(stack, 3) + ' m, last layer ' + fmt(f * r ** (k - 1), 3) + ' m.';
    wrap.appendChild(p);
  }
  {
    // the methods that split one sheet of cells: how many rows of cells the stack may take
    if (usesSheet) {
      wrap.appendChild(row('Cell rows for the stack', numInput(['boundaryLayers', 'layerCellRows'], { integer: true, placeholder: 'auto / 1' }),
        'Leave empty to choose the backing depth locally on walls with a physical target. Other walls use one row. Enter a row count to set the backing depth explicitly.'));
    }
  }
  if (usesSheet) {
    const recovery = document.createElement('select');
    recovery.id = 'sheetRecovery';
    recovery.setAttribute('aria-label', 'Sheet recovery');
    recovery.innerHTML = '<option value="off">Standard</option><option value="auto">Automatic retry</option><option value="height">Height first</option>';
    const enabled = layerFlag('preRefBLAutoRepair'), height = layerFlag('heightFirstQualityRepair');
    recovery.value = enabled ? (height ? 'height' : 'auto') : 'off';
    recovery.onchange = () => { setSheetRecovery(recovery.value); renderSettings(); scheduleLayerPlan(); };
    const field = row('Sheet recovery', recovery, sheetRecoveryHint());
    field.querySelector('.hint').id = 'sheetRecoveryHint';
    wrap.appendChild(field);
  }
  if (selectedMesher() === 'cartesianMesh') {
    const check = document.createElement('button');
    check.id = 'checkGeometry'; check.className = 'btn ghost'; check.textContent = 'Check geometry and layer fit';
    check.onclick = async () => {
      const requestedCase = S.case;
      check.disabled = true;
      check.textContent = 'Checking geometry…';
      try {
        const plan = await api('layerplan', { case: S.case, pending: JSON.stringify(S.edits), mesher: selectedMesher(), preflight: 1 });
        if (requestedCase === S.case) modal('<h3>Geometry and layer fit</h3>' + geometryHtml(plan), [['Close']]);
      } catch (e) { toast(e.message, 7000); }
      finally { check.disabled = false; check.textContent = 'Check geometry and layer fit'; }
    };
    wrap.appendChild(check);
  }
  wrap.appendChild(wallViews.setupControls());
  const warn = document.createElement('div'); warn.id = 'setupWarnings'; wrap.appendChild(warn);
  more('layers');
  setupShowWarnings();

  // 4 refinement regions
  wrap.appendChild(head(4, 'Refinement regions', 'A cell size inside a box, sphere or cylinder: a wake, a gap, the space round a body.'));
  wrap.appendChild(shapeSection('objectRefinements'));
  more('regions');
  return wrap;
}
function setupShowWarnings() {
  const box = $('#setupWarnings'); if (!box) return;
  const w = S.layerPlan ? planWarnings(S.layerPlan) : [];
  box.innerHTML = w.length ? '<div class="small warnc">With these settings:</div><ul class="planwarn">' + w.map((x) => `<li class="warnc">${esc(x)}</li>`).join('') + '</ul>' : '';
}

// ------------------------------------------------------ refinement shapes --
// objectRefinements and anisotropicSources entries: edited in Setup, drawn
// in the viewer while you work on one (or all, with "show all in 3D"), and
// moved by dragging them there. Changes are pending edits like any other.
const SHAPES = {
  objectRefinements: { colour: 0xffb347, kinds: { box: 'Box', sphere: 'Sphere', cylinder: 'Cylinder', cone: 'Cone', hollowCone: 'Hollow cone', line: 'Line' } },
  anisotropicSources: { colour: 0xff6bd6, kinds: { box: 'Box', plane: 'Plane' } },
};
const SHAPE_FIELDS = {
  'objectRefinements:box': ['centre', 'lengthX', 'lengthY', 'lengthZ'],
  'objectRefinements:sphere': ['centre', 'radius'],
  'objectRefinements:cylinder': ['p0', 'p1', 'radius0'],
  'objectRefinements:cone': ['p0', 'p1', 'radius0', 'radius1'],
  'objectRefinements:hollowCone': ['p0', 'p1', 'radius0_Outer', 'radius1_Outer', 'radius0_Inner', 'radius1_Inner'],
  'objectRefinements:line': ['p0', 'p1'],
  'anisotropicSources:box': ['centre', 'lengthX', 'lengthY', 'lengthZ', 'scaleX', 'scaleY', 'scaleZ'],
  'anisotropicSources:plane': ['origin', 'normal', 'scalingDistance', 'scalingFactor'],
};
const SHAPE_TITLE = {
  objectRefinements: 'Refinement regions: a cell size inside a box, sphere, cylinder…',
  anisotropicSources: 'Stretching regions: cells made longer or shorter along x, y, z (no cell size: use a refinement region for that)',
};
const SHAPE_COMMON = { objectRefinements: ['cellSize', 'additionalRefinementLevels', 'refinementThickness'], anisotropicSources: [] };
const POSITION_KEYS = ['centre', 'p0', 'p1', 'origin'];
const rnd = (v) => Number(Number(v).toPrecision(5));
const sv = (c, n, k) => currentValue([c, n, k]);
function shapeNames(c) {
  const fromDict = Object.keys(getAt(S.meshDict, [c]) || {});
  const fromEdits = Object.keys(S.edits).filter((k) => k.startsWith(c + '/') && k.split('/').length === 3).map((k) => k.split('/')[1]);
  return [...new Set(fromDict.concat(fromEdits))];
}
function shapeKind(c, n) {
  const t = sv(c, n, 'type');
  if (c === 'objectRefinements' && t === 'cone' && sv(c, n, 'radius0') !== undefined && Number(sv(c, n, 'radius0')) === Number(sv(c, n, 'radius1'))) return 'cylinder';
  return SHAPES[c].kinds[t] ? t : 'box';
}
function setShape(c, n, key, val) {
  const parts = [c, n, key]; const k = editKey(parts); const orig = getAt(S.meshDict, parts);
  if (JSON.stringify(val ?? null) === JSON.stringify(orig === undefined ? null : orig)) delete S.edits[k];
  else if (val === null && orig === undefined) delete S.edits[k];
  else S.edits[k] = val;
}
// The case's extent from its surface patches (each patch's box and type come with the patch sizes):
// domain, every patch; body, the walls (with no types known, the patches that touch at most two sides of
// the domain: not the faces of an outer box), or null when that is the whole domain (a pipe's wall).
function caseExtent() {
  const info = S.sizes ? Object.entries(S.sizes).filter(([, v]) => v && Array.isArray(v.bounds)) : [];
  if (!info.length) return { domain: S.bounds || null, body: null };
  const union = (list) => (list.length ? [[0, 1, 2].map((i) => Math.min(...list.map((b) => b[0][i]))),
    [0, 1, 2].map((i) => Math.max(...list.map((b) => b[1][i])))] : null);
  const domain = union(info.map(([, v]) => v.bounds));
  const L = Math.max(...[0, 1, 2].map((i) => domain[1][i] - domain[0][i])) || 1; const tol = 1e-6 * L;
  const touches = (b) => [0, 1, 2].reduce((k, i) => k + (Math.abs(b[0][i] - domain[0][i]) <= tol ? 1 : 0) + (Math.abs(b[1][i] - domain[1][i]) <= tol ? 1 : 0), 0);
  const typeOf = (n, v) => v.type || (S.patches.get(n) || {}).type;
  let body = union(info.filter(([n, v]) => typeOf(n, v) === 'wall').map(([, v]) => v.bounds));
  if (!body) body = union(info.filter(([, v]) => touches(v.bounds) <= 2).map(([, v]) => v.bounds));
  if (body && touches(body) === 6) body = null;
  return { domain, body };
}
// a step to round shown numbers to: four significant figures of the size L
function roundStep(L) { return Math.pow(10, Math.floor(Math.log10(L > 0 ? L : 1)) - 3); }
function roundTo(x, step, how = Math.round) { return Number((how(Number(x) / step) * step).toPrecision(12)); }
// a refinement box round the body: the body with a tenth of its largest size of room on every side
function refinementBoxAround(body) {
  if (!body) return null;
  const ext = [0, 1, 2].map((i) => body[1][i] - body[0][i]); const L = Math.max(...ext);
  if (!(L > 0)) return null;
  const step = roundStep(L); const margin = 0.1 * L;
  return { step, centre: [0, 1, 2].map((i) => roundTo((body[0][i] + body[1][i]) / 2, step)),
    lengths: ext.map((e) => roundTo(e + 2 * margin, step, (x) => Math.ceil(x - 1e-6))) };
}
function sceneScale() {
  const b = caseExtent().domain || [[-1, -1, -1], [1, 1, 1]];
  const c = [0, 1, 2].map((i) => (b[0][i] + b[1][i]) / 2); const ext = [0, 1, 2].map((i) => b[1][i] - b[0][i]);
  return { c, ext, D: Math.hypot(...ext) || 1, axis: ext.indexOf(Math.max(...ext)) };
}
// fill the fields a kind needs (keeping what is set), drop the ones it does not use
function applyKind(c, n, kind) {
  const { c: ctr, ext, D, axis } = sceneScale();
  // round the body (the walls): a box encloses it with room on every side, a thin slab included
  const around = refinementBoxAround(caseExtent().body);
  const step = around ? around.step : roundStep(D);
  const r = (v) => roundTo(v, step);       // no float noise such as 1.0431e-7 in a centre on the axis
  const get = (k) => sv(c, n, k);
  const vecOr = (k, d) => (Array.isArray(get(k)) ? get(k) : d.map(r));
  const mid = Array.isArray(get('centre')) ? get('centre') : Array.isArray(get('origin')) ? get('origin')
    : (Array.isArray(get('p0')) && Array.isArray(get('p1'))) ? get('p0').map((x, i) => (Number(x) + Number(get('p1')[i])) / 2)
      : around ? around.centre : ctr;
  const half = 0.2 * D; const a = [0, 0, 0]; a[axis] = 1;
  const ends = [mid.map((x, i) => x - a[i] * half), mid.map((x, i) => x + a[i] * half)];
  const len = (i) => (around ? around.lengths[i] : rnd(0.25 * (ext[i] || D)));
  const defaults = {
    centre: mid.map(r), origin: mid.map(r), p0: ends[0].map(r), p1: ends[1].map(r),
    lengthX: len(0), lengthY: len(1), lengthZ: len(2),
    radius: rnd(0.15 * D), radius0: rnd(0.08 * D), radius1: rnd(kind === 'cone' ? 0.04 * D : 0.08 * D),
    radius0_Outer: rnd(0.1 * D), radius1_Outer: rnd(0.1 * D), radius0_Inner: rnd(0.05 * D), radius1_Inner: rnd(0.05 * D),
    scaleX: 1, scaleY: 1, scaleZ: 0.5, normal: [0, 0, 1], scalingDistance: rnd(0.1 * D), scalingFactor: 0.5,
  };
  const want = new Set(SHAPE_FIELDS[c + ':' + kind]);
  setShape(c, n, 'type', kind === 'cylinder' ? 'cone' : kind);
  for (const k of want) if (get(k) === undefined || get(k) === null) setShape(c, n, k, POSITION_KEYS.includes(k) || k === 'normal' ? vecOr(k, defaults[k]) : defaults[k]);
  if (kind === 'cylinder') setShape(c, n, 'radius1', get('radius0'));
  // fields of other kinds (refinementThickness and the size settings stay)
  const all = new Set(Object.keys(SHAPE_FIELDS).filter((k) => k.startsWith(c + ':')).flatMap((k) => SHAPE_FIELDS[k]).concat(['radius1']));
  for (const k of all) if (!want.has(k) && !(kind === 'cylinder' && k === 'radius1')) setShape(c, n, k, null);
  if (c === 'objectRefinements' && get('cellSize') === undefined && get('additionalRefinementLevels') === undefined) {
    const maxc = Number(currentValue(['maxCellSize'])); if (maxc > 0) setShape(c, n, 'cellSize', rnd(maxc / 8));
  }
}
function removeShape(c, n) {
  for (const k of Object.keys(S.edits)) if (k.startsWith(c + '/' + n + '/')) delete S.edits[k];
  if (getAt(S.meshDict, [c, n]) !== undefined) S.edits[c + '/' + n] = null;
  if (S.activeShape && S.activeShape.c === c && S.activeShape.n === n) S.activeShape = null;
  renderSettings();
}
function activateShape(c, n) {
  if (S.activeShape && S.activeShape.c === c && S.activeShape.n === n) return;
  S.activeShape = { c, n };
  $$('.shapebox').forEach((b) => b.classList.toggle('active', b.dataset.c === c && b.dataset.n === n));
  redrawShapes();
}
function shapeSection(c) {
  const cfg = SHAPES[c]; const sub = document.createElement('div');
  sub.innerHTML = `<div class="subhead">${esc(SHAPE_TITLE[c] || c)} <label class="small muted" style="float:right"><input type="checkbox" ${S.showAllShapes ? 'checked' : ''}> show all in 3D</label></div>`;
  $('input', sub).onchange = (e) => { S.showAllShapes = e.target.checked; redrawShapes(); };
  for (const n of shapeNames(c)) {
    const removed = S.edits[c + '/' + n] === null; const kind = shapeKind(c, n);
    const box = document.createElement('div'); box.className = 'shapebox' + (S.activeShape && S.activeShape.c === c && S.activeShape.n === n ? ' active' : '');
    box.dataset.c = c; box.dataset.n = n;
    if (removed) {
      box.innerHTML = `<div class="row"><b class="del">${esc(n)}</b><span class="muted small">will be removed</span><span class="spacer"></span><button class="btn ghost">Undo</button></div>`;
      $('button', box).onclick = () => { delete S.edits[c + '/' + n]; renderSettings(); };
      sub.appendChild(box); continue;
    }
    box.innerHTML = `<div class="row"><b>${esc(n)}</b><select title="Shape">${Object.entries(cfg.kinds).map(([k, l]) => `<option value="${k}" ${k === kind ? 'selected' : ''}>${l}</option>`).join('')}</select>
      <span class="spacer"></span><button class="btn ghost" title="Show it in the viewer">Show</button><button class="btn ghost" title="Remove this ${c === 'objectRefinements' ? 'refinement object' : 'anisotropic source'}">Remove</button></div>`;
    const [, sel, , showB, remB] = box.firstElementChild.children;
    sel.onchange = () => { applyKind(c, n, sel.value); S.activeShape = { c, n }; renderSettings(); };
    showB.onclick = () => { activateShape(c, n); flyToShape(c, n); };
    remB.onclick = () => removeShape(c, n);
    for (const key of (c === 'objectRefinements' ? ['cellSize'] : []).concat(SHAPE_FIELDS[c + ':' + kind], SHAPE_COMMON[c].filter((k) => k !== 'cellSize' || c !== 'objectRefinements'))) {
      const e = S.schemaIndex.get('/' + c + '/<name> ' + key); if (!e) continue;
      const row = settingRow(e, [c, n, key]); row.dataset.key = editKey([c, n, key]);
      if (kind === 'cylinder' && key === 'radius0') row.querySelector('.lbl').textContent = 'radius';
      if (c === 'objectRefinements' && key === 'cellSize') { row.querySelector('.lbl').textContent = 'Cell size inside (m)'; row.classList.add('keyrow'); }
      const inp = row.children[1];
      const live = () => { inp.onchange(); if (kind === 'cylinder' && key === 'radius0') setShape(c, n, 'radius1', sv(c, n, 'radius0')); updateEditBar(); redrawShapes(); };
      inp.addEventListener('input', live); inp.addEventListener('change', live);
      box.appendChild(row);
    }
    box.addEventListener('focusin', () => activateShape(c, n)); box.addEventListener('click', () => activateShape(c, n));
    sub.appendChild(box);
  }
  const add = document.createElement('div'); add.className = 'row';
  add.innerHTML = `<input placeholder="name (optional)" style="flex:1"><select>${Object.entries(cfg.kinds).map(([k, l]) => `<option value="${k}">${l}</option>`).join('')}</select><button class="btn">${c === 'objectRefinements' ? 'Add a region' : 'Add'}</button>`;
  const [nameIn, kindSel, addB] = add.children;
  addB.onclick = () => {
    let n = nameIn.value.trim().replace(/[^A-Za-z0-9_.-]/g, '_');
    if (!n) { let i = 1; const base = c === 'objectRefinements' ? 'region' : 'source'; while (shapeNames(c).includes(base + i)) i++; n = base + i; }
    if (shapeNames(c).includes(n) && S.edits[c + '/' + n] !== null) { toast(n + ' already exists'); return; }
    delete S.edits[c + '/' + n]; applyKind(c, n, kindSel.value); S.activeShape = { c, n }; renderSettings();
  };
  sub.appendChild(add);
  return sub;
}
function refreshShapeInputs(c, n) {
  for (const key of POSITION_KEYS) {
    const row = document.querySelector(`.setting[data-key="${CSS.escape(editKey([c, n, key]))}"]`); if (!row) continue;
    row.children[1].value = valueToText(sv(c, n, key)); row.classList.toggle('changed', editKey([c, n, key]) in S.edits);
  }
  updateEditBar();
}

// ---- drawing
const v3 = (v) => (Array.isArray(v) && v.length === 3 && v.every((x) => Number.isFinite(Number(x))) ? new THREE.Vector3(+v[0], +v[1], +v[2]) : null);
const pos = (x) => Number.isFinite(Number(x)) && Number(x) > 0;
function ringLine(r, mat, segs = 64) {
  const pts = []; for (let i = 0; i <= segs; i++) { const a = (i / segs) * Math.PI * 2; pts.push(new THREE.Vector3(r * Math.cos(a), 0, r * Math.sin(a))); }
  return new THREE.Line(new THREE.BufferGeometry().setFromPoints(pts), mat);
}
function coneObject(p0, p1, r0, r1, fill, line, inner) {
  const dir = new THREE.Vector3().subVectors(p1, p0); const len = dir.length(); if (len <= 0) return null;
  const g = new THREE.Group();
  const geo = new THREE.CylinderGeometry(Math.max(r1, 0), Math.max(r0, 0), len, 48, 1, true);
  const m = new THREE.Mesh(geo, fill); m.userData.pick = true; g.add(m);
  const top = ringLine(r1, line); top.position.y = len / 2; const bot = ringLine(r0, line); bot.position.y = -len / 2; g.add(top, bot);
  for (let i = 0; i < 8; i++) { const a = (i / 8) * Math.PI * 2; g.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(r0 * Math.cos(a), -len / 2, r0 * Math.sin(a)), new THREE.Vector3(r1 * Math.cos(a), len / 2, r1 * Math.sin(a))]), inner ? line.clone() : line)); }
  g.position.copy(p0).addScaledVector(dir, 0.5); g.quaternion.setFromUnitVectors(new THREE.Vector3(0, 1, 0), dir.normalize());
  return g;
}
function buildShape(c, n, active) {
  const kind = shapeKind(c, n); const get = (k) => sv(c, n, k); const num = (k) => Number(get(k));
  const colour = SHAPES[c].colour;
  const fill = new THREE.MeshBasicMaterial({ color: colour, transparent: true, opacity: active ? 0.18 : 0.07, depthWrite: false, side: THREE.DoubleSide });
  const line = new THREE.LineBasicMaterial({ color: colour, transparent: true, opacity: active ? 1 : 0.45 });
  const g = new THREE.Group(); g.userData = { c, n };
  if (kind === 'box') {
    const ctr = v3(get('centre')); if (!ctr || !pos(get('lengthX')) || !pos(get('lengthY')) || !pos(get('lengthZ'))) return null;
    const geo = new THREE.BoxGeometry(num('lengthX'), num('lengthY'), num('lengthZ'));
    const m = new THREE.Mesh(geo, fill); m.userData.pick = true; g.add(m, new THREE.LineSegments(new THREE.EdgesGeometry(geo), line)); g.position.copy(ctr);
  } else if (kind === 'sphere') {
    const ctr = v3(get('centre')); if (!ctr || !pos(get('radius'))) return null;
    const r = num('radius'); const m = new THREE.Mesh(new THREE.SphereGeometry(r, 48, 24), fill); m.userData.pick = true; g.add(m);
    const a = ringLine(r, line); const b = ringLine(r, line); b.rotation.x = Math.PI / 2; const cc = ringLine(r, line); cc.rotation.z = Math.PI / 2; g.add(a, b, cc);
    g.position.copy(ctr);
  } else if (kind === 'cylinder' || kind === 'cone') {
    const p0 = v3(get('p0')), p1 = v3(get('p1')); if (!p0 || !p1 || !pos(get('radius0'))) return null;
    const o = coneObject(p0, p1, num('radius0'), kind === 'cylinder' ? num('radius0') : Math.max(0, num('radius1') || 0), fill, line); if (!o) return null; g.add(o);
  } else if (kind === 'hollowCone') {
    const p0 = v3(get('p0')), p1 = v3(get('p1')); if (!p0 || !p1) return null;
    const o = coneObject(p0, p1, num('radius0_Outer') || 0, num('radius1_Outer') || 0, fill, line); if (o) g.add(o);
    const ifill = fill.clone(); ifill.opacity *= 0.6; const i = coneObject(p0, p1, num('radius0_Inner') || 0, num('radius1_Inner') || 0, ifill, line, true); if (i) g.add(i);
  } else if (kind === 'line') {
    const p0 = v3(get('p0')), p1 = v3(get('p1')); if (!p0 || !p1) return null;
    g.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints([p0, p1]), line));
    const rt = num('refinementThickness'); const D = sceneScale().D;
    const tube = coneObject(p0, p1, rt > 0 ? rt : 0.01 * D, rt > 0 ? rt : 0.01 * D, fill, line); if (tube) g.add(tube);
    for (const p of [p0, p1]) { const s = new THREE.Mesh(new THREE.SphereGeometry(0.008 * D, 16, 8), new THREE.MeshBasicMaterial({ color: colour })); s.position.copy(p); s.userData.pick = true; g.add(s); }
  } else if (kind === 'plane') {
    const o = v3(get('origin')), nrm = v3(get('normal')); if (!o || !nrm || nrm.length() === 0) return null;
    nrm.normalize(); const size = 0.6 * sceneScale().D; const d = pos(get('scalingDistance')) ? num('scalingDistance') : 0;
    const q = new THREE.Quaternion().setFromUnitVectors(new THREE.Vector3(0, 0, 1), nrm);
    const pl = new THREE.Mesh(new THREE.PlaneGeometry(size, size), fill); pl.userData.pick = true; pl.quaternion.copy(q); pl.position.copy(o); g.add(pl);
    const edge = new THREE.LineSegments(new THREE.EdgesGeometry(new THREE.PlaneGeometry(size, size)), line); edge.quaternion.copy(q); edge.position.copy(o); g.add(edge);
    if (d > 0) {   // cells are stretched from the plane out to scalingDistance along the normal
      const slabGeo = new THREE.BoxGeometry(size, size, d); const slab = new THREE.LineSegments(new THREE.EdgesGeometry(slabGeo), line.clone()); slab.material.opacity *= 0.5;
      slab.quaternion.copy(q); slab.position.copy(o).addScaledVector(nrm, d / 2); g.add(slab);
    }
    g.add(new THREE.ArrowHelper(nrm, o, Math.max(d, 0.08 * size), colour));
  }
  return g;
}
function redrawShapes() {
  groups.shapes.children.slice().forEach((ch) => { groups.shapes.remove(ch); ch.traverse((x) => { if (x.geometry) x.geometry.dispose(); }); });
  const onSettings = $('#tab-settings') && $('#tab-settings').classList.contains('active');
  const hint = $('#hint');
  if (!onSettings || !S.meshDict) { if (hint && hint.dataset.shape) { hint.textContent = hint.dataset.orig; delete hint.dataset.shape; } return; }
  for (const c of Object.keys(SHAPES)) for (const n of shapeNames(c)) {
    if (S.edits[c + '/' + n] === null) continue;
    const act = S.activeShape && S.activeShape.c === c && S.activeShape.n === n;
    if (!act && !S.showAllShapes) continue;
    const o = buildShape(c, n, act); if (o) groups.shapes.add(o);
  }
  if (hint) {
    if (!hint.dataset.orig) hint.dataset.orig = hint.textContent;
    if (S.activeShape) { hint.dataset.shape = '1'; hint.textContent = `${S.activeShape.n}: drag it to move it · hold X, Y or Z while dragging to move along one axis · edit the fields to resize`; }
    else if (hint.dataset.shape) { hint.textContent = hint.dataset.orig; delete hint.dataset.shape; }
  }
}
function flyToShape(c, n) {
  const o = groups.shapes.children.find((g) => g.userData.c === c && g.userData.n === n); if (!o) { toast('Fill in its position and size first'); return; }
  const box = new THREE.Box3().setFromObject(o); if (!box.isEmpty()) flyTo(box.getCenter(new THREE.Vector3()).toArray());
}

// ---- dragging in the viewer (screen-parallel plane through the grab point)
let shapeDrag = null;
function shapeRay(ev) {
  const r = renderer.domElement.getBoundingClientRect();
  mouse.set(((ev.clientX - r.left) / r.width) * 2 - 1, -((ev.clientY - r.top) / r.height) * 2 + 1);
  raycaster.setFromCamera(mouse, camera);
}
renderer.domElement.addEventListener('pointerdown', (ev) => {
  if (ev.button !== 0 || S.mode !== 'mesher' || !groups.shapes.children.length) return;
  shapeRay(ev);
  const hit = raycaster.intersectObjects(groups.shapes.children, true).find((h) => h.object.userData.pick);
  if (!hit) return;
  let g = hit.object; while (g && !(g.userData && g.userData.c)) g = g.parent; if (!g) return;
  const { c, n } = g.userData;
  activateShape(c, n);
  const orig = {}; for (const k of POSITION_KEYS) { const v = sv(c, n, k); if (Array.isArray(v)) orig[k] = v.map(Number); }
  shapeDrag = { c, n, orig, start: hit.point.clone(), plane: new THREE.Plane().setFromNormalAndCoplanarPoint(camera.getWorldDirection(new THREE.Vector3()), hit.point) };
  controls.enabled = false; renderer.domElement.setPointerCapture(ev.pointerId);
  ev.preventDefault(); ev.stopImmediatePropagation();
}, { capture: true });
renderer.domElement.addEventListener('pointermove', (ev) => {
  if (!shapeDrag) return;
  shapeRay(ev); const p = new THREE.Vector3(); if (!raycaster.ray.intersectPlane(shapeDrag.plane, p)) return;
  const d = p.sub(shapeDrag.start).toArray();
  if (S.axisLock !== null) d.forEach((_, i) => { if (i !== S.axisLock) d[i] = 0; });
  for (const [k, v] of Object.entries(shapeDrag.orig)) setShape(shapeDrag.c, shapeDrag.n, k, v.map((x, i) => rnd(x + d[i])));
  redrawShapes(); refreshShapeInputs(shapeDrag.c, shapeDrag.n);
});
const endShapeDrag = () => { if (shapeDrag) { shapeDrag = null; controls.enabled = true; } };
renderer.domElement.addEventListener('pointerup', endShapeDrag); renderer.domElement.addEventListener('pointercancel', endShapeDrag);
document.addEventListener('keydown', (e) => { if (shapeDrag && 'xyz'.includes(e.key.toLowerCase())) S.axisLock = 'xyz'.indexOf(e.key.toLowerCase()); });
document.addEventListener('keyup', (e) => { if ('xyz'.includes(e.key.toLowerCase())) S.axisLock = null; });
// Cell sizes per patch (Settings, Patches): target, minimum and distance for every surface
// patch, with the size the mesher will really use and the wall cells that gives.
// Written as localRefinement/<patch>/{cellSize, minCellSize, refinementThickness}.
function patchSizeSection() {
  const wrap = document.createElement('div'); wrap.className = 'psizes';
  const KEYS = [['cellSize', 'Target', 'Largest cell allowed on the patch. The mesher uses the octree size at or just below it.'],
    ['minCellSize', 'Min', 'Smallest cell automatic refinement may make on this patch (needs minCellSize under Mesh size).'],
    ['refinementThickness', 'Distance', 'How far from the patch the target size is kept.']];
  const count = (v) => (v >= 1e6 ? fmt(v / 1e6, 3) + ' M' : (v >= 1e3 ? fmt(v / 1e3, 3) + ' k' : String(Math.round(v))));
  const draw = () => {
    if (!S.sizes) { wrap.innerHTML = '<div class="subhead">Cell size per patch</div><p class="muted small">Needs maxCellSize and the surface file.</p>'; return; }
    const names = Object.keys(S.sizes);
    let h = '<div class="subhead">Cell size per patch <span class="muted">(metres; empty = the global sizes)</span></div>'
      + '<table><tr><th title="Under each name: the size the mesher will use on the patch and the wall cells that gives (patch area / size squared)">Patch · mesher uses</th>' + KEYS.map((k) => '<th title="' + esc(k[2]) + '">' + k[1] + '</th>').join('') + '</tr>';
    let total = 0;
    for (const n of names) {
      const info = S.sizes[n]; total += info.wallCells || 0;
      const heavy = (info.wallCells || 0) > 5e6;
      h += '<tr data-patch="' + esc(n) + '"><td class="pname" title="' + esc(n) + (info.pattern ? ' (covered by the entry ' + esc(info.pattern) + ')' : '') + ' — size set by ' + esc(info.governedBy) + '"><div class="nm">' + esc(n) + ' <span class="muted">' + esc(setupPatchType(n)) + '</span></div>'
        + '<div class="uses' + (heavy ? ' bad' : '') + '">' + mm(info.size) + (info.wallCells ? ' · ' + count(info.wallCells) + ' cells' : '') + '</div></td>';
      for (const k of KEYS) {
        const parts = ['localRefinement', n, k[0]];
        const v = currentValue(parts);
        const inherited = !info.pattern ? null : (k[0] === 'cellSize' ? info.target : (k[0] === 'minCellSize' ? info.patchMin : info.thickness));
        h += '<td><input type="text" inputmode="decimal" spellcheck="false" data-key="' + k[0] + '" value="' + (v === undefined || v === null ? '' : esc(v)) + '"'
          + ' placeholder="' + (inherited !== null && inherited !== undefined ? esc(inherited) : '') + '" class="' + (editKey(parts) in S.edits ? 'changed' : '') + '" title="' + esc(k[2]) + '"></td>';
      }
      h += '</tr>';
    }
    h += '</table><p class="small ' + (total > 2e7 ? 'bad' : 'muted') + '">About ' + count(total) + ' wall cells in all'
      + (total > 2e7 ? ' — more than this machine is likely to hold. Raise the target on the large patches, or remove boundaryCellSize (it applies to every patch).' : '.')
      + ' Target is also the maximum on the patch; changes are applied with Review changes.</p>';
    wrap.innerHTML = h;
    $$('input', wrap).forEach((inp) => inp.onchange = async () => {
      const name = inp.closest('tr').dataset.patch; const parts = ['localRefinement', name, inp.dataset.key]; const k = editKey(parts);
      const raw = inp.value.trim(); const orig = getAt(S.meshDict, parts);
      if (raw === '') { if (orig === undefined) delete S.edits[k]; else S.edits[k] = null; }
      else {
        const x = Number(raw);
        if (!(x > 0) && !(inp.dataset.key === 'refinementThickness' && x === 0)) { toast('Sizes are positive numbers in metres'); inp.value = orig === undefined ? '' : orig; return; }
        if (x === orig) delete S.edits[k]; else S.edits[k] = x;
      }
      await refreshSizes(); draw(); updateEditBar();
    });
  };
  draw();
  // the sizes follow the pending edits: ask again whenever the settings are drawn
  if (S.case) refreshSizes().then(draw);
  return wrap;
}

// the layer method as a group that opens on a click, like the other settings groups;
// its title shows the method in use
function methodGroup() {
  const det = document.createElement('details'); det.className = 'group';
  det.open = S.methodOpen !== false;
  det.ontoggle = () => { S.methodOpen = det.open; };
  det.innerHTML = '<summary>Boundary-layer method</summary><div class="body"></div>';
  det.lastElementChild.appendChild(methodCards());
  return det;
}
function methodCards() {
  const e = S.schemaIndex.get('/boundaryLayers boundaryLayerArchitecture');
  const wrap = document.createElement('div');
  if (!e) return wrap;
  const cur = layerMethodNow();
  const is3D = selectedMesher() === 'cartesianMesh', cut = usesCutCells();
  const methods = Object.entries(e.values).filter(([k]) => !is3D || availableMethod(k, cut));
  const brief = {
    legacy: 'Original cfMesh layers on snapped cells.',
    legacyEnhanced: 'Smooth a sheet at the wall and split it into layers.',
    constraintPlanner: 'Plan the sheet using wall, gap and junction constraints.',
    offsetLayers: 'Cut at the outer layer and build columns back to the wall.',
  };
  const cards = document.createElement('div'); cards.className = 'cards'; wrap.appendChild(cards);
  if (is3D && !availableMethod(cur, cut))
    cards.innerHTML = cur === 'offsetLayers'
      ? '<span class="warnc">This case is saved with Offset layers on a snapped mesh. The mesher makes them with the Constraint planner. Choose a method below or switch to Cut cell.</span>'
      : '<span class="bad">The saved layer method is incompatible. Choose a method below or switch the mesh path.</span>';
  for (const [k, x] of methods) {
    const card = document.createElement('button'); card.type = 'button'; card.dataset.k = k;
    card.className = 'card' + (k === cur ? ' active' : '');
    card.setAttribute('aria-pressed', String(k === cur));
    card.innerHTML = `<b>${esc(x.label)}</b><span>${esc(brief[k] || x.help || '')}</span>`;
    card.onclick = () => {
      displacedMethod.delete(S.edits);
      setVal(LAYER_METHOD, k);
      if (is3D) setPathSwitch(cut);
      renderSettings(); scheduleLayerPlan(0);
      $(`.smethod [data-k="${k}"]`)?.focus({ preventScroll: true });
    };
    cards.appendChild(card);
  }
  if (is3D) {
    const why = document.createElement('p');
    why.className = 'small muted layerCompatibility';
    why.textContent = cut
      ? 'Original Legacy requires a snapped surface. Offset layers are available with Cut cell only.'
      : 'Offset layers require Cut cell. For layers of a set thickness here, give the Constraint planner or Legacy enhanced a target total thickness.';
    wrap.appendChild(why);
  }
  const help = document.createElement('details'); help.className = 'methodHelp';
  help.innerHTML = '<summary>Compare layer methods</summary>' + methods.map(([,x]) =>
    `<p><b>${esc(x.label)}</b> · ${esc(x.help || '')}</p>`).join('');
  wrap.appendChild(help);
  return wrap;
}
// What the layer settings will give, per patch, before the mesher runs (server:
// tools/summary/layer_plan.py), with the unsaved edits applied; and what the last run made.
function layerPlanSection() {
  const d = document.createElement('details'); d.id = 'layerPlan'; d.className = 'layerplan'; d.open = !!S.planOpen;
  d.addEventListener('toggle', () => { S.planOpen = d.open; });
  d.innerHTML = '<summary class="subhead">What these settings will give</summary><p class="muted small">Working it out…</p>';
  scheduleLayerPlan(50);
  return d;
}
function scheduleLayerPlan(ms = 500) {
  clearTimeout(scheduleLayerPlan.timer);
  scheduleLayerPlan.timer = setTimeout(refreshLayerPlan, ms);
}
function geometryHtml(plan) {
  const scan = plan.preflight;
  if (!scan) return '<p class="warnc">' + esc(plan.error_text || 'Source scan unavailable.') + '</p>';
  const title = { clear: 'No warnings in the sample', review: 'Review the geometry', unknown: 'Incomplete source scan' };
  const lines = scan.findings.map((f) => {
    const patches = f.patches?.length ? [...new Set(f.patches)].join(' / ') + ' · ' : '';
    const where = f.location ? ' at (' + f.location.map((x) => x.toPrecision(4)).join(', ') + ') m' : '';
    return '<li class="' + (f.severity === 'info' ? 'muted' : 'warnc') + '">' + esc(patches + f.message.replace(/\.$/, '') + where + '.') + '</li>';
  });
  return '<div id="geometryFindings"><p><b>' + title[scan.status] + '</b> · ' + scan.summary.sampledTriangles.toLocaleString()
    + ' of ' + scan.summary.triangles.toLocaleString() + ' triangles sampled</p><ul>' + lines.join('') + '</ul>'
    + '<p class="small muted">Sampling can miss local features. ' + esc(scan.caveats.join(' ')) + '</p></div>';
}
function planWarnings(plan) {
  return (plan.warnings || []).map((w) => (w.patch ? w.patch + ': ' : '') + w.message);
}
// the methods that split one sheet of cells (cell rows, a normal target the sheet is moved to)
function usesSheetLayers() {
  return selectedMesher() === 'cartesianMesh' && (['legacyEnhanced', 'constraintPlanner'].includes(layerMethodNow()) || snappedOffsetLayers());
}
// a total thickness can be asked for: the sheet methods, and Offset layers (which builds the stack to it)
function supportsLayerTarget() {
  return usesSheetLayers() || (selectedMesher() === 'cartesianMesh' && layerMethodNow() === 'offsetLayers');
}
function selectedMesher() {
  return $('#runMesher')?.value || S.caseInfo?.mesher || 'cartesianMesh';
}
async function refreshLayerPlan() {
  const box = $('#layerPlan');
  if (!box || !S.case) return;
  const casePath = S.case;
  const seq = refreshLayerPlan.seq = (refreshLayerPlan.seq || 0) + 1;
  let plan;
  try { plan = await api('layerplan', { case: S.case, pending: JSON.stringify(S.edits), mesher: selectedMesher() }); }
  catch (e) { if (seq === refreshLayerPlan.seq) box.innerHTML = `<summary class="subhead">What these settings will give</summary><p class="muted small">${esc(e.message)}</p>`; return; }
  if (casePath !== S.case || seq !== refreshLayerPlan.seq || !$('#layerPlan')) return;
  S.layerPlan = plan; wallViews.planChanged(plan); setupShowWarnings();
  const ratioOutput = $('#layerTargetRatio');
  if (ratioOutput) {
    const patchPlans = Object.entries(plan.patches || {});
    const patchRatios = patchPlans.filter(([, q]) => (q.nominalTarget || q.offsetTarget) && q.capped);
    const growthRow = $('#layerGrowthRow');
    if (growthRow) growthRow.hidden = patchPlans.length > 0 && patchRatios.length === patchPlans.length;
    if (patchRatios.length) {
      const ratios = new Set(patchRatios.map(([, q]) => fmt(q.ratio, 4)));
      ratioOutput.textContent = ratios.size === 1 ? [...ratios][0] : patchRatios.map(([n, q]) => n + ' ' + fmt(q.ratio, 4)).join(' · ');
    }
  }
  const names = Object.keys(plan.patches || {});
  let h = '';
  if (plan.error_text) h += `<p class="muted small">${esc(plan.error_text)}</p>`;
  else if (!names.length) h += '<p class="muted small">No boundary layers are set. Tick the patches that get layers under “Which patches get layers” below.</p>';
  const warn = planWarnings(plan);
  h = `<summary class="subhead">What these settings will give <span class="muted small">${names.length ? names.length + ' patch' + (names.length > 1 ? 'es' : '') + ' with layers' : 'no layers'}</span></summary>` + h;
  if (names.length) {
    h += '<div class="planlist">';
    for (const n of names) {
      const q = plan.patches[n]; const m = plan.measured && plan.measured[n];
      const asked = q.nominalTarget ? `${q.nLayers} layers, normal target ${fmt(q.targetLayerThickness, 4)} m`
        : q.offsetTarget ? `${q.nLayers} layers, total ${fmt(q.targetLayerThickness, 4)} m${q.maxFirstLayerThickness ? ', first ≤ ' + fmt(q.maxFirstLayerThickness, 3) : ''}`
        : `${q.nLayers} layers × ${fmt(q.thicknessRatio, 3)}${q.maxFirstLayerThickness ? ', first ≤ ' + fmt(q.maxFirstLayerThickness, 3) : ''}${q.source === 'global' ? ' (global)' : ''}`;
      const head = `<div class="ph"><b>${esc(n)}</b>${q.type && q.type !== 'wall' ? ` <span class="warnc" title="This patch is not a wall">${esc(q.type)}</span>` : ''} <span class="muted">asked ${asked}</span></div>`;
      if (q.none) { h += `<div class="planrow" data-patch="${esc(n)}">${head}<div class="bad p-none">no layers will be made</div></div>`; continue; }
      const ap = q.nominalTarget ? 'nominal ' : (q.exact ? '' : '≈ ');
      const above = q.maxJumpInside > 2.05
        ? `<span class="bad p-above" title="The largest step between two neighbouring layers">one layer is ${fmt(q.maxJumpInside, 2)}× the one below</span>`
        : `<span class="p-above">cell above ${q.jumpOut ? fmt(q.jumpOut, 2) + '× the last layer' : '–'}</span>`;
      h += `<div class="planrow" data-patch="${esc(n)}">${head}
        <div>first layer <b class="p-first">${ap}${fmt(q.first, 3)}</b> · ratio <b class="p-ratio ${q.capped ? 'warnc' : ''}">${fmt(q.ratio, 3)}</b> · stack <b class="p-stack">${ap}${fmt(q.stack, 3)}</b></div>
        <div class="muted">wall cell ${fmt(q.wallCell, 3)} · ${above}</div>
        ${m ? `<div class="p-meas">Last run · ${fmt(m.areaWithLayersPct, 3)} % with layers${m.areaWithAllLayersPct == null ? '' : ', ' + fmt(m.areaWithAllLayersPct, 3) + ' % with the full count'}. Median ${esc(m.layersMedian)} layers, first ${fmt(m.firstLayer, 3)}, ratio ${m.ratio ? fmt(m.ratio, 3) : '–'}, stack ${fmt(m.stack, 3)}</div>` : ''}</div>`;
    }
    h += '</div>';
  }
  const notes = [...new Set(names.flatMap((n) => plan.patches[n].notes || []))];
  if (notes.length) h += '<details class="small"><summary class="muted">How to read this (' + notes.length + ')</summary><ul>' + notes.map((w) => `<li class="muted">${esc(w)}</li>`).join('') + '</ul></details>';
  box.innerHTML = h;
}
function updateEditBar() {
  const n = Object.keys(S.edits).length; const b = $('#reviewEdits');
  if (b) { b.disabled = n === 0; b.textContent = n ? `Review changes (${n})` : 'Review changes'; }
}
async function validateCase() {
  await guarded(async () => {
    const f = await api('validate', { case: S.case });
    try {
      const plan = await api('layerplan', { case: S.case, pending: '{}', mesher: selectedMesher() });
      for (const w of plan.warnings || []) f.push({ level: 'warning', setting: w.patch ? 'boundaryLayers (' + w.patch + ')' : 'boundaryLayers', message: w.message });
    } catch (e) { /* no geometry to plan with: the schema's findings stand alone */ }
    const rows = f.map((x) => `<tr><td class="${x.level === 'error' ? 'bad' : x.level === 'warning' ? 'warnc' : 'muted'}">${esc(x.level)}</td><td>${esc(x.setting)}</td><td>${esc(x.message)}</td></tr>`).join('');
    modal(`<h3>Settings check</h3>${f.length ? `<table>${rows}</table>` : '<p class="good">meshDict OK</p>'}`, [['Close', null]]);
  }, 'Checking…');
}
async function reviewEdits() {
  await guarded(async () => {
    const p = await post('tool/propose_change', { case: S.case, edits: S.edits, reason: 'GUI edit' });
    const diff = esc(p.diff).split('\n').map((l) => l.startsWith('+') && !l.startsWith('+++') ? `<span class="add">${l}</span>` : l.startsWith('-') && !l.startsWith('---') ? `<span class="del">${l}</span>` : l).join('\n');
    const probs = p.newProblems.length ? `<p class="bad">New problems:</p><ul>${p.newProblems.map((x) => `<li>${esc(x.setting)}: ${esc(x.message)}</li>`).join('')}</ul>` : '<p class="good">No new problems.</p>';
    modal(`<h3>Proposed changes</h3><p class="muted small"><b>Save to this case</b> writes them into this case's meshDict (the old one is kept as system/meshDict.&lt;time&gt;.bak).
      <b>Create new case</b> makes a new folder next to this one and leaves this case as it is.</p>${probs}<pre>${diff}</pre>
      <div class="row"><label>New case name</label><input id="newName" class="wide" placeholder="(for a new case; default: name + time stamp)"></div>
      ${folderRow('newFolder', S.workFolder || '')}`,
      [['Save to this case', async () => { await saveProposal(p.proposal); }],
       ['Create new case', async () => {
        const r = await post('tool/apply_change', { proposal: p.proposal, name: $('#newName').value.trim() || undefined, folder: $('#newFolder').value.trim() || undefined });
        S.edits = {}; toast('Created ' + rel(r.case)); await refreshCases(); await openCase(r.case); activateTab('quality');
      }], ['Cancel', null]]);
  }, 'Preparing diff…');
}
async function saveProposal(proposal) {
  const r = await post('savesettings', { proposal });
  S.edits = {}; toast(`Saved ${r.saved} change${r.saved > 1 ? 's' : ''} to this case (backup: ${r.backup})`, 5000);
  await openCase(S.case);
}
// The mouse wheel over a focused number field scrolls the page instead of changing the value (G29: a far-field radius
// of 500 became 499 while the panel was scrolled): the field is left first.
document.addEventListener('wheel', (ev) => {
  const t = ev.target;
  if (t && t.tagName === 'INPUT' && t.type === 'number' && document.activeElement === t) t.blur();
}, { passive: true, capture: true });
// A yes/no question in the page's own dialog instead of the browser's confirm(), which an embedded browser (and an
// assistant driving it) cannot answer: it cancelled every Abort and Delete. -> Promise of true (yes) or false.
function ask(text, yes = 'Continue') {
  // (shown after the dialog whose button led here has closed: two questions in a row)
  return new Promise((resolve) => setTimeout(() => modal('<p>' + esc(text).replace(/\n/g, '<br>') + '</p>',
    [[yes, () => resolve(true)], ['Cancel', () => resolve(false)]]), 0));
}
function modal(html, buttons) {
  $('#modalBody').innerHTML = html; const bb = $('#modalButtons'); bb.innerHTML = '';
  buttons.forEach(([label, fn], i) => { const b = document.createElement('button'); b.className = 'btn' + (i === 0 && fn ? ' primary' : ''); b.textContent = label;
    // on an error the dialog stays open (inputs kept) and shows it
    b.onclick = async () => {
      if (fn) {
        b.disabled = true;
        try { await fn(); } catch (e) { b.disabled = false; toast('Error: ' + e.message, 6000); return; }
      }
      $('#modal').hidden = true;
    }; if (!fn) b.dataset.plain = '1'; bb.appendChild(b); });
  $('#modal').hidden = false;
}
// Escape leaves a dialog the way its Cancel or Close button does (a dialog without such a button stays)
window.addEventListener('keydown', (ev) => {
  if (ev.key !== 'Escape' || ev.defaultPrevented || $('#modal').hidden) return;
  const b = $('#modalButtons [data-plain]'); if (b && !b.disabled) b.click();
});

// ------------------------------------------------------------------ runs --
function renderRunList() {
  const f = ($('#runFilter').value || '').toLowerCase();
  $('#runList').innerHTML = S.cases.filter((c) => rel(c.case).toLowerCase().includes(f)).slice(0, 300).map((c) =>
    `<div class="item clickable" data-open="${esc(c.case)}">${statusChip(c.status)}<span class="name">${esc(rel(c.case))}</span><span class="meta">${c.cells ? (c.cells / 1e6).toFixed(2) + 'M' : ''}${c.maxSkew ? ' · ' + (+c.maxSkew).toFixed(2) : ''}</span></div>`).join('');
  $$('#runList [data-open]').forEach((el) => el.onclick = () => openCase(el.dataset.open));
}
async function compareRuns() {
  await guarded(async () => {
    const d = await post('tool/compare_runs', { a: $('#cmpA').value, b: $('#cmpB').value });
    const m = (x) => x.regular ? `${x.regular.ok ? 'OK' : 'FAIL'} · ${fmt(x.regular.cells)} cells · skew ${fmt(x.regular.maxSkew, 4)}` : esc(x.status || '–');
    let h = `<table><tr><th></th><th>A</th><th>B</th></tr><tr><td>result</td><td>${m(d.a)}</td><td>${m(d.b)}</td></tr>
      <tr><td>time</td><td>${fmt(d.a.clockTime_s)} s</td><td>${fmt(d.b.clockTime_s)} s</td></tr></table><h4>Settings that differ</h4><table>`;
    for (const [k, v] of Object.entries(d.settingsDiff)) h += `<tr><td>${esc(k)}</td><td>${esc(valueToText(v.a))}</td><td>${esc(valueToText(v.b))}</td></tr>`;
    $('#compareBody').innerHTML = h + '</table>';
  }, 'Comparing…');
}

// ----------------------------------------------------------------- debug --
// Failed checks -> isolate an element -> inspect exact OpenFOAM numbers ->
// pin it (with a note) for Claude, who reads pins through the debug_pins tool.
const debugGroup = new THREE.Group(); scene.add(debugGroup);
S.debug = { catalog: null, isolated: null, saved: null };

async function loadCatalog() {
  if (!S.case || !S.caseInfo.hasMesh) return toast('Open a case with a mesh');
  await guarded(async () => {
    S.debug.catalog = await post('tool/debug_catalog', { case: S.case, limit: 300 });
    renderCatalog();
  }, 'Reading failed checks (first time per mesh can take a few seconds)…');
  renderPins();
}
function renderCatalog() {
  const c = S.debug.catalog; const el = $('#catalog');
  if (!c) { el.innerHTML = ''; return; }
  if (!c.entries.some((e) => e.count)) { el.innerHTML = '<p class="good">No failed checks recorded.</p>'; return; }
  const hasSets = c.entries.some((e) => !['faceTetFailures', 'squashedFaces'].includes(e.name) && !e.name.startsWith('skewness'));
  el.innerHTML = (hasSets ? '' : '<p class="muted small">No checkMesh sets for this case (run with the extended check to get them); showing face tets, faces squashed to a line and skewness only.</p>') +
    c.entries.filter((e) => e.count).map((e, i) => `<details class="group" data-e="${i}"><summary>${esc(e.name)} <span class="chip ${e.count ? 'fail' : 'ok'}">${e.count.toLocaleString()}</span> <span class="muted small">${e.kind}s</span></summary>
      <div class="body list">${e.items.slice(0, 150).map((it) => `<div class="item clickable" data-kind="${e.kind}" data-id="${it.id}" data-check="${esc(e.name)}" data-at="${it.at.join(',')}">
        <span class="name">#${it.id}${it.patch && it.patch !== 'internal' ? ' · ' + esc(it.patch) : ''}</span><span class="meta">${e.measure} ${fmt(it.value, 4)}</span></div>`).join('')}
      ${e.count > e.items.length ? `<p class="muted small">worst ${e.items.length} of ${e.count.toLocaleString()} shown</p>` : ''}</div></details>`).join('');
  $$('#catalog [data-id]').forEach((row) => row.onclick = () => isolateElement(row.dataset.kind, +row.dataset.id, row.dataset.check));
}

function polyTriangles(probe, faceIds) {
  // fan-triangulate the probe's faces (positions straight from the probe)
  const P = []; const pts = probe.points; const byId = new Map(probe.faces.map((f) => [f.id, f]));
  for (const id of faceIds) {
    const f = byId.get(id); if (!f) continue; const v = f.points.map((p) => pts[p]);
    for (let k = 1; k + 1 < v.length; k++) P.push(...v[0], ...v[k], ...v[k + 1]);
  }
  return new Float32Array(P);
}
function polyEdges(probe, faceIds) {
  const P = []; const pts = probe.points; const byId = new Map(probe.faces.map((f) => [f.id, f]));
  for (const id of faceIds) { const f = byId.get(id); if (!f) continue; const v = f.points.map((p) => pts[p]); for (let k = 0; k < v.length; k++) P.push(...v[k], ...v[(k + 1) % v.length]); }
  return new Float32Array(P);
}
function addFaces(probe, ids, colour, opacity, edgeColour, edgeOpacity) {
  const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(polyTriangles(probe, ids), 3)); g.computeVertexNormals();
  const m = new THREE.Mesh(g, new THREE.MeshPhongMaterial({ color: colour, side: THREE.DoubleSide, transparent: opacity < 1, opacity, depthWrite: opacity >= 1, flatShading: true, polygonOffset: true, polygonOffsetFactor: 1 }));
  const eg = new THREE.BufferGeometry(); eg.setAttribute('position', new THREE.BufferAttribute(polyEdges(probe, ids), 3));
  const e = new THREE.LineSegments(eg, new THREE.LineBasicMaterial({ color: edgeColour, transparent: true, opacity: edgeOpacity }));
  debugGroup.add(m); debugGroup.add(e); return m;
}

async function isolateElement(kind, id, check) {
  const rings = +$('#dbgRings').value;
  await guarded(async () => {
    const probe = await post('tool/debug_probe', { case: S.case, rings, cells: kind === 'cell' ? [id] : [], faces: kind === 'face' ? [id] : [] });
    S.debug.isolated = { kind, id, check, rings, probe };
    drawIsolated(); renderInspector();
  }, 'Probing…');
}
function ghostMesh(on) {
  if (on && !S.debug.saved) {
    S.debug.saved = [...S.patches.values()].map((p) => [p, p.opacity, p.edges.visible]);
    for (const p of S.patches.values()) { setOpacity(p, 0.05); p.edges.visible = false; }
    groups.slice.visible = false; groups.problems.visible = false;
  } else if (!on && S.debug.saved) {
    for (const [p, o, e] of S.debug.saved) { setOpacity(p, o); p.edges.visible = e; }
    S.debug.saved = null; groups.slice.visible = true; groups.problems.visible = true;
  }
  $('#exitIsolate').hidden = !on;
}
function drawIsolated() {
  const iso = S.debug.isolated; const pr = iso.probe; debugGroup.clear(); ghostMesh(true);
  const seedCells = new Set(pr.cells.filter((c) => c.seed).map((c) => c.id));
  const seedFaces = new Set(pr.cells.filter((c) => c.seed).flatMap((c) => c.faces));
  const otherFaces = pr.faces.map((f) => f.id).filter((f) => !seedFaces.has(f));
  addFaces(pr, otherFaces, 0x4a5a6a, 0.10, 0x6fc3ff, 0.25);
  const problem = iso.kind === 'face' ? [iso.id] : [];
  addFaces(pr, [...seedFaces].filter((f) => !problem.includes(f)), 0xf2cc4b, 0.35, 0xffe9a8, 0.9);
  if (problem.length) addFaces(pr, problem, 0xff5a5f, 0.95, 0xffffff, 1);
  // failing face tets inside the neighbourhood: red outlines
  const tetFails = pr.faces.filter((f) => f.faceTetFails && !problem.includes(f.id)).map((f) => f.id);
  if (tetFails.length) { const eg = new THREE.BufferGeometry(); eg.setAttribute('position', new THREE.BufferAttribute(polyEdges(pr, tetFails), 3)); debugGroup.add(new THREE.LineSegments(eg, new THREE.LineBasicMaterial({ color: 0xff5a5f }))); }
  // size of the neighbourhood, for marker and arrow sizes
  const box = new THREE.Box3(); for (const p of Object.values(pr.points)) box.expandByPoint(new THREE.Vector3(...p));
  const size = box.getSize(new THREE.Vector3()).length(); const r = size / 120;
  const ball = (p, colour, rad = r) => { const m = new THREE.Mesh(new THREE.SphereGeometry(rad, 14, 10), new THREE.MeshBasicMaterial({ color: colour, depthTest: false })); m.position.set(...p); m.renderOrder = 20; debugGroup.add(m); };
  for (const c of pr.cells) ball(c.centre, seedCells.has(c.id) ? 0xffd34d : 0x8899aa, seedCells.has(c.id) ? r * 1.4 : r * 0.8);
  if (iso.kind === 'face') {
    const f = pr.faces.find((x) => x.id === iso.id); const byCell = new Map(pr.cells.map((c) => [c.id, c]));
    ball(f.centre, 0xff5a5f, r * 1.6);
    const o = byCell.get(f.owner), n = byCell.get(f.neighbour);
    const line = (a, b, colour) => { const g = new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(...a), new THREE.Vector3(...b)]); const l = new THREE.Line(g, new THREE.LineBasicMaterial({ color: colour, depthTest: false })); l.renderOrder = 19; debugGroup.add(l); };
    if (o && n) line(o.centre, n.centre, 0x6fc3ff);                 // owner -> neighbour: skewness is how far this misses the face centre
    const a = new THREE.Vector3(...f.area); const len = size / 4;
    const arrow = new THREE.ArrowHelper(a.clone().normalize(), new THREE.Vector3(...f.centre), len, 0x3ecf8e, len * 0.25, len * 0.12);
    arrow.renderOrder = 21; debugGroup.add(arrow);                   // face normal: non-orthogonality is its angle to the blue line
    flyToBox(box);
  } else flyToBox(box);
}
function flyToBox(box) {
  const c = box.getCenter(new THREE.Vector3()); const r = box.getSize(new THREE.Vector3()).length() / 2;
  const d = camera.position.clone().sub(controls.target).normalize();
  camera.near = r / 500; camera.updateProjectionMatrix();
  controls.target.copy(c); camera.position.copy(c).addScaledVector(d, r / Math.tan(THREE.MathUtils.degToRad(camera.fov / 2)) * 1.3); controls.update();
}
function exitIsolate() { debugGroup.clear(); ghostMesh(false); S.debug.isolated = null; $('#inspector').innerHTML = ''; }

function renderInspector() {
  const iso = S.debug.isolated; const pr = iso.probe; const el = $('#inspector');
  const byFace = new Map(pr.faces.map((f) => [f.id, f]));
  const seeds = pr.cells.filter((c) => c.seed);
  let h = `<h3>Inspector · ${esc(iso.check)} · ${iso.kind} #${iso.id}</h3>`;
  if (iso.kind === 'face') {
    const f = byFace.get(iso.id);
    h += `<table><tr><th>Face</th><td>#${f.id} · ${f.points.length} points · ${esc(f.patch)}</td></tr>
      <tr><th>Owner / neighbour</th><td>${f.owner} / ${f.neighbour}</td></tr>
      <tr><th>Skewness</th><td class="${f.skewness > 3.8 ? 'bad' : f.skewness > 3.5 ? 'warnc' : ''}">${fmt(f.skewness, 4)}</td></tr>
      <tr><th>Non-orthogonality</th><td class="${f.nonOrtho >= 70 ? 'warnc' : ''}">${fmt(f.nonOrtho, 3)}°</td></tr>
      <tr><th>Face tets</th><td class="${f.faceTetFails ? 'bad' : 'good'}">${f.faceTetFails ? 'FAIL' : 'ok'}</td></tr>
      <tr><th>Area</th><td>${fmt(Math.hypot(...f.area), 4)}</td></tr></table>
      <p class="muted small">Red: the face · yellow: its cells · blue line: owner → neighbour centre (skewness = how far it misses the red dot) · green arrow: face normal (non-orthogonality = its angle to the blue line).</p>`;
  }
  for (const c of seeds) {
    h += `<h4>Cell #${c.id} · ${c.faces.length} faces · volume ${fmt(c.volume, 4)}</h4><table><tr><th>Face</th><th class="num">pts</th><th class="num">skew</th><th class="num">non-orth</th><th>tets</th><th>other side</th></tr>`;
    for (const fid of c.faces) { const f = byFace.get(fid); if (!f) continue; const other = f.owner === c.id ? f.neighbour : f.owner;
      h += `<tr class="${fid === iso.id ? 'kept' : ''}"><td>#${fid}</td><td class="num">${f.points.length}</td><td class="num ${f.skewness > 3.5 ? 'warnc' : ''}">${fmt(f.skewness, 3)}</td><td class="num ${f.nonOrtho >= 70 ? 'warnc' : ''}">${fmt(f.nonOrtho, 3)}</td><td class="${f.faceTetFails ? 'bad' : ''}">${f.faceTetFails ? 'FAIL' : ''}</td><td>${other >= 0 ? '#' + other : esc(f.patch)}</td></tr>`; }
    h += `</table>`;
  }
  h += `<h4>Pin for the assistant</h4><textarea id="pinNote" rows="2" class="wide" placeholder="What looks wrong here? (optional)"></textarea>
    <div class="row buttons"><button class="btn primary" id="pinIt">Pin</button><button class="btn ghost" id="copyReport">Copy report</button></div>`;
  el.innerHTML = h;
  $('#pinIt').onclick = async () => {
    const at = iso.kind === 'face' ? byFace.get(iso.id).centre : seeds[0] && seeds[0].centre;
    await post('tool/debug_pin', { case: S.case, cells: iso.kind === 'cell' ? [iso.id] : [], faces: iso.kind === 'face' ? [iso.id] : [], rings: iso.rings, check: iso.check, note: $('#pinNote').value, at });
    toast('Pinned. In Claude Code: “look at my pins in ' + rel(S.case) + '”'); renderPins();
  };
  $('#copyReport').onclick = async () => {
    const txt = JSON.stringify({ case: rel(S.case), check: iso.check, element: { kind: iso.kind, id: iso.id }, probe: pr });
    try { await navigator.clipboard.writeText(txt); toast('Report copied (' + Math.round(txt.length / 1024) + ' kB)'); } catch (e) { toast('Clipboard not available'); }
  };
}
async function renderPins() {
  if (!S.case) return;
  try {
    const pins = await post('tool/debug_pins', { case: S.case });
    $('#pins').innerHTML = pins.length ? pins.map((p) => `<div class="item"><span class="name clickable" data-go="${p.faces.length ? 'face' : 'cell'}:${p.faces[0] ?? p.cells[0]}:${esc(p.check)}">${esc(p.check || 'pin')} · ${p.faces.length ? 'face #' + p.faces.join(',') : 'cell #' + p.cells.join(',')}</span><span class="meta" title="${esc(p.note)}">${esc((p.note || '').slice(0, 30))}</span><button class="btn ghost small" data-rm="${p.id}">✕</button></div>`).join('') : '<p class="muted small">Nothing pinned yet.</p>';
    $$('#pins [data-go]').forEach((el) => el.onclick = () => { const [k, id, chk] = el.dataset.go.split(':'); isolateElement(k, +id, chk); });
    $$('#pins [data-rm]').forEach((el) => el.onclick = async () => { await post('tool/debug_pin', { case: S.case, remove: el.dataset.rm }); renderPins(); });
  } catch (e) { $('#pins').innerHTML = ''; }
}
$('#loadCatalog').onclick = loadCatalog;
$('#exitIsolate').onclick = exitIsolate;

// ------------------------------------------------------------- assistant --
function addChat(kind, text) { const d = document.createElement('div'); d.className = 'msg ' + kind; d.textContent = text; $('#chat').appendChild(d); $('#chat').scrollTop = 1e9; }
// The conversation is kept by the server (gui/conversation.py), which works on a question on its own, for hours if it must.
// The page sends the question, then asks for the news every second and shows each step; after a reload it finds the rest.
async function sendChat(text) {
  if (!text.trim()) return;
  try { await post('chat', { text, case: S.case, camera: PICTURE ? PICTURE.cameraNow() : null }); await pollChat(); }
  catch (e) { addChat('sys', 'Error: ' + e.message); }
}
let chatBusy = false;
async function pollChat(first) {
  clearTimeout(S.chatTimer);
  if (chatBusy) { S.chatTimer = setTimeout(pollChat, 300); return; }
  chatBusy = true;
  let again = 0;
  try {
    let r = await api('chat/news', { since: S.chatN });
    if (r.id !== S.chatId) {                         // a new conversation (or the GUI was started again): from its beginning
      if (S.chatId !== null) $('#chat').innerHTML = '';
      if (S.chatN) { S.chatN = 0; r = await api('chat/news', { since: 0 }); }
      S.chatId = r.id;
    }
    S.chatN = r.n;
    // what the 3D view was asked to show before this page was loaded is over
    for (const e of r.events) if (!(first && e.kind === 'viewer')) await chatEvent(e);
    $('#chatStop').hidden = !r.running;
    const used = r.tokens.read || r.tokens.written ? ` · ${short(r.tokens.read)} tokens read, ${short(r.tokens.written)} written` : '';
    const doing = (r.approvals || []).length ? 'waiting for your answer' : S.chatDoing ? 'at work: ' + S.chatDoing : 'thinking…';
    $('#chatActions').textContent = r.running ? doing + used : used.slice(3);
    showApprovals(r.approvals || []);
    if (r.running || (r.approvals || []).length) again = 1000;
  } catch (e) {
    // the server may be busy with a large case, or was closed: keep asking, less often
    $('#chatActions').textContent = 'no answer from the GUI…'; again = first ? 0 : 5000;
  }
  chatBusy = false;
  if (again) S.chatTimer = setTimeout(pollChat, again);
}
const short = (n) => (n >= 1e6 ? (n / 1e6).toFixed(1) + ' M' : n >= 1e4 ? Math.round(n / 1e3) + ' k' : String(n || 0));
const lasted = (s) => (s < 1.5 ? '' : s < 90 ? ` ${Math.round(s)} s` : s < 5400 ? ` ${Math.round(s / 60)} min` : ` ${(s / 3600).toFixed(1)} h`);
async function chatEvent(e) {
  if (e.kind === 'user') addChat('user', e.text);
  else if (e.kind === 'reply') { addChat('ai', e.text); S.chatDoing = null; }
  else if (e.kind === 'note') addChat('ai note', e.text);
  else if (e.kind === 'sys' || e.kind === 'error') { addChat('sys', e.text); if (!e.goesOn) S.chatDoing = null; }
  else if (e.kind === 'tool') { S.chatDoing = e.done ? null : (e.tool || '').replace(/_/g, ' '); addChat('tool' + (e.done ? ' done' : ''), (e.tool || '').replace(/_/g, ' ') + (e.what ? ': ' + e.what : '')); $('#chat').lastChild.dataset.n = e.n; }
  else if (e.kind === 'tool_end') {
    const d = $(`#chat .msg.tool[data-n="${e.of}"]`);
    if (d) { d.classList.add(e.error ? 'bad' : 'done'); d.textContent += lasted(e.seconds) && ' ·' + lasted(e.seconds); if (e.error) d.title = e.error; }
    S.chatDoing = null;
  } else if (e.kind === 'viewer') {
    const v = e.action;
    if (v.action !== 'refresh') { await applyViewerAction(v); return; }
    // the tools say what they changed: new cases, a case's solver setup or run
    if (v.what === 'cases') { await refreshCases(); addChat('sys', 'New case: ' + rel(v.case)); }
    else if (v.what === 'solve') {
      const here = v.case === S.case;
      addChat('sys', 'Solver setup of ' + rel(v.case) + ' changed by the assistant' + (here && S.mode === 'solve' ? ': the Solve tab shows it now' : ''));
      if (here && MODES.solve && MODES.solve.reload) MODES.solve.reload();
    }
  }
}
// what the assistant may do only with a yes of the user, each time (publishing)
function showApprovals(list) {
  const box = $('#chatAsk'), ids = list.map((a) => a.id).join();
  if (box.dataset.ids === ids) return;
  box.dataset.ids = ids; box.hidden = !list.length; box.innerHTML = '';
  for (const a of list) {
    const d = document.createElement('div'); d.className = 'ask';
    d.innerHTML = `<b>${esc(a.title)}</b><pre>${esc((a.lines || []).join('\n'))}</pre><div class="row buttons"><button class="btn primary" type="button">Allow</button><button class="btn" type="button">Refuse</button></div>`;
    const [yes, no] = d.querySelectorAll('button');
    const send = async (v) => { yes.disabled = no.disabled = true; try { await post('chat/approve', { id: a.id, yes: v }); } catch (e) { toast('Error: ' + e.message, 6000); } box.dataset.ids = ''; pollChat(); };
    yes.onclick = () => send(true); no.onclick = () => send(false);
    box.appendChild(d);
  }
  if (list.length) { $('#layout').classList.remove('noai'); }
}
$('#chatStop').onclick = async () => { try { await post('chat/stop', {}); } catch (e) { toast('Error: ' + e.message, 6000); } pollChat(); };
$('#chatNew').onclick = async () => {
  if (!$('#chatStop').hidden && !(await ask('The assistant is still working. Stop it and start a new conversation?'))) return;
  try { await post('chat/new', {}); $('#chat').innerHTML = ''; } catch (e) { toast('Error: ' + e.message, 6000); } pollChat();
};
// the viewer actions that wait: layers of the Results tab (read from the server), a picture (saved into the case)
async function applyViewerTask(v) {
  try {
    if (v.action === 'layers') {
      if (S.mode !== 'results') { setMode('results'); await new Promise((ok) => setTimeout(ok, 300)); }
      for (let i = 0; i < 100 && !(MODES.results && MODES.results.layers && document.getElementById('resLayers')); i++) await new Promise((ok) => setTimeout(ok, 100));
      let made = null;
      for (let i = 0; i < 60; i++) {           // (the Results tab reads the case's results first)
        try { made = await MODES.results.layers(v); break; } catch (e) { if (!/no saved results shown yet/.test(e.message) || i === 59) throw e; await new Promise((ok) => setTimeout(ok, 500)); }
      }
      addChat('sys', 'Shown: ' + made.map((L) => L.name + ' (' + L.field + ')').join(', '));
    } else if (v.action === 'picture' && PICTURE) {
      if (v.tab && v.tab !== S.mode) { setMode(v.tab); await new Promise((ok) => setTimeout(ok, 500)); }
      if (Array.isArray(v.hide) && S.patches.size) {   // the mesh's patches left out of the picture (the others shown)
        for (const p of S.patches.values()) { p.visible = !v.hide.includes(p.name); p.mesh.visible = p.visible; p.edges.visible = p.visible && S.edgesOn; }
        renderPatchList();
      }
      const d = await PICTURE.action(v);
      if (d && d.png) addChat('sys', 'Picture saved: ' + d.png + ' (' + d.width + ' x ' + d.height + ' px)');
    } else if (v.action === 'slice') {
      // the Mesh tab's slice, as its panel sets it: axis x|y|z or a normal, the position along it (or a point on the
      // plane), whole cells or a section, the colour, the surfaces clipped; hide: take it away
      if (S.mode !== 'mesher') { setMode('mesher'); await new Promise((ok) => setTimeout(ok, 500)); }
      if (v.hide) { hideSlice(); addChat('sys', 'Mesh slice hidden'); return; }
      S.sliceAxis = 'xyz'.includes(v.axis) && v.axis ? v.axis : (Array.isArray(v.normal) ? 'n' : S.sliceAxis);
      if (S.sliceAxis === 'n' && Array.isArray(v.normal)) $('#sliceNormal').value = v.normal.join(', ');
      $$('#sliceAxis button').forEach((x) => x.classList.toggle('active', x.dataset.axis === S.sliceAxis));
      updateSliceRange();
      const n = sliceNormal();
      if (Array.isArray(v.at) && v.at.length === 3) $('#slicePosNum').value = n[0] * v.at[0] + n[1] * v.at[1] + n[2] * v.at[2];
      else if (v.position !== undefined) $('#slicePosNum').value = +v.position;
      if (v.mode) {
        S.sliceMode = v.mode === 'section' || v.mode === 'cut' ? 'cut' : 'crinkle';
        $$('#sliceMode button').forEach((x) => x.classList.toggle('active', x.dataset.mode === S.sliceMode));
      }
      if (v.colour) $('#sliceColour').value = v.colour;
      if (v.clip !== undefined) $('#clipSurfaces').checked = !!v.clip;
      await showSlice();
      addChat('sys', 'Mesh slice shown: ' + $('#sliceInfo').textContent);
    }
  } catch (e) { addChat('sys', 'Could not show ' + v.action + ': ' + e.message); }
}

// the assistant shows things in the 3D view (tool "viewer"): highlight
// patches, markers, camera, or a proposed refinement shape as a pending edit
function applyViewerAction(v) {
  if (v.action === 'layers' || v.action === 'picture' || v.action === 'slice') return applyViewerTask(v);
  try {
    if (v.action === 'clear') {
      setMarker([]);
      for (const p of [...S.geom.values(), ...S.patches.values()]) setOpacity(p, 1);
    } else if (v.action === 'highlight') {
      const want = new Set(v.patches || []);
      const map = S.patches.size ? S.patches : S.geom;
      for (const p of map.values()) setOpacity(p, want.has(p.name) ? 1 : 0.15);
      addChat('sys', 'Highlighted: ' + [...want].join(', '));
    } else if (v.action === 'marker') {
      const pts = (v.points || []).map((at, i) => ({ at, label: (v.labels || [])[i] || '' }));
      setMarker(pts);
      if (pts.length) flyTo(pts[0].at);
      addChat('sys', 'Marked ' + pts.length + ' point(s)' + (v.labels && v.labels.length ? ': ' + v.labels.join(', ') : ''));
    } else if (v.action === 'camera' && PICTURE && (v.position || v.look || v.view)) {
      PICTURE.cameraAction(v);                       // exactly: position/target/up, a direction, or a saved view
    } else if (v.action === 'camera' && Array.isArray(v.at)) {
      flyTo(v.at);
    } else if (v.action === 'proposeShape' && v.shape) {
      const c = v.shape.dict, n = v.shape.name;
      if (!SHAPES[c]) return;
      for (const [k, val] of Object.entries(v.shape.fields || {})) setShape(c, n, k, val);
      S.activeShape = { c, n };
      activateTab('settings'); renderSettings();
      addChat('sys', `Proposed ${c} "${n}" — shown in the view as a pending edit: drag or edit it, then Review changes to apply, or remove it.`);
    }
  } catch (e) { addChat('sys', 'Could not show ' + v.action + ': ' + e.message); }
}

// ------------------------------------------------------------ interaction --
function activateTab(name) {
  wallViews.tabChanged(name);
  $$('#tabs button').forEach((b) => b.classList.toggle('active', b.dataset.tab === name));
  $$('.tab').forEach((t) => t.classList.toggle('active', t.id === 'tab-' + name));
  redrawShapes();   // refinement shapes show only while editing settings
}
$$('#tabs button').forEach((b) => b.onclick = () => activateTab(b.dataset.tab));
$('#openCase').onclick = openTyped;
$('#guideOpen').onclick = () => openGuide();
// ------------------------------------------------------------ mesh export --
// The finished mesh in another solver's format (tools/export/export_mesh.py): the files are written
// into <case>/export/<format>/ on the machine the server runs on.
async function openExport() {
  if (!S.case) return;
  await guarded(async () => {
    const d = await post('tool/export_mesh', {});
    const rows = d.formats.map((f, i) => `<label class="exportRow"><input type="radio" name="exportFormat" value="${esc(f.name)}"${i === 0 ? ' checked' : ''}>
      <span><b>${esc(f.label)}</b><br><span class="muted small">Read by: ${esc(f.reads)}. ${esc(f.note)}</span></span></label>`).join('');
    modal(`<h3>Export mesh</h3><p class="small muted">Writes the mesh of this case into its folder, under <code>export/&lt;format&gt;/</code>. The case itself is not changed.</p>
      <div id="exportFormats">${rows}</div><div id="exportResult" class="small"></div>`, [['Export', async () => {
      const fmtName = (document.querySelector('input[name=exportFormat]:checked') || {}).value;
      $('#exportResult').textContent = 'Exporting…';
      const r = await post('tool/export_mesh', { case: S.case, format: fmtName });
      S.lastExport = r;
      let msg = `${r.label}: ${r.nFiles} file(s), ${r.megabytes} MB in ${r.seconds} s — ${r.directory}`;
      if (r.format === 'su2') {
        msg += ` · ${fmt(r.cells)} cells became ${fmt(r.elements)} elements (${fmt(r.cellsSplit)} cells split)`;
        if (r.cellsNotStarShaped) msg += ` · WARNING: ${r.cellsNotStarShaped} cells could not be split cleanly; SU2 may report inverted elements`;
      }
      toast(msg, 12000);
    }], ['Close', null]]);
  });
}
$('#exportMesh').onclick = openExport;

// ------------------------------------------------------------------ parts --
// Meshing part by part (tools/parts/parts.py). The open case is the project: its surface holds all patches.
// A part is a set of patches that closes a volume; a patch named by two parts is the interface between them.
// Each part is a case of its own (<case>/parts/<name>): "Open" shows it here, where it is set up and meshed like
// any case; "Mesh all parts" does that for every part that is not up to date; "Join the parts" makes <case>/assembled.
const partsText = (parts) => Object.entries(parts).map(([name, q]) => name + ' ' + q.kind + ' ' + q.patches.join(',')).join('\n');
function partsDefineHtml(st) {
  const lines = (st.parts || []).map((q) => q.part + ' ' + q.kind + ' ' + q.patches.join(',')).join('\n') || (st.found && partsText(st.found.parts))
    || 'fluid fluid ' + (st.patches || []).join(',');
  return '<h3>Parts of this geometry</h3>'
    + '<p class="small muted">One line per part: its name, <b>fluid</b> or <b>solid</b>, and the patches that close its volume, separated by commas. '
    + 'A patch that two parts name is the interface between them: between two fluid parts a couple across which the meshes need not match (one of them may turn), '
    + 'between a fluid and a solid part a wall that conducts heat, between two solids a joint that conducts heat (its contact resistance is set in the Simulation tab).</p>'
    + '<p class="small"><button class="btn ghost" id="partsFind" title="One part for every closed volume of the surface. A CAD file with several bodies comes in with the faces they share as patches of their own, so its bodies are found.">Find the parts</button> <span class="muted" id="partsNotes">' + (st.found ? esc(partsFound(st.found)) : 'one for every closed volume of the surface') + '</span></p>'
    + '<p class="small">Patches of the surface: <span id="partsPatches">' + (st.patches || []).map(esc).join(', ') + '</span></p>'
    + '<div id="partsPick" style="max-height:260px;overflow:auto;margin-bottom:6px"></div>'
    + '<p class="small"><input id="partsNewName" placeholder="name of a new part" style="width:160px"> '
    + '<select id="partsNewKind"><option>fluid</option><option>solid</option></select> '
    + '<button class="btn ghost" id="partsAdd">Add a part</button> <span class="muted">Tick the patches of each part above; the lines below follow, and can be edited as text.</span></p>'
    + '<textarea id="partsText" spellcheck="false" style="width:100%;height:110px;font-family:monospace">' + esc(lines) + '</textarea>';
}
function partsFound(r) {
  const names = Object.keys(r.parts);
  return (names.length ? 'Found ' + names.length + ': ' + names.map((n) => n + ' (' + r.parts[n].kind + ')').join(', ') + '. Check which are fluid and which solid, in the lines below. ' : '') + (r.notes || []).join('; ');
}
// the lines as they stand, also while a part has no patches yet
function partsLines(text) {
  return text.split('\n').map((l) => l.trim()).filter((l) => l).map((l) => {
    const w = l.split(/\s+/);
    return { name: w[0], kind: w[1] === 'solid' ? 'solid' : 'fluid', patches: w.slice(2).join('').split(',').filter((x) => x) };
  });
}
// tick boxes, patches against parts: a view of the text, and ticking rewrites it
function partsGrid(patches) {
  const ta = $('#partsText'), box = $('#partsPick');
  if (!ta || !box) return;
  const parts = partsLines(ta.value);
  const said = (n) => (n === 0 ? 'in no part' : n === 2 ? 'interface' : n > 2 ? 'in more than two parts' : '');
  box.innerHTML = '<table id="partsGrid"><tr><th>Patch</th>' + parts.map((q) => '<th>' + esc(q.name) + '<br><span class="small muted">' + q.kind + '</span></th>').join('') + '<th></th></tr>'
    + patches.map((name, i) => {
      const n = parts.filter((q) => q.patches.includes(name)).length;
      return '<tr><td>' + esc(name) + '</td>' + parts.map((q, k) => '<td style="text-align:center"><input type="checkbox" data-i="' + i + '" data-k="' + k + '"'
        + (q.patches.includes(name) ? ' checked' : '') + '></td>').join('') + '<td class="small ' + (n === 0 || n > 2 ? 'warnc' : 'muted') + '">' + said(n) + '</td></tr>';
    }).join('') + '</table>';
  box.querySelectorAll('input[type=checkbox]').forEach((c) => { c.onchange = () => {
    const q = parts[+c.dataset.k], name = patches[+c.dataset.i];
    const has = new Set(q.patches);
    if (c.checked) has.add(name); else has.delete(name);
    q.patches = patches.filter((x) => has.has(x)).concat(q.patches.filter((x) => !patches.includes(x) && has.has(x)));
    ta.value = parts.map((r) => (r.name + ' ' + r.kind + ' ' + r.patches.join(',')).trim()).join('\n');
    partsGrid(patches);
  }; });
}
function partsPicker(patches, project) {
  const ta = $('#partsText');
  if (!ta) return;
  partsGrid(patches);
  ta.oninput = () => partsGrid(patches);
  $('#partsFind').onclick = async () => {
    $('#partsNotes').textContent = 'looking…';
    try {
      const r = await post('solve/parts', { case: project, action: 'find' });
      if (!$('#partsNotes')) return;
      $('#partsNotes').textContent = partsFound(r);
      if (!Object.keys(r.parts).length) return;
      patches = r.patches;
      $('#partsPatches').textContent = patches.join(', ');
      ta.value = partsText(r.parts);
      partsGrid(patches);
    } catch (e) { if ($('#partsNotes')) $('#partsNotes').textContent = 'Error: ' + e.message; }
  };
  $('#partsAdd').onclick = () => {
    const name = $('#partsNewName').value.trim().replace(/\s+/g, '_');
    if (!name) { toast('Give the new part a name.', 4000); return; }
    if (partsLines(ta.value).some((q) => q.name === name)) { toast('There is a part ' + name + ' already.', 4000); return; }
    ta.value = (ta.value.trim() ? ta.value.trim() + '\n' : '') + name + ' ' + $('#partsNewKind').value;
    $('#partsNewName').value = '';
    partsGrid(patches);
  };
}
function partsFromText(text) {
  const parts = [];
  text.split('\n').map((l) => l.trim()).filter((l) => l).forEach((l) => {
    const w = l.split(/\s+/);
    if (w.length === 2 && ['fluid', 'solid'].includes(w[1])) throw new Error('part ' + w[0] + ' has no patches: tick its patches, or take its line out');
    if (w.length < 3 || !['fluid', 'solid'].includes(w[1])) throw new Error('"' + l + '": a name, fluid or solid, then the patches');
    parts.push({ name: w[0], kind: w[1], patches: w.slice(2).join('').split(',').filter((x) => x) });
  });
  if (!parts.length) throw new Error('no parts given');
  return parts;
}
async function openParts(edit) {
  if (!S.case) return;
  // from a part's case or the joined case, the list is that of the project they belong to
  const project = (S.partsProject && S.case.indexOf(S.partsProject + '/') === 0) ? S.partsProject : S.case;
  const st = await post('solve/parts', { case: project, action: 'status' });
  const define = async () => { await post('solve/parts', { case: project, action: 'define', parts: partsFromText($('#partsText').value) }); setTimeout(() => openParts(false), 50); };
  if (!st.defined && !edit) {                    // a first look: a surface that closes several volumes says itself what the parts are
    try {
      const r = await post('solve/parts', { case: project, action: 'find' });
      if (Object.keys(r.parts).length > 1) { st.found = r; st.patches = r.patches; }
    } catch { /* the lines are written by hand */ }
  }
  if (!st.defined || edit) { modal(partsDefineHtml(st), [['Save the parts', define], ['Cancel']]); partsPicker(st.patches || [], project); return; }
  const word = { 'not prepared': 'not meshed', 'not meshed': 'not meshed', meshed: 'meshed', stale: 'out of date' };
  const h = '<h3>Parts</h3><p class="small muted">Each part is meshed by itself: <b>Open</b> shows it as a case of its own, with its own settings and Run mesher. '
    + 'When all are meshed, join them.</p><table id="partsTable"><tr><th>Part</th><th></th><th>Patches</th><th>Mesh</th><th>Cells</th><th></th></tr>'
    + st.parts.map((q) => '<tr><td><b>' + esc(q.part) + '</b></td><td>' + esc(q.kind) + '</td><td class="small">' + q.patches.map(esc).join(', ') + '</td><td class="'
      + (q.state === 'meshed' ? (q.ok ? 'good' : 'bad') : 'warnc') + '">' + (q.state === 'meshed' && !q.ok ? 'fails its check' : word[q.state]) + '</td><td>' + (q.cells ? Number(q.cells).toLocaleString() : '') + '</td>'
      + '<td><button class="btn ghost" data-part="' + esc(q.part) + '">Open</button></td></tr>').join('') + '</table>'
    + '<p class="small" id="partsInterfaces">Interfaces: ' + (st.interfaces.map((i) => esc(i.patch) + ' (' + i.parts.map(esc).join(' / ') + ': '
      + ({ couple: 'couple between fluid parts', heat: 'wall that conducts heat', solids: 'two solids that touch, heat passes' })[i.type] + ')').join('; ') || 'none') + '</p>'
    + '<p class="small" id="partsMeshing">' + (st.meshing ? 'Meshing <b>' + esc(st.meshing.part) + '</b>' + (st.meshing.todo.length ? ', then ' + st.meshing.todo.map(esc).join(', ') : '') + '… <button class="btn ghost" id="partsStop">Stop</button>'
      : '<button class="btn ghost" id="partsMeshAll" title="With the settings each part has now: open a part to look at them or change them.">' + (st.parts.every((q) => q.state === 'meshed') ? 'Mesh all parts again' : 'Mesh all parts') + '</button> <span class="muted">each with its own settings, one after the other</span>') + '</p>';
  modal(h, [['Join the parts', async () => {
    const r = await post('solve/parts', { case: project, action: 'assemble' });
    S.lastParts = r;
    toast('Joined: ' + Number(r.regions.fluid.cells).toLocaleString() + ' fluid cells' + (r.solids.length ? ', solid regions ' + r.solids.join(', ') : '') + (r.meshOK ? '' : ' (the mesh check fails)') + (r.warnings ? '. Note: ' + r.warnings.join('; ') : ''), 7000);
    S.partsProject = project;
    await openCase(r.case);
  }], ['Change the parts', async () => { setTimeout(() => openParts(true), 50); }], ['Close']]);
  const table = $('#partsTable');
  const again = () => { if ($('#partsTable') === table && !$('#modal').hidden) openParts(false).catch(() => {}); };      // (only while this list is the one on screen)
  if (st.meshing) {
    setTimeout(again, 2000);
    $('#partsStop').onclick = async () => { $('#partsStop').disabled = true; await post('solve/parts', { case: project, action: 'stopMeshing' }); };
  } else {
    $('#partsMeshAll').onclick = async () => {
      $('#partsMeshAll').disabled = true;
      try {
        await post('solve/parts', { case: project, action: 'meshAll', threads: Number($('#runThreads')?.value) || undefined, build: ($('#runBuild') && !$('#runBuild').hidden && $('#runBuild').value) || undefined, again: st.parts.every((q) => q.state === 'meshed') });
        openParts(false);
      } catch (e) { toast('Error: ' + e.message, 6000); again(); }
    };
  }
  $$('#partsTable button[data-part]').forEach((b) => { b.onclick = async () => {
    try {
      const r = await post('solve/parts', { case: project, action: 'prepare', part: b.dataset.part });
      $('#modal').hidden = true; S.partsProject = project;
      await openCase(r.case); setMode('mesher');
      toast('Part ' + b.dataset.part + ': set it up and run the mesher here. Parts… brings you back to the list.', 6000);
    } catch (e) { toast('Error: ' + e.message, 6000); }
  }; });
}
$('#partsBtn').onclick = () => openParts(false).catch((e) => toast('Error: ' + e.message, 6000));

$('#browseCase').onclick = () => openBrowser();

// New case from a geometry file: upload (from this PC) or a path on the server
function uploadFile(file, onProgress) {
  return new Promise((resolve, reject) => {
    const x = new XMLHttpRequest();
    x.open('POST', '/api/upload?name=' + encodeURIComponent(file.name) + (TOKEN ? '&token=' + TOKEN : ''));
    x.setRequestHeader('Content-Type', 'application/octet-stream');
    x.upload.onprogress = (e) => e.lengthComputable && onProgress(e.loaded / e.total);
    x.onload = () => { try { const d = JSON.parse(x.responseText); d.error ? reject(new Error(d.error)) : resolve(d); } catch (e) { reject(e); } };
    x.onerror = () => reject(new Error('upload failed'));
    x.send(file);
  });
}
$('#newCase').onclick = () => {
  const opts = S.cases.map((c) => `<option value="${esc(c.case)}">settings of ${esc(rel(c.case))}</option>`).join('');
  modal(`<h3>New case from geometry</h3>
    <div class="row"><label>Name</label><input id="ncName" class="wide" placeholder="e.g. my_impeller"></div>
    <div class="row"><label>Geometry</label><input id="ncFile" type="file" accept=".stl,.fms,.ftr,.obj,.vtk" class="wide"></div>
    <div class="row"><label>or path</label><input id="ncPath" class="wide" placeholder="file on this machine, e.g. ~/geometry/part.stl"></div>
    ${folderRow('ncFolder', S.workFolder || (S.info && S.info.workRoot) || '')}
    <div class="row"><label>Start from</label><select id="ncTemplate" class="wide"><option value="blank">blank settings (cell sizes from the geometry size)</option>${opts}</select></div>
    <p class="muted small">The surface must enclose the region to mesh (cfMesh meshes the inside). For flow around an object, the file needs an outer boundary too (e.g. a farfield box), as in the propeller example. Formats: .stl (ASCII STL solid names become patches), .fms, .ftr, .obj, .vtk.</p>
    <p id="ncStatus" class="small"></p>`,
    [['Create', async () => {
      const name = $('#ncName').value.trim(), file = $('#ncFile').files[0], path = $('#ncPath').value.trim();
      if (!name) throw new Error('give the case a name');
      if (!file && !path) throw new Error('choose a geometry file or give a path');
      const template = $('#ncTemplate').value, folder = $('#ncFolder').value.trim() || undefined;
      let upload;
      if (file) upload = (await uploadFile(file, (f) => { $('#ncStatus').textContent = `uploading ${Math.round(f * 100)}%…`; })).upload;
      $('#ncStatus').textContent = 'creating case…';
      const r = await withReplace((replace) => post('newcase', { name, upload, path: file ? undefined : path, template, replace, folder }), name);
      await refreshCases(); await openCase(r.case); activateTab('geometry');
      const g = r.geometry;
      toast(`Created ${rel(r.case)}: ${g.patches.length || 1} patch(es)${g.diagonal ? ', size ' + fmt(g.diagonal, 3) : ''}. Check sizes and layers in Setup, then Run.`, 8000);
    }], ['Cancel', null]]);
  setTimeout(() => $('#ncName')?.focus(), 50);
};
$('#caseInput').addEventListener('focus', showCasePanel);
$('#caseInput').addEventListener('click', showCasePanel);
$('#caseInput').addEventListener('input', () => { caseMessage(''); showCasePanel(); });
$('#caseInput').addEventListener('blur', () => setTimeout(() => ($('#casePanel').hidden = true), 150));
$('#caseInput').addEventListener('keydown', (e) => {
  if (e.key === 'Enter') { e.preventDefault(); const sel = $('#casePanel .item.sel'); if (!$('#casePanel').hidden && sel && $('#caseInput').value.trim()) { $('#casePanel').hidden = true; openCase(sel.dataset.open); } else openTyped(); }
  if (e.key === 'Escape') $('#casePanel').hidden = true;
  if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
    e.preventDefault(); const items = $$('#casePanel .item'); if (!items.length) return;
    let i = items.findIndex((x) => x.classList.contains('sel')); items[i]?.classList.remove('sel');
    i = Math.max(0, Math.min(items.length - 1, i + (e.key === 'ArrowDown' ? 1 : -1))); items[i].classList.add('sel'); items[i].scrollIntoView({ block: 'nearest' });
  }
});
$('#loadGeometry').onclick = () => S.case ? loadGeometry() : toast('Open a case first');
$$('#sliceAxis button').forEach((b) => b.onclick = () => { $$('#sliceAxis button').forEach((x) => x.classList.toggle('active', x === b)); S.sliceAxis = b.dataset.axis; updateSliceRange(); if (S.slice) showSlice(); });
$$('#sliceMode button').forEach((b) => b.onclick = () => { $$('#sliceMode button').forEach((x) => x.classList.toggle('active', x === b)); S.sliceMode = b.dataset.mode; if (S.slice) showSlice(); });
$('#slicePos').oninput = () => { $('#slicePosNum').value = +sliderPosition().toPrecision(6); };
$('#slicePos').onchange = () => { if (S.slice) showSlice(); };
$('#slicePosNum').onchange = () => {
  const s = $('#slicePos'), lo = +s.dataset.lo || 0, hi = +s.dataset.hi || 1, t = parseFloat($('#slicePosNum').value);
  if (Number.isFinite(t) && hi > lo) s.value = Math.round(1000 * Math.min(1, Math.max(0, (t - lo) / (hi - lo))));
  if (S.slice) showSlice();
};
$('#sliceNormal').onchange = () => { updateSliceRange(); if (S.slice) showSlice(); };
$('#sliceColour').onchange = () => { if (S.slice) showSlice(); };
$('#clipSurfaces').onchange = updateClipping;
// the picture style turned on or off: a slice in the default cell-type colours turns grey or back
window.addEventListener('picturestyle', () => { if (S.slice && $('#sliceColour').value === 'faces') showSlice(); });
$('#showSlice').onclick = showSlice; $('#hideSlice').onclick = hideSlice;
$('#runFilter').oninput = renderRunList; $('#compareRuns').onclick = compareRuns;
$('#aiToggle').onclick = () => $('#layout').classList.toggle('noai');
$('#themeToggle').onclick = () => {
  const r = document.documentElement; r.dataset.theme = r.dataset.theme === 'light' ? 'dark' : 'light';
  try { localStorage.setItem('mesherTheme', r.dataset.theme); } catch (e) {}
  applyTheme();
  for (const m of Object.values(MODES)) if (m.themeChanged) m.themeChanged();
};
$('#toggleEdges').onclick = () => {
  S.edgesOn = !S.edgesOn; $('#toggleEdges').classList.toggle('on', S.edgesOn);
  for (const p of [...S.patches.values(), ...S.geom.values()]) p.edges.visible = S.edgesOn && p.visible;
  for (const p of PREP.patches.values()) p.edges.visible = S.edgesOn && p.mesh.visible;
  if (S.slice) S.slice.edges.visible = S.edgesOn;
};
$('#toggleOrigin').onclick = () => { originAxes.visible = !originAxes.visible; $('#toggleOrigin').classList.toggle('on', originAxes.visible); };
$$('#viewToolbar [data-view]').forEach((b) => b.onclick = () => {
  const v = b.dataset.view;
  if (v === 'ticked') { if (S.mode === 'prep') prepFitTicked(); else fitPicked(); return; }
  fitView(v === 'reset' ? null : new THREE.Vector3(v === 'x' ? 1 : 0, v === 'y' ? 1 : 0, v === 'z' ? 1 : 0));
});
$('#screenshot').onclick = () => {
  // (in the Results tab: with the colour scale drawn in)
  const canvas = S.mode === 'results' && MODES.results && MODES.results.snapshot ? MODES.results.snapshot() : renderer.domElement;
  const a = document.createElement('a'); a.href = canvas.toDataURL('image/png'); a.download = (S.case ? rel(S.case).replace(/\//g, '_') : 'mesh') + '.png'; a.click(); };
$('#chatForm').onsubmit = (e) => { e.preventDefault(); const t = $('#chatInput').value; $('#chatInput').value = ''; sendChat(t); };
$('#chatInput').addEventListener('keydown', (e) => { if (e.key === 'Enter' && !e.shiftKey) { e.preventDefault(); $('#chatForm').requestSubmit(); } });

// right-click on a patch
const raycaster = new THREE.Raycaster(); const mouse = new THREE.Vector2();
renderer.domElement.addEventListener('contextmenu', (ev) => {
  ev.preventDefault();
  if (wallViews.active()) return;
  if (S.mode === 'prep') { prepContextMenu(ev); return; }
  if (S.mode && S.mode !== 'mesher') { if (MODES[S.mode] && MODES[S.mode].contextMenu) MODES[S.mode].contextMenu(ev); return; }
  const r = renderer.domElement.getBoundingClientRect();
  mouse.set(((ev.clientX - r.left) / r.width) * 2 - 1, -((ev.clientY - r.top) / r.height) * 2 + 1);
  raycaster.setFromCamera(mouse, camera);
  const pickable = [...S.patches.values(), ...S.geom.values()].filter((p) => p.mesh.visible).map((p) => p.mesh);
  if (S.slice) pickable.push(S.slice.mesh);
  const hit = raycaster.intersectObjects(pickable, false)[0];
  const menu = $('#ctxmenu'); const items = [];
  if (hit && hit.object.userData.kind !== 'slice') {
    const map = hit.object.userData.kind === 'patch' ? S.patches : S.geom; const p = map.get(hit.object.userData.name);
    const cov = map === S.patches ? coverageOf(p.name) : null;
    items.push(['title', `${p.name} · ${p.nFaces.toLocaleString()} faces${cov !== null ? ' · ' + cov.toFixed(1) + '% layers' : ''}`]);
    items.push(['Fit this patch to the view', () => fitView(null, false, p.mesh)]);
    items.push(['Isolate', () => isolate(map, p.name)], ['Hide', () => { p.visible = false; p.mesh.visible = false; p.edges.visible = false; map === S.patches ? renderPatchList() : renderGeomList(); syncTess(); }]);
    items.push(['Show all', () => showAll(map)]);
    items.push(['Opaque', () => { setOpacity(p, 1); renderPatchList(); }], ['50% transparent', () => { setOpacity(p, 0.5); renderPatchList(); }], ['85% transparent', () => { setOpacity(p, 0.15); renderPatchList(); }]);
    items.push([p.edges.visible ? 'Hide grid lines' : 'Show grid lines', () => { p.edges.visible = !p.edges.visible; }]);
    items.push(['Centre view here', () => flyTo(hit.point.toArray())], ...pivotItems(hit));
    if (map === S.geom) {
      const sz = S.sizes && S.sizes[p.name];
      items.push([`Target cell size…${sz ? ' (now ' + mm(sz.size) + ')' : ''}`, () => sizeDialog(p.name)]);
      items.push([S.tess.has(p.name) ? 'Update cell preview' : 'Preview cells on this patch (tessellate)', () => tessellate(p.name)]);
      if (S.tess.has(p.name)) items.push(['Clear cell preview', () => clearTess(p.name)]);
      if (S.tess.size > 1) items.push(['Clear all cell previews', () => [...S.tess.keys()].forEach(clearTess)]);
    }
    if (map === S.patches) items.push(['Layer settings for this patch…', () => { activateTab('settings'); toast('Use “per name” under Boundary layers → patchBoundaryLayers for ' + p.name); }]);
    items.push(['Ask the assistant about this patch', () => { $('#layout').classList.remove('noai'); $('#chatInput').value = `Tell me about patch ${p.name} in this case: layers, coverage and any quality problems near it.`; $('#chatInput').focus(); }]);
  } else if (hit) {
    items.push(['title', 'slice'], ['Hide slice', hideSlice], ['Centre view here', () => flyTo(hit.point.toArray())], ...pivotItems(hit));
  } else {
    items.push(['title', 'view'], ['Fit view', () => fitView()], ['Show all patches', () => showAll(S.patches)], ...pivotItems(null));
  }
  menu.innerHTML = items.map(([l], i) => l === 'title' ? `<div class="title">${esc(items[i][1])}</div>` : `<button data-i="${i}">${esc(l)}</button>`).join('');
  $$('button', menu).forEach((b) => b.onclick = () => { menu.hidden = true; items[+b.dataset.i][1](); });
  menu.style.left = Math.min(ev.clientX, window.innerWidth - 220) + 'px'; menu.style.top = Math.min(ev.clientY, window.innerHeight - 300) + 'px'; menu.hidden = false;
});
document.addEventListener('click', (e) => { if (!$('#ctxmenu').contains(e.target)) $('#ctxmenu').hidden = true; });

// ---- selected parts and the rotation point ----
// what a click in the view lands on, in any tab: the nearest solid surface, else a see-through one
function viewHit(ev) {
  if (S.mode === 'prep') return prepHit(ev);
  const r = renderer.domElement.getBoundingClientRect();
  mouse.set(((ev.clientX - r.left) / r.width) * 2 - 1, -((ev.clientY - r.top) / r.height) * 2 + 1);
  raycaster.setFromCamera(mouse, camera);
  const meshes = [];
  const add = (o) => { if (!o.visible) return; if (o.isMesh) meshes.push(o); o.children.forEach(add); };
  if (wallViews.active()) add(scene.getObjectByName('Wall inspection'));
  else for (const [k, g] of Object.entries(groups)) if (modeOfGroup(k) === S.mode && k !== 'markers' && k !== 'shapes') add(g);
  const opacity = (h) => [h.object.material].flat()[0].opacity;
  const cut = (h) => ([h.object.material].flat()[0].clippingPlanes || []).some((p) => p.distanceToPoint(h.point) < 0);
  const hits = raycaster.intersectObjects(meshes, false).filter((h) => !cut(h));
  return hits.find((h) => opacity(h) > 0.5) || hits[0] || null;
}
function showPicked() {
  const edge = new THREE.Color(themeColours().edge);
  for (const p of [...S.patches.values(), ...S.geom.values()]) {
    const on = PICKED.has(p); const m = p.mesh.material;
    if (m.emissive) m.emissive.set(on ? 0x3a6ea5 : 0x000000);
    if (on || p.edges.userData.picked) p.edges.material.color = on ? new THREE.Color(0xffd166) : edge;
    p.edges.userData.picked = on;
  }
  $$('#patchList .item, #geomList .item').forEach((d) => d.classList.toggle('sel', PICKED.has(d.shownPart)));
  viewDirty = true;
}
// select one part (a plain click), or add one or take it out (Ctrl, Shift or Cmd held); nothing: select none
function pickPart(p, add) {
  if (!add) { PICKED.clear(); if (p) PICKED.add(p); } else if (p && !PICKED.delete(p)) PICKED.add(p);
  showPicked();
}
function fitPicked() {
  const shown = [...PICKED].filter((p) => p.mesh.visible).map((p) => p.mesh);
  if (!shown.length) { toast(PICKED.size ? 'The selected parts are hidden' : 'Select a part first: click it in the view or on its name in the list (Ctrl+click for more than one)', 5000); return; }
  fitView(null, false, shown);
}
const pivotTexture = (() => {
  const c = document.createElement('canvas'); c.width = c.height = 64; const g = c.getContext('2d');
  for (const [width, colour] of [[12, '#101418'], [6, '#ffb852']]) {
    g.lineWidth = width; g.strokeStyle = colour; g.beginPath(); g.arc(32, 32, 20, 0, 2 * Math.PI); g.stroke();
    g.fillStyle = colour; g.beginPath(); g.arc(32, 32, width === 12 ? 8 : 5, 0, 2 * Math.PI); g.fill();
  }
  const t = new THREE.CanvasTexture(c); t.colorSpace = THREE.SRGBColorSpace; return t;
})();
function setPivot(point) {
  if (PIVOT.picking) $('#toast').hidden = true;        // its hint: done with
  PIVOT.at = point ? point.clone() : null; PIVOT.picking = false;
  for (const o of pivotMark.children) { o.geometry.dispose(); o.material.dispose(); }
  pivotMark.clear();
  if (PIVOT.at) {
    const m = new THREE.Points(new THREE.BufferGeometry().setFromPoints([PIVOT.at]), new THREE.PointsMaterial({
      map: pivotTexture, size: 22, sizeAttenuation: false, depthTest: false, depthWrite: false, transparent: true }));
    m.renderOrder = 55; pivotMark.add(m);
  }
  pivotButton(); viewDirty = true;
}
function pivotButton() {
  const b = $('#pickPivot'); b.classList.toggle('on', PIVOT.picking || !!PIVOT.at);
  b.textContent = PIVOT.at ? 'Rotation point ×' : 'Rotation point'; view.classList.toggle('picking', PIVOT.picking);
}
// one button: pick a point, then clear it (or stop picking)
$('#pickPivot').onclick = () => {
  if (PIVOT.at) { setPivot(null); return; }
  if (!PIVOT.picking && MEASURE.on) measureMode(false);
  PIVOT.picking = !PIVOT.picking; pivotButton();
  if (PIVOT.picking) toast('Click the point the view should turn about, e.g. the tip of the nose (Esc: stop)', 5000);
};
window.addEventListener('keydown', (ev) => { if (ev.key === 'Escape' && PIVOT.picking) { $('#toast').hidden = true; PIVOT.picking = false; pivotButton(); } });
const pivotItems = (hit) => [...(hit ? [['Rotate about this point', () => setPivot(hit.point)]] : []),
  ...(PIVOT.at ? [['Rotate about the middle of the view again', () => setPivot(null)]] : [])];
{
  const el = renderer.domElement; let down = null;
  // (capture: the drag of a refinement shape stops the event for the others)
  el.addEventListener('pointerdown', (ev) => { down = ev.button === 0 ? [ev.clientX, ev.clientY] : null; }, { capture: true });
  el.addEventListener('pointerup', (ev) => {
    const at = down; down = null; PIVOT.took = null;
    if (!at || ev.button !== 0 || Math.abs(ev.clientX - at[0]) + Math.abs(ev.clientY - at[1]) > 4) return;
    if (PIVOT.picking) { PIVOT.took = ev; const hit = viewHit(ev); if (hit) setPivot(hit.point); else toast('There is no surface at that point'); return; }
    if (S.mode !== 'mesher' || shapeDrag || wallViews.active()) return;
    const add = ev.ctrlKey || ev.shiftKey || ev.metaKey; const hit = viewHit(ev);
    const u = hit && hit.object.userData; const p = u && (u.kind === 'patch' ? S.patches.get(u.name) : u.kind === 'geom' ? S.geom.get(u.name) : null);
    if (p || (!hit && !add && PICKED.size)) pickPart(p, add);
  }, { capture: true });
}

// ------------------------------------------------------------ pre-processor --
// A second top-level mode beside the mesher: one working surface on the server
// (gui/prep.py), edited by operations, shown here per patch. Nothing is written
// until Export.
const PREP = { state: null, patches: new Map(), selected: new Set(), bounds: null };
groups.prep = new THREE.Group(); groups.prep.visible = false; scene.add(groups.prep);
// the enclosure being set up, drawn before it is added
groups.prepPreview = new THREE.Group(); groups.prepPreview.visible = false; scene.add(groups.prepPreview);
S.mode = 'mesher';

function setMode(mode) {
  wallViews.close();
  if (S.mode && S.mode !== mode && MODES[S.mode] && MODES[S.mode].leave) MODES[S.mode].leave();
  if (S.mode !== mode) setPivot(null);        // the next tab's model can have another size
  S.mode = mode;
  $('#fitTicked').textContent = mode === 'prep' ? 'Fit ticked' : 'Fit selected';
  $$('#modeTabs button').forEach((b) => b.classList.toggle('active', b.dataset.mode === mode));
  // every mode but the mesher replaces the mesher's side tabs with its own panel
  $('#layout').classList.toggle('prep', mode !== 'mesher');
  document.body.classList.toggle('prep', mode === 'prep');
  document.body.classList.toggle('flow', mode === 'solve' || mode === 'results');
  document.body.classList.toggle('results', mode === 'results');
  if (mode !== 'solve') logPlace(mode);        // (the Simulation page says itself which of its two views is shown)
  $('#prepPanel').hidden = mode !== 'prep'; $('#solvePanel').hidden = mode !== 'solve'; $('#resultsPanel').hidden = mode !== 'results';
  for (const k of Object.keys(groups)) groups[k].visible = modeOfGroup(k) === mode;
  $('#legend').hidden = mode !== 'mesher' || !S.slice;
  renderRunButton();
  if (mode === 'prep') refreshPrep(true);
  else if (MODES[mode]) MODES[mode].enter();
  else if (mode === 'solve' || mode === 'results') $(mode === 'solve' ? '#solvePanel' : '#resultsPanel').innerHTML = '<p class="bad small">This tab did not load (' + esc(S.modeError || 'still loading') + '). Reload the page.</p>';
  else fitView();
}
$$('#modeTabs button').forEach((b) => b.onclick = () => setMode(b.dataset.mode));
$('#nextStep').onclick = () => setMode('solve');

function prepFit() { fitView(); }
// the ticked patches fill the view (the direction of view stays)
function prepFitTicked() {
  if (![...PREP.selected].some((n) => PREP.patches.get(n) && PREP.patches.get(n).mesh.visible)) { toast('Tick a patch first (click it, or tick it in the list)'); return; }
  fitView(null, true);
}
async function loadPrepGeometry(fit) {
  const d = await api('prep/geometry');
  groups.prep.clear(); PREP.patches.clear(); measureClear();
  const edge = new THREE.Color(themeColours().edge);
  const hasWalls = d.patches.some((p) => p.type === 'wall');
  d.patches.forEach((p, i) => {
    const colour = patchColour(i + 5); const s = buildSurface(p, colour);
    s.mesh.userData = { kind: 'prep', name: p.name };
    s.edges.material.color = edge;
    // open the view on the walls: inlets, outlets and far fields start see-through
    // (their outline stays clear when they are a few big faces, like a far-field box)
    if (hasWalls && p.type !== 'wall') { s.mesh.material.opacity = 0.15; s.mesh.material.depthWrite = false; s.edges.material.opacity = p.nFaces < 5000 ? 0.7 : 0.1; }
    s.mesh.userData.opacity = s.mesh.material.opacity; s.edges.userData.opacity = s.edges.material.opacity;
    groups.prep.add(s.mesh); groups.prep.add(s.edges);
    PREP.patches.set(p.name, { mesh: s.mesh, edges: s.edges, colour, name: p.name, type: p.type, nFaces: p.nFaces });
  });
  for (const n of [...PREP.selected]) if (!PREP.patches.has(n)) PREP.selected.delete(n);
  PREP.bounds = d.bounds; prepHighlight();
  prepPreview();
  if (fit) prepFit();
}
// ticked patches glow, show a bright outline, and a see-through one turns half solid
function updateFeatureForm() {
  const op = $('#prepFeatureOp').value;
  const gap = op === 'close_gap';
  const corner = op === 'fill_corner';
  const heal = op === 'remove_and_heal' || gap;
  const blend = op === 'blend';
  const names = [...PREP.selected];
  $('#prepFeatureSizeRow').hidden = heal && !gap;
  $('#prepFeatureSizeLabel').textContent = gap ? 'Gap up to' : blend || corner ? 'Radius' : 'Setback';
  $('#prepFeatureSize').placeholder = gap ? 'automatic' : 'model units';
  $('#prepFeatureSegmentsRow').hidden = !blend;
  $('#prepFeatureAngleRow').hidden = !corner;
  let suggested = op;
  for (let i = 2; PREP.patches.has(suggested); i++) suggested = op + '_' + i;
  $('#prepFeatureName').placeholder = gap ? 'The patches of the walls carried on' : corner ? 'Each side keeps its wall\'s patch' : heal ? 'Automatic adjoining patch' : suggested;
  $('#prepFeatureHint').textContent = gap
    ? 'For a thin slit between an overhanging part and the surface under it (a blade over its hub). Tick the faces of the slit that belong to the overhanging part: its underside, and the wall at the back of the slit. They are removed and the walls that ended at them are carried on to the surface below, which keeps its shape. Several slits can be ticked at once. The surface below must be a patch of its own, apart from those walls. Gap up to: the largest distance to bridge; leave it empty to take three times the height found.'
    : corner
    ? 'For a narrow corner between two walls that lean towards each other (the front of a blade over its hub), where the space runs out too thin for cells and layers. Tick the walls on both sides; several corners can be done at once (all blades and the hub). A ball of this radius is rolled along the corner and what it cannot reach becomes solid: a smooth rounding that runs out into both walls. Only the stretches where the walls are closer than the angle are filled, and the filling fades out at their ends. Take a radius larger than the thickness of the boundary layers.'
    : heal
    ? 'Select one connected feature in Patches. A rim in one plane is closed by a flat face; two rims (a gap in a shaft with its two side walls and the thin part between them, a groove) are joined by a band, which makes the part solid. Leave the result patch blank to use the neighbour sharing the most rim length.'
    : 'Select two flat patches in Patches that share a straight, convex edge. Enter the ' + (blend ? 'radius' : 'distance along each face') + ' in model units.';
  $('#prepFeatureSelection').textContent = names.length ? 'Selected · ' + names.join(', ') : 'No patches selected';
  const segments = $('#prepFeatureSegments').valueAsNumber;
  const btn = $('#prepFeatureApply');
  btn.disabled = !PREP.state?.loaded || (heal ? !names.length : (corner ? !names.length : names.length !== 2) || !($('#prepFeatureSize').valueAsNumber > 0))
    || (corner && !($('#prepFeatureAngle').valueAsNumber >= 10 && $('#prepFeatureAngle').valueAsNumber <= 150))
    || (blend && !(Number.isInteger(segments) && segments >= 2 && segments <= 32));
  btn.textContent = gap ? 'Close gap' : corner ? 'Fill corner' : heal ? 'Remove and heal' : 'Apply ' + op;
}

function prepHighlight() {
  updateFeatureForm();
  const edge = themeColours().edge;
  for (const p of PREP.patches.values()) {
    const on = PREP.selected.has(p.name);
    p.mesh.material.emissive = new THREE.Color(on ? 0x3a6ea5 : 0x000000);
    p.mesh.material.opacity = on ? Math.max(p.mesh.userData.opacity, 0.55) : p.mesh.userData.opacity;
    p.edges.material.color = new THREE.Color(on ? 0xffd166 : edge);
    p.edges.material.opacity = on ? 1 : p.edges.userData.opacity;
  }
}
async function refreshPrep(geometry) {
  try {
    PREP.state = await api('prep/state');
    // a server started before the pre-processor was added answers with something else
    if (!PREP.state || PREP.state.loaded === undefined) throw new Error('unknown endpoint');
    if (geometry && PREP.state.loaded) await loadPrepGeometry(true);
    renderPrep();
  } catch (e) { toast('Pre-processor: ' + prepServerHint('unknown endpoint'), 9000); }   // the state request cannot fail on a current server
}
// "unknown endpoint" means the running GUI server is older than this page
function prepServerHint(msg) {
  return String(msg).includes('unknown endpoint')
    ? 'the GUI server is older than this page. Stop it and start gui/run_gui.sh again.' : msg;
}
function prepNumbers(text, n) {
  const v = String(text || '').split(' ').join(',').split(',').filter((x) => x.trim() !== '').map(Number);
  if (v.length !== n || v.some((x) => !Number.isFinite(x))) throw new Error('give ' + n + ' numbers separated by spaces');
  return v;
}
// the centre of the open geometry's bounding box (4 significant figures of its size), or null
function prepCentre() {
  const st = PREP.state; if (!st || !st.loaded || !st.bounds) return null;
  const lo = st.bounds[0], hi = st.bounds[1];
  const size = Math.max(...[0, 1, 2].map((i) => Math.abs(hi[i] - lo[i]))) || 1;
  const step = Math.pow(10, Math.floor(Math.log10(size)) - 3);
  return [0, 1, 2].map((i) => Number((Math.round((lo[i] + hi[i]) / 2 / step) * step).toPrecision(12)));
}
// a length for reading: five figures
const fmtLen = (x) => String(Number(x.toPrecision(5)));
function prepSizeText() {
  const st = PREP.state; if (!st || !st.loaded || !st.bounds) return '';
  return [0, 1, 2].map((i) => fmtLen(st.bounds[1][i] - st.bounds[0][i])).join(' × ');
}
// ---- measuring in the pre-processor: a two-point ruler, and the box round the ticked patches ----
const MEASURE = { on: false, pts: [] };
function measureMark(o) { o.material.depthTest = false; o.material.transparent = true; o.renderOrder = 60; measureGroup.add(o); return o; }
function measureWipe() { for (const o of measureGroup.children) { o.geometry.dispose(); o.material.dispose(); } measureGroup.clear(); }
function measureClear() { measureWipe(); MEASURE.pts = []; $('#measureBox').hidden = true; }
function measureSay(html) { $('#measureText').innerHTML = html; $('#measureBox').hidden = false; }
const measXYZ = (p) => [p.x, p.y, p.z].map(fmtLen).join('  ');
function measureClick(point) {
  if (MEASURE.pts.length !== 1) MEASURE.pts = [];
  MEASURE.pts.push(point.clone());
  measureWipe();
  const g = () => new THREE.BufferGeometry().setFromPoints(MEASURE.pts);
  measureMark(new THREE.Points(g(), new THREE.PointsMaterial({ color: 0xffd040, size: 9, sizeAttenuation: false })));
  const [a, b] = MEASURE.pts;
  if (!b) { measureSay('First point <span class="muted">x y z</span> ' + measXYZ(a) + '<br><span class="muted">Click the second point.</span>'); return; }
  measureMark(new THREE.Line(g(), new THREE.LineBasicMaterial({ color: 0xffd040 })));
  const d = b.clone().sub(a);
  measureSay('Distance <b>' + fmtLen(d.length()) + '</b> <span class="muted">model units</span><br>'
    + '<span class="muted">along x y z</span> ' + [d.x, d.y, d.z].map((x) => fmtLen(Math.abs(x))).join('  ') + '<br>'
    + '<span class="muted">from</span> ' + measXYZ(a) + '<br><span class="muted">to</span> ' + measXYZ(b));
}
// the box round the ticked patches (or round everything shown, with nothing ticked)
function measureBounds(names) {
  const ps = (names && names.length ? names.map((n) => PREP.patches.get(n)) : [...PREP.patches.values()]).filter((p) => p && p.mesh.visible);
  if (!ps.length) { toast('Nothing to measure'); return; }
  const box = new THREE.Box3(); for (const p of ps) box.expandByObject(p.mesh);
  MEASURE.pts = []; measureWipe();
  measureMark(new THREE.Box3Helper(box, 0xffd040));
  const d = box.getSize(new THREE.Vector3());
  measureSay('Size of ' + (names && names.length ? (ps.length === 1 ? esc(ps[0].name) : 'the ' + ps.length + ' ticked patches') : 'everything shown')
    + '<br><b>' + [d.x, d.y, d.z].map(fmtLen).join(' × ') + '</b> <span class="muted">along x, y, z, model units</span><br>'
    + '<span class="muted">from</span> ' + measXYZ(box.min) + '<br><span class="muted">to</span> ' + measXYZ(box.max)
    + '<br><span class="muted">corner to corner</span> ' + fmtLen(d.length()));
}
function measureMode(on) {
  MEASURE.on = on; $('#toggleMeasure').classList.toggle('on', on); view.classList.toggle('measuring', on);
  if (on) { MEASURE.pts = []; measureSay('<span class="muted">Ruler: click two points on the surface. Esc ends it.</span>'); }
}
$('#toggleMeasure').onclick = () => measureMode(!MEASURE.on);
$('#measureClose').onclick = () => { measureClear(); measureMode(false); };
window.addEventListener('keydown', (ev) => { if (ev.key === 'Escape' && MEASURE.on) { measureClear(); measureMode(false); } });
function renderPrep() {
  $('#prepSizeNow').textContent = PREP.state && PREP.state.loaded ? 'Size now: ' + prepSizeText() + ' (read as metres by the mesher)' : '';
  updateFeatureForm();
  const ctr = prepCentre();
  $('#prepRotOrigin').placeholder = ctr ? ctr.join(' ') + ' (the centre)' : 'x y z (empty: the geometry centre)';
  $('#prepAddRow').hidden = !(PREP.state && PREP.state.loaded);
  const st = PREP.state || { loaded: false, history: [] };
  $('#prepUndo').disabled = !st.canUndo;
  const hist = $('#prepHistory'); hist.innerHTML = '';
  for (const h of st.history || []) { const li = document.createElement('li'); li.textContent = h; hist.appendChild(li); }
  hist.scrollTop = 1e9;
  const list = $('#prepPatches');
  if (!st.loaded) {
    $('#prepInfo').textContent = 'No geometry open.'; $('#prepChecks').textContent = '';
    list.innerHTML = '<p class="muted small">Open a geometry to see its patches.</p>';
    return;
  }
  const lo = st.bounds[0], hi = st.bounds[1];
  const size = [0, 1, 2].map((i) => fmt(hi[i] - lo[i], 4)).join(' × ');
  $('#prepInfo').textContent = st.triangles.toLocaleString() + ' triangles, ' + st.patches.length + ' patches, size ' + size;
  const c = st.checks; const folded = c.foldedTriangles || 0;
  const bad = c.openEdges + c.nonManifoldEdges + c.degenerateTriangles + c.duplicateTriangles;
  const foldText = folded ? folded + ' triangles folded back onto their neighbour: the surface doubles back on itself there, which the mesher may follow wrongly (a sharp edge is not counted).' : '';
  $('#prepChecks').textContent = bad === 0 ? (folded ? 'Closed, but ' + foldText : 'Closed and clean: no open or non-manifold edges, no folded triangles.')
    : c.openEdges + ' open edges, ' + c.nonManifoldEdges + ' non-manifold edges, ' + c.degenerateTriangles + ' collapsed and ' + c.duplicateTriangles + ' repeated triangles.' + (folded ? ' ' + foldText : '');
  $('#prepChecks').className = 'small ' + (bad + folded === 0 ? 'good' : 'warnc');
  list.innerHTML = '';
  for (const p of st.patches) {
    const obj = PREP.patches.get(p.name);
    const row = document.createElement('div'); row.className = 'item' + (PREP.selected.has(p.name) ? ' sel' : '');
    const cb = document.createElement('input'); cb.type = 'checkbox'; cb.checked = PREP.selected.has(p.name);
    cb.onchange = () => { if (cb.checked) PREP.selected.add(p.name); else PREP.selected.delete(p.name); row.classList.toggle('sel', cb.checked); prepHighlight(); };
    const sw = document.createElement('span'); sw.className = 'swatch'; sw.style.background = obj ? '#' + obj.colour.getHexString() : 'transparent';
    const nm = document.createElement('span'); nm.className = 'name'; nm.textContent = p.name; nm.title = p.name + ': ' + p.triangles.toLocaleString() + ' triangles, area ' + fmt(p.area, 4);
    nm.onclick = () => { cb.checked = !cb.checked; cb.onchange(); };
    const ty = document.createElement('select');
    for (const t of st.types) { const o = document.createElement('option'); o.value = t; o.textContent = t; ty.appendChild(o); }
    ty.value = p.type; ty.title = 'Patch type written to the case';
    ty.onchange = () => prepOp('set_type', { patch: p.name, type: ty.value });
    const eye = document.createElement('button'); eye.className = 'btn ghost small'; eye.textContent = obj && !obj.mesh.visible ? 'show' : 'hide'; eye.title = 'Show or hide this patch in the view';
    eye.onclick = () => { if (!obj) return; obj.mesh.visible = !obj.mesh.visible; obj.edges.visible = obj.mesh.visible && S.edgesOn; eye.textContent = obj.mesh.visible ? 'hide' : 'show'; };
    const n = document.createElement('span'); n.className = 'muted small'; n.textContent = p.triangles.toLocaleString();
    nm.ondblclick = () => prepRenamePatch(p);
    const pen = document.createElement('button'); pen.className = 'btn ghost small rename'; pen.textContent = 'rename'; pen.title = 'Give this patch another name';
    pen.onclick = () => prepRenamePatch(p);
    n.className = 'muted small count';
    row.appendChild(cb); row.appendChild(sw); row.appendChild(nm); row.appendChild(pen); row.appendChild(n); row.appendChild(ty); row.appendChild(eye);
    list.appendChild(row);
  }
  // the two bodies of unite / subtract / intersect: patches that are gone are dropped
  const have = new Set(st.patches.map((p) => p.name));
  for (const k of ['boolA', 'boolB']) PREP[k] = (PREP[k] || []).filter((x) => have.has(x));
  $('#prepBoolAText').textContent = PREP.boolA.length ? PREP.boolA.join(', ') : 'not set';
  $('#prepBoolBText').textContent = PREP.boolB.length ? PREP.boolB.join(', ') : 'not set';
}
// one operation on the working surface; throws on an error
async function prepOpRaw(op, args, fit) {
  busy(true, 'Working…');
  try {
    const st = await post('prep/op', { op, args });
    PREP.state = st;
    await loadPrepGeometry(!!fit);
    renderPrep(); toast(st.done);
  } finally { busy(false); }
}
async function prepOp(op, args, fit) {
  try { await prepOpRaw(op, args, fit); } catch (e) { toast('Error: ' + e.message, 6000); console.error(e); }
}
async function prepOpen(body) {
  await guarded(async () => {
    try { PREP.state = await post('prep/open', body); } catch (e) { throw new Error(prepServerHint(e.message)); }
    PREP.selected.clear();
    await loadPrepGeometry(true); renderPrep();
    const src = PREP.state.source || ''; const base = src.split('/').pop().split('.')[0];
    if (!$('#prepExpName').value) $('#prepExpName').value = base;
    // the project folder: where the geometry was opened from (a file sent from this PC, or a case's surface, has none)
    const dir = src.includes('/') ? src.slice(0, src.lastIndexOf('/')) : '';
    const own = body.path && dir && !/\/(\.uploads|\.preprocess|constant\/triSurface)(\/|$)/.test(dir + '/') ? dir : '';
    if (own) S.workFolder = own;
    $('#prepExpFolder').value = own || S.workFolder || '';
    prepExpWhere();
    prepSuggestEnclosure(true);
  }, 'Reading geometry…');
}
function prepSelected(min, max) {
  const names = [...PREP.selected];
  if (names.length < min || (max && names.length > max)) throw new Error(max === 1 ? 'tick exactly one patch' : 'tick at least ' + min + ' patch' + (min > 1 ? 'es' : ''));
  return names;
}
function prepTry(fn) { return async () => { try { await fn(); } catch (e) { toast(e.message, 5000); } }; }
function prepSuggestEnclosure(pickShape) {
  const st = PREP.state; if (!st || !st.loaded) return;
  // the body: every patch that is not a flow boundary
  const box = new THREE.Box3();
  for (const p of PREP.patches.values()) if (p.type === 'wall') box.expandByObject(p.mesh);
  if (box.isEmpty()) box.expandByObject(groups.prep);
  if (pickShape) {
    // a wing section to be cut into a slab: a thin section across y, extruded along z (at least half a chord) and
    // capped by a tip patch, as the NACA airfoil maker makes it -> a disk whose flat faces cut the slab (G25: a box
    // was suggested for the NACA wing of the production study). A finite wing in a sphere has the same box: pick
    // the sphere by hand for it.
    const sz = box.getSize(new THREE.Vector3());
    const tip = [...PREP.patches.keys()].some((n) => /tip/i.test(n));
    if (sz.x > 0 && sz.y < 0.3 * sz.x && sz.z >= 0.5 * sz.x && tip) $('#prepEncShape').value = 'disk';
  }
  const shape = $('#prepEncShape').value; const f = +$('#prepEncFactor').value || 5;
  const c = box.getCenter(new THREE.Vector3()); const L = box.getSize(new THREE.Vector3()).length();
  const r3 = (v) => v.map((x) => Number(x.toPrecision(4))).join(' ');
  $('#prepEncRRow').hidden = shape === 'box'; $('#prepEncFacesRow').hidden = shape === 'sphere';
  if (shape === 'box') {
    $('#prepEncL1').textContent = 'min x y z'; $('#prepEncL2').textContent = 'max x y z'; $('#prepEncL2').parentElement.hidden = false;
    $('#prepEncA').value = r3([c.x - f * L, c.y - f * L, c.z - f * L]); $('#prepEncB').value = r3([c.x + 2 * f * L, c.y + f * L, c.z + f * L]);
    $('#prepEncEndNames').value = 'xMin xMax yMin yMax zMin zMax';
  } else if (shape === 'sphere') {
    $('#prepEncL1').textContent = 'centre x y z'; $('#prepEncL2').parentElement.hidden = true;
    $('#prepEncA').value = r3([c.x, c.y, c.z]); $('#prepEncR').value = Number((f * L).toPrecision(4));
  } else if (shape === 'disk') {
    // a wing section along z: the disk's radius in chords (the body's length along x), its flat faces a slab of
    // a tenth of the chord about z = 0 (both faces must lie within the wing's span: it is cut off there)
    const s = box.getSize(new THREE.Vector3()); const chord = s.x || L; const t = Number((0.1 * chord).toPrecision(3));
    $('#prepEncL1').textContent = 'side 1 centre'; $('#prepEncL2').textContent = 'side 2 centre'; $('#prepEncL2').parentElement.hidden = false;
    $('#prepEncA').value = r3([c.x, c.y, -t / 2]); $('#prepEncB').value = r3([c.x, c.y, t / 2]); $('#prepEncR').value = Number((f * chord).toPrecision(4));
    $('#prepEncEndNames').value = 'side1 side2'; $('#prepEncFaces').checked = true; $('#prepEncEndsRow').hidden = false;
    $('#prepEncType').value = 'patch'; if (s.z > t) $('#prepEncCut').checked = true;
  } else {
    $('#prepEncL1').textContent = 'end 1 x y z'; $('#prepEncL2').textContent = 'end 2 x y z'; $('#prepEncL2').parentElement.hidden = false;
    $('#prepEncA').value = r3([c.x - f * L, c.y, c.z]); $('#prepEncB').value = r3([c.x + 2 * f * L, c.y, c.z]); $('#prepEncR').value = Number((f * L).toPrecision(4));
    $('#prepEncEndNames').value = 'end1 end2';
  }
  prepPreview();
}
function prepContextMenu(ev, front) {
  const hit = prepHit(ev, front);
  const through = front ? null : prepHit(ev, true);     // a see-through patch in front of the one hit
  const menu = $('#ctxmenu'); const items = [];
  if (hit) {
    const p = PREP.patches.get(hit.object.userData.name);
    // right-click on a patch that is not ticked: it becomes the ticked one (Ctrl keeps the others)
    if (!PREP.selected.has(p.name)) prepSelect(p.name, ev.ctrlKey || ev.shiftKey || ev.metaKey);
    const ticked = [...PREP.selected];
    items.push(['title', p.name + ' · ' + p.type + ' · ' + p.nFaces.toLocaleString() + ' triangles']);
    if (through && through.object !== hit.object)
      items.push(['Pick ' + through.object.userData.name + ' (in front) instead', () => prepContextMenu(ev, true)]);
    if (ticked.length === 2) {
      items.push(['Chamfer shared edge…', () => openFeatureForm('chamfer')], ['Blend shared edge…', () => openFeatureForm('blend')]);
    }
    items.push([ticked.length > 1 ? 'Fit the ' + ticked.length + ' ticked patches to the view' : 'Fit this patch to the view', () => prepFitTicked()]);
    items.push([ticked.length > 1 ? 'Measure the ' + ticked.length + ' ticked patches (size of the box round them)' : 'Measure this patch (size of the box round it)', () => measureBounds(ticked)]);
    items.push(['Ruler: distance between two points…', () => measureMode(true)], ...pivotItems(hit));
    items.push(['Remove and heal…', () => openFeatureForm('remove_and_heal')]);
    items.push(['Close gap (carry the walls on to the face below)…', () => openFeatureForm('close_gap')]);
    items.push(['Fill a narrow corner between the ticked walls…', () => openFeatureForm('fill_corner')]);
    if (ticked.length > 1) items.push(['Merge the ' + ticked.length + ' ticked patches…', () => prepMergePatches(ticked, p.name)]);
    items.push(['Split off the face under the cursor and name it…', () => prepNameFace(p, hit.faceIndex)]);
    items.push(['Rename the whole patch…', () => prepRenamePatch(p)]);
    items.push(['Split into faces (at sharp edges)', () => prepOp('split_by_angle', { patch: p.name, angle: +$('#prepAngle').value || 30 })]);
    items.push(['Split off the part inside a cylinder or ring…', () => prepSplitRegion(p)]);
    items.push(['Split off the thin part…', () => prepSplitThin(p)]);
    if (MODES.outline) items.push(['Cut along a line…', () => MODES.outline.splitPlane(p)]);
    items.push(['Hide', () => { p.mesh.visible = false; p.edges.visible = false; renderPrep(); }]);
    items.push(['Flip normals', () => prepOp('flip_patch', { patch: p.name })]);
    items.push(['Delete patch (leave open)', async () => { if (await ask('Delete patch ' + p.name + ' and leave an opening?', 'Delete')) prepOp('delete_patch', { patch: p.name }); }]);
  } else {
    items.push(['title', 'view'], ['Fit view', () => prepFit()], ...pivotItems(null));
    items.push(['Measure everything shown (size of the box round it)', () => measureBounds(null)]);
    if (PREP.selected.size) items.push(['Fit the ticked patches to the view', () => prepFitTicked()]);
    items.push(['Show all patches', () => { for (const p of PREP.patches.values()) { p.mesh.visible = true; p.edges.visible = S.edgesOn; } renderPrep(); }]);
    if (PREP.selected.size > 1) { const ticked = [...PREP.selected]; items.push(['Merge the ' + ticked.length + ' ticked patches…', () => prepMergePatches(ticked, ticked[0])]); }
  }
  menu.innerHTML = items.map(([l], i) => l === 'title' ? `<div class="title">${esc(items[i][1])}</div>` : `<button data-i="${i}">${esc(l)}</button>`).join('');
  $$('button', menu).forEach((b) => b.onclick = () => { menu.hidden = true; items[+b.dataset.i][1](); });
  menu.hidden = false;
  menu.style.left = Math.max(0, Math.min(ev.clientX, window.innerWidth - menu.offsetWidth)) + 'px';
  menu.style.top = Math.max(0, Math.min(ev.clientY, window.innerHeight - menu.offsetHeight)) + 'px';
}
function openFeatureForm(op) {
  $('#prepFeatureGroup').open = true;
  $('#prepFeatureOp').value = op;
  updateFeatureForm();
  $('#prepFeatureGroup').scrollIntoView({ block: 'nearest' });
  $(op === 'remove_and_heal' || op === 'close_gap' ? '#prepFeatureName' : '#prepFeatureSize').focus();
}
// left click in the view: with Pick on, the clicked face's smooth region moves to patch Name
let prepDown = null;
renderer.domElement.addEventListener('pointerdown', (ev) => { prepDown = ev.button === 0 ? [ev.clientX, ev.clientY] : null; });
// what a click in the view lands on: the nearest solid patch if there is one,
// so a see-through far field does not get in the way of the body inside it
function prepHit(ev, all) {
  const r = renderer.domElement.getBoundingClientRect();
  mouse.set(((ev.clientX - r.left) / r.width) * 2 - 1, -((ev.clientY - r.top) / r.height) * 2 + 1);
  raycaster.setFromCamera(mouse, camera);
  const meshes = [...PREP.patches.values()].filter((p) => p.mesh.visible).map((p) => p.mesh);
  const hits = raycaster.intersectObjects(meshes, false);
  const hit = hits.find((h) => h.object.userData.opacity > 0.5) || hits[0] || null;
  // a see-through patch the ray went through before reaching the solid one
  if (hit && hits[0] !== hit && all) return hits[0];
  return hit;
}
// select one patch (plain click) or add / remove one (Ctrl, Shift or Cmd held)
function prepSelect(name, add) {
  if (add) { prepToggle(name); return; }
  PREP.selected.clear(); if (name) PREP.selected.add(name);
  prepHighlight(); renderPrep();
}
// the patch type a name suggests (same rule as the server)
function prepGuessType(name) {
  const n = name.toLowerCase();
  if (/inlet|outlet|farfield|far_field|freestream|atmosphere|opening|open/.test(n)) return 'patch';
  if (n.includes('symm')) return 'symmetryPlane';
  if (n.includes('period') || n.includes('cyclic')) return 'patch';
  return 'wall';
}
// ask for a patch name and type; apply(name, type) runs on OK and may throw (the dialog stays open)
function prepNameDialog(title, note, initial, type, apply) {
  const types = (PREP.state && PREP.state.types) || ['wall', 'patch'];
  const names = PREP.state ? PREP.state.patches.map((p) => p.name) : [];
  modal(`<h3>${esc(title)}</h3><p class="small muted">${esc(note)}</p>
    <div class="row"><label>Name</label><input id="prepDlgName" class="wide" spellcheck="false" list="prepDlgNames" value="${esc(initial || '')}"></div>
    <datalist id="prepDlgNames">${names.map((n) => `<option value="${esc(n)}">`).join('')}</datalist>
    <div class="row"><label>Type</label><select id="prepDlgType">${types.map((t) => `<option${t === type ? ' selected' : ''}>${esc(t)}</option>`).join('')}</select>
      </div>
    <p class="small muted">Inlets, outlets and far fields are type patch. symmetryPlane is for one flat face; a symmetry patch made of several faces (the four sides of a box) needs type symmetry.</p>`,
  [['OK', async () => {
    const name = $('#prepDlgName').value.trim();
    if (!name) throw new Error('type a name');
    await apply(name, $('#prepDlgType').value);
  }], ['Cancel']]);
  const inp = $('#prepDlgName'), sel = $('#prepDlgType'); let chosen = false;
  sel.onchange = () => { chosen = true; };
  // the type follows the name as it is typed, until a type is chosen by hand
  inp.oninput = () => { if (!chosen && inp.value.trim()) sel.value = prepGuessType(inp.value); };
  inp.onkeydown = (ev) => { if (ev.key === 'Enter') { ev.preventDefault(); $('#modalButtons').firstElementChild.click(); } };
  inp.focus(); inp.select();
}
// the triangles of a patch inside a cylinder (or the ring between two radii) become a patch of their own:
// a refinement on part of a surface only (the tips of the blades), exported alone as a refinement surface
function prepSplitRegion(p) {
  const b = (PREP.state && PREP.state.bounds) || [[0, 0, 0], [1, 1, 1]];
  modal(`<h3>Split off part of ${esc(p.name)}</h3><p class="small muted">The triangles of ${esc(p.name)} whose centres lie inside the cylinder from the first axis point to the second (or, with an inner radius, inside the ring between the two radii) become a patch of their own. Its edge follows the triangles. For a refinement on part of a surface only: delete the other patches, export this one alone as the refinement surface (Settings, Refinement, surfaceMeshRefinement), then Undo.</p>
    <div class="row"><label>Axis point 1</label><input id="prepRegA" class="wide" spellcheck="false" value="${b[0][0].toPrecision(4)} 0 0"></div>
    <div class="row"><label>Axis point 2</label><input id="prepRegB" class="wide" spellcheck="false" value="${b[1][0].toPrecision(4)} 0 0"></div>
    <div class="row"><label>Outer radius</label><input id="prepRegR" type="number" step="any" style="width:110px"></div>
    <div class="row"><label>Inner radius</label><input id="prepRegRi" type="number" step="any" style="width:110px" value="0"> <span class="small muted">0: a full cylinder</span></div>
    <div class="row"><label>New patch</label><input id="prepRegName" class="wide" spellcheck="false" value="${esc(p.name)}_region"></div>`,
  [['Split', async () => {
    const name = $('#prepRegName').value.trim();
    if (!name) throw new Error('type a name for the new patch');
    await prepOpRaw('split_in_region', { patch: p.name, p0: prepNumbers($('#prepRegA').value, 3), p1: prepNumbers($('#prepRegB').value, 3),
      radius: +$('#prepRegR').value, inner_radius: +$('#prepRegRi').value || 0, name });
    PREP.selected.clear(); if (PREP.patches.has(name)) PREP.selected.add(name); prepHighlight(); renderPrep();
  }], ['Cancel']]);
  $('#prepRegR').focus();
}
// the thin part of a patch (the front and rear edges of a blade or wing) as a patch of its own
function prepSplitThin(p) {
  modal(`<h3>Split off the thin part of ${esc(p.name)}</h3><p class="small muted">Where ${esc(p.name)} is thinner than this, or faces another wall across less than this, its triangles become a patch of their own: the front and rear edges of a blade or wing, for instance. Give that patch cells of half the thickness or less (Setup, cell sizes).</p>
    <div class="row"><label>Thinner than</label><input id="prepThinT" type="number" step="any" min="0" style="width:110px"> <span class="small muted">in the units of the geometry</span></div>
    <div class="row"><label>New patch</label><input id="prepThinName" class="wide" spellcheck="false" value="${esc(p.name)}_edges"></div>`,
  [['Split', async () => {
    const name = $('#prepThinName').value.trim(), t = +$('#prepThinT').value;
    if (!name) throw new Error('type a name for the new patch');
    if (!(t > 0)) throw new Error('type a thickness above 0');
    await prepOpRaw('split_thin', { patch: p.name, thickness: t, name });
    PREP.selected.clear(); if (PREP.patches.has(name)) PREP.selected.add(name); prepHighlight(); renderPrep();
  }], ['Cancel']]);
  $('#prepThinT').focus();
}
// name the face under the cursor: its smooth region becomes patch 'name' (joining it if it exists)
function prepNameFace(p, triangle) {
  prepNameDialog('Split off this face and name it', 'The face under the cursor (bounded by edges sharper than the edge angle) becomes its own patch. '
    + 'Give the name of an existing patch to add the face to it - for example name four sides of a box symmetry one after another.',
  '', 'patch', async (name, type) => {
    const exists = PREP.patches.has(name);
    await prepOpRaw('assign_region', { patch: p.name, triangle, name, angle: +$('#prepAngle').value || 30, type: exists ? null : type });
    PREP.selected.clear(); if (PREP.patches.has(name)) PREP.selected.add(name); prepHighlight(); renderPrep();
  });
  $('#prepDlgType').value = 'patch';
}
function prepRenamePatch(p) {
  prepNameDialog('Rename ' + p.name, 'The whole patch gets the new name and type.', p.name, p.type, async (name, type) => {
    if (name !== p.name) await prepOpRaw('rename_patch', { patch: p.name, name });
    if (type !== p.type) await prepOpRaw('set_type', { patch: name, type });
    PREP.selected.clear(); PREP.selected.add(name); prepHighlight(); renderPrep();
  });
}
function prepMergePatches(names, suggested) {
  const first = PREP.patches.get(suggested) || PREP.patches.get(names[0]);
  prepNameDialog('Merge ' + names.length + ' patches', names.join(', ') + ' become one patch with this name and type.', first.name, first.type, async (name, type) => {
    await prepOpRaw('merge_patches', { patches: names, name });
    const merged = PREP.state.patches.find((q) => q.name === name);
    if (merged && merged.type !== type) await prepOpRaw('set_type', { patch: name, type });
    PREP.selected.clear(); PREP.selected.add(name); prepHighlight(); renderPrep();
  });
}
function prepToggle(name) {
  if (PREP.selected.has(name)) PREP.selected.delete(name); else PREP.selected.add(name);
  prepHighlight(); renderPrep();
}
renderer.domElement.addEventListener('pointerup', (ev) => {
  if (S.mode !== 'prep' || !prepDown || ev.button !== 0) return;
  const moved = Math.abs(ev.clientX - prepDown[0]) + Math.abs(ev.clientY - prepDown[1]); prepDown = null;
  if (moved > 4 || PIVOT.took === ev) return;       // a drag rotates the view; the rotation point took the click
  const hit = prepHit(ev);
  if (MEASURE.on) { if (hit) measureClick(hit.point); return; }       // the ruler takes the click
  const add = ev.ctrlKey || ev.shiftKey || ev.metaKey;
  if (!hit) { if (!add && PREP.selected.size) prepSelect(null, false); return; }   // click on nothing: untick all
  const patch = hit.object.userData.name;
  if (!$('#prepPick').checked) {
    // plain click selects the patch; with Ctrl (or Shift) it is added to, or taken out of, the ticked ones
    prepSelect(patch, add);
    return;
  }
  const name = $('#prepName').value.trim();
  if (!name) { toast('Type the patch name under Patches first', 4000); return; }
  prepOp('assign_region', { patch, triangle: hit.faceIndex, name, angle: +$('#prepAngle').value || 30 });
});

// ---- the enclosure, drawn while its section is open
function prepPreview() {
  const g = groups.prepPreview; g.clear();
  if (!$('#prepEncGroup').open || !PREP.state || !PREP.state.loaded) return;
  const shape = $('#prepEncShape').value;
  const fill = new THREE.MeshBasicMaterial({ color: 0x4aa3ff, transparent: true, opacity: 0.07, depthWrite: false, side: THREE.DoubleSide });
  const line = new THREE.LineBasicMaterial({ color: 0x4aa3ff, transparent: true, opacity: 0.9 });
  try {
    if (shape === 'box') {
      const a = prepNumbers($('#prepEncA').value, 3), b = prepNumbers($('#prepEncB').value, 3);
      if (!(b[0] > a[0] && b[1] > a[1] && b[2] > a[2])) return;
      const geo = new THREE.BoxGeometry(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
      const m = new THREE.Mesh(geo, fill); const e = new THREE.LineSegments(new THREE.EdgesGeometry(geo), line);
      m.position.set((a[0] + b[0]) / 2, (a[1] + b[1]) / 2, (a[2] + b[2]) / 2); e.position.copy(m.position);
      g.add(m); g.add(e);
    } else if (shape === 'sphere') {
      const c = prepNumbers($('#prepEncA').value, 3); const r = +$('#prepEncR').value;
      if (!(r > 0)) return;
      const geo = new THREE.SphereGeometry(r, 32, 16);
      const m = new THREE.Mesh(geo, fill); const e = new THREE.LineSegments(new THREE.WireframeGeometry(new THREE.SphereGeometry(r, 16, 8)), line);
      line.opacity = 0.35;
      m.position.set(c[0], c[1], c[2]); e.position.copy(m.position);
      g.add(m); g.add(e);
    } else {
      const a = prepNumbers($('#prepEncA').value, 3), b = prepNumbers($('#prepEncB').value, 3); const r = +$('#prepEncR').value;
      const p0 = new THREE.Vector3(a[0], a[1], a[2]), p1 = new THREE.Vector3(b[0], b[1], b[2]);
      const len = p0.distanceTo(p1);
      if (!(r > 0) || !(len > 0)) return;
      const geo = new THREE.CylinderGeometry(r, r, len, 48, 1, false);
      const m = new THREE.Mesh(geo, fill); const e = new THREE.LineSegments(new THREE.EdgesGeometry(geo, 30), line);
      const q = new THREE.Quaternion().setFromUnitVectors(new THREE.Vector3(0, 1, 0), p1.clone().sub(p0).normalize());
      const mid = p0.clone().add(p1).multiplyScalar(0.5);
      m.quaternion.copy(q); e.quaternion.copy(q); m.position.copy(mid); e.position.copy(mid);
      g.add(m); g.add(e);
    }
  } catch (e) { g.clear(); }      // numbers still being typed
}
$('#prepEncGroup').addEventListener('toggle', () => {
  if ($('#prepEncGroup').open && PREP.state && PREP.state.loaded && !$('#prepEncA').value) prepSuggestEnclosure();
  prepPreview(); if (S.mode === 'prep') fitView();
});
for (const id of ['#prepEncA', '#prepEncB', '#prepEncR']) $(id).addEventListener('input', prepPreview);

// ---- opening a geometry: one path box (Windows or Linux form), a folder browser, CAD files through the optional import
const PREP_CAD = /\.(step|stp|iges|igs|brep)$/i;
const prepFine = () => ({ perCircle: +$('#prepCadCircle').value || 48, maxSize: (+$('#prepCadMax').value || 5) / 100 });
function prepCadMissing() {
  return 'STEP, IGES and BREP files need the optional CAD import (Gmsh, free).<br>Install it on the machine that runs Tessera with:'
    + '<br><code id="prepCadCmd">pip install gmsh</code> <a href="#" class="linkish" id="prepCadCopy">copy</a>'
    + '<br>then open the file again (no restart needed). STL, OBJ, FMS and VTK files open without it.';
}
function prepCadNote(show) {
  const n = $('#prepCadNote'); n.hidden = !show; if (!show) return;
  n.innerHTML = prepCadMissing();
  $('#prepCadCopy').onclick = (ev) => { ev.preventDefault(); navigator.clipboard?.writeText('pip install gmsh'); toast('Copied'); };
}
function prepPathChanged() { $('#prepCadRow').hidden = !PREP_CAD.test($('#prepPath').value.trim().replace(/["']/g, '')); prepCadNote(false); }
$('#prepPath').addEventListener('input', prepPathChanged);
async function prepOpenChecked(body) {
  try { await prepOpen(body); prepCadNote(false); } catch (e) {
    if (String(e.message).includes('optional CAD import')) { prepCadNote(true); throw new Error('CAD import is not installed: see the note under the path'); }
    throw e;
  }
}
// the folder browser: pick(path) is called with the chosen file
async function prepBrowse(title, pick) {
  let here = $('#prepPath').value.trim();
  const show = async (dir) => {
    let r; try { r = await api('prep/browse', { dir }); } catch (e) {
      if (dir) { toast(prepServerHint(e.message), 5000); return show(''); } throw new Error(prepServerHint(e.message)); }
    here = r.dir;
    const rows = [];
    if (r.parent) rows.push(`<div class="dir" data-dir="${esc(r.parent)}"><span>↑ up</span></div>`);
    for (const f of r.folders) rows.push(`<div class="dir" data-dir="${esc(r.dir.replace(/\/$/, '') + '/' + f)}"><span>${esc(f)}/</span></div>`);
    for (const f of r.files) rows.push(`<div class="${f.cad && !r.cadImport ? 'off' : ''}" data-file="${esc(r.dir.replace(/\/$/, '') + '/' + f.name)}"><span>${esc(f.name)}</span><span class="muted small">${f.cad && !r.cadImport ? 'needs the CAD import' : (f.size / 1e6).toFixed(f.size < 1e5 ? 3 : 1) + ' MB'}</span></div>`);
    if (!r.files.length && !r.folders.length) rows.push('<div class="off"><span>no folders or geometry files here</span></div>');
    $('#modalBody').innerHTML = `<b>${esc(title)}</b><div class="row"><input id="browseDir" class="wide" value="${esc(r.dir)}" spellcheck="false"><button class="btn" id="browseGo">Go</button><button class="btn ghost" id="browseWork" title="${esc(r.work)}">Cases folder</button></div><div class="browse">${rows.join('')}</div><p class="small muted">Geometry files: STL, FMS, FTR, OBJ, VTK${r.cadImport ? ', STEP, IGES, BREP' : ' (STEP, IGES, BREP with the optional CAD import)'}.</p>`;
    $('#browseGo').onclick = () => show($('#browseDir').value);
    $('#browseDir').onkeydown = (ev) => { if (ev.key === 'Enter') show($('#browseDir').value); };
    $('#browseWork').onclick = () => show(r.work);
    for (const el of $('#modalBody').querySelectorAll('[data-dir]')) el.onclick = () => show(el.dataset.dir);
    for (const el of $('#modalBody').querySelectorAll('[data-file]')) el.onclick = async () => {
      $('#modal').hidden = true; $('#prepPath').value = el.dataset.file; prepPathChanged();
      try { await pick(el.dataset.file); } catch (e) { toast(e.message, 7000); }
    };
  };
  modal('Reading…', [['Cancel', null]]);
  try { await show(here); } catch (e) { $('#modal').hidden = true; throw e; }
}
$('#prepBrowse').onclick = prepTry(() => prepBrowse('Open a geometry', (p) => prepOpenChecked({ path: p, ...prepFine() })));
$('#prepOpenPath').onclick = prepTry(async () => {
  const p = $('#prepPath').value.trim();
  if (!p) return prepBrowse('Open a geometry', (q) => prepOpenChecked({ path: q, ...prepFine() }));
  await prepOpenChecked({ path: p, ...prepFine() });
});
$('#prepPath').addEventListener('keydown', (ev) => { if (ev.key === 'Enter') $('#prepOpenPath').click(); });
$('#prepFile').onchange = prepTry(async () => {
  const file = $('#prepFile').files[0]; if (!file) return;
  busy(true, 'Uploading…');
  let up; try { up = await uploadFile(file, () => {}); } finally { busy(false); }
  $('#prepFile').value = '';
  await prepOpenChecked({ upload: up.upload, ...prepFine() });
});
$('#prepFromCase').onclick = (ev) => { ev.preventDefault(); prepTry(async () => { if (!S.case) throw new Error('open a case in the Mesher first'); await prepOpen({ case: S.case }); })(); };
// a wing of a NACA four-digit section, made here: a new geometry, or a part of the open one
$('#prepAirfoil').onclick = (ev) => {
  ev.preventDefault();
  const open = !!(PREP.state && PREP.state.loaded);
  const row = (label, id, value, title, extra) => `<div class="row"><label for="${id}">${label}</label><input id="${id}" value="${esc(String(value))}" spellcheck="false" style="width:140px" title="${esc(title)}">${extra ? ' <span class="muted small">' + extra + '</span>' : ''}</div>`;
  modal(`<b>NACA airfoil</b><p class="small muted">A wing of a NACA four-digit section, straight along z, leading edge at x = 0, chord along +x, closed by flat end caps. For a section (a 2D airfoil between two side planes) make it longer than the domain and add the far field with "the body sticks out through it: cut it off there". ${open ? 'It is added to the open geometry.' : 'It starts a new geometry.'}</p>
    ${row('Section', 'afCode', '0012', 'Four digits: 0012 is symmetric and 12 % thick; 2412 has 2 % camber at 40 % of the chord')}
    ${row('Chord', 'afChord', 1, 'In model units (metres for a case)')}
    ${row('Span from z', 'afZ0', -0.6, 'Where the wing starts along z')}
    ${row('to z', 'afZ1', 0.6, 'Where it ends; for a section between side planes, beyond the planes on both sides')}
    ${row('Angle of attack', 'afAlpha', 0, 'Nose up (towards +y), about the pivot below. Leave 0 to turn the stream instead (one mesh for all angles)', 'deg')}
    ${row('Pivot', 'afPivot', 0.25, 'The point of the chord it turns about, as a share of the chord (0.25: the quarter chord)', 'of the chord')}
    ${row('Points per side', 'afPoints', 200, 'Along the upper and along the lower side, closer at the nose and the trailing edge')}
    <div class="row"><label for="afTE">Trailing edge</label><select id="afTE"><option value="sharp">sharp (as computations use)</option><option value="blunt">blunt (the standard definition, with a flat base)</option></select></div>
    ${row('Patch names', 'afNames', 'upper lower base tip', 'Upper side, lower side, the base of a blunt trailing edge, the end caps')}`,
  [['Make', async () => {
    const num = (id) => { const v = Number($('#' + id).value); if (!Number.isFinite(v)) throw new Error($('label[for=' + id + ']').textContent + ': give a number'); return v; };
    // (an error keeps the dialog open with what was typed, and shows it)
    const names = $('#afNames').value.trim().split(/[\s,]+/).filter(Boolean);
    if (names.length !== 4) throw new Error('give four patch names: upper lower base tip');
    await prepOpRaw('add_airfoil', { code: $('#afCode').value.trim(), chord: num('afChord'), z0: num('afZ0'), z1: num('afZ1'), alpha: num('afAlpha'),
      pivot: num('afPivot'), points: Math.round(num('afPoints')), blunt: $('#afTE').value === 'blunt', names }, true);
    if (!$('#prepExpName').value) $('#prepExpName').value = 'naca' + $('#afCode').value.trim();
    prepSuggestEnclosure();
  }], ['Cancel', null]]);
};
// another part for the same model
$('#prepAddPart').onclick = prepTry(async () => {
  if (!PREP.state || !PREP.state.loaded) throw new Error('open a geometry first, then add to it');
  modal(`<b>Add a part</b><p class="small muted">Its patches are added to the open geometry. Parts that overlap are meshed as their union.</p>
    <div class="row"><label>Name prefix</label><input id="prepAddPrefix" placeholder="none" spellcheck="false" style="width:120px" title="Put in front of the added patches' names (prefix_name), to tell the parts apart"></div>
    <input id="prepFileAdd" type="file" accept=".stl,.fms,.obj,.vtk,.ftr,.step,.stp,.iges,.igs,.brep" hidden>`,
  [['Choose a file…', null], ['From this PC…', null], ['Cancel', null]]);
  const prefix = () => ($('#prepAddPrefix')?.value || '').trim().replace(/[^A-Za-z0-9_.-]/g, '_') || null;
  const fine = () => { const f = prepFine(); return { per_circle: f.perCircle, max_size: f.maxSize }; };
  const [bFile, bPc] = $('#modalButtons').querySelectorAll('button');
  bFile.onclick = () => { const pre = prefix(); prepBrowse('Add a part', (p) => prepOpRaw('add_file', { path: p, prefix: pre, ...fine() }, true)).catch((e) => toast(e.message, 6000)); };
  bPc.onclick = () => $('#prepFileAdd').click();
  $('#prepFileAdd').onchange = prepTry(async () => {
    const file = $('#prepFileAdd').files[0]; if (!file) return;
    const pre = prefix(); $('#modal').hidden = true;
    busy(true, 'Uploading…');
    let up; try { up = await uploadFile(file, () => {}); } finally { busy(false); }
    await prepOpRaw('add_file', { upload: up.upload, prefix: pre, ...fine() }, true);
  });
});
for (const id of ['prepFeatureOp', 'prepFeatureSize', 'prepFeatureSegments', 'prepFeatureAngle']) {
  $('#' + id).addEventListener('input', updateFeatureForm);
  $('#' + id).addEventListener('change', updateFeatureForm);
}
$('#prepFeatureApply').onclick = prepTry(async () => {
  const op = $('#prepFeatureOp').value;
  const name = $('#prepFeatureName').value.trim();
  const args = { patches: [...PREP.selected] };
  if (op === 'remove_and_heal') args.name = name || null;
  else if (op === 'fill_corner') { args.name = name || null; args.radius = $('#prepFeatureSize').valueAsNumber; args.angle = $('#prepFeatureAngle').valueAsNumber; }
  else if (op === 'close_gap') { args.name = name || null; args.gap = $('#prepFeatureSize').valueAsNumber > 0 ? $('#prepFeatureSize').valueAsNumber : null; }
  else {
    args.name = name || $('#prepFeatureName').placeholder;
    args.size = $('#prepFeatureSize').valueAsNumber;
    if (op === 'blend') args.segments = $('#prepFeatureSegments').valueAsNumber;
  }
  await prepOpRaw(op, args);
  if (args.name && PREP.patches.has(args.name)) {
    PREP.selected = new Set([args.name]);
    prepHighlight(); renderPrep();
  }
});
$('#prepRename').onclick = prepTry(async () => { const n = $('#prepName').value.trim(); if (!n) throw new Error('type the new name'); await prepOp('rename_patch', { patch: prepSelected(1, 1)[0], name: n }); PREP.selected.clear(); renderPrep(); });
$('#prepMerge').onclick = prepTry(async () => { const names = prepSelected(2); const n = $('#prepName').value.trim() || names[0]; await prepOp('merge_patches', { patches: names, name: n }); PREP.selected.clear(); renderPrep(); });
$('#prepSplit').onclick = prepTry(async () => { for (const n of prepSelected(1)) await prepOp('split_by_angle', { patch: n, angle: +$('#prepAngle').value || 30 }); });
$('#prepFlip').onclick = prepTry(async () => { for (const n of prepSelected(1)) await prepOp('flip_patch', { patch: n }); });
$('#prepDelete').onclick = prepTry(async () => {
  const names = prepSelected(1);
  if (!(await ask('Delete ' + names.length + ' patch' + (names.length > 1 ? 'es' : '') + ' (' + names.join(', ') + ')? Undo brings them back.', 'Delete'))) return;
  for (const n of names) await prepOp('delete_patch', { patch: n });
});
$('#prepDoScale').onclick = prepTry(async () => {
  const v = $('#prepScale').value.trim().split(/[\s,]+/).filter(Boolean).map(Number);
  if (!(v.length === 1 || v.length === 3) || v.some((x) => !Number.isFinite(x) || x === 0)) throw new Error('give one scale factor, or three (x y z), none of them zero');
  await prepOp('scale', { factor: v.length === 1 ? v[0] : v }, true); prepSuggestEnclosure();
});
$('#prepDoUnits').onclick = prepTry(async () => {
  const from = $('#prepUnitFrom'), to = $('#prepUnitTo');
  if (from.value === to.value) throw new Error('the two units are the same: nothing to convert');
  const f = Number((+from.value / +to.value).toPrecision(12));
  await prepOp('scale', { factor: f }, true); prepSuggestEnclosure();
  toast('Converted ' + from.selectedOptions[0].text + ' to ' + to.selectedOptions[0].text + ' (scaled by ' + f + '). Size now ' + prepSizeText() + '. Undo under History takes it back.', 6000);
});
$('#prepDoMove').onclick = prepTry(async () => { await prepOp('translate', { vector: prepNumbers($('#prepMove').value, 3) }, true); });
// rotate about a typed point, else about the centre of the geometry's bounding box (the placeholder)
$('#prepDoRotate').onclick = prepTry(async () => {
  const typed = $('#prepRotOrigin').value.trim();
  const origin = typed ? prepNumbers(typed, 3) : prepCentre();
  if (!origin) throw new Error('open a geometry first');
  await prepOp('rotate', { axis: $('#prepRotAxis').value, angle: +$('#prepRotAngle').value || 0, origin }, true);
});
$('#prepDoMirror').onclick = prepTry(async () => { await prepOp('mirror', { axis: $('#prepMirAxis').value, position: +$('#prepMirPos').value || 0, keep: $('#prepMirKeep').checked }, true); });
$('#prepEncShape').onchange = () => { prepSuggestEnclosure(); prepPreview(); fitView(); };
$('#prepEncSuggest').onclick = () => { prepSuggestEnclosure(true); prepPreview(); fitView(); };
$('#prepEncFactor').addEventListener('input', () => { prepSuggestEnclosure(); prepPreview(); fitView(); });
// repeats: faces may share a name (a box's four sides as one patch "sides": they become one patch)
function prepEndNames(n, repeats) {
  const v = $('#prepEncEndNames').value.trim().split(/[\s,]+/).filter(Boolean).map((x) => x.replace(/[^A-Za-z0-9_.-]/g, '_'));
  if (repeats ? v.length !== n : (v.length !== n || new Set(v).size !== n))
    throw new Error('give ' + n + (repeats ? ' names for the faces (the same name twice or more makes those faces one patch)' : ' different names for the faces') + ', separated by spaces');
  return v;
}
$('#prepEncFaces').addEventListener('change', () => { $('#prepEncEndsRow').hidden = !$('#prepEncFaces').checked; });
$('#prepEncAdd').onclick = prepTry(async () => {
  const shape = $('#prepEncShape').value; const name = $('#prepEncName').value.trim() || 'farfield'; const split = $('#prepEncFaces').checked;
  const type = $('#prepEncType').value;
  const before = (PREP.state && PREP.state.patches || []).map((p) => ({ name: p.name, type: p.type }));
  if (shape === 'box') {
    await prepOpRaw('add_box', { min: prepNumbers($('#prepEncA').value, 3), max: prepNumbers($('#prepEncB').value, 3), name,
      faces: split ? prepEndNames(6, true) : null, type }, true);
  } else if (shape === 'sphere') {
    await prepOpRaw('add_sphere', { centre: prepNumbers($('#prepEncA').value, 3), radius: +$('#prepEncR').value, name, type }, true);
  } else {
    const disk = shape === 'disk';
    await prepOpRaw('add_cylinder', { p0: prepNumbers($('#prepEncA').value, 3), p1: prepNumbers($('#prepEncB').value, 3), radius: +$('#prepEncR').value, name,
      ends: split || disk ? prepEndNames(2) : null, segments: disk ? 360 : (type === 'patch' ? 180 : 64), type }, true);
  }
  // a body that passes through the enclosure's faces is cut off there (the enclosure less the body)
  if ($('#prepEncCut').checked) {
    const was = new Set(before.map((p) => p.name));
    const added = PREP.state.patches.map((p) => p.name).filter((n) => !was.has(n));
    const body = before.filter((p) => p.type === 'wall').map((p) => p.name);
    if (!body.length) toast('The enclosure is added. Nothing was cut: no patch of the geometry is a wall (set the body\'s patches to wall first).', 8000);
    else {
      try { await prepOpRaw('boolean', { operation: 'difference', a: added, b: body, name: null }, true); }
      catch (e) { toast('The enclosure is added, but the body was not cut at its faces: ' + e.message + ' Undo (under History) takes the enclosure away again.', 12000); }
    }
  }
  // a disk's flat faces are the side planes of a section: symmetry planes
  if (shape === 'disk') {
    const ends = prepEndNames(2).filter((n) => PREP.state.patches.some((p) => p.name === n));
    for (const n of ends) await prepOpRaw('set_type', { patch: n, type: 'symmetryPlane' });
    if (ends.length) toast('Disk added; ' + ends.join(' and ') + ' are symmetry planes (change the type in the patch list if not)', 7000);
  }
  // the enclosure is a patch now: the drawn shape goes until the numbers change
  groups.prepPreview.clear(); fitView();
});
$('#prepSplitBodies').onclick = prepTry(async () => { await prepOp('split_bodies', { patches: prepSelected(1) }); });
$('#prepPatKind').onchange = () => { const line = $('#prepPatKind').value === 'line'; $('#prepPatLineRow').hidden = !line; $('#prepPatAxisRow').hidden = line; };
$('#prepDoPattern').onclick = prepTry(async () => {
  const args = { patches: prepSelected(1), count: Math.round(+$('#prepPatCount').value || 0), separate: $('#prepPatSeparate').checked };
  if (args.count < 2) throw new Error('give the number of instances (2 or more, the original included)');
  if ($('#prepPatKind').value === 'line') args.vector = prepNumbers($('#prepPatVector').value, 3);
  else {
    args.axis = $('#prepPatAxis').value;
    const a = +$('#prepPatAngle').value; if (a) args.angle = a;
    if ($('#prepPatOrigin').value.trim()) args.origin = prepNumbers($('#prepPatOrigin').value, 3);
  }
  await prepOp('pattern', args, true);
});
const prepSetBody = (k, other) => prepTry(async () => {
  const names = prepSelected(1);
  // a patch belongs to one body: taken for this one, it leaves the other
  PREP[other] = (PREP[other] || []).filter((x) => !names.includes(x));
  PREP[k] = names; PREP.selected.clear(); prepHighlight(); renderPrep();
});
$('#prepBoolClearA').onclick = () => { PREP.boolA = []; renderPrep(); };
$('#prepBoolClearB').onclick = () => { PREP.boolB = []; renderPrep(); };
$('#prepBoolSetA').onclick = prepSetBody('boolA', 'boolB');
$('#prepBoolSetB').onclick = prepSetBody('boolB', 'boolA');
$('#prepDoBool').onclick = prepTry(async () => {
  const a = PREP.boolA || [], b = PREP.boolB || [];
  if (!a.length || !b.length) throw new Error('set both bodies first: tick the patches of a body in the list, then press its "Use ticked"');
  const name = $('#prepBoolName').value.trim();
  await prepOp('boolean', { operation: $('#prepBoolOp').value, a, b, name: name || null });
  PREP.boolA = []; PREP.boolB = []; PREP.selected.clear(); renderPrep();
});
$('#prepDoWeld').onclick = prepTry(async () => { const t = +$('#prepWeldTol').value; await prepOp('weld', { tolerance: t > 0 ? t : null }); });
$('#prepDoFill').onclick = prepTry(async () => { const t = +$('#prepHoleSize').value; await prepOp('fill_holes', { max_size: t > 0 ? t : null }); });
$('#prepDoCut').onclick = prepTry(async () => {
  await prepOp('cut_plane', { axis: $('#prepCutAxis').value, position: +$('#prepCutPos').value || 0, keep: $('#prepCutKeep').value,
    cap: $('#prepCutCap').checked, name: $('#prepCutName').value.trim() || 'symmetry', type: $('#prepCutType').value }, true);
});
$('#prepUndo').onclick = prepTry(async () => {
  await guarded(async () => { PREP.state = await post('prep/undo', {}); await loadPrepGeometry(false); renderPrep(); toast('Undone'); }, 'Undoing…');
});
// Something to be written exists already: asked once whether to replace it, then sent again with replace.
async function withReplace(send, what) {
  try { return await send(false); } catch (e) {
    if (!/exists already/.test(e.message)) throw e;
    const yes = await new Promise((res) => modal(`<h3>${esc(what)} exists already</h3>
      <p>Replace it? The case that is there now is kept once as <b>${esc(what)}_previous</b> (with its mesh and results); an older ${esc(what)}_previous is deleted.</p>`,
    [['Replace', () => res(true)], ['Cancel', () => res(false)]]));
    if (!yes) throw new Error('Not written: ' + what + ' exists. Give another name, or choose Replace.');
    return send(true);
  }
}
function prepExpWhere() {
  const f = $('#prepExpFolder').value.trim(); const n = $('#prepExpName').value.trim() || '<name>';
  $('#prepExpWhere').textContent = 'The case will be ' + (f ? f.replace(/[\\/]+$/, '') : (S.info ? S.info.workRoot : 'the default case folder')) + '/' + n
    + (f ? '' : ' (the default case folder: name a folder above to work in your own)');
}
$('#prepExpFolder').addEventListener('input', prepExpWhere); $('#prepExpName').addEventListener('input', prepExpWhere);
// A folder is chosen in a dialog of its own (on top of whatever dialog asked for it): go to it, "Use this folder".
// -> the folder's path, or null.
function pickFolder(start, title) {
  return new Promise((resolve) => {
    const ov = document.createElement('div'); ov.className = 'overlay2';
    ov.innerHTML = '<div class="box"><div class="fbody">Reading…</div><div class="row buttons"><button class="btn primary">Use this folder</button><button class="btn">Cancel</button></div></div>';
    document.body.appendChild(ov);
    let here = start || '';
    const done = (v) => { ov.remove(); resolve(v); };
    const [useB, cancelB] = ov.querySelectorAll('.buttons button');
    useB.onclick = () => done(here); cancelB.onclick = () => done(null);
    const show = async (dir) => {
      let r; try { r = await api('prep/browse', { dir }); } catch (e) { if (dir) { toast(prepServerHint(e.message), 5000); return show(''); } toast(prepServerHint(e.message), 6000); return done(null); }
      here = r.dir;
      const rows = [];
      if (r.parent) rows.push(`<div class="dir" data-dir="${esc(r.parent)}"><span>↑ up</span></div>`);
      for (const f of r.folders) rows.push(`<div class="dir" data-dir="${esc(r.dir.replace(/\/$/, '') + '/' + f)}"><span>${esc(f)}/</span></div>`);
      if (!r.folders.length) rows.push('<div class="off"><span>no folders in here</span></div>');
      const body = ov.querySelector('.fbody');
      body.innerHTML = `<b>${esc(title || 'The folder to work in')}</b><div class="row"><input class="wide fdir" value="${esc(r.dir)}" spellcheck="false"><button class="btn fgo">Go</button></div><div class="browse">${rows.join('')}</div>`;
      body.querySelector('.fgo').onclick = () => show(body.querySelector('.fdir').value);
      body.querySelector('.fdir').onkeydown = (ev) => { if (ev.key === 'Enter') show(body.querySelector('.fdir').value); };
      for (const el of body.querySelectorAll('[data-dir]')) el.onclick = () => show(el.dataset.dir);
    };
    show(here);
  });
}
// one "In folder" row with Browse, as every dialog that makes a case has it
function folderRow(id, value) {
  return `<div class="row"><label>In folder</label><input id="${id}" class="wide" spellcheck="false" value="${esc(value || '')}" title="The folder the new case is made in: the one you are working in unless you choose another. It joins the folders cases are listed from."><button class="btn" data-pick="${id}">Browse…</button></div>`;
}
document.addEventListener('click', async (ev) => {
  const b = ev.target.closest && ev.target.closest('[data-pick]'); if (!b) return;
  const inp = document.getElementById(b.dataset.pick); if (!inp) return;
  const f = await pickFolder(inp.value.trim() || S.workFolder || '');
  if (f) { inp.value = f; inp.dispatchEvent(new Event('input', { bubbles: true })); }
});
$('#prepExpBrowse').onclick = prepTry(async () => {
  const f = await pickFolder($('#prepExpFolder').value.trim() || S.workFolder || '');
  if (f) { $('#prepExpFolder').value = f; prepExpWhere(); }
});
async function prepExport(newCase) {
  const name = $('#prepExpName').value.trim(); if (!name) throw new Error('give the export a name');
  const angle = +$('#prepExpAngle').value; const folder = $('#prepExpFolder').value.trim() || null;
  await guarded(async () => {
    const r = await withReplace((replace) => post('prep/export', { name, format: $('#prepExpFormat').value, featureAngle: angle > 0 ? angle : null, newCase, replace, folder }), name);
    const c = r.checks; const open = c.openEdges + c.nonManifoldEdges; const folded = c.foldedTriangles || 0;
    $('#prepExpMsg').textContent = 'Written: ' + r.file + (open ? ' (' + c.openEdges + ' open and ' + c.nonManifoldEdges + ' non-manifold edges remain)' : '')
      + (folded ? ' (' + folded + ' folded triangles remain)' : '');
    await refreshPrep(false);
    if (r.case) { await refreshCases(); setMode('mesher'); await openCase(r.case); toast('Case created: check cell sizes and patch types under Setup'); }
  }, newCase ? 'Creating the case…' : 'Writing…');
}
$('#prepNewCase').onclick = prepTry(() => prepExport(true));
$('#prepSaveFile').onclick = prepTry(() => prepExport(false));

// --------------------------------------------------------- solver, results --
// Loaded on their own so that a fault in one of them cannot stop the mesher or the pre-processor.
const modeContext = { THREE, $, $$, esc, fmt, api, post, decode, toast, busy, modal, ask, S, groups, scene, camera, controls, renderer, drawView, setMode, openCase,
  raycaster, mouse, fitView, buildSurface, themeColours, rel, PIVOT, PICKED, pickPart, setPivot, turnView, logPlace, toggleLog };
for (const [mode, file] of [['solve', './solver.js'], ['results', './results.js']]) {
  import(file).then((m) => { MODES[mode] = m.init(modeContext); if (S.mode === mode) setMode(mode); })
    .catch((e) => { S.modeError = e.message; console.error(e); if (S.mode === mode) setMode(mode); });
}
// mesh steps (make it 2D, mirror, refine, import, ...): a group on the Mesh tab (meshsteps.js)
import('./meshsteps.js').then((m) => { MODES.meshsteps = m.init({ ...modeContext, refreshCases, activateTab }); }).catch((e) => console.error(e));
// a slab from an outline, in the pre-processor (outline.js)
import('./outline.js').then((m) => { MODES.outline = m.init({ ...modeContext, PREP, prepOpRaw, prepNumbers, renderPrep, prepHighlight }); }).catch((e) => console.error(e));
// pictures of the view in every tab: picture style, PNG at a chosen size, exact and saved views (picture.js)
let PICTURE = null;
import('./picture.js').then((m) => { PICTURE = m.init({ ...modeContext, MODES }); modeContext.picture = PICTURE; })
  .catch((e) => console.error(e));

// ------------------------------------------------------------------ start --
try { const t = localStorage.getItem('mesherTheme'); if (t) document.documentElement.dataset.theme = t; } catch (e) {}
$('#toggleEdges').classList.add('on');
const wallViews = createWallViews({ THREE, $, api, fmt, S, groups, debugGroup, scene, fitView, flyToBox, decode, renderer, camera, activateTab, selectedMesher });
resize(); applyTheme();
loadInfo().then(async () => {
  // URL parameters (bookmarks): case, tab, slice=<axis>,<fraction 0-1>, mode, colour
  const q = new URLSearchParams(location.search);
  if (q.get('case')) await openCase(q.get('case'));
  if (q.get('tab')) activateTab(q.get('tab'));
  if (q.get('mode')) $$('#sliceMode button').find((b) => b.dataset.mode === q.get('mode'))?.click();
  if (q.get('colour')) $('#sliceColour').value = q.get('colour');
  if (q.get('isolate') && S.caseInfo && S.caseInfo.hasMesh) {
    // isolate=face:<id> or cell:<id>
    const [kind, id] = q.get('isolate').split(':');
    activateTab('debug'); await loadCatalog(); await isolateElement(kind, +id, q.get('check') || 'bookmark');
  }
  if (q.get('slice') && S.caseInfo && S.caseInfo.hasMesh) {
    const [axis, frac] = q.get('slice').split(',');
    $$('#sliceAxis button').find((b) => b.dataset.axis === axis)?.click();
    $('#slicePos').value = Math.round(1000 * (+frac || 0.5)); updateSliceRange();
    await showSlice();
  }
  // browser self-test (tests/gui): only a server started in test mode serves /selftest/
  const selftest = q.get('selftest');
  if (selftest && /^[a-z0-9_]+$/.test(selftest)) {
    import('/selftest/' + selftest + '.js').then((m) => m.run(modeContext, { setMode, MODES, openCase, refreshCases, onRunStatus, openParts }))
      .catch((e) => {
        // a test that cannot be loaded (a mistake in its script) says so at once: the runner need not wait for it
        document.title = 'Mesher (selftest did not load: ' + e.message + ')';
        const run = q.get('selftestRun');
        if (run) fetch('/api/selftest/report', { method: 'POST', headers: { 'Content-Type': 'application/json' },
          body: JSON.stringify({ run, name: selftest, log: [], errors: ['the test script did not load: ' + e.message], done: true }) }).catch(() => {});
      });
  }
}).catch((e) => toast('Cannot reach the server: ' + e.message, 8000));
window.addEventListener('error', (e) => { document.title = 'Mesher (error: ' + e.message + ')'; });
