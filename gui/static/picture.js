// SPDX-License-Identifier: GPL-3.0-or-later
// Pictures of the 3D view, in every tab (Mesh, Results, ...):
//  - the picture style: lit, smoothly shaded light-grey (or pastel, one colour per patch) surfaces with thin dark
//    edges; coloured surfaces (results, cell types) keep their colours and are shaded smoothly
//  - a PNG at a chosen resolution, drawn again at that size (not scaled up), without the axes and the page around
//    the view: downloaded, or saved into the case (<case>/pictures/<name>.png, written by the server)
//  - exact views (looking along +-x, +-y, +-z) and named camera views kept with the case (<case>/pictures/views.json)
export function init(ctx) {
  const { THREE, $, esc, api, post, toast, modal, S, scene, camera, controls, renderer, drawView, fitView, rel, MODES } = ctx;
  // flat: coloured surfaces unlit (the colours exactly as in the scale); time: the solution time on a still picture
  const P = { on: false, colours: 'grey', background: 'white', scale: 2, width: '', height: '', fill: true, name: '', timer: null, flat: false, time: false };
  const BG = { white: '#ffffff', dark: '#16191d' };
  const GREY = new THREE.Color(0xd5d8dc);
  const CREASE = Math.cos(THREE.MathUtils.degToRad(35));

  // ------------------------------------------------------------ the style --
  function pastel(name) {
    let h = 7;
    for (const ch of String(name)) h = (h * 31 + ch.charCodeAt(0)) >>> 0;
    return new THREE.Color().setHSL((h % 360) / 360, 0.42, 0.80);
  }
  const versions = (g) => Object.values(g.attributes).reduce((s, a) => s + a.version, 0) + (g.index ? g.index.version : 0);
  // Smooth normals that keep sharp edges sharp: a corner takes the area-weighted mean normal of those triangles
  // round its point that lean less than 35 degrees from its own triangle (an unindexed copy: corners differ).
  function creased(g) {
    const pos = g.attributes.position.array, idx = g.index.array, nv = g.attributes.position.count, nt = idx.length / 3;
    const fa = new Float32Array(idx.length), fn = new Float32Array(idx.length);       // area-weighted and unit normals
    const a = new THREE.Vector3(), b = new THREE.Vector3(), c = new THREE.Vector3();
    for (let t = 0; t < idx.length; t += 3) {
      a.fromArray(pos, 3 * idx[t]); b.fromArray(pos, 3 * idx[t + 1]); c.fromArray(pos, 3 * idx[t + 2]);
      c.sub(b); b.sub(a); b.cross(c);
      fa[t] = b.x; fa[t + 1] = b.y; fa[t + 2] = b.z;
      b.normalize(); fn[t] = b.x; fn[t + 1] = b.y; fn[t + 2] = b.z;
    }
    // the triangles round each point (compressed rows)
    const off = new Uint32Array(nv + 1);
    for (let i = 0; i < idx.length; i++) off[idx[i] + 1]++;
    for (let v = 0; v < nv; v++) off[v + 1] += off[v];
    const fill = off.slice(0, nv), tri = new Uint32Array(idx.length);
    for (let i = 0; i < idx.length; i++) tri[fill[idx[i]]++] = (i / 3) | 0;
    const out = new THREE.BufferGeometry(), N = new Float32Array(idx.length * 3);
    for (let t = 0; t < nt; t++) {
      const fx = fn[3 * t], fy = fn[3 * t + 1], fz = fn[3 * t + 2];
      for (let k = 0; k < 3; k++) {
        const v = idx[3 * t + k];
        let x = 0, y = 0, z = 0;
        for (let j = off[v]; j < off[v + 1]; j++) {
          const s = 3 * tri[j];
          if (fn[s] * fx + fn[s + 1] * fy + fn[s + 2] * fz > CREASE) { x += fa[s]; y += fa[s + 1]; z += fa[s + 2]; }
        }
        const l = Math.hypot(x, y, z) || 1;
        N[9 * t + 3 * k] = x / l; N[9 * t + 3 * k + 1] = y / l; N[9 * t + 3 * k + 2] = z / l;
      }
    }
    for (const [name, attr] of Object.entries(g.attributes)) {
      const n = attr.itemSize, src = attr.array, dst = new src.constructor(idx.length * n);
      for (let i = 0; i < idx.length; i++) for (let k = 0; k < n; k++) dst[i * n + k] = src[idx[i] * n + k];
      out.setAttribute(name, new THREE.BufferAttribute(dst, n, attr.normalized));
    }
    out.setAttribute('normal', new THREE.BufferAttribute(N, 3));
    out.boundingBox = g.boundingBox; out.boundingSphere = g.boundingSphere;
    return out;
  }
  function names() {
    const m = new Map();
    for (const p of [...(S.patches?.values() || []), ...(S.geom?.values() || [])]) if (p.mesh) m.set(p.mesh, p.name);
    return m;
  }
  // d.geometry: the object's own geometry; d.styled: what it shows meanwhile (a copy with smooth normals)
  function styleMesh(o, nm) {
    const m = o.material;
    let d = o.userData.pic;
    if (!d) d = o.userData.pic = { color: m.color.clone(), flat: m.flatShading, shininess: m.shininess, geometry: o.geometry, styled: null };
    else {
      if (d.styled && d.styled !== d.geometry) d.styled.dispose();
      if (o.geometry !== d.styled) d.geometry = o.geometry;              // its owner gave it another geometry meanwhile
    }
    if (!m.vertexColors) m.color.copy(P.colours === 'pastel' ? pastel(nm.get(o) || o.name || o.uuid) : GREY);
    const g = d.geometry;
    d.styled = g.index && g.index.count <= 9e6 ? creased(g) : g;
    if (!d.styled.attributes.normal) d.styled.computeVertexNormals();
    o.geometry = d.styled; d.version = versions(g);
    m.flatShading = false; if ('shininess' in m) m.shininess = 18; m.needsUpdate = true;
  }
  function styleLines(o) {
    const m = o.material;
    if (!o.userData.pic) o.userData.pic = { color: m.color.clone(), opacity: m.opacity };
    m.color.set(P.background === 'dark' ? 0x0a0c0f : 0x1b1f24);
    m.opacity = Math.min(0.5, Math.max(0.06, o.userData.pic.opacity * 0.6));     // (dense surfaces stay light: fainter than on screen)
    m.transparent = true;
  }
  // The mesh edges as dark as the cells are large on the picture: a cell a few pixels across gets faint lines
  // (else a fine mesh turns black), a cell 20 pixels across gets clear ones. From the median length of a sample of
  // the edges in front of the camera, projected to W x H pixels.
  const _v = new THREE.Vector3(), _w = new THREE.Vector3();
  function edgePixels(o, W, H) {
    const pos = o.geometry.attributes.position, idx = o.geometry.index;
    const n = idx ? idx.count / 2 : pos.count / 2;
    if (!n) return null;
    o.updateWorldMatrix(true, false);
    const step = Math.max(1, Math.floor(n / 1500)), L = [];
    for (let s = 0; s < n; s += step) {
      const a = idx ? idx.getX(2 * s) : 2 * s, b = idx ? idx.getX(2 * s + 1) : 2 * s + 1;
      _v.fromBufferAttribute(pos, a).applyMatrix4(o.matrixWorld).project(camera);
      _w.fromBufferAttribute(pos, b).applyMatrix4(o.matrixWorld).project(camera);
      if (Math.abs(_v.x) > 1 || Math.abs(_v.y) > 1 || _v.z > 1 || _v.z < -1) continue;
      L.push(Math.hypot((_v.x - _w.x) * W / 2, (_v.y - _w.y) * H / 2));
    }
    if (L.length < 5) return null;
    L.sort((x, y) => x - y);
    return L[L.length >> 1];
  }
  function tuneEdges(W, H) {
    if (!P.on) return;
    const k = P.background === 'dark' ? 0.8 : 1;
    scene.traverseVisible((o) => {
      if (!(o.isLineSegments && o.userData.pic && o.userData.pic.opacity !== undefined)) return;
      const px = edgePixels(o, W, H);
      if (px === null) return;
      // median edge 2 px or less: 0.1 (a dense mesh stays light); 4 px: 0.3; 6 px and more: 0.6 (cells read clearly)
      const op = Math.min(0.6, Math.max(0.1, 0.1 + 0.1 * (px - 2)));
      o.material.opacity = Math.min(0.65, op * k);
    });
  }
  const styleable = (o) => o.material && !Array.isArray(o.material) && o.material.color;
  // Flat colours: a surface coloured by a quantity drawn unlit (its own material kept aside), so that its colours are
  // those of the scale; lit, the bright picture lights wash them out. Its owner may change the map meanwhile.
  const coloured = (m) => !!(m && (m.map || m.vertexColors));
  function flatOn(o) {
    const m = o.material;
    const f = new THREE.MeshBasicMaterial({ color: m.color.clone(), map: m.map, vertexColors: m.vertexColors, side: m.side, transparent: m.transparent,
      opacity: m.opacity, clippingPlanes: m.clippingPlanes, polygonOffset: m.polygonOffset, polygonOffsetFactor: m.polygonOffsetFactor, polygonOffsetUnits: m.polygonOffsetUnits });
    o.userData.lit = m; o.material = f;
  }
  function flatOff(o) {
    const m = o.userData.lit, f = o.material;
    m.map = f.map; m.opacity = f.opacity; m.color.copy(f.color); m.clippingPlanes = f.clippingPlanes; m.needsUpdate = true;
    o.material = m; f.dispose(); delete o.userData.lit;
  }
  function flatten() {
    scene.traverse((o) => {
      if (!o.isMesh || !styleable(o) || o.userData.noPicture) return;
      const want = P.on && P.flat && coloured(o.userData.lit || o.material);
      if (want && !o.userData.lit && !o.material.isMeshBasicMaterial) flatOn(o);
      else if (!want && o.userData.lit) flatOff(o);
    });
  }
  // new things in the view (a slice, a layer) take the style as they come
  function restyle() {
    if (!P.on) return;
    flatten();
    const nm = names();
    scene.traverseVisible((o) => {
      if (!styleable(o) || o.userData.noPicture) return;
      if (o.isMesh && !o.material.isMeshBasicMaterial && o.material.flatShading !== undefined) {
        const d = o.userData.pic;
        if (!d || o.geometry !== d.styled || d.version !== versions(d.geometry)) styleMesh(o, nm);
      } else if (o.isLineSegments && o.material.isLineBasicMaterial && !o.material.vertexColors && !o.userData.pic) styleLines(o);
    });
    // (on screen: the edges for the size of the view; a picture tunes them again for its own size)
    const el = renderer.domElement;
    tuneEdges(el.width || el.clientWidth, el.height || el.clientHeight);
  }
  function unstyle() {
    scene.traverse((o) => { if (o.userData.lit) flatOff(o); });
    scene.traverse((o) => {
      const d = o.userData.pic;
      if (!d) return;
      const m = o.material;
      if (o.isMesh) {
        if (o.geometry === d.styled && d.styled !== d.geometry) { d.styled.dispose(); o.geometry = d.geometry; }
        m.color.copy(d.color); m.flatShading = d.flat; if (d.shininess !== undefined) m.shininess = d.shininess; m.needsUpdate = true;
      } else { m.color.copy(d.color); m.opacity = d.opacity; }
      delete o.userData.pic;
    });
  }
  // lights: brighter (light grey reads as light grey) and a key light from above, so that the shapes read
  const ambient = scene.children.find((o) => o.isAmbientLight);
  const head = camera.children.find((o) => o.isDirectionalLight);
  const key = new THREE.DirectionalLight(0xffffff, 0.7); key.position.set(-0.6, 1, 0.4); key.visible = false; camera.add(key);
  const lights0 = { ambient: ambient?.intensity, head: head?.intensity };
  function setStyle(on) {
    P.on = !!on;
    $('#pictureStyle')?.classList.toggle('on', P.on);
    if (ambient) ambient.intensity = P.on ? 1.3 : lights0.ambient;
    if (head) head.intensity = P.on ? 2.0 : lights0.head;
    key.visible = P.on;
    clearInterval(P.timer); P.timer = null;
    if (P.on) { restyle(); P.timer = setInterval(restyle, 400); } else unstyle();
    window.dispatchEvent(new Event('picturestyle'));
  }
  function restyleAll() { if (P.on) { unstyle(); restyle(); } }

  // ------------------------------------------------------------ the camera --
  function cameraNow() {
    return { position: camera.position.toArray(), target: controls.target.toArray(), up: camera.up.toArray(), fov: camera.fov };
  }
  function setCamera(c) {
    if (Array.isArray(c.up) && c.up.length === 3) camera.up.fromArray(c.up);
    if (+c.fov > 1 && +c.fov < 170) camera.fov = +c.fov;
    if (Array.isArray(c.target)) controls.target.fromArray(c.target);
    if (Array.isArray(c.position)) camera.position.fromArray(c.position);
    camera.updateProjectionMatrix(); controls.update(); drawView(); reportCamera();
  }
  // a typed point to look at, the direction kept, the camera as far as a region `width` wide fills the view (G32: a
  // 1 mm region of a 1000 m domain could not be reached by zooming about the screen centre)
  function lookAt(text, width) {
    const p = String(text || '').trim().split(/[\s,;]+/).map(Number);
    if (p.length !== 3 || !p.every(Number.isFinite)) throw new Error('give the point as three numbers: x y z');
    const d = camera.position.clone().sub(controls.target);
    const w = +width;
    const dist = w > 0 ? w / (2 * Math.tan(camera.fov * Math.PI / 360) * Math.max(camera.aspect, 1e-6)) : d.length();
    controls.target.fromArray(p);
    camera.position.copy(controls.target).addScaledVector(d.normalize(), dist);
    camera.near = Math.max(dist / 1000, 1e-9); camera.updateProjectionMatrix();
    controls.update(); drawView(); reportCamera();
  }
  // the whole view seen along a direction ('-z': the camera looks along -z)
  function look(dir) {
    const s = dir[0] === '-' ? -1 : 1, i = 'xyz'.indexOf(dir.slice(-1));
    if (i < 0) return;
    const d = new THREE.Vector3(); d.setComponent(i, -s);
    // looking straight along the up direction: a hair off it (the orbit cannot turn about its own pole)
    if (Math.abs(d.dot(camera.up)) > 0.999) d.addScaledVector(new THREE.Vector3(1, 1, 1).cross(camera.up).normalize(), 1e-3);
    fitView(d);
    if (RP.group) fitAll();
    reportCamera();
  }
  // with the sector repeated: frame the copies too (the tab's own fit knows only the sector)
  function fitAll() {
    const box = new THREE.Box3();
    for (const g of [...repeatSources(), RP.group]) if (g && g.visible) g.traverseVisible((o) => { if (o.isMesh) box.expandByObject(o); });
    if (box.isEmpty()) return;
    const c = box.getCenter(new THREE.Vector3()), r = box.getSize(new THREE.Vector3()).length() / 2;
    const view = renderer.domElement.parentElement;
    const half = THREE.MathUtils.degToRad(camera.fov / 2), aspect = view.clientWidth / Math.max(1, view.clientHeight);
    const fit = Math.min(half, Math.atan(Math.tan(half) * aspect));
    const d = camera.position.clone().sub(controls.target).normalize();
    controls.target.copy(c); camera.position.copy(c).addScaledVector(d, 1.02 * r / Math.sin(fit));
    controls.update(); drawView();
  }
  // Fill the picture with what is shown, seen from where the camera looks: the camera slides across its view and
  // moves along it until the points of the visible surfaces (a sample) fill `fill` of the width or height at the
  // aspect asked for (the tab's own fit frames a bounding sphere: a long blade row ends up small).
  function samplePoints() {
    const pts = [];
    const add = (o) => {
      if (!(o.isMesh || o.isLineSegments) || !o.geometry || !o.geometry.attributes.position || o.userData.noFrame) return;
      const pos = o.geometry.attributes.position, step = Math.max(1, Math.floor(pos.count / 4000));
      // what a clipping plane (the slice's "clip surfaces") cuts away is not in the picture: leave it out of the framing
      const cut = (o.material && !Array.isArray(o.material) && o.material.clippingPlanes) || [];
      o.updateWorldMatrix(true, false);
      for (let i = 0; i < pos.count; i += step) {
        const p = new THREE.Vector3().fromBufferAttribute(pos, i).applyMatrix4(o.matrixWorld);
        if (!cut.some((c) => c.distanceToPoint(p) < 0)) pts.push(p);
      }
    };
    for (const g of [...repeatSources(), RP.group]) if (g && g.visible) g.traverseVisible(add);
    return pts;
  }
  function frameTight(aspect, fill = 0.94) {
    const pts = samplePoints();
    if (pts.length < 4) return false;
    aspect = aspect || camera.aspect;
    const tanV = Math.tan(THREE.MathUtils.degToRad(camera.fov / 2)), tanH = tanV * aspect;
    for (let it = 0; it < 6; it++) {
      camera.updateMatrixWorld(true);
      const inv = camera.matrixWorldInverse;
      let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity, zn = Infinity;
      for (const p of pts) {
        _v.copy(p).applyMatrix4(inv);
        const d = -_v.z;
        if (d <= 1e-9) continue;
        const sx = _v.x / d / tanH, sy = _v.y / d / tanV;
        if (sx < x0) x0 = sx; if (sx > x1) x1 = sx; if (sy < y0) y0 = sy; if (sy > y1) y1 = sy;
        if (d < zn) zn = d;
      }
      if (!isFinite(x0)) return false;
      const dist = camera.position.distanceTo(controls.target);
      const right = new THREE.Vector3().setFromMatrixColumn(camera.matrixWorld, 0), up = new THREE.Vector3().setFromMatrixColumn(camera.matrixWorld, 1);
      const fwd = controls.target.clone().sub(camera.position).normalize();
      // slide to the middle (at the target's depth), then move along the view by the share the extent is off
      const cx = (x0 + x1) / 2, cy = (y0 + y1) / 2;
      const shift = right.multiplyScalar(cx * dist * tanH).add(up.multiplyScalar(cy * dist * tanV));
      camera.position.add(shift); controls.target.add(shift);
      const ext = Math.max((x1 - x0) / 2, (y1 - y0) / 2) / fill;
      const nd = Math.max(dist * ext, 1e-6);
      camera.position.copy(controls.target).addScaledVector(fwd, -nd);
      if (Math.abs(ext - 1) < 0.01 && Math.abs(cx) < 0.01 && Math.abs(cy) < 0.01) break;
    }
    camera.updateProjectionMatrix(); controls.update();
    return true;
  }
  function frame() { if (frameTight()) { drawView(); reportCamera(); } }
  // the camera, for the assistant's viewer action getCamera (posted after a move ends, not on every frame)
  let camTimer = null;
  function reportCamera() {
    clearTimeout(camTimer);
    camTimer = setTimeout(() => {
      post('viewer_camera', { camera: Object.assign(cameraNow(), { case: S.case || null, mode: S.mode || 'mesher' }) }).catch(() => {});
    }, 600);
  }
  controls.addEventListener('end', reportCamera);
  async function views() {
    if (!S.case) return {};
    try { return (await api('results/views', { case: S.case })).views || {}; } catch (e) { return {}; }
  }
  async function applyNamed(name) {
    const v = (await views())[name];
    if (!v) throw new Error('no saved view "' + name + '" in this case');
    setCamera(v);
  }
  // the assistant's viewer action camera with position/target/up, look or view
  function cameraAction(v) {
    if (v.look) look(v.look);
    else if (v.view) applyNamed(v.view).catch((e) => toast(e.message, 6000));
    else setCamera(v);
  }

  // ------------------------------------------------- the sector repeated --
  // Copies of what the tab shows (the Mesh tab's surfaces and slice, the Results tab's layers) turned round the
  // machine's axis by the sector angle (tools/post/turbo.py setup: axis, origin, sectorAngle): n in all, the
  // sector itself included. The copies share the geometry and the materials; they follow the view as it changes.
  const RP = { n: 1, setup: null, case: null, mode: null, sig: '', group: null, timer: null };
  function repeatSources() {
    const g = ctx.groups;
    if (S.mode === 'results') return [g.res];
    if (!S.mode || S.mode === 'mesher') return [g.mesh, g.geom, g.slice];
    return [];
  }
  function repeatTick() {
    const on = RP.n > 1 && RP.setup && RP.case === S.case && RP.mode === (S.mode || 'mesher');
    if (!on) { if (RP.group) { scene.remove(RP.group); RP.group = null; RP.sig = ''; } return; }
    const items = [];
    for (const g of repeatSources()) if (g && g.visible) g.traverseVisible((o) => { if ((o.isMesh || o.isLineSegments) && !o.userData.repeatCopy) items.push(o); });
    const sig = RP.n + '|' + items.map((o) => o.id + ':' + o.geometry.id + ':' + o.material.id).join(',');
    if (sig === RP.sig) return;
    RP.sig = sig;
    if (RP.group) scene.remove(RP.group);
    RP.group = new THREE.Group(); RP.group.userData.repeatCopy = true;
    const axis = new THREE.Vector3().fromArray(RP.setup.axis).normalize(), o0 = new THREE.Vector3().fromArray(RP.setup.origin);
    const step = THREE.MathUtils.degToRad(RP.setup.sectorAngle);
    for (let k = 1; k < RP.n; k++) {
      const M = new THREE.Matrix4().makeTranslation(o0.x, o0.y, o0.z)
        .multiply(new THREE.Matrix4().makeRotationAxis(axis, k * step)).multiply(new THREE.Matrix4().makeTranslation(-o0.x, -o0.y, -o0.z));
      for (const it of items) {
        const c = it.isMesh ? new THREE.Mesh(it.geometry, it.material) : new THREE.LineSegments(it.geometry, it.material);
        it.updateWorldMatrix(true, false);
        c.matrixAutoUpdate = false; c.matrix.multiplyMatrices(M, it.matrixWorld); c.matrixWorldNeedsUpdate = true;
        c.userData.repeatCopy = true; c.userData.noPicture = true; c.renderOrder = it.renderOrder;
        RP.group.add(c);
      }
    }
    scene.add(RP.group);
  }
  // n copies in all (1: the sector only); setup: the case's turbomachinery setup when the caller has it
  async function repeat(n, setup) {
    n = Math.max(1, Math.min(720, Math.round(+n || 1)));
    if (n > 1 && (!setup || RP.case !== S.case)) setup = setup || (await api('results/turbo_setup', { case: S.case })).setup;
    if (n > 1 && !(setup && setup.sectorAngle > 0)) throw new Error('the sector angle of this case is not known');
    Object.assign(RP, { n, setup: setup || RP.setup, case: S.case, mode: S.mode || 'mesher', sig: '' });
    clearInterval(RP.timer); RP.timer = null;
    repeatTick();
    if (n > 1) { RP.timer = setInterval(repeatTick, 500); fitAll(); }
  }

  // ------------------------------------------------------------ the picture --
  // The view drawn again at w x h device pixels (the canvas taken to that size for one frame, the page around it
  // left as it is), with the background asked for; in the Results tab with its colour scale drawn in.
  // height: a picture of another shape than the view (width x height); fill: framed to fill it (frameTight),
  // the view on screen left as it was
  function render(scale, width, background, height, fill) {
    const view = renderer.domElement.parentElement;
    const w0 = view.clientWidth, h0 = view.clientHeight, pr0 = renderer.getPixelRatio();
    const gl = renderer.getContext();
    const maxDim = Math.min(gl.getParameter(gl.MAX_RENDERBUFFER_SIZE), gl.getParameter(gl.MAX_VIEWPORT_DIMS)[0], 8192);
    let W = Math.round(width > 0 ? width : w0 * scale), H = Math.round(height > 0 && width > 0 ? height : W * h0 / Math.max(1, w0));
    const k = Math.min(1, maxDim / Math.max(W, H)); W = Math.floor(W * k); H = Math.floor(H * k);
    const clear = renderer.getClearColor(new THREE.Color()), alpha = renderer.getClearAlpha();
    const bg = BG[background];
    const cam0 = fill ? cameraNow() : null;
    let url, got;
    try {
      if (bg) renderer.setClearColor(new THREE.Color(bg), 1);
      renderer.setPixelRatio(1); renderer.setSize(W, H, false);
      camera.aspect = W / H; camera.updateProjectionMatrix(); controls.update();
      if (fill) frameTight(W / H);
      // near and far for this camera (drawView keeps them for the view on screen)
      const dist = camera.position.distanceTo(controls.target);
      if (fill && camera.near > dist / 50) { camera.near = dist / 200; camera.updateProjectionMatrix(); }
      tuneEdges(W, H);
      renderer.setViewport(0, 0, W, H); renderer.setScissorTest(false);
      renderer.render(scene, camera);
      got = [gl.drawingBufferWidth, gl.drawingBufferHeight];
      let canvas = renderer.domElement;
      if (S.mode === 'results' && MODES.results && MODES.results.snapshot) {
        canvas = MODES.results.snapshot(Object.assign({ time: P.time }, bg ? { background: bg, ink: background === 'dark' ? '#e8eaed' : '#111111' } : {}));
      }
      url = canvas.toDataURL('image/png');
    } finally {
      renderer.setClearColor(clear, alpha);
      renderer.setPixelRatio(pr0); renderer.setSize(w0, h0);
      if (cam0) { camera.up.fromArray(cam0.up); controls.target.fromArray(cam0.target); camera.position.fromArray(cam0.position); controls.update(); }
      camera.aspect = w0 / Math.max(1, h0); camera.updateProjectionMatrix();
      drawView();
      const el = renderer.domElement; tuneEdges(el.width, el.height);
    }
    return { url, width: got[0], height: got[1], asked: [W, H] };
  }
  function defaultName() {
    const c = S.case ? rel(S.case).split('/').pop() : 'view';
    return (c + '_' + (S.mode || 'mesh')).replace(/[^A-Za-z0-9_.-]/g, '_');
  }
  function sizeText() {
    const view = renderer.domElement.parentElement;
    const w = P.width > 0 ? +P.width : Math.round(view.clientWidth * P.scale);
    return w + ' x ' + (P.width > 0 && P.height > 0 ? +P.height : Math.round(w * view.clientHeight / Math.max(1, view.clientWidth))) + ' px';
  }
  async function picture(save, name0) {
    const r = render(P.scale, +P.width || 0, P.background, +P.height || 0, P.fill);
    const name = (name0 || $('#picName')?.value || P.name || defaultName()).trim();
    P.name = name;
    const short = r.width < r.asked[0] || r.height < r.asked[1] ? ` (the graphics card drew ${r.width} x ${r.height} only)` : '';
    if (!save) {
      const a = document.createElement('a'); a.href = r.url; a.download = name.replace(/\.png$/i, '') + '.png'; a.click();
      toast(`Picture ${r.width} x ${r.height} px downloaded${short}`, 6000);
      return;
    }
    if (!S.case) throw new Error('open a case first: the picture is saved into its folder');
    const d = await post('results/picture', { case: S.case, name, image: r.url });
    toast(`Saved ${r.width} x ${r.height} px: ${d.png}${short}`, 12000);
    reportCamera();
    return Object.assign({ width: r.width, height: r.height }, d);
  }
  // the assistant's viewer action "picture": the style, the shape, the view and the sector repeated, then (save)
  // a picture into the case, as the dialog does. v: {style, colours, background, scale, width, height, fill, flat,
  // time, look, view (a saved view), camera, repeat (copies, or 'wheel'), frame, save (a name)}
  async function action(v) {
    if (v.style !== undefined) setStyle(!!v.style);
    if (v.colours) { P.colours = v.colours === 'pastel' ? 'pastel' : 'grey'; restyleAll(); }
    if (v.background) { P.background = BG[v.background] || v.background === 'screen' ? v.background : 'white'; restyleAll(); }
    if (v.scale) P.scale = Math.max(1, Math.min(4, +v.scale || 2));
    if (v.width !== undefined) P.width = +v.width > 0 ? String(Math.round(+v.width)) : '';
    if (v.height !== undefined) P.height = +v.height > 0 ? String(Math.round(+v.height)) : '';
    if (v.fill !== undefined) P.fill = !!v.fill;
    if (v.flat !== undefined) { P.flat = !!v.flat; flatten(); }
    if (v.time !== undefined) P.time = !!v.time;
    if (v.repeat !== undefined) {
      if (v.repeat === 'wheel') {
        const s = (await api('results/turbo_setup', { case: S.case })).setup;
        if (!(s && s.sectorAngle > 0)) throw new Error('the sector angle of this case is not known');
        await repeat(Math.round(360 / s.sectorAngle), s);
      } else await repeat(+v.repeat || 1);
    }
    if (v.look) look(v.look);
    if (v.view) await applyNamed(v.view);
    if (v.camera) setCamera(v.camera);
    if (v.frame) frame();
    if (P.on) restyle();
    if (v.save) return picture(true, String(v.save));
    reportCamera();
    return { camera: cameraNow() };
  }

  // ------------------------------------------------------------ the dialog --
  async function open() {
    const vs = await views();
    const seg = (id, opts, cur) => `<span class="seg" id="${id}">` + opts.map(([v, l]) => `<button data-v="${v}" class="${String(v) === String(cur) ? 'active' : ''}">${l}</button>`).join('') + '</span>';
    modal(`<h3>Picture and views</h3>
      <div class="row"><label>Style</label><label class="small"><input type="checkbox" id="picStyle"${P.on ? ' checked' : ''}> picture style</label>
        ${seg('picColours', [['grey', 'grey'], ['pastel', 'pastel per patch']], P.colours)}</div>
      <div class="row"><label></label><label class="small" title="surfaces coloured by a quantity drawn unlit: the colours exactly as in the scale"><input type="checkbox" id="picFlat"${P.flat ? ' checked' : ''}> flat colours</label>
        <label class="small" title="the solution time (or iteration) written on the picture"><input type="checkbox" id="picTime"${P.time ? ' checked' : ''}> time on the picture</label></div>
      <div class="row"><label>Background</label>${seg('picBg', [['white', 'white'], ['dark', 'dark'], ['screen', 'as on screen']], P.background)}</div>
      <div class="row"><label>Size</label>${seg('picScale', [[1, '1x'], [2, '2x'], [3, '3x'], [4, '4x']], P.width ? 0 : P.scale)}
        <input type="number" id="picWidth" placeholder="or width px" min="100" max="8192" step="1" value="${esc(P.width)}" style="width:7em">
        <input type="number" id="picHeight" placeholder="height px" min="100" max="8192" step="1" value="${esc(P.height)}" style="width:6.5em" title="with a width: a picture of this shape (empty: the shape of the view)">
        <span class="muted small" id="picSize">${sizeText()}</span></div>
      <div class="row"><label>Framing</label><label class="small"><input type="checkbox" id="picFill"${P.fill ? ' checked' : ''}> fill the picture with what is shown</label>
        <button class="btn ghost" id="picFrame" title="the view on screen framed tightly round what is shown">Frame now</button></div>
      <div class="row"><label>Name</label><input id="picName" value="${esc(P.name || defaultName())}" style="width:16em"> <span class="muted small">into &lt;case&gt;/pictures/</span></div>
      <div class="row"><label>Look along</label><span class="seg" id="picLook">${['+x', '-x', '+y', '-y', '+z', '-z'].map((d) => `<button data-v="${d}">${d.replace('-', '−')}</button>`).join('')}</span></div>
      <div class="row"><label>Look at</label><input id="picAt" placeholder="x y z" spellcheck="false" style="width:12em" title="the point the view turns about, kept in the middle">
        <input type="number" id="picAtWidth" placeholder="width m" min="0" step="any" style="width:7em" title="the width of the region shown there (empty: the distance stays)">
        <button class="btn ghost" id="picAtGo">Go</button></div>
      <div class="row"><label>Saved views</label><select id="picViews" style="min-width:10em">${Object.keys(vs).map((n) => `<option>${esc(n)}</option>`).join('') || '<option value="">(none yet)</option>'}</select>
        <button class="btn ghost" id="picViewGo">Show</button><button class="btn ghost" id="picViewDel">Forget</button></div>
      <div class="row"><label></label><input id="picViewName" placeholder="name of this view" style="width:12em"> <button class="btn ghost" id="picViewSave">Keep this view</button></div>
      <div class="row"><label>Repeat sector</label><input type="number" id="picRepeat" min="1" max="720" value="${RP.case === S.case ? RP.n : 1}" style="width:5em" title="copies round the machine's axis, the sector included (1: off)">
        <button class="btn ghost" id="picWheel">Full annulus</button> <span class="muted small" id="picRepeatNote"></span></div>
      <p class="muted small">The picture is drawn again at its size (thin lines stay one pixel wide), without the axes and the panels around the view.
        Views are kept with the case and shared by the Mesh and Results tabs.</p>`,
    [['Save into the case', () => picture(true)], ['Download', () => picture(false)], ['Close', null]]);
    const pick = (id, fn) => document.querySelectorAll('#' + id + ' button').forEach((b) => b.onclick = () => {
      document.querySelectorAll('#' + id + ' button').forEach((x) => x.classList.toggle('active', x === b)); fn(b.dataset.v);
    });
    pick('picColours', (v) => { P.colours = v; restyleAll(); });
    pick('picBg', (v) => { P.background = v; restyleAll(); });
    pick('picScale', (v) => { P.scale = +v; P.width = ''; $('#picWidth').value = ''; $('#picSize').textContent = sizeText(); });
    $('#picWidth').oninput = () => { P.width = $('#picWidth').value; $('#picSize').textContent = sizeText(); };
    $('#picHeight').oninput = () => { P.height = $('#picHeight').value; $('#picSize').textContent = sizeText(); };
    $('#picFill').onchange = () => { P.fill = $('#picFill').checked; };
    $('#picFlat').onchange = () => { P.flat = $('#picFlat').checked; flatten(); drawView(); };
    $('#picTime').onchange = () => { P.time = $('#picTime').checked; };
    $('#picFrame').onclick = () => frame();
    $('#picStyle').onchange = () => setStyle($('#picStyle').checked);
    document.querySelectorAll('#picLook button').forEach((b) => b.onclick = () => look(b.dataset.v));
    $('#picAt').value = controls.target.toArray().map((x) => +x.toPrecision(6)).join(' ');
    $('#picAtGo').onclick = () => { try { lookAt($('#picAt').value, $('#picAtWidth').value); } catch (e) { toast(e.message, 5000); } };
    const refill = (v) => { $('#picViews').innerHTML = Object.keys(v).map((n) => `<option>${esc(n)}</option>`).join('') || '<option value="">(none yet)</option>'; };
    $('#picViewGo').onclick = () => { const n = $('#picViews').value; if (n) applyNamed(n).catch((e) => toast(e.message, 6000)); };
    $('#picViewDel').onclick = async () => {
      const n = $('#picViews').value; if (!n) return;
      try { refill((await post('results/view', { case: S.case, name: n, remove: true })).views); } catch (e) { toast('Error: ' + e.message, 6000); }
    };
    const rep = async (n) => {
      $('#picRepeatNote').textContent = 'reading the case…';
      try {
        if (n === 'wheel') {
          const s = RP.case === S.case && RP.setup ? RP.setup : (await api('results/turbo_setup', { case: S.case })).setup;
          if (!(s && s.sectorAngle > 0)) throw new Error('the sector angle of this case is not known');
          await repeat(Math.round(360 / s.sectorAngle), s);
        } else await repeat(n);
        $('#picRepeat').value = RP.n;
        $('#picRepeatNote').textContent = RP.n > 1 ? `${RP.n} x ${+(+RP.setup.sectorAngle).toPrecision(5)}° about (${RP.setup.axis.map((x) => +x.toFixed(3)).join(', ')})` : '';
      } catch (e) { $('#picRepeatNote').textContent = e.message; }
    };
    $('#picRepeat').onchange = () => rep(+$('#picRepeat').value);
    $('#picWheel').onclick = () => rep('wheel');
    $('#picViewSave').onclick = async () => {
      const n = $('#picViewName').value.trim();
      if (!S.case) return toast('open a case first', 4000);
      if (!n) return toast('give the view a name', 4000);
      try { refill((await post('results/view', { case: S.case, name: n, camera: cameraNow() })).views); $('#picViews').value = n; toast('View "' + n + '" kept with the case', 4000); } catch (e) { toast('Error: ' + e.message, 6000); }
    };
  }
  $('#pictureStyle').onclick = () => setStyle(!P.on);
  $('#pictureOpen').onclick = () => open().catch((e) => toast('Error: ' + e.message, 6000));
  return { cameraNow, setCamera, cameraAction, look, lookAt, render, setStyle, open, applyNamed, repeat, frame, frameTight, action, picture, state: P };
}
