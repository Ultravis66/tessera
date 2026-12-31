// SPDX-License-Identifier: GPL-3.0-or-later
// The Mesher tab's view: select parts by a click, fit them, turn about a picked point; the slice position's number
// box; the names of patches with layer settings of their own.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    const { S, THREE, camera, controls, renderer, PIVOT, PICKED } = ctx;
    await t.until(() => S.case && S.patches.size, 'a mesh');
    const el = renderer.domElement; const rect = () => el.getBoundingClientRect();
    const ev = (type, x, y, more = {}) => el.dispatchEvent(new PointerEvent(type, { clientX: x, clientY: y, button: 0, buttons: type === 'pointerup' ? 0 : 1, pointerId: 7, bubbles: true, cancelable: true, ...more }));
    const clickAt = (x, y, more) => { ev('pointerdown', x, y, more); ev('pointerup', x, y, more); };
    const drag = (x, y, dx, dy) => { ev('pointerdown', x, y); for (let i = 1; i <= 5; i++) ev('pointermove', x + dx * i / 5, y + dy * i / 5); ev('pointerup', x + dx, y + dy); };
    const pixel = (p) => { camera.updateMatrixWorld(); const q = p.clone().project(camera), r = rect(); return [r.left + (q.x + 1) / 2 * r.width, r.top + (1 - q.y) / 2 * r.height]; };
    const names = () => [...PICKED].map((p) => p.name).join(' ');
    const row = (n) => t.all('#patchList .item').find((d) => d.shownPart && d.shownPart.name === n);
    const centre = (p) => new THREE.Box3().setFromObject(p.mesh).getCenter(new THREE.Vector3());

    // ---- select in the list, and fit
    const walls = [...S.patches.values()].filter((p) => p.type === 'wall' && p.mesh.visible); const [a, b] = walls.concat([...S.patches.values()]);
    t.check(t.one('#fitTicked').textContent === 'Fit selected' && t.one('#fitTicked').offsetWidth > 0, 'the Mesher tab has a Fit selected button');
    t.click('#fitTicked');
    t.check(!t.one('#toast').hidden && /Select a part/.test(t.one('#toast').textContent), 'with nothing selected it says what to do');
    t.click(t.one('.name', row(a.name)));
    t.check(names() === a.name && row(a.name).classList.contains('sel'), 'a click on a name selects that part (' + names() + ')');
    t.check(a.mesh.material.emissive.getHex() !== 0 && b.mesh.material.emissive.getHex() === 0, 'it is highlighted in the view, the others are not');
    t.check([...S.patches.values()].every((p) => p.visible), 'and the other parts stay on screen');
    t.click('#fitTicked');
    t.check(controls.target.distanceTo(centre(a)) < 1e-6 * camera.position.length() + 1e-9, 'Fit selected centres the view on it');
    t.one('.name', row(b.name)).dispatchEvent(new MouseEvent('click', { ctrlKey: true, bubbles: true }));
    t.check(PICKED.size === 2, 'Ctrl+click adds a second part (' + names() + ')');
    t.click('#fitTicked');
    const both = new THREE.Box3().setFromObject(a.mesh).expandByObject(b.mesh).getCenter(new THREE.Vector3());
    t.check(controls.target.distanceTo(both) < 1e-6, 'and both are fitted');

    // ---- select in the view
    ctx.pickPart(null, false); t.check(!PICKED.size && !t.one('#patchList .item.sel'), 'nothing is selected any more');
    ctx.fitView(null, false, a.mesh); await t.sleep(100);
    // (the others hidden: an outer box can be solid, and cover it)
    for (const p of S.patches.values()) if (p !== a) t.change(t.one('input[type=checkbox]', row(p.name)), false);
    // a point of the first wall that is on screen and in front
    const pos = a.mesh.geometry.getAttribute('position'), ix = a.mesh.geometry.index; let at = null, p3 = null; const ray = new THREE.Raycaster(); const r = rect();
    for (let i = 0; i < ix.count && !at; i += 3 * Math.max(1, Math.floor(ix.count / 3 / 200))) {
      const p = new THREE.Vector3(); for (let j = 0; j < 3; j++) p.add(new THREE.Vector3().fromBufferAttribute(pos, ix.getX(i + j))); p.divideScalar(3);
      const [x, y] = pixel(p); if (x < r.left + 5 || x > r.right - 5 || y < r.top + 60 || y > r.bottom - 5) continue;
      ray.setFromCamera(new THREE.Vector2((x - r.left) / r.width * 2 - 1, 1 - (y - r.top) / r.height * 2), camera);
      const solid = ray.intersectObjects([...S.patches.values()].filter((q) => q.mesh.visible && q.opacity > 0.5).map((q) => q.mesh), false)[0];
      if (solid && solid.object === a.mesh && solid.point.distanceTo(p) < 1e-3 * camera.position.distanceTo(p)) { at = [x, y]; p3 = p; }
    }
    t.check(!!at, 'a point of ' + a.name + ' on the screen');
    clickAt(...at); t.check(names() === a.name, 'a click in the view selects the part under it (' + names() + ')');
    const before = camera.position.clone(); drag(at[0], at[1], 40, 25);
    t.check(names() === a.name && camera.position.distanceTo(before) > 0, 'a drag turns the view and leaves the selection');

    // ---- the rotation point
    ctx.fitView(null, false, a.mesh); await t.sleep(100); const at2 = pixel(p3);
    t.click('#pickPivot'); t.check(PIVOT.picking && t.one('#viewport').classList.contains('picking'), 'Rotation point waits for a click');
    window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape' })); t.check(!PIVOT.picking && !PIVOT.at, 'Esc stops it');
    ctx.pickPart(null, false); t.click('#pickPivot'); clickAt(...at2);
    t.check(PIVOT.at && PIVOT.at.distanceTo(p3) < 0.01 * camera.position.distanceTo(p3), 'the click sets the rotation point on the surface');
    t.check(!PICKED.size, 'and selects nothing');
    const p0 = pixel(PIVOT.at), d0 = camera.position.distanceTo(PIVOT.at), u0 = camera.position.clone();
    drag(r.left + r.width * 0.3, r.top + r.height * 0.6, 150, -70); controls.update();
    const p1 = pixel(PIVOT.at);
    t.check(camera.position.distanceTo(u0) > 0.1 * d0, 'a drag turns the view');
    t.check(Math.hypot(p1[0] - p0[0], p1[1] - p0[1]) < 1, 'the point stays where it is on the screen (moved ' + Math.hypot(p1[0] - p0[0], p1[1] - p0[1]).toFixed(3) + ' pixels)');
    t.check(Math.abs(camera.position.distanceTo(PIVOT.at) / d0 - 1) < 1e-6, 'at the same distance');
    t.click('#pickPivot'); t.check(!PIVOT.at && t.one('#pickPivot').textContent === 'Rotation point', 'a second click on the button takes it away');
    const tg = controls.target.clone(); drag(r.left + r.width * 0.3, r.top + r.height * 0.6, 60, 20);
    t.check(controls.target.distanceTo(tg) < 1e-9, 'then the view turns about its middle again');

    // ---- the slice position
    t.click(t.all('#tabs button').find((x) => x.dataset.tab === 'mesh')); t.one('#meshSliceControls').hidden = false; await t.sleep(50);
    const num = t.one('#slicePosNum'); const c = document.createElement('canvas').getContext('2d'); c.font = getComputedStyle(num).font;
    t.check(num.clientWidth - 32 >= c.measureText('-0.0123456').width, 'the slice position has room for -0.0123456 beside its arrows (' + num.clientWidth + ' px)');
    const s = t.one('#slicePos'); t.check(+num.step > 0 && +num.step <= (s.dataset.hi - s.dataset.lo) / 1000, 'its arrows step with the size of the model (' + num.step + ' of ' + (s.dataset.hi - s.dataset.lo).toPrecision(3) + ')');

    // ---- names of patches with layers of their own
    app.setMode('mesher'); t.click(t.all('#tabs button').find((x) => x.dataset.tab === 'settings')); await t.sleep(300);
    const own = t.all('.ownName'); const has = Object.keys((S.meshDict.boundaryLayers || {}).patchBoundaryLayers || {});
    if (has.length) {
      t.check(has.every((n) => own.some((x) => x.textContent === n)), 'every patch with layer settings of its own is named (' + has.join(' ') + ')');
      const [R, G, B] = getComputedStyle(own[0]).color.match(/\d+/g).map(Number); t.check(R > 180 && G < 110 && B < 110, 'in red (' + getComputedStyle(own[0]).color + ')');
    } else t.note('this case has no patch with layer settings of its own');
  });
  t.finish();
}
