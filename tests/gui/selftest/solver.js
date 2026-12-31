// SPDX-License-Identifier: GPL-3.0-or-later
// The Solver tab on a meshed case with a finished run: the form, a changed value, selecting
// patches, the write and file dialogs, and the run monitor. Ends in the boundaries view.
import { harness } from './lib.js';

export async function run(ctx, app, endInMonitor) {
  const t = harness();
  await t.guard(async () => {
    const { S, groups } = ctx;
    await t.until(() => app.MODES.solve, 'the solver module');
    if (!t.check(!!app.MODES.solve, 'solver module loaded' + (S.modeError ? ' (' + S.modeError + ')' : ''))) return;
    app.setMode('solve');
    const panel = t.one('#solvePanel');
    await t.until(() => t.all('details[data-sec]', panel).length > 0, 'the setup form');
    const sections = t.all('details[data-sec]', panel).map((d) => d.dataset.sec);
    t.check(sections.join(',') === 'physics,fluid,rotation,boundaries,initial,startup,numerics,xSchemes,xLinearsolvers,xRelaxation,xAlgorithm,extras,run,xFilesandcores,monitors,scenes,files', 'sections: ' + sections.join(', '));
    const patches = t.all('details.bpatch', panel).map((d) => d.dataset.patch);
    t.check(patches.length >= 3, 'boundary patches listed: ' + patches.join(', '));
    await t.until(() => groups.solve.children.length > 0, 'the patch surfaces');
    t.check(groups.solve.children.length === 2 * patches.length, 'one surface and one edge set per patch in the view (' + groups.solve.children.length + ')');
    t.check(groups.solve.visible && !groups.mesh.visible, 'the solver view shows its own surfaces');
    t.check(!t.one('#solveBar').hidden, 'the Boundaries / Monitor switch is shown');

    // change a value and see it come back from the server
    const inlet = patches.find((p) => /inlet/i.test(p));
    t.click(t.one('details.bpatch[data-patch="' + inlet + '"] summary'));
    await t.until(() => t.one('details.bpatch[data-patch="' + inlet + '"]').open, 'the inlet inputs to open');
    t.check(t.one('details.bpatch[data-patch="' + inlet + '"]').classList.contains('sel'), 'clicking a patch row selects it');
    const speedSel = '[data-path="boundaries.' + inlet + '.speed"]';
    const before = t.one(speedSel) ? t.one(speedSel).value : null;
    if (t.check(before !== null, 'the inlet has a speed input (' + before + ')')) {
      t.change(t.one(speedSel), '3.25');
      await t.until(() => t.one(speedSel) && t.one(speedSel).value === '3.25' && document.activeElement !== null, 'the new speed');
      await t.sleep(500);
      t.check(t.one(speedSel).value === '3.25', 'a changed value is kept after the redraw');
      t.change(t.one(speedSel), 'abc');
      await t.sleep(800);
      t.check(t.one(speedSel).value === '3.25', 'a wrong entry is refused and the old value returns (' + t.one(speedSel).value + ')');
      t.change(t.one(speedSel), before);
      await t.sleep(800);
    }
    // a choice that changes the form
    const time = t.one('[data-path="physics.time"]');
    const timeBefore = time.value;
    t.change(time, 'transient');
    await t.until(() => !!t.one('[data-path="run.endTime"]') || (t.one('details[data-sec="run"]') && !t.one('details[data-sec="run"]').open), 'the transient run fields');
    t.check(!!t.one('[data-path="run.endTime"]'), 'switching to transient shows an end time instead of iterations');
    t.change(t.one('[data-path="physics.time"]'), timeBefore);
    await t.until(() => !!t.one('[data-path="run.iterations"]'), 'the steady run fields');
    t.check(!!t.one('[data-path="run.iterations"]'), 'switching back restores iterations');

    // a transition model: its fields, the held stream, the pressure solve; and back
    const model = () => t.one('[data-path="physics.turbulence"]');
    const was = model().value;
    for (const [name, field] of [['kOmegaSSTLM', 'gammaInt'], ['kkLOmega', 'kl']]) {
      t.change(model(), name);
      await t.until(() => !!t.one('[data-path="physics.holdTurbulence"]') && panel.textContent.includes(field), name);
      t.check(model().value === name && !!t.one('[data-path="physics.holdTurbulence"]') && panel.textContent.includes(field), 'turbulence model ' + name + ': its fields and "Hold the incoming turbulence"');
    }
    t.change(model(), was);
    await t.until(() => !t.one('[data-path="physics.holdTurbulence"]'), 'the model before');
    t.check(model().value === was && !t.one('[data-path="physics.holdTurbulence"]'), 'back to ' + was + ': nothing to hold');
    t.check(!!t.one('[data-path="numerics.pressureRelTol"]'), 'Numerics has "Pressure solve, down to"');
    // motion: prescribed (RBM) and by the flow (DFBI) each show their fields only when ticked
    const rbm = () => t.one('[data-path="physics.rotation"]'), dfbi = () => t.one('[data-path="physics.bodyMotion"]');
    // (the form has just been drawn again: under load the motion choices come a moment after the run fields)
    await t.until(() => !!rbm() && !!dfbi(), 'the motion choices');
    t.check(!!rbm() && !!dfbi() && !rbm().checked && !dfbi().checked && !t.one('[data-path="physics.rotationMethod"]') && !t.one('[data-path="physics.bodyMass"]'),
      'Motion offers prescribed motion (RBM) and a body moved by the flow (DFBI); unticked, neither shows its fields');
    t.change(dfbi(), true);
    await t.until(() => !!t.one('[data-path="physics.bodyMass"]'), 'the body\'s fields');
    t.check(!!t.one('[data-path="physics.bodyPatches"]') && !!t.one('[data-path="physics.bodyCentre"]') && !!t.one('[data-path="physics.bodyInertia"]')
      && !!t.one('[data-path="physics.bodyInertiaProducts"]') && !!t.one('[data-path="physics.bodyFreeX"]') && !!t.one('[data-path="physics.bodyTurnZ"]')
      && !t.one('[data-path="physics.rotationMethod"]'), 'DFBI ticked: the body\'s walls, mass, centre of mass, inertia matrix and free directions; no RBM fields');
    const boxes = t.all('[data-path="physics.bodyInertia"] input, [data-path="physics.bodyInertiaProducts"] input').length
      || t.all('input[data-path^="physics.bodyInertia"]').length;
    t.check(boxes === 6, 'the inertia matrix has six boxes (' + boxes + ')');
    // axes: global, or a coordinate system fixed to the body, which shows only when chosen
    const axes = (k) => t.one('[data-path="physics.' + k + 'Axes"]'), axesX = (k) => t.one('[data-path="physics.' + k + 'AxesX"]');
    t.check(!!axes('body') && axes('body').value === 'global' && !axesX('body'), 'the body\'s values are along the model\'s axes to begin with; no body system shown');
    t.change(axes('body'), 'body');
    await t.until(() => !!axesX('body'), 'the body\'s coordinate system');
    t.check(!!t.one('[data-path="physics.bodyAxesOrigin"]') && !!t.one('[data-path="physics.bodyAxesY"]'), 'body-fixed axes chosen: the origin and two directions of the body\'s system');
    t.change(axes('body'), 'global');
    await t.until(() => !axesX('body'), 'the body\'s coordinate system gone');
    t.change(dfbi(), false);
    await t.until(() => !t.one('[data-path="physics.bodyMass"]'), 'the body\'s fields gone');
    t.change(rbm(), true);
    await t.until(() => !!t.one('[data-path="physics.rotationMethod"]'), 'the rotation fields');
    t.check(!!t.one('[data-path="physics.rotationMethod"]') && !t.one('[data-path="physics.bodyMass"]'), 'RBM ticked: its fields, none of the body\'s');
    t.check(!!axes('rotation') && axes('rotation').value === 'global' && !axesX('rotation'), 'the prescribed rotation has the same choice of axes');
    // a body given by its walls: its own fields, and the button that makes the meshes for its later places
    const method = () => t.one('[data-path="physics.rotationMethod"]');
    t.change(method(), 'walls');
    await t.until(() => !!t.one('[data-path="physics.rotationPatches"]'), 'the fields of a body given by its walls');
    t.check(!!t.one('[data-path="physics.rotationTravel"]') && !!t.one('[data-path="physics.remeshInterval"]') && !t.one('[data-path="physics.rotationZone"]'),
      'method "a body given by its walls": its walls, the velocity of travel, how often the mesh is replaced; no zone');
    t.check(!t.one('button[data-action="remesh"]'), 'no mesh is replaced yet: no button to make meshes');
    t.change(method(), 'frame');
    await t.until(() => !t.one('[data-path="physics.rotationPatches"]') && !!t.one('[data-path="physics.rotationZone"]'), 'the rotating frame\'s fields again');
    t.change(axes('rotation'), 'body');
    await t.until(() => !!axesX('rotation'), 'the body\'s coordinate system for the rotation');
    t.check(!!t.one('[data-path="physics.rotationAxesOrigin"]') && !!t.one('[data-path="physics.rotationAxesY"]'), 'body-fixed chosen: its origin and directions show');
    t.change(axes('rotation'), 'global');
    await t.until(() => !axesX('rotation'), 'gone again');
    t.change(rbm(), false);
    await t.until(() => !t.one('[data-path="physics.rotationMethod"]'), 'the rotation fields gone');
    // a steady run can end when the monitored values have stopped changing
    const steady = () => t.one('[data-path="run.steadyStop"]');
    t.check(!!steady() && steady().checked && !!t.one('[data-path="run.steadyWindow"]') && !!t.one('[data-path="run.steadyBand"]'),
      'a steady run offers "stop when the monitored values are steady", on, with its window and band');
    t.change(steady(), false);
    await t.until(() => !!steady() && !steady().checked && !t.one('[data-path="run.steadyWindow"]'), 'the option off');
    t.check(!t.one('[data-path="run.steadyWindow"]') && !t.one('[data-path="run.steadyBand"]'), 'switched off, its window and band are gone');
    t.change(steady(), true);
    await t.until(() => !!t.one('[data-path="run.steadyWindow"]'), 'the option on again');
    t.check(!!t.one('[data-path="run.steadyWindow"]'), 'and back');

    // click a patch in the 3D view (centre of the canvas)
    // click a patch in the 3D view: first clear the selection on empty space, then try points until one lands
    const cv = ctx.renderer.domElement; const r = cv.getBoundingClientRect();
    let at = { bubbles: true, cancelable: true, clientX: r.left + 5, clientY: r.top + r.height - 5, button: 0 };
    cv.dispatchEvent(new PointerEvent('pointerdown', at)); cv.dispatchEvent(new PointerEvent('pointerup', at));
    await t.sleep(300);
    t.check(t.all('details.bpatch.sel', panel).length === 0, 'a click on empty space clears the selection');
    let picked = [];
    for (const f of [[0.5, 0.5], [0.45, 0.3], [0.4, 0.4], [0.6, 0.7], [0.5, 0.6], [0.65, 0.75], [0.42, 0.25]]) {
      at = { bubbles: true, cancelable: true, clientX: r.left + r.width * f[0], clientY: r.top + r.height * f[1], button: 0 };
      cv.dispatchEvent(new PointerEvent('pointerdown', at)); cv.dispatchEvent(new PointerEvent('pointerup', at));
      await t.sleep(300);
      picked = t.all('details.bpatch.sel', panel).map((d) => d.dataset.patch);
      if (picked.length) break;
    }
    t.check(picked.length === 1, 'a click on a patch in the view selects it (' + picked.join(',') + ')');
    cv.dispatchEvent(new MouseEvent('contextmenu', at));
    await t.sleep(200);
    const menu = t.all('#ctxmenu button').map((b) => b.textContent);
    t.check(!t.one('#ctxmenu').hidden && menu.some((m) => m.startsWith('Set as ')), 'right-click offers the boundary types (' + menu.length + ' items)');
    t.one('#ctxmenu').hidden = true;

    // dialogs
    t.click('#solveCopy');
    await t.until(() => t.modalOpen(), 'the copy dialog');
    t.check(t.modalOpen() && !!t.one('#cpResult') && !t.one('#cpResult').checked, 'Copy this case offers to take the latest result along, not ticked');
    t.modalButton('Cancel'); await t.sleep(200);
    t.click('#solveWrite');
    await t.until(() => t.modalOpen(), 'the write dialog');
    t.check(t.modalOpen() && t.all('#modalBody table.sreview tr').length > 5, 'Write files lists the files (' + t.all('#modalBody table.sreview tr').length + ' rows)');
    t.modalButton('Cancel'); await t.sleep(200);
    t.check(!t.modalOpen(), 'Cancel closes it');
    const files = t.one('details[data-sec="files"]'); files.open = true;
    await t.until(() => t.all('#solveFiles .item').length > 0, 'the file list');
    t.check(t.all('#solveFiles .item').length > 5, 'the case files are listed (' + t.all('#solveFiles .item').length + ')');
    t.click(t.all('#solveFiles .ffile').find((x) => x.dataset.file === 'system/fvSchemes'));
    await t.until(() => t.one('#feText') && t.one('#feText').value.includes('divSchemes'), 'the file editor');
    t.check(!!t.one('#feText') && t.one('#feText').value.includes('divSchemes'), 'a file opens with its text');
    t.click('#feClose'); await t.sleep(200);

    // monitor
    t.click('#solveShowMonitor');
    await t.until(() => !t.one('#solveMonitor').hidden && t.one('#monRes svg'), 'the residual chart');
    t.check(!!t.one('#monRes svg'), 'the residual chart is drawn');
    t.check(t.all('#monRes svg path').length >= 3, 'with a line per quantity (' + t.all('#monRes svg path').length + ')');
    t.check(t.all('#monRes .chart-legend span').length >= 3, 'and a legend (' + t.all('#monRes .chart-legend span').map((x) => x.textContent).join(', ') + ')');
    t.check(!!t.one('#monCont svg'), 'the continuity chart is drawn');
    t.check(!!t.one('#monFlow svg') && !t.one('#monFlow').hidden, 'the mass-flow chart is drawn');
    t.check(!t.one('#logdock').hidden, 'the solver output is docked at the bottom');
    await t.until(() => /Time = /.test(t.one('#logBody').textContent), 'the solver output');
    t.note('monitor state: ' + t.one('#monState').textContent + ' | ' + t.one('#monStats').textContent);
    const hit = t.one('#monRes .chart-hit');
    if (hit) {
      const hr = hit.getBoundingClientRect();
      hit.dispatchEvent(new PointerEvent('pointermove', { bubbles: true, clientX: hr.left + hr.width * 0.5, clientY: hr.top + hr.height * 0.5 }));
      t.check(!t.one('#monRes .chart-tip').hidden && t.one('#monRes .chart-tip').textContent.length > 5, 'hovering the chart shows the values (' + t.one('#monRes .chart-tip').textContent.slice(0, 60) + ')');
      hit.dispatchEvent(new PointerEvent('pointerleave', { bubbles: true }));
    }
    if (!endInMonitor) { t.click(t.one('#solveBar button[data-view="boundaries"]')); await t.sleep(300); t.check(t.one('#solveMonitor').hidden, 'back to the boundaries view'); }
  });
}
