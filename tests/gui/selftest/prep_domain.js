// SPDX-License-Identifier: GPL-3.0-or-later
// Pre-processor, second half: a wing that is longer than its domain gets a disk-shaped enclosure whose flat
// faces cut it off, then repair, a cut by a plane, and the export as a case that opens in the Mesher.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    const { S } = ctx;
    await t.until(() => S.caseInfo, 'the case');
    app.setMode('prep');
    await t.sleep(200);
    const info = await (await fetch('/api/info')).json();
    const repo = info.build.replace(/\/[^/]+\/?$/, '');
    const names = () => t.all('#prepPatches .item .name').map((n) => n.textContent);
    const history = () => t.all('#prepHistory li').map((li) => li.textContent);
    const size = () => (t.one('#prepInfo').textContent.match(/size (.*)$/) || [])[1];
    const rowOf = (n) => t.all('#prepPatches .item').find((r) => t.one('.name', r).textContent === n);
    const tick = (n, on = true) => { const cb = t.one('input[type=checkbox]', rowOf(n)); if (cb.checked !== on) t.click(cb); };
    const untick = () => names().forEach((n) => tick(n, false));
    const step = async (button, word, ms = 60000) => {
      const n = history().length;
      t.click(button);
      const ok = await t.until(() => history().length === n + 1 && history()[n].includes(word), 'the step "' + word + '"', ms);
      if (!ok) t.note('history: ' + history().slice(-2).join(' | ') + ' · toast: ' + t.one('#toast').textContent);
      return ok;
    };
    const undo = async () => { const n = history().length; t.click('#prepUndo'); await t.until(() => history().length === n - 1, 'undo'); };
    const groups = t.all('#prepPanel details.group > summary').map((x) => x.textContent.trim());
    t.check(groups.join(' | ').startsWith('Geometry | Units, scale, move, rotate | Patches | Chamfer, blend and heal | Far field / enclosure | Bodies'), 'the groups are in the order of the work: ' + groups.join(' | '));
    for (const d of t.all('#prepPanel details.group')) d.open = true;

    // a wing made by the test server's own tool, 1.2 long
    t.change(t.one('#prepPath'), repo + '/tests/preprocess/data/wing_solid.stl');
    t.click('#prepOpenPath');
    await t.until(() => history().length === 1 && names().join() === 'upper,lower,tip', 'the wing opens with upper, lower, tip', 60000);
    t.check(/Closed and clean/.test(t.one('#prepChecks').textContent), 'it is closed and clean; size ' + size());

    // the flow domain: a disk whose flat faces cut the wing off
    t.change(t.one('#prepEncShape'), 'cylinder');
    t.change(t.one('#prepEncA'), '0.5 0 -0.5'); t.change(t.one('#prepEncB'), '0.5 0 0.5'); t.change(t.one('#prepEncR'), '20');
    t.change(t.one('#prepEncName'), 'freestream');
    t.change(t.one('#prepEncFaces'), true);
    await t.sleep(100);
    t.check(!t.one('#prepEncEndsRow').hidden && t.one('#prepEncEndNames').value === 'end1 end2', 'a patch for each face: their names can be typed');
    t.change(t.one('#prepEncEndNames'), 'side1 side2');
    // "Fit ticked" frames the ticked patch, not the enclosure drawn round it (radius 20 here)
    const away = () => ctx.camera.position.distanceTo(ctx.controls.target);
    t.click(t.one('#viewToolbar [data-view="reset"]')); const wide = away();
    untick(); tick('tip'); t.click('#fitTicked'); const near = away(); untick();
    t.check(wide > 20 && near < 5, 'Fit shows the enclosure too, Fit ticked only the tip: ' + wide.toFixed(1) + ' and ' + near.toFixed(2) + ' away');
    t.change(t.one('#prepEncCut'), true);
    const n0 = history().length;
    t.click('#prepEncAdd');
    await t.until(() => history().length === n0 + 2, 'the enclosure, and the body cut off at it', 90000);
    t.check(names().sort().join() === 'freestream,lower,side1,side2,upper', 'the wing ends at the side faces, its end caps are gone: ' + names().join(', '));
    t.check(/Closed and clean/.test(t.one('#prepChecks').textContent) && /× 1$/.test(size()), 'closed and clean, 1 long: ' + size());
    t.note(history().slice(-2).join(' | '));

    // repair: nothing to do on a clean surface, said as such
    for (const b of ['#prepDoWeld', '#prepDoFill']) { const n = history().length; t.click(b); await t.sleep(1500); t.note(b + ': ' + (history().length > n ? history()[n] : 'toast: ' + t.one('#toast').textContent)); }

    // a cut by a plane: half the span, closed by a symmetry patch
    t.change(t.one('#prepCutAxis'), 'z'); t.change(t.one('#prepCutPos'), '0'); t.change(t.one('#prepCutKeep'), '+'); t.change(t.one('#prepCutName'), 'mid');
    if (await step('#prepDoCut', 'cut')) t.check(names().includes('mid') && /× 0\.5$/.test(size()) && /Closed and clean/.test(t.one('#prepChecks').textContent), 'cut at z = 0: half the span, closed by the patch mid: ' + size());

    // export as a case
    // where: the folder the geometry was opened from is offered (a project folder); here a folder of the
    // test's own is typed instead, which is not one of the case folders yet
    const project = info.workRoot + '/selftest_copy_project';
    t.check(t.one('#prepExpFolder').value === repo + '/tests/preprocess/data', 'the folder offered is the one the geometry was opened from: ' + t.one('#prepExpFolder').value);
    t.change(t.one('#prepExpFolder'), project);
    t.change(t.one('#prepExpName'), 'prep_all_case');
    t.check(t.one('#prepExpWhere').textContent.includes(project + '/prep_all_case'), 'it says where the case will be: ' + t.one('#prepExpWhere').textContent);
    t.click('#prepNewCase');
    await t.until(() => S.case && /prep_all_case$/.test(S.case) && S.mode === 'mesher', 'the case is made and opened in the Mesher', 90000);
    t.check(S.case === project + '/prep_all_case', 'the new case is in the folder chosen and open: ' + S.case);
    const roots = (await (await fetch('/api/info')).json()).workRoots;
    t.check(roots.includes(project), 'that folder is now one of the folders cases are listed from');
    // (the patches of the new case, not those of the case that was open before)
    await t.until(() => t.all('.setup .laypick input[data-patch]').some((r) => r.dataset.patch === 'mid'), 'its patches in Setup', 60000);
    const made = t.all('.setup .laypick input[data-patch]').map((r) => r.dataset.patch);
    t.check(made.length === 5 && ['freestream', 'lower', 'upper', 'mid'].every((n) => made.includes(n)), 'Setup lists its patches: ' + made.join(', '));
    // a new case asks for no layers yet: the method shown is the constraint planner, and the first tick writes it
    t.check(t.one('.setup .smethod .card.active b').textContent === 'Constraint planner' && S.edits['boundaryLayers/boundaryLayerArchitecture'] === undefined,
      'a new case starts on ' + t.one('.setup .smethod .card.active b').textContent + ' (nothing written until layers are asked for)');
    t.click(t.one('.setup .laypick input[data-patch=upper]'));
    await t.sleep(600);
    t.check(S.edits['boundaryLayers/boundaryLayerArchitecture'] === 'constraintPlanner' && S.edits['boundaryLayers/patchBoundaryLayers/upper/nLayers'] === 5,
      'ticking Layers on a wall writes the method with the layers: ' + S.edits['boundaryLayers/boundaryLayerArchitecture']);
    S.edits = {};
    // the same name once more: asked whether to replace it; the case that was there is kept once
    app.setMode('prep');
    await t.sleep(300);
    t.change(t.one('#prepExpFolder'), project);
    t.change(t.one('#prepExpName'), 'prep_all_case');
    t.click('#prepNewCase');
    await t.until(() => t.modalOpen() && /exists already/.test(t.one('#modalBody').textContent), 'the question whether to replace the case', 60000);
    t.check(/prep_all_case_previous/.test(t.one('#modalBody').textContent), 'it says the present case is kept as prep_all_case_previous');
    t.modalButton('Replace');
    await t.until(() => S.mode === 'mesher' && /prep_all_case$/.test(S.case || '') && !t.modalOpen(), 'the case is replaced and opened', 90000);
    const list = await (await fetch('/api/cases?limit=500')).json();
    const listed = (Array.isArray(list) ? list : list.cases || []).map((c) => String(c.case).split('/').pop());
    t.check(listed.includes('prep_all_case') && listed.includes('prep_all_case_previous'), 'both are there: the new case and the one kept (' + listed.filter((n) => n.startsWith('prep_all')).join(', ') + ')');
  });
}
