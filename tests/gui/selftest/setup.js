// SPDX-License-Identifier: GPL-3.0-or-later
// Mesher, Settings: the Setup panel. On a wing in a disk domain whose settings ask for layers on every
// boundary: layers are put on the walls only, their numbers are set in one place, a patch gets a cell size,
// a refinement region is added with its cell size, and the saved meshDict holds exactly that.
import { harness } from './lib.js';

export async function run(ctx) {
  const t = harness();
  await t.guard(async () => {
    const { S } = ctx;
    await t.until(() => S.meshDict, 'the settings');
    t.click(t.all('#tabs button').find((b) => b.dataset.tab === 'settings'));
    await t.until(() => t.all('.setup .laypick input[data-patch]').length > 0 && t.all('.setup .psizes tr[data-patch]').length > 0, 'the patches');
    // (a row here: one patch in the list of patches that layers grow on, in step 3)
    const rows = () => t.all('.setup .laypick input[data-patch]').map((cb) => ({ dataset: { patch: cb.dataset.patch }, querySelector: () => cb }));
    const row = (n) => rows().find((r) => r.dataset.patch === n);
    const ticked = () => rows().filter((r) => r.querySelector('input[type=checkbox]').checked).map((r) => r.dataset.patch);
    t.note('patches: ' + rows().map((r) => r.dataset.patch).join(', '));
    t.check(t.one('.setup') === t.one('#settingsBody').firstElementChild && !t.one('details.allsettings').open, 'Setup comes first; All settings is folded');
    t.check(t.all('.setup .shead b').map((b) => b.textContent).join(' | ') === 'Cell sizes | Patch sizes | Boundary layers | Refinement regions', 'its four steps');
    // each topic once: the full groups sit under the step they belong to, the rest under Other settings
    const under = (k) => t.all('.setup .smore[data-more=' + k + '] > details.group').map((d) => d.dataset.tab).join(', ');
    t.check(under('sizes') === 'Mesh size' && under('patches') === 'Patches' && under('layers') === 'Boundary layers' && under('regions') === 'Refinement',
      'the groups of a step are right under it: ' + ['sizes', 'patches', 'layers', 'regions'].map(under).join(' | '));
    // the method with its descriptions comes before the steps, under the mesh path it goes with, named plainly; it is
    // chosen in one place only, and the rows of step 3 are not repeated in the group under it
    const step3 = t.all('.setup .shead').find((h) => /Boundary layers/.test(h.textContent));
    const method = t.one('.setup .smethod details.group');
    t.check(!!method && t.one('.setup .pathNote').nextElementSibling === t.one('.setup .smethod') && t.one('.setup .smethod').nextElementSibling === t.one('.setup .shead') && method.querySelector('summary').textContent === 'Boundary-layer method' && method.open,
      'the method comes before the steps, right under the mesh path, open, titled "' + (method ? method.querySelector('summary').textContent : '') + '"');
    t.check(t.all('.card b', method).map((b) => b.textContent).join(', ') === 'Legacy enhanced, Constraint planner, Offset layers' && t.one('#meshPath input[value="cut"]').checked && t.all('#tab-settings [data-path], #tab-settings .setting .lbl').filter((x) => /boundaryLayerArchitecture/.test(x.title || '')).length === 0,
      'the three methods for Cut cell, none marked "(default)", and no second chooser of the method anywhere on the tab');
    const titles = t.all('#tab-settings .setting .lbl').map((x) => x.title);
    t.check(!titles.some((x) => /^boundaryLayers \/ (layerCellRows|thicknessRatio|maxFirstLayerThickness|boundaryLayerArchitecture)$/.test(x)),
      'the growth ratio, first layer, cell rows and method are not repeated under More: Boundary layers');
    t.check(t.one('.setup .smethod .card.active b').textContent === 'Offset layers', 'the method the case names is the one marked: ' + t.one('.setup .smethod .card.active b').textContent);
    const other = t.all('details.allsettings details.group').map((d) => d.dataset.tab);
    t.check(!other.includes('Boundary layers') && !other.includes('Mesh size') && other.includes('Quality') && t.all('#tab-settings details.group').filter((d) => d.dataset.tab === 'Boundary layers').length === 1,
      'Other settings holds the rest, and nothing twice: ' + other.join(', '));
    // the view: a far field 100 m across with a 1 m wing in it stays in sight from close to the wing out to
    // far beyond the domain (the camera's range follows the camera)
    {
      const { camera, controls, drawView, THREE } = ctx;
      await t.until(() => S.sceneRadius > 10, 'the size of the scene');
      const seen = (dist) => {
        camera.position.copy(controls.target).add(new THREE.Vector3(0.3, 0.2, 1).normalize().multiplyScalar(dist));
        controls.update(); drawView();
        // a point on the far side of the domain, and one beside the wing: within the camera's near and far?
        const d1 = camera.position.distanceTo(controls.target) + S.sceneRadius, d0 = dist * 0.9;
        return camera.near < d0 && camera.far > d1;
      };
      t.check(S.sceneRadius > 20 && S.sceneRadius < 200, 'the scene is the whole domain, not only the 1 m wing: radius ' + S.sceneRadius.toFixed(1) + ' m');
      t.check([0.5, 5, 100, 400, 2000].every(seen), 'from 0.5 m to 2000 m away the wing and the far side of the domain are both within the camera\'s range');
    }
    // NOTHING TWICE: every control on the tab writes one setting; no setting has two controls. (Read off the page:
    // the rows of the groups carry their setting as "a / b / c", the controls of Setup as a/b/c, the size table
    // by patch and column.)
    {
      const seen = {};
      const add = (k) => { if (k) seen[k] = (seen[k] || 0) + 1; };
      for (const x of t.all('#tab-settings .setting .lbl')) add((x.title || '').split(' / ').join('/'));
      for (const x of t.all('#tab-settings [data-setting]')) add(x.dataset.setting);
      for (const x of t.all('#tab-settings .psizes tr[data-patch] input[data-key]')) add('localRefinement/' + x.closest('tr').dataset.patch + '/' + x.dataset.key);
      for (const x of t.all('#tab-settings .card[data-k]')) add('boundaryLayers/boundaryLayerArchitecture#' + x.dataset.k);
      const twice = Object.keys(seen).filter((k) => seen[k] > 1);
      t.check(Object.keys(seen).length > 40 && twice.length === 0, 'no setting has two controls on the tab (' + Object.keys(seen).length + ' settings looked at' + (twice.length ? '; twice: ' + twice.join(', ') : '') + ')');
      t.check(t.all('#tab-settings .planwarn').length <= 1 && !t.one('#layerPlan .planwarn'), 'the warnings are shown once (step 3), not again in the preview');
      t.check(!seen['boundaryLayers/nLayers'] || seen['boundaryLayers/nLayers'] === 1, 'one number of layers');
    }
    // the assistant's chat scrolls by itself: a long conversation does not make the page scroll
    const chat = t.one('#chat');
    for (let i = 0; i < 80; i++) { const d = document.createElement('div'); d.className = 'msg sys'; d.textContent = 'line ' + i + ' of a long conversation'; chat.appendChild(d); }
    await t.sleep(100);
    const page = document.scrollingElement;
    t.check(chat.scrollHeight > chat.clientHeight + 50 && page.scrollHeight <= window.innerHeight + 1,
      'a long chat scrolls inside the assistant (chat ' + chat.scrollHeight + ' in ' + chat.clientHeight + '), the page does not grow (' + page.scrollHeight + ' in ' + window.innerHeight + ')');
    chat.scrollTop = 400; await t.sleep(50);
    t.check(chat.scrollTop > 0 && page.scrollTop === 0, 'scrolling the chat moves the chat, not the page');

    // layers on every boundary -> on the walls
    t.check(!!t.one('.setup .laypick .snote') && ticked().length === rows().length && t.one('.setup .laypick').previousElementSibling === step3,
      'the patches the layers grow on are chosen first in step 3; layers on every boundary: said, every patch ticked');
    t.click('.setup .snote button');
    await t.until(() => !t.one('.setup .snote'), 'Walls only');
    t.check(ticked().join() === 'upper,lower', 'layers on the walls only: ' + ticked().join(', '));
    t.check(S.edits['boundaryLayers/nLayers'] === null, 'the number of layers for every boundary is taken out');

    // the numbers, once for the ticked patches
    const lay = (k) => t.one('.setup input[data-layer=' + k + ']');
    t.check(lay('nLayers').value === '2' && lay('thicknessRatio').value === '1.125', 'the numbers are those the case had');
    t.change(lay('nLayers'), '12'); await t.sleep(400);
    t.change(lay('maxFirstLayerThickness'), '0.00002'); await t.sleep(400);
    t.change(lay('thicknessRatio'), '1.2'); await t.sleep(400);
    const blk = (n, k) => S.edits['boundaryLayers/patchBoundaryLayers/' + n + '/' + k];
    t.check(['upper', 'lower'].every((n) => blk(n, 'nLayers') === 12) && S.edits['boundaryLayers/maxFirstLayerThickness'] === 0.00002 && S.edits['boundaryLayers/thicknessRatio'] === 1.2,
      '12 layers on upper and lower; first layer 0.00002 and ratio 1.2 once, for all layered patches');
    t.check(/Whole stack/.test(t.one('.setup .sderived').textContent), t.one('.setup .sderived').textContent);

    // a tick more and less
    t.click(row('FarField').querySelector('input[type=checkbox]')); await t.sleep(400);
    t.check(blk('FarField', 'nLayers') === 12, 'ticking a patch gives it the same numbers');
    t.click(row('FarField').querySelector('input[type=checkbox]')); await t.sleep(400);
    t.check(blk('FarField', 'nLayers') === undefined && ticked().join() === 'upper,lower', 'unticking takes them away');

    // a cell size on a patch
    t.change(t.one('.setup .psizes tr[data-patch=upper] input[data-key=cellSize]'), '0.002'); await t.sleep(600);
    t.check(S.edits['localRefinement/upper/cellSize'] === 0.002, 'a cell size for upper');

    // a refinement region: one press, the cell size first
    const addRow = t.all('.setup .row').find((r) => r.querySelector('button') && r.querySelector('button').textContent === 'Add a region');
    t.click(addRow.querySelector('button'));
    await t.until(() => t.one('.setup .shapebox[data-n=region1]'), 'a region is added without typing a name');
    const box = () => t.one('.setup .shapebox[data-n=region1]');
    const first = box().querySelector('.setting');
    t.check(first.querySelector('.lbl').textContent === 'Cell size inside (m)' && Number(first.children[1].value) > 0, 'its first field is the cell size, filled in (' + first.children[1].value + ')');
    t.change(box().querySelector('.setting').children[1], '0.01'); await t.sleep(400);
    t.check(S.edits['objectRefinements/region1/cellSize'] === 0.01, 'the cell size of the region');

    // what will be made: no warnings about patches without layers any more
    await t.until(() => S.layerPlan && Object.keys(S.layerPlan.patches).join() === 'upper,lower', 'the preview has upper and lower only', 20000);
    t.note('warnings: ' + (S.layerPlan.warnings || []).map((w) => (w.patch || '') + ': ' + w.message.slice(0, 60)).join(' | '));

    // saved as asked
    t.click('#reviewEdits');
    await t.until(() => t.modalOpen() && /Proposed changes/.test(t.one('#modalBody').textContent), 'the review of the changes', 30000);
    t.check(/No new problems/.test(t.one('#modalBody').textContent), 'no new problems are reported');
    // a change can also be saved as a new case: in the folder worked in unless another is chosen
    const parent = S.case.replace(/\/[^/]+$/, '');
    t.check(!!t.one('#newFolder') && t.one('#newFolder').value === parent && !!t.one('[data-pick=newFolder]'), 'a new case would be made in the folder worked in (' + (t.one('#newFolder') || {}).value + '), with Browse to choose another');
    t.click(t.one('[data-pick=newFolder]'));
    await t.until(() => t.one('.overlay2 .fdir') && t.one('.overlay2 .fdir').value === parent, 'the folder dialog opens on top, at that folder');
    t.click(t.all('.overlay2 .buttons button')[1]);
    await t.sleep(200);
    t.check(!t.one('.overlay2') && t.modalOpen(), 'closing it leaves the dialog underneath as it was');
    t.modalButton('Save to this case');
    await t.until(() => Object.keys(S.edits).length === 0 && S.meshDict && S.meshDict.objectRefinements && S.meshDict.objectRefinements.region1, 'saved', 30000);
    const bl = S.meshDict.boundaryLayers;
    t.check(bl.nLayers === undefined && Object.keys(bl.patchBoundaryLayers).join() === 'upper,lower'
      && bl.patchBoundaryLayers.upper.nLayers === 12 && bl.maxFirstLayerThickness === 0.00002 && bl.thicknessRatio === 1.2,
      'the saved settings: layers on upper and lower only, 12 layers, first 0.00002');
    t.check(S.meshDict.objectRefinements.region1.cellSize === 0.01 && S.meshDict.localRefinement.upper.cellSize === 0.002, 'and the region and the patch size');
    t.click(t.all('#tabs button').find((b) => b.dataset.tab === 'settings'));
    await t.sleep(500);
  });
}
