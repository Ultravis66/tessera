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
    await t.until(() => t.all('.setup .ptable tr[data-patch]').length > 0, 'the patch table');
    const rows = () => t.all('.setup .ptable tr[data-patch]');
    const row = (n) => rows().find((r) => r.dataset.patch === n);
    const ticked = () => rows().filter((r) => r.querySelector('input[type=checkbox]').checked).map((r) => r.dataset.patch);
    t.note('patches: ' + rows().map((r) => r.dataset.patch).join(', '));
    t.check(t.one('.setup') === t.one('#settingsBody').firstElementChild && !t.one('details.allsettings').open, 'Setup comes first; All settings is folded');
    t.check(t.all('.setup .shead b').map((b) => b.textContent).join(' | ') === 'Cell sizes | Patches | Boundary layers | Refinement regions', 'its four steps');

    // layers on every boundary -> on the walls
    t.check(!!t.one('.setup .snote') && ticked().length === rows().length, 'layers on every boundary: said, every patch ticked');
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
    t.check(['upper', 'lower'].every((n) => blk(n, 'nLayers') === 12 && blk(n, 'maxFirstLayerThickness') === 0.00002 && blk(n, 'thicknessRatio') === 1.2), '12 layers, first 0.00002, ratio 1.2 on upper and lower');
    t.check(/Whole stack/.test(t.one('.setup .sderived').textContent), t.one('.setup .sderived').textContent);

    // a tick more and less
    t.click(row('FarField').querySelector('input[type=checkbox]')); await t.sleep(400);
    t.check(blk('FarField', 'nLayers') === 12, 'ticking a patch gives it the same numbers');
    t.click(row('FarField').querySelector('input[type=checkbox]')); await t.sleep(400);
    t.check(blk('FarField', 'nLayers') === undefined && ticked().join() === 'upper,lower', 'unticking takes them away');

    // a cell size on a patch
    t.change(row('upper').querySelector('input[type=text]'), '0.002'); await t.sleep(600);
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
    t.modalButton('Save to this case');
    await t.until(() => Object.keys(S.edits).length === 0 && S.meshDict && S.meshDict.objectRefinements && S.meshDict.objectRefinements.region1, 'saved', 30000);
    const bl = S.meshDict.boundaryLayers;
    t.check(bl.nLayers === undefined && Object.keys(bl.patchBoundaryLayers).join() === 'upper,lower'
      && bl.patchBoundaryLayers.upper.nLayers === 12 && bl.patchBoundaryLayers.lower.maxFirstLayerThickness === 0.00002,
      'the saved settings: layers on upper and lower only, 12 layers, first 0.00002');
    t.check(S.meshDict.objectRefinements.region1.cellSize === 0.01 && S.meshDict.localRefinement.upper.cellSize === 0.002, 'and the region and the patch size');
    t.click(t.all('#tabs button').find((b) => b.dataset.tab === 'settings'));
    await t.sleep(500);
  });
}
