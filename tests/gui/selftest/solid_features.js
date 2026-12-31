// SPDX-License-Identifier: GPL-3.0-or-later
// Add a six-patch box to a closed surface and exercise the solid edits through their controls.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    if (!await t.until(() => ctx.S.caseInfo, 'the case')) return;
    app.setMode('prep');
    await t.sleep(200);
    const { build } = await (await fetch('/api/info')).json();
    const repo = build.replace(/\/[^/]+\/?$/, '');
    const rows = () => t.all('#prepPatches .item');
    const nameOf = (r) => t.one('.name', r).textContent;
    const names = () => rows().map(nameOf);
    const history = () => t.all('#prepHistory li').map((e) => e.textContent);
    const clean = () => t.one('#prepChecks').textContent.includes('Closed and clean');
    const change = (id, value) => t.change(t.one('#' + id), value);
    const select = (...wanted) => {
      for (const row of rows()) {
        const box = t.one('input[type=checkbox]', row);
        if (box.checked !== wanted.includes(nameOf(row))) t.click(box);
      }
    };
    change('prepPath', repo + '/tests/preprocess/data/wing_solid.stl');
    t.click('#prepOpenPath');
    if (!await t.until(() => history().length === 1 && names().join() === 'upper,lower,tip', 'the wing opens')) return;

    t.one('#prepEncGroup').open = true;
    change('prepEncShape', 'box');
    change('prepEncA', '2.5 0 0');
    change('prepEncB', '3.5 1 1');
    change('prepEncType', 'wall');
    change('prepEncFaces', true);
    change('prepEncEndNames', 'west east south north bottom top');
    change('prepEncCut', false);
    t.click('#prepEncAdd');
    if (!await t.until(() => history().length === 2 && names().length === 9, 'a six-patch box is added')) return;
    t.one('#prepEncGroup').open = false;
    const openForm = () => { if (!t.one('#prepFeatureGroup').open) t.click('#prepFeatureGroup summary'); };
    openForm();
    const apply = t.one('#prepFeatureApply');
    const before = names().join();
    const beforeInfo = t.one('#prepInfo').textContent;
    const restored = () => names().join() === before && t.one('#prepInfo').textContent === beforeInfo && clean();
    const undo = async (expected) => {
      t.click('#prepUndo');
      return t.until(() => history().length === expected, 'Undo restores the previous history');
    };

    change('prepFeatureOp', 'chamfer');
    select();
    change('prepFeatureSize', '0.2');
    t.check(apply.disabled && t.one('#prepFeatureSegmentsRow').hidden, 'Chamfer requires two faces and has no segment field');
    select('west', 'east');
    t.check(!apply.disabled && /west.*east/.test(t.one('#prepFeatureSelection').textContent), 'the selected face patches appear in the form');
    t.click(apply);
    if (await t.until(() => /no common edge/i.test(t.one('#toast').textContent), 'opposite faces are rejected')) {
      t.check(history().length === 2 && restored(), 'a rejected chamfer leaves geometry and history intact');
    }
    select('west', 'south');
    change('prepFeatureName', 'bevel');
    t.click(apply);
    if (!await t.until(() => history().length === 3 && names().includes('bevel'), 'Chamfer creates bevel')) return;
    t.check(clean() && history().at(-1).includes('chamfer'), 'Chamfer produces a closed surface and a history entry');
    t.check(t.all('#prepPatches .item.sel').map(nameOf).join() === 'bevel', 'the new result patch is selected');

    change('prepFeatureOp', 'remove_and_heal');
    t.check(!apply.disabled && t.one('#prepFeatureSizeRow').hidden && t.one('#prepFeatureSegmentsRow').hidden, 'Remove and heal uses the selected feature and hides the dimensions');
    change('prepFeatureName', 'repaired');
    t.click(apply);
    if (!await t.until(() => history().length === 4 && names().includes('repaired'), 'Remove and heal creates repaired')) return;
    t.check(!names().includes('bevel') && clean() && history().at(-1).includes('remove and heal'), 'Remove and heal replaces the feature patch and leaves a closed surface');
    if (!await undo(3)) return;
    t.check(names().includes('bevel') && !names().includes('repaired') && clean(), 'Undo restores the beveled patch before healing');
    if (!await undo(2)) return;
    t.check(restored(), 'Undo restores the box before chamfering');

    change('prepFeatureOp', 'blend');
    select('west', 'south');
    change('prepFeatureSize', '0.15');
    change('prepFeatureSegments', '1');
    t.check(apply.disabled && !t.one('#prepFeatureSegmentsRow').hidden && t.one('#prepFeatureSizeLabel').textContent === 'Radius', 'Blend shows radius and segments and rejects one segment');
    change('prepFeatureSegments', '6');
    change('prepFeatureName', '');
    t.click(apply);
    if (!await t.until(() => history().length === 3 && names().includes('blend'), 'Blend creates its default result patch')) return;
    t.check(clean() && history().at(-1).includes('blend'), 'Blend produces a closed surface and a history entry');
    if (await undo(2)) t.check(restored(), 'Undo restores the box before blending');

    // Fill corner: a block with a 60 degree groove whose two walls are patches of their own
    change('prepPath', repo + '/tests/preprocess/data/groove.stl');
    t.click('#prepOpenPath');
    if (!await t.until(() => history().length === 1 && names().join() === 'block,left,right,ends', 'the grooved block opens')) return;
    const groove = t.one('#prepInfo').textContent;
    openForm();
    change('prepFeatureOp', 'fill_corner');
    change('prepFeatureSize', '');
    select('left', 'right');
    t.check(apply.disabled && !t.one('#prepFeatureAngleRow').hidden && t.one('#prepFeatureSegmentsRow').hidden
      && t.one('#prepFeatureSizeLabel').textContent === 'Radius' && t.one('#prepFeatureAngle').value === '80', 'Fill corner asks for a radius and an angle');
    change('prepFeatureSize', '0.8');
    t.check(!apply.disabled && apply.textContent === 'Fill corner', 'with a radius it can be applied');
    change('prepFeatureAngle', '40');
    t.click(apply);
    if (await t.until(() => /narrowest place found is 60/.test(t.one('#toast').textContent), 'a corner wider than the angle is refused, and its angle named'))
      t.check(history().length === 1 && t.one('#prepInfo').textContent === groove, 'the refusal leaves the geometry as it was');
    change('prepFeatureAngle', '80');
    change('prepFeatureName', 'fill');
    t.click(apply);
    if (!await t.until(() => history().length === 2 && names().includes('fill'), 'Fill corner makes its result patch', 60000)) return;
    t.check(clean() && history().at(-1).includes('fill corner'), 'the filled block is closed and in the history');
    if (!await undo(1)) return;
    select('left', 'right');
    change('prepFeatureName', '');
    t.click(apply);
    if (!await t.until(() => history().length === 2, 'Fill corner with no name', 60000)) return;
    t.check(clean() && names().join() === 'block,left,right,ends', 'the sides of the rounding keep the patches of their walls');
  });
}
