// SPDX-License-Identifier: GPL-3.0-or-later
// Settings, Boundary layers: the preview of what the layer settings will give follows the
// edits and warns; advanced settings are grouped; the run is preceded by the same warnings.
import { harness } from './lib.js';

export async function run(ctx) {
  const t = harness();
  await t.guard(async () => {
    const { S } = ctx;
    await t.until(() => S.meshDict, 'the settings');
    t.click(t.all('#tabs button').find((b) => b.dataset.tab === 'settings'));
    await t.sleep(300);
    const tab = t.one('#tab-settings');
    const group = (name) => t.all('details.group', tab).find((d) => d.querySelector('summary').textContent.trim() === name);
    const bl = group('Boundary layers');
    if (!t.check(!!bl, 'there is a Boundary layers group')) return;
    bl.open = true;
    await t.until(() => t.all('#layerPlan .planrow').length > 0, 'the layer preview');
    const rows = () => t.all('#layerPlan .planrow');
    const cell = (patch, i) => { const r = rows().find((x) => x.dataset.patch === patch); const c = r && r.querySelector({ 3: '.p-first', 4: '.p-ratio', 5: '.p-stack', 6: '.p-above' }[i]); return c ? c.textContent.trim() : null; };
    t.check(rows().length >= 3, 'the preview lists the layered patches (' + rows().map((r) => r.dataset.patch).join(', ') + ')');
    t.check(t.one('#layerPlan').parentElement === bl.querySelector('.body') && t.one('#layerPlan') === bl.querySelector('.body').firstElementChild, 'it is the first thing in the group');
    const warn = () => t.all('#setupWarnings .planwarn li').map((l) => l.textContent);      // shown once, in step 3 of Setup
    t.check(warn().some((w) => /every patch/.test(w) && /inlet/.test(w)), 'global layers on patches that are not walls are warned about');
    t.note('warnings: ' + warn().map((w) => w.slice(0, 90)).join(' | '));
    const wall = (rows().find((r) => !r.querySelector('.ph .warnc')) || {}).dataset.patch;
    t.check(!!wall, 'a wall patch is in the table (' + wall + ')');
    const first0 = cell(wall, 3), stack0 = cell(wall, 5);
    t.check(/^≈/.test(first0), 'the first layer is an estimate with this method (' + first0 + ')');

    // a higher ratio: thinner first layer, same stack
    const row = (title) => t.all('.setting', tab).find((d) => d.querySelector('.lbl') && d.querySelector('.lbl').title === title);
    const repair = row('boundaryLayers / localLayerRepair')?.querySelector('select');
    if (t.check(repair && bl.contains(repair), 'local layer recovery is available in Boundary layers')) {
      t.change(repair, 'true');
      t.check(S.edits['boundaryLayers/localLayerRepair'] === true, 'enabling recovery sets the case option');
      t.change(repair, '');
      t.check(!('boundaryLayers/localLayerRepair' in S.edits), 'returning to the default clears the edit');
    }
    const ratio = t.one('.setup input[data-layer=thicknessRatio]');
    if (!t.check(!!ratio, 'the ratio setting is there (step 3 of Setup)')) return;
    t.change(ratio, '1.5');
    await t.until(() => cell(wall, 4) === '1.5', 'the preview with ratio 1.5');
    t.check(cell(wall, 4) === '1.5', 'the preview follows the unsaved edit (ratio 1.5)');
    const num = (s) => parseFloat(String(s).replace('≈', ''));
    t.check(num(cell(wall, 3)) < num(first0) && cell(wall, 5) === stack0, 'ratio 1.5: thinner first layer (' + first0 + ' -> ' + cell(wall, 3) + '), same stack (' + stack0 + ')');

    // a first-layer limit that applies: the jump is announced, and stretch removes it
    t.change(t.one('.setup input[data-layer=maxFirstLayerThickness]'), String(num(cell(wall, 3)) / 20));
    await t.until(() => warn().some((w) => /times thicker/.test(w)), 'the warning about the last layer');
    t.check(warn().some((w) => /times thicker/.test(w) && /stretch/.test(w)), 'a limit that applies warns about the thick last layer and names the ways out');
    t.check(/the one below/.test(cell(wall, 6)), 'the table shows the step inside the stack (' + cell(wall, 6) + ')');
    const capped = row('boundaryLayers / cappedFirstLayerGrowth');
    if (t.check(!!capped && capped.querySelector('.lbl').textContent.startsWith('Capped first layer growth'), 'the capped-growth setting is shown with its label')) {
      t.change(capped.children[1], 'stretch');
      await t.until(() => !warn().some((w) => /times thicker/.test(w)), 'the preview with stretch');
      t.check(!warn().some((w) => /times thicker/.test(w)) && num(cell(wall, 4)) > 1.5, 'stretch: no thick last layer, the ratio is raised (' + cell(wall, 4) + ')');
    }

    const targetInput = () => t.one('.setup input[data-layer=targetLayerThickness]');
    const physicalHeight = Number(t.one('.setup input[data-layer=maxFirstLayerThickness]').value) * 12;
    t.change(targetInput(), String(physicalHeight));
    await t.until(() => S.layerPlan?.patches[wall]?.nominalTarget, 'normal height in the applicable 3D preview');
    t.check(S.layerPlan.patches[wall].stack === physicalHeight, 'the preview preserves the requested normal depth in metres');
    t.check(Number(t.one('#layerTargetRatio').textContent) > 1, 'the nominal ratio is calculated from the cap, depth and layer count');
    const mesher = t.one('#runMesher');
    t.change(mesher, 'cartesian2DMesh');
    await t.until(() => !S.layerPlan?.patches[wall]?.nominalTarget, '2D preview');
    t.check(!targetInput(), 'the 2D mesher hides the 3D height control');
    t.change(mesher, 'cartesianMesh');
    await t.until(() => S.layerPlan?.patches[wall]?.nominalTarget, '3D preview after switching back');
    t.check(+targetInput().value === physicalHeight, 'returning to 3D preserves the unsaved height');
    t.change(targetInput(), '0');
    await t.until(() => !S.layerPlan?.patches[wall]?.nominalTarget, 'zero opt-out preview');
    t.check(!t.one('#layerGrowthRow').hidden && !t.one('#layerTargetRatio'), 'zero restores the configured growth ratio');

    // offset layers without a first layer height make no layers
    t.change(t.one('.setup input[data-layer=maxFirstLayerThickness]'), '');
    await t.sleep(300);
    S.edits['boundaryLayers/boundaryLayerArchitecture'] = 'offsetLayers';
    t.change(t.one('.setup input[data-layer=thicknessRatio]'), '1.4');
    await t.until(() => rows().some((r) => /no layers will be made/.test(r.textContent)), 'the offset-layers preview');
    t.note('offset layers: ' + rows().map((r) => r.textContent.replace(/\s+/g, ' ').trim().slice(0, 80)).join(' | '));
    t.check(rows().every((r) => !!r.querySelector('.p-none')), 'Offset layers without a first layer height: every patch says no layers will be made');
    t.check(t.one('#layerPlan').scrollWidth <= t.one('#layerPlan').clientWidth + 1, 'the preview fits the sidebar (no sideways overflow)');

    // offset layers with a total thickness: without a first layer height the growth ratio gives it,
    // with one the growth ratio is worked out
    await t.until(() => !!targetInput(), 'the total thickness input with Offset layers');
    t.change(targetInput(), String(physicalHeight));
    await t.until(() => S.layerPlan?.patches[wall]?.offsetTarget, 'the offset-layers preview with a total thickness');
    let off = S.layerPlan.patches[wall];
    t.check(!off.none && Math.abs(off.stack - physicalHeight) < 1e-6 * physicalHeight && Math.abs(off.ratio - 1.4) < 1e-9,
      'Offset layers with a total thickness and no first layer height: the stack is the total, the ratio the one given (' + off.stack + ', ' + off.ratio + ')');
    t.change(t.one('.setup input[data-layer=maxFirstLayerThickness]'), String(physicalHeight / 12));
    await t.until(() => S.layerPlan?.patches[wall]?.offsetTarget && S.layerPlan.patches[wall].capped && !!t.one('#layerTargetRatio') && Number(t.one('#layerTargetRatio').textContent) > 1,
      'the growth ratio worked out from the first layer height');
    off = S.layerPlan.patches[wall];
    t.check(Math.abs(off.stack - physicalHeight) < 1e-6 * physicalHeight && off.first <= physicalHeight / 12 * (1 + 1e-9),
      'Offset layers with a total thickness and a first layer height: the stack is the total and the first layer no thicker than asked (' + off.first + ', ratio ' + off.ratio + ')');
    t.change(targetInput(), '0');
    await t.until(() => S.layerPlan?.patches[wall] && !S.layerPlan.patches[wall].offsetTarget, 'Offset layers after the total thickness is cleared');

    // an entry whose name is a pattern ("blade_.*") gives layers to every patch it matches: such a patch shows
    // as ticked, follows the number of layers, and is taken out with a number of its own
    {
      const picks = () => t.all('.setup .laypick input[type=checkbox]');
      const box = (n) => picks().find((c) => c.dataset.patch === n);
      const layersInput = () => t.one('.setup input[data-layer=nLayers]');
      const wallsOnly = t.all('.setup .laypick .snote button').find((b) => b.textContent === 'Walls only');
      if (t.check(!!wallsOnly, 'a case with layers on every boundary offers "Walls only"')) {
        t.click(wallsOnly);
        await t.sleep(300);
        const walls = picks().filter((c) => c.checked).map((c) => c.dataset.patch);
        t.check(walls.includes(wall), 'Walls only keeps the layers on the walls (' + walls.join(', ') + ')');
        for (const n of walls) { t.click(box(n)); await t.sleep(200); }
        t.check(!picks().some((c) => c.checked), 'unticked, no patch carries layers');
        const key = '"' + wall.slice(0, 3) + '.*"', path = 'boundaryLayers/patchBoundaryLayers/' + key + '/nLayers';
        S.edits[path] = 4;
        t.change(t.one('.setup input[data-layer=thicknessRatio]'), '1.25');      // any edit draws the step again
        await t.sleep(300);
        t.check(box(wall) && box(wall).checked && !!box(wall).parentElement.querySelector('[data-via]'),
          'a patch covered by the pattern entry ' + key + ' is ticked and names the entry');
        t.check(+layersInput().value === 4, 'the number of layers shown is the pattern entry\'s (' + layersInput().value + ')');
        t.change(layersInput(), '6');
        await t.sleep(300);
        t.check(S.edits[path] === 6 && !Object.keys(S.edits).some((k) => k.startsWith('boundaryLayers/patchBoundaryLayers/' + wall + '/')),
          'a new number of layers goes into the pattern entry, not into an entry per patch');
        t.click(box(wall));
        await t.sleep(300);
        t.check(S.edits['boundaryLayers/patchBoundaryLayers/' + wall + '/nLayers'] === 0 && !box(wall).checked,
          'unticking a patch under a pattern gives it zero layers of its own');
        t.click(box(wall));
        await t.sleep(300);
        t.check(!Object.keys(S.edits).some((k) => k.startsWith('boundaryLayers/patchBoundaryLayers/' + wall + '/')) && box(wall).checked && +layersInput().value === 6,
          'ticking it again removes that number: the pattern entry gives it its layers back');
        // a patch with another number than the rest is named, with a button that gives all the number shown
        S.edits['boundaryLayers/patchBoundaryLayers/' + wall + '/nLayers'] = 3;
        t.change(t.one('.setup input[data-layer=thicknessRatio]'), '1.3');
        await t.sleep(300);
        const differ = () => t.one('#layerCountsDiffer');
        if (t.check(!!differ() && /: (3|6)\./.test(differ().textContent), 'ticked patches with another number of layers are named (' + (differ() ? differ().textContent.trim().slice(0, 70) : '') + ')')) {
          t.click(differ().querySelector('button'));
          await t.sleep(300);
          const left = picks().filter((c) => c.checked).map((c) => c.dataset.patch);
          t.check(!differ() && left.length > 0, 'its button gives every ticked patch the number shown');
        }
      }
    }

    // advanced settings come in named sub-groups; labels replace bare keys
    const subs = t.all('details.subgroup > summary', bl).map((x) => x.textContent.trim());
    t.check(subs.some((x) => x.startsWith('Patch roles (turbomachinery)')), 'patch roles are a named sub-group (' + subs.map((x) => x.slice(0, 28)).join(' | ') + ')');
    t.check(!t.all('details.subgroup', bl).some((d) => d.open), 'the sub-groups are closed until clicked');
    const geo = group('Geometry');
    geo.open = true;
    t.check(t.all('.setting .lbl', geo).some((l) => l.textContent.includes('Run surface preprocessing')), 'the preprocessing switch reads "Run surface preprocessing", not "active"');

    // cut cells have their own group (not Experimental), with the limits in the help
    const cutg = group('Cut cells');
    if (t.check(!!cutg, 'there is a Cut cells group in Settings')) {
      cutg.open = true;
      // (the switch itself is Snapped / Cut cell at the top: once, not here as well)
      t.check(!row('cutCell / enabled'), 'the switch for cut cells is not repeated there');
      const choose = (v) => { const r = t.one('#meshPath input[value="' + v + '"]'); r.checked = true; r.dispatchEvent(new Event('change', { bubbles: true })); };
      const picked = () => (t.one('#meshPath input:checked') || {}).value + ', ' + (t.one('.smethod .card.active') || { dataset: {} }).dataset.k;
      const offered = () => t.all('.smethod .card').map((c) => c.dataset.k).join(' ');
      t.check(offered() === 'legacyEnhanced constraintPlanner offsetLayers', 'Cut cell offers offset layers, and not the original legacy (' + offered() + ')');
      choose('snapped');
      await t.sleep(200);
      t.check(picked() === 'snapped, constraintPlanner' && S.edits['cutCell/enabled'] === undefined, 'Snapped takes the constraint planner instead of offset layers (' + picked() + ')');
      t.check(offered() === 'legacy legacyEnhanced constraintPlanner' && /Offset layers require Cut cell/.test(t.one('.smethod .layerCompatibility').textContent), 'and does not offer offset layers (' + offered() + ')');
      choose('cut');
      await t.sleep(200);
      t.check(picked() === 'cut, offsetLayers' && S.edits['cutCell/enabled'] === undefined, 'Cut cell brings the offset layers back (' + picked() + ')');
      // a dictionary written by hand with offset layers on a snapped mesh: said, and still not offered
      S.edits['cutCell/enabled'] = false;
      t.change(t.one('.setup input[data-layer=thicknessRatio]'), '1.28');
      await t.sleep(300);
      t.check(picked() === 'snapped, undefined' && offered() === 'legacy legacyEnhanced constraintPlanner' && /makes them with the Constraint planner/.test(t.one('.smethod .cards').textContent),
        'a case that has them written with Snapped is told what the mesher makes of it (' + picked() + ')');
      choose('cut');
      await t.sleep(200);
      t.check(picked() === 'cut, offsetLayers', 'and Cut cell shows them (' + picked() + ')');
      const e = S.schemaIndex.get('/cutCell enabled');
      t.check(e && /LIMITS/.test(e.help) && /Sharp edges/.test(e.help), 'its help states the limits');
      t.check(!t.all('#experimentalBody .setting .lbl').some((l) => l.title === 'cutCell / enabled'), 'it is no longer under Experimental');
    }

    // the same warnings before a run, and in Check settings
    t.click('#discardEdits');
    await t.sleep(400);
    t.check(t.one('#meshPath input[value="snapped"]').checked && t.one('.smethod .card.active').dataset.k !== 'offsetLayers', 'Discard restores the saved path and layer method');
    t.click('#validateCase');
    await t.until(() => t.modalOpen() && /Settings check/.test(t.one('#modalBody').textContent), 'the settings check');
    t.check(/every patch/.test(t.one('#modalBody').textContent), 'Check settings lists the layer warnings');
    t.modalButton('Close');
    await t.sleep(200);
    t.click('#runMesh');
    await t.until(() => t.modalOpen() && /Before you run/.test(t.one('#modalBody').textContent), 'the warning before the run');
    t.check(/every patch/.test(t.one('#modalBody').textContent), 'Run mesher shows the warnings first');
    t.check(t.all('#modalButtons button').map((b) => b.textContent).join(',') === 'Cancel,Run anyway', 'with Cancel and Run anyway');
    t.modalButton('Cancel');
    await t.sleep(300);
    t.check(!t.modalOpen() && t.one('#stopMesh').hidden, 'Cancel starts nothing');
    t.check(ctx.groups.mesh.visible && ctx.groups.mesh.children.length > 0, 'the mesh is still in the view');
  });
}
