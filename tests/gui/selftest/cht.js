// SPDX-License-Identifier: GPL-3.0-or-later
// Conjugate heat transfer in the Solver tab: "Solid wall for heat transfer" builds a solid on the
// fluid's own wall faces (face to face), the new case opens with a section for the solid and the
// shared wall coupled to it.
//
// Needs a meshed fluid case with a wall called interface in the server's case folder, cht_fluid:
//   tests/solver/cht/run.py --work <cases>/cht        (makes <cases>/cht/fluid)
//   cp -r <cases>/cht/fluid <cases>/cht_fluid
// The test makes <cases>/cht_joined_selftest; the runner removes an earlier one when
// GUI_TEST_CASES names the case folder. Without the case the test says so and checks nothing.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    const { S } = ctx;
    await t.sleep(1500);
    await t.until(() => S.caseInfo || !t.one('#toast').hidden, 'the case or an error');
    if (!S.caseInfo) { t.note('skipped: there is no case cht_fluid (see the head of this test for how to make it)'); return; }
    await t.until(() => app.MODES.solve, 'the solver module');
    app.setMode('solve');
    const panel = t.one('#solvePanel');
    await t.until(() => t.all('details[data-sec]', panel).length > 0, 'the setup form');
    if (!t.check(!!t.one('#solveAddSolid'), 'the Fluid section offers "Solid wall for heat transfer"')) return;
    t.check(t.all('details[data-sec]', panel).every((d) => !d.dataset.sec.startsWith('solid_')), 'a case without a solid has no solid section');
    t.click('#solveAddSolid');
    await t.until(() => t.modalOpen(), 'the dialog');
    const walls = t.all('#csWalls input').map((x) => x.value);
    t.check(walls.includes('interface') && !walls.includes('far'), 'the walls of the case are offered, other patches are not (' + walls.join(', ') + ')');
    t.check(/face to face/.test(t.one('#modalBody').textContent) && /fluid side only/.test(t.one('#modalBody').textContent),
      'the dialog says the meshes meet face to face and that boundary layers stay on the fluid side');
    t.change(t.one('#csName'), 'cht_joined_selftest');
    t.modalButton('Add the solid');
    await t.sleep(600);
    t.check(t.modalOpen() && /tick the walls/.test(t.one('#toast').textContent), 'without a wall ticked nothing is made and the dialog stays open');
    t.click(t.all('#csWalls input').find((x) => x.value === 'interface'));
    t.change(t.one('#csThick'), '0.06'); t.change(t.one('#csLayers'), '60'); t.change(t.one('#csMaterial'), 'copper');
    if ((S.cases || []).some((c) => /\/cht_joined_selftest$/.test(c.case))) {
      t.note('adding the solid is skipped: cht_joined_selftest exists (set GUI_TEST_CASES for the runner to remove it)');
      t.modalButton('Cancel');
      return;
    }
    t.modalButton('Add the solid');
    await t.until(() => /\/cht_joined_selftest$/.test(S.case || '') && !t.modalOpen(), 'the new case to open', 120000);
    if (!t.check(/\/cht_joined_selftest$/.test(S.case || ''), 'the solid is added and the new case opens')) return;
    const r = app.MODES.solve.lastSolid();
    t.note('solid: ' + r.cells + ' cells, ' + r.fluidFaces + ' wall faces, ' + r.solidFaces + ' solid faces');
    t.check(r.conformal && r.meshOK && r.cells === 60 * r.fluidFaces, 'face to face: one column of 60 equal cells on every wall face, checkMesh passes');
    await t.until(() => S.mode === 'solve' && !!t.one('details[data-sec="solid_solid"]'), 'the solid\'s section');
    const sec = t.one('details[data-sec="solid_solid"]');
    if (t.check(!!sec, 'the setup has a section for the solid')) {
      t.check(/Copper/.test(t.one('summary', sec).textContent), 'its heading names the material (' + t.one('summary', sec).textContent.trim() + ')');
      if (!sec.open) t.click(t.one('summary', sec));
      await t.until(() => !!t.one('[data-path="solids.solid.kappa"]'), 'the solid\'s inputs');
      t.check(t.one('[data-path="solids.solid.kappa"]').value === '390', 'conductivity of copper (' + t.one('[data-path="solids.solid.kappa"]').value + ' W/(m K))');
      t.change(t.one('[data-path="solids.solid.material"]'), 'aluminium');
      await t.until(() => t.one('[data-path="solids.solid.kappa"]') && t.one('[data-path="solids.solid.kappa"]').value === '167', 'the new material');
      t.check(t.one('[data-path="solids.solid.kappa"]').value === '167', 'choosing another material fills in its properties');
      const outer = t.all('[data-path^="solids.solid.boundaries."]', sec).map((x) => x.dataset.path.split('.')[3]);
      t.check(outer.includes('interface_top') && !outer.some((n) => n.startsWith('solid_to_')), 'its outer surfaces take a heat condition; the shared wall does not (' + outer.join(', ') + ')');
      t.change(t.one('[data-path="solids.solid.boundaries.interface_top.thermal"]'), 'convection');
      await t.until(() => !!t.one('[data-path="solids.solid.boundaries.interface_top.h"]'), 'the convection inputs');
      t.check(!!t.one('[data-path="solids.solid.boundaries.interface_top.h"]') && !!t.one('[data-path="solids.solid.boundaries.interface_top.Ta"]'),
        'convection asks for a coefficient and the surroundings\' temperature');
    }
    t.check(t.one('[data-path="physics.flow"]').value === 'compressible', 'the flow now carries temperature');
    const shared = t.all('details.bpatch', panel).find((d) => d.dataset.patch === 'region0_to_solid_interface');
    t.check(!!shared && /heat to solid/.test(t.one('summary', shared).textContent), 'the shared wall is listed as a wall with its heat going to the solid');
    t.check(/further solid wall/.test((t.one('#solveAddSolid') || {}).textContent), 'a case that has a solid offers a further one');
    let refused = '';
    try { await ctx.post('tool/run_mesh', { case: S.case, overwrite: true, threads: 1 }); } catch (e) { refused = e.message; }
    t.check(/not meshed itself/.test(refused), 'the mesher refuses to run on the new case (it would lose the solid)');
  });
}
