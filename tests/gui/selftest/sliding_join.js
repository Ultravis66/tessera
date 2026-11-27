// SPDX-License-Identifier: GPL-3.0-or-later
// "Sliding mesh from two cases" in the Solver tab: the open case (the part that stands still) is
// joined with the case of the turning region into a new case, which opens with the rotation set
// up as a sliding mesh.
//
// Needs two meshed cases in the server's case folder, sliding_stator and sliding_rotor:
//   tests/solver/sliding_mesh/run.py --work <cases>/sliding_mesh
//   cp -r <cases>/sliding_mesh/paddle/stator <cases>/sliding_stator
//   cp -r <cases>/sliding_mesh/paddle/rotor  <cases>/sliding_rotor
// The join makes <cases>/sliding_joined_selftest; the runner removes an earlier one when
// GUI_TEST_CASES names the case folder. Without the cases the test says so and checks nothing.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    const { S } = ctx;
    await t.sleep(1500);
    await t.until(() => S.caseInfo || !t.one('#toast').hidden, 'the case or an error');
    const rotor = (S.cases || []).find((c) => /\/sliding_rotor$/.test(c.case));
    if (!S.caseInfo || !rotor) { t.note('skipped: the cases sliding_stator and sliding_rotor are not there (see the head of this test)'); return; }
    await t.until(() => app.MODES.solve, 'the solver module');
    app.setMode('solve');
    const panel = t.one('#solvePanel');
    await t.until(() => t.all('details[data-sec]', panel).length > 0, 'the setup form');
    if (!t.check(!!t.one('#solveSliding'), 'the Rotation section offers "Sliding mesh from two cases"')) return;
    t.click('#solveSliding');
    await t.until(() => t.modalOpen(), 'the dialog');
    const options = t.all('#slRotor option').map((o) => o.value);
    t.check(options.includes(rotor.case) && !options.includes(S.case), 'the other meshed cases are offered as the turning region (' + options.length + ')');
    t.check(t.one('#slStatorPatch').value === 'statorInterface', 'the interface patch of this case is found by its name');
    t.change(t.one('#slRotor'), rotor.case);
    t.change(t.one('#slAxis'), '1 0'); t.change(t.one('#slName'), 'sliding_joined_selftest');
    t.modalButton('Join');
    await t.sleep(600);
    t.check(t.modalOpen() && /three numbers/.test(t.one('#toast').textContent), 'an axis of two numbers is refused and the dialog stays open');
    t.change(t.one('#slAxis'), '1 0 0'); t.change(t.one('#slRpm'), '120');
    if ((S.cases || []).some((c) => /\/sliding_joined_selftest$/.test(c.case))) {
      t.note('the join itself is skipped: sliding_joined_selftest exists (set GUI_TEST_CASES for the runner to remove it)');
      t.modalButton('Cancel');
      return;
    }
    t.modalButton('Join');
    await t.until(() => /\/sliding_joined_selftest$/.test(S.case || '') && !t.modalOpen(), 'the joined case to open', 120000);
    if (!t.check(/\/sliding_joined_selftest$/.test(S.case || ''), 'the two meshes are joined and the new case opens')) return;
    await t.until(() => S.mode === 'solve' && !!t.one('[data-path="physics.rotationMethod"]'), 'the setup form of the new case');
    t.check(t.one('[data-path="physics.rotationMethod"]').value === 'slidingMesh', 'its rotation is a sliding mesh');
    t.check(t.one('[data-path="physics.rotationRpm"]').value === '120', 'at the speed given (' + t.one('[data-path="physics.rotationRpm"]').value + ' rpm)');
    const patches = t.all('details.bpatch', panel).map((d) => d.dataset.patch);
    t.check(patches.includes('paddle') && patches.includes('inlet') && patches.filter((p) => p.startsWith('nonConformal')).length === 4,
      'with the patches of both cases and the coupled interface');
    const r = app.MODES.solve.lastSliding ? app.MODES.solve.lastSliding() : null;
    if (r) t.note('joined: ' + r.cells + ' cells, checkMesh ' + (r.meshOK ? 'OK' : 'failed'));
    t.check(!!r && r.meshOK, 'checkMesh passes on the joined mesh');
  });
}
