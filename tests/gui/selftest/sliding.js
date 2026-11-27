// SPDX-License-Identifier: GPL-3.0-or-later
// A sliding-mesh case (two meshed regions joined by tools/solver/sliding.py) in the GUI: it opens
// like any case, the mesher is not offered a run that would destroy it, and the Solver tab shows
// the rotation as a sliding mesh with the interface patches and the walls that turn.
//
// Needs the case sliding_demo in the server's case folder:
//   tests/solver/sliding_mesh/run.py --work <cases>/sliding_mesh
//   tools/solver/sliding.py assemble --stator <cases>/sliding_mesh/paddle/stator \
//       --rotor <cases>/sliding_mesh/paddle/rotor --out <cases>/sliding_demo --rpm 60
// Without it the test says so and checks nothing.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    const { S, post } = ctx;
    await t.sleep(1500);
    await t.until(() => S.caseInfo || !t.one('#toast').hidden, 'the case or an error');
    if (!S.caseInfo) { t.note('skipped: there is no case sliding_demo (see the head of this test for how to make it)'); return; }
    const st = (S.caseInfo.status || '').split(' ')[0];
    t.check(S.caseInfo.hasMesh && st === 'PASS', 'the assembled case opens with its mesh (status ' + st + ')');
    await t.until(() => app.MODES.solve, 'the solver module');
    let refused = '';
    try { await post('tool/run_mesh', { case: S.case, overwrite: true, threads: 1 }); } catch (e) { refused = e.message; }
    t.check(/not meshed itself/.test(refused), 'the mesher refuses to run on it: ' + refused.slice(0, 70));

    app.setMode('solve');
    const panel = t.one('#solvePanel');
    await t.until(() => t.all('details[data-sec]', panel).length > 0, 'the setup form');
    const method = t.one('[data-path="physics.rotationMethod"]');
    if (t.check(!!method, 'the Rotation section offers a method')) {
      t.check(method.value === 'slidingMesh', 'the method is "Sliding mesh" (' + method.options[method.selectedIndex].textContent + ')');
    }
    t.check(/sliding mesh/.test(t.one('details[data-sec="rotation"] summary').textContent), 'the section\'s heading says sliding mesh');
    const zone = t.one('[data-path="physics.rotationZone"]');
    t.check(!!zone && zone.value === 'rotating', 'the rotating zone is the rotor region');
    t.check(t.one('[data-path="physics.time"]').value === 'transient', 'the run is transient');
    const role = (p) => { const el = t.one('[data-path="boundaries.' + p + '.role"]'); return el ? el.value : null; };
    const patches = t.all('details.bpatch', panel).map((d) => d.dataset.patch);
    t.note('patches: ' + patches.join(', '));
    t.check(role('rotorInterface') === 'slidingInterface' && role('statorInterface') === 'slidingInterface',
      'both interface patches are set as "Sliding interface"');
    t.check(patches.filter((p) => p.startsWith('nonConformal')).length === 4, 'the four coupling patches of the interface are listed (set by the mesh)');

    // the paddle turns with the region
    t.click(t.one('details.bpatch[data-patch="paddle"] summary'));
    await t.until(() => !!t.one('[data-path="boundaries.paddle.motion"]'), 'the paddle\'s inputs');
    const motion = t.one('[data-path="boundaries.paddle.motion"]');
    const frame = [...motion.options].find((o) => o.value === 'frame');
    if (t.check(!!frame && /rotating region/.test(frame.textContent), 'a wall can be set to "' + (frame ? frame.textContent : '?') + '"')) {
      t.change(motion, 'frame');
      await t.until(() => t.one('[data-path="boundaries.paddle.motion"]') && t.one('[data-path="boundaries.paddle.motion"]').value === 'frame', 'the new wall motion');
      await t.sleep(500);
      t.check(t.one('[data-path="boundaries.paddle.motion"]').value === 'frame', 'the paddle turns with the rotating region');
    }
    // the region may rock to and fro instead of turning
    const motionOf = () => t.one('[data-path="physics.rotationMotion"]');
    if (t.check(!!motionOf() && motionOf().value === 'steady' && !!t.one('[data-path="physics.rotationRpm"]'), 'the motion is a constant speed in rpm, or oscillating')) {
      t.change(motionOf(), 'oscillating');
      await t.until(() => !!t.one('[data-path="physics.rotationAmplitude"]'), 'the oscillation\'s inputs');
      t.check(!!t.one('[data-path="physics.rotationAmplitude"]') && !!t.one('[data-path="physics.rotationFrequency"]') && !t.one('[data-path="physics.rotationRpm"]'),
        'oscillating asks for an amplitude and a frequency instead of the speed');
      t.change(motionOf(), 'free');
      await t.until(() => !!t.one('[data-path="physics.rotationInertia"]'), 'the inputs of a body driven by the flow');
      t.check(!!t.one('[data-path="physics.rotationInertia"]') && !!t.one('[data-path="physics.rotationDamping"]') && !!t.one('[data-path="physics.rotationRpm"]')
        && !t.one('[data-path="physics.rotationAmplitude"]'), 'driven by the flow asks for the moment of inertia, a starting speed and a load');
      t.change(motionOf(), 'steady');
      await t.until(() => !!t.one('[data-path="physics.rotationRpm"]') && !t.one('[data-path="physics.rotationInertia"]'), 'the speed again');
      t.check(!t.one('[data-path="physics.rotationAmplitude"]') && !t.one('[data-path="physics.rotationInertia"]'), 'back to a constant speed');
    }
    // a steady run is refused with the reason
    t.change(t.one('[data-path="physics.time"]'), 'steady');
    await t.until(() => /sliding mesh needs a transient run/.test(panel.textContent), 'the reason a steady run is refused');
    t.check(/sliding mesh needs a transient run/.test(panel.textContent), 'a steady run is refused: a sliding mesh needs a transient run');
    t.change(t.one('[data-path="physics.time"]'), 'transient');
    await t.until(() => !/sliding mesh needs a transient run/.test(panel.textContent), 'the transient run again');
    t.check(!/sliding mesh needs a transient run/.test(panel.textContent), 'back to transient the setup is accepted');
  });
}
