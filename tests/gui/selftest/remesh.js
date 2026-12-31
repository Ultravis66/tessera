// SPDX-License-Identifier: GPL-3.0-or-later
// A body given by its walls that moves as prescribed, with the mesh replaced on the way: the Motion
// section says how many of the meshes for the body's later places exist and makes the missing ones.
// The case (remesh_gui) is the flap of tests/solver/remesh/run.py with one of its two meshes removed;
// the runner prepares it.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    await t.until(() => app.MODES.solve, 'the solver module');
    app.setMode('solve');
    const panel = t.one('#solvePanel');
    await t.until(() => t.all('details[data-sec]', panel).length > 0, 'the setup form');
    const info = () => t.all('.sfield', panel).find((r) => /Replacement meshes/.test(r.textContent));
    await t.until(() => !!info(), 'the motion\'s fields');
    t.check(t.one('[data-path="physics.rotationMethod"]').value === 'walls' && !!t.one('[data-path="physics.rotationPatches"]')
      && t.one('[data-path="physics.remeshInterval"]').value === '0.1', 'the case moves a body given by its walls and replaces the mesh every 0.1 s');
    const button = () => info().querySelector('button[data-action="remesh"]');
    t.check(/1 of 2 generated/.test(info().textContent) && !!button() && /Generate meshes/.test(button().textContent),
      'one of the two meshes for the body\'s later places is missing: the form says so and offers to make them');
    t.check(/later body positions have not been generated yet/.test(panel.textContent), 'and the case cannot be written until then (listed among the problems)');
    t.click(button());
    await t.until(() => info() && /2 of 2 generated/.test(info().textContent), 'the mesher to make the missing mesh', 180000);
    t.check(/2 of 2 generated/.test(info().textContent) && !button(), 'the button runs the mesher for the missing time: both meshes are there, the button is gone');
    t.check(!/later body positions have not been generated yet/.test(t.one('#solvePanel').textContent), 'and the problem with it');
  });
}
