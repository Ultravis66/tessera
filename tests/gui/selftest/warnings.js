// SPDX-License-Identifier: GPL-3.0-or-later
// What the mesher itself warned about shows in the run panel: a mesh with such a warning passes
// checkMesh like any other. The case is a coarse paddle with offset layers (warn_layers).
import { harness } from './lib.js';

export async function run(ctx) {
  const t = harness();
  await t.guard(async () => {
    const { S } = ctx;
    await t.until(() => !!(S.caseInfo && S.caseInfo.summary), 'the run summary');
    const w = (S.caseInfo.summary.warnings || []);
    t.check(w.length >= 2, 'the run summary carries the mesher\'s warnings (' + w.length + ')');
    await t.until(() => !!t.one('#qualityBody #runWarnings'), 'the warnings in the run panel');
    const box = t.one('#qualityBody #runWarnings');
    t.check(!!box && box.querySelectorAll('p').length === w.length, 'the run panel lists each of them');
    t.check(!!box && /more area in the mesh/.test(box.textContent) && /Offset layers:/.test(box.textContent),
      'among them the walls with layers that carry surplus area, named by stage');
    t.check(/Mesh OK/.test(t.one('#qualityBody').textContent), 'beside a mesh check that passes');
  });
}
