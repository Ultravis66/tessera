// SPDX-License-Identifier: GPL-3.0-or-later
// From one stage to the next: a meshed case offers "Continue to Solver" in the Mesher, a case
// with a finished run offers "Look at the results" in the Solver tab.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    const { S } = ctx;
    await t.until(() => S.caseInfo && app.MODES.solve && app.MODES.results, 'the case and the modules');
    app.setMode('mesher');
    await t.sleep(300);
    const next = t.one('#nextStep');
    const st = (S.caseInfo && S.caseInfo.status) || '';
    t.note('mesh status: ' + st.split(' ')[0]);
    const failed = !!st && st.split(' ')[0] !== 'PASS';
    if (S.caseInfo.hasMesh && !failed) {
      if (t.check(!!next && !next.hidden, 'a case with a mesh offers "Continue to Solver"')) {
        t.click(next);
        await t.until(() => S.mode === 'solve', 'the Solver tab');
        t.check(S.mode === 'solve' && t.one('#modeTabs button.active').dataset.mode === 'solve', 'the button opens the Solver tab');
        t.check(t.one('#nextStep').hidden, 'the button is shown in the Mesher only');
      }
    } else {
      t.check(!next || next.hidden, 'no "Continue to Solver" without a usable mesh');
      app.setMode('solve');
    }
    await t.until(() => t.all('details[data-sec]', t.one('#solvePanel')).length > 0, 'the setup form');
    const toResults = t.one('#solveToResults');
    const chip = t.one('#solvePanel .chip');
    t.note('run state: ' + (chip ? chip.textContent : '?'));
    if (chip && /finished|converged|stopped/.test(chip.textContent)) {
      if (t.check(!!toResults, 'a finished run offers "Look at the results"')) {
        t.click(toResults);
        await t.until(() => S.mode === 'results', 'the Results tab');
        t.check(S.mode === 'results', 'the button opens the Results tab');
        await t.until(() => !!t.one('#resTime'), 'the results panel');
      }
    } else t.check(!toResults, 'no "Look at the results" before a run has finished');
  });
}
