// SPDX-License-Identifier: GPL-3.0-or-later
// Drill for the runner (tests/gui/check_runner.py): the page opens the browser's own dialogs, which would stop
// a headless browser for good; the test helper answers them and the test ends.
import { harness } from './lib.js';

export async function run(ctx) {
  const t = harness();
  await t.guard(async () => {
    await t.until(() => ctx.S.caseInfo, 'the case');
    const yes = window.confirm('Drill: go on?');
    window.alert('Drill: a message');
    const typed = window.prompt('Drill: a name?', 'given');
    t.check(yes === true && typed === 'given', 'the dialogs were answered and the test went on');
  });
}
