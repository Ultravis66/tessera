// SPDX-License-Identifier: GPL-3.0-or-later
// Drill for the runner (tests/gui/check_runner.py): a test that reports one check and then never ends.
import { harness } from './lib.js';

export async function run(ctx) {
  const t = harness();
  await t.guard(async () => {
    await t.until(() => ctx.S.caseInfo, 'the case');
    t.check(true, 'reached the point where it hangs');
    await new Promise(() => {});
  });
}
