// SPDX-License-Identifier: GPL-3.0-or-later
import { harness } from './lib.js';

export async function run(ctx) {
  const t = harness();
  await t.guard(async () => {
    const field = document.querySelector('#runThreads');
    await t.until(() => ctx.S.info && ctx.S.info.cores > 0, 'the CPU allocation');
    const cores = ctx.S.info.cores;
    t.check(Number(field.max) === cores, 'the thread field allows all ' + cores + ' available physical cores');
    t.check(Number(field.value) === cores && field.validity.valid, 'the default is valid for this allocation');
  });
}
