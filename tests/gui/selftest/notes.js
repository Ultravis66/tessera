// SPDX-License-Identifier: GPL-3.0-or-later
// Option notes: resting the pointer on a setting (its "?" or its name) shows what it does,
// when to use it, its advantage and disadvantage and a typical value.
import { harness } from './lib.js';

export async function run(ctx) {
  const t = harness();
  await t.guard(async () => {
    const { S } = ctx;
    await t.until(() => S.meshDict && S.schema, 'the settings');
    t.click(t.all('#tabs button').find((b) => b.dataset.tab === 'settings'));
    await t.sleep(300);
    const noted = S.schema.filter((e) => e.use).length;
    t.check(noted === S.schema.length, 'every setting carries notes: ' + noted + ' of ' + S.schema.length);
    const row = t.all('#tab-settings .setting').find((d) => /maxCellSize/.test(d.textContent));
    if (!t.check(!!row, 'the row of maxCellSize is shown')) return;
    const tip = t.one('#tooltip');
    const over = (el) => el.dispatchEvent(new MouseEvent('mouseenter'));
    const out = (el) => el.dispatchEvent(new MouseEvent('mouseleave'));

    over(row.children[2]);
    t.check(!tip.hidden, 'the "?" shows the card');
    const text = tip.textContent;
    t.check(/When to use/.test(text) && /Advantage/.test(text) && /Disadvantage/.test(text) && /Typical/.test(text),
      'the card has when to use, advantage, disadvantage and typical');
    t.check(/far from anything refined/.test(text), 'it carries the note of this setting');
    out(row.children[2]);
    t.check(tip.hidden, 'leaving hides it');

    over(row.children[0]);
    t.check(tip.hidden, 'the name does not show it at once');
    await t.sleep(700);
    t.check(!tip.hidden && /When to use/.test(tip.textContent), 'after a short rest on the name the same card shows');
    out(row.children[0]);
    t.check(tip.hidden, 'leaving the name hides it');
  });
}
