// SPDX-License-Identifier: GPL-3.0-or-later
// Mesher, Settings tab: the groups open, and the per-patch size table (Patches) takes a
// target and a minimum, shows what the mesher will use, and puts the change with the other edits.
import { harness } from './lib.js';

export async function run(ctx) {
  const t = harness();
  await t.guard(async () => {
    const { S } = ctx;
    await t.until(() => S.meshDict, 'the settings');
    t.click(t.all('#tabs button').find((b) => b.dataset.tab === 'settings'));
    await t.sleep(300);
    const tab = t.one('#tab-settings');
    const groups = t.all('details.group', tab).map((d) => d.querySelector('summary').textContent.trim());
    t.check(groups.length >= 5, 'setting groups: ' + groups.join(' | '));
    const method = t.all('details.group', tab).find((d) => d.querySelector('summary').textContent.startsWith('Boundary-layer method'));
    if (t.check(!!method, 'the boundary-layer method is its own group')) {
      t.check(!method.open, 'it is closed until clicked');
      method.open = true; await t.sleep(200);
      const cards = t.all('.card b', method).map((b) => b.textContent.replace('(default)', '').trim());
      t.check(cards.join(',') === 'Legacy,Legacy enhanced,Constraint planner,Offset layers', 'methods: ' + cards.join(', '));
      method.open = false;
    }
    const patches = t.all('details.group', tab).find((d) => d.querySelector('summary').textContent.trim() === 'Patches');
    if (!t.check(!!patches, 'there is a Patches group')) return;
    patches.open = true;
    await t.until(() => t.all('.psizes tr[data-patch]', patches).length > 0, 'the per-patch size table');
    const rows = t.all('.psizes tr[data-patch]', patches);
    if (!t.check(rows.length > 0, 'the table lists the surface patches (' + rows.map((r) => r.dataset.patch).join(', ') + ')')) { t.note(t.one('.psizes', patches) ? t.one('.psizes', patches).textContent.slice(0, 200) : 'no table'); return; }
    const heads = t.all('.psizes th', patches).map((h) => h.textContent);
    t.check(heads.join(',') === 'Patch · mesher uses,Target,Min,Distance', 'columns: ' + heads.join(', '));
    const name = rows[0].dataset.patch;
    const usesBefore = t.one('.uses', rows[0]).textContent;
    t.note(name + ' before: ' + usesBefore + ' | ' + t.one('.psizes p', patches).textContent.slice(0, 60));
    const size = S.sizes[name].size;
    t.change(t.one('input[data-key="cellSize"]', rows[0]), String(size / 4));
    await t.until(() => { const r = t.one('.psizes tr[data-patch="' + name + '"] .uses', patches); return r && r.textContent !== usesBefore; }, 'the new size');
    const row = t.one('.psizes tr[data-patch="' + name + '"]', patches);
    t.check(t.one('.uses', row).textContent !== usesBefore, 'a target a quarter of the size changes what the mesher uses (' + t.one('.uses', row).textContent + ')');
    t.check(t.one('input[data-key="cellSize"]', row).classList.contains('changed'), 'the changed input is marked');
    t.check(('localRefinement/' + name + '/cellSize') in S.edits, 'the change is among the pending edits');
    t.change(t.one('input[data-key="minCellSize"]', row), String(size / 2));
    await t.sleep(600);
    t.check(S.edits['localRefinement/' + name + '/minCellSize'] === size / 2, 'a minimum is taken too');
    t.change(t.one('.psizes tr[data-patch="' + name + '"] input[data-key="cellSize"]', patches), 'x');
    await t.sleep(400);
    t.check(S.edits['localRefinement/' + name + '/cellSize'] === size / 4, 'a wrong entry is refused');
    t.check(!t.one('#reviewEdits').disabled, 'Review changes is enabled');
    t.click('#discardEdits'); await t.sleep(600);
    t.check(Object.keys(S.edits).length === 0, 'Discard drops the edits');
    const again = t.all('details.group', t.one('#tab-settings')).find((d) => d.querySelector('summary').textContent.trim() === 'Patches');
    if (again) again.open = true;
    await t.until(() => { const r = t.one('.psizes tr[data-patch="' + name + '"] .uses'); return r && r.textContent === usesBefore; }, 'the original size to return');
    t.check(t.one('.psizes tr[data-patch="' + name + '"] .uses').textContent === usesBefore, 'after Discard the table shows the saved sizes again');
    const table = t.one('.psizes table'); const body = again.querySelector('.body');
    t.check(table.getBoundingClientRect().right <= body.getBoundingClientRect().right + 1, 'the table fits the panel (' + Math.round(table.getBoundingClientRect().width) + ' of ' + Math.round(body.getBoundingClientRect().width) + ' px)');
    again.scrollIntoView({ block: 'start' });
    await t.sleep(300);
  });
}
