// SPDX-License-Identifier: GPL-3.0-or-later
// Pre-processor, first half of its groups on a wing: the order of the groups, units and position (scale along
// one axis, move, rotate) and the patch actions (rename on the row, merge, split at edges, flip, delete), each
// taken back with Undo. The second half is prep_domain.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    const { S } = ctx;
    await t.until(() => S.caseInfo, 'the case');
    app.setMode('prep');
    await t.sleep(200);
    const info = await (await fetch('/api/info')).json();
    const repo = info.build.replace(/\/[^/]+\/?$/, '');
    const names = () => t.all('#prepPatches .item .name').map((n) => n.textContent);
    const history = () => t.all('#prepHistory li').map((li) => li.textContent);
    const size = () => (t.one('#prepInfo').textContent.match(/size (.*)$/) || [])[1];
    const rowOf = (n) => t.all('#prepPatches .item').find((r) => t.one('.name', r).textContent === n);
    const tick = (n, on = true) => { const cb = t.one('input[type=checkbox]', rowOf(n)); if (cb.checked !== on) t.click(cb); };
    const untick = () => names().forEach((n) => tick(n, false));
    const step = async (button, word, ms = 20000) => {
      const n = history().length;
      t.click(button);
      const ok = await t.until(() => history().length === n + 1 && history()[n].includes(word), 'the step "' + word + '"', ms);
      if (!ok) t.note('history: ' + history().slice(-2).join(' | ') + ' · toast: ' + t.one('#toast').textContent);
      return ok;
    };
    const undo = async () => { const n = history().length; t.click('#prepUndo'); await t.until(() => history().length === n - 1, 'undo'); };
    const groups = t.all('#prepPanel details.group > summary').map((x) => x.textContent.trim());
    t.check(groups.join(' | ').startsWith('Geometry | Units, scale, move, rotate | Patches | Far field / enclosure | Bodies'), 'the groups are in the order of the work: ' + groups.join(' | '));
    for (const d of t.all('#prepPanel details.group')) d.open = true;

    // a wing made by the test server's own tool, 1.2 long
    t.change(t.one('#prepPath'), repo + '/tests/preprocess/data/wing_solid.stl');
    t.click('#prepOpenPath');
    await t.until(() => history().length === 1 && names().join() === 'upper,lower,tip', 'the wing opens with upper, lower, tip', 60000);
    t.check(/Closed and clean/.test(t.one('#prepChecks').textContent), 'it is closed and clean; size ' + size());

    // units and position
    t.change(t.one('#prepScale'), '1 1 2');
    if (await step('#prepDoScale', 'scale')) t.check(/× 2\.4$/.test(size()), 'scale 1 1 2 doubles the span only: ' + size());
    await undo();
    t.check(/× 1\.2$/.test(size()), 'undo puts it back: ' + size());
    t.change(t.one('#prepMove'), '0 0 0.25');
    await step('#prepDoMove', 'move'); await undo();
    t.change(t.one('#prepRotAngle'), '90');
    if (await step('#prepDoRotate', 'rotate')) t.check(/^0\.12 × 1 /.test(size()), 'rotated 90 degrees about z: ' + size());
    await undo();

    // patches
    t.click(t.one('button.rename', rowOf('tip')));
    await t.until(() => t.one('#prepDlgName'), 'the rename dialog of the row');
    t.change(t.one('#prepDlgName'), 'ends'); t.modalButton('OK');
    await t.until(() => names().includes('ends') && !names().includes('tip'), 'the row\'s rename button renames the patch');
    t.check(names().join() === 'upper,lower,ends', 'patches: ' + names().join(', '));
    untick(); tick('ends');
    if (await step('#prepSplit', 'split')) t.check(names().length === 4, 'Split at edges gives each end its own patch: ' + names().join(', '));
    await undo();
    untick(); tick('upper'); tick('lower'); t.change(t.one('#prepName'), 'skin');
    if (await step('#prepMerge', 'merge')) t.check(names().join() === 'skin,ends' || names().sort().join() === 'ends,skin', 'Merge into Name: ' + names().join(', '));
    await undo();
    untick(); tick('ends');
    await step('#prepFlip', 'flip'); await undo();
    untick(); tick('ends');
    window.confirm = () => true;          // Delete asks first; a dialog would stop a headless browser for good
    if (await step('#prepDelete', 'delete')) t.check(!names().includes('ends') && !/Closed and clean/.test(t.one('#prepChecks').textContent), 'Delete removes the patch and the surface is reported open: ' + t.one('#prepChecks').textContent);
    await undo();
    t.check(names().join() === 'upper,lower,ends' && /Closed and clean/.test(t.one('#prepChecks').textContent), 'undo brings it back, closed');

  });
}
