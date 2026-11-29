// SPDX-License-Identifier: GPL-3.0-or-later
// Pre-processor, second half: a wing that is longer than its domain gets a disk-shaped enclosure whose flat
// faces cut it off, then repair, a cut by a plane, and the export as a case that opens in the Mesher.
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
    const step = async (button, word, ms = 60000) => {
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

    // the flow domain: a disk whose flat faces cut the wing off
    t.change(t.one('#prepEncShape'), 'cylinder');
    t.change(t.one('#prepEncA'), '0.5 0 -0.5'); t.change(t.one('#prepEncB'), '0.5 0 0.5'); t.change(t.one('#prepEncR'), '20');
    t.change(t.one('#prepEncName'), 'freestream');
    t.change(t.one('#prepEncFaces'), true);
    await t.sleep(100);
    t.check(!t.one('#prepEncEndsRow').hidden && t.one('#prepEncEndNames').value === 'end1 end2', 'a patch for each face: their names can be typed');
    t.change(t.one('#prepEncEndNames'), 'side1 side2');
    t.change(t.one('#prepEncCut'), true);
    const n0 = history().length;
    t.click('#prepEncAdd');
    await t.until(() => history().length === n0 + 2, 'the enclosure, and the body cut off at it', 90000);
    t.check(names().sort().join() === 'freestream,lower,side1,side2,upper', 'the wing ends at the side faces, its end caps are gone: ' + names().join(', '));
    t.check(/Closed and clean/.test(t.one('#prepChecks').textContent) && /× 1$/.test(size()), 'closed and clean, 1 long: ' + size());
    t.note(history().slice(-2).join(' | '));

    // repair: nothing to do on a clean surface, said as such
    for (const b of ['#prepDoWeld', '#prepDoFill']) { const n = history().length; t.click(b); await t.sleep(1500); t.note(b + ': ' + (history().length > n ? history()[n] : 'toast: ' + t.one('#toast').textContent)); }

    // a cut by a plane: half the span, closed by a symmetry patch
    t.change(t.one('#prepCutAxis'), 'z'); t.change(t.one('#prepCutPos'), '0'); t.change(t.one('#prepCutKeep'), '+'); t.change(t.one('#prepCutName'), 'mid');
    if (await step('#prepDoCut', 'cut')) t.check(names().includes('mid') && /× 0\.5$/.test(size()) && /Closed and clean/.test(t.one('#prepChecks').textContent), 'cut at z = 0: half the span, closed by the patch mid: ' + size());

    // export as a case
    t.change(t.one('#prepExpName'), 'prep_all_case');
    t.click('#prepNewCase');
    await t.until(() => S.case && /prep_all_case$/.test(S.case) && S.mode === 'mesher', 'the case is made and opened in the Mesher', 90000);
    t.check(/prep_all_case$/.test(S.case || ''), 'the new case is open: ' + S.case);
    await t.until(() => t.all('.setup .ptable tr[data-patch]').length >= 5, 'its patches in Setup', 60000);
    const made = t.all('.setup .ptable tr[data-patch]').map((r) => r.dataset.patch);
    t.check(made.length === 5 && ['freestream', 'lower', 'upper', 'mid'].every((n) => made.includes(n)), 'Setup lists its patches: ' + made.join(', '));
  });
}
