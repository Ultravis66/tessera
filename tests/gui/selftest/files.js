// SPDX-License-Identifier: GPL-3.0-or-later
// A case kept as it is (a copy of OpenFOAM's bubbleColumn with its mesh): what it is, its files, the editor, a wrong
// name found by "Test the files" and mended by a click, the copies of before, and the form's warning.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    await t.until(() => app.MODES.solve, 'the solver module');
    app.setMode('solve');
    const panel = t.one('#solvePanel');
    await t.until(() => t.one('details[data-sec="files"]', panel), 'the panel of a case kept as it is');
    t.one('details[data-sec="keepAbout"]').open = true;
    t.check(panel.textContent.includes('multiphaseEuler') && panel.textContent.includes('air, water'), 'its solver and phases are named');
    t.check(!t.one('#solveWrite') && !!t.one('#solveTest') && !!t.one('#solveRun'), 'no "Write files"; Test and Run are there');
    t.one('details[data-sec="files"]').open = true;
    const name = 'constant/phaseProperties', row = () => t.one('.item[data-file="' + name + '"]');
    await t.until(row, 'the list of files');
    t.click(row());
    await t.until(() => t.one('#feText') && t.one('#feText').value.includes('purePhaseModel'), 'the editor');
    const text = () => t.one('#feText'), set = (v) => { text().value = v; text().dispatchEvent(new Event('input', { bubbles: true })); };
    t.check(t.one('#feGutter').textContent.split('\n').length >= text().value.split('\n').length, 'every line has a number');
    const was = text().value;
    set(was + '\n// not saved');
    await app.openCase(ctx.S.case);
    t.check(!t.one('#fileEditor').hidden && text().value.endsWith('// not saved'), 'the case loaded again (a mesh or a run is ready): the editor keeps its text');
    set(was.replace('{', ''));
    await t.until(() => t.one('#feLint') && t.one('#feLint').textContent.trim(), 'the remark on the brackets');
    t.check(!!t.one('#feLint').textContent.trim(), 'a bracket too few is told: ' + t.one('#feLint').textContent.trim().slice(0, 80));
    set(was.replace('purePhaseModel', 'purPhaseModel'));
    t.click('#feTest');
    await t.until(() => t.one('.fmsg'), 'the outcome of the test', 60000);
    t.check(t.one('.fmsg').textContent.includes(name) && /line \d+/.test(t.one('.fmsg').textContent), 'a wrong name: its file and line');
    const good = t.all('.fnames a').find((a) => a.textContent === 'purePhaseModel');
    if (t.check(!!good, 'the names OpenFOAM knows (' + t.all('.fnames a').length + ')')) {
      t.click(good);
      await t.until(() => text() && text().value === was, 'the good name in its place');
      t.check(text().value === was, 'a click on one puts it in the place of the wrong one');
      t.click('#feSave');
      await t.until(() => t.one('#feNote').textContent === 'saved', 'saved');
    }
    t.click('#feClose');
    await t.until(() => !t.one('#fileBefore').disabled, 'the copies');
    t.click('#fileBefore');
    await t.until(() => t.modalOpen() && t.one('.fsets, #modalBody [data-all]'), 'the files as they were');
    t.check(t.all('#modalBody [data-all]').length >= 2, 'a copy of each step is kept (' + t.all('#modalBody [data-all]').length + ')');
    t.modalButton('Close'); await t.sleep(200);
    t.click('#keepForm');
    await t.until(() => t.modalOpen(), 'the question before the form');
    t.check(/copy of every file it replaces/.test(t.one('#modalBody').textContent), 'going over to the form says what happens to the files');
    t.modalButton('Cancel'); await t.sleep(200);
    t.check(!!t.one('#keepForm'), 'Cancel leaves the case as it is');
  });
}
