// SPDX-License-Identifier: GPL-3.0-or-later
// The Guide: the button opens it, sections are listed and shown, tables and lists are rendered,
// search narrows the sections and "All sections" brings them back.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    const { S } = ctx;
    await t.until(() => S.info, 'the page');
    t.check(!!t.one('#guideOpen'), 'there is a Guide button');
    t.click('#guideOpen');
    await t.until(() => t.one('#guideText') && t.all('.guideToc a').length > 0, 'the guide');
    const n = t.all('.guideToc a').length;
    t.check(t.modalOpen() && n >= 8, 'the guide opens with its sections (' + n + ')');
    t.check(/one page/i.test(t.one('#guideText h3').textContent), 'the first section is shown (' + t.one('#guideText h3').textContent + ')');
    t.check(t.all('#guideText ol li').length >= 4, 'a numbered list is rendered');

    // another section: the table that compares the mesh paths and offset layers
    const link = t.all('.guideToc a').find((a) => /Choose the 3D mesh/.test(a.textContent));
    if (!t.check(!!link, 'the section on the 3D mesh paths is listed')) return;
    link.click();
    await t.until(() => /Choose the 3D mesh/.test(t.one('#guideText h3').textContent), 'that section');
    const cells = t.all('#guideText table.guideTable th').map((x) => x.textContent);
    t.check(cells.some((c) => /Snapped/.test(c)) && cells.some((c) => /Cut cell/.test(c)) && cells.some((c) => /Offset layers/.test(c)), 'its table has both paths and offset layers (' + cells.join(' | ') + ')');
    t.check(t.all('#guideText b').length > 0 && !/\*\*/.test(t.one('#guideText').textContent), 'bold text is rendered, no raw markers left');

    // search
    t.one('#guideSearch').value = 'trailing edge';
    t.click('#guideGo');
    await t.until(() => t.one('#guideAll'), 'the search result');
    const found = t.all('.guideToc a').length;
    t.check(found >= 1 && found < n, 'search narrows the sections (' + found + ' of ' + n + ')');
    t.check(/trailing edge/i.test(t.one('#guideText').textContent), 'the section shown mentions the words');

    t.one('#guideSearch').value = 'zzzz no such words';
    t.click('#guideGo');
    await t.until(() => /Nothing mentions/.test(t.one('.guideToc').textContent), 'the empty result');
    t.check(t.all('.guideToc a').length === 0, 'words that are nowhere give an empty list with a message');

    t.click('#guideAll');
    await t.until(() => t.all('.guideToc a').length === n, 'all sections again');
    t.check(t.all('.guideToc a').length === n, '"All sections" brings them back');
    t.modalButton('Close');
  });
}
