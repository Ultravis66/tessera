// SPDX-License-Identifier: GPL-3.0-or-later
// The folder browser: walk the folders, open a case that is outside the case folders,
// add a folder of cases to the case list and take it out again.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    const { S } = ctx;
    await t.until(() => S.case && S.info, 'the first case');
    const repo = S.info.build.replace(/\/[^/]+$/, '');
    const outside = repo + '/tests/regression/cases';          // cases the test server does not list
    const shown = () => t.one('#browseBox').dataset.path;       // the folder the dialog shows
    const rootsBefore = S.info.workRoots.length;
    t.check(!S.cases.some((c) => c.case.startsWith(outside + '/')), 'the regression cases are not in the case list at first');

    localStorage.removeItem('mesher.browsePath');               // start at the home folder, not where an earlier test left off
    t.click('#browseCase');
    await t.until(() => t.one('#browseList'), 'the folder browser');
    t.check(t.modalOpen() && !!t.one('#browsePath'), 'Browse… opens the folder browser');
    t.check(shown() !== outside, 'it starts at the home folder (' + shown() + ')');
    t.check(t.all('#browseList .item').length > 0, 'it lists folders (' + t.all('#browseList .item').length + ')');

    // type a path and go
    t.one('#browsePath').value = outside;
    t.click('#browseGo');
    await t.until(() => shown() === outside, 'the regression case folder');
    const n = t.all('#browseList .item.case').length;
    t.check(n >= 5, 'cases are marked in the list (' + n + ')');
    t.check(!!t.one('#browseAdd'), 'a folder of cases outside the list offers to add them');

    // a folder that does not exist says so and stays where it was
    t.one('#browsePath').value = outside + '/no_such_folder';
    t.click('#browseGo');
    await t.until(() => /not a folder/.test(t.one('#browseMsg').textContent), 'the message for a missing folder');
    t.check(/not a folder/.test(t.one('#browseMsg').textContent) && shown() === outside, 'a missing folder is reported and the dialog stays where it was');

    // up and back down by clicking
    t.click('#browseUp');
    await t.until(() => shown() === repo + '/tests/regression', 'the parent folder');
    t.check(shown() === repo + '/tests/regression', 'Up goes to the parent folder');
    const row = t.all('#browseList .item.dir').find((el) => el.dataset.go === outside);
    t.check(!!row && /has cases/.test(row.textContent), 'a folder with cases says so');
    if (row) row.click();
    await t.until(() => shown() === outside, 'the folder clicked');

    // add the whole folder
    t.click('#browseAdd');
    await t.until(() => S.cases.some((c) => c.case.startsWith(outside + '/')), 'the added cases in the case list');
    t.check(S.cases.filter((c) => c.case.startsWith(outside + '/')).length === n, 'Add puts all its cases in the case list');
    t.check(S.info.workRoots.includes(outside), 'the folder is a case folder now');
    await t.until(() => /already in your case list/.test(t.one('#browseHere').textContent), 'the updated dialog');
    t.check(!t.one('#browseAdd'), 'the offer goes once the folder is in the list');

    // take it out again
    const drop = t.all('#browseBox [data-drop]').find((el) => el.dataset.drop === outside);
    t.check(!!drop, 'the folder has a remove button');
    if (drop) drop.click();
    await t.until(() => !S.cases.some((c) => c.case.startsWith(outside + '/')), 'the cases leaving the list');
    t.check(S.info.workRoots.length === rootsBefore, 'removing the folder restores the case folders');

    // open one case from outside: only that case joins the list
    await t.until(() => !!t.one('#browseAdd'), 'the dialog after removing');
    const pick = t.all('#browseList .item.case').find((el) => /singleOrifice$/.test(el.dataset.case)) || t.all('#browseList .item.case')[0];
    const path = pick.dataset.case;
    pick.click();
    await t.until(() => S.case === path, 'the browsed case to open');
    t.check(S.case === path, 'clicking a case opens it (' + path.split('/').pop() + ')');
    t.check(!t.modalOpen(), 'the dialog closes');
    t.check(S.cases.filter((c) => c.case.startsWith(outside + '/')).length === 1, 'only that case joined the case list');
    t.check(t.one('#caseInput').value === path.split('/').pop(), 'the case box shows its short name');

    // leave the server as it was (the page still asks for the state of the mesh of the case it opened: let it have the answers)
    await t.sleep(1500);
    await ctx.post('roots', { remove: path });
    await app.refreshCases();
    t.check(S.info.workRoots.length === rootsBefore, 'the test leaves the case folders as they were');
  });
}
