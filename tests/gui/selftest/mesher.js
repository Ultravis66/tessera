// SPDX-License-Identifier: GPL-3.0-or-later
// The mesher view and the mode switch still work with the other modes loaded.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    const { S, groups } = ctx;
    await t.until(() => S.patches.size > 0, 'the mesh patches');
    t.check(S.patches.size > 0, 'mesh patches are loaded (' + S.patches.size + ')');
    t.check(groups.mesh.visible && groups.mesh.children.length > 0, 'the mesh is in the view');
    const cm = S.caseInfo?.summary?.checkMesh;
    for (const [name, value] of [['Cells', cm?.regular?.cells], ['concave cells', cm?.extended?.concave]]) {
      if (value == null) continue;
      const row = t.all('#qualityBody tr').find((r) => r.querySelector('th')?.textContent === name);
      t.check(row?.querySelector('td')?.textContent === value.toLocaleString(),
        'the Quality panel shows the exact ' + name + ' count (' + value + ')');
    }
    // faces squashed to a line: the count of the last check, and a way there only where there is one
    const flat = S.caseInfo?.summary?.acceptance?.squashedFaces;
    if (flat) {
      t.check(t.one('#squashedFaces').textContent === 'Faces squashed to a line ' + flat.faces.toLocaleString() + ' of ' + flat.total.toLocaleString(),
        'the Quality panel counts the faces squashed to a line (' + flat.faces + ')');
      const there = t.one('#firstSquashed');
      t.check(flat.faces ? there?.dataset.fly === flat.first.join(',') : !there, 'the button to the first of them is there only if there is one');
      const told = (S.caseInfo.summary.warnings || []).some((w) => /squashed to a line/.test(w.text));
      t.check(told === flat.faces > 0, 'and so is the warning');
    }
    // the mesh against the shape of the geometry: one row for each place in the summary, each a way there
    const shape = S.caseInfo?.summary?.wallShape;
    if (shape?.measured) {
      const rows = t.all('#wallShape tr[data-fly]');
      t.check(rows.length === (shape.list || []).length, 'the Quality panel lists the places that are off the geometry (' + rows.length + ')');
      t.check(rows.every((r, i) => r.dataset.fly === shape.list[i].at.join(',') && r.children[2].textContent === shape.list[i].cells.toFixed(1)),
        'with where each is and by how many cells');
      if (S.caseInfo.summary.status === 'REVIEW(shape)') {
        t.check(/does not follow the geometry in/.test(t.one('#verdict').textContent), 'and the verdict says it in words');
        t.check((S.caseInfo.summary.warnings || []).some((w) => w.stage === 'Shape'), 'and so does a warning');
      }
    }
    // beside each patch: the share of it with layers as measured on the finished mesh, and nothing where none were asked for
    const report = S.caseInfo?.summary?.layerReport;
    const asked = Object.keys(report || {}).filter((n) => S.patches.has(n));
    if (asked.length) {
      const beside = (n) => t.all('#patchList .item').find((r) => r.querySelector('.name').textContent === n).querySelector('.meta').textContent;
      const right = (n) => (report[n] ? beside(n).endsWith(' · ' + report[n].areaWithLayersPct.toFixed(1) + ' %') : !beside(n).includes('%'));
      const listAgain = async () => {
        const box = ctx.renderer.domElement.getBoundingClientRect();
        ctx.renderer.domElement.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: box.left + 3, clientY: box.top + 3 }));
        await t.sleep(200);
        t.all('#ctxmenu *').find((e) => !e.children.length && /^Show all/.test(e.textContent)).click();
        await t.sleep(200);
      };
      t.check([...S.patches.keys()].every(right), 'the patch list shows the measured share of each wall with layers');
      const one = report[asked[0]];
      delete report[asked[0]]; await listAgain();
      t.check([...S.patches.keys()].every(right), 'and nothing beside a patch without layers (' + beside(asked[0]) + ')');
      report[asked[0]] = one; await listAgain();
      t.check(right(asked[0]), 'the share is back with the layers');
    }
    await t.until(() => app.MODES.solve && app.MODES.results, 'the solver and results modules');
    t.check(!!app.MODES.solve, 'solver module loaded' + (S.modeError ? ' (' + S.modeError + ')' : ''));
    t.check(!!app.MODES.results, 'results module loaded');
    t.check(t.one('#stopMesh').hidden, 'Stop mesher is hidden while nothing runs');
    t.click('#toggleLog'); await t.sleep(300);
    t.check(!t.one('#logdock').hidden, 'the Log button opens the log dock');
    await t.until(() => t.one('#logBody').textContent.length > 0, 'log text');
    t.check(t.one('#logBody').textContent.length > 0, 'the log dock shows text');
    t.click('#toggleLog'); await t.sleep(200);
    t.check(t.one('#logdock').hidden, 'the Log button closes it');
    for (const mode of ['prep', 'solve', 'results', 'mesher']) {
      app.setMode(mode); await t.sleep(400);
      t.check(S.mode === mode && t.one('#modeTabs button.active').dataset.mode === mode, 'switch to ' + mode);
    }
    await t.sleep(1500);
    t.check(groups.mesh.visible && !groups.solve.visible && !groups.res.visible, 'back in the mesher only its content shows');
    t.check(t.one('#solvePanel').hidden && t.one('#resultsPanel').hidden && t.one('#prepPanel').hidden, 'the other panels are hidden');
    // right-click in the view must open the mesher's menu, not throw
    const cv = ctx.renderer.domElement; const r = cv.getBoundingClientRect();
    cv.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: r.left + r.width / 2, clientY: r.top + r.height / 2 }));
    await t.sleep(200);
    t.check(!t.one('#ctxmenu').hidden, 'right-click opens a menu');
    t.one('#ctxmenu').hidden = true;
    // a run whose mesher has finished while its checks still run: the mesh is shown and the chip says so
    S.shownWhileChecking = false;
    await app.onRunStatus({ running: true, pass: 0, lastStep: 'meshOptimisation' });
    t.check(/running · pass 0 · meshOptimisation/.test(t.one('#statusChip').textContent), 'while the mesher works the chip names its pass and step');
    await app.onRunStatus({ running: true, checking: true, pass: 0 });
    t.check(S.shownWhileChecking === true && S.patches.size > 0, 'once only the checks are left the case is loaded again: the mesh is in the view');
    t.check(/mesh written · checking/.test(t.one('#statusChip').textContent), 'and the chip says the mesh is written and being checked');
    await app.onRunStatus({ running: true, checking: true, pass: 0 });
    t.check(/mesh written · checking/.test(t.one('#statusChip').textContent) && !t.one('#stopMesh').hidden, 'it stays so while the checks run, with Stop at hand');
    await app.onRunStatus({ running: false, status: 'PASS cells=1' });
    t.check(S.shownWhileChecking === false && t.one('#stopMesh').hidden && !/checking/.test(t.one('#statusChip').textContent), 'when the run ends the case shows its result');
    // New case: made in the folder worked in (the one the open case lies in) unless another is chosen
    t.click('#newCase');
    await t.until(() => !!t.one('#ncFolder'), 'the New case dialog');
    t.check(t.one('#ncFolder').value === S.case.replace(/\/[^/]+$/, '') && !!t.one('[data-pick=ncFolder]'), 'New case offers the folder worked in (' + t.one('#ncFolder').value + '), with Browse');
    t.modalButton('Cancel');
  });
}
