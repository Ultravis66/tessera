// SPDX-License-Identifier: GPL-3.0-or-later
// Pre-processor, the Bodies group: a block and a pin are added to the open case's surface, the
// pin is subtracted from the block, copies are made along a line, and the copies are split into
// separate bodies again.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    const { S } = ctx;
    await t.until(() => S.caseInfo, 'the case');
    app.setMode('prep');
    await t.sleep(200);
    t.check(!t.one('#prepPanel').hidden && !!t.one('#prepBodyGroup'), 'the pre-processor shows the Bodies group');
    const names = () => t.all('#prepPatches .item .name').map((n) => n.textContent);
    const history = () => t.all('#prepHistory li').map((li) => li.textContent);
    // (the server may still hold the surface of an earlier session: a newly opened one has one line of history)
    t.click('#prepFromCase');
    await t.until(() => /triangles/.test(t.one('#prepInfo').textContent) && history().length === 1 && !names().includes('block'),
      'the surface of the open case');
    await t.sleep(300);
    const tick = (name, on = true) => {
      const row = t.all('#prepPatches .item').find((r) => t.one('.name', r).textContent === name);
      if (!row) return t.check(false, 'a patch called ' + name);
      const cb = t.one('input[type=checkbox]', row);
      if (cb.checked !== on) t.click(cb);
      return true;
    };
    const untickAll = () => names().forEach((n) => tick(n, false));
    const step = async (button, word) => {
      const n = history().length;
      t.click(button);
      return t.until(() => history().length === n + 1 && history()[n].includes(word), 'the step "' + word + '"', 60000);
    };
    const before = names();
    t.note('patches of the case: ' + before.join(', '));

    // two closed bodies, well away from the case's surface
    const add = async (shape, a, b, r, name) => {
      t.change(t.one('#prepEncShape'), shape);
      t.change(t.one('#prepEncA'), a); t.change(t.one('#prepEncB'), b);
      if (r) t.change(t.one('#prepEncR'), r);
      t.change(t.one('#prepEncName'), name); t.change(t.one('#prepEncType'), 'wall');
      t.change(t.one('#prepEncFaces'), false);
      return step('#prepEncAdd', 'add');
    };
    await add('box', '100 100 100', '101 101 101', null, 'block');
    await add('cylinder', '100.53 100.52 99.5', '100.53 100.52 101.5', '0.2', 'pin');
    t.check(names().includes('block') && names().includes('pin'), 'a block and a pin are added as walls');
    // subtract: both bodies come from the ticks
    t.change(t.one('#prepBoolOp'), 'difference');
    const n0 = history().length;
    t.click('#prepDoBool');
    await t.sleep(400);
    t.check(history().length === n0 && /set both bodies/.test(t.one('#toast').textContent), 'Apply without the bodies says how to set them');
    untickAll(); tick('block'); t.click('#prepBoolSetA');
    await t.sleep(200);
    t.check(t.one('#prepBoolAText').textContent === 'block', 'the first body is the ticked patch');
    // a patch belongs to one body: taken for the second, it leaves the first; Clear empties a body
    tick('block'); t.click('#prepBoolSetB');
    await t.sleep(300);
    t.check(t.one('#prepBoolBText').textContent === 'block' && t.one('#prepBoolAText').textContent === 'not set', 'a patch taken for the second body leaves the first');
    t.click('#prepBoolClearB');
    await t.sleep(200);
    t.check(t.one('#prepBoolBText').textContent === 'not set', 'Clear empties the second body');
    untickAll(); tick('block'); t.click('#prepBoolSetA');
    await t.sleep(200);
    untickAll(); tick('pin'); t.click('#prepBoolSetB');
    await t.sleep(200);
    t.check(t.one('#prepBoolBText').textContent === 'pin', 'the second body is the ticked patch');
    if (await step('#prepDoBool', 'subtract')) {
      t.note(history()[history().length - 1]);
      const m = /volume ([0-9.eE+-]+)/.exec(history()[history().length - 1]);
      // the block less a pin of radius 0.2 through it (64 segments: a little under pi r^2)
      t.check(!!m && Math.abs(+m[1] - (1 - Math.PI * 0.04)) < 0.002, 'the block less the pin: volume ' + (m ? m[1] : '?'));
      t.check(names().includes('block') && names().includes('pin'), 'the wall of the hole keeps the pin\'s patch');
      t.check(t.all('#prepPatches .item input:checked').length === 0, 'the ticks are cleared after combining');
    }

    // copies along a line, then apart again
    untickAll(); tick('block'); tick('pin');
    t.change(t.one('#prepPatKind'), 'line');
    t.check(!t.one('#prepPatLineRow').hidden && t.one('#prepPatAxisRow').hidden, 'along a line: the step is asked for, the axis is not');
    t.change(t.one('#prepPatCount'), '3'); t.change(t.one('#prepPatVector'), '3 0 0'); t.change(t.one('#prepPatSeparate'), false);
    const tris = () => +t.one('#prepInfo').textContent.replace(/[^0-9 ]/g, '').trim().split(' ')[0];
    const n1 = tris(), patches1 = names().length;
    if (await step('#prepDoPattern', 'pattern')) {
      t.check(names().length === patches1, 'the copies join the patches they came from');
      t.check(tris() > n1, 'two more instances: ' + n1 + ' -> ' + tris() + ' triangles');
    }
    untickAll(); tick('block');
    if (await step('#prepSplitBodies', 'split into bodies')) {
      t.check(names().includes('block_2') && names().includes('block_3'), 'split into separate bodies: block, block_2, block_3');
    }
    // round an axis, each copy its own patch
    untickAll(); tick('block_3');
    t.change(t.one('#prepPatKind'), 'axis'); t.change(t.one('#prepPatAxis'), 'z'); t.change(t.one('#prepPatCount'), '4');
    t.change(t.one('#prepPatAngle'), ''); t.change(t.one('#prepPatOrigin'), '0 0 0'); t.change(t.one('#prepPatSeparate'), true);
    if (await step('#prepDoPattern', 'pattern')) {
      t.check(/90 deg apart/.test(history()[history().length - 1]), 'four instances round z are 90 degrees apart');
      t.check(['block_3_2', 'block_3_3', 'block_3_4'].every((n) => names().includes(n)), 'each copy has a patch of its own');
    }
    // undo takes the last step back
    const n2 = history().length, p2 = names().length;
    t.click('#prepUndo');
    await t.until(() => history().length === n2 - 1, 'undo');
    t.check(names().length === p2 - 3, 'undo removes the three copies');
    t.check(before.every((n) => names().includes(n)), 'the patches of the case are all still there');
    // (for the screenshot)
    t.one('#prepBodyGroup').open = true; t.one('#prepBodyGroup').scrollIntoView();
  });
}
