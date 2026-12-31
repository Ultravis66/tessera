// SPDX-License-Identifier: GPL-3.0-or-later
// A finished conjugate heat transfer run in the GUI: the run monitor draws the temperatures and
// the heat through the shared wall, and Results reads the solid beside the fluid.
//
// Needs the validation case in the server's case folder as cht_result:
//   tests/solver/cht/run.py --work <cases>/cht        (makes <cases>/cht/case, run for 20 s)
//   cp -r <cases>/cht/case <cases>/cht_result
// Without it the test says so and checks nothing.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    const { S, api } = ctx;
    await t.sleep(1500);
    await t.until(() => S.caseInfo || !t.one('#toast').hidden, 'the case or an error');
    if (!S.caseInfo) { t.note('skipped: there is no case cht_result (see the head of this test for how to make it)'); return; }
    await t.until(() => app.MODES.solve && app.MODES.results, 'the modules');
    app.setMode('solve');
    const panel = t.one('#solvePanel');
    await t.until(() => t.all('details[data-sec]', panel).length > 0, 'the setup form');
    t.check(!!t.one('details[data-sec="solid_solid"]'), 'the setup has the solid\'s section');
    t.click(t.one('#solveBar button[data-view="monitor"]'));
    await t.until(() => !t.one('#solveMonitor').hidden && /Residuals/.test(t.one('#monRes').textContent), 'the run monitor');
    await t.until(() => !t.one('#monTemp').hidden, 'the temperature chart', 30000);
    const temp = t.one('#monTemp').textContent, heat = t.one('#monHeat').textContent;
    t.check(!t.one('#monTemp').hidden && /Mean temperature/.test(temp) && /solid solid/.test(temp) && /wall region0_to_solid_interface/.test(temp),
      'the monitor draws the mean temperature of the solid and of the shared wall');
    t.check(!t.one('#monHeat').hidden && /Heat transfer rate through the coupled walls/.test(heat), 'and the heat through the shared wall');
    t.check(/e \(solid\)/.test(t.one('#monRes').textContent), 'the residuals list the solid\'s energy beside the fluid\'s');

    const info = await api('results/info', { case: S.case });
    const names = info.patches.map((p) => p.name);
    t.note('result surfaces: ' + names.join(', '));
    t.check(names.includes('solid:interface_top') && names.includes('region0_to_solid_interface'), 'Results lists the solid\'s surfaces beside the fluid\'s');
    t.check(info.fields.some((f) => f.id === 'T'), 'temperature is offered');
    const time = info.times[info.times.length - 1];
    const got = await ctx.post('results/surface', { case: S.case, time, field: 'T', kind: 'slice', origin: [0, 0.002, 0.002], normal: [0, 0, 1] }).catch((e) => ({ error: e.message }));
    const cut = got && got.parts ? got.parts[0] : null;
    if (cut && cut.range) {
      t.check(cut.range[0] < 301 && cut.range[1] > 349, 'a plane cut of temperature runs through water and steel (' + cut.range[0].toFixed(1) + ' to ' + cut.range[1].toFixed(1) + ' K)');
    } else t.check(false, 'a plane cut of temperature: ' + JSON.stringify(got).slice(0, 120));
  });
}
