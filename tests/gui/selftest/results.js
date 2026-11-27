// SPDX-License-Identifier: GPL-3.0-or-later
// The Results tab on a case with saved results: every kind of layer, the colour scale, the
// legend, the probe and the surface report.
import { harness } from './lib.js';

export async function run(ctx, app, variant) {
  const t = harness();
  await t.guard(async () => {
    const { S, groups } = ctx;
    await t.until(() => app.MODES.results, 'the results module');
    if (!t.check(!!app.MODES.results, 'results module loaded' + (S.modeError ? ' (' + S.modeError + ')' : ''))) return;
    app.setMode('results');
    const panel = t.one('#resultsPanel');
    await t.until(() => !!t.one('#resTime'), 'the results panel');
    if (!t.check(!!t.one('#resTime'), 'saved times are listed')) { t.note(panel.textContent.slice(0, 200)); return; }
    const times = t.all('#resTime option').map((o) => o.value);
    t.check(times.length >= 2 && t.one('#resTime').value === times[times.length - 1], 'the latest time is selected (' + times.join(', ') + ')');
    await t.until(() => groups.resOutline.children.length > 0, 'the geometry outline');
    t.check(groups.resOutline.children.length === 1, 'the geometry outline is drawn');

    const layers = () => t.all('#resLayers details.rlayer');
    const objects = () => groups.res.children.length;
    const noErrors = () => t.all('#resLayers .bad').map((x) => x.textContent);
    async function add(button, what, expectMin) {
      const n = layers().length, o = objects();
      t.click(button);
      await t.until(() => layers().length === n + 1 && objects() > o && !t.one('#resLayers').textContent.includes('reading…'), what);
      t.check(layers().length === n + 1 && objects() >= o + (expectMin || 1), what + ' added (' + (objects() - o) + ' object' + (objects() - o === 1 ? '' : 's') + ')');
      const bad = noErrors(); if (bad.length) t.check(false, what + ' reports: ' + bad.join('; '));
    }
    await add('[data-add="patches"]', 'a coloured surface');
    t.check(!t.one('#resLegend').hidden && t.one('#resLegend .title').textContent.includes('Pressure'), 'the legend shows the quantity (' + t.one('#resLegend .title').textContent + ')');
    t.note('legend ticks: ' + t.all('#resLegend .ticks span').map((x) => x.textContent).join(' | '));
    await add('[data-add="slice"]', 'a plane cut');
    // move the plane and change its quantity
    const slice = layers()[1];
    const pos = t.one('input[data-k="pos"]', slice);
    const before = objects();
    pos.value = 300; pos.dispatchEvent(new Event('input', { bubbles: true }));
    await t.sleep(1500);
    await t.until(() => !t.one('#resLayers').textContent.includes('reading…'), 'the moved plane');
    t.check(objects() === before && noErrors().length === 0, 'moving the plane redraws it');
    const fieldSel = t.one('select[data-k="field"]', layers()[1]);
    const ids = t.all('option', fieldSel).map((o) => o.value);
    t.check(ids.includes('U') && ids.includes('pTotal') && ids.includes('Q'), 'quantities offered: ' + ids.join(', '));
    t.change(fieldSel, 'pTotal');
    await t.sleep(1200);
    await t.until(() => !t.one('#resLayers').textContent.includes('reading…'), 'the total-pressure cut');
    t.check(t.one('#resLegend .title').textContent.includes('Total pressure'), 'the legend follows the selected layer (' + t.one('#resLegend .title').textContent + ')');

    if (variant === 'vortices') {
      // hide the first two and show vortices and streamlines
      for (const d of layers().slice(0, 2)) t.change(t.one('input[data-k="visible"]', d), false);
      await add('#resVortexQ', 'Q-criterion vortices');
      await add('[data-add="streamlines"]', 'streamlines');
    } else {
      await add('[data-add="vectors"]', 'vector arrows');
      await add('[data-add="iso"]', 'an iso-surface');
      await add('[data-add="streamlines"]', 'streamlines');
      await add('#resVortexL', 'lambda-2 vortices');
      // remove the last three again to keep the picture readable
      for (let i = 0; i < 3; i++) { t.click(t.one('button[data-k="remove"]', layers()[layers().length - 1])); await t.sleep(200); }
      t.check(layers().length === 3, 'layers can be removed (' + layers().length + ' left)');
    }

    // colour scale
    t.one('#resScaleGroup').open = true; await t.sleep(200);
    t.change(t.one('#resLevels'), '16'); await t.sleep(300);
    t.check(t.one('#resLegend .bar').style.background.includes('linear-gradient'), 'banded colours redraw the legend');
    t.change(t.one('#resCmap'), 'viridis'); await t.sleep(300);
    t.change(t.one('#resCmap'), 'turbo'); await t.sleep(300);
    if (t.check(!!t.one('#resRange'), 'the range of the selected layer can be set')) {
      const full = t.all('#resLegend .ticks span').map((x) => x.textContent).join(' | ');
      t.change(t.one('#resRange'), 'robust'); await t.sleep(300);
      const robust = t.all('#resLegend .ticks span').map((x) => x.textContent).join(' | ');
      t.check(robust !== full, 'leaving out the extreme 1 % narrows the range (' + full + '  ->  ' + robust + ')');
      t.change(t.one('#resRange'), 'fixed'); await t.sleep(300);
      t.check(t.one('#resMin') && !t.one('#resMin').disabled, 'a fixed range can be typed');
      t.change(t.one('#resRange'), 'all'); await t.sleep(300);
    }
    // probe: click in the middle of the view
    const cv = ctx.renderer.domElement; const r = cv.getBoundingClientRect();
    let probed = '';
    for (const f of [[0.5, 0.5], [0.45, 0.55], [0.55, 0.45], [0.4, 0.4], [0.6, 0.6], [0.5, 0.35], [0.5, 0.65]]) {
      const at = { bubbles: true, cancelable: true, clientX: r.left + r.width * f[0], clientY: r.top + r.height * f[1], button: 0 };
      t.one('#toast').hidden = true;
      cv.dispatchEvent(new PointerEvent('pointerdown', at)); cv.dispatchEvent(new PointerEvent('pointerup', at));
      await t.sleep(150);
      if (!t.one('#toast').hidden && t.one('#toast').textContent.includes(' at (')) { probed = t.one('#toast').textContent; break; }
    }
    t.check(probed !== '', 'a click on a surface reads the value there (' + probed.slice(0, 90) + ')');
    // report
    t.one('#resReportGroup').open = true; await t.sleep(200);
    t.click('#resRepRun');
    await t.until(() => t.all('#resReport table tr').length > 1, 'the surface report');
    t.check(t.all('#resReport table tr').length > 1, 'the surface report lists the patches (' + (t.all('#resReport table tr').length - 1) + ' rows)');
    t.note('report: ' + t.all('#resReport table tr').slice(1).map((x) => x.textContent).join(' ; ').slice(0, 200));
    // an earlier time
    t.click('#resPrev');
    await t.until(() => t.one('#resTime') && t.one('#resTime').value === times[times.length - 2] && !t.one('#resLayers').textContent.includes('reading…'), 'the earlier time');
    await t.sleep(800);
    t.check(t.one('#resTime').value === times[times.length - 2] && noErrors().length === 0, 'stepping to an earlier time reloads the layers');
    t.click('#resNext');
    await t.until(() => t.one('#resTime') && t.one('#resTime').value === times[times.length - 1], 'the latest time');
    await t.sleep(1500);
    await t.until(() => !t.one('#resLayers').textContent.includes('reading…'), 'the layers');
    ctx.fitView();
  });
}
