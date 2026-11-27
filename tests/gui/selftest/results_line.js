// SPDX-License-Identifier: GPL-3.0-or-later
// The Results tab: values along a line (XY plot) and its CSV.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    const { S, groups } = ctx;
    await t.until(() => app.MODES.results, 'the results module');
    if (!t.check(!!app.MODES.results, 'results module loaded' + (S.modeError ? ' (' + S.modeError + ')' : ''))) return;
    app.setMode('results');
    await t.until(() => !!t.one('#resTime') && !!t.one('#resLineGroup'), 'the results panel');
    t.one('#resLineGroup').open = true; await t.sleep(300);
    if (!t.check(!!t.one('#resLineFrom') && !!t.one('#resLinePlot'), 'the line plot has two end points and a Plot button')) return;
    t.note('default line: ' + t.one('#resLineFrom').value + '  ->  ' + t.one('#resLineTo').value);
    const ids = t.all('#resLineF0 option').map((o) => o.value).filter((x) => x);
    t.check(ids.includes('U') && ids.includes('p'), 'quantities offered: ' + ids.join(', '));
    t.change(t.one('#resLineF0'), 'U');
    t.change(t.one('#resLineF1'), 'p');
    t.click('#resLinePlot');
    await t.until(() => !!app.MODES.results.lastLine(), 'the values along the line', 60000);
    const d = app.MODES.results.lastLine();
    if (!t.check(!!d && d.series.length === 2 && d.distance.length === d.points, 'two quantities at ' + (d ? d.points : 0) + ' points')) return;
    const vals = d.series[0].values.filter((v) => v !== null);
    t.check(d.inside > 10 && vals.length === d.inside && vals.every((v) => isFinite(v) && v >= 0), d.inside + ' points inside the mesh carry a velocity magnitude (' + Math.min(...vals).toPrecision(3) + ' to ' + Math.max(...vals).toPrecision(3) + ')');
    await t.until(() => !!t.one('#resLineChart svg'), 'the chart');
    t.check(!!t.one('#resLineChart svg') && t.all('#resLineChart svg path').length >= 2, 'the chart is drawn with a line per quantity');
    t.check(!t.one('#resLineCsv').disabled, 'the numbers can be saved as CSV');
    t.check(!!groups.res.getObjectByName('resLineMarker'), 'the line is drawn in the view');
    // a line that leaves the mesh, and a bad entry
    t.one('#resLineFrom').value = '1e9 0 0';
    t.click('#resLinePlot');
    await t.sleep(1500);
    await t.until(() => app.MODES.results.lastLine() !== d, 'the second plot', 60000);
    const e = app.MODES.results.lastLine();
    t.check(e.inside < e.points, 'points outside the mesh are left out (' + e.inside + ' of ' + e.points + ' inside)');
  });
}
