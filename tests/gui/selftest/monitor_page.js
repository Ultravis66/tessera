// SPDX-License-Identifier: GPL-3.0-or-later
// The run monitor of a solved case: every plot on one page or one that fills the window, the solver output docked at the
// bottom (its height is the user's), the axes above it, and the loading note of the Results page in the corner.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    await t.until(() => app.MODES.solve && app.MODES.results, 'the Simulation and Results pages');
    app.setMode('solve');
    await t.until(() => t.one('#solveBar button[data-view="monitor"]') && !t.one('#solveBar').hidden, 'the Simulation page');
    t.click(t.one('#solveBar button[data-view="monitor"]'));
    await t.until(() => t.one('#monRes svg'), 'the residual plot');
    const shown = () => t.all('.mon-grid .chart').filter((c) => c.offsetParent).length;
    t.click(t.one('[data-plots="all"]')); await t.sleep(300);
    const all = shown(), small = t.one('#monRes svg').getBoundingClientRect();
    t.check(all > 1 && t.one('.mon-tabs').hidden, 'all plots: ' + all + ' on one page, no tabs');
    // the solver output
    t.check(!t.one('#logdock').hidden && t.one('#logTitle').textContent === 'Solver output', 'the solver output is docked');
    await t.until(() => /Time = /.test(t.one('#logBody').textContent), 'the text of the solver');
    t.check(t.one('#logFile').value === 'log.foamRun' && t.one('#logKeyLabel').hidden, 'it shows the log of the solver');
    const monitor = t.one('#solveMonitor').getBoundingClientRect(), dock = t.one('#logdock').getBoundingClientRect();
    t.check(Math.abs(monitor.bottom - dock.top) < 2, 'the plots end where the output begins');
    // one plot
    t.click(t.one('[data-plots="one"]')); await t.sleep(300);
    const tabs = t.all('.mon-tabs button');
    t.check(shown() === 1 && tabs.length === all, 'single plot: one shown, a tab for each of the ' + tabs.length);
    const big = t.one('.chart.picked svg').getBoundingClientRect();
    t.check(big.width > small.width * 1.2 && big.height > small.height * 1.05, 'it is larger (' + Math.round(big.width) + ' x ' + Math.round(big.height) + ', before ' + Math.round(small.width) + ' x ' + Math.round(small.height) + ')');
    t.click(tabs[tabs.length - 1]); await t.sleep(300);
    t.check(t.one('.chart.picked .chart-title').textContent.startsWith(tabs[tabs.length - 1].textContent), 'a tab switches the plot');
    // drag the edge of the output down: it keeps that height, the plot takes the room
    const grip = t.one('#loggrip'), y = dock.top + 2;
    const at = (type, target, v) => target.dispatchEvent(new PointerEvent(type, { clientX: dock.left + 50, clientY: v, bubbles: true, cancelable: true }));
    at('pointerdown', grip, y); at('pointermove', window, y + 60); at('pointerup', window, y + 60); await t.sleep(400);
    const h = t.one('#logdock').offsetHeight, taller = t.one('.chart.picked svg').getBoundingClientRect().height;
    t.check(Math.abs(h - (dock.height - 60)) < 8 && taller > big.height + 30, 'dragged smaller: ' + Math.round(dock.height) + ' to ' + h + ' px, the plot grows');
    await t.sleep(2500);
    t.check(t.one('#logdock').offsetHeight === h, 'and it keeps that height');
    t.click(t.one('#monOutput')); await t.sleep(300);
    t.check(t.one('#logdock').hidden, 'the button hides the output');
    t.click(t.one('#monOutput')); await t.sleep(300);
    t.check(!t.one('#logdock').hidden, 'and brings it back');
    t.click(t.one('[data-plots="all"]')); await t.sleep(200);
    t.click(t.one('#monRes .chart-title')); await t.sleep(300);
    t.check(shown() === 1 && t.one('.chart.picked').id === 'monRes', 'a click on the title of a plot enlarges it');
    t.click(t.one('[data-plots="all"]'));
    // every page has its own log, open or closed
    app.setMode('mesher'); await t.sleep(300);
    t.check(t.one('#logdock').hidden && t.one('#toggleLog').textContent === 'Log', 'the Mesher page keeps its log closed');
    app.setMode('results'); await t.sleep(500);
    t.check(t.one('#logdock').hidden, 'so does the Results page');
    ctx.busy(true, 'Reading…');
    const b = t.one('#busy').getBoundingClientRect(), v = t.one('#viewport').getBoundingClientRect();
    ctx.busy(false);
    t.check(v.right - b.right < 30 && v.bottom - b.bottom < 30, 'the loading note stands in the lower right corner');
  });
}
