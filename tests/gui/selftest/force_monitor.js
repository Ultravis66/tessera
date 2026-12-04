// SPDX-License-Identifier: GPL-3.0-or-later
// Optional test for a saved case with pressure and viscous force histories.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    await t.until(() => app.MODES.solve && ctx.S.caseInfo, 'the case and solver');
    app.setMode('solve');
    const area = () => t.one('[data-path="monitors.referenceArea"]');
    await t.until(() => t.one('#solveShowMonitor'), 'the solver setup');
    // the coefficients are optional (the forces are always recorded): ask for them, their reference values come with them
    const wanted = t.one('[data-path="monitors.coefficients"]');
    if (!area() && wanted && !wanted.checked) t.click(wanted);
    await t.until(() => area(), 'force settings');
    const original = area().value;
    t.click('#solveShowMonitor');
    const dragChart = () => t.one('#monDragParts');
    await t.until(() => t.one('#monDragParts svg'), 'saved drag contributions');
    t.check(dragChart().textContent.includes('pressure') && dragChart().textContent.includes('viscous'),
      'the saved pressure and viscous contributions are visible');
    const reference = () => t.one('#monCoef .chart-title').textContent;
    t.check(reference().includes('kg/m³') && reference().includes('m/s') && reference().includes('m²'),
      'the chart shows reference density, speed and area');
    if (!t.one('#monForceWindowLabel').hidden) {
      const firstTrace = () => dragChart().querySelector('svg path').getAttribute('d');
      const full = firstTrace();
      t.change(t.one('#monForceWindow'), '100');
      t.check(firstTrace().length < full.length, 'the last 100 samples redraw the force chart');
      t.change(t.one('#monForceWindow'), '0');
      t.check(firstTrace().length > 0 && firstTrace() !== full, 'full scale draws every sample on an axis that holds the start-up too');
      t.change(t.one('#monForceWindow'), 'focus');
      t.check(firstTrace() === full, 'the first choice (every sample, the axis fitted to the settled part) restores the chart');
    }
    t.one('details[data-sec="monitors"]').open = true;
    try {
      t.change(area(), '0');
      await t.until(() => t.one('#monCoef .chart-empty'), 'the invalid reference explanation');
      t.check(t.one('#monCoef').textContent.includes('positive reference area') && dragChart().hidden,
        'zero area hides coefficient series and identifies the field');
      t.check(!!t.one('#monForce svg'), 'dimensional forces still plot');
    } finally {
      t.change(area(), original);
      await t.until(() => !dragChart().hidden && t.one('#monCoef svg'), 'coefficients restored');
    }
    t.check(!dragChart().hidden && reference().includes('m²'), 'restoring the area restores the coefficients');
  });
}
