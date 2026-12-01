// SPDX-License-Identifier: GPL-3.0-or-later
import { harness } from './lib.js';

export async function run({ S }, { onRunStatus }) {
  const t = harness();
  await t.guard(async () => {
    await t.until(() => S.caseInfo && t.one('#wallPreview'), 'input geometry with layer controls');
    const tab = name => t.click('#tabs button[data-tab="' + name + '"]');
    tab('settings'); t.click('#wallPreview');
    const shown = () => !t.one('#wallLegend').hidden;
    await t.until(() => shown() && t.one('#wallLegendTitle').textContent.includes('request'), 'input-surface request preview');
    t.check(t.one('#wallLegendText').textContent.includes(' m'), 'request preview has a physical scale');
    if (!S.caseInfo.hasMesh) {
      const target = t.one('.setup input[data-layer=targetLayerThickness]');
      if (target) {
        t.change(target, '0.004321');
        await t.until(() => t.one('#wallLegendText').textContent.includes('0.004321'), 'unsaved height on the input surface');
        t.check(shown(), 'the edited request is visible before any mesh exists');
      }
      tab('quality'); t.check(t.one('#wallShow').disabled, 'measured maps require a written mesh');
      return;
    }
    const after = t.one('#wallAfter'), old = after.checked;
    t.change(after, !old); t.check(t.one('#wallAfter').checked !== old, 'automatic inspection can be selected before meshing');
    t.change(after, old);
    tab('quality'); t.check(!shown(), 'switching to Quality releases the setup overlay');
    const selection = S.caseInfo.summary?.boundaryLayerRefinement?.localRepair;
    const notice = t.one('#localLayerRecovery');
    if (selection) {
      t.check(notice && [selection.selectedWallFaces, selection.requestedWallFaces].every(
        n => notice.textContent.includes(n.toLocaleString())), 'Quality identifies the recovered selection on the written mesh');
    } else {
      t.check(!notice, 'a mesh without retained local recovery has no recovery notice');
    }
    t.click('#wallShow');
    await t.until(() => shown() && t.one('#wallSummary').textContent.includes('sampled distance'), 'measured CAD comparison');
    t.check(t.one('#wallLegendTitle').textContent.includes(t.one('#wallPatch').value), 'legend names the measured patch');
    t.click('#wallWorst'); t.check(t.one('#wallPicked').textContent.includes('Maximum'), 'the worst measured location is identified');
    t.change(t.one('#wallWire'), false); t.change(t.one('#wallWire'), true);
    t.change(t.one('#wallMetric'), 'fromInput');
    await t.until(() => t.one('#wallLegendTitle').textContent.includes('Input surface to mesh'), 'the reverse comparison on the input triangulation');
    t.check(!t.one('#wallWorst').hidden, 'the reverse comparison exposes a maximum on the reference surface');
    t.change(t.one('#wallMetric'), 'stackNormalHeight');
    await t.until(() => shown() && t.one('#wallLegendTitle').textContent.includes('Measured stack height'), 'normal-height map');
    t.check(t.one('#wallSummary').textContent.includes('patch area'), 'measured coverage is identified by area');
    t.change(t.one('#wallMetric'), 'stackErrorPct');
    await t.until(() => t.one('#wallLegendTitle').textContent.includes('vs target'), 'signed target error or its unavailable state');
    t.change(t.one('#wallMetric'), 'layerStatus');
    await t.until(() => t.one('.wallStatus'), 'categorical layer status');
    t.check(t.all('.wallStatus').every(e => e.textContent.trim()), 'every status swatch has a label');
    t.click('#wallClose'); t.check(!shown(), 'closing the map restores the mesher');
    tab('settings'); t.change(t.one('#wallAfter'), true);
    await onRunStatus({ running: false, status: 'PASS' });
    await t.until(() => shown() && t.one('#wallLegendTitle').textContent.match(/stack|target/i), 'automatic layer inspection when a watched run finishes');
    t.check(t.one('#tab-quality').classList.contains('active'), 'automatic inspection opens Quality');
    t.change(t.one('#wallAfter'), old);
    t.change(t.one('#wallMetric'), 'cadDistance');
    await t.until(() => shown() && t.one('#wallSummary').textContent.includes('sampled distance'), 'reopened wall fidelity view');
  });
}
