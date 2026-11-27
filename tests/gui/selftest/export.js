// SPDX-License-Identifier: GPL-3.0-or-later
// Mesh export: the button is live on a meshed case, the dialog lists the formats with what reads them,
// and an export writes files into the case (VTK here: quick and needs no other program).
import { harness } from './lib.js';

export async function run(ctx) {
  const t = harness();
  await t.guard(async () => {
    const { S } = ctx;
    await t.until(() => S.caseInfo, 'the case');
    const b = t.one('#exportMesh');
    if (!t.check(!!b, 'there is an Export mesh button')) return;
    if (!S.caseInfo.hasMesh) { t.check(b.disabled, 'without a mesh the button is off'); return; }
    t.check(!b.disabled, 'with a mesh the button is on');
    t.click('#exportMesh');
    await t.until(() => t.all('#exportFormats input').length > 0, 'the formats');
    const names = t.all('#exportFormats input').map((x) => x.value);
    t.check(['fluent', 'star', 'su2', 'vtk', 'ensight'].every((n) => names.includes(n)), 'the five formats are offered (' + names.join(', ') + ')');
    t.check(/SU2 has no polyhedral cells/.test(t.one('#exportFormats').textContent), 'the SU2 entry says cells are split');
    t.check(/STAR-CCM\+/.test(t.one('#exportFormats').textContent), 'STAR-CCM+ is named');
    t.all('#exportFormats input').find((x) => x.value === 'vtk').checked = true;
    t.modalButton('Export');
    await t.until(() => S.lastExport, 'the export', 60000);
    t.check(S.lastExport.format === 'vtk' && S.lastExport.nFiles >= 1, 'the VTK export wrote ' + S.lastExport.nFiles + ' file(s) into ' + S.lastExport.directory);
    t.check(/export[\\/]vtk$/.test(S.lastExport.directory), 'the files are under export/vtk of the case');
  });
}
