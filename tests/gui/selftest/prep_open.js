// SPDX-License-Identifier: GPL-3.0-or-later
// Pre-processor, opening a geometry: the path box takes the Windows form of a path, the folder browser
// lists folders and geometry files, a STEP file opens with a patch per CAD face (or, without the optional
// CAD import, with the note that says how to install it), and "Add a part" shows once a geometry is open.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    const { S } = ctx;
    await t.until(() => S.caseInfo, 'the case');
    app.setMode('prep');
    await t.sleep(200);
    const info = await (await fetch('/api/info')).json();
    const repo = info.build.replace(/\/[^/]+\/?$/, '');
    const data = repo + '/tests/preprocess/data';
    const names = () => t.all('#prepPatches .item .name').map((n) => n.textContent);
    const history = () => t.all('#prepHistory li').map((li) => li.textContent);
    t.check(!!t.one('#prepBrowse') && !!t.one('#prepOpenPath') && !t.one('#prepAddPath'), 'one path box with Browse and Open');

    // the folder browser
    t.change(t.one('#prepPath'), data + '/cylinder.step');
    t.click('#prepBrowse');
    await t.until(() => t.one('#browseDir') && t.one('#browseDir').value === data, 'the browser opens at the folder of the path');
    const files = t.all('#modalBody [data-file]').map((e) => e.dataset.file.split('/').pop());
    t.check(files.includes('cylinder.step'), 'it lists the STEP file (' + files.join(', ') + ')');
    t.click(t.all('#modalBody [data-dir]')[0]);
    await t.until(() => t.one('#browseDir') && t.one('#browseDir').value === repo + '/tests/preprocess', 'up goes to the parent folder');
    t.check(t.all('#modalBody [data-dir]').some((e) => e.dataset.dir === data), 'which lists the folder again');
    t.modalButton('Cancel');

    // a CAD file
    t.check(!t.one('#prepCadRow').hidden, 'the CAD settings show for a STEP path');
    const cad = (await (await fetch('/api/prep/browse?dir=' + encodeURIComponent(data))).json()).cadImport;
    t.note('CAD import available: ' + cad);
    t.change(t.one('#prepCadCircle'), '24');
    t.click('#prepOpenPath');
    if (cad) {
      await t.until(() => history().length === 1 && /cylinder\.step/.test(history()[0]) && names().length === 3, 'the STEP cylinder opens with three patches', 60000);
      t.note('patches: ' + names().join(', ') + '; ' + t.one('#prepInfo').textContent);
      t.check(!t.one('#prepAddRow').hidden, '"Add a part" shows');
    } else {
      await t.until(() => !t.one('#prepCadNote').hidden, 'the note about the CAD import shows');
      t.check(/pip install gmsh/.test(t.one('#prepCadNote').textContent), 'it gives the command');
    }

    // the Windows form of a path on this machine
    const stl = (await (await fetch('/api/prep/browse?dir=' + encodeURIComponent(String(S.case).startsWith('/') ? S.case : info.workRoot + '/' + S.case))).json());
    if (!stl.files) t.note('case folder: ' + JSON.stringify(stl) + ' for ' + S.case);
    const surface = (stl.files || []).find((f) => !f.cad);
    if (t.check(!!surface, 'a surface file in the case folder')) {
      const win = '\\\\' + 'wsl.localhost\\AnyName' + (stl.dir + '/' + surface.name).replace(/\//g, '\\');
      t.change(t.one('#prepPath'), win);
      t.check(t.one('#prepCadRow').hidden, 'no CAD settings for ' + surface.name);
      t.click('#prepOpenPath');
      await t.until(() => history().length === 1 && history()[0].includes(surface.name), 'a WSL share path opens ' + surface.name, 60000);
      t.check(!t.one('#prepAddRow').hidden, '"Add a part" shows');
      if (cad) {
        t.click('#prepAddPart');
        await t.until(() => t.one('#prepAddPrefix'), 'the Add a part dialog');
        t.change(t.one('#prepAddPrefix'), 'pin');
        t.modalButton('Choose a file…');
        await t.until(() => t.one('#browseDir'), 'its folder browser');
        t.change(t.one('#browseDir'), data); t.click('#browseGo');
        await t.until(() => t.all('#modalBody [data-file]').some((e) => e.dataset.file.endsWith('cylinder.step')), 'the data folder');
        t.click(t.all('#modalBody [data-file]').find((e) => e.dataset.file.endsWith('cylinder.step')));
        await t.until(() => history().length === 2 && names().filter((n) => n.startsWith('pin_')).length === 3, 'the STEP cylinder is added as pin_...', 60000);
        t.check(names().includes('pin_face_0001'), 'the added part: ' + names().filter((n) => n.startsWith('pin_')).join(', '));
        t.one('#prepPath').scrollIntoView();
      }
    }
  });
}
