// SPDX-License-Identifier: GPL-3.0-or-later
// Meshing part by part: the Parts dialog on a project whose three parts are meshed (parts_project).
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    await t.until(() => !!ctx.S.case, 'the case');
    t.check(!!t.one('#partsBtn'), 'the top bar has a Parts button');
    await app.openParts(false);
    await t.until(() => !!t.one('#partsTable'), 'the list of parts');
    const rows = t.all('#partsTable tr').slice(1);
    t.check(rows.length === 3, 'the dialog lists the three parts (' + rows.length + ')');
    const text = rows.map((r) => r.textContent).join(' | ');
    t.check(/outer/.test(text) && /rotor/.test(text) && /block/.test(text) && /solid/.test(text), 'with their kind and patches');
    t.check(rows.every((r) => /meshed/.test(r.textContent) && !!r.querySelector('button[data-part]')), 'each meshed, each with Open');
    t.check(/ring \(outer \/ rotor: couple between fluid parts\)/.test(t.one('#partsInterfaces').textContent)
      && /blockWall \(outer \/ block: wall that conducts heat\)/.test(t.one('#partsInterfaces').textContent), 'and the two interfaces it found');
    t.check(t.all('#modalButtons button').map((b) => b.textContent).join(',') === 'Join the parts,Change the parts,Close', 'Join, Change, Close');
    t.modalButton('Change the parts');
    await t.until(() => !!t.one('#partsText'), 'the parts as text');
    const lines = t.one('#partsText').value.split('\n');
    t.check(lines.length === 3 && /^outer fluid /.test(lines[0]) && /^block solid blockWall$/.test(lines[2]), 'Change shows one line per part to edit');
    t.check(/inlet/.test(t.one('#partsPatches').textContent) && /paddle/.test(t.one('#partsPatches').textContent), 'beside the patches of the surface');
    // the tick boxes: patches against parts, a view of the text
    const grid = () => t.all('#partsGrid tr');
    const row = (name) => grid().find((r) => r.cells[0].textContent === name);
    const ticks = (name) => [...row(name).querySelectorAll('input[type=checkbox]')].map((c) => (c.checked ? 1 : 0)).join('');
    const nPatches = t.one('#partsPatches').textContent.split(',').length;
    t.check(grid().length === nPatches + 1 && grid()[0].cells.length === 5, 'a grid of tick boxes: a row per patch of the surface, a column per part (' + (grid().length - 1) + ' x 3)');
    t.check(ticks('ring') === '110' && /interface/.test(row('ring').textContent) && ticks('paddle') === '010' && ticks('blockWall') === '101',
      'ticked as the lines say; a patch in two parts is marked as an interface (ring ' + ticks('ring') + ', paddle ' + ticks('paddle') + ', blockWall ' + ticks('blockWall') + ')');
    t.click(row('paddle').querySelectorAll('input[type=checkbox]')[1]);
    await t.until(() => ticks('paddle') === '000', 'the tick taken away');
    t.check(/in no part/.test(row('paddle').textContent) && !/paddle/.test(t.one('#partsText').value), 'unticking takes the patch out of the part\'s line and marks it as in no part');
    t.click(row('paddle').querySelectorAll('input[type=checkbox]')[1]);
    await t.until(() => ticks('paddle') === '010', 'the tick back');
    t.check(t.one('#partsText').value.split('\n').join('|') === lines.join('|'), 'ticking it again gives the lines as they were');
    t.one('#partsNewName').value = 'extra';
    t.one('#partsNewKind').value = 'solid';
    t.click(t.one('#partsAdd'));
    await t.until(() => grid()[0].cells.length === 6, 'a fourth column');
    t.check(/^extra solid$/.test(t.one('#partsText').value.split('\n')[3]) && ticks('ring') === '1100', 'Add a part gives a new line and a new column, nothing ticked');
    // the parts found from the closed volumes of the surface
    t.check(!!t.one('#partsFind'), 'a button that finds the parts');
    t.click(t.one('#partsFind'));
    await t.until(() => !/^extra /m.test(t.one('#partsText').value), 'the parts found', 20000);
    const found = t.one('#partsText').value.trim().split('\n').map((l) => l.trim().split(/[\s,]+/));
    const has = (...names) => found.find((l) => names.every((n) => l.slice(2).includes(n)));
    t.check(!!has('inlet', 'outlet', 'ring') && has('inlet', 'outlet', 'ring')[1] === 'fluid', 'Find the parts: the volume with the inlet and the outlet is a fluid (' + found.map((l) => l.join(' ')).join(' | ') + ')');
    t.check(!!has('ring', 'paddle') && !has('ring', 'paddle').includes('inlet'), 'the cylinder round the paddle is a part of its own');
    t.check(found.some((l) => l.length === 3 && l[2] === 'blockWall' && l[1] === 'solid'), 'and the block a solid');
    t.modalButton('Cancel');
    // the button that meshes them all (nothing is meshed here)
    await app.openParts(false);
    await t.until(() => !!t.one('#partsMeshAll'), 'the button that meshes all parts');
    t.check(/^Mesh all parts again$/.test(t.one('#partsMeshAll').textContent.trim()), 'all parts have a mesh: the button says it would mesh them again');
    t.modalButton('Close');
    // open one part: it is a case of its own in the mesher
    await app.openParts(false);
    await t.until(() => !!t.one('#partsTable button[data-part="rotor"]'), 'the list again');
    t.click(t.one('#partsTable button[data-part="rotor"]'));
    await t.until(() => /parts\/rotor$/.test(ctx.S.case || ''), 'the rotor part as the open case');
    t.check(/parts\/rotor$/.test(ctx.S.case) && ctx.S.mode === 'mesher', 'Open shows the part as a case of its own in the mesher (' + ctx.S.case.split('/').slice(-3).join('/') + ')');
    await t.until(() => ctx.S.patches.size > 0, 'its mesh');
    t.check([...ctx.S.patches.keys()].sort().join(',') === 'paddle,ring', 'with only its own patches (' + [...ctx.S.patches.keys()].join(', ') + ')');
    await app.openParts(false);
    await t.until(() => !!t.one('#partsTable'), 'the list from the part');
    t.check(t.all('#partsTable tr').length === 4, 'from the part, Parts shows the project\'s list again');
    t.modalButton('Close');
  });
}
