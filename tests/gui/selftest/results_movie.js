// SPDX-License-Identifier: GPL-3.0-or-later
// The Results tab: more colour maps, the picture with its colour scale, and stepping through the
// saved times with every frame saved (numbered PNG files in the case folder, and a video).
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    const { S, groups } = ctx;
    await t.until(() => app.MODES.results, 'the results module');
    if (!t.check(!!app.MODES.results, 'results module loaded' + (S.modeError ? ' (' + S.modeError + ')' : ''))) return;
    app.setMode('results');
    await t.until(() => !!t.one('#resTime'), 'the results panel');
    const times = t.all('#resTime option').map((o) => o.value);
    if (!t.check(times.length >= 3, 'several saved times (' + times.join(', ') + ')')) return;
    t.check(!!t.one('#resPlay') && !!t.one('#resRecord'), 'Play and Record are offered when there is more than one time');
    const objects = () => groups.res.children.length;
    t.click('[data-add="slice"]');
    await t.until(() => objects() > 0 && !t.one('#resLayers').textContent.includes('reading…'), 'a plane cut');
    t.check(objects() > 0, 'a plane cut is in the view');

    // colour maps
    t.one('#resScaleGroup').open = true; await t.sleep(200);
    const maps = t.all('#resCmap option').map((o) => o.value);
    t.check(maps.length >= 10 && maps.includes('jet') && maps.includes('plasma') && maps.includes('bwr'), 'colour maps offered: ' + maps.join(', '));
    const bar = () => t.one('#resLegend .bar').style.background;
    const turbo = bar();
    t.change(t.one('#resCmap'), 'jet'); await t.sleep(300);
    const jet = bar();
    t.check(jet !== turbo, 'another colour map redraws the legend');
    t.change(t.one('#resReverse'), true); await t.sleep(300);
    t.check(bar() !== jet, 'reversing the colours redraws the legend');

    // the picture with the scale drawn in
    const c = app.MODES.results.snapshot();
    const g = c.getContext('2d');
    const k = c.width / Math.max(1, ctx.renderer.domElement.clientWidth);
    const px = g.getImageData(Math.round(c.width - 180 * k), Math.round(c.height - 90 * k), 1, 1).data;
    t.check(c.width === ctx.renderer.domElement.width && px[3] === 255, 'the saved picture has the size of the view (' + c.width + ' x ' + c.height + ') and the colour scale drawn in');
    const pixels = g.getImageData(Math.floor(c.width * 0.25), Math.floor(c.height * 0.25), Math.floor(c.width * 0.5), Math.floor(c.height * 0.5)).data;
    let colours = 0;
    for (let i = 0; i < pixels.length; i += 4) {
      if (Math.max(pixels[i], pixels[i+1], pixels[i+2]) - Math.min(pixels[i], pixels[i+1], pixels[i+2]) > 15) colours++;
    }
    t.check(colours > 100, 'the picture carries the plotted field (' + colours + ' coloured central pixels)');

    // record
    t.change(t.one('#resFps'), '10');
    t.click('#resRecord');
    await t.until(() => !!t.one('#resPlayNote'), 'recording to start');
    await t.until(() => !t.one('#resPlayNote') && !!app.MODES.results.lastMovie(), 'recording to finish', 120000);
    const m = app.MODES.results.lastMovie();
    if (t.check(!!m && m.frames === times.length, 'one frame for every saved time (' + (m ? m.frames : 0) + ' of ' + times.length + ')')) {
      t.check(/images[\\/]movie_/.test(m.folder), 'the frames are in the case folder (' + m.folder + ')');
      t.one('#resPicGroup').open = true;
      await t.sleep(100);
      t.click('#resMakeVideo');
      await t.until(() => app.MODES.results.lastMovie()?.stitched, 'the Python stitch');
      t.check(m.stitched?.written.gif?.endsWith('.gif') && m.stitched.frames === times.length,
        'Python stitches the reported frame count into an animated GIF');
    }
    t.check(t.one('#resTime').value === times[times.length - 1], 'the view ends on the last time');
    ctx.fitView();
  });
}
