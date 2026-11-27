// SPDX-License-Identifier: GPL-3.0-or-later
// The Results tab with a view recorded during the run (tests/solver/movies/run.py, the dam break: a plane cut of the
// phase fraction and the free surface every 10 steps, 11 recorded times against 3 saved ones): the recorded view as a
// source of its own, its frames read from the small files, the solution time drawn on the picture, a snapshot as
// JPEG, a recording of all its times and the server's video of it; then a view saved for the run and taken out again.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    const { S, groups } = ctx;
    await t.until(() => app.MODES.results, 'the results module');
    if (!t.check(!!app.MODES.results, 'results module loaded' + (S.modeError ? ' (' + S.modeError + ')' : ''))) return;
    const R = app.MODES.results;
    app.setMode('results');
    await t.until(() => !!t.one('#resTime') && !!t.one('#resSource'), 'the results panel with a choice of source');
    const saved = t.all('#resTime option').map((o) => o.value);
    const opts = t.all('#resSource option').map((o) => o.value);
    if (!t.check(opts.includes('saved') && opts.includes('dam'), 'the saved results and the recorded view "dam" are offered (' + opts.join(', ') + ')')) return;

    // the controls of pictures and of recording during the run
    t.one('#resPicGroup').open = true; t.one('#resRecGroup').open = true; await t.sleep(200);
    const pos = t.all('#resLabelPos option').map((o) => o.value);
    t.check(['top-left', 'top-right', 'bottom-left', 'bottom-right', 'none'].every((p) => pos.includes(p)), 'the time label\'s place can be chosen (' + pos.join(', ') + ')');
    t.check(t.all('#resImageFormat option').map((o) => o.value).join(',') === 'png,jpg', 'frames as PNG or JPEG');
    t.check(!!t.one('#resSnapshot') && !!t.one('#resMakeVideo') && t.one('#resMakeVideo').disabled, 'Snapshot, and Make video (waiting for a recording)');
    t.check(!!t.one('#resRecName') && !!t.one('#resRecEvery') && !!t.one('#resRecSave'), 'Record this view during the run: name, interval, save');

    // the recorded view
    t.change(t.one('#resSource'), 'dam');
    await t.until(() => R.source() === 'dam' && groups.res.children.length > 0 && t.one('#busy').hidden, 'the recorded view to show', 30000);
    await t.until(() => t.all('#resTime option').length > saved.length, 'the recorded times in the list');
    const times = t.all('#resTime option').map((o) => o.value);
    const sc = R.scenes().find((x) => x.name === 'dam');
    t.check(sc && times.length === sc.times.length && times.length > saved.length, 'its own list of times: ' + times.length + ' recorded, ' + saved.length + ' saved');
    t.check(groups.res.children.length >= 1 && !t.one('[data-add="slice"]'), 'its layers are shown from the recorded files; nothing can be added to them');
    t.check(R.timeText(times[times.length - 1]) === 't = ' + Number(times[times.length - 1]).toFixed(2) + ' s', 'the time with its unit and a fixed number of decimals (' + R.timeText(times[times.length - 1]) + ')');
    const lab = t.one('#resTimeLabel');
    t.check(lab && !lab.hidden && /Dam break/.test(lab.textContent) && /t = 0\.\d\d s/.test(lab.textContent), 'the title and the time are drawn on the view (' + (lab ? lab.textContent.replace(/\n/g, ' / ') : '') + ')');
    t.check(!t.one('#resLegend').hidden && /Phase fraction|Velocity/.test(t.one('#resLegend .title').textContent), 'the colour scale with its quantity (' + t.one('#resLegend .title').textContent + ')');

    // a snapshot as JPEG
    t.one('#resPicGroup').open = true; await t.sleep(100);
    t.change(t.one('#resImageFormat'), 'jpg'); await t.sleep(100);
    t.click('#resSnapshot');
    await t.until(() => /frame_\d{4}\.jpg/.test(t.one('#toast').textContent), 'the snapshot to be saved');
    t.check(/snapshots/.test(t.one('#toast').textContent) && /\.jpg/.test(t.one('#toast').textContent), 'Snapshot saves the next numbered JPEG in images/snapshots (' + t.one('#toast').textContent + ')');
    const c = R.snapshot();
    t.check(c.width === ctx.renderer.domElement.width, 'the picture has the size of the view');

    // all recorded times as frames, then the server's video
    t.change(t.one('#resFps'), '10');
    t.click('#resRecord');
    await t.until(() => !!t.one('#resPlayNote'), 'recording to start');
    await t.until(() => !t.one('#resPlayNote') && !!R.lastMovie(), 'recording to finish', 120000);
    const m = R.lastMovie();
    if (t.check(!!m && m.frames === times.length, 'one frame for every recorded time (' + (m ? m.frames : 0) + ' of ' + times.length + ')')) {
      t.check(/images[\\/]dam_/.test(m.folder), 'the frames are in the case folder (' + m.folder + ')');
      t.one('#resPicGroup').open = true; await t.sleep(100);
      t.check(!!t.one('#resMakeVideo') && !t.one('#resMakeVideo').disabled, 'Make video is offered after the recording');
      t.click('#resMakeVideo');
      await t.until(() => !!(R.lastMovie() && R.lastMovie().stitched), 'the server to stitch the frames', 60000);
      const st = R.lastMovie().stitched;
      t.check(st && st.written && /\.gif$/.test(st.written.gif || '') && st.frames === times.length, 'an animated GIF of the ' + (st ? st.frames : 0) + ' frames (' + (st ? Object.keys(st.written).join(', ') : '') + ')');
      t.note(st && st.notes ? st.notes.join(' ') : '');
    }

    // back to the saved results; a view saved for the run, then taken out again
    t.change(t.one('#resSource'), 'saved');
    await t.until(() => R.source() === 'saved' && !!t.one('[data-add="slice"]'), 'the saved results');
    t.check(t.all('#resTime option').length === saved.length, 'the saved times again');
    t.click('[data-add="slice"]');
    await t.until(() => groups.res.children.length > 0 && !t.one('#resLayers').textContent.includes('reading…'), 'a plane cut');
    t.one('#resRecGroup').open = true; await t.sleep(100);
    t.change(t.one('#resRecName'), 'gui_selftest');
    t.change(t.one('#resRecEvery'), 'steps'); await t.sleep(100);
    t.change(t.one('#resRecSteps'), '5');
    t.click('#resRecSave');
    await t.until(() => R.scenes().some((x) => x.name === 'gui_selftest'), 'the view to be saved for the run');
    const mine = R.scenes().find((x) => x.name === 'gui_selftest');
    t.check(mine && mine.steps === 5 && mine.layers.length >= 1 && mine.bytesPerFrame > 0, 'saved for the run: every 5 steps, ' + (mine ? mine.layers.length : 0) + ' layer(s), ' + (mine ? mine.bytesPerFrame : 0) + ' bytes per frame');
    t.check(/per frame/.test(t.one('#resRec').textContent), 'the disk it will take is shown (' + ((t.one('#resRec p.small:not(.muted)') || {}).textContent || '') + ')');
    t.click('[data-scene-del="gui_selftest"]');
    await t.until(() => !R.scenes().some((x) => x.name === 'gui_selftest'), 'the view to be taken out');
    t.check(!R.scenes().some((x) => x.name === 'gui_selftest'), 'and taken out of the setup again');
    ctx.fitView();
  });
}
