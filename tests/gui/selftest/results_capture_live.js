// SPDX-License-Identifier: GPL-3.0-or-later
// Use an actual CHT scene. Expose its saved samples in three batches to test how the browser
// follows a running solver, including the last frame which becomes available as it finishes.
import { harness } from './lib.js';

export async function run(ctx, app) {
  const t = harness();
  await t.guard(async () => {
    if (!await t.until(() => ctx.S.caseInfo && app.MODES.results, 'case and Results')) return;
    const realFetch = window.fetch;
    const uploads = [];
    let allTimes, following = false, polls = 0;
    window.fetch = async (url, options) => {
      const path = new URL(url, window.location.href).pathname;
      const response = await realFetch(url, options);
      if (path === '/api/results/frame' && response.ok) {
        const body = JSON.parse(options.body);
        uploads.push({index: body.index, jpeg: body.image.startsWith('data:image/jpeg;base64,')});
      }
      if (path !== '/api/results/scenes' || !response.ok) return response;
      const result = await response.json();
      const view = result.scenes.find((x) => x.name === 'temperature');
      if (!view) return new Response(JSON.stringify(result), { headers: { 'Content-Type': 'application/json' } });
      allTimes = view.times;
      const batch = following ? ++polls : 0;
      result.running = batch < 2;
      if (batch < 2) view.times = allTimes.slice(0, batch === 0 ? 1 : 3);
      return new Response(JSON.stringify(result), { headers: { 'Content-Type': 'application/json' } });
    };
    try {
      app.setMode('results');
      if (!await t.until(() => t.one('#resSource option[value="temperature"]'), 'the actual temperature recording')) return;
      t.change(t.one('#resSource'), 'temperature');
      if (!await t.until(() => t.one('#resRecord') && ctx.groups.res.children.length > 0, 'one completed frame and the Record control')) return;
      t.check(t.all('#resTime option').length === 1 && t.one('#resPlay').disabled, 'Record is ready with one sample while normal Play needs more');
      t.one('#resPicGroup').open = true;
      await t.sleep(100);
      t.change(t.one('#resImageFormat'), 'jpg');
      following = true;
      t.click('#resRecord');
      const results = app.MODES.results;
      if (!await t.until(() => polls >= 2 && !!results.lastMovie() && !t.one('#resPlayNote'), 'capture reaches the last published time', 90000)) return;
      const movie = results.lastMovie();
      t.check(movie.frames === allTimes.length && movie.frames === uploads.length, 'one saved image for every completed time, including the final sample');
      t.check(uploads.every((u, i) => u.index === i + 1 && u.jpeg), 'the capture uses consecutive numbered JPEG frames');
      t.check(t.one('#resTime').value === allTimes.at(-1), 'the view ends at the last sampled time');
    } finally {
      window.fetch = realFetch;
    }
  });
}
