// SPDX-License-Identifier: GPL-3.0-or-later
// What the page does with a case that lacks something: a form without a standard section, results without a velocity
// (a solid), a flat mesh with front and back, a case without an input surface. The server's answers are changed on
// their way, so any meshed case with a simulation set up will do.
import { harness } from './lib.js';

export async function run(ctx, { openCase }) {
  const t = harness();
  const real = window.fetch, asked = [];
  let change = {};
  window.fetch = async (...a) => {
    const url = String((a[0] && a[0].url) || a[0]);
    asked.push(url);
    const r = await real(...a), key = Object.keys(change).find((k) => url.includes(k));
    if (!key || !r.ok) return r;
    return new Response(JSON.stringify(change[key](await r.json())), { status: 200, headers: { 'Content-Type': 'application/json' } });
  };
  const said = [], warn = console.warn;
  console.warn = (...a) => { said.push(a.join(' ')); warn(...a); };
  try {
    await t.guard(async () => {
      const { S } = ctx, here = S.case;
      const heads = () => t.all('details[data-sec] > summary').map((x) => x.textContent.split(' · ')[0]);
      const other = async (mode) => { ctx.setMode('mesher'); await openCase(here); ctx.setMode(mode); };

      change = { 'solve/state': (d) => ({ ...d, sections: d.sections.filter((s) => s.id !== 'fluid' && s.id !== 'rotation') }) };
      await other('solve');
      await t.until(() => heads().includes('Physics'), 'the simulation page without the section "fluid"');
      t.check(heads().includes('Boundaries') && heads().includes('Run control') && !heads().includes('Fluid'), 'a form without a standard section is drawn: ' + heads().join(', '));
      t.check(said.some((x) => x.includes('"fluid"')), 'the console says which section is missing');

      const field = (id) => ({ id, label: id, unit: '', group: 'solution' });
      const answer = (fields, patches) => (d) => ({ ...d, times: ['1'], time: '1', fields: fields.map(field), patches });
      const buttons = () => t.all('[data-add]').map((b) => b.dataset.add).filter((x) => ['patches', 'slice', 'iso', 'streamlines', 'vectors'].includes(x)).join(',');
      change = { 'results/info': answer(['T'], [{ name: 'a', faces: 1 }]), 'solve/state': (d) => d };
      await other('results');
      await t.until(() => t.one('[data-add="slice"]'), 'the results of a solid');
      t.check(buttons() === 'patches,slice,iso' && !t.one('#resVortexQ') && !t.one('#resAeroGroup'), 'a solid: no streamlines, arrows, vortices, wing or blades (' + buttons() + ')');
      change = { 'results/info': answer(['p', 'U'], [{ name: 'a', faces: 1 }, { name: 'front', faces: 9, flat: true }]) };
      await other('results');
      await t.until(() => t.one('[data-add="streamlines"]'), 'the results of a flow');
      t.check(!!t.one('#resVortexQ') && !!t.one('#resAeroGroup'), 'a flow: they are there');
      change = { 'results/info': answer(['p', 'U.air', 'U.water'], [{ name: 'a', faces: 1 }]) };
      await other('results');
      await t.until(() => t.one('[data-add="slice"]') && !t.one('#resVortexQ'), 'the results of two phases');
      t.check(buttons() === 'patches,slice,iso,streamlines,vectors' && !t.one('#resAeroGroup'), 'phases with a velocity each: streamlines and arrows of a phase, no vortices of the whole (' + buttons() + ')');
      change = { 'results/info': answer(['p', 'U'], [{ name: 'a', faces: 1 }, { name: 'front', faces: 9, flat: true }]) };
      await other('results');
      await t.until(() => t.one('#resVortexQ'), 'the results of a flow');
      const rows = t.all('input[data-rep]').map((x) => x.dataset.rep).join(',');
      t.check(rows === 'a', 'the surface report leaves out the front and back of a flat mesh (' + rows + ')');

      const wall = (pct, got, more) => ({ areaWithLayersPct: pct, layersMedian: got, requested: { nLayers: 3, thicknessRatio: 1.2 }, ...more });
      change = { 'api/case?': (d) => ({ ...d, status: 'PASS cells=1', summary: { passes: [], layerReport: { floor: wall(0, 0, { notMade: 'why not' }), roof: wall(100, 3), side: wall(100, 2), step: wall(40, 3) } } }) };
      await other('mesher');
      t.click(t.all('#tabs button').find((b) => b.dataset.tab === 'quality'));
      const short = t.one('#layersShort') ? t.one('#layersShort').textContent : '';
      t.check(short.includes('floor: none of the 3 layers. why not.') && short.includes('side: 2 of 3') && short.includes('step: layers on 40 %') && !short.includes('roof'),
        'the walls with fewer layers than asked for are named (' + short + ')');
      t.check(t.one('#verdict').className.includes('good') && t.one('#verdict').textContent.includes('40 % or more of each other'), 'the verdict stays, and does not count the wall without layers');

      change = { 'api/case?': (d) => ({ ...d, hasSurface: false }) };
      asked.length = 0;
      ctx.setMode('mesher');
      await openCase(here);
      for (const name of ['geometry', 'settings', 'mesh']) { t.click(t.all('#tabs button').find((b) => b.dataset.tab === name)); await t.sleep(300); if (name === 'geometry') t.click('#loadGeometry'); }
      await t.sleep(700);
      const wrong = asked.filter((u) => /api\/(geometry|patchsizes)/.test(u));
      t.check(!wrong.length, 'a case without an input surface: nothing is asked that needs one' + (wrong.length ? ' (' + wrong[0] + ')' : ''));
      t.check(t.one('#geomFile').textContent.includes('no input surface'), 'the Geometry tab says so');
    });
  } finally { window.fetch = real; console.warn = warn; }
}
