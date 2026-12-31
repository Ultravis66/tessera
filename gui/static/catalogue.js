// SPDX-License-Identifier: GPL-3.0-or-later
// "More models and settings" of the Simulation tab: anything OpenFOAM has beyond the form, found in the catalogue
// (tools/solver/catalogue), filled in as a form and kept with the setup (tools/solver/extras.py). Also the direct choices
// of schemes, solvers and output, and the button beside a value that varies in time or space.
import { lineChart } from './chart.js';

export function init(ctx, { send, isOpen }) {
  const { $, $$, esc, api, modal, toast, S } = ctx;
  let X = { items: [] };                              // st.extras of the last drawing

  const row = (label, inner, help, unit) => '<div class="row sfield xrow"><label' + (help ? ' class="hashelp" title="' + esc(help) + '"' : '') + '>' + esc(label) + '</label>' + inner
    + (unit ? '<span class="unit muted small">' + esc(unit) + '</span>' : '') + '</div>';
  const input = (attrs, value, ph) => '<input class="grow" type="text" spellcheck="false" ' + attrs + ' value="' + esc(value ?? '') + '"' + (ph ? ' placeholder="' + esc(ph) + '"' : '') + '>';
  const select = (attrs, options, value) => '<select class="grow" ' + attrs + '>' + options.map((o) => { const [v, l] = Array.isArray(o) ? o : [o, o]; return '<option value="' + esc(v) + '"' + (String(v) === String(value ?? '') ? ' selected' : '') + '>' + esc(l) + '</option>'; }).join('') + '</select>';
  const say = (action, body, done) => send('solve/extra', Object.assign({ action }, body), done);

  // ------------------------------------------------------------- the section --
  function section(st) {
    X = st.extras || { items: [] };
    let h = '<p class="small muted">OpenFOAM models and settings that are not part of this form: models, sources, limiters, boundary conditions, function objects, schemes and individual entries. They are written to the case files and override the corresponding input of the form.</p>';
    if (X.error) h += '<p class="small warnc">' + esc(X.error) + '</p>';
    h += '<div class="row buttons"><button class="btn" id="xAdd" title="Search the catalogue of OpenFOAM models">Add&hellip;</button>'
      + '<button class="btn ghost" id="xSetting" title="A single entry of any case file, or a block of dictionary text">Dictionary entry&hellip;</button>'
      + '<button class="btn ghost" id="xStart" title="Initial values inside a shape or zone, or from an expression">Initial values&hellip;</button></div>';
    for (const x of X.items) {
      h += '<div class="xitem' + (x.on === false ? ' xoff' : '') + '"><div class="row"><label class="check" title="Disabled: kept here but not written"><input type="checkbox" data-xon="' + esc(x.id) + '"' + (x.on === false ? '' : ' checked') + '></label>'
        + '<span class="grow"><b>' + esc(x.label) + '</b><br><span class="small muted">' + esc(x.what || '') + '</span></span>'
        + '<button class="btn ghost" data-action="xedit:' + esc(x.id) + '">Edit</button><button class="btn ghost" data-action="xremove:' + esc(x.id) + '" title="Remove it" aria-label="Remove ' + esc(x.label) + '">&times;</button></div>'
        + (x.on === false ? '' : (x.faults || []).map((f) => '<div class="small warnc">&#9650; ' + esc(f) + '</div>').join(''))
        + (x.shown ? '<details><summary class="small muted" title="Preview of the written entry and its file">' + esc(x.place || 'Text') + '</summary><pre class="small">' + esc(x.shown) + '</pre></details>' : '') + '</div>';
    }
    if (!X.items.length) h += '<p class="small muted">Nothing added yet.</p>';
    return h;
  }

  // the direct choices: a fold per group below the inputs of Numerics and Run control
  function direct(st, groups) {
    X = st.extras || { items: [] };
    if (!(X.direct || []).length) return groups.length > 1 && !X.error ? '<p class="small muted">Schemes, linear solvers and relaxation factors of each equation appear here once every boundary has a condition.</p>' : '';
    return groups.map((g) => {
      const rows = X.direct.filter((d) => d.group === g);
      const own = rows.filter((d) => d.own).length;
      return !rows.length ? '' : '<details class="group xsub" data-sec="x' + g.replace(/\W/g, '') + '"' + (isOpen('x' + g.replace(/\W/g, '')) ? ' open' : '') + '><summary>' + esc(g) + (own ? ' <span class="muted small">· ' + own + ' changed</span>' : '') + '</summary><div class="body">'
        + rows.map((d) => {
          const key = 'data-direct="' + X.direct.indexOf(d) + '" id="xd' + X.direct.indexOf(d) + '" title="' + esc(d.help + '\n(' + d.file + ': ' + d.path.join(' > ') + ')') + '"';
          const opts = d.options.length ? [...new Set([d.value, ...d.options].filter((o) => o !== ''))] : [];
          const field = opts.length ? select(key, [...(d.value === '' ? [['', 'not set']] : []), ...opts.map((o) => (o[0] === '{' ? [o, (o.match(/\b(?:preconditioner|solver|smoother|method|type)\s+([\w<>:]+)/) || [0, 'a dictionary'])[1] + ' with settings'] : o)), ['__other', 'Other…']], d.value) : input(key, d.value, 'not set');
          return '<div class="row sfield' + (d.own ? ' xown' : '') + (g === 'Schemes' ? ' xstack' : '') + '"><label class="hashelp" title="' + esc(d.help) + '">' + esc(d.label) + '</label>' + field
            + (d.own ? '<button class="btn ghost" data-action="xremove:' + esc(d.own) + '" title="Back to what the form chooses">&#8634;</button>' : '') + '</div>';
        }).join('') + '</div></details>';
    }).join('');
  }

  // after a drawing of the panel: notes at replaced inputs, the button at values that can vary, the handlers
  function wire(panel, st) {
    X = st.extras || { items: [] };
    const at = (path) => { const el = panel.querySelector('[data-path="' + CSS.escape(path) + '"]'); return el && el.closest('.sfield'); };
    for (const [path, v] of Object.entries(X.varying || {})) {
      const r = at(path);
      if (!r) continue;
      const on = X.items.some((x) => x.vary === path && x.on !== false);
      const b = document.createElement('button');
      b.className = 'btn ghost xvary' + (on ? ' on' : ''); b.dataset.action = 'xvary:' + path; b.textContent = '∿'; b.title = 'Variable in time or space…';
      b.setAttribute('aria-label', 'Variable: ' + v.label);
      b.onclick = () => varyDialog(path, v);
      r.appendChild(b);
    }
    for (const [path, what] of Object.entries(X.touches || {})) {
      const r = at(path);
      if (!r) continue;
      const d = document.createElement('div');
      d.className = 'small xnote'; d.textContent = 'Replaced: ' + what; d.title = 'Set under "Additional models and settings", which overrides this input';
      r.after(d);
    }
    $$('select[data-path$=".role"]', panel).forEach((sel) => {
      const patch = sel.dataset.path.slice('boundaries.'.length, -'.role'.length);
      if (!sel.dataset.path.startsWith('boundaries.')) return;
      const o = document.createElement('option'); o.value = '__any'; o.textContent = 'Any OpenFOAM condition…'; sel.appendChild(o);
      const was = sel.value;
      sel.addEventListener('change', (ev) => { if (sel.value !== '__any') return; ev.stopPropagation(); sel.value = was; searchDialog({ table: 'fvPatchField', patch }); });
    });
    const on = (id, f) => { const el = $(id, panel); if (el) el.onclick = f; };
    on('#xAdd', () => searchDialog({}));
    on('#xSetting', () => settingDialog());
    on('#xStart', () => startDialog());
    $$('button[data-action^="xedit:"]', panel).forEach((b) => { b.onclick = () => editItem(b.dataset.action.slice(6)); });
    $$('button[data-action^="xremove:"]', panel).forEach((b) => { b.onclick = async () => {
      const x = X.items.find((q) => q.id === b.dataset.action.slice(8));
      // (the arrow of a direct choice goes back at once; a thing with settings of its own is asked about)
      if (b.closest('.xitem') && x && !(await ctx.ask('Remove ' + x.label + ' with its settings? The tick box disables it and keeps them.', 'Remove'))) return;
      say('remove', { id: b.dataset.action.slice(8) });
    }; });
    $$('input[data-xon]', panel).forEach((c) => { c.onchange = (ev) => { ev.stopPropagation(); say(c.checked ? 'on' : 'off', { id: c.dataset.xon }); }; });
    $$('[data-direct]', panel).forEach((el) => {
      const d = X.direct[Number(el.dataset.direct)];
      const set = (value) => say('add', { item: { file: d.file, path: d.path, value } });
      el.addEventListener('change', (ev) => {
        ev.stopPropagation();
        if (el.value === '__other') { el.value = d.value; otherDialog(d, set); return; }
        if (el.value !== d.value) set(el.value);
      });
    });
  }

  function otherDialog(d, set) {
    modal('<h3>' + esc(d.label) + '</h3><p class="small muted">' + esc(d.help) + ' Written into ' + esc(d.file) + ', ' + esc(d.path.join(' > ')) + '.</p>' + row('Text', input('id="xOther"', d.value)), [['Set', async () => {
      const v = $('#xOther').value.trim(); if (!v) throw new Error('type a value'); await set(v); }], ['Cancel']]);
    $('#xOther').focus();
  }

  function editItem(id) {
    const x = X.items.find((q) => q.id === id);
    if (!x) return;
    if (x.vary) varyDialog(x.vary, (X.varying || {})[x.vary] || { label: x.vary, space: true, value: '' });
    else if (x.start) startDialog(x);
    else if (x.table) entryDialog(x.table, x.name, x);
    else settingDialog(x);
  }

  // ------------------------------------------------------------------ search --
  let asked = 0;
  function searchDialog(where, q = '') {
    modal('<h3>' + (where.patch ? 'A condition of OpenFOAM for ' + esc(where.patch) : 'Add an OpenFOAM model or setting') + '</h3>'
      + '<div class="row"><input id="xq" class="grow" type="search" placeholder="Search by name, description or keyword" value="' + esc(q) + '" spellcheck="false">'
      + '<select id="xt" aria-label="Kind"></select></div><div class="row"><label class="check small" title="Hide entries for other solvers"><input type="checkbox" id="xf" checked> compatible with this setup</label><span class="grow"></span><span id="xn" class="small muted"></span></div>'
      + '<div id="xquick"></div><div id="xhits" class="list xhits"></div>', [['Close']]);
    const look = async () => {
      const mine = ++asked;
      let r;
      try { r = await api('solve/catalogue', { case: S.case, q: $('#xq').value, table: $('#xt').value || where.table || '', fits: $('#xf').checked ? '1' : '0' }); } catch (e) { toast('Error: ' + e.message, 6000); return; }
      if (mine !== asked || !$('#xhits')) return;
      if (!$('#xt').options.length) $('#xt').innerHTML = '<option value="">every kind</option>' + r.tables.map((t) => '<option value="' + esc(t.table) + '"' + (t.table === where.table ? ' selected' : '') + '>' + esc(t.label) + ' (' + t.count + ')</option>').join('');
      $('#xn').textContent = r.count + ' found' + (r.count > r.hits.length ? ', the first ' + r.hits.length + ' shown' : '') + ' · OpenFOAM ' + r.version;
      const plain = !$('#xq').value.trim() && !$('#xt').value && !where.table;
      $('#xquick').innerHTML = plain ? '<div class="subhead">Common</div><div class="xchips">' + r.quick.map((k, i) => '<button class="btn" data-quick="' + i + '">' + esc(k.label) + '</button>').join('') + '</div>' : '';
      $$('#xquick button').forEach((b) => { b.onclick = () => { const k = r.quick[Number(b.dataset.quick)]; entryDialog(k.table, k.name, null, { entry: k.entry, values: k.values }, () => searchDialog(where, '')); }; });
      $('#xhits').innerHTML = r.hits.map((x, i) => '<button class="item xhit' + (x.fits ? '' : ' xoff') + '" data-hit="' + i + '"><b>' + esc(x.name) + '</b> <span class="small muted">' + esc(x.place) + (x.tutorials ? ' · in ' + x.tutorials + ' tutorial' + (x.tutorials > 1 ? 's' : '') : '')
        + (x.fits ? '' : ' · for other solvers') + (x.sure || !x.direct ? '' : ' · settings not tested') + '</span><br><span class="small">' + esc(x.description) + '</span></button>').join('') || '<p class="small muted">No match. Try another term, or clear "compatible with this setup".</p>';
      $$('#xhits button').forEach((b) => { b.onclick = () => { const x = r.hits[Number(b.dataset.hit)]; const words = $('#xq').value; entryDialog(x.table, x.name, null, { patch: where.patch }, () => searchDialog(where, words)); }; });
    };
    let wait = null;
    $('#xq').oninput = () => { clearTimeout(wait); wait = setTimeout(look, 180); };
    $('#xt').onchange = () => { if (!$('#xt').value) where = Object.assign({}, where, { table: '' }); look(); };
    $('#xf').onchange = look;
    look();
    setTimeout(() => { const el = $('#xq'); if (el) el.focus(); }, 0);
  }

  // ------------------------------------------------------------- one model --
  function keywordRow(k, value, e) {
    const v = value ?? '';
    const key = 'data-kw="' + esc(k.key) + '"';
    const word = k.key + (k.required === 'yes' ? ' *' : k.required === 'one of' ? ' (one of)' : k.required === 'sometimes' && !k.when ? ' (sometimes needed)' : '');
    const help = [k.help, k.type ? 'Type: ' + k.type : '', k.usual ? 'Typical: ' + k.usual : '', k.note ? 'If omitted: ' + k.note : ''].filter(Boolean).join('\n');
    let field;
    if (/\n|^\s*\{/.test(v) || k.kind === 'block') field = '<textarea class="grow xtext" rows="' + Math.min(10, Math.max(3, v.split('\n').length)) + '" spellcheck="false" ' + key + '>' + esc(v || (k.kind === 'block' && k.required === 'yes' ? '{\n}' : v)) + '</textarea>';
    else if (k.kind === 'bool') field = select(key, [['', k.usual ? 'default (' + k.usual + ')' : 'not set'], 'yes', 'no'], v);
    else if (k.kind === 'choice' || (k.kind === 'model' && k.options.length)) field = select(key, [['', k.usual ? 'default (' + k.usual + ')' : 'choose…'], ...new Set([...(v ? [v] : []), ...k.options])], v);
    else if (k.kind === 'zone') field = select(key, [['', 'choose…'], ...new Set([...(v ? [v] : []), ...(e.zones || [])]), ['__zone', 'by a shape…']], v);
    else if (k.kind === 'patch') field = select(key, [['', 'choose…'], ...new Set([...(v ? [v] : []), ...(e.patches || [])])], v);
    else if (k.kind === 'patches') field = '<span class="checks grow" ' + key + ' data-list="1">' + (e.patches || []).map((p) => '<label class="check"><input type="checkbox" value="' + esc(p) + '"' + (v.replace(/[()]/g, ' ').split(/\s+/).includes(p) ? ' checked' : '') + '> ' + esc(p) + '</label>').join('') + '</span>';
    else field = input(key, v, k.usual || (k.kind === 'vector' ? '(0 0 0)' : k.kind === 'number' ? 'a number' : ''));
    const more = k.varies ? '<button class="btn ghost xvary" data-varies="' + esc(k.key) + '" title="Give it as a table over time">∿</button>' : (k.kind === 'model' && k.options.length ? '<button class="btn ghost" data-sub="' + esc(k.key) + '" title="Its own settings, as text">&hellip;</button>' : '');
    return row(word, field + more, help, k.unit);
  }

  function valuesOf(box, before) {
    const out = Object.assign({}, before);
    $$('[data-kw]', box).forEach((el) => {
      let v;
      if (el.dataset.list) { const on = $$('input:checked', el).map((c) => c.value); v = on.length ? '(' + on.join(' ') + ')' : ''; } else v = el.value.trim();
      if (v === '') delete out[el.dataset.kw]; else out[el.dataset.kw] = v;
    });
    return out;
  }

  function dictText(values) {
    const tree = {};
    for (const [k, v] of Object.entries(values)) { let d = tree; const p = k.split('/'); for (const q of p.slice(0, -1)) d = (typeof d[q] === 'object' && d[q]) || (d[q] = {}); d[p[p.length - 1]] = v; }
    const show = (d, pad) => Object.entries(d).map(([k, v]) => (typeof v === 'object' ? pad + k + '\n' + pad + '{\n' + show(v, pad + '    ') + '\n' + pad + '}'
      : /^\s*\{[^]*\}\s*$/.test(v) ? pad + k + '\n' + v.replace(/^\n+/, '').split('\n').map((l) => pad + l).join('\n') : pad + k.padEnd(15) + ' ' + v + ';')).join('\n');
    return show(tree, '');
  }

  async function entryDialog(table, name, item, start = {}, back = null) {
    let e;
    try { e = await api('solve/catalogue_entry', { case: S.case, table, name }); } catch (err) { toast('Error: ' + err.message, 7000); return; }
    const place = e.place || {};
    const scheme = !!place.scheme;
    let values = Object.assign({}, item ? item.values : start.values || e.start);
    for (const k of Object.keys(values)) if (!e.keywords.some((q) => q.key === k)) e.keywords.push({ key: k, kind: /\n|^\s*\{/.test(values[k]) ? 'block' : 'text', required: 'no', type: '', help: '', unit: '', usual: '', note: '' });
    const inside = (e.example.match(/\{([^]*)\}/) || [0, e.example])[1].replace(/^\n+|\s+$/g, '').replace(/^ {4}/gm, '');
    let text = item && item.text != null ? item.text : null;
    if (!item && !scheme && !start.values) { if (e.textOnly) text = e.startText; else if (place.direct && (e.unknownSettings || (e.asText || []).length)) text = inside; }
    const needed = e.keywords.filter((k) => k.required === 'yes' || k.required === 'one of' || values[k.key] !== undefined);
    const byCase = {};
    e.keywords.filter((k) => k.when && k.required === 'sometimes' && !needed.includes(k)).forEach((k) => { (byCase[k.when] = byCase[k.when] || []).push(k); });
    const rest = e.keywords.filter((k) => !needed.includes(k) && !(k.when && k.required === 'sometimes'));
    const patch = item ? item.patch : start.patch, field = item ? item.field : '';
    const scalar = (f) => !['U', 'R', 'sigma', 'B', 'A'].includes(f);
    const fits = (f) => !(e.forFields || []).length || e.forFields.includes(scalar(f) ? 'scalar' : f === 'U' ? 'vector' : 'tensor');
    let h = '<h3><b class="xname">' + esc(name) + '</b> &middot; ' + esc(place.label || '') + '</h3><p class="small">' + esc(e.description) + '</p>';
    if (e.fits === false) h += '<p class="small warnc">Made for other solvers, not for ' + esc(e.solver) + '. OpenFOAM will most likely refuse it here.</p>';
    if (e.hint) h += '<p class="small">' + esc(e.hint) + '</p>';
    if (place.named || scheme) h += row(scheme ? 'For the term' : table === 'linearSolver' ? 'For the field' : place.nameLabel || 'Name', input('id="xEntry"', item ? item.entry : start.entry || place.entry || (place.nameLabel ? '' : name.replace(/\W/g, '_'))), scheme ? 'For example div(phi,U), grad(U) or default' : place.nameHelp || 'User-defined name: letters, digits and _');
    if (table === 'fvPatchField') h += row('Patch', select('id="xPatch"', e.patches, patch)) + row('Field', select('id="xField"', e.caseFields.filter((f) => fits(f) || f === field), field || (e.caseFields.find(fits) || '')), 'The condition holds for this field; the others keep what the form gives');
    if (table === 'fvFieldSource') h += row('Field', select('id="xField"', e.caseFields, field || 'U'));
    if (!place.direct) h += '<p class="small muted">This is ' + esc(place.label) + ': add it as text where it belongs.</p>' + row('File', input('id="xFile"', item ? item.file : 'constant/')) + row('Dictionary', input('id="xPath"', item ? (item.path || []).join(' > ') : '', 'names with > between them; empty: the file itself'));
    if (scheme) {
      h += row('Its arguments', input('id="xArgs"', values.arguments ?? (e.arguments || '')), e.argumentsHelp || 'Arguments after the name, for example 1 for limitedLinear or grad(U) for linearUpwind') + (e.argumentsHelp ? '<p class="small muted">' + esc(e.argumentsHelp) + '.</p>' : '') + '<p class="small muted">' + esc(e.proof) + ' Written as <code id="xSchemeText"></code></p>';
    } else {
      h += '<div id="xForm"></div><textarea id="xText" class="sfile" spellcheck="false" hidden></textarea>';
    }
    if (e.fields.length) h += '<p class="small muted">Uses the fields ' + esc(e.fields.join(', ')) + '; those the case does not have are made.</p>';
    if (e.details || e.example) h += '<details><summary class="small">OpenFOAM documentation and example' + (e.exampleFrom ? ' (' + esc(e.exampleFrom) + ')' : '') + '</summary>' + (e.details ? '<pre class="small">' + esc(e.details) + '</pre>' : '') + (e.example ? '<pre class="small">' + esc(e.example) + '</pre>' : '')
      + (e.tutorialCases.length ? '<p class="small muted">In the tutorials ' + esc(e.tutorialCases.join(', ')) + '</p>' : '') + '</details>';
    const form = () => {
      const f = $('#xForm');
      if (!f) return;
      const asText = text !== null;
      f.hidden = false; $('#xText').hidden = !asText;
      const note = e.textOnly ? '<p class="small ' + (e.sure ? 'muted">' : 'warnc">' + esc(e.proof) + ' ') + (/^\s*\/\/ settings read/m.test(e.startText) ? 'OpenFOAM has no example of it.' : 'Below is an example of OpenFOAM' + (e.exampleFrom ? ' (' + esc(e.exampleFrom) + ')' : '') + ': change it to fit this case.') + '</p>' : e.nothing ? '<p class="small muted">It takes no settings.</p>' : e.unknownSettings ? '<p class="small warnc">The catalogue does not know the settings of this one: the text of an example is the start. What is written is not checked by keyword.</p>' : '';
      f.innerHTML = note + (e.asText || []).map((h) => '<p class="small muted">Needed, as text: ' + esc(h) + '</p>').join('') + (asText ? '' : (needed.length ? needed.map((k) => keywordRow(k, values[k.key], e)).join('') : (e.nothing || e.unknownSettings || Object.keys(byCase).length ? '' : '<p class="small muted">No required settings; everything below has a default value.</p>'))
        + Object.entries(byCase).map(([when, ks]) => '<p class="small muted">Needed when ' + esc(when) + ':</p>' + ks.map((k) => keywordRow(k, values[k.key], e)).join('')).join('')
        + (rest.length ? '<details' + (needed.length ? '' : ' open') + '><summary class="small">More settings (' + rest.length + ')</summary>' + rest.map((k) => keywordRow(k, values[k.key], e)).join('') + '</details>' : ''))
        + '<div class="row"><span class="small muted grow">' + (asText ? '' : '* required. Hover over a name for its description. ') + (e.textOnly ? '' : esc(e.proof)) + '</span>' + (e.textOnly && asText ? '' : '<button class="btn ghost" id="xSwap">' + (asText ? 'Back to the form' : 'Show text') + '</button>') + '</div>';
      if (asText) $('#xText').value = text;
      if ($('#xSwap')) $('#xSwap').onclick = () => {
        if (asText) { if (item && item.text != null || $('#xText').value !== text) { if (!confirmed) { confirmed = true; toast('The form does not read the text back: press again to go to the form without the changes', 7000); return; } } text = null; confirmed = false; }
        else { values = valuesOf(f, values); text = (e.head || []).concat(dictText(values) || []).filter(Boolean).join('\n'); }
        form();
      };
      $$('[data-varies]', f).forEach((b) => { b.onclick = () => { values = valuesOf(f, values); const old = values[b.dataset.varies] || '0'; values[b.dataset.varies] = '{\n    type            table;\n    values          ((0 ' + old + ') (1 ' + old + '));\n}'; form(); }; });
      $$('[data-sub]', f).forEach((b) => { b.onclick = async () => {
        values = valuesOf(f, values);
        const k = e.keywords.find((q) => q.key === b.dataset.sub), chosen = (values[k.key] || '').trim();
        if (!chosen || chosen.startsWith('{')) { toast('Choose one first'); return; }
        try {
          const s = await api('solve/catalogue_entry', { case: S.case, table: k.table, name: chosen });
          const own = {}; for (const q of s.keywords) if (q.required === 'yes' || q.required === 'one of') own[q.key] = q.usual || (q.kind === 'number' ? '0' : q.kind === 'vector' ? '(0 0 0)' : '…');
          if (!s.keywords.length) { toast(chosen + ' takes no settings'); return; }
          if (/\/type$/.test(k.key)) { const pre = k.key.slice(0, -4); for (const [n, v] of Object.entries(own)) values[pre + n] = values[pre + n] || v; e.keywords.push(...s.keywords.filter((q) => own[q.key] && !e.keywords.some((x) => x.key === pre + q.key)).map((q) => ({ ...q, key: pre + q.key }))); needed.push(...e.keywords.filter((q) => q.key.startsWith(pre) && own[q.key.slice(pre.length)] && !needed.includes(q))); } else if (k.style === 'word') { for (const [n, v] of Object.entries(own)) values[chosen + 'Coeffs/' + n] = v; if (!Object.keys(own).length) { toast(chosen + ' needs no settings'); return; } e.keywords.push(...Object.keys(own).map((n) => ({ key: chosen + 'Coeffs/' + n, kind: 'text', required: 'yes', help: '', usual: '', unit: '' }))); needed.push(...e.keywords.slice(-Object.keys(own).length)); }
          else values[k.key] = '{\n    type            ' + chosen + ';\n' + Object.entries(own).map(([n, v]) => '    ' + n.padEnd(15) + ' ' + v + ';').join('\n') + '\n}';
          form();
        } catch (err) { toast('Error: ' + err.message, 6000); }
      }; });
      $$('select[data-kw]', f).forEach((s) => { s.onchange = () => { if (s.value === '__zone') { values = valuesOf(f, values); values[s.dataset.kw] = '{\n    type            box;\n    box             (0 0 0) (1 1 1);\n}'; form(); } }; });
    };
    let confirmed = false;
    const save = async () => {
      const it = { table, name };
      if ($('#xEntry')) it.entry = $('#xEntry').value.trim();
      if ($('#xPatch')) it.patch = $('#xPatch').value;
      if ($('#xField')) it.field = $('#xField').value;
      if ($('#xFile')) { it.file = $('#xFile').value.trim(); it.path = $('#xPath').value.split('>').map((q) => q.trim()).filter(Boolean); }
      if (scheme) it.values = { arguments: $('#xArgs').value.trim() };
      else if (text !== null) it.text = $('#xText').value;
      else it.values = valuesOf($('#xForm'), values);
      if (!place.direct && it.text == null) { it.text = (e.head || []).concat(dictText(it.values)).filter(Boolean).join('\n'); delete it.values; }
      await (item ? say('set', { id: item.id, item: it }) : say('add', { item: it }, name + ' added'));
    };
    modal(h, [[item ? 'Save' : 'Add', save], ...(back ? [['Back', async () => { setTimeout(back, 0); }]] : []), ['Cancel']]);
    form();
    if (scheme) {
      const show = () => { $('#xSchemeText').textContent = ($('#xEntry').value + ' ' + (place.before || '') + name + ' ' + $('#xArgs').value).trim() + ';'; };
      $('#xEntry').oninput = show; $('#xArgs').oninput = show; show();
    }
  }

  // --------------------------------------------------- one setting, or text --
  function settingDialog(item) {
    const asText = item && item.text != null;
    modal('<h3>Dictionary entry</h3><p class="small muted">For settings that are not available on this page. The entry is written to the file in OpenFOAM syntax; the rest of the file is generated by the form.</p>'
      + row('File', input('id="xFile" list="xFiles"', item ? item.file : 'system/fvSolution')) + '<datalist id="xFiles">' + (X.files || []).map((f) => '<option value="' + esc(f) + '">').join('') + '</datalist>'
      + row('Entry', input('id="xPath"', item ? (Array.isArray(item.path) ? item.path : [item.path]).filter(Boolean).join(' > ') : '', 'solvers > p > relTol'), 'The names from the outside in, with > between them. For text: the dictionary it goes into, empty for the file itself.')
      + row('Give', select('id="xKind"', [['value', 'one value'], ['text', 'several entries as text']], asText ? 'text' : 'value'))
      + '<div id="xOne">' + row('Value', input('id="xValue"', item && !asText ? item.value : '')) + '</div>'
      + '<textarea id="xText" class="sfile" spellcheck="false" placeholder="name  value;&#10;other&#10;{&#10;    ...&#10;}">' + esc(asText ? item.text : '') + '</textarea>', [[item ? 'Save' : 'Add', async () => {
      const text = $('#xKind').value === 'text';
      const it = { file: $('#xFile').value.trim(), path: $('#xPath').value.split('>').map((q) => q.trim()).filter(Boolean) };
      if (text) { it.text = $('#xText').value; if (!it.text.trim()) throw new Error('write the entries'); } else {
        it.value = $('#xValue').value.trim().replace(/;$/, ''); if (!it.path.length || !it.value) throw new Error('give the entry and its value');
      }
      if (item) { it[text ? 'value' : 'text'] = null; await say('set', { id: item.id, item: it }); } else await say('add', { item: it }, 'Added');
    }], ['Cancel']]);
    const show = () => { const t = $('#xKind').value === 'text'; $('#xOne').hidden = t; $('#xText').hidden = !t; };
    $('#xKind').onchange = show; show();
  }

  // ----------------------------------------------- values that vary --
  const TIME = [['', 'constant in time'], ['table', 'a table'], ['sine', 'a sine'], ['ramp', 'a ramp'], ['square', 'a square wave'], ['file', 'a file with two columns'], ['text', 'any OpenFOAM function (text)']];
  const SPACE = [['', 'uniform'], ['parabolic', 'a parabolic profile (laminar)'], ['power', 'a power-law profile (turbulent)'], ['line', 'a table along a line'], ['formula', 'a formula']];
  const T_FIELDS = { sine: [['mean', 'Mean'], ['amplitude', 'Amplitude'], ['frequency', 'Frequency', 'Hz'], ['start', 'Start time', 's']], ramp: [['from', 'From'], ['to', 'To'], ['start', 'Start time', 's'], ['duration', 'Takes', 's']],
    square: [['mean', 'Mean'], ['amplitude', 'Amplitude'], ['frequency', 'Frequency', 'Hz'], ['start', 'Start time', 's'], ['markSpace', 'Mark-to-space ratio']] };
  function course(t, x) {
    const n = (k, d) => (t[k] === '' || t[k] === undefined ? d : Number(t[k]));
    if (t.kind === 'sine') return n('mean', 0) + n('amplitude', 1) * Math.sin(2 * Math.PI * n('frequency', 1) * (x - n('start', 0)));
    if (t.kind === 'square') { const u = (((n('frequency', 1) * (x - n('start', 0))) % 1) + 1) % 1, m = n('markSpace', 1); return n('mean', 0) + n('amplitude', 1) * (u < m / (1 + m) ? 1 : -1); }
    if (t.kind === 'ramp') return n('from', 0) + Math.min(1, Math.max(0, (x - n('start', 0)) / Math.max(n('duration', 1), 1e-12))) * (n('to', 1) - n('from', 0));
    return NaN;
  }
  const tableOf = (s) => String(s || '').split('\n').map((l) => (l.match(/[-+]?(\d+\.?\d*|\.\d+)(e[-+]?\d+)?/gi) || []).map(Number)).filter((r) => r.length >= 2);

  function varyDialog(path, v) {
    const old = X.items.find((x) => x.vary === path) || {};
    const base = Array.isArray(v.value) ? 1 : Number(v.value) || 0;
    const t = Object.assign({ mean: base, amplitude: +(base * 0.1).toPrecision(3), frequency: 1, start: 0, from: 0, to: base, duration: 1, markSpace: 1, rows: '0 0\n1 ' + base, text: '{\n    type            table;\n    values          ((0 0) (1 1));\n}' }, old.time);
    const s = Object.assign({ shape: 'round', given: 'mean', n: 7, across: [0, 1, 0], rows: '0 0\n1 1', text: v.vector ? 'y, 0, 0' : 'v*(1 - (r/R)^2)' }, old.space);
    if (Array.isArray(t.rows)) t.rows = t.rows.map((r) => r.join(' ')).join('\n');
    if (Array.isArray(s.rows)) s.rows = s.rows.map((r) => r.join(' ')).join('\n');
    const vecNote = v.vector ? '<p class="small muted">In time, and for a profile, the numbers are a factor on the vector of the form.</p>' : '';
    modal('<h3>' + esc(v.label) + ': the value varies</h3>' + '<p class="small warnc" id="vSteady" hidden>This run is steady: a time-dependent value applies only to transient runs.</p>' + vecNote
      + row('In time', select('id="vT"', TIME, (old.time || {}).kind)) + '<div id="vTb"></div><div id="vPlot"></div>'
      + (v.space ? row('In space', select('id="vS"', SPACE, (old.space || {}).kind)) + '<div id="vSb"></div>' : ''), [[old.id ? 'Save' : 'Set', async () => {
      read();
      const item = { vary: path };
      if ($('#vT').value) { item.time = Object.assign({ kind: $('#vT').value }, pickOf(t, $('#vT').value === 'table' ? ['rows', 'repeat'] : $('#vT').value === 'file' ? ['file', 'repeat'] : $('#vT').value === 'text' ? ['text'] : T_FIELDS[$('#vT').value].map((q) => q[0]))); }
      const k = v.space ? $('#vS').value : '';
      if (k) item.space = Object.assign({ kind: k }, pickOf(s, { parabolic: ['shape', 'given', 'across', 'radius'], power: ['shape', 'given', 'across', 'radius', 'n'], line: ['across', 'origin', 'rows'], formula: ['text'] }[k]));
      if (!item.time && !item.space) { if (old.id) await say('remove', { id: old.id }); return; }
      await say('add', { item });
    }], ...(old.id ? [['Does not vary', async () => { await say('remove', { id: old.id }); }]] : []), ['Cancel']]);
    const pickOf = (o, keys) => Object.fromEntries(keys.filter((q) => o[q] !== undefined && o[q] !== '').map((q) => [q, o[q]]));
    const read = () => { $$('#vTb [data-v]').forEach((el) => { t[el.dataset.v] = el.type === 'checkbox' ? el.checked : el.value; }); $$('#vSb [data-v]').forEach((el) => { s[el.dataset.v] = el.dataset.v === 'across' ? el.value.replace(/[(),]/g, ' ').trim().split(/\s+/).map(Number) : el.value; }); };
    const inp = (o, k, label, unit, help) => row(label, input('data-v="' + k + '"', o[k]), help, unit);
    const plot = () => {
      read();
      const k = $('#vT').value, host = $('#vPlot');
      let x = [], y = [];
      if (k === 'table') { const r = tableOf(t.rows); x = r.map((q) => q[0]); y = r.map((q) => q[1]); } else if (T_FIELDS[k]) {
        const end = k === 'ramp' ? Number(t.start || 0) + 1.5 * Number(t.duration || 1) : Number(t.start || 0) + 3 / Math.max(Number(t.frequency) || 1, 1e-9);
        for (let i = 0; i <= 240; i++) { x.push(end * i / 240); y.push(course(Object.assign({}, t, { kind: k }), end * i / 240)); }
      }
      if (x.length > 1 && y.every(Number.isFinite)) lineChart(host, { title: v.label, note: 'over time', xLabel: 'time, s', series: [{ name: 'value', slot: 0, x, y }] }); else host.innerHTML = '';
    };
    const showT = () => {
      const k = $('#vT').value;
      $('#vSteady').hidden = !(X.steady && k);
      $('#vTb').innerHTML = k === 'table' ? '<p class="small muted">A line for each point: time in s, value. Values are interpolated linearly.</p><textarea class="xtext xwide" rows="6" data-v="rows" spellcheck="false">' + esc(t.rows) + '</textarea><label class="check small"><input type="checkbox" data-v="repeat"' + (t.repeat ? ' checked' : '') + '> repeat after the last time</label>'
        : k === 'file' ? inp(t, 'file', 'File', '', 'In the case folder or with its full path; two columns: time in s, value') + '<label class="check small"><input type="checkbox" data-v="repeat"' + (t.repeat ? ' checked' : '') + '> repeat after the last time</label>'
          : k === 'text' ? '<p class="small muted">A Function1 of OpenFOAM, in the units of the form.</p><textarea class="xtext xwide" rows="6" data-v="text" spellcheck="false">' + esc(t.text) + '</textarea>'
            : (T_FIELDS[k] || []).map((q) => inp(t, q[0], q[1], q[2] || (['mean', 'amplitude', 'from', 'to'].includes(q[0]) && !v.vector ? v.unit : ''))).join('');
      $$('#vTb [data-v]').forEach((el) => { el.oninput = plot; }); plot();
    };
    const showS = () => {
      if (!v.space) return;
      const k = $('#vS').value;
      const prof = row('Cross-section', select('data-v="shape"', [['round', 'circular: from the centre to the edge'], ['flat', 'planar: between two walls']], s.shape)) + (s.shape === 'flat' ? inp(s, 'across', 'Direction from wall to wall', '', 'Three numbers, such as 0 1 0') : row('Radius', input('data-v="radius"', s.radius, 'measured on the patch'), 'Empty: measured on the patch', 'm'))
        + row('The value of the form is', select('data-v="given"', [['mean', 'the mean over the patch'], ['peak', 'the maximum, on the centreline']], s.given));
      $('#vSb').innerHTML = k === 'parabolic' ? prof : k === 'power' ? prof + inp(s, 'n', '1/n power, n', '', 'About 7 at a Reynolds number of 1e5; 6 at 4e3, 10 at 3e6')
        : k === 'line' ? inp(s, 'across', 'Direction of the line', '', 'Three numbers') + inp(s, 'origin', 'Zero of the distance', 'm', 'The coordinate along the line where the distance is 0; empty: 0') + '<p class="small muted">A line for each point: distance in m, value.</p><textarea class="xtext xwide" rows="6" data-v="rows" spellcheck="false">' + esc(s.rows) + '</textarea>'
          : k === 'formula' ? '<textarea class="xtext xwide" rows="3" data-v="text" spellcheck="false">' + esc(s.text) + '</textarea><p class="small muted">x, y, z in m; r: distance from the centre of the patch, R: the largest one; t: time in s' + (v.vector ? '' : '; v: the value of the form') + '. + - * / ^, sin, cos, exp, sqrt, tanh, max, min, where(y &gt; 0, 1, 2) and the like.' + (v.vector ? ' Three expressions separated by commas, for x, y and z.' : '') + '</p>' : '';
      $$('#vSb select[data-v="shape"]').forEach((el) => { el.onchange = () => { read(); showS(); }; });
    };
    $('#vT').onchange = () => { read(); showT(); };
    if (v.space) $('#vS').onchange = () => { read(); showS(); };
    showT(); showS();
  }

  // -------------------------------------------------------- start values --
  function startDialog(item) {
    const s = Object.assign({ type: 'box', min: [0, 0, 0], max: [1, 1, 1], centre: [0, 0, 0], radius: 0.1, point1: [0, 0, 0], point2: [1, 0, 0], zone: 'all' }, item && item.shape);
    const set = Object.assign({}, item && item.set);
    const fields = X.fields || [];
    modal('<h3>Initial values</h3><p class="small muted">Applied after the "Initial conditions" at the start of a new run.</p>'
      + row('Defined', select('id="sK"', [['shape', 'inside a shape or zone'], ['formula', 'by an expression, everywhere']], item ? item.start : 'shape')) + '<div id="sB"></div>', [[item ? 'Save' : 'Add', async () => {
      read();
      const it = $('#sK').value === 'formula' ? { start: 'formula', field: $('#sF').value, text: $('#sText').value.trim() } : { start: 'shape', shape: Object.assign({ type: s.type }, Object.fromEntries({ box: ['min', 'max'], sphere: ['centre', 'radius'], cylinder: ['point1', 'point2', 'radius'], zone: ['zone'] }[s.type].map((k) => [k, s[k]]))), set };
      if (it.start === 'formula' && !it.text) throw new Error('enter the expression');
      if (it.start === 'shape' && !Object.keys(set).length) throw new Error('give at least one value');
      if (item) { for (const k of ['shape', 'set', 'field', 'text']) if (!(k in it)) it[k] = null; await say('set', { id: item.id, item: it }); } else await say('add', { item: it }, 'Initial values added');
    }], ['Cancel']]);
    const vec = (k, label) => row(label, input('data-s="' + k + '"', (s[k] || []).join(' ')), 'x y z', 'm');
    const read = () => { $$('#sB [data-s]').forEach((el) => { const k = el.dataset.s; s[k] = ['type', 'zone', 'radius'].includes(k) ? el.value : el.value.replace(/[(),]/g, ' ').trim().split(/\s+/).map(Number); }); $$('#sB [data-f]').forEach((el) => { if (el.value.trim()) set[el.dataset.f] = el.value.trim(); else delete set[el.dataset.f]; }); };
    const show = () => {
      if ($('#sK').value === 'formula') {
        $('#sB').innerHTML = row('Field', select('id="sF"', fields, item && item.field)) + '<textarea id="sText" class="xtext xwide" rows="4" spellcheck="false" placeholder="300 + 10*x">' + esc(item && item.start === 'formula' ? item.text : '') + '</textarea>'
          + '<p class="small muted">x, y, z in m, at the centre of each cell; pressure in Pa. For a velocity, three expressions separated by commas: sin(x)*cos(y), -cos(x)*sin(y), 0</p>';
        return;
      }
      $('#sB').innerHTML = row('Shape', select('data-s="type"', [['box', 'box'], ['sphere', 'sphere'], ['cylinder', 'cylinder'], ['zone', 'cell zone']], s.type))
        + (s.type === 'box' ? vec('min', 'Corner') + vec('max', 'Opposite corner') : s.type === 'sphere' ? vec('centre', 'Centre') : s.type === 'cylinder' ? vec('point1', 'Axis from') + vec('point2', 'Axis to') : row('Zone', select('data-s="zone"', X.zones || ['all'], s.zone)))
        + (s.type === 'sphere' || s.type === 'cylinder' ? row('Radius', input('data-s="radius"', s.radius), '', 'm') : '')
        + '<div class="subhead">Values inside</div>' + fields.map((f) => row(f, input('data-f="' + esc(f) + '"', set[f], f === 'U' ? 'unchanged (x y z)' : 'unchanged'), '', { U: 'm/s', p: 'Pa', T: 'K' }[f])).join('');
      $('#sB [data-s="type"]').onchange = () => { read(); show(); };
    };
    $('#sK').onchange = () => { read(); show(); };
    show();
  }

  return { section, direct, wire };
}
