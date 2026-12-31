// SPDX-License-Identifier: GPL-3.0-or-later
// Small line chart (SVG) for run monitors: thin lines on one axis, a legend, names at the
// line ends, a hover line with the values, and a table of the latest values.
// Series colours are fixed per slot (the same quantity keeps its colour in every chart).

const PALETTE = {
  dark: ['#3987e5', '#d95926', '#199e70', '#c98500', '#d55181', '#0ca30c', '#9085e9', '#e66767'],
  light: ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#008300', '#6250d6', '#e34948'],
};
const esc = (s) => String(s === null || s === undefined ? '' : s).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));

export function seriesColour(slot) {
  const light = document.documentElement.dataset.theme === 'light';
  const p = light ? PALETTE.light : PALETTE.dark;
  return p[((slot % p.length) + p.length) % p.length];
}

export function formatNumber(v) {
  if (v === null || v === undefined || !isFinite(v)) return '–';
  const a = Math.abs(v);
  if (a === 0) return '0';
  if (a >= 1e5 || a < 1e-3) return v.toExponential(2);
  return String(+v.toPrecision(4));
}

// "nice" linear ticks
function linearTicks(lo, hi, want) {
  if (!(hi > lo)) { const d = Math.abs(lo) > 0 ? Math.abs(lo) * 0.1 : 1; lo -= d; hi += d; }
  const raw = (hi - lo) / Math.max(1, want);
  const mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const norm = raw / mag;
  const step = (norm < 1.5 ? 1 : norm < 3 ? 2 : norm < 7 ? 5 : 10) * mag;
  const first = Math.ceil(lo / step) * step;
  const ticks = [];
  for (let t = first; t <= hi + step * 1e-9; t += step) ticks.push(Math.abs(t) < step * 1e-9 ? 0 : t);
  return { ticks, lo, hi };
}

/**
 * host: element to draw into (its content is replaced).
 * opts: { title, note, series: [{ name, slot, x: [], y: [] }], log, xLabel, height, focus }
 * focus (0 to 1, linear charts): the y axis is scaled to the last share `focus` of the x range, so the settled
 * values are readable when a start-up transient is many times larger; what lies outside is cut off at the frame.
 * Returns nothing; call again with new data to redraw. Open/closed state of the table is kept on host.
 */
export function lineChart(host, opts) {
  const series = (opts.series || []).filter((s) => s.x && s.x.length && s.y.some((v) => v !== null && v !== undefined && isFinite(v) && (!opts.log || v > 0)));
  const height = opts.height || 190;
  const width = Math.max(260, host.clientWidth || 320);
  const title = '<div class="chart-title">' + esc(opts.title || '') + (opts.note ? ' <span class="muted small">' + esc(opts.note) + '</span>' : '') + '</div>';
  if (!series.length) {
    host.innerHTML = title + '<div class="chart-empty muted small">' + esc(opts.emptyText || 'No data yet.') + '</div>';
    return;
  }
  const m = { left: 50, right: series.length <= 4 ? 70 : 12, top: 6, bottom: 22 };
  const pw = width - m.left - m.right, ph = height - m.top - m.bottom;

  // domains
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (const s of series) {
    for (let i = 0; i < s.x.length; i++) {
      const v = s.y[i];
      if (v === null || v === undefined || !isFinite(v) || (opts.log && !(v > 0))) continue;
      const yy = opts.log ? Math.log10(v) : v;
      if (s.x[i] < x0) x0 = s.x[i];
      if (s.x[i] > x1) x1 = s.x[i];
      if (yy < y0) y0 = yy;
      if (yy > y1) y1 = yy;
    }
  }
  if (!(x1 > x0)) x1 = x0 + 1;
  let clipped = false;
  if (!opts.log && opts.focus > 0 && opts.focus < 1) {
    const from = x1 - opts.focus * (x1 - x0);
    let f0 = Infinity, f1 = -Infinity;
    for (const s of series) {
      for (let i = 0; i < s.x.length; i++) {
        const v = s.y[i];
        if (s.x[i] < from || v === null || v === undefined || !isFinite(v)) continue;
        if (v < f0) f0 = v;
        if (v > f1) f1 = v;
      }
    }
    if (f1 >= f0 && (f0 > y0 || f1 < y1)) {
      const room = (f1 - f0) * 0.25 || Math.abs(f1) * 0.05 || 1;
      y0 = Math.max(y0, f0 - room); y1 = Math.min(y1, f1 + room); clipped = true;
    }
  }
  // a value that only differs in its seventh digit (the solids in a closed vessel) is a level line, not a hill
  if (!opts.log && y1 - y0 < 2e-6 * Math.max(Math.abs(y0), Math.abs(y1))) {
    const middle = (y0 + y1) / 2, half = 0.01 * Math.abs(middle);
    y0 = middle - half; y1 = middle + half;
  }
  let yTicks;
  if (opts.log) {
    y0 = Math.floor(y0); y1 = Math.ceil(y1);
    if (y1 === y0) y1 = y0 + 1;
    const stepDec = Math.max(1, Math.ceil((y1 - y0) / Math.max(6, ph / 36)));
    yTicks = [];
    for (let t = y0; t <= y1; t += stepDec) yTicks.push(t);
  } else {
    const pad = (y1 - y0) * 0.06;
    const lt = linearTicks(y0 - pad, y1 + pad, Math.max(4, Math.min(12, ph / 60)));
    y0 = lt.lo; y1 = lt.hi; yTicks = lt.ticks;
  }
  const sx = (x) => m.left + (x - x0) / (x1 - x0) * pw;
  const sy = (v) => m.top + ph - ((opts.log ? Math.log10(v) : v) - y0) / (y1 - y0) * ph;
  const syRaw = (yy) => m.top + ph - (yy - y0) / (y1 - y0) * ph;

  const clipId = 'clip' + Math.random().toString(36).slice(2, 9);
  let svg = '<svg class="chart-svg" width="' + width + '" height="' + height + '" viewBox="0 0 ' + width + ' ' + height + '">';
  if (clipped) svg += '<defs><clipPath id="' + clipId + '"><rect x="' + m.left + '" y="' + m.top + '" width="' + pw + '" height="' + ph + '"/></clipPath></defs>';
  // grid and y labels
  for (const t of yTicks) {
    const y = syRaw(t);
    svg += '<line x1="' + m.left + '" x2="' + (m.left + pw) + '" y1="' + y.toFixed(1) + '" y2="' + y.toFixed(1) + '" class="chart-grid"/>';
    const label = opts.log ? '1e' + t : formatNumber(t);
    svg += '<text x="' + (m.left - 6) + '" y="' + (y + 3).toFixed(1) + '" text-anchor="end" class="chart-tick">' + esc(label) + '</text>';
  }
  // x labels
  const xt = linearTicks(x0, x1, Math.max(4, Math.min(12, pw / 130))).ticks;
  for (const t of xt) {
    if (t < x0 || t > x1) continue;
    svg += '<text x="' + sx(t).toFixed(1) + '" y="' + (m.top + ph + 14) + '" text-anchor="middle" class="chart-tick">' + esc(formatNumber(t)) + '</text>';
  }
  if (opts.xLabel) svg += '<text x="' + (m.left + pw) + '" y="' + (height - 1) + '" text-anchor="end" class="chart-tick">' + esc(opts.xLabel) + '</text>';
  svg += '<line x1="' + m.left + '" x2="' + (m.left + pw) + '" y1="' + (m.top + ph) + '" y2="' + (m.top + ph) + '" class="chart-axis"/>';

  // lines
  const ends = [];
  for (const s of series) {
    const colour = seriesColour(s.slot);
    let d = '', pen = false, lastX = null, lastY = null, lastV = null;
    for (let i = 0; i < s.x.length; i++) {
      const v = s.y[i];
      if (v === null || v === undefined || !isFinite(v) || (opts.log && !(v > 0))) { pen = false; continue; }
      const px = sx(s.x[i]), py = Math.max(-1e5, Math.min(1e5, sy(v)));
      d += (pen ? 'L' : 'M') + px.toFixed(1) + ' ' + py.toFixed(1);
      pen = true; lastX = px; lastY = py; lastV = v;
    }
    svg += '<path d="' + d + '" fill="none" stroke="' + colour + '" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"' + (clipped ? ' clip-path="url(#' + clipId + ')"' : '') + '/>';
    if (lastX !== null) ends.push({ name: s.name, colour, x: lastX, y: lastY, v: lastV });
  }
  // names at the line ends (four series or fewer), kept apart
  if (series.length <= 4) {
    ends.sort((a, b) => a.y - b.y);
    let prev = -Infinity;
    for (const e of ends) {
      let ly = Math.max(e.y + 3, prev + 12);
      ly = Math.min(ly, m.top + ph);
      prev = ly;
      svg += '<circle cx="' + e.x.toFixed(1) + '" cy="' + e.y.toFixed(1) + '" r="3" fill="' + e.colour + '"/>';
      svg += '<text x="' + (m.left + pw + 8) + '" y="' + ly.toFixed(1) + '" class="chart-label">' + esc(e.name) + '</text>';
    }
  }
  // hover layer
  svg += '<line class="chart-cross" x1="0" x2="0" y1="' + m.top + '" y2="' + (m.top + ph) + '" visibility="hidden"/>';
  svg += '<g class="chart-dots"></g>';
  svg += '<rect class="chart-hit" x="' + m.left + '" y="' + m.top + '" width="' + pw + '" height="' + ph + '" fill="transparent"/>';
  svg += '</svg>';

  let legend = '';
  if (series.length >= 2) {
    legend = '<div class="chart-legend">' + series.map((s) => '<span><i style="background:' + seriesColour(s.slot) + '"></i>' + esc(s.name) + '</span>').join('') + '</div>';
  }
  const open = host.dataset.tableOpen === '1';
  const rows = ends.slice().sort((a, b) => a.name.localeCompare(b.name)).map((e) => '<tr><td><i style="background:' + e.colour + '"></i>' + esc(e.name) + '</td><td>' + esc(formatNumber(e.v)) + '</td></tr>').join('');
  const table = '<details class="chart-table small"' + (open ? ' open' : '') + '><summary>Latest values</summary><table>' + rows + '</table></details>';
  host.innerHTML = title + legend + '<div class="chart-plot">' + svg + '<div class="chart-tip" hidden></div></div>' + table;

  host.querySelector('details').ontoggle = (ev) => { host.dataset.tableOpen = ev.target.open ? '1' : '0'; };
  const hit = host.querySelector('.chart-hit'), cross = host.querySelector('.chart-cross');
  const dots = host.querySelector('.chart-dots'), tip = host.querySelector('.chart-tip'), svgEl = host.querySelector('svg');
  const nearest = (xs, x) => {
    let lo = 0, hi = xs.length - 1;
    while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (xs[mid] < x) lo = mid; else hi = mid; }
    return Math.abs(xs[lo] - x) <= Math.abs(xs[hi] - x) ? lo : hi;
  };
  hit.onpointermove = (ev) => {
    const r = svgEl.getBoundingClientRect();
    const px = (ev.clientX - r.left) * (width / Math.max(1, r.width));
    const xv = x0 + (px - m.left) / pw * (x1 - x0);
    let html = '', dotSvg = '', xShown = null;
    const items = [];
    for (const s of series) {
      let i = nearest(s.x, xv);
      const v = s.y[i];
      if (v === null || v === undefined || !isFinite(v) || (opts.log && !(v > 0))) continue;
      if (xShown === null) xShown = s.x[i];
      items.push({ name: s.name, colour: seriesColour(s.slot), v, x: sx(s.x[i]), y: sy(v) });
    }
    if (!items.length) return;
    items.sort((a, b) => b.v - a.v);
    for (const it of items) {
      dotSvg += '<circle cx="' + it.x.toFixed(1) + '" cy="' + it.y.toFixed(1) + '" r="4" fill="' + it.colour + '" class="chart-dot"/>';
      html += '<div><i style="background:' + it.colour + '"></i>' + esc(it.name) + '<b>' + esc(formatNumber(it.v)) + '</b></div>';
    }
    dots.innerHTML = dotSvg;
    cross.setAttribute('x1', items[0].x.toFixed(1)); cross.setAttribute('x2', items[0].x.toFixed(1)); cross.setAttribute('visibility', 'visible');
    tip.innerHTML = '<div class="muted">' + esc((opts.xLabel || 'x') + ' ' + formatNumber(xShown)) + '</div>' + html;
    tip.hidden = false;
    const left = items[0].x / width * r.width;
    tip.style.left = (left > r.width * 0.6 ? left - tip.offsetWidth - 10 : left + 10) + 'px';
    tip.style.top = '6px';
  };
  hit.onpointerleave = () => { tip.hidden = true; dots.innerHTML = ''; cross.setAttribute('visibility', 'hidden'); };
}
