// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Small dependency-free chart helpers shared by the shell and the labs.
// Styles: `.tw-chart*` classes in src/ui/styles.css. Colours are CSS colours
// or design-token references, so charts restyle on a theme change without a
// re-render. Every chart re-renders itself when its container is resized.
//
// ----------------------------------------------------------------- API
//
//   import { lineChart, barChart, compositionBar, niceTicks, logTicks,
//            seriesColor, chemColor } from '../ui/charts.js';
//
//   const h = lineChart(el, {
//     series: [{id, label, color, x: [..], y: [..], dashed?, width?, area?}],
//     xLabel, xUnits, yLabel, yUnits,        // axis titles: "Time (h)"
//     xDomain?: [min, max], yDomain?: [min, max],
//     yScale?: 'linear' | 'log',             // log drops values <= 0
//     markers?: [{x, label, color?}],        // vertical event lines, labelled at the top
//     hlines?: [{y, label, color?}],         // horizontal reference lines
//     points?: [{x, y, label?, color?}],     // highlighted points (e.g. the current value)
//     legend?: true,                         // HTML legend under the chart (default: >1 series)
//     height?: 220,                          // px; width follows the container
//     format?: {x?(v) -> string, y?(v) -> string},
//     ariaLabel?: string,                    // default: summary of axes and series ranges
//     onHover?({x, values: [{id, y}]} | null),
//   });
//   h.update(partialOptions);  h.destroy();  h.el (the wrapper)
//
//   Hover (pointer) or focus + Left/Right keys shows a crosshair with every
//   series' value at that x (nearest sample). Escape hides it.
//
//   const b = barChart(el, {
//     bars: [{id, label, value, color?, note?, title?}]          // simple
//        or [{id, label, values: [v1, v2, ..]}] with series: [{id, label, color}] and stacked: true
//        or [{id, label, low, high}] with signed: true and baseline  (tornado: deviations around a baseline)
//     orientation?: 'horizontal' | 'vertical',   // default horizontal (HTML, labels wrap)
//     stacked?, signed?, baseline?,             // baseline: value the tornado deviates from (shown as an axis line)
//     units?: string, format?(v) -> string,     // value labels
//     max?: number,                             // common scale (default: max of the data)
//     onClick?(bar), selected?: id,             // bars become buttons
//     ariaLabel?, height? (vertical only)
//   });
//   b.update(partial); b.select(id); b.destroy();
//
//   const c = compositionBar(el, {
//     parts: [{id, label, value, color?}],      // e.g. kg/h by chemical
//     units?: 'kg/h', legend?: 4 (top N listed, 0 = none), height?: 14,
//     minFrac?: 0.005,                          // smaller parts merge into "Other"
//     ariaLabel?
//   });
//   c.update(partial); c.destroy();
//
//   niceTicks(min, max, count = 5) -> {ticks: [..], step, min, max}  (pure)
//   logTicks(min, max) -> [..]                                       (pure)
//   seriesColor('ethanol') -> 'var(--c-ethanol)'; any CSS colour passes through.
//   chemColor(chemicalId, group?) -> CSS colour of a chemical for composition bars.
import { num, DASH } from './format.js';

const SVGNS = 'http://www.w3.org/2000/svg';
const TOKENS = ['glucose', 'ethanol', 'isobutanol', 'cells', 'acetate', 'water', 'oxygen', 'solids', 'gas',
  'accent', 'muted', 'good', 'warn', 'bad', 'text'];
const PALETTE = ['var(--c-ethanol)', 'var(--c-isobutanol)', 'var(--c-glucose)', 'var(--c-cells)', 'var(--c-oxygen)',
  'var(--c-water)', 'var(--c-acetate)', 'var(--c-solids)', 'var(--c-gas)'];

/** CSS colour of a series: token names map to their CSS variable. */
export function seriesColor(c, i = 0) {
  if (!c) return PALETTE[i % PALETTE.length];
  if (TOKENS.includes(c)) return /^(accent|muted|good|warn|bad|text)$/.test(c) ? `var(--${c})` : `var(--c-${c})`;
  return c;
}

const CHEM_COLOR = {
  Water: 'var(--c-water)', Ethanol: 'var(--c-ethanol)', Isobutanol: 'var(--c-isobutanol)', Glucose: 'var(--c-glucose)',
  Starch: 'var(--c-solids)', Yeast: 'var(--c-cells)', AceticAcid: 'var(--c-acetate)', O2: 'var(--c-oxygen)',
  CO2: 'var(--c-gas)', N2: 'color-mix(in srgb, var(--c-gas) 55%, var(--surface))', CH4: 'var(--warn)',
};
const GROUP_COLOR = {
  water: 'var(--c-water)', sugar: 'var(--c-glucose)', product: 'var(--c-ethanol)', solid: 'var(--c-solids)',
  gas: 'var(--c-gas)', nutrient: 'var(--c-cells)', other: 'var(--muted)',
};
/** Colour of a chemical in composition bars: own colour for the key species, else its group. */
export function chemColor(id, group) {
  return CHEM_COLOR[id] ?? GROUP_COLOR[group] ?? 'var(--muted)';
}

// ---------------------------------------------------------------- ticks
/** "Nice" linear ticks (1, 2, 2.5, 5 x 10^k steps) covering [min, max]. */
export function niceTicks(min, max, count = 5) {
  if (!Number.isFinite(min) || !Number.isFinite(max)) return { ticks: [], step: 0, min, max };
  if (min === max) {
    const d = Math.abs(min) * 0.1 || 1;
    min -= d; max += d;
  }
  if (min > max) [min, max] = [max, min];
  const raw = (max - min) / Math.max(1, count);
  const mag = 10 ** Math.floor(Math.log10(raw));
  const f = raw / mag;
  const step = (f <= 1 ? 1 : f <= 2 ? 2 : f <= 2.5 ? 2.5 : f <= 5 ? 5 : 10) * mag;
  const lo = Math.floor(min / step + 1e-9) * step;
  const hi = Math.ceil(max / step - 1e-9) * step;
  const ticks = [];
  for (let v = lo, i = 0; v <= hi + step * 1e-6 && i < 1000; v = lo + step * ++i) {
    ticks.push(Math.abs(v) < step * 1e-9 ? 0 : Number(v.toPrecision(12)));
  }
  return { ticks, step, min: lo, max: hi };
}

/** Ticks of a log axis: decades, or 1-2-5 within a decade when the range is short. */
export function logTicks(min, max) {
  if (!(min > 0) || !(max > 0)) return [];
  if (min > max) [min, max] = [max, min];
  const a = Math.floor(Math.log10(min));
  const b = Math.ceil(Math.log10(max));
  const out = [];
  const mult = b - a <= 2 ? [1, 2, 5] : [1];
  for (let k = a; k <= b; k++) {
    for (const m of mult) {
      const v = Number((m * 10 ** k).toPrecision(12));
      if (v >= min * (1 - 1e-9) && v <= max * (1 + 1e-9)) out.push(v);
    }
  }
  if (out.length < 2) return [min, max];
  return out;
}

// ---------------------------------------------------------------- DOM utils
function svg(tag, attrs = {}, parent) {
  const el = document.createElementNS(SVGNS, tag);
  for (const [k, v] of Object.entries(attrs)) if (v != null) el.setAttribute(k, v);
  if (parent) parent.appendChild(el);
  return el;
}
function html(tag, cls, text) {
  const el = document.createElement(tag);
  if (cls) el.className = cls;
  if (text != null) el.textContent = text;
  return el;
}
const axisTitle = (label, units) => (label ? (units ? `${label} (${units})` : label) : (units ?? ''));
const defaultFmt = (v) => num(v);

function observe(el, fn) {
  let w = 0;
  if (typeof ResizeObserver !== 'function') return () => {};
  const ro = new ResizeObserver((entries) => {
    const nw = Math.round(entries[0].contentRect.width);
    if (nw && Math.abs(nw - w) > 1) { w = nw; fn(); }
  });
  ro.observe(el);
  return () => ro.disconnect();
}

// ------------------------------------------------------------ line chart
export function lineChart(el, options) {
  let opt = { height: 220, yScale: 'linear', ...options };
  const wrap = html('div', 'tw-chart tw-chart--line');
  el.appendChild(wrap);
  const tip = html('div', 'tw-chart__tip');
  tip.hidden = true;
  let cursorIndex = -1;
  let geometry = null;

  function render() {
    const width = Math.max(220, Math.round(wrap.clientWidth || el.clientWidth || 360));
    const height = opt.height;
    const fx = opt.format?.x ?? defaultFmt;
    const fy = opt.format?.y ?? defaultFmt;
    const series = (opt.series ?? []).map((s, i) => ({ ...s, color: seriesColor(s.color, i) }));
    const log = opt.yScale === 'log';
    // domains
    let xs = []; let ys = [];
    for (const s of series) {
      for (let i = 0; i < Math.min(s.x.length, s.y.length); i++) {
        const x = s.x[i]; const y = s.y[i];
        if (Number.isFinite(x)) xs.push(x);
        if (Number.isFinite(y) && (!log || y > 0)) ys.push(y);
      }
    }
    for (const p of opt.points ?? []) { if (Number.isFinite(p.y)) ys.push(p.y); }
    for (const h of opt.hlines ?? []) { if (Number.isFinite(h.y)) ys.push(h.y); }
    let [x0, x1] = opt.xDomain ?? [Math.min(...xs), Math.max(...xs)];
    let [y0, y1] = opt.yDomain ?? [Math.min(...ys), Math.max(...ys)];
    if (!xs.length) { x0 = 0; x1 = 1; }
    if (!ys.length) { y0 = log ? 1 : 0; y1 = log ? 10 : 1; }
    let yt;
    if (log) {
      if (!(y0 > 0)) y0 = y1 / 1e3;
      yt = logTicks(y0, y1);
      y0 = Math.min(y0, yt[0]); y1 = Math.max(y1, yt[yt.length - 1]);
    } else {
      if (!opt.yDomain && y0 > 0 && y0 < (y1 - y0) * 0.6) y0 = 0; // start at zero when it is close
      const n = niceTicks(y0, y1, height < 180 ? 3 : 5);
      yt = n.ticks; if (!opt.yDomain) { y0 = n.min; y1 = n.max; }
    }
    const xn = niceTicks(x0, x1, Math.max(2, Math.min(8, Math.floor(width / 80))));
    const xt = xn.ticks.filter((t) => t >= x0 - 1e-9 * Math.abs(x1 - x0) && t <= x1 + 1e-9 * Math.abs(x1 - x0));
    if (x1 === x0) { x1 = x0 + 1; }
    const yLabels = yt.map(fy);
    const ml = Math.max(...yLabels.map((s) => s.length), 2) * 6.6 + 30;
    const mr = 12; const mt = (opt.markers?.length ? 22 : 10); const mb = 40;
    const pw = Math.max(40, width - ml - mr); const ph = Math.max(40, height - mt - mb);
    const X = (x) => ml + ((x - x0) / (x1 - x0)) * pw;
    const Y = log ? (y) => mt + ph - (Math.log(y / y0) / Math.log(y1 / y0)) * ph
      : (y) => mt + ph - ((y - y0) / (y1 - y0 || 1)) * ph;

    const root = svg('svg', { class: 'tw-chart__svg', viewBox: `0 0 ${width} ${height}`, width, height,
      role: 'img', 'aria-label': opt.ariaLabel ?? summarizeLine(opt, series, fx, fy), tabindex: '0', focusable: 'true' });
    const title = svg('title', {}, root);
    title.textContent = opt.ariaLabel ?? summarizeLine(opt, series, fx, fy);
    const grid = svg('g', { class: 'tw-chart__grid' }, root);
    for (let i = 0; i < yt.length; i++) {
      const y = Y(yt[i]);
      svg('line', { x1: ml, x2: ml + pw, y1: y, y2: y }, grid);
      const t = svg('text', { x: ml - 6, y: y + 4, 'text-anchor': 'end', class: 'tw-chart__tick' }, root);
      t.textContent = yLabels[i];
    }
    for (const v of xt) {
      const x = X(v);
      svg('line', { x1: x, x2: x, y1: mt + ph, y2: mt + ph + 4, class: 'tw-chart__tickmark' }, root);
      const t = svg('text', { x, y: mt + ph + 16, 'text-anchor': 'middle', class: 'tw-chart__tick' }, root);
      t.textContent = fx(v);
    }
    svg('line', { x1: ml, x2: ml + pw, y1: mt + ph, y2: mt + ph, class: 'tw-chart__axis' }, root);
    svg('line', { x1: ml, x2: ml, y1: mt, y2: mt + ph, class: 'tw-chart__axis' }, root);
    const xl = svg('text', { x: ml + pw / 2, y: height - 6, 'text-anchor': 'middle', class: 'tw-chart__label' }, root);
    xl.textContent = axisTitle(opt.xLabel, opt.xUnits);
    const yl = svg('text', { x: 12, y: mt + ph / 2, 'text-anchor': 'middle', class: 'tw-chart__label',
      transform: `rotate(-90 12 ${mt + ph / 2})` }, root);
    yl.textContent = axisTitle(opt.yLabel, opt.yUnits);

    const clipId = `twc${Math.random().toString(36).slice(2, 8)}`;
    const defs = svg('defs', {}, root);
    const cp = svg('clipPath', { id: clipId }, defs);
    svg('rect', { x: ml, y: mt - 2, width: pw, height: ph + 4 }, cp);
    const plot = svg('g', { 'clip-path': `url(#${clipId})` }, root);
    for (const h of opt.hlines ?? []) {
      if (!Number.isFinite(h.y) || (log && h.y <= 0)) continue;
      const y = Y(h.y);
      svg('line', { x1: ml, x2: ml + pw, y1: y, y2: y, class: 'tw-chart__ref', style: `stroke:${seriesColor(h.color ?? 'muted')}` }, plot);
      if (h.label) {
        const t = svg('text', { x: ml + pw - 4, y: y - 4, 'text-anchor': 'end', class: 'tw-chart__annot' }, root);
        t.textContent = h.label;
      }
    }
    for (const s of series) {
      let d = ''; let pen = false; let area = '';
      const n = Math.min(s.x.length, s.y.length);
      for (let i = 0; i < n; i++) {
        const x = s.x[i]; const y = s.y[i];
        if (!Number.isFinite(x) || !Number.isFinite(y) || (log && y <= 0)) { pen = false; continue; }
        d += `${pen ? 'L' : 'M'}${X(x).toFixed(1)},${Y(y).toFixed(1)}`;
        pen = true;
      }
      if (s.area && d) {
        const first = s.x.find(Number.isFinite); const last = [...s.x].reverse().find(Number.isFinite);
        area = `${d}L${X(last).toFixed(1)},${(mt + ph).toFixed(1)}L${X(first).toFixed(1)},${(mt + ph).toFixed(1)}Z`;
        svg('path', { d: area, class: 'tw-chart__area', style: `fill:${s.color}` }, plot);
      }
      svg('path', { d, class: `tw-chart__line${s.dashed ? ' is-dashed' : ''}`,
        style: `stroke:${s.color};stroke-width:${s.width ?? 2}px` }, plot);
      if (n === 1 || s.markers) {
        for (let i = 0; i < n; i++) {
          if (Number.isFinite(s.x[i]) && Number.isFinite(s.y[i])) svg('circle', { cx: X(s.x[i]), cy: Y(s.y[i]), r: 3, style: `fill:${s.color}` }, plot);
        }
      }
    }
    // markers: vertical event lines; labels staggered when they collide
    let lastLabelX = -Infinity; let row = 0;
    for (const m of (opt.markers ?? []).filter((m) => Number.isFinite(m.x) && m.x >= x0 && m.x <= x1).sort((a, b) => a.x - b.x)) {
      const x = X(m.x);
      svg('line', { x1: x, x2: x, y1: mt, y2: mt + ph, class: 'tw-chart__marker', style: m.color ? `stroke:${seriesColor(m.color)}` : null }, root);
      if (m.label) {
        row = x - lastLabelX < 60 ? (row + 1) % 2 : 0;
        lastLabelX = x;
        const anchor = x > ml + pw - 40 ? 'end' : x < ml + 40 ? 'start' : 'middle';
        const t = svg('text', { x, y: mt - 8 + row * 0, 'text-anchor': anchor, class: 'tw-chart__annot', dy: row ? '0' : null }, root);
        if (row) t.setAttribute('y', mt + 10);
        t.textContent = m.label;
      }
    }
    for (const p of opt.points ?? []) {
      if (!Number.isFinite(p.x) || !Number.isFinite(p.y)) continue;
      svg('circle', { cx: X(p.x), cy: Y(p.y), r: 4.5, class: 'tw-chart__point', style: `fill:${seriesColor(p.color ?? 'accent')}` }, root);
      if (p.label) {
        const t = svg('text', { x: X(p.x) + 7, y: Y(p.y) - 7, class: 'tw-chart__annot', 'text-anchor': X(p.x) > ml + pw - 80 ? 'end' : 'start' }, root);
        if (X(p.x) > ml + pw - 80) t.setAttribute('x', X(p.x) - 7);
        t.textContent = p.label;
      }
    }
    // crosshair
    const cross = svg('g', { class: 'tw-chart__cross', visibility: 'hidden' }, root);
    svg('line', { y1: mt, y2: mt + ph, class: 'tw-chart__crossline' }, cross);
    const dots = series.map((s) => svg('circle', { r: 3.5, style: `fill:${s.color}`, class: 'tw-chart__crossdot' }, cross));
    const hit = svg('rect', { x: ml, y: mt, width: pw, height: ph, class: 'tw-chart__hit' }, root);

    wrap.replaceChildren(root, tip);
    // legend
    const showLegend = opt.legend ?? series.length > 1;
    if (showLegend && series.length) {
      const lg = html('ul', 'tw-chart__legend');
      for (const s of series) {
        const li = html('li');
        const sw = html('span', `tw-chart__swatch${s.dashed ? ' is-dashed' : ''}`);
        sw.style.setProperty('--sw', s.color);
        li.append(sw, document.createTextNode(s.label ?? s.id));
        lg.appendChild(li);
      }
      wrap.appendChild(lg);
    }
    // samples for the crosshair: union of x of the longest series
    const base = series.reduce((a, s) => (s.x.length > (a?.x.length ?? 0) ? s : a), null);
    const xsorted = base ? base.x.filter(Number.isFinite) : [];
    geometry = { X, Y, x0, x1, ml, pw, mt, ph, series, cross, dots, fx, fy, xsorted, log };

    const show = (xv) => {
      if (!geometry || !series.length) return;
      const xpx = X(xv);
      cross.setAttribute('visibility', 'visible');
      cross.firstChild.setAttribute('x1', xpx); cross.firstChild.setAttribute('x2', xpx);
      const values = [];
      const rows = [];
      series.forEach((s, i) => {
        const k = nearest(s.x, xv);
        const y = k >= 0 ? s.y[k] : null;
        if (k >= 0 && Number.isFinite(y) && (!log || y > 0)) {
          dots[i].setAttribute('cx', X(s.x[k])); dots[i].setAttribute('cy', Y(y)); dots[i].setAttribute('visibility', 'visible');
        } else dots[i].setAttribute('visibility', 'hidden');
        values.push({ id: s.id, y: Number.isFinite(y) ? y : null });
        rows.push([s, Number.isFinite(y) ? `${fy(y)}${opt.yUnits ? ` ${opt.yUnits}` : ''}` : DASH]);
      });
      tip.replaceChildren();
      const head = html('div', 'tw-chart__tiphead', `${opt.xLabel ?? 'x'} ${fx(xv)}${opt.xUnits ? ` ${opt.xUnits}` : ''}`);
      tip.appendChild(head);
      for (const [s, v] of rows) {
        const r = html('div', 'tw-chart__tiprow');
        const sw = html('span', 'tw-chart__swatch'); sw.style.setProperty('--sw', s.color);
        r.append(sw, html('span', 'tw-chart__tiplabel', s.label ?? s.id), html('span', 'tw-chart__tipval', v));
        tip.appendChild(r);
      }
      tip.hidden = false;
      const scale = wrap.clientWidth / width || 1;
      const left = xpx * scale;
      tip.style.left = `${Math.min(Math.max(4, left + 12), Math.max(4, wrap.clientWidth - tip.offsetWidth - 4))}px`;
      if (left + 12 + tip.offsetWidth > wrap.clientWidth) tip.style.left = `${Math.max(4, left - tip.offsetWidth - 12)}px`;
      tip.style.top = `${mt * scale}px`;
      opt.onHover?.({ x: xv, values });
    };
    const hide = () => { cross.setAttribute('visibility', 'hidden'); tip.hidden = true; opt.onHover?.(null); };
    hit.addEventListener('pointermove', (e) => {
      const r = root.getBoundingClientRect();
      const xpx = ((e.clientX - r.left) / r.width) * width;
      const xv = x0 + ((xpx - ml) / pw) * (x1 - x0);
      cursorIndex = nearest(xsorted, xv);
      show(xsorted.length ? xsorted[cursorIndex] : xv);
    });
    hit.addEventListener('pointerleave', hide);
    root.addEventListener('keydown', (e) => {
      if (!xsorted.length) return;
      const step = e.shiftKey ? Math.max(1, Math.round(xsorted.length / 10)) : 1;
      if (e.key === 'ArrowRight' || e.key === 'ArrowLeft') {
        e.preventDefault();
        if (cursorIndex < 0) cursorIndex = 0;
        else cursorIndex = Math.min(xsorted.length - 1, Math.max(0, cursorIndex + (e.key === 'ArrowRight' ? step : -step)));
        show(xsorted[cursorIndex]);
      } else if (e.key === 'Home' || e.key === 'End') {
        e.preventDefault(); cursorIndex = e.key === 'Home' ? 0 : xsorted.length - 1; show(xsorted[cursorIndex]);
      } else if (e.key === 'Escape' && !tip.hidden) { e.stopPropagation(); hide(); }
    });
    root.addEventListener('blur', hide);
  }

  render();
  const unobserve = observe(wrap, render);
  return {
    el: wrap,
    update(partial) { opt = { ...opt, ...partial }; render(); },
    destroy() { unobserve(); wrap.remove(); },
  };
}

function nearest(arr, v) {
  if (!arr?.length) return -1;
  let lo = 0; let hi = arr.length - 1;
  if (!(arr[0] <= arr[hi])) { // not sorted: linear search
    let k = 0; let best = Infinity;
    arr.forEach((x, i) => { const d = Math.abs(x - v); if (d < best) { best = d; k = i; } });
    return k;
  }
  while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (arr[mid] <= v) lo = mid; else hi = mid; }
  return Math.abs(arr[lo] - v) <= Math.abs(arr[hi] - v) ? lo : hi;
}

function summarizeLine(opt, series, fx, fy) {
  const parts = series.map((s) => {
    const ys = s.y.filter(Number.isFinite);
    if (!ys.length) return `${s.label ?? s.id}: no data`;
    return `${s.label ?? s.id} from ${fy(ys[0])} to ${fy(ys[ys.length - 1])} (range ${fy(Math.min(...ys))} to ${fy(Math.max(...ys))})`;
  });
  return `Line chart of ${axisTitle(opt.yLabel, opt.yUnits) || 'values'} against ${axisTitle(opt.xLabel, opt.xUnits) || 'x'}. ${parts.join('; ')}.`;
}

// ------------------------------------------------------------- bar chart
export function barChart(el, options) {
  let opt = { orientation: 'horizontal', ...options };
  const wrap = html('div', 'tw-chart tw-chart--bar');
  el.appendChild(wrap);
  let unobserve = () => {};

  function fmtv(v) { return v == null || !Number.isFinite(v) ? DASH : `${(opt.format ?? defaultFmt)(v)}${opt.units ? ` ${opt.units}` : ''}`; }

  function renderHorizontal() {
    const bars = opt.bars ?? [];
    const series = (opt.series ?? []).map((s, i) => ({ ...s, color: seriesColor(s.color, i) }));
    const focusedId = wrap.contains(document.activeElement) ? document.activeElement.dataset?.id : null;
    wrap.replaceChildren();
    wrap.setAttribute('role', opt.onClick ? 'group' : 'img');
    wrap.setAttribute('aria-label', opt.ariaLabel ?? summarizeBars(opt, fmtv));
    const list = html('div', `tw-bars${opt.signed ? ' tw-bars--signed' : ''}`);
    const totals = bars.map((b) => (opt.stacked ? (b.values ?? []).reduce((a, v) => a + (Number.isFinite(v) ? Math.max(0, v) : 0), 0) : b.value));
    let max; let min = 0;
    if (opt.signed) {
      const base = opt.baseline ?? 0;
      const devs = bars.flatMap((b) => [b.low, b.high, b.value].filter(Number.isFinite).map((v) => v - base));
      const m = Math.max(1e-12, ...devs.map(Math.abs));
      max = m; min = -m;
    } else {
      max = opt.max ?? Math.max(1e-12, ...totals.filter(Number.isFinite));
      min = Math.min(0, ...totals.filter(Number.isFinite));
    }
    bars.forEach((b, i) => {
      const row = html(opt.onClick ? 'button' : 'div', `tw-bars__row${opt.selected === b.id ? ' is-selected' : ''}`);
      if (opt.onClick) {
        row.type = 'button';
        row.addEventListener('click', () => opt.onClick(b));
        row.setAttribute('aria-pressed', String(opt.selected === b.id));
      }
      row.dataset.id = b.id;
      if (b.sub) row.classList.add('is-sub'); // indented "of which" row under the previous bar
      if (b.title) row.title = b.title;
      const label = html('span', 'tw-bars__label');
      label.textContent = b.label;
      if (b.note) label.appendChild(html('span', 'tw-bars__note', b.note));
      const track = html('span', 'tw-bars__track');
      track.setAttribute('aria-hidden', 'true');
      const val = html('span', 'tw-bars__value');
      if (opt.signed) {
        const base = opt.baseline ?? 0;
        const span = max - min;
        const zero = ((0 - min) / span) * 100;
        const axis = html('span', 'tw-bars__zero'); axis.style.left = `${zero}%`; track.appendChild(axis);
        const lo = (b.low ?? b.value) - base; const hi = (b.high ?? b.value) - base;
        for (const [d, cls] of [[lo, 'low'], [hi, 'high']]) {
          if (!Number.isFinite(d)) continue;
          const seg = html('span', `tw-bars__seg tw-bars__seg--${cls} ${d < 0 ? 'is-neg' : 'is-pos'}`);
          const a = ((Math.min(0, d) - min) / span) * 100; const w = (Math.abs(d) / span) * 100;
          seg.style.left = `${a}%`; seg.style.width = `${Math.max(w, 0.4)}%`;
          track.appendChild(seg);
        }
        val.textContent = Number.isFinite(b.low) && Number.isFinite(b.high) ? `${fmtv(b.low)} … ${fmtv(b.high)}` : fmtv(b.value);
      } else if (opt.stacked) {
        let acc = 0;
        (b.values ?? []).forEach((v, k) => {
          if (!Number.isFinite(v) || v <= 0) return;
          const seg = html('span', 'tw-bars__seg');
          seg.style.left = `${(acc / max) * 100}%`;
          seg.style.width = `${(v / max) * 100}%`;
          seg.style.background = series[k]?.color ?? seriesColor(null, k);
          seg.title = `${series[k]?.label ?? ''}: ${fmtv(v)}`;
          acc += v;
          track.appendChild(seg);
        });
        val.textContent = fmtv(totals[i]);
      } else {
        const v = b.value;
        const seg = html('span', 'tw-bars__seg');
        if (Number.isFinite(v)) {
          const span = max - min || 1;
          const zero = ((0 - min) / span) * 100;
          seg.style.left = `${v < 0 ? ((v - min) / span) * 100 : zero}%`;
          seg.style.width = `${Math.max((Math.abs(v) / span) * 100, v ? 0.4 : 0)}%`;
          if (b.color) seg.style.background = seriesColor(b.color);
          if (v < 0) seg.classList.add('is-neg');
        }
        track.appendChild(seg);
        val.textContent = fmtv(v);
      }
      row.append(label, track, val);
      list.appendChild(row);
    });
    wrap.appendChild(list);
    if (focusedId != null) [...list.children].find((r) => r.dataset.id === focusedId)?.focus();
    if (opt.stacked && series.length) {
      const lg = html('ul', 'tw-chart__legend');
      for (const s of series) {
        const li = html('li');
        const sw = html('span', 'tw-chart__swatch tw-chart__swatch--block'); sw.style.setProperty('--sw', s.color);
        li.append(sw, document.createTextNode(s.label));
        lg.appendChild(li);
      }
      wrap.appendChild(lg);
    }
    if (opt.signed && Number.isFinite(opt.baseline)) {
      wrap.appendChild(html('p', 'tw-chart__caption', `Bars show the change from the baseline ${fmtv(opt.baseline)}.`));
    }
  }

  function renderVertical() {
    const bars = opt.bars ?? [];
    const width = Math.max(220, Math.round(wrap.clientWidth || el.clientWidth || 360));
    const height = opt.height ?? 200;
    const vals = bars.map((b) => b.value).filter(Number.isFinite);
    const n = niceTicks(Math.min(0, ...vals), Math.max(0, ...vals, 1e-12), 4);
    const f = opt.format ?? defaultFmt;
    const ml = Math.max(...n.ticks.map((t) => f(t).length), 2) * 6.6 + 14;
    const mt = 10; const mb = 46; const pw = width - ml - 8; const ph = height - mt - mb;
    const Y = (v) => mt + ph - ((v - n.min) / (n.max - n.min || 1)) * ph;
    const root = svg('svg', { class: 'tw-chart__svg', viewBox: `0 0 ${width} ${height}`, width, height, role: 'img',
      'aria-label': opt.ariaLabel ?? summarizeBars(opt, fmtv) });
    const grid = svg('g', { class: 'tw-chart__grid' }, root);
    for (const t of n.ticks) {
      svg('line', { x1: ml, x2: ml + pw, y1: Y(t), y2: Y(t) }, grid);
      const tx = svg('text', { x: ml - 6, y: Y(t) + 4, 'text-anchor': 'end', class: 'tw-chart__tick' }, root);
      tx.textContent = f(t);
    }
    const bw = pw / Math.max(1, bars.length);
    bars.forEach((b) => {
      const i = bars.indexOf(b);
      if (!Number.isFinite(b.value)) return;
      const y = Math.min(Y(0), Y(b.value)); const h = Math.abs(Y(b.value) - Y(0));
      const r = svg('rect', { x: ml + i * bw + bw * 0.15, y, width: bw * 0.7, height: Math.max(h, 0.5),
        class: `tw-chart__bar${opt.selected === b.id ? ' is-selected' : ''}`, style: b.color ? `fill:${seriesColor(b.color)}` : null }, root);
      const tt = svg('title', {}, r); tt.textContent = `${b.label}: ${fmtv(b.value)}`;
      const lab = svg('text', { x: ml + i * bw + bw / 2, y: mt + ph + 14, 'text-anchor': 'middle', class: 'tw-chart__tick' }, root);
      lab.textContent = b.short ?? b.label;
    });
    svg('line', { x1: ml, x2: ml + pw, y1: Y(0), y2: Y(0), class: 'tw-chart__axis' }, root);
    if (opt.units) {
      const yl = svg('text', { x: ml, y: height - 6, class: 'tw-chart__label' }, root);
      yl.textContent = opt.units;
    }
    wrap.replaceChildren(root);
  }

  function render() { if (opt.orientation === 'vertical') renderVertical(); else renderHorizontal(); }
  render();
  if (opt.orientation === 'vertical') unobserve = observe(wrap, render);
  return {
    el: wrap,
    update(partial) { opt = { ...opt, ...partial }; render(); },
    select(id) { opt.selected = id; render(); },
    destroy() { unobserve(); wrap.remove(); },
  };
}

function summarizeBars(opt, fmtv) {
  const bars = opt.bars ?? [];
  const items = bars.slice(0, 12).map((b) => {
    if (opt.signed) return `${b.label} ${fmtv(b.low)} to ${fmtv(b.high)}`;
    if (opt.stacked) return `${b.label} ${fmtv((b.values ?? []).reduce((a, v) => a + (v || 0), 0))}`;
    return `${b.label} ${fmtv(b.value)}`;
  });
  return `Bar chart, ${bars.length} bars: ${items.join('; ')}${bars.length > 12 ? '; …' : ''}.`;
}

// -------------------------------------------------------- composition bar
export function compositionBar(el, options) {
  let opt = { legend: 4, height: 14, minFrac: 0.005, ...options };
  const wrap = html('div', 'tw-comp');
  el.appendChild(wrap);
  function render() {
    const parts = (opt.parts ?? []).filter((p) => Number.isFinite(p.value) && p.value > 0)
      .sort((a, b) => b.value - a.value);
    const total = parts.reduce((a, p) => a + p.value, 0);
    wrap.replaceChildren();
    const bar = html('div', 'tw-comp__bar');
    bar.style.height = `${opt.height}px`;
    if (!total) {
      bar.classList.add('is-empty');
      wrap.setAttribute('role', 'img');
      wrap.setAttribute('aria-label', opt.ariaLabel ?? 'No flow');
      wrap.appendChild(bar);
      return;
    }
    const shown = []; let other = 0;
    for (const p of parts) { if (p.value / total >= opt.minFrac) shown.push(p); else other += p.value; }
    if (other > 0) shown.push({ id: '_other', label: 'Other', value: other, color: 'var(--border)' });
    for (const p of shown) {
      const seg = html('span', 'tw-comp__seg');
      seg.style.width = `${(p.value / total) * 100}%`;
      seg.style.background = seriesColor(p.color);
      seg.title = `${p.label}: ${(p.value / total * 100).toFixed(1)} %`;
      bar.appendChild(seg);
    }
    const desc = shown.slice(0, 6).map((p) => `${p.label} ${(p.value / total * 100).toFixed(1)} %`).join(', ');
    wrap.setAttribute('role', 'img');
    wrap.setAttribute('aria-label', opt.ariaLabel ?? `Composition by mass: ${desc}`);
    wrap.appendChild(bar);
    if (opt.legend) {
      const lg = html('ul', 'tw-comp__legend');
      for (const p of shown.slice(0, opt.legend)) {
        const li = html('li');
        const sw = html('span', 'tw-chart__swatch tw-chart__swatch--block'); sw.style.setProperty('--sw', seriesColor(p.color));
        li.append(sw, html('span', '', p.label), html('span', 'tw-comp__pct', `${(p.value / total * 100).toFixed(p.value / total < 0.1 ? 1 : 0)} %`));
        lg.appendChild(li);
      }
      wrap.appendChild(lg);
    }
  }
  render();
  return {
    el: wrap,
    update(partial) { opt = { ...opt, ...partial }; render(); },
    destroy() { wrap.remove(); },
  };
}
