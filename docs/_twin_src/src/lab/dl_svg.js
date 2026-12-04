// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Distillation lab: purpose-built SVG diagrams.
//
//   mccabeChart(container, {onFocusStep?})  -> {update(model), focusStep(j), destroy(), el}
//   txyChart(container)                      -> {update(model), destroy(), el}
//   legendList(items)                        -> HTMLElement (line samples with dash patterns)
//
// Every diagram re-renders at its container's width (ResizeObserver), so
// text keeps its pixel size from a 360 px phone to the wide panel. Lines are
// told apart by dash pattern and marker as well as by colour. Colours are
// design tokens, so a theme change restyles without a re-render.

import { sci, pow10 } from './dl_fmt.js';
const NS = 'http://www.w3.org/2000/svg';

/** Create an SVG element. attrs: plain attributes; `text` sets textContent; `class`. */
export function s(tag, attrs = {}, ...kids) {
  const el = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (v == null || v === false) continue;
    if (k === 'text') el.textContent = v;
    else el.setAttribute(k, v === true ? '' : String(v));
  }
  for (const c of kids.flat()) if (c) el.appendChild(c);
  return el;
}

/** Linear or log scale from domain [d0, d1] to range [r0, r1]. */
export function scale(d0, d1, r0, r1, log = false) {
  if (log) {
    const l0 = Math.log10(d0), l1 = Math.log10(d1);
    const f = (v) => r0 + ((Math.log10(Math.max(v, d0 * 1e-3)) - l0) / (l1 - l0)) * (r1 - r0);
    f.inv = (p) => 10 ** (l0 + ((p - r0) / (r1 - r0)) * (l1 - l0));
    f.log = true; f.d = [d0, d1];
    return f;
  }
  const f = (v) => r0 + ((v - d0) / (d1 - d0)) * (r1 - r0);
  f.inv = (p) => d0 + ((p - r0) / (r1 - r0)) * (d1 - d0);
  f.log = false; f.d = [d0, d1];
  return f;
}

/** Nice linear ticks. */
export function ticks(a, b, n = 5) {
  const span = b - a;
  if (!(span > 0)) return [a];
  const raw = span / n, mag = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((st) => span / st <= n) ?? 10 * mag;
  const out = [];
  for (let v = Math.ceil(a / step - 1e-9) * step; v <= b + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  return out;
}
const logTicksOf = (a, b) => {
  const out = [];
  for (let e = Math.ceil(Math.log10(a) - 1e-9); e <= Math.floor(Math.log10(b) + 1e-9); e++) out.push(10 ** e);
  return out;
};
export function tickLabel(v, log) {
  if (log) {
    const e = Math.round(Math.log10(v));
    return pow10(e);
  }
  if (v === 0) return '0';
  const a = Math.abs(v);
  if (a >= 1000 || a < 1e-3) return sci(v, 1);
  return String(Number(v.toPrecision(4)));
}

/** Observe the container's width; calls fn(width) on change. */
function watchWidth(el, fn) {
  let w = 0;
  if (typeof ResizeObserver !== 'function') return () => {};
  const ro = new ResizeObserver((entries) => {
    const nw = Math.round(entries[0].contentRect.width);
    if (nw && Math.abs(nw - w) > 1) { w = nw; fn(nw); }
  });
  ro.observe(el);
  return () => ro.disconnect();
}

/**
 * Display scale of a chart: the SVG is laid out in logical units (fonts and
 * strokes as in distillation.css: text 12 px, data lines >= 2 px) and shown
 * k times larger. k = 1 in the side panel, 1.2 when the chart is at least
 * 460 px wide (large view: text >= 14 px) and 1.4 in present mode (text
 * >= 16 px, lines >= 2.8 px).
 */
export function chartScale(el, physicalWidth) {
  if (el?.closest?.('.dl-root--present')) return 1.4;
  return physicalWidth >= 460 ? 1.2 : 1;
}
const isPresent = (el) => !!el?.closest?.('.dl-root--present');
/**
 * Present mode: the height (px) from the top of el to the bottom of the box
 * that scrolls it (the shell's panel, the large-view dialog or the window),
 * less `reserve` px, so a chart that fits in it is seen whole without scrolling.
 */
export function availableHeight(el, reserve = 0) {
  let sp = el?.parentElement;
  while (sp && sp !== document.body) {
    const oy = getComputedStyle(sp).overflowY;
    if ((oy === 'auto' || oy === 'scroll') && sp.clientHeight > 0) break;
    sp = sp.parentElement;
  }
  const vh = window.innerHeight || 720;
  const r = el.getBoundingClientRect();
  if (!sp || sp === document.body) return Math.max(0, vh - (r.top + window.scrollY) - reserve);
  // measured as if the box were scrolled to the top, so the answer does not depend on scrolling
  const b = sp.getBoundingClientRect();
  const visible = Math.min(sp.clientHeight, vh - Math.max(0, b.top));
  return Math.max(0, visible - (r.top - b.top + sp.scrollTop) - reserve);
}
/**
 * Present mode: plot height (chart units) that keeps the whole chart, axis
 * labels and the caption row under it, inside the visible height; at least
 * 220 units (a smaller chart is not worth presenting: then the page scrolls).
 */
function presentPlotH(el, natural, k, m) {
  const fit = availableHeight(el, 34) / k - m.t - m.b;
  return Math.max(220, Math.min(natural, fit));
}

/**
 * Height (chart units) of a shared lineChart in the lab. Those charts are
 * enlarged with CSS zoom (.dl-mini in distillation.css: 1.15 in the side
 * panel, 1.35 in the large view, 1.55 in present mode); in present mode the
 * chart takes about half the viewport height.
 */
export function miniHeight(el, base = 170) {
  return isPresent(el) ? Math.max(base, Math.round((window.innerHeight * 0.5) / 1.55)) : base;
}

/** Annotation font (logical px) and a safe estimate of its character width. */
export const ANNOT_FS = 12;
const CHAR_W = ANNOT_FS * 0.6;

/**
 * Label placement without overlaps: each label tries its candidate positions
 * in order and takes the first whose box stays inside the plot frame and hits
 * neither an earlier label nor a registered marker. Returns false when none
 * fits (the caller then lists it in a caption row under the chart).
 */
function labelPlacer(annot, frame) {
  const boxes = [];
  const hit = (a, b) => a.l < b.r && a.r > b.l && a.t < b.b && a.b > b.t;
  const boxOf = (px, py, w, anchor) => {
    const l = anchor === 'end' ? px - w : anchor === 'middle' ? px - w / 2 : px;
    return { l, r: l + w, t: py - ANNOT_FS * 0.85, b: py + ANNOT_FS * 0.25 };
  };
  const inside = (b) => b.l >= frame.l && b.r <= frame.r && b.t >= frame.t && b.b <= frame.b;
  return {
    boxes,
    block(px, py, r) { boxes.push({ l: px - r, r: px + r, t: py - r, b: py + r, marker: true }); },
    place(text, cands, { cls = 'dl-svg__annot', leaderFrom = null } = {}) {
      const w = text.length * CHAR_W;
      for (const c of cands) {
        const [px, py, anchor = 'start'] = c;
        const b = boxOf(px, py, w, anchor);
        if (!inside(b) || boxes.some((o) => hit(b, o))) continue;
        boxes.push(b);
        if (c[3] && leaderFrom) annot.appendChild(s('line', { x1: leaderFrom[0], y1: leaderFrom[1], x2: anchor === 'end' ? b.r + 1 : b.l - 1, y2: py - ANNOT_FS * 0.3, class: 'dl-svg__leader' }));
        annot.appendChild(s('text', { x: px, y: py, 'text-anchor': anchor, class: cls, text }));
        return true;
      }
      return false;
    },
  };
}

/** Draw axes, grid, tick labels and axis titles into g. */
function drawAxes(g, { x, y, W, H, m, xLabel, yLabel, xTicks, yTicks, xFmt, yFmt }) {
  const grid = s('g', { class: 'dl-svg__grid' });
  const axis = s('g', { class: 'dl-svg__axis' });
  for (const v of xTicks) {
    const px = x(v);
    grid.appendChild(s('line', { x1: px, x2: px, y1: m.t, y2: m.t + H }));
    axis.appendChild(s('line', { x1: px, x2: px, y1: m.t + H, y2: m.t + H + 4, class: 'dl-svg__tickmark' }));
    axis.appendChild(s('text', { x: px, y: m.t + H + 17, 'text-anchor': 'middle', class: 'dl-svg__tick', text: xFmt(v) }));
  }
  for (const v of yTicks) {
    const py = y(v);
    grid.appendChild(s('line', { x1: m.l, x2: m.l + W, y1: py, y2: py }));
    axis.appendChild(s('line', { x1: m.l - 4, x2: m.l, y1: py, y2: py, class: 'dl-svg__tickmark' }));
    axis.appendChild(s('text', { x: m.l - 6, y: py + 4, 'text-anchor': 'end', class: 'dl-svg__tick', text: yFmt(v) }));
  }
  axis.appendChild(s('rect', { x: m.l, y: m.t, width: W, height: H, class: 'dl-svg__frame' }));
  axis.appendChild(s('text', { x: m.l + W / 2, y: m.t + H + 37, 'text-anchor': 'middle', class: 'dl-svg__label', text: xLabel }));
  axis.appendChild(s('text', { x: 0, y: 0, transform: `translate(${13} ${m.t + H / 2}) rotate(-90)`, 'text-anchor': 'middle', class: 'dl-svg__label', text: yLabel }));
  g.append(grid, axis);
}

/** Polyline path through points [[x, y], ...] in data space. */
const pathOf = (pts, x, y) => pts.filter((p) => Number.isFinite(p[0]) && Number.isFinite(p[1]))
  .map((p, i) => `${i ? 'L' : 'M'}${x(p[0]).toFixed(2)},${y(p[1]).toFixed(2)}`).join('');

/** Legend: [{label, cls (line class), marker?: 'circle'|'diamond'|'square'|'cross', swatch?: 'band'}]. */
export function legendList(items) {
  const ul = document.createElement('ul');
  ul.className = 'dl-legend';
  for (const it of items) {
    const li = document.createElement('li');
    const svg = s('svg', { width: 26, height: 12, viewBox: '0 0 26 12', 'aria-hidden': 'true', class: 'dl-legend__sw' });
    if (it.swatch === 'band') svg.appendChild(s('rect', { x: 1, y: 1, width: 24, height: 10, class: it.cls }));
    else svg.appendChild(s('line', { x1: 1, x2: 25, y1: 6, y2: 6, class: it.cls }));
    if (it.marker) svg.appendChild(markerAt(it.marker, 13, 6, it.markerCls ?? 'dl-mt__pt'));
    li.append(svg, document.createTextNode(it.label));
    ul.appendChild(li);
  }
  return ul;
}

function markerAt(kind, px, py, cls, r = 3.2) {
  if (kind === 'diamond') return s('path', { d: `M${px},${py - r * 1.5}L${px + r * 1.5},${py}L${px},${py + r * 1.5}L${px - r * 1.5},${py}Z`, class: cls });
  if (kind === 'square') return s('rect', { x: px - r, y: py - r, width: 2 * r, height: 2 * r, class: cls });
  if (kind === 'cross') return s('path', { d: `M${px - r},${py - r}L${px + r},${py + r}M${px - r},${py + r}L${px + r},${py - r}`, class: cls });
  if (kind === 'ring') return s('circle', { cx: px, cy: py, r: r * 1.4, class: cls });
  return s('circle', { cx: px, cy: py, r, class: cls });
}

/** A text label with a halo, kept inside [x0, x1]. */
function label(px, py, text, { cls = 'dl-svg__annot', anchor = 'start', x0 = -Infinity, x1 = Infinity, charW = CHAR_W } = {}) {
  const w = text.length * charW;
  let a = anchor, x = px;
  if (a === 'start' && x + w > x1) { a = 'end'; x = Math.min(px, x1); }
  if (a === 'end' && x - w < x0) { a = 'start'; x = Math.max(px, x0); }
  if (a === 'middle') { if (x - w / 2 < x0) x = x0 + w / 2; if (x + w / 2 > x1) x = x1 - w / 2; }
  return s('text', { x, y: py, 'text-anchor': a, class: cls, text });
}

// ------------------------------------------------------------------ McCabe-Thiele
/**
 * model = {
 *   eq, lk, hk,                         light/heavy key names
 *   view: 'full' | 'log' | 'bottoms' | 'top',
 *   design: {spec, lines, stages, feed, x_m, y_m, status, pinch?},
 *   ghost?: same shape (the plant's construction, drawn dotted when the design differs),
 *   azeotrope?: {x, kind, label}, gap?: [xa, xo] (two-liquid band on the x axis),
 *   stepLimit?: j (show steps 1..j), validSteps?: number of meaningful steps,
 *   title (aria)
 * }
 */
export function mccabeChart(container, { onFocusStep } = {}) {
  const wrap = document.createElement('div');
  wrap.className = 'dl-mt';
  const svg = s('svg', { class: 'dl-svg', role: 'img', tabindex: '0' });
  const tip = document.createElement('div');
  tip.className = 'dl-tip'; tip.hidden = true; tip.setAttribute('role', 'status');
  // labels that do not fit inside the plot without overlapping are listed here
  const caption = document.createElement('p');
  caption.className = 'dl-mt__caption'; caption.hidden = true;
  wrap.append(svg, tip, caption);
  container.appendChild(wrap);
  let model = null, width = 0, geo = null, focus = -1;

  function domain(m) {
    const d = m.design, sp = d.spec;
    const st = d.stages;
    if (m.view === 'log') {
      const lo = 10 ** Math.floor(Math.log10(Math.max(1e-9, Math.min(sp.x_bot, m.ghost?.spec?.x_bot ?? 1) / 1.5)));
      return { x: [lo, 1], y: [lo, 1], log: true };
    }
    if (m.view === 'bottoms') {
      const X = Math.min(1, Math.max(d.x_m ?? sp.zf, sp.zf) * 1.15);
      const Y = Math.min(1, Math.max(m.eq.y(X), d.y_m ?? 0) * 1.08);
      return { x: [0, X], y: [0, Y] };
    }
    if (m.view === 'top') {
      const n = st?.x?.length ?? 0;
      const top = Math.max(sp.y_top, m.azeotrope?.x ?? 0);
      let x0 = n > 6 ? st.x[n - 6] : (d.x_m ?? sp.zf);
      x0 = Math.min(x0, sp.y_top - 0.03);
      const x1 = Math.min(1, top + Math.max(0.02, (top - x0) * 0.12));
      x0 = Math.max(0, x0 - (x1 - x0) * 0.06);
      return { x: [x0, x1], y: [x0, x1] };
    }
    return { x: [0, 1], y: [0, 1] };
  }

  function render() {
    if (!model) return;
    let pw = Math.max(280, width || wrap.clientWidth || 380);
    const k = chartScale(wrap, pw);
    const m = { l: 56, r: 12, t: 10, b: 46 };
    let w = pw / k;
    let W = w - m.l - m.r;
    let H = Math.min(W, 520);
    if (isPresent(wrap)) {
      // present mode: a square plot as large as the visible height allows, so the
      // whole construction (x_B to the azeotrope) is seen without scrolling
      H = W = presentPlotH(wrap, W, k, m);
      w = W + m.l + m.r;
      pw = w * k;
    }
    const totalH = H + m.t + m.b;
    svg.setAttribute('viewBox', `0 0 ${w} ${totalH}`);
    svg.setAttribute('width', pw); svg.setAttribute('height', totalH * k);
    svg.replaceChildren();
    const dm = domain(model);
    const x = scale(dm.x[0], dm.x[1], m.l, m.l + W, !!dm.log);
    const y = scale(dm.y[0], dm.y[1], m.t + H, m.t, !!dm.log);
    const clipId = `dl-clip-${Math.random().toString(36).slice(2, 8)}`;
    svg.appendChild(s('defs', {}, s('clipPath', { id: clipId }, s('rect', { x: m.l, y: m.t, width: W, height: H })),
      s('pattern', { id: `${clipId}-hatch`, width: 6, height: 6, patternUnits: 'userSpaceOnUse', patternTransform: 'rotate(45)' },
        s('line', { x1: 0, y1: 0, x2: 0, y2: 6, class: 'dl-mt__hatch' }))));
    const xT = dm.log ? logTicksOf(dm.x[0], dm.x[1]) : ticks(dm.x[0], dm.x[1], W < 330 ? 4 : 5);
    const yT = dm.log ? logTicksOf(dm.y[0], dm.y[1]) : ticks(dm.y[0], dm.y[1], 5);
    drawAxes(svg, { x, y, W, H, m, xTicks: xT, yTicks: yT, xFmt: (v) => tickLabel(v, dm.log), yFmt: (v) => tickLabel(v, dm.log),
      xLabel: `x, liquid mole fraction ${model.lk.toLowerCase()}${W < 330 ? '' : ` (${model.lk.toLowerCase()} + ${model.hk.toLowerCase()} basis)`}`,
      yLabel: `y, vapour mole fraction ${model.lk.toLowerCase()}` });
    const plot = s('g', { 'clip-path': `url(#${clipId})` });
    svg.appendChild(plot);
    const annot = s('g', { class: 'dl-mt__annots' });
    const P = labelPlacer(annot, { l: m.l + 3, r: m.l + W - 3, t: m.t + 3, b: m.t + H - 3 });
    const captionItems = [];
    let gapLabel = null;
    // two-liquid band
    if (model.gap) {
      const [a, b] = model.gap;
      const xa = x(Math.max(a, dm.x[0])), xb = x(Math.min(b, dm.x[1]));
      if (xb > xa) {
        plot.appendChild(s('rect', { x: xa, y: m.t, width: xb - xa, height: H, fill: `url(#${clipId}-hatch)`, class: 'dl-mt__gap' }));
        gapLabel = (xa + xb) / 2;
      }
    }
    // sample points for curves
    const xs = [];
    if (dm.log) { for (let i = 0; i <= 160; i++) xs.push(10 ** (Math.log10(dm.x[0]) + (Math.log10(dm.x[1]) - Math.log10(dm.x[0])) * i / 160)); }
    else { for (let i = 0; i <= 240; i++) xs.push(dm.x[0] + (dm.x[1] - dm.x[0]) * i / 240); }
    // y = x
    plot.appendChild(s('path', { d: pathOf([[dm.x[0], dm.x[0]], [dm.x[1], dm.x[1]]], x, y), class: 'dl-mt__diag' }));
    // equilibrium
    plot.appendChild(s('path', { d: pathOf(xs.map((v) => [v, model.eq.y(v)]), x, y), class: 'dl-mt__eq', style: `--lk:${model.lkColor ?? 'var(--accent)'}` }));
    const lineSeg = (x0, x1, fn) => {
      const pts = [];
      const n = dm.log ? 80 : 2;
      for (let i = 0; i <= n; i++) {
        const v = dm.log ? 10 ** (Math.log10(Math.max(x0, 1e-12)) + (Math.log10(x1) - Math.log10(Math.max(x0, 1e-12))) * i / n) : x0 + (x1 - x0) * i / n;
        pts.push([v, fn(v)]);
      }
      return pathOf(pts, x, y);
    };
    const drawConstruction = (d, ghost) => {
      const g = s('g', { class: ghost ? 'dl-mt__ghost' : 'dl-mt__design' });
      const sp = d.spec, L = d.lines;
      if (L && !ghost) {
        // q-line from (zf, zf) to the intersection (x_m, y_m) (exporter's advice)
        if (Number.isFinite(d.x_m)) {
          const qpts = [[sp.zf, sp.zf], [d.x_m, d.y_m]];
          g.appendChild(s('path', { d: dm.log ? lineSeg(Math.min(sp.zf, d.x_m), Math.max(sp.zf, d.x_m), (v) => L.qline.slope * v + L.qline.intercept) : pathOf(qpts, x, y), class: 'dl-mt__q' }));
          g.appendChild(s('path', { d: lineSeg(sp.x_bot, d.x_m, (v) => L.stripping.slope * v + L.stripping.intercept), class: 'dl-mt__strip' }));
          g.appendChild(s('path', { d: lineSeg(d.x_m, sp.y_top, (v) => L.rectifying.slope * v + L.rectifying.intercept), class: 'dl-mt__rect' }));
        }
      }
      const st = d.stages;
      if (st?.x?.length) {
        const lim = ghost ? Infinity : (model.stepLimit ?? Infinity);
        const pts = [[st.x[0], st.y[0]]];
        for (let j = 1; j < st.y.length && j <= lim; j++) {
          pts.push([st.x[j - 1], st.y[j]]);
          if (j < st.x.length) pts.push([st.x[j], st.y[j]]);
        }
        g.appendChild(s('path', { d: pathOf(pts, x, y), class: ghost ? 'dl-mt__steps dl-mt__steps--ghost' : 'dl-mt__steps' }));
        if (!ghost) {
          const meaningful = model.validSteps ?? Infinity;
          for (let j = 1; j < st.y.length && j <= lim; j++) {
            const px = x(st.x[j - 1]), py = y(st.y[j]);
            const isFeed = d.feed?.index === j;
            const cls = `dl-mt__pt${j > meaningful ? ' is-doubtful' : ''}${j === focus ? ' is-focus' : ''}`;
            g.appendChild(markerAt(isFeed ? 'diamond' : 'circle', px, py, isFeed ? `${cls} dl-mt__pt--feed` : cls, isFeed ? 3.6 : 2.8));
            P.block(px, py, isFeed ? 5.5 : 3.5);
          }
          const inView = (a, b) => a >= dm.x[0] && a <= dm.x[1] && b >= dm.y[0] && b <= dm.y[1];
          if (d.feed?.index && d.feed.index <= lim && st.y[d.feed.index] != null && inView(st.x[d.feed.index - 1], st.y[d.feed.index])) {
            const j = d.feed.index;
            feedAt = [x(st.x[j - 1]), y(st.y[j]), d.feed.fromTop];
          }
        }
      }
      return g;
    };
    let feedAt = null;
    if (model.ghost) plot.appendChild(drawConstruction(model.ghost, true));
    plot.appendChild(drawConstruction(model.design, false));
    // markers first (they block labels), then the labels in priority order
    const sp = model.design.spec;
    const inV = (a, b) => a >= dm.x[0] && a <= dm.x[1] && b >= dm.y[0] && b <= dm.y[1];
    const marks = [['x_D', sp.y_top], ['z_F', sp.zf], ['x_B', sp.x_bot]].filter(([, v]) => inV(v, v));
    for (const [, v] of marks) { plot.appendChild(markerAt('square', x(v), y(v), 'dl-mt__spec', 3.2)); P.block(x(v), y(v), 5); }
    const az = model.azeotrope && inV(model.azeotrope.x, model.azeotrope.x) ? model.azeotrope : null;
    if (az) { plot.appendChild(markerAt('ring', x(az.x), y(az.x), 'dl-mt__az', 3.6)); P.block(x(az.x), y(az.x), 6.5); }
    const pin = model.design.pinchMark && inV(model.design.pinchMark.x, model.design.pinchMark.y) ? model.design.pinchMark : null;
    if (pin) { plot.appendChild(markerAt('cross', x(pin.x), y(pin.y), 'dl-mt__pinch', 5)); P.block(x(pin.x), y(pin.y), 6); }
    const F = ANNOT_FS;
    if (gapLabel != null) P.place('two liquids', [[gapLabel, m.t + F + 4, 'middle'], [gapLabel, m.t + 2 * F + 10, 'middle']], { cls: 'dl-svg__annot dl-svg__annot--muted' });
    if (feedAt) {
      const [fx, fy, n] = feedAt, t = `feed, stage ${n}`;
      if (!P.place(t, [[fx - 9, fy - 7, 'end'], [fx - 9, fy + 5, 'end'], [fx + 9, fy - 8, 'start'], [fx, fy - 12, 'middle'], [fx - 9, fy - 7 - F - 4, 'end'], [fx + 9, fy + F + 4, 'start']])) captionItems.push(['diamond', t]);
    }
    for (const [name, v] of marks) {
      const px = x(v), py = y(v), t = `${name} ${fmtc(v)}`;
      // below y = x first (the staircase lives above it), then further out with a leader line
      const c = [[px + 8, py + F + 3, 'start'], [px - 8, py + F + 6, 'end'], [px + 8, py - 7, 'start'], [px - 8, py - 7, 'end'],
        [px + 14, py + 2 * F + 12, 'start', true], [px + 24, py + 3 * F + 20, 'start', true], [px - 14, py - F - 10, 'end', true]];
      if (!P.place(t, c, { leaderFrom: [px, py] })) captionItems.push(['square', t]);
    }
    if (az && !P.place(az.label, [[x(az.x) - 9, y(az.x) - 8, 'end'], [x(az.x) + 9, y(az.x) + F + 3, 'start'], [x(az.x) - 9, y(az.x) + F + 4, 'end'], [x(az.x), y(az.x) - 12, 'middle']], { cls: 'dl-svg__annot dl-svg__annot--bad' })) captionItems.push(['ring', az.label]);
    if (pin && !P.place('pinch', [[x(pin.x) + 9, y(pin.y) + F + 3, 'start'], [x(pin.x) + 9, y(pin.y) - 8, 'start'], [x(pin.x) - 9, y(pin.y) + F + 3, 'end']], { cls: 'dl-svg__annot dl-svg__annot--bad' })) captionItems.push(['cross', 'pinch']);
    caption.replaceChildren();
    caption.hidden = !captionItems.length;
    for (const [mk, t] of captionItems) {
      const sw = s('svg', { width: 12, height: 12, viewBox: '0 0 12 12', 'aria-hidden': 'true' });
      sw.appendChild(markerAt(mk, 6, 6, mk === 'square' ? 'dl-mt__spec' : mk === 'diamond' ? 'dl-mt__pt dl-mt__pt--feed' : mk === 'ring' ? 'dl-mt__az' : 'dl-mt__pinch', 3));
      const it = document.createElement('span'); it.append(sw, document.createTextNode(t)); caption.appendChild(it);
    }
    svg.appendChild(annot);
    svg.setAttribute('aria-label', model.title ?? 'McCabe-Thiele diagram');
    geo = { x, y, m, W, H, w };
  }

  function stepPoints() {
    const st = model?.design?.stages;
    if (!st) return [];
    const lim = model.stepLimit ?? Infinity;
    const out = [];
    for (let j = 1; j < st.y.length && j <= lim; j++) out.push({ j, x: st.x[j - 1], y: st.y[j], T: st.T[j - 1] });
    return out;
  }
  function showTip(j) {
    const pts = stepPoints();
    const p = pts.find((q) => q.j === j);
    focus = p ? j : -1;
    svg.querySelectorAll('.dl-mt__pt').forEach((el) => el.classList.remove('is-focus'));
    if (!p || !geo) { tip.hidden = true; onFocusStep?.(null); return; }
    const N = model.design.stages.x.length;
    const rows = model.describeStep ? model.describeStep(p) : null;
    tip.replaceChildren();
    const head = document.createElement('div'); head.className = 'dl-tip__head';
    head.textContent = `Stage ${N - j} from the top · step ${j} from the reboiler${model.design.feed?.index === j ? ' · feed' : ''}`;
    tip.appendChild(head);
    for (const [k, v] of rows ?? [['x', fmtc(p.x)], ['y', fmtc(p.y)], ['T', p.T != null ? `${(p.T - 273.15).toFixed(1)} °C` : '—']]) {
      const r = document.createElement('div'); r.className = 'dl-tip__row';
      const a = document.createElement('span'); a.textContent = k;
      const b = document.createElement('b'); b.textContent = v;
      r.append(a, b); tip.appendChild(r);
    }
    tip.hidden = false;
    const kd = (svg.getBoundingClientRect().width || geo.w) / geo.w;
    const px = geo.x(p.x) * kd, py = geo.y(p.y) * kd;
    const wr = wrap.clientWidth;
    const tw = tip.offsetWidth || 180;
    let left = px + 12;
    if (left + tw > wr - 4) left = px - tw - 12;
    tip.style.left = `${Math.max(4, left)}px`;
    tip.style.top = `${Math.max(4, py - 20)}px`;
    const el = [...svg.querySelectorAll('.dl-mt__design .dl-mt__pt')][j - 1];
    el?.classList.add('is-focus');
    onFocusStep?.(p);
  }
  svg.addEventListener('pointermove', (e) => {
    if (!geo) return;
    const r = svg.getBoundingClientRect();
    const kd = (r.width || geo.w) / geo.w;
    const px = (e.clientX - r.left) / kd, py = (e.clientY - r.top) / kd;
    let best = null, bd = 18 * 18;
    for (const p of stepPoints()) {
      const dx = geo.x(p.x) - px, dy = geo.y(p.y) - py, d2 = dx * dx + dy * dy;
      if (d2 < bd) { bd = d2; best = p; }
    }
    if (best) showTip(best.j); else if (focus >= 0 && document.activeElement !== svg) showTip(-1);
  });
  svg.addEventListener('pointerleave', () => { if (document.activeElement !== svg) showTip(-1); });
  svg.addEventListener('focus', () => { if (focus < 0) { const pts = stepPoints(); if (pts.length) showTip(pts[pts.length - 1].j); } });
  svg.addEventListener('blur', () => showTip(-1));
  svg.addEventListener('keydown', (e) => {
    const pts = stepPoints();
    if (!pts.length) return;
    const i = pts.findIndex((p) => p.j === focus);
    let n = null;
    if (e.key === 'ArrowRight' || e.key === 'ArrowUp') n = Math.min(pts.length - 1, i + 1);
    else if (e.key === 'ArrowLeft' || e.key === 'ArrowDown') n = Math.max(0, i < 0 ? pts.length - 1 : i - 1);
    else if (e.key === 'Home') n = 0;
    else if (e.key === 'End') n = pts.length - 1;
    else if (e.key === 'Escape') { showTip(-1); return; }
    if (n != null) { e.preventDefault(); showTip(pts[n].j); }
  });
  const unwatch = watchWidth(wrap, (w) => { width = w; render(); if (focus >= 0) showTip(focus); });
  return {
    el: wrap,
    update(m) { model = m; render(); if (focus >= 0) showTip(focus); },
    focusStep(j) { showTip(j); },
    destroy() { unwatch(); wrap.remove(); },
  };
}

// ------------------------------------------------------------------ T-x-y
/**
 * model = {
 *   species: [first, second], P,
 *   bubble: [[x, T], ...], dew: [[y, T], ...]      (x, y: mole fraction of the FIRST species; T in K)
 *   flat?: {xa, xo, T, y}                              heteroazeotrope: the three-phase line
 *   binodal?: {aq: [[x, T]], org: [[x, T]], outliers: [[x, T]]}
 *   tie?: {T, xa, xo, z, label}                        decanter tie line with the feed point
 *   azeotrope?: {x, T, label}
 *   stages?: [{x, y, T, n}]                            stage liquids and vapours (first species)
 *   curves?: [{pts: [[x, T]], cls}]                  extra curves (e.g. the single-liquid bubble curve)
 *   stageLabels?: [bottom, top], Trange?: [lo, hi] (K), title
 * }
 */
export function txyChart(container) {
  const wrap = document.createElement('div');
  wrap.className = 'dl-txy';
  const svg = s('svg', { class: 'dl-svg', role: 'img' });
  wrap.appendChild(svg);
  container.appendChild(wrap);
  let model = null, width = 0;
  function render() {
    if (!model) return;
    const pw = Math.max(280, width || wrap.clientWidth || 380);
    const k = chartScale(wrap, pw);
    const w = pw / k;
    const m = { l: 56, r: 12, t: 10, b: 46 };
    const W = w - m.l - m.r;
    const H = isPresent(wrap) ? presentPlotH(wrap, Math.round(W * 0.78), k, m) : Math.min(Math.round(W * 0.78), 420);
    svg.setAttribute('viewBox', `0 0 ${w} ${H + m.t + m.b}`);
    svg.setAttribute('width', pw); svg.setAttribute('height', (H + m.t + m.b) * k);
    svg.replaceChildren();
    const C = (K) => K - 273.15;
    const Ts = [...model.bubble.map((p) => p[1]), ...model.dew.map((p) => p[1]), ...(model.binodal?.aq ?? []).map((p) => p[1])];
    let [t0, t1] = model.Trange ?? [Math.min(...Ts), Math.max(...Ts)];
    t0 = C(t0); t1 = C(t1);
    const pad = (t1 - t0) * 0.04;
    t0 = Math.floor((t0 - pad) / 5) * 5; t1 = Math.ceil((t1 + pad) / 5) * 5;
    const x = scale(0, 1, m.l, m.l + W), y = scale(t0, t1, m.t + H, m.t);
    const clipId = `dl-clipt-${Math.random().toString(36).slice(2, 8)}`;
    svg.appendChild(s('defs', {}, s('clipPath', { id: clipId }, s('rect', { x: m.l, y: m.t, width: W, height: H }))));
    drawAxes(svg, { x, y, W, H, m, xTicks: ticks(0, 1, W < 330 ? 4 : 5), yTicks: ticks(t0, t1, 6), xFmt: (v) => tickLabel(v), yFmt: (v) => tickLabel(v),
      xLabel: `x, y: mole fraction ${model.species[0]}`, yLabel: `T (°C) at ${(model.P / 1000).toFixed(1)} kPa` });
    const plot = s('g', { 'clip-path': `url(#${clipId})` });
    const annot = s('g');
    const X0 = m.l + 3, X1 = m.l + W - 3;
    svg.append(plot, annot);
    const P = (pts) => pathOf(pts.map(([a, T]) => [a, C(T)]), x, y);
    // two-liquid region (below the heteroazeotrope temperature)
    if (model.binodal) {
      const aq = model.binodal.aq, org = model.binodal.org;
      const poly = [...aq, ...[...org].reverse()];
      plot.appendChild(s('path', { d: `${P(poly)}Z`, class: 'dl-txy__lle' }));
      plot.appendChild(s('path', { d: P(aq), class: 'dl-txy__binodal' }));
      plot.appendChild(s('path', { d: P(org), class: 'dl-txy__binodal' }));
      for (const [a, T] of model.binodal.outliers ?? []) plot.appendChild(markerAt('ring', x(a), y(C(T)), 'dl-txy__outlier', 2.6));
      const mid = aq[Math.floor(aq.length * 0.35)];
      if (mid) annot.appendChild(label(x((mid[0] + org[Math.floor(org.length * 0.35)][0]) / 2), y(C(mid[1])), 'two liquids (L₁ + L₂)', { anchor: 'middle', x0: X0, x1: X1, cls: 'dl-svg__annot dl-svg__annot--muted' }));
    }
    for (const c of model.curves ?? []) plot.appendChild(s('path', { d: P(c.pts), class: c.cls }));
    plot.appendChild(s('path', { d: P(model.bubble), class: 'dl-txy__bubble' }));
    plot.appendChild(s('path', { d: P(model.dew), class: 'dl-txy__dew' }));
    // region labels
    const vT = Math.max(...model.dew.map((p) => p[1]));
    annot.appendChild(label(x(0.5), y(C(vT)) + 2 < m.t + 14 ? m.t + 14 : y(C(vT)) - 4, 'vapour', { anchor: 'middle', x0: X0, x1: X1, cls: 'dl-svg__annot dl-svg__annot--muted' }));
    if (model.flat) {
      const f = model.flat;
      plot.appendChild(s('path', { d: P([[f.xa, f.T], [f.xo, f.T]]), class: 'dl-txy__flat' }));
      for (const [a, cls] of [[f.xa, 'dl-txy__pt'], [f.xo, 'dl-txy__pt'], [f.y, 'dl-txy__pt dl-txy__pt--v']]) plot.appendChild(markerAt(a === f.y ? 'diamond' : 'circle', x(a), y(C(f.T)), cls, 3.2));
      annot.appendChild(label(x(f.y), y(C(f.T)) + 28, `heteroazeotrope ${C(f.T).toFixed(1)} °C, y = ${f.y.toFixed(3)}`, { anchor: 'middle', x0: X0, x1: X1, cls: 'dl-svg__annot dl-svg__annot--bad' }));
      annot.appendChild(label(x(f.xa) + 2, y(C(f.T)) + 14, `L₁ ${f.xa.toFixed(3)}`, { x0: X0, x1: X1 }));
      annot.appendChild(label(x(f.xo) + 4, y(C(f.T)) + 14, `L₂ ${f.xo.toFixed(3)}`, { x0: X0, x1: X1 }));
    }
    if (model.azeotrope) {
      const a = model.azeotrope;
      plot.appendChild(markerAt('ring', x(a.x), y(C(a.T)), 'dl-mt__az', 3.4));
      annot.appendChild(label(x(a.x) - 8, y(C(a.T)) + 16, a.label, { anchor: 'end', x0: X0, x1: X1, cls: 'dl-svg__annot dl-svg__annot--bad' }));
    }
    if (model.tie) {
      const t = model.tie;
      plot.appendChild(s('path', { d: P([[t.xa, t.T], [t.xo, t.T]]), class: 'dl-txy__tie' }));
      plot.appendChild(markerAt('circle', x(t.xa), y(C(t.T)), 'dl-txy__pt', 3.4));
      plot.appendChild(markerAt('circle', x(t.xo), y(C(t.T)), 'dl-txy__pt', 3.4));
      if (t.z != null) plot.appendChild(markerAt('square', x(t.z), y(C(t.T)), 'dl-mt__spec', 3.4));
      annot.appendChild(label(x(t.xo) + 6, y(C(t.T)) - 6, t.label ?? `${C(t.T).toFixed(1)} °C`, { x0: X0, x1: X1 }));
      if (t.z != null) annot.appendChild(label(x(t.z), y(C(t.T)) + 15, `feed z ${t.z.toFixed(3)}`, { anchor: 'middle', x0: X0, x1: X1 }));
    }
    if (model.stages?.length) {
      const g = s('g', { class: 'dl-txy__stages' });
      for (const st of model.stages) {
        g.appendChild(s('path', { d: P([[st.x, st.T], [st.y, st.T]]), class: 'dl-txy__stageline' }));
        g.appendChild(markerAt('circle', x(st.x), y(C(st.T)), 'dl-txy__sx', 2.6));
        g.appendChild(markerAt('diamond', x(st.y), y(C(st.T)), 'dl-txy__sy', 2.6));
      }
      plot.appendChild(g);
      const top = model.stages[model.stages.length - 1], bot = model.stages[0];
      annot.appendChild(label(x(bot.y) + 7, y(C(bot.T)) + 4, model.stageLabels?.[0] ?? 'reboiler', { x0: X0, x1: X1 }));
      annot.appendChild(label(x(top.y) + 7, y(C(top.T)) + 4, model.stageLabels?.[1] ?? 'top stage', { x0: X0, x1: X1 }));
    }
    svg.setAttribute('aria-label', model.title ?? 'T-x-y diagram');
  }
  const unwatch = watchWidth(wrap, (w) => { width = w; render(); });
  return { el: wrap, update(m) { model = m; render(); }, destroy() { unwatch(); wrap.remove(); } };
}

/** Compact composition: 3 significant figures, exponent below 1e-3. */
export function fmtc(v) {
  if (v == null || !Number.isFinite(v)) return '—';
  const a = Math.abs(v);
  if (a !== 0 && a < 1e-3) return sci(v, 2);
  if (a >= 0.99995 && a < 1) return v.toFixed(5);
  if (a >= 0.9995 && a < 1) return v.toFixed(4);
  return Number(v.toPrecision(3)).toString();
}
