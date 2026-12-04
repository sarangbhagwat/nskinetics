// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// The lab's own small SVG charts (the shell's src/ui/charts.js has no cheap
// playhead or seeking, which the batch playback needs 60 times a second).
//
//   createLineChart(opts)   time series of one or more runs, ONE y axis:
//                           labelled axes with units, markers for spikes /
//                           end of aeration / harvest, a hover crosshair, a
//                           playhead, click or drag to seek, keyboard access,
//                           and a legend that doubles as the value readout.
//   createHeatmap(opts)     a grid of cells (the feeding surface).
//
// Colours come from the theme tokens only (series tokens --c-*); a run is
// told apart by its dash pattern and a series also by its end-of-line label,
// so colour is never the only cue.
import { h, s, clear } from './dom.js';
import { fix, sig, DASH } from './fmt.js';
import { locate } from './playback.js';

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);
const clamp = (v, lo, hi) => Math.min(hi, Math.max(lo, v));

/** "Nice" axis ticks covering [lo, hi]: {ticks, min, max, step}. */
export function niceScale(lo, hi, count = 4) {
  if (!isNum(lo) || !isNum(hi)) return { ticks: [0, 1], min: 0, max: 1, step: 1 };
  if (hi - lo < 1e-12 * Math.max(1, Math.abs(hi))) { const pad = Math.abs(hi) > 0 ? Math.abs(hi) * 0.1 : 1; lo -= lo === 0 ? 0 : pad; hi += pad; }
  const raw = (hi - lo) / Math.max(1, count);
  const mag = 10 ** Math.floor(Math.log10(raw));
  const norm = raw / mag;
  const step = (norm <= 1 ? 1 : norm <= 2 ? 2 : norm <= 2.5 ? 2.5 : norm <= 5 ? 5 : 10) * mag;
  const min = Math.floor(lo / step + 1e-9) * step;
  const max = Math.ceil(hi / step - 1e-9) * step;
  const ticks = [];
  for (let v = min; v <= max + step * 1e-6; v += step) ticks.push(Math.abs(v) < step * 1e-9 ? 0 : Number(v.toPrecision(12)));
  return { ticks, min, max, step };
}
const tickText = (v, step) => {
  const d = Math.max(0, Math.min(6, -Math.floor(Math.log10(step) + 1e-9)));
  return fix(v, step >= 1 ? 0 : d + (String(step / 10 ** Math.floor(Math.log10(step))).length > 1 ? 1 : 0));
};
/** Value text for readouts: about three significant figures, no exponent. */
export function valueText(v, decimals) {
  if (!isNum(v)) return DASH;
  if (isNum(decimals)) return fix(v, decimals);
  const a = Math.abs(v);
  if (a === 0) return '0';
  if (a >= 100) return fix(v, 0);
  if (a >= 10) return fix(v, 1);
  if (a >= 1) return fix(v, 2);
  return a < 0.0005 ? (v < 0 ? '>−0.001' : '<0.001') : fix(v, 3);
}

const interp = (run, key, time) => {
  const y = run.series?.[key];
  if (!y || !run.t?.length) return null;
  const last = run.t[run.t.length - 1];
  if (time > last + 1e-9) return null;
  const { i, f } = locate(run.t, time);
  const a = y[i];
  if (f === 0 || i + 1 >= y.length || !isNum(y[i + 1])) return isNum(a) ? a : null;
  return isNum(a) ? a + f * (y[i + 1] - a) : null;
};

const DASHES = { main: null, plant: '5 4', pin0: '1.5 3.5', pin1: '9 3 2 3', pin2: '12 4' };

/**
 * @param {object} o
 * @param {number} [o.height=210]
 * @param {string} o.label            accessible name of the chart
 * @param {(t: number) => void} [o.onSeek]     click, drag or Enter on the plot
 * @param {(t: number|null) => void} [o.onHover]
 * @param {(key: string) => void} [o.onToggle]  a legend entry was pressed
 * @returns {{el, legend, update(model), setPlayhead(t), setCursor(t), destroy()}}
 *
 * model = {
 *   xMax, yUnits, yLabel, yFloor?: number|'auto' (default 0), yMinSpan?: number,
 *   series: [{key, label, short, color, decimals?, dash?}],
 *   runs:   [{id, label, kind: 'main'|'plant'|'pin', slot?, run: {t, series}}],
 *   hidden: Set<key>, markers: {spikes: number[], aerationEnd, tau}, shadeFrom?: number,
 *   lines?: [{value, label}]            horizontal reference lines (e.g. a theoretical yield)
 * }
 */
export function createLineChart({ height = 210, label, onSeek, onHover, onToggle } = {}) {
  const M = { l: 40, r: 50, t: 36, b: 30 };
  const svg = s('svg', { class: 'lab-chart__svg', role: 'img', 'aria-label': label, tabindex: 0, height });
  const gGrid = s('g', { class: 'lab-chart__grid' });
  const gShade = s('g');
  const gMarks = s('g', { class: 'lab-chart__marks' });
  const gLines = s('g', { class: 'lab-chart__lines' });
  const gEnds = s('g', { class: 'lab-chart__ends' });
  const playLine = s('line', { class: 'lab-chart__play' });
  const playKnob = s('path', { class: 'lab-chart__playknob' });
  const gPlay = s('g', { hidden: true }, playLine, playKnob);
  const curLine = s('line', { class: 'lab-chart__cursor' });
  const curText = s('text', { class: 'lab-chart__curtext' });
  const gDots = s('g');
  const gCur = s('g', { hidden: true }, curLine, gDots, curText);
  const hit = s('rect', { class: 'lab-chart__hit', fill: 'transparent' });
  svg.append(gGrid, gShade, gMarks, gLines, gEnds, gPlay, gCur, hit);
  const legend = h('div', { class: 'lab-legend' });
  const el = h('div', { class: 'lab-chart' }, svg, legend);

  let model = null, width = 0, playT = null, cursorT = null;
  let x0 = M.l, x1 = 100, y0 = height - M.b, y1 = M.t, ys = { min: 0, max: 1, ticks: [0, 1], step: 1 };
  let valueCells = [];   // [{node, run, key, decimals}]
  let timeCell = null;
  const X = (t) => x0 + (x1 - x0) * (t / (model?.xMax || 1));
  const Y = (v) => y0 + (y1 - y0) * ((v - ys.min) / (ys.max - ys.min || 1));
  const visible = () => model.series.filter((se) => !model.hidden?.has(se.key));
  const dashOf = (r) => (r.kind === 'pin' ? DASHES[`pin${(r.slot ?? 0) % 3}`] : DASHES[r.kind] ?? null);

  function pathOf(run, key) {
    const t = run.t, y = run.series?.[key];
    if (!y || !t?.length) return '';
    const xMax = model.xMax;
    let d = '', pen = false;
    // at most ~2 points per pixel
    const stride = Math.max(1, Math.floor(t.length / Math.max(200, 2 * (x1 - x0))));
    for (let i = 0; i < t.length; i += 1) {
      if (t[i] > xMax + 1e-9) {
        // close the line exactly on the right edge
        if (pen && i > 0 && isNum(y[i]) && isNum(y[i - 1])) {
          const f = (xMax - t[i - 1]) / (t[i] - t[i - 1]);
          if (f > 0) d += `L${x1.toFixed(1)} ${Y(y[i - 1] + f * (y[i] - y[i - 1])).toFixed(1)}`;
        }
        break;
      }
      if (i % stride && i !== t.length - 1 && !(t[i + 1] > xMax)) continue;
      if (!isNum(y[i])) { pen = false; continue; }
      d += `${pen ? 'L' : 'M'}${X(t[i]).toFixed(1)} ${Y(y[i]).toFixed(1)}`;
      pen = true;
    }
    return d;
  }

  function scaleY() {
    let lo = Infinity, hi = -Infinity;
    for (const r of model.runs) {
      const t = r.run.t;
      if (!t?.length) continue;
      const { i: iEnd } = locate(t, model.xMax);
      const n = Math.min(t.length - 1, iEnd + 1);
      for (const se of visible()) {
        const y = r.run.series?.[se.key];
        if (!y) continue;
        for (let i = 0; i <= n; i += 1) { const v = y[i]; if (isNum(v)) { if (v < lo) lo = v; if (v > hi) hi = v; } }
      }
    }
    for (const ln of model.lines ?? []) { if (isNum(ln.value)) { lo = Math.min(lo, ln.value); hi = Math.max(hi, ln.value); } }
    if (!isNum(lo)) { lo = 0; hi = 1; }
    if (model.yFloor !== 'auto') { lo = Math.min(lo, model.yFloor ?? 0); if (hi <= lo) hi = lo + 1; }
    if (isNum(model.yMinSpan) && hi - lo < model.yMinSpan) { const mid = (hi + lo) / 2; lo = mid - model.yMinSpan / 2; hi = mid + model.yMinSpan / 2; }
    ys = niceScale(lo, hi, height < 170 ? 3 : 4);
    // room for the widest tick label
    const longest = Math.max(...ys.ticks.map((v) => tickText(v, ys.step).length));
    x0 = Math.max(M.l, 10 + 6.1 * longest);
  }

  function draw() {
    if (!model || width < 60) return;
    svg.setAttribute('width', width);
    svg.setAttribute('viewBox', `0 0 ${width} ${height}`);
    x1 = width - M.r;
    scaleY();
    // grid and axes
    clear(gGrid);
    for (const v of ys.ticks) {
      const y = Y(v);
      gGrid.append(s('line', { x1: x0, x2: x1, y1: y, y2: y, class: v === 0 ? 'lab-chart__zero' : 'lab-chart__gridline' }),
        s('text', { x: x0 - 6, y: y + 3.5, 'text-anchor': 'end', class: 'lab-chart__tick', text: tickText(v, ys.step) }));
    }
    const xs = niceScale(0, model.xMax, width < 420 ? 4 : 7);
    for (const v of xs.ticks) {
      if (v > model.xMax + 1e-9) continue;
      gGrid.append(s('line', { x1: X(v), x2: X(v), y1: y0, y2: y0 + 4, class: 'lab-chart__axis' }),
        s('text', { x: X(v), y: y0 + 15, 'text-anchor': 'middle', class: 'lab-chart__tick', text: tickText(v, xs.step) }));
    }
    gGrid.append(s('line', { x1: x0, x2: x1, y1: y0, y2: y0, class: 'lab-chart__axis' }),
      s('text', { x: (x0 + x1) / 2, y: height - 3, 'text-anchor': 'middle', class: 'lab-chart__label', text: 'Time (h)' }),
      s('text', { x: 4, y: 11, class: 'lab-chart__label', text: model.yUnits ? `${model.yLabel} (${model.yUnits})` : model.yLabel }));
    // after harvest
    clear(gShade);
    if (isNum(model.shadeFrom) && model.shadeFrom < model.xMax - 1e-6) {
      gShade.append(s('rect', { x: X(model.shadeFrom), y: y1, width: x1 - X(model.shadeFrom), height: y0 - y1, class: 'lab-chart__after' }),
        s('text', { x: x1 - 4, y: y1 + 12, 'text-anchor': 'end', class: 'lab-chart__marktext', text: 'after harvest' }));
    }
    // markers
    clear(gMarks);
    const mk = model.markers ?? {};
    for (const t of mk.spikes ?? []) {
      if (t > model.xMax) continue;
      gMarks.append(s('path', { d: `M${X(t) - 3.5} ${y1 - 7}h7l-3.5 6z`, class: 'lab-chart__spike' }));
    }
    const markLine = (t, text, cls, anchor) => {
      if (!isNum(t) || t > model.xMax + 1e-9 || t < 0) return;
      const x = X(t);
      gMarks.append(s('line', { x1: x, x2: x, y1: y1 - 2, y2: y0, class: `lab-chart__mark ${cls}` }),
        s('text', { x: anchor === 'end' ? x - 3 : x + 3, y: y1 - 10, 'text-anchor': anchor, class: 'lab-chart__marktext', text }));
    };
    const tauAtEdge = isNum(mk.tau) && X(mk.tau) > x1 - 30;
    markLine(mk.aerationEnd, 'air off', 'lab-chart__mark--air', isNum(mk.aerationEnd) && X(mk.aerationEnd) > x1 - 60 ? 'end' : 'start');
    markLine(mk.tau, 'harvest τ', 'lab-chart__mark--tau', tauAtEdge ? 'end' : 'start');
    if ((mk.spikes ?? []).length) {
      const first = mk.spikes[0];
      if (first <= model.xMax && X(first) - x0 > 44) gMarks.append(s('text', { x: X(first) - 7, y: y1 - 2, 'text-anchor': 'end', class: 'lab-chart__marktext', text: 'spikes' }));
    }
    // reference lines
    for (const ln of model.lines ?? []) {
      if (!isNum(ln.value)) continue;
      gMarks.append(s('line', { x1: x0, x2: x1, y1: Y(ln.value), y2: Y(ln.value), class: 'lab-chart__ref' }),
        s('text', { x: x0 + 4, y: Y(ln.value) - 3, class: 'lab-chart__marktext', text: ln.label }));
    }
    // lines: pins and plant first, the current run on top
    clear(gLines);
    const order = [...model.runs].sort((a, b) => (a.kind === 'main') - (b.kind === 'main'));
    for (const r of order) {
      for (const se of visible()) {
        const d = pathOf(r.run, se.key);
        if (!d) continue;
        gLines.append(s('path', { d, class: `lab-chart__line lab-chart__line--${r.kind}`, style: { stroke: se.color },
          'stroke-dasharray': se.dash ?? dashOf(r) }));
      }
    }
    // end-of-line labels of the current run
    clear(gEnds);
    const main = model.runs.find((r) => r.kind === 'main');
    if (main) {
      const ends = [];
      for (const se of visible()) {
        const v = interp(main.run, se.key, Math.min(model.xMax, main.run.t[main.run.t.length - 1]));
        if (isNum(v)) ends.push({ se, y: clamp(Y(v), y1 + 4, y0 - 2) });
      }
      ends.sort((a, b) => a.y - b.y);
      for (let k = 1; k < ends.length; k += 1) if (ends[k].y - ends[k - 1].y < 11) ends[k].y = ends[k - 1].y + 11;
      for (let k = ends.length - 1; k >= 0; k -= 1) {
        const cap = k === ends.length - 1 ? y0 + 2 : ends[k + 1].y - 11;
        if (ends[k].y > cap) ends[k].y = cap;
      }
      for (const e of ends) {
        gEnds.append(s('line', { x1: x1 + 2, x2: x1 + 8, y1: e.y, y2: e.y, class: 'lab-chart__endtick', style: { stroke: e.se.color } }),
          s('text', { x: x1 + 10, y: e.y + 3.5, class: 'lab-chart__endtext', text: e.se.short ?? e.se.label }));
      }
    }
    hit.setAttribute('x', x0); hit.setAttribute('y', 0);
    hit.setAttribute('width', Math.max(0, x1 - x0)); hit.setAttribute('height', y0 + 4);
    placePlay();
    placeCursor();
  }

  function buildLegend() {
    clear(legend);
    valueCells = [];
    if (!model) return;
    const runs = model.runs;
    legend.style.setProperty('--lab-runs', String(runs.length));
    legend.classList.toggle('lab-legend--many', runs.length > 3);
    const head = h('div', { class: 'lab-legend__row lab-legend__row--head' });
    timeCell = h('span', { class: 'lab-legend__time' });
    head.append(timeCell);
    for (const r of runs) {
      head.append(h('span', { class: 'lab-legend__run', title: r.label },
        s('svg', { width: 22, height: 8, 'aria-hidden': 'true', class: 'lab-legend__dash' },
          s('line', { x1: 1, x2: 21, y1: 4, y2: 4, 'stroke-dasharray': dashOf(r), class: `lab-chart__line lab-chart__line--${r.kind}` })),
        h('span', { text: r.short ?? r.label })));
    }
    legend.append(head);
    for (const se of model.series) {
      const off = model.hidden?.has(se.key);
      const name = [h('span', { class: 'lab-legend__swatch', style: { background: se.color } }), h('span', { class: 'lab-legend__name', text: se.label })];
      const row = h('div', { class: `lab-legend__row${off ? ' is-off' : ''}` },
        onToggle
          ? h('button', { type: 'button', class: 'lab-legend__toggle', 'aria-pressed': String(!off),
            title: off ? `Show ${se.label}` : `Hide ${se.label}`, onclick: () => onToggle(se.key) }, name)
          : h('span', { class: 'lab-legend__toggle' }, name));
      for (const r of runs) {
        const cell = h('span', { class: 'lab-legend__val' });
        valueCells.push({ node: cell, run: r.run, key: se.key, decimals: se.decimals });
        row.append(cell);
      }
      legend.append(row);
    }
    readout();
  }

  function readout() {
    if (!model || !timeCell) return;
    const t = cursorT ?? playT ?? model.markers?.tau ?? model.xMax;
    timeCell.textContent = `${model.yUnits || 'value'} at ${fix(t, 1)} h`;
    for (const c of valueCells) {
      const off = model.hidden?.has(c.key);
      c.node.textContent = off ? '' : valueText(interp(c.run, c.key, t), c.decimals);
    }
  }

  function placePlay() {
    const show = model && isNum(playT) && playT <= model.xMax + 1e-9;
    gPlay.toggleAttribute('hidden', !show);
    if (!show) return;
    const x = X(playT);
    playLine.setAttribute('x1', x); playLine.setAttribute('x2', x);
    playLine.setAttribute('y1', y1 - 2); playLine.setAttribute('y2', y0);
    playKnob.setAttribute('d', `M${x - 5} ${y0 + 1}h10v5l-5 5-5-5z`);
  }
  function placeCursor() {
    const show = model && isNum(cursorT);
    gCur.toggleAttribute('hidden', !show);
    if (!show) return;
    const x = X(clamp(cursorT, 0, model.xMax));
    curLine.setAttribute('x1', x); curLine.setAttribute('x2', x);
    curLine.setAttribute('y1', y1); curLine.setAttribute('y2', y0);
    curText.textContent = `${fix(cursorT, 1)} h`;
    const right = x > x1 - 40;
    curText.setAttribute('x', right ? x - 4 : x + 4);
    curText.setAttribute('text-anchor', right ? 'end' : 'start');
    curText.setAttribute('y', y0 - 4);
    clear(gDots);
    const main = model.runs.find((r) => r.kind === 'main');
    if (!main) return;
    for (const se of visible()) {
      const v = interp(main.run, se.key, cursorT);
      if (isNum(v)) gDots.append(s('circle', { cx: x, cy: Y(v), r: 3.5, class: 'lab-chart__dot', style: { fill: se.color } }));
    }
  }

  const timeAt = (clientX) => {
    const box = svg.getBoundingClientRect();
    return clamp(((clientX - box.left) - x0) / Math.max(1, x1 - x0), 0, 1) * model.xMax;
  };
  function setCursorLocal(t, notify = true) {
    cursorT = t;
    placeCursor();
    readout();
    if (notify) onHover?.(t);
  }
  let dragging = false;
  hit.addEventListener('pointermove', (e) => { if (!model) return; const t = timeAt(e.clientX); setCursorLocal(t); if (dragging) onSeek?.(t); });
  hit.addEventListener('pointerleave', () => { if (!dragging) setCursorLocal(null); });
  hit.addEventListener('pointerdown', (e) => {
    if (!model || e.button > 0) return;
    dragging = true;
    try { hit.setPointerCapture(e.pointerId); } catch { /* not capturable */ }
    onSeek?.(timeAt(e.clientX));
  });
  const endDrag = (e) => { if (!dragging) return; dragging = false; try { hit.releasePointerCapture(e.pointerId); } catch { /* fine */ } if (e.pointerType !== 'mouse') setCursorLocal(null); };
  hit.addEventListener('pointerup', endDrag);
  hit.addEventListener('pointercancel', endDrag);
  svg.addEventListener('keydown', (e) => {
    if (!model) return;
    const step = model.xMax * (e.shiftKey ? 0.05 : 0.01);
    const cur = cursorT ?? playT ?? model.xMax;
    let t = null;
    if (e.key === 'ArrowLeft') t = cur - step;
    else if (e.key === 'ArrowRight') t = cur + step;
    else if (e.key === 'Home') t = 0;
    else if (e.key === 'End') t = model.xMax;
    else if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); onSeek?.(clamp(cur, 0, model.xMax)); return; }
    else if (e.key === 'Escape' && cursorT !== null) { e.stopPropagation(); setCursorLocal(null); return; }
    if (t === null) return;
    e.preventDefault();
    setCursorLocal(clamp(t, 0, model.xMax));
  });
  svg.addEventListener('blur', () => { if (!dragging) setCursorLocal(null); });

  const ro = typeof ResizeObserver === 'function' ? new ResizeObserver((entries) => {
    const w = Math.floor(entries[0].contentRect.width);
    if (w > 0 && w !== width) { width = w; draw(); }
  }) : null;
  ro?.observe(el);

  return {
    el, legend,
    update(next) {
      const sameShape = model && next.runs.length === model.runs.length && next.series.length === model.series.length
        && next.series.every((se, i) => se.key === model.series[i].key && se.label === model.series[i].label)
        && next.runs.every((r, i) => r.id === model.runs[i].id && r.label === model.runs[i].label && r.kind === model.runs[i].kind)
        && [...(next.hidden ?? [])].join() === [...(model.hidden ?? [])].join() && next.yUnits === model.yUnits;
      model = next;
      if (!width) width = Math.floor(el.getBoundingClientRect().width);
      draw();
      if (sameShape) { valueCells.forEach((c, i) => { c.run = model.runs[i % model.runs.length].run; }); readout(); } else buildLegend();
    },
    setPlayhead(t) { playT = t; placePlay(); if (cursorT === null) readout(); },
    setCursor(t) { if (t === cursorT) return; cursorT = t; placeCursor(); readout(); },
    destroy() { ro?.disconnect(); },
  };
}

/**
 * Heat map of a grid: one sequential hue (the accent, light to dark), values
 * printed in the cells when they fit, hover/focus readout through `onCell`.
 *
 * @param {object} o
 * @param {string} o.label
 * @param {(cell: {i, j}|null) => void} [o.onCell]
 * @returns {{el, update(model)}}
 * model = { rows: number[] (y axis, drawn bottom to top), cols: number[], values: (number|null)[][],
 *           status?: string[][], rowLabel, colLabel, format(v), lowerIsBetter,
 *           point?: {fi, fj} (fractional indices), corners?: [{i, j}], baseline?: [i, j] }
 */
export function createHeatmap({ label, onCell } = {}) {
  const svg = s('svg', { class: 'lab-heat__svg', role: 'img', 'aria-label': label });
  const el = h('div', { class: 'lab-heat' }, svg);
  let model = null, width = 0;
  function draw() {
    if (!model || width < 80) return;
    const { rows, cols, values } = model;
    const M = { l: 44, r: 6, t: 6, b: 34 };
    const cw = (width - M.l - M.r) / cols.length;
    const ch = Math.max(18, Math.min(28, cw * 0.7));
    const height = M.t + M.b + ch * rows.length;
    svg.setAttribute('width', width); svg.setAttribute('height', height);
    svg.setAttribute('viewBox', `0 0 ${width} ${height}`);
    clear(svg);
    let lo = Infinity, hi = -Infinity;
    values.forEach((row) => row.forEach((v) => { if (isNum(v)) { lo = Math.min(lo, v); hi = Math.max(hi, v); } }));
    const cx = (j) => M.l + cw * j, cy = (i) => M.t + ch * (rows.length - 1 - i);
    // The student's point sitting on a simulated cell must not cover that cell's number:
    // it moves to the cell's left edge when there is room, otherwise the number gives way.
    const pt = model.point;
    const snap = pt && Math.abs(pt.fi - Math.round(pt.fi)) < 0.3 && Math.abs(pt.fj - Math.round(pt.fj)) < 0.3
      ? { i: Math.round(pt.fi), j: Math.round(pt.fj) } : null;
    const aside = cw >= 56;
    rows.forEach((rv, i) => {
      svg.append(s('text', { x: M.l - 6, y: cy(i) + ch / 2 + 3.5, 'text-anchor': 'end', class: 'lab-chart__tick', text: fix(rv, 0) }));
      cols.forEach((cv, j) => {
        const v = values[i]?.[j];
        const ok = isNum(v) && (model.status?.[i]?.[j] ?? 'ok') === 'ok';
        // dark = better
        let f = ok && hi > lo ? (v - lo) / (hi - lo) : 0.5;
        if (model.lowerIsBetter) f = 1 - f;
        const pctMix = Math.round(12 + 70 * f);
        const cell = s('rect', { x: cx(j) + 1, y: cy(i) + 1, width: Math.max(1, cw - 2), height: ch - 2, rx: 2, tabindex: 0,
          class: ok ? 'lab-heat__cell' : 'lab-heat__cell lab-heat__cell--none',
          style: ok ? { fill: `color-mix(in oklab, var(--accent) ${pctMix}%, var(--surface))` } : null,
          'aria-label': `${model.rowLabel} ${fix(rv, 0)}, ${model.colLabel} ${fix(cv, 0)}: ${ok ? model.format(v) : 'no result'}` });
        const enter = () => onCell?.({ i, j });
        cell.addEventListener('pointerenter', enter);
        cell.addEventListener('focus', enter);
        cell.addEventListener('pointerleave', () => onCell?.(null));
        cell.addEventListener('blur', () => onCell?.(null));
        svg.append(cell);
        if (!ok) svg.append(s('path', { d: `M${cx(j) + cw / 2 - 3} ${cy(i) + ch / 2 - 3}l6 6m0-6l-6 6`, class: 'lab-heat__x' }));
        else if (cw >= 38 && (aside || !(snap && snap.i === i && snap.j === j))) {
          svg.append(s('text', { x: cx(j) + cw / 2, y: cy(i) + ch / 2 + 3.5, 'text-anchor': 'middle',
            class: `lab-heat__val${f > 0.55 ? ' lab-heat__val--on' : ''}`, text: model.format(v) }));
        }
      });
    });
    cols.forEach((cv, j) => svg.append(s('text', { x: cx(j) + cw / 2, y: height - M.b + 13, 'text-anchor': 'middle', class: 'lab-chart__tick', text: fix(cv, 0) })));
    svg.append(s('text', { x: M.l + (width - M.l - M.r) / 2, y: height - 4, 'text-anchor': 'middle', class: 'lab-chart__label', text: model.colLabel }));
    for (const c of model.corners ?? []) svg.append(s('rect', { x: cx(c.j) + 1, y: cy(c.i) + 1, width: cw - 2, height: ch - 2, rx: 2, class: 'lab-heat__corner' }));
    if (model.baseline) {
      const [bi, bj] = model.baseline;
      const x = cx(bj) + cw - 8, y = cy(bi) + 8;
      svg.append(s('path', { d: `M${x} ${y - 4.5}l4.5 4.5-4.5 4.5-4.5-4.5z`, class: 'lab-heat__base' }));
    }
    if (model.point) {
      const x = snap && aside ? cx(snap.j) + 10 : cx(model.point.fj) + cw / 2, y = cy(model.point.fi) + ch / 2;
      svg.append(s('circle', { cx: x, cy: y, r: 6.5, class: 'lab-heat__point' }), s('circle', { cx: x, cy: y, r: 2, class: 'lab-heat__pointdot' }));
    }
  }
  const ro = typeof ResizeObserver === 'function' ? new ResizeObserver((entries) => {
    const w = Math.floor(entries[0].contentRect.width);
    if (w > 0 && w !== width) { width = w; draw(); }
  }) : null;
  ro?.observe(el);
  return {
    el,
    update(next) { model = next; if (!width) width = Math.floor(el.getBoundingClientRect().width); draw(); },
    destroy() { ro?.disconnect(); },
  };
}
