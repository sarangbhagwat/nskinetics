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
//
// Type scale: all chart text has ONE size, at least 12 px in a side panel,
// 13 px from 440 px and 14 px from 640 px of chart width, or the `minFont`
// the lab asks for (14 px in the large view, 16 px and more in "Present"
// mode). Margins, marker sizes and label spacing follow from that size
// (chartMetrics), so labels never overlap at any scale.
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

/** A dash pattern scaled with the text and line size (null stays solid). */
const scaleDash = (dash, k) => (dash && k !== 1 ? dash.split(' ').map((v) => +(Number(v) * k).toFixed(1)).join(' ') : dash);
const DASHES = { main: null, plant: '5 4', pin0: '1.5 3.5', pin1: '9 3 2 3', pin2: '12 4' };

/** Chart text size (px) for a chart `width` px wide, never below `minFont`. */
export const chartFont = (width, minFont = 12) => Math.max(minFont, width >= 640 ? 14 : width >= 440 ? 13 : 12);
/**
 * Everything that follows from the text size `fs`: the line pitch that keeps
 * two rows of text apart, the height of the spike markers, and the margins
 * above (axis title, one row of marker labels, the spike markers) and below
 * (tick labels, axis title) the plot.
 */
export function chartMetrics(fs) {
  const lh = Math.ceil(fs * 1.35);
  const tri = Math.round(fs * 0.5) + 1;
  const desc = Math.ceil(fs * 0.25), asc = Math.ceil(fs * 1.08);
  return { fs, lh, tri, desc, asc, top: asc + lh + desc + 4 + tri, bottom: 2 + asc + lh + desc + 1 };
}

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
export function createLineChart({ height: height0 = 230, label, onSeek, onHover, onToggle } = {}) {
  let height = height0, minFont = 12, lineWidth = 2, minPlot = 0;
  let m = chartMetrics(12);
  const M = { r: 50 };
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
  // the plot has its own box: the lab may lay the legend out beside it ("Present" mode)
  const plot = h('div', { class: 'lab-chart__plot' }, svg);
  const el = h('div', { class: 'lab-chart' }, plot, legend);

  let model = null, width = 0, playT = null, cursorT = null;
  let x0 = 40, x1 = 100, y0 = height - m.bottom, y1 = m.top, ys = { min: 0, max: 1, ticks: [0, 1], step: 1 };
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
    ys = niceScale(lo, hi, clamp(Math.round((y0 - y1) / (2.4 * m.lh)), 2, 6));
    // room for the widest tick label
    const longest = Math.max(...ys.ticks.map((v) => tickText(v, ys.step).length));
    x0 = Math.max(Math.ceil(2.4 * m.fs), Math.ceil(0.6 * m.fs * (longest + 1)) + 3);
  }

  function draw() {
    if (!model || width < 60) return;
    // type scale and geometry
    const fs = chartFont(width, minFont);
    m = chartMetrics(fs);
    const H = Math.max(height, minPlot + m.top + m.bottom);
    svg.setAttribute('width', width);
    svg.setAttribute('height', H);
    svg.setAttribute('viewBox', `0 0 ${width} ${H}`);
    svg.style.setProperty('--lab-fs', `${fs}px`);
    svg.style.setProperty('--lab-lw', `${lineWidth}px`);
    const longestEnd = Math.max(3, ...model.series.map((se) => String(se.short ?? se.label).length));
    M.r = 16 + Math.ceil(0.62 * fs * longestEnd) + 2;
    x1 = width - M.r;
    y1 = m.top; y0 = H - m.bottom;
    svg.dataset.font = String(fs);                 // read by the layout checks
    svg.dataset.plotHeight = String(y0 - y1);
    scaleY();
    const k = fs / 12;
    const est = (text) => Math.ceil(0.6 * fs * String(text).length) + 2;   // generous width of a label
    // grid and axes
    clear(gGrid);
    for (const v of ys.ticks) {
      const y = Y(v);
      gGrid.append(s('line', { x1: x0, x2: x1, y1: y, y2: y, class: v === 0 ? 'lab-chart__zero' : 'lab-chart__gridline' }),
        s('text', { x: x0 - 0.6 * fs, y: y + 0.35 * fs, 'text-anchor': 'end', class: 'lab-chart__tick', text: tickText(v, ys.step) }));
    }
    const xs = niceScale(0, model.xMax, clamp(Math.floor((x1 - x0) / (5.5 * fs)), 2, 8));
    const yTick = y0 + 2 + m.asc;
    for (const v of xs.ticks) {
      if (v > model.xMax + 1e-9) continue;
      gGrid.append(s('line', { x1: X(v), x2: X(v), y1: y0, y2: y0 + 4, class: 'lab-chart__axis' }),
        s('text', { x: X(v), y: yTick, 'text-anchor': 'middle', class: 'lab-chart__tick', text: tickText(v, xs.step) }));
    }
    // rows above the plot: axis title, marker labels, spike markers
    const yMark = y1 - m.tri - 4 - m.desc;
    gGrid.append(s('line', { x1: x0, x2: x1, y1: y0, y2: y0, class: 'lab-chart__axis' }),
      s('text', { x: (x0 + x1) / 2, y: yTick + m.lh, 'text-anchor': 'middle', class: 'lab-chart__label', text: 'Time (h)' }),
      s('text', { x: 4, y: yMark - m.lh, class: 'lab-chart__label', text: model.yUnits ? `${model.yLabel} (${model.yUnits})` : model.yLabel }));
    // after harvest
    clear(gShade);
    if (isNum(model.shadeFrom) && model.shadeFrom < model.xMax - 1e-6) {
      gShade.append(s('rect', { x: X(model.shadeFrom), y: y1, width: x1 - X(model.shadeFrom), height: y0 - y1, class: 'lab-chart__after' }));
      if (x1 - X(model.shadeFrom) > est('after harvest') + 8) {
        gShade.append(s('text', { x: x1 - 4, y: y1 + m.asc + 1, 'text-anchor': 'end', class: 'lab-chart__marktext', text: 'after harvest' }));
      }
    }
    // markers: one row of labels, each placed where it collides with nothing
    clear(gMarks);
    const mk = model.markers ?? {};
    const shownSpikes = (mk.spikes ?? []).filter((t) => t <= model.xMax + 1e-9);
    const half = m.tri * 0.5;
    for (const t of shownSpikes) {
      gMarks.append(s('path', { d: `M${X(t) - half} ${y1 - 2 - m.tri}h${m.tri}l${-half} ${m.tri}z`, class: 'lab-chart__spike' },
        s('title', { text: `Sugar spike at ${fix(t, 1)} h` })));
    }
    const taken = [];
    const place = (x, text, prefer, gap = 4) => {
      const w = est(text);
      for (const anchor of prefer) {
        const a = anchor === 'start' ? x + gap : x - gap - w;
        if (a < 2 || a + w > width - 2 || taken.some(([p, q]) => a < q + 6 && a + w > p - 6)) continue;
        taken.push([a, a + w]);
        gMarks.append(s('text', { x: anchor === 'start' ? x + gap : x - gap, y: yMark, 'text-anchor': anchor, class: 'lab-chart__marktext', text }));
        return true;
      }
      return false;
    };
    const markLine = (t, text, cls, prefer) => {
      if (!isNum(t) || t > model.xMax + 1e-9 || t < 0) return;
      const x = X(t);
      gMarks.append(s('line', { x1: x, x2: x, y1: yMark + m.desc + 1, y2: y0, class: `lab-chart__mark ${cls}` }));
      place(x, text, prefer);
    };
    markLine(mk.tau, 'harvest τ', 'lab-chart__mark--tau', ['start', 'end']);
    markLine(mk.aerationEnd, 'air off', 'lab-chart__mark--air', ['start', 'end']);
    if (shownSpikes.length) {
      // "spikes" beside the row of markers when there is room (each marker also has a tooltip)
      const first = X(shownSpikes[0]), last = X(shownSpikes[shownSpikes.length - 1]);
      if (first - half - 3 - est('spikes') >= x0) place(first - half, 'spikes', ['end'], 3);
      else place(last + half, 'spikes', ['start'], 3);
    }
    // reference lines
    for (const ln of model.lines ?? []) {
      if (!isNum(ln.value)) continue;
      gMarks.append(s('line', { x1: x0, x2: x1, y1: Y(ln.value), y2: Y(ln.value), class: 'lab-chart__ref' }),
        s('text', { x: x0 + 4, y: Y(ln.value) - m.desc - 1, class: 'lab-chart__marktext', text: ln.label }));
    }
    // lines: pins and plant first, the current run on top
    clear(gLines);
    const order = [...model.runs].sort((a, b) => (a.kind === 'main') - (b.kind === 'main'));
    for (const r of order) {
      for (const se of visible()) {
        const d = pathOf(r.run, se.key);
        if (!d) continue;
        gLines.append(s('path', { d, class: `lab-chart__line lab-chart__line--${r.kind}`, style: { stroke: se.color },
          'stroke-dasharray': scaleDash(se.dash ?? dashOf(r), k) }));
      }
    }
    // end-of-line labels of the current run: one text line apart at least, each
    // tied to the end of its curve by a leader; left out (the legend below names
    // every series) when the plot is too short to hold them all
    clear(gEnds);
    const main = model.runs.find((r) => r.kind === 'main');
    if (main) {
      const ends = [];
      const lo = y1 + m.lh / 2 - 4, hi = y0 - m.lh / 2 + 2;
      for (const se of visible()) {
        const v = interp(main.run, se.key, Math.min(model.xMax, main.run.t[main.run.t.length - 1]));
        if (isNum(v)) { const y = clamp(Y(v), y1, y0); ends.push({ se, at: y, y: clamp(y, lo, hi) }); }
      }
      if (ends.length && (ends.length - 1) * m.lh <= hi - lo + 0.5) {
        ends.sort((a, b) => a.at - b.at);
        for (let i = 1; i < ends.length; i += 1) if (ends[i].y - ends[i - 1].y < m.lh) ends[i].y = ends[i - 1].y + m.lh;
        for (let i = ends.length - 1; i >= 0; i -= 1) {
          const cap = i === ends.length - 1 ? hi : ends[i + 1].y - m.lh;
          if (ends[i].y > cap) ends[i].y = cap;
        }
        for (const e of ends) {
          gEnds.append(s('path', { d: `M${x1 + 2} ${e.at.toFixed(1)}L${x1 + 10} ${e.y.toFixed(1)}h3`, class: 'lab-chart__endtick', style: { stroke: e.se.color } }),
            s('text', { x: x1 + 16, y: e.y + 0.35 * fs, class: 'lab-chart__endtext', text: e.se.short ?? e.se.label }));
        }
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
    const kn = Math.round(5 * m.fs / 12);
    playKnob.setAttribute('d', `M${x - kn} ${y0 + 1}h${2 * kn}v${kn}l${-kn} ${kn}${-kn} ${-kn}z`);
  }
  function placeCursor() {
    const show = model && isNum(cursorT);
    gCur.toggleAttribute('hidden', !show);
    if (!show) return;
    const x = X(clamp(cursorT, 0, model.xMax));
    curLine.setAttribute('x1', x); curLine.setAttribute('x2', x);
    curLine.setAttribute('y1', y1); curLine.setAttribute('y2', y0);
    curText.textContent = `${fix(cursorT, 1)} h`;
    const right = x > x1 - 4 * m.fs;
    curText.setAttribute('x', right ? x - 5 : x + 5);
    curText.setAttribute('text-anchor', right ? 'end' : 'start');
    curText.setAttribute('y', y0 - m.desc - 2);
    clear(gDots);
    const main = model.runs.find((r) => r.kind === 'main');
    if (!main) return;
    for (const se of visible()) {
      const v = interp(main.run, se.key, cursorT);
      if (isNum(v)) gDots.append(s('circle', { cx: x, cy: Y(v), r: 3.5 * m.fs / 12, class: 'lab-chart__dot', style: { fill: se.color } }));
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
  ro?.observe(plot);

  return {
    el, legend, plot,
    /**
     * Size of the chart: `height` of the drawing (px), the smallest text size
     * `minFont` (px), the `lineWidth` of the data lines (px) and, optionally,
     * a smallest height of the plot area itself (`minPlot`, px), which wins
     * over `height`.
     */
    setLayout(o = {}) {
      const next = { height: o.height ?? height, minFont: o.minFont ?? minFont, lineWidth: o.lineWidth ?? lineWidth, minPlot: o.minPlot ?? minPlot };
      if (next.height === height && next.minFont === minFont && next.lineWidth === lineWidth && next.minPlot === minPlot) return;
      ({ height, minFont, lineWidth, minPlot } = next);
      draw();
    },
    /** Geometry of the last drawing (tests and layout): {width, height, plotHeight, font}. */
    get metrics() { return { width, height: Math.max(height, minPlot + m.top + m.bottom), plotHeight: y0 - y1, font: m.fs }; },
    update(next) {
      const sameShape = model && next.runs.length === model.runs.length && next.series.length === model.series.length
        && next.series.every((se, i) => se.key === model.series[i].key && se.label === model.series[i].label)
        && next.runs.every((r, i) => r.id === model.runs[i].id && r.label === model.runs[i].label && r.kind === model.runs[i].kind)
        && [...(next.hidden ?? [])].join() === [...(model.hidden ?? [])].join() && next.yUnits === model.yUnits;
      model = next;
      if (!width) width = Math.floor(plot.getBoundingClientRect().width);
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
  let model = null, width = 0, minFont = 12;
  function draw() {
    if (!model || width < 80) return;
    const { rows, cols, values } = model;
    // same type scale as the line charts
    const fs = chartFont(width, minFont), m = chartMetrics(fs), k = fs / 12;
    svg.style.setProperty('--lab-fs', `${fs}px`);
    const rowChars = Math.max(...rows.map((rv) => fix(rv, 0).length));
    const M = { l: Math.ceil(0.6 * fs * (rowChars + 1)) + 6, r: 6, t: 6, b: m.bottom };
    const cw = (width - M.l - M.r) / cols.length;
    const ch = Math.max(1.7 * fs, Math.min(2.4 * fs, cw * 0.7));
    const height = M.t + M.b + ch * rows.length;
    svg.setAttribute('width', width); svg.setAttribute('height', height);
    svg.setAttribute('viewBox', `0 0 ${width} ${height}`);
    clear(svg);
    let lo = Infinity, hi = -Infinity, valChars = 1;
    values.forEach((row) => row.forEach((v) => { if (isNum(v)) { lo = Math.min(lo, v); hi = Math.max(hi, v); valChars = Math.max(valChars, model.format(v).length); } }));
    const valuesFit = cw >= 0.6 * fs * valChars + 8;
    const cx = (j) => M.l + cw * j, cy = (i) => M.t + ch * (rows.length - 1 - i);
    // The student's point sitting on a simulated cell must not cover that cell's number:
    // it moves to the cell's left edge when there is room, otherwise the number gives way.
    const pt = model.point;
    const snap = pt && Math.abs(pt.fi - Math.round(pt.fi)) < 0.3 && Math.abs(pt.fj - Math.round(pt.fj)) < 0.3
      ? { i: Math.round(pt.fi), j: Math.round(pt.fj) } : null;
    const aside = cw >= 0.6 * fs * valChars + 4 + 33 * k;
    rows.forEach((rv, i) => {
      svg.append(s('text', { x: M.l - 6, y: cy(i) + ch / 2 + 0.35 * fs, 'text-anchor': 'end', class: 'lab-chart__tick', text: fix(rv, 0) }));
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
        if (!ok) svg.append(s('path', { d: `M${cx(j) + cw / 2 - 3 * k} ${cy(i) + ch / 2 - 3 * k}l${6 * k} ${6 * k}m0 ${-6 * k}l${-6 * k} ${6 * k}`, class: 'lab-heat__x' }));
        else if (valuesFit && (aside || !(snap && snap.i === i && snap.j === j))) {
          svg.append(s('text', { x: cx(j) + cw / 2, y: cy(i) + ch / 2 + 0.35 * fs, 'text-anchor': 'middle',
            class: `lab-heat__val${f > 0.55 ? ' lab-heat__val--on' : ''}`, text: model.format(v) }));
        }
      });
    });
    const yTick = height - M.b + 2 + m.asc;
    cols.forEach((cv, j) => svg.append(s('text', { x: cx(j) + cw / 2, y: yTick, 'text-anchor': 'middle', class: 'lab-chart__tick', text: fix(cv, 0) })));
    svg.append(s('text', { x: M.l + (width - M.l - M.r) / 2, y: yTick + m.lh, 'text-anchor': 'middle', class: 'lab-chart__label', text: model.colLabel }));
    for (const c of model.corners ?? []) svg.append(s('rect', { x: cx(c.j) + 1, y: cy(c.i) + 1, width: cw - 2, height: ch - 2, rx: 2, class: 'lab-heat__corner' }));
    if (model.baseline) {
      const [bi, bj] = model.baseline;
      const d = 4.5 * k, x = cx(bj) + cw - d - 3, y = cy(bi) + d + 3;
      svg.append(s('path', { d: `M${x} ${y - d}l${d} ${d}${-d} ${d}${-d} ${-d}z`, class: 'lab-heat__base' }));
    }
    if (model.point) {
      const x = snap && aside ? cx(snap.j) + 10 * k : cx(model.point.fj) + cw / 2, y = cy(model.point.fi) + ch / 2;
      svg.append(s('circle', { cx: x, cy: y, r: 6.5 * k, class: 'lab-heat__point' }), s('circle', { cx: x, cy: y, r: 2 * k, class: 'lab-heat__pointdot' }));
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
    /** Smallest text size (px); see createLineChart().setLayout. */
    setLayout(o = {}) { if ((o.minFont ?? minFont) === minFont) return; minFont = o.minFont; draw(); },
    destroy() { ro?.disconnect(); },
  };
}
