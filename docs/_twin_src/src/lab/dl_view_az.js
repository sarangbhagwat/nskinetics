// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Distillation lab, Azeotrope tab: why the ethanol rectifier stops short of
// the azeotrope and hands over to the molecular sieves. Everything is read
// from the data or computed live (alpha along x, the stages needed as the
// distillate spec approaches the azeotrope).

import { lineChart } from '../ui/charts.js';
import { mccabeChart, legendList, s as svgEl, scale, miniHeight } from './dl_svg.js';
import { h, button, note, comp, wt, sig, degC, kgh, term, units } from './dl_ui.js';
import { ethanolRectifier, sieveAnalysis } from './dl_plant.js';
import { azeotropeStudy, alphaCurve } from './dl_analysis.js';
import { massFrac } from './dl_eq.js';
import { sig as gsig } from './dl_mt.js';

export function createAzeotropeView(host, lab) {
  const { ctx } = lab;
  const bus = ctx.bus;
  const lede = h('div', { class: 'dl-lede dl-present-hide' });
  const xyHost = h('div', { class: 'dl-chartbox' });
  const xyLegend = h('div');
  const xyNote = h('p', { class: 'dl-small' });
  const aHost = h('div', { class: 'dl-mini' });
  const aNote = h('p', { class: 'dl-small' });
  const nHost = h('div', { class: 'dl-mini' });
  const nNote = h('p', { class: 'dl-small' });
  const sieveHost = h('div');
  const grid = h('div', { class: 'dl-azgrid' },
    h('section', { class: 'dl-card', 'aria-labelledby': 'dl-az1' }, h('h3', { id: 'dl-az1', class: 'dl-h3', text: 'The top of the rectifier' }), xyHost, xyLegend, xyNote),
    h('section', { class: 'dl-card', 'aria-labelledby': 'dl-az2' }, h('h3', { id: 'dl-az2', class: 'dl-h3', text: 'Relative volatility falls to 1' }), aHost, aNote),
    h('section', { class: 'dl-card', 'aria-labelledby': 'dl-az3' }, h('h3', { id: 'dl-az3', class: 'dl-h3', text: 'Stages needed as x_D approaches the azeotrope' }), nHost, nNote),
    h('section', { class: 'dl-card', 'aria-labelledby': 'dl-az4' }, h('h3', { id: 'dl-az4', class: 'dl-h3', text: 'Hand-over to the molecular sieves' }), sieveHost));
  host.append(lede, grid);
  const xy = mccabeChart(xyHost, {});
  let aChart = null, nChart = null;

  function render() {
    const raw = lab.raw, sid = lab.S.sid;
    const pc = ethanolRectifier(raw, sid);
    const ew = raw.thermo?.ethanol_water;
    if (!pc || !ew) { lede.replaceChildren(note('info', 'No ethanol–water column is designed in this scenario.')); grid.hidden = true; return; }
    grid.hidden = false;
    const az = ew.azeotrope;
    const azW = massFrac(az.x, pc.MW[0], pc.MW[1]);
    const xD = pc.mt.y_top;
    lede.replaceChildren(h('p', {},
      'Ethanol and water form a minimum-boiling ', term(bus, 'azeotrope', 'azeotrope'),
      `: in the flowsheet’s property model at x = ${comp(az.x)} (${wt(azW)}), ${degC(az.T, 2)}, below both pure boiling points (ethanol ${degC(ew.Tb.Ethanol, 1)}, water ${degC(ew.Tb.Water, 1)}). There the vapour has the same composition as the liquid, `,
      term(bus, 'relative-volatility', 'α'), ' = 1, and a stage changes nothing. ',
      `The rectifier ${pc.unit.label} therefore stops at x_D = ${comp(xD)} (${wt(massFrac(xD, pc.MW[0], pc.MW[1]))}) and hands its vapour to the `, term(bus, 'molecular-sieve', 'molecular sieves'), '.'));

    // x-y near the top: the rectifier's own construction, zoomed
    xy.update({
      eq: pc.eq, lk: 'ethanol', hk: 'water', lkColor: 'var(--c-ethanol)', view: 'top', design: { ...pc.design, spec: pc.spec },
      azeotrope: { x: pc.eq.azeotrope.x, label: `azeotrope ${comp(pc.eq.azeotrope.x)}` }, validSteps: null,
      title: `Top of ${pc.unit.label}: the staircase crowds together as the equilibrium curve approaches y = x near the azeotrope.`,
    });
    xyLegend.replaceChildren(legendList([
      { label: 'equilibrium', cls: 'dl-lg-eq' }, { label: 'y = x', cls: 'dl-lg-diag' }, { label: 'rectifying line', cls: 'dl-lg-rect' },
      { label: 'stages', cls: 'dl-lg-steps', marker: 'circle' }, { label: 'azeotrope', cls: 'dl-lg-none', marker: 'ring', markerCls: 'dl-mt__az' }]));
    const st = pc.design.stages, n = st.x.length;
    const lastGain = st.x[n - 2] - st.x[n - 3];
    xyNote.textContent = `Near the top the curve runs close to y = x, so each stage gains little: the last full steps of ${pc.unit.label} move x by only ${sig(lastGain, 2)}. Pushing x_D towards ${comp(az.x)} makes the steps vanish.`;

    // alpha along x
    const ac = alphaCurve(pc.eq, { n: 200, from: 0, to: 1 });
    const aOpts = {
      series: [{ id: 'a', label: 'α ethanol/water', color: 'var(--c-ethanol)', x: ac.x, y: ac.alpha }],
      xLabel: 'x, liquid mole fraction ethanol', yLabel: 'α', yScale: 'log', height: miniHeight(host, 190), xDomain: [0, 1],
      hlines: [{ y: 1, label: 'α = 1', color: 'var(--bad)' }],
      markers: [{ x: az.x, label: 'azeotrope', color: 'var(--bad)' }],
      points: [{ x: xD, y: pc.eq.alpha(xD), label: `${pc.unit.label} x_D`, color: 'var(--text)' }],
      legend: false, ariaLabel: 'Relative volatility of ethanol to water against liquid composition',
      format: { x: (v) => v.toFixed(3), y: (v) => sig(v, 3) },
    };
    if (!aChart) aChart = lineChart(aHost, aOpts); else aChart.update(aOpts);
    aNote.textContent = `α = (y/x)/((1−y)/(1−x)) falls from ${sig(pc.eq.alpha(1e-7), 3)} at infinite dilution to ${sig(pc.eq.alpha(xD), 3)} at the rectifier’s x_D and to 1 at the azeotrope; beyond it α < 1 and water becomes the more volatile component.`;

    // stages vs x_D
    const study = azeotropeStudy(pc.eq, pc.spec, { n: 26 });
    const pts = study.points;
    const nOpts = {
      series: [
        { id: 'nmin', label: 'Nmin (total reflux)', color: 'var(--text)', x: pts.map((p) => p.y_top), y: pts.map((p) => p.Nmin) },
        { id: 'n12', label: 'N at 1.2 × Rmin (pinch)', color: 'var(--accent)', dashed: true, x: pts.filter((p) => p.N12).map((p) => p.y_top), y: pts.filter((p) => p.N12).map((p) => p.N12) },
      ],
      xLabel: 'distillate spec x_D (mole fraction ethanol)', yLabel: 'N (steps + 1)', height: miniHeight(host, 200),
      markers: [{ x: xD, label: 'plant' }, { x: az.x, label: 'azeotrope', color: 'var(--bad)' }],
      xDomain: [pts[0].y_top, az.x + (az.x - pts[0].y_top) * 0.04],
      legend: true, ariaLabel: 'Stages needed against the distillate specification approaching the azeotrope',
      format: { x: (v) => v.toFixed(4), y: (v) => String(Math.round(v)) },
    };
    if (!nChart) nChart = lineChart(nHost, nOpts); else nChart.update(nOpts);
    const last = pts[pts.length - 1];
    const first = pts[0];
    nNote.textContent = `Computed live by stepping on the model curve (x_B, z_F and q of ${pc.unit.label} held). Stage counts are BioSTEAM’s N (equilibrium steps + 1). At x_D = ${comp(first.y_top)} even total reflux needs N = ${first.Nmin}; ${sig(last.gap, 1)} short of the azeotrope it needs ${last.Nmin}, and at 1.2 × the pinch reflux ${last.N12 ?? 'more than 400'}. At x_D = ${comp(az.x)} no number of stages suffices.`;

    // sieves
    const sv = sieveAnalysis(raw, sid);
    if (!sv) { sieveHost.replaceChildren(note('info', 'No molecular sieve runs in this scenario.')); return; }
    const MWe = pc.MW[0], MWw = pc.MW[1];
    const strip = compositionStrip([
      { x: sv.inlet.bin.x, label: `${pc.unit.label} distillate ${comp(sv.inlet.bin.x)}`, cls: 'dl-strip__in', marker: 'square' },
      { x: az.x, label: `azeotrope ${comp(az.x)}`, cls: 'dl-strip__az', marker: 'ring' },
      { x: sv.product.bin.x, label: `product ${comp(sv.product.bin.x)}`, cls: 'dl-strip__out', marker: 'diamond' },
    ], { from: Math.min(0.75, sv.inlet.bin.x - 0.03), to: 1 });
    const rec = sv.extra?.ethanol_recovery;
    sieveHost.replaceChildren(
      h('p', { class: 'dl-small' }, `${sv.unit.label} adsorbs water in the 3 Å pores of a zeolite, which ethanol molecules are too large to enter, so it is not limited by vapour–liquid equilibrium. It takes the rectifier’s vapour across the azeotrope:`),
      strip,
      h('table', { class: 'dl-table' },
        h('thead', {}, h('tr', {}, ...['Stream', 'Flow', 'x ethanol', 'Ethanol'].map((t) => h('th', { scope: 'col', text: t })))),
        h('tbody', {},
          srow(`In: ${sv.inlet.id}`, sv.inlet, () => lab.select3D(sv.inlet.id, { type: 'stream' })),
          srow(`Product: ${sv.product.id}`, sv.product, () => lab.select3D(sv.product.id, { type: 'stream' })),
          srow(`Regenerate → ${sv.recycle.dest?.label ?? 'recycle'}`, sv.recycle, () => lab.select3D(sv.recycle.id, { type: 'stream' })))),
      h('p', { class: 'dl-small' },
        `The product leaves at ${wt(sv.product.bin.w)}, past the azeotrope (${wt(azW)}). ${rec != null ? `${Math.round(rec * 100)} % of the ethanol fed reaches the product; ` : ''}the water-rich regenerate (${wt(sv.recycle.bin.w)} ethanol) returns to ${sv.recycle.dest ? `${sv.recycle.dest.label} (${sv.recycle.dest.name})` : 'the rectifier feed'}, so that ethanol is recovered by distillation again.`),
      h('div', { class: 'dl-actions' }, button(`Show ${sv.unit.label} in 3D`, { icon: 'focus', cls: 'dl-btn--small', disabled: !lab.has3D(), title: lab.has3D() ? null : `Show in 3D ${lab.NO3D}`, onclick: () => lab.select3D(sv.unit.id) })));
    void MWe; void MWw; void units; void gsig;
  }
  function srow(label, sr, onclick) {
    return h('tr', {}, h('th', { scope: 'row' }, h('button', { type: 'button', class: 'dl-btn--link', title: lab.has3D() ? 'Select this stream in 3D' : 'Select this stream (the 3D view is not available)', on: { click: onclick }, text: label })),
      h('td', { text: kgh(sr.st?.F_mass) }), h('td', { text: comp(sr.bin.x) }), h('td', { text: wt(sr.bin.w) }));
  }
  return { render };
}

/** A horizontal composition axis with labelled marks (mole fraction). */
function compositionStrip(marks, { from = 0.75, to = 1 } = {}) {
  const W = 360, H = 86, m = { l: 14, r: 14 };
  const x = scale(from, to, m.l, W - m.r);
  const svg = svgEl('svg', { class: 'dl-svg dl-strip', viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': marks.map((k) => k.label).join('; ') });
  svg.appendChild(svgEl('line', { x1: m.l, x2: W - m.r, y1: 46, y2: 46, class: 'dl-strip__axis' }));
  for (let v = Math.ceil(from * 20) / 20; v <= to + 1e-9; v += 0.05) {
    svg.appendChild(svgEl('line', { x1: x(v), x2: x(v), y1: 43, y2: 49, class: 'dl-strip__axis' }));
    svg.appendChild(svgEl('text', { x: x(v), y: 62, 'text-anchor': 'middle', class: 'dl-svg__tick', text: v.toFixed(2) }));
  }
  svg.appendChild(svgEl('text', { x: W / 2, y: 80, 'text-anchor': 'middle', class: 'dl-svg__tick', text: 'mole fraction ethanol (ethanol + water)' }));
  marks.forEach((k, i) => {
    const px = x(k.x);
    svg.appendChild(svgEl('line', { x1: px, x2: px, y1: 46, y2: 30 - (i % 2) * 14, class: 'dl-strip__lead' }));
    svg.appendChild(svgEl('circle', { cx: px, cy: 46, r: 4, class: k.cls }));
    const anchor = px > W * 0.7 ? 'end' : px < W * 0.3 ? 'start' : 'middle';
    svg.appendChild(svgEl('text', { x: px, y: 27 - (i % 2) * 14, 'text-anchor': anchor, class: 'dl-svg__annot', text: k.label }));
  });
  return svg;
}
