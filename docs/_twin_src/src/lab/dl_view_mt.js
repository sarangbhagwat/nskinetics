// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Distillation lab, McCabe-Thiele tab: the plant's construction as BioSTEAM
// solved it, the readout, "design it yourself" (live re-design in
// JavaScript), the reflux trade-off charts, the user-driven step-through and
// the stage table with its CSV export.

import { lineChart } from '../ui/charts.js';
import { mccabeChart, legendList, miniHeight } from './dl_svg.js';
import { h, button, segmented, sliderRow, note, comp, wt, MW, sig, degC, units, kmolh, term, details, DASH } from './dl_ui.js';
import { designColumn, stageTable, totalReflux, minimumStagesSummary, COUNTING, STATUS, sig as gsig0 } from './dl_mt.js';

const gsig = (v, ...a) => (v == null || !Number.isFinite(v) ? DASH : gsig0(v, ...a));
import { estimatePerformance } from './dl_plant.js';
import { refluxTradeoff, stagesCSV } from './dl_analysis.js';
import { massFrac, alphaOf, makeEquilibrium } from './dl_eq.js';

const VIEWS = [['full', 'Full'], ['bottoms', 'Feed & bottoms', 'Zoom on the stripping section'], ['top', 'Top', 'Zoom on the top of the column (approach to the azeotrope)'], ['log', 'Log–log', 'Logarithmic axes: every stage is visible, down to the dilute bottoms']];
const LKCOLOR = { Ethanol: 'var(--c-ethanol)', Isobutanol: 'var(--c-isobutanol)', Water: 'var(--c-water)' };

/** Number-box format that the box can parse back: 4 significant figures, e-notation when tiny. */
const plain = (v) => (Math.abs(v) < 1e-3 && v !== 0 ? v.toExponential(3).replace(/\.?0+e/, 'e') : String(Number(v.toPrecision(Math.abs(v) > 0.999 ? 6 : 4))));

export function createMTView(host, lab) {
  const { ctx, S } = lab;
  const bus = ctx.bus;
  let chart = null, nChart = null, qChart = null, playTimer = 0;
  // ---------------------------------------------------------------- layout
  const intro = h('p', { class: 'dl-lede dl-present-hide' });
  // present mode only: the key results in one line above the diagram
  const strip = h('p', { class: 'dl-present-strip', 'aria-live': 'polite' });
  const viewSeg = segmented('Diagram view', VIEWS, S.view, (v) => { S.view = v; drawDiagram(); }, { small: true });
  const stepInfo = h('span', { class: 'dl-step__info', 'aria-live': 'polite' });
  const prevBtn = button('', { icon: 'chevronLeft', cls: 'dl-btn--icon', label: 'One step back', title: 'One step back', onclick: () => stepBy(-1) });
  const nextBtn = button('', { icon: 'chevronRight', cls: 'dl-btn--icon', label: 'One step up', title: 'Step up one stage from the reboiler', onclick: () => stepBy(1) });
  const playBtn = button('Play', { cls: 'dl-btn--small', title: 'Step through the stages from the reboiler up (you start it; it stops by itself)', onclick: () => togglePlay() });
  const allBtn = button('All', { cls: 'dl-btn--small', title: 'Show every stage', onclick: () => { stopPlay(); S.stepLimit = null; drawDiagram(); } });
  const stepBar = h('div', { class: 'dl-step', role: 'group', 'aria-label': 'Step through the stages' },
    h('span', { class: 'dl-step__label', text: 'Stages' }), prevBtn, nextBtn, playBtn, allBtn, stepInfo);
  const chartHost = h('div', { class: 'dl-chartbox' });
  const legendHost = h('div');
  const construction = h('div', { class: 'dl-construction' });
  const diagramCard = h('section', { class: 'dl-card dl-card--diagram dl-o1', 'aria-label': 'McCabe-Thiele diagram' },
    strip, h('div', { class: 'dl-toolbar' }, viewSeg), chartHost, stepBar, legendHost, construction);

  const readout = h('div', { class: 'dl-readout' });
  const readoutCard = h('section', { class: 'dl-card dl-o2', 'aria-labelledby': 'dl-ro-h' }, h('h3', { id: 'dl-ro-h', class: 'dl-h3', text: 'The column in numbers' }), readout);

  const sliders = h('div', { class: 'dl-sliders' });
  const designMsg = h('div', { class: 'dl-design-msg', 'aria-live': 'polite' });
  const resetBtn = button('Reset to plant', { cls: 'dl-btn--small', onclick: () => { S.edits = {}; S.stepLimit = null; buildSliders(); update(); } });
  const designCard = h('section', { class: 'dl-card dl-o3', 'aria-labelledby': 'dl-dz-h' },
    h('div', { class: 'dl-card__head' }, h('h3', { id: 'dl-dz-h', class: 'dl-h3', text: 'Design it yourself' }), resetBtn),
    h('p', { class: 'dl-small', text: 'Move one specification and the lab re-solves the column with BioSTEAM’s method (the lab computes it, BioSTEAM is not re-run): minimum reflux, operating lines, stage stepping and feed stage. Actual trays, height, duties and diameter are estimates scaled from the plant’s own numbers.' }),
    sliders, designMsg);

  const nHost = h('div', { class: 'dl-mini' });
  const qHost = h('div', { class: 'dl-mini' });
  const tradeNote = h('p', { class: 'dl-small' });
  const tradeCard = h('section', { class: 'dl-card dl-tradecard dl-o4', 'aria-labelledby': 'dl-tr-h' },
    h('h3', { id: 'dl-tr-h', class: 'dl-h3', text: 'Stages against energy' }),
    h('div', { class: 'dl-minis' }, nHost, qHost), tradeNote);

  const tableHost = h('div', { class: 'dl-tablewrap' });
  const copyBtn = button('Copy stage table (CSV)', { icon: 'copy', cls: 'dl-btn--small', onclick: () => {
    const d = S.cur?.design;
    if (!d?.stages) { lab.toast('There is no staircase to copy for this design.', 'warn'); return; }
    lab.copy('stage table', stagesCSV(d, S.pc, { scenario: S.sid, label: isEdited() ? 'your design (lab re-solve)' : 'plant design as exported by BioSTEAM' }));
  } });
  const tableCard = h('section', { class: 'dl-card dl-o5' }, details('Stage by stage', h('div', {}, tableHost, h('div', { class: 'dl-actions' }, copyBtn)), { open: false }));

  const grid = h('div', { class: 'dl-mtgrid' },
    h('div', { class: 'dl-col dl-col--a' }, diagramCard, tradeCard, tableCard),
    h('div', { class: 'dl-col dl-col--b' }, readoutCard, designCard));
  host.append(intro, grid);

  chart = mccabeChart(chartHost, {});

  // ---------------------------------------------------------------- logic
  const isEdited = () => Object.keys(S.edits).length > 0;
  function specNow() {
    const sp = { ...S.pc.spec, ...S.edits };
    if (S.edits.k != null && S.edits.R == null) sp.R = undefined;
    return sp;
  }
  function compute() {
    const pc = S.pc;
    if (!pc) { S.cur = null; return; }
    const spec = specNow();
    const design = isEdited() ? designColumn(pc.eq, spec) : pc.design;
    const est = estimatePerformance(pc, design);
    const trade = refluxTradeoff(pc, spec);
    // total reflux of the plant's own specs (for the Plant column of the readout)
    if (!pc.plantTotalReflux) pc.plantTotalReflux = isEdited() ? totalReflux(pc.eq, pc.spec) : trade.totalReflux;
    S.cur = { spec, design, est, trade };
  }

  function stepBy(d) {
    stopPlay();
    const n = (S.cur?.design?.stages?.y?.length ?? 1) - 1;
    const cur = S.stepLimit ?? n;
    S.stepLimit = Math.max(1, Math.min(n, (S.stepLimit == null && d < 0 ? n : cur) + d));
    if (S.stepLimit >= n && d > 0 && cur >= n) S.stepLimit = 1;
    drawDiagram();
    chart.focusStep(S.stepLimit);
  }
  function togglePlay() {
    if (playTimer) { stopPlay(); return; }
    const n = (S.cur?.design?.stages?.y?.length ?? 1) - 1;
    if (!n) return;
    S.stepLimit = 0;
    playBtn.querySelector('span').textContent = 'Pause';
    const tick = () => {
      S.stepLimit = (S.stepLimit ?? 0) + 1;
      drawDiagram();
      if (S.stepLimit >= n) { stopPlay(); return; }
      playTimer = setTimeout(tick, ctx.state.reducedMotion ? 1200 : 650);
    };
    tick();
  }
  function stopPlay() {
    if (playTimer) clearTimeout(playTimer);
    playTimer = 0;
    playBtn.querySelector('span').textContent = 'Play';
  }

  function lkColor() { return LKCOLOR[S.pc.LHK[0]] ?? 'var(--accent)'; }
  function gapLK() {
    const pc = S.pc, lle = lab.raw.thermo?.isobutanol_water?.lle;
    if (pc.mt.equilibrium.system !== 'isobutanol_water' || !lle) return null;
    return pc.eq.lightIsFirst ? [lle.x_aqueous, lle.x_organic] : [1 - lle.x_organic, 1 - lle.x_aqueous];
  }
  function azMark() {
    const az = S.pc.eq.azeotrope;
    if (!az) return null;
    if (az.kind === 'heterogeneous') return { x: az.x, label: `heteroazeotrope ${comp(az.x)}` };
    return { x: az.x, label: `azeotrope ${comp(az.x)}` };
  }

  function drawDiagram() {
    const c = S.cur, pc = S.pc;
    if (!c || !pc) return;
    const d = c.design;
    const st = d.stages;
    const nSteps = st ? st.y.length - 1 : 0;
    const exportedValidSteps = !d.valid && d.reasonCode ? nSteps - 1 : null;
    const pinchMark = d.status === STATUS.BELOW_MIN_REFLUX && d.pinch ? { x: d.pinch.x, y: d.pinch.y } : null;
    chart.update({
      eq: pc.eq, lk: pc.LHK[0], hk: pc.LHK[1], lkColor: lkColor(), view: S.view,
      design: { ...d, pinchMark, spec: c.spec },
      ghost: isEdited() && pc.design.stages ? pc.design : null,
      azeotrope: azMark(), gap: gapLK(),
      stepLimit: S.stepLimit, validSteps: exportedValidSteps,
      title: `McCabe-Thiele diagram of ${pc.unit.label}: ${d.N ?? 'no'} theoretical stages, feed stage ${d.feed?.fromTop ?? '—'} from the top, R = ${gsig(d.R)}.`,
      describeStep: (p) => {
        const a = alphaOf(p.x, p.y);
        return [[`x ${pc.LHK[0]}`, `${comp(p.x)} (${wt(massFrac(p.x, pc.MW[0], pc.MW[1]))})`],
          [`y ${pc.LHK[0]}`, comp(p.y)], ['T', degC(p.T)], ['α (this stage)', Number.isFinite(a) ? sig(a, 3) : DASH]];
      },
    });
    viewSeg.set(S.view);
    const lim = S.stepLimit;
    stepInfo.textContent = st ? (lim == null ? `${nSteps} steps, N = ${d.N}` : `step ${Math.min(lim, nSteps)} of ${nSteps} from the reboiler`) : '';
    for (const b of [prevBtn, nextBtn, playBtn, allBtn]) b.disabled = !st;
  }

  function legend() {
    const items = [
      { label: `equilibrium (${S.pc.mt.equilibrium.curve === 'homogeneous' ? 'single-liquid curve BioSTEAM steps on' : 'vapour–liquid'})`, cls: 'dl-lg-eq' },
      { label: 'y = x', cls: 'dl-lg-diag' },
      { label: 'q-line', cls: 'dl-lg-q' },
      { label: 'rectifying line', cls: 'dl-lg-rect' },
      { label: 'stripping line', cls: 'dl-lg-strip' },
      { label: 'stages (points: equilibrium; diamond: feed)', cls: 'dl-lg-steps', marker: 'circle' },
      { label: 'x_B, z_F, x_D on y = x', cls: 'dl-lg-none', marker: 'square', markerCls: 'dl-mt__spec' },
    ];
    if (isEdited()) items.push({ label: 'plant staircase (before your changes)', cls: 'dl-lg-ghost' });
    if (S.pc.eq.azeotrope) items.push({ label: S.pc.eq.azeotrope.kind === 'heterogeneous' ? 'heteroazeotrope vapour on y = x' : 'azeotrope', cls: 'dl-lg-none', marker: 'ring', markerCls: 'dl-mt__az' });
    if (gapLK()) items.push({ label: 'two liquids at the bubble point (the curve is metastable there)', cls: 'dl-mt__gap-sw', swatch: 'band' });
    legendHost.style.setProperty('--lk', lkColor());
    legendHost.replaceChildren(legendList(items));
  }

  function explainConstruction() {
    const pc = S.pc, d = S.cur.design, mt = pc.mt;
    const out = [];
    const [LK, HK] = pc.LHK;
    const msgs = d.messages ?? [];
    if (msgs.length) out.push(note(d.status === STATUS.TOO_MANY ? 'warn' : 'bad', h('strong', { text: statusTitle(d.status) }), ' ', msgs.join(' ')));
    // the plant's own construction, in plain words
    if (!isEdited() && pc.exported.valid === false) {
      out.push(note('warn', h('strong', { text: 'Not a textbook construction. ' }), plainReason(pc), ' ', h('small', { class: 'dl-muted', text: `(BioSTEAM export: “${pc.exported.reason}”)` })));
    } else if (isEdited() && d.valid === false && d.reason) {
      out.push(note('warn', h('strong', { text: 'Not a textbook construction. ' }), plainReasonOf(d, pc)));
    }
    // Rmin story
    out.push(h('p', { class: 'dl-small' }, rminStory(pc, d)));
    if (mt.equilibrium.curve === 'homogeneous') {
      out.push(h('p', { class: 'dl-small' }, `BioSTEAM steps ${pc.unit.label} on the single-liquid (homogeneous) ${LK}–${HK} curve. Between the two liquid compositions (hatched band) a real liquid splits in two and the physical curve is flat at the heteroazeotrope; the homogeneous curve there is metastable. The steps of ${pc.unit.label} stay on the ${pc.eq.lightIsFirst ? 'water-rich' : 'isobutanol-rich'} side.`));
    }
    construction.replaceChildren(...out);
  }
  function statusTitle(s) {
    return { [STATUS.BELOW_MIN_REFLUX]: 'Below minimum reflux.', [STATUS.TOO_MANY]: 'Too many stages.', [STATUS.AZEOTROPE]: 'Past the azeotrope.', [STATUS.BAD_SPEC]: 'Impossible specification.' }[s] ?? '';
  }
  function plainReason(pc) {
    return plainReasonOf({ ...pc.design, reasonCode: pc.design.reasonCode }, pc);
  }
  function plainReasonOf(d, pc) {
    const st = d.stages, n = st.x.length;
    const yLast = st.y[st.y.length - 1];
    const label = pc.unit.label;
    if (d.reasonCode === 'reboiled_stripper') {
      return `${label} returns almost no liquid (R = ${gsig(d.R)}), so its rectifying line is nearly flat at y ≈ x_D = ${comp(d.spec.y_top)}. The stripping section alone already lifts the vapour to y = ${comp(yLast)} at the feed stage, richer than the distillate spec, and the switch to the rectifying line would land beyond x = 1 (BioSTEAM clips it to 0.99999). The column is in effect a reboiled stripper fed at the top: what matters is the bottoms, x_B = ${comp(d.spec.x_bot)}, and the ${n - 2} steps below the last one. The last step (hollow point) is an artefact.`;
    }
    if (d.reasonCode === 'overshoot') {
      return `The stripping section alone lifts the vapour to y = ${comp(yLast)}, past the distillate spec x_D = ${comp(d.spec.y_top)}: the step that switches to the rectifying line lands at x = ${comp(st.x[n - 1])}, beyond x_D. ${label} needs no rectifying section for its keys; its reflux is set by other duties (here the enforced minimum R = ${gsig(d.Rmin)}). The steps below the last one are meaningful.`;
    }
    return d.reason ?? '';
  }
  function rminStory(pc, d) {
    const inter = d.Rmin_intersection, pin = d.Rmin_pinch;
    const parts = [];
    if (d.status === STATUS.BAD_SPEC || d.status === STATUS.AZEOTROPE) return '';
    if (inter == null) return 'The q-line does not meet the equilibrium curve for these specs.';
    if (inter < 0) {
      parts.push(`The q-line meets the curve where the equilibrium vapour (y* = ${comp(d.intersection.y)}) is already richer than x_D = ${comp(d.spec.y_top)}, so the intersection gives a negative minimum reflux (${gsig(inter)}): any reflux reaches the distillate spec.`);
    } else {
      parts.push(`Minimum reflux from where the q-line meets the curve (x = ${comp(d.intersection.x)}, y = ${comp(d.intersection.y)}): Rmin = ${gsig(inter)}.`);
    }
    if (pin > 0 && Number.isFinite(pin) && pin > Math.max(inter, 0) * 1.01 && d.pinch) {
      parts.push(`The curve pinches first elsewhere: a ${d.pinch.kind} near x = ${comp(d.pinch.x)} needs R ≥ ${gsig(pin)}.`);
    } else if (pin > 0) {
      parts.push('No tangent pinch: the feed pinch governs.');
    }
    if (d.floorActive) parts.push(`BioSTEAM uses the larger, enforced Rmin = ${gsig(d.Rmin)} set by the flowsheet (shown as R/Rmin = 1).`);
    return parts.join(' ');
  }

  function pinchTxt(v) { return v === 0 ? '0 (no pinch)' : v == null ? DASH : gsig(v); }
  function readoutTable() {
    const pc = S.pc, e = pc.extra, c = S.cur, d = c.design, est = c.est, mt = pc.mt;
    const ed = isEdited();
    const [LK] = pc.LHK;
    const pE = pc.calibration.E;
    const rows = [
      ['Theoretical stages N', String(e.theoretical_stages), d.N ?? DASH, `BioSTEAM’s count: ${e.theoretical_stages - 1} equilibrium steps + 1`],
      ['Actual trays', String(e.actual_stages), est?.Nactual != null ? `≈ ${est.Nactual} (±1, estimate)` : DASH, `from N by BioSTEAM’s rule, efficiency ${Math.round(pE * 100)} % (N/actual ${Math.round(e.stage_efficiency * 100)} %)${ed ? '. Yours uses the plant’s efficiency: BioSTEAM recomputes it per section (O’Connell) from liquid viscosities the data do not carry, so it can differ by one tray' : ''}`],
      ['Feed stage (from top)', String(e.theoretical_feed_stage), d.feed?.fromTop ?? DASH, 'on N’s count'],
      ['Reflux ratio R', gsig(mt.R), gsig(d.R)],
      ['Rmin used (BioSTEAM)', gsig(mt.Rmin), gsig(d.Rmin), pc.floorActive ? 'enforced floor' : 'q-line intersection'],
      ['R / Rmin', gsig(mt.k), d.k != null ? gsig(d.k) : DASH],
      ['Rmin, pinch check', pinchTxt(pc.design.Rmin_pinch), pinchTxt(d.Rmin_pinch), 'smallest R whose lines clear the curve'],
      ['Nmin at total reflux', `${pc.plantTotalReflux?.N ?? DASH}`, ed ? `${c.trade?.Nmin ?? DASH}` : null, nminNote(minimumStagesSummary(pc.plantTotalReflux), ed ? minimumStagesSummary(c.trade?.totalReflux) : null)],
      ['Feed quality q', gsig(mt.q_feed ?? mt.q), gsig(d.spec.q)],
      [`Feed z_F (${LK})`, comp(mt.zf), comp(d.spec.zf)],
      ['Distillate x_D', `${comp(mt.y_top)} · ${wt(massFrac(mt.y_top, pc.MW[0], pc.MW[1]))}`, `${comp(d.spec.y_top)} · ${wt(massFrac(d.spec.y_top, pc.MW[0], pc.MW[1]))}`],
      ['Bottoms x_B', `${comp(mt.x_bot)} · ${wt(massFrac(mt.x_bot, pc.MW[0], pc.MW[1]))}`, `${comp(d.spec.x_bot)} · ${wt(massFrac(d.spec.x_bot, pc.MW[0], pc.MW[1]))}`],
      ['Distillate flow', kmolh(e.distillate_kmol_per_h), kmolh(est?.D)],
      ['Condenser duty', MW(Math.abs(e.condenser_duty)), est?.Qc != null ? MW(Math.abs(est.Qc)) : DASH, pc.partial ? 'partial condenser' : 'total condenser'],
      ['Reboiler duty', MW(e.reboiler_duty), est?.Qr != null ? MW(est.Qr) : est?.reboilerNone ? 'none possible' : DASH, est?.reboilerNone ? `the energy balance asks for ${MW(est.Qr_balance)}: the feed brings more vapour than the column can use, so these specs fail with this feed` : null],
      ['Diameter', units(e.diameter, 'm'), units(est?.diameter, 'm')],
      ['Height', units(e.height, 'm'), est?.height != null ? `≈ ${units(est.height, 'm')} (±1 tray, estimate)` : DASH, ed ? `from the estimated tray count; one tray adds ${units(pc.calibration.TS, 'm')}` : null],
    ];
    const head = h('tr', {}, h('th', { scope: 'col', text: '' }), h('th', { scope: 'col', text: 'Plant' }), ed ? h('th', { scope: 'col', text: 'Your design' }) : null);
    const body = rows.map(([k, p, y, n]) => h('tr', {},
      h('th', { scope: 'row' }, k, n ? h('small', { text: n }) : null),
      h('td', { text: p }),
      ed ? h('td', { class: y !== p && y != null ? 'is-changed' : '', text: y == null ? '' : String(y) }) : null));
    readout.replaceChildren(
      h('table', { class: 'dl-table dl-table--readout' }, h('thead', {}, head), h('tbody', {}, body)),
      h('p', { class: 'dl-small dl-muted', text: ed
        ? 'Your design is computed by the lab, not by BioSTEAM. Theoretical stages, Rmin, R and feed stage follow BioSTEAM’s McCabe–Thiele method (checked against live BioSTEAM runs at changed reflux: identical). Actual trays and height (±1 tray), duties, flows and diameter are estimates scaled from the plant (its tray efficiency, constant molar overflow, its latent heat per kmol condensed and its enthalpy balance).'
        : `Mole fractions of ${LK} on the ${pc.LHK.join('+')} basis; mass fractions after the dot. Plant values as exported by BioSTEAM for scenario ${S.sid}.` }),
      h('p', { class: 'dl-small dl-muted', text: COUNTING }));
  }
  /** Nmin on N's basis (steps + 1), with Fenske and fractional stepping converted to the same basis. */
  function nminNote(p, y) {
    if (!p) return 'same count as N (steps + 1)';
    const one = (m) => `Fenske ${sig(m.fenskeAsN, 3)}, fractional stepping ${sig(m.stepsFrac + 1, 3)}`;
    return `same count as N (steps + 1): ${p.steps} equilibrium steps + 1. On this basis ${one(p)}${y ? `; yours ${one(y)}` : ''}`;
  }

  function buildSliders() {
    const pc = S.pc, mt = pc.mt, sp = specNow();
    const kPinch = pc.design.Rmin_pinch > 0 ? pc.design.Rmin_pinch / pc.design.Rmin : 0;
    const kMin = pc.floorActive && kPinch > 0 ? Math.max(0.3, Math.floor(kPinch * 0.9 * 100) / 100) : 1;
    const cross = pc.eq.crossing;
    const k0 = sp.R != null ? sp.R / (S.cur?.design?.Rmin ?? pc.design.Rmin) : sp.k;
    const rows = [];
    const kRow = sliderRow({ label: 'R / Rmin', min: kMin, max: 4, step: 0.005, value: k0 ?? mt.k, plant: mt.k, fmt: (v) => v.toFixed(3),
      help: `reflux over the minimum BioSTEAM uses (${gsig(pc.design.Rmin)})`,
      onInput: (v) => { S.edits.k = v; delete S.edits.R; rRow.set(v * (S.cur?.design?.Rmin ?? pc.design.Rmin)); schedule(); } });
    const rRow = sliderRow({ label: 'R', min: Math.max(1e-3, pc.design.Rmin * kMin * 0.5), max: pc.design.Rmin * 6, log: true, value: sp.R ?? mt.R, plant: mt.R, fmt: (v) => gsig(v, 4),
      help: 'reflux ratio L/D',
      onInput: (v) => { S.edits.R = v; delete S.edits.k; kRow.set(v / (S.cur?.design?.Rmin ?? pc.design.Rmin)); schedule(); } });
    const xdMax = Math.min(0.99999, cross != null ? cross + 0.01 : 0.9999);
    const xdMin = Math.min(mt.zf * 1.02 + 1e-6, mt.y_top);
    const xdRow = sliderRow({ label: 'Distillate x_D', unit: 'mol/mol', min: xdMin, max: xdMax, step: (xdMax - xdMin) / 500, value: sp.y_top, plant: mt.y_top, fmt: plain,
      help: `${pc.LHK[0]} in the distillate${cross != null ? `; the curve crosses y = x at ${comp(cross)}` : ''}`,
      onInput: (v) => { S.edits.y_top = v; schedule(); } });
    const xbRow = sliderRow({ label: 'Bottoms x_B', unit: 'mol/mol', min: 1e-7, max: mt.zf * 0.95, log: true, value: sp.x_bot, plant: mt.x_bot, fmt: plain,
      help: `${pc.LHK[0]} left in the bottoms`, onInput: (v) => { S.edits.x_bot = v; schedule(); } });
    const qRow = sliderRow({ label: 'Feed quality q', min: -0.5, max: 1.6, step: 0.01, value: sp.q, plant: mt.q, fmt: (v) => v.toFixed(3),
      help: 'liquid fraction of the feed: 1 saturated liquid, 0 saturated vapour, > 1 subcooled', onInput: (v) => { S.edits.q = v; schedule(); } });
    const zLog = mt.zf < 0.1;
    const zfRow = sliderRow({ label: 'Feed z_F', unit: 'mol/mol', min: Math.max(mt.x_bot * 1.5, 1e-6), max: mt.y_top * 0.98, log: zLog, step: zLog ? undefined : (mt.y_top * 0.98 - mt.x_bot) / 500, value: sp.zf, plant: mt.zf, fmt: plain,
      help: `${pc.LHK[0]} in the feed (keys basis)`, onInput: (v) => { S.edits.zf = v; schedule(); } });
    rows.push(kRow, rRow, xdRow, xbRow, qRow, zfRow);
    sliders.replaceChildren(...rows);
  }

  let raf = 0;
  function schedule() {
    if (raf) return;
    raf = requestAnimationFrame(() => { raf = 0; update(); });
  }

  function drawTrade() {
    const c = S.cur, pc = S.pc, tr = c.trade;
    const pts = tr.points ?? [];
    const okN = pts.filter((p) => p.N != null);
    const minis = nHost.parentElement;
    if (!okN.length || !tr.fenske) {
      minis.hidden = true;
      tradeNote.textContent = c.design.status === STATUS.AZEOTROPE
        ? `No trade-off to plot: x_D = ${gsig(c.design.spec.y_top)} lies beyond the azeotrope (${gsig(pc.eq.crossing)}), where no number of stages and no reflux gets the distillate.`
        : 'No trade-off to plot for these specifications: no reflux ratio gives a feasible column (see the message under the diagram).';
      return;
    }
    minis.hidden = false;
    const kNow = c.design.k, kPl = pc.mt.k;
    const markers = [];
    if (tr.kPinch > 0 && tr.kPinch < 3 && Math.abs(tr.kPinch - 1) > 0.02) markers.push({ x: tr.kPinch, label: 'pinch' });
    const ptsN = [];
    ptsN.push({ x: kPl, y: pc.design.N, label: 'plant', color: 'var(--muted)' });
    if (isEdited() && kNow != null && c.design.N != null) ptsN.push({ x: kNow, y: c.design.N, label: 'you', color: 'var(--accent)' });
    const optsN = {
      series: [{ id: 'N', label: 'theoretical stages N', color: 'var(--text)', x: okN.map((p) => p.k), y: okN.map((p) => p.N) }],
      xLabel: 'R / Rmin', yLabel: 'N (steps + 1)', height: miniHeight(host), xDomain: [Math.min(1, tr.kPinch > 0 ? tr.kPinch : 1) , 3],
      markers, hlines: tr.Nmin && Number.isFinite(tr.Nmin) ? [{ y: tr.Nmin, color: 'var(--muted)' }] : [],
      points: ptsN, legend: false, ariaLabel: `Theoretical stages against R/Rmin for ${pc.unit.label}`,
      format: { x: (v) => v.toFixed(2), y: (v) => String(Math.round(v)) },
    };
    const okQ = pts.filter((p) => p.Qr_MW != null && p.N != null);
    const ptsQ = [{ x: kPl, y: pc.extra.reboiler_duty / 3.6e6, label: 'plant', color: 'var(--muted)' }];
    if (isEdited() && kNow != null && c.est?.Qr_MW != null) ptsQ.push({ x: kNow, y: c.est.Qr_MW, label: 'you', color: 'var(--accent)' });
    const optsQ = {
      series: [
        { id: 'qr', label: 'reboiler', color: 'var(--bad)', x: okQ.map((p) => p.k), y: okQ.map((p) => p.Qr_MW) },
        { id: 'qc', label: 'condenser', color: 'var(--c-water)', dashed: true, x: okQ.map((p) => p.k), y: okQ.map((p) => Math.abs(p.Qc_MW)) },
      ],
      xLabel: 'R / Rmin', yLabel: 'Duty', yUnits: 'MW', height: miniHeight(host), xDomain: optsN.xDomain, markers, points: ptsQ, legend: true,
      ariaLabel: `Reboiler and condenser duty against R/Rmin for ${pc.unit.label} (estimate)`,
      format: { x: (v) => v.toFixed(2), y: (v) => sig(v, 3) },
    };
    if (!nChart) { nChart = lineChart(nHost, optsN); qChart = lineChart(qHost, optsQ); }
    else { nChart.update(optsN); qChart.update(optsQ); }
    const flat = okN.length && okN[0].N === okN[okN.length - 1].N;
    const fen = tr.fenske;
    tradeNote.replaceChildren(
      flat
        ? `For these specs N does not depend on reflux: the stripping section sets every step (R/Rmin is measured from the enforced Rmin = ${gsig(c.design.Rmin)}), so extra reflux only costs energy. The dotted line is the total-reflux minimum Nmin = ${tr.Nmin} (N and Nmin are BioSTEAM’s count, equilibrium steps + 1). `
        : `More reflux buys fewer stages at the price of duty: the condenser handles (R + 1)D and the reboiler must boil it back up. As R → Rmin, N grows without bound${tr.kPinch > 0 && Math.abs(tr.kPinch - 1) > 0.02 ? ` (here at the pinch, R/Rmin = ${gsig(tr.kPinch)})` : ''}; as R → ∞, N falls to the total-reflux minimum Nmin = ${tr.Nmin} (the dotted line, stepped between the curve and y = x; N and Nmin are BioSTEAM’s count, equilibrium steps + 1). `,
      `Fenske, Nmin = ln[(x_D/(1−x_D))((1−x_B)/x_B)] / ln α, with α = √(α_top · α_bottom) = √(${sig(fen.alphaTop, 3)} · ${sig(fen.alphaBottom, 3)}) gives ${sig(fen.Nmin, 3)} equilibrium steps, i.e. ${sig(fen.Nmin + 1, 3)} on N’s count, against ${sig(tr.NminFrac + 1, 3)} by fractional stepping${Math.abs(fen.Nmin - tr.NminFrac) / tr.NminFrac > 0.15 ? ` — poor here, because α varies ${sig(fen.alphaBottom / fen.alphaTop, 2)}-fold along the column` : ''}. Duties are estimates.`);
  }

  function drawTable() {
    const d = S.cur.design, pc = S.pc;
    const rows = stageTable(d);
    if (!rows.length) { tableHost.replaceChildren(h('p', { class: 'dl-small', text: 'No staircase for this design.' })); return; }
    const N = d.N;
    const [LK] = pc.LHK;
    const trs = [...rows].reverse().map((r) => h('tr', { class: r.feed ? 'is-feed' : '', tabindex: '0', on: { focus: () => chart.focusStep(r.step), mouseenter: () => chart.focusStep(r.step) } },
      h('th', { scope: 'row', text: String(r.fromTop) }), h('td', { text: comp(r.x) }), h('td', { text: comp(r.y) }), h('td', { text: r.T != null ? (r.T - 273.15).toFixed(2) : DASH }),
      h('td', { text: r.feed ? 'feed' : r.section })));
    tableHost.replaceChildren(h('table', { class: 'dl-table dl-table--stages' },
      h('caption', { text: `${N - 1} equilibrium steps of ${pc.unit.label}, top first (BioSTEAM’s N = ${N}). x, y: mole fraction ${LK}. Focus a row to find the stage on the diagram.` }),
      h('thead', {}, h('tr', {}, ...['Stage', 'x', 'y', 'T (°C)', 'Section'].map((t) => h('th', { scope: 'col', text: t })))),
      h('tbody', {}, trs)));
  }

  function introText() {
    const pc = S.pc, mt = pc.mt;
    const [LK, HK] = pc.LHK;
    intro.replaceChildren(
      `${pc.unit.label} (${pc.unit.name}) separates ${LK}, the light key, from ${HK}. BioSTEAM designed it by the `, term(bus, 'mccabe-thiele', 'McCabe–Thiele method'),
      ` at ${(mt.P / 1000).toFixed(1)} kPa: from the reboiler at x_B = ${comp(mt.x_bot)} up to x_D = ${comp(mt.y_top)}, with `, term(bus, 'reflux-ratio', 'reflux ratio'),
      ` R = ${gsig(mt.R)} = ${gsig(mt.k)} × Rmin. Hover or focus the diagram (arrow keys) to read each stage.`);
  }

  function update() {
    if (!S.pc) return;
    compute();
    drawDiagram();
    legend();
    explainConstruction();
    readoutTable();
    drawTrade();
    drawTable();
    const d = S.cur.design;
    const est = S.cur.est;
    strip.replaceChildren(...[
      ['N', d.N ?? DASH], ['feed stage', d.feed?.fromTop ?? DASH], ['R', gsig(d.R)], ['R/Rmin', d.k != null ? gsig(d.k) : DASH],
      ['x_D', comp(d.spec.y_top)], ['x_B', comp(d.spec.x_bot)], ['reboiler', est?.Qr != null ? MW(est.Qr) : DASH],
    ].flatMap(([k, v]) => [h('span', {}, h('small', { text: `${k} ` }), h('b', { text: String(v) }))]),
    ...(isEdited() ? [h('span', { class: 'dl-muted', text: '(your design)' })] : []));
    designMsg.replaceChildren();
    if (isEdited()) {
      const changed = Object.keys(S.edits).map((k) => ({ k: 'R/Rmin', R: 'R', y_top: 'x_D', x_bot: 'x_B', q: 'q', zf: 'z_F' }[k])).join(', ');
      designMsg.appendChild(h('p', { class: 'dl-small' }, `Changed: ${changed}. `, d.status === STATUS.OK || d.status === STATUS.NOT_TEXTBOOK
        ? `${d.N} theoretical stages (plant ${S.pc.extra.theoretical_stages}), about ${S.cur.est?.Nactual ?? DASH} actual trays (plant ${S.pc.extra.actual_stages}, estimate ±1), reboiler ${S.cur.est?.Qr_MW != null ? `${sig(S.cur.est.Qr_MW, 3)} MW` : DASH} (plant ${sig(S.pc.extra.reboiler_duty / 3.6e6, 3)} MW, estimate).${S.cur.est?.reboilerNone ? ' But the feed is so hot that the energy balance asks for a negative reboiler duty: it brings more vapour than the stripping section can carry, so these specs cannot be met with this feed (lower q is a hotter feed; q < 0 is superheated vapour).' : ''}`
        : 'No feasible column: see the message under the diagram.'));
    }
    resetBtn.disabled = !isEdited();
  }

  return {
    /** Full rebuild for a new column/scenario. */
    render() {
      stopPlay();
      if (!S.pc) return;
      introText();
      buildSliders();
      update();
    },
    stop: stopPlay,
  };
}

// export for questions: a design at given changes without touching the view
export function quickDesign(pc, changes) {
  const spec = { ...pc.spec, ...changes };
  if (changes.k != null && changes.R == null) spec.R = undefined;
  const d = designColumn(pc.eq, spec);
  return { design: d, est: estimatePerformance(pc, d) };
}
export { makeEquilibrium };
