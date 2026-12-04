// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Distillation lab, McCabe-Thiele tab: the text of the view (readout rows,
// stage-table caption, step counter, design message, present-mode strip,
// diagram title) as plain strings, computed from a column and a design.
// No DOM: dl_view_mt.js renders it, tests/dl.test.mjs sweeps it for
// "null", "NaN", "undefined", "Infinity" and negative counts.
//
//   mtText(pc, cur, {edited, sid, edits, stepLimit}) -> {rows, footer, counting,
//          stepInfo, caption, designMsg, strip, title, noStages}
//   sliderBounds(pc) -> {k, R, y_top, x_bot, q, zf: {min, max}}  ranges of "design it yourself"

import { comp, wt, MW, sig, units, kmolh, DASH } from './dl_ui.js';
import { minimumStagesSummary, COUNTING, STATUS, sig as gsig0 } from './dl_mt.js';
import { massFrac } from './dl_eq.js';

const gsig = (v, ...a) => (v == null || !Number.isFinite(v) ? DASH : gsig0(v, ...a));
const EDIT_LABEL = { k: 'R/Rmin', R: 'R', y_top: 'x_D', x_bot: 'x_B', q: 'q', zf: 'z_F' };

/**
 * Why a design has no finite number of stages (null when it has one). The
 * teaching point comes first: at or below minimum reflux the operating line
 * pinches the equilibrium curve, and the steps there shrink to nothing.
 */
export function noStagesReason(d) {
  if (!d || d.N != null) return null;
  switch (d.status) {
    case STATUS.BELOW_MIN_REFLUX:
      return 'No finite number of stages: at or below minimum reflux the operating line pinches the equilibrium curve. Near the pinch each step gains almost nothing, so the staircase never reaches the other end; raise R above the minimum.';
    case STATUS.TOO_MANY:
      return 'No practical number of stages: one section needs more than 100 (BioSTEAM stops there too). Raise the reflux or relax the purity.';
    case STATUS.AZEOTROPE:
      return 'No finite number of stages: x_D is at or past the azeotrope, where the vapour has the same composition as the liquid and a stage enriches nothing.';
    case STATUS.BAD_SPEC:
      return 'No column: these specifications are impossible (see the message under the diagram).';
    default:
      return 'No finite number of stages for these specifications.';
  }
}

/** Nmin on N's basis (steps + 1), with Fenske and fractional stepping converted to the same basis. */
export function nminNote(p, y) {
  if (!p) return 'same count as N (steps + 1)';
  const one = (m) => `Fenske ${sig(m.fenskeAsN, 3)}, fractional stepping ${sig(m.stepsFrac + 1, 3)}`;
  return `same count as N (steps + 1): ${p.steps} equilibrium steps + 1. On this basis ${one(p)}${y ? `; yours ${one(y)}` : ''}`;
}

/**
 * Ranges of the "design it yourself" sliders (typed values are held to them).
 * R/Rmin starts at 1 on purpose: at 1 the operating line touches the curve and
 * the lab shows that no finite number of stages does the job (the pinch).
 * Where BioSTEAM's enforced Rmin floor lies above the pinch, R/Rmin may go
 * down to 0.9 of the pinch, again to show it.
 */
export function sliderBounds(pc) {
  const mt = pc.mt;
  const kPinch = pc.design.Rmin_pinch > 0 ? pc.design.Rmin_pinch / pc.design.Rmin : 0;
  const kMin = pc.floorActive && kPinch > 0 ? Math.max(0.3, Math.floor(kPinch * 0.9 * 100) / 100) : 1;
  const cross = pc.eq.crossing;
  return {
    k: { min: kMin, max: 4 },
    R: { min: Math.max(1e-3, pc.design.Rmin * kMin * 0.5), max: pc.design.Rmin * 6 },
    y_top: { min: Math.min(mt.zf * 1.02 + 1e-6, mt.y_top), max: Math.min(0.99999, cross != null ? cross + 0.01 : 0.9999) },
    x_bot: { min: 1e-7, max: mt.zf * 0.95 },
    q: { min: -0.5, max: 1.6 },
    zf: { min: Math.max(mt.x_bot * 1.5, 1e-6), max: mt.y_top * 0.98 },
  };
}

const pinchTxt = (v) => (v === 0 ? '0 (no pinch)' : v == null ? DASH : gsig(v));
const count = (v) => (Number.isInteger(v) && v >= 0 ? String(v) : DASH);

/**
 * All text of the McCabe-Thiele tab for one column and one design.
 * cur: {design, est, trade, spec}; opts: {edited, sid, edits, stepLimit}
 */
export function mtText(pc, cur, { edited = false, sid = '', edits = {}, stepLimit = null } = {}) {
  const e = pc.extra, d = cur.design, est = cur.est, mt = pc.mt;
  const [LK] = pc.LHK;
  const pE = pc.calibration.E;
  const none = noStagesReason(d);
  const needsN = none ? 'needs a finite number of stages' : null;
  const rows = [
    ['Theoretical stages N', count(e.theoretical_stages), d.N != null ? count(d.N) : DASH,
      none && edited ? 'yours: none finite (see the note above the table)' : `BioSTEAM’s count: ${count(e.theoretical_stages - 1)} equilibrium steps + 1`],
    ['Actual trays', count(e.actual_stages), est?.Nactual != null ? `≈ ${count(est.Nactual)} (±1, estimate)` : DASH,
      `from N by BioSTEAM’s rule, efficiency ${Math.round(pE * 100)} % (N/actual ${Math.round(e.stage_efficiency * 100)} %)${edited ? (needsN ? `; yours ${needsN}` : '. Yours uses the plant’s efficiency: BioSTEAM recomputes it per section (O’Connell) from liquid viscosities the data do not carry, so it can differ by one tray') : ''}`],
    ['Feed stage (from top)', count(e.theoretical_feed_stage), d.N != null && d.feed?.fromTop != null ? count(d.feed.fromTop) : DASH, edited && needsN ? `on N’s count; yours ${needsN}` : 'on N’s count'],
    ['Reflux ratio R', gsig(mt.R), gsig(d.R)],
    ['Rmin used (BioSTEAM)', gsig(mt.Rmin), gsig(d.Rmin), pc.floorActive ? 'enforced floor' : 'q-line intersection'],
    ['R / Rmin', gsig(mt.k), d.k != null ? gsig(d.k) : DASH],
    ['Rmin, pinch check', pinchTxt(pc.design.Rmin_pinch), pinchTxt(d.Rmin_pinch), 'smallest R whose lines clear the curve'],
    ['Nmin at total reflux', count(pc.plantTotalReflux?.N), edited ? count(cur.trade?.Nmin) : null, nminNote(minimumStagesSummary(pc.plantTotalReflux), edited ? minimumStagesSummary(cur.trade?.totalReflux) : null)],
    ['Feed quality q', gsig(mt.q_feed ?? mt.q), gsig(d.spec.q)],
    [`Feed z_F (${LK})`, comp(mt.zf), comp(d.spec.zf)],
    ['Distillate x_D', `${comp(mt.y_top)} · ${wt(massFrac(mt.y_top, pc.MW[0], pc.MW[1]))}`, `${comp(d.spec.y_top)} · ${wt(massFrac(d.spec.y_top, pc.MW[0], pc.MW[1]))}`],
    ['Bottoms x_B', `${comp(mt.x_bot)} · ${wt(massFrac(mt.x_bot, pc.MW[0], pc.MW[1]))}`, `${comp(d.spec.x_bot)} · ${wt(massFrac(d.spec.x_bot, pc.MW[0], pc.MW[1]))}`],
    ['Distillate flow', kmolh(e.distillate_kmol_per_h), kmolh(est?.D)],
    ['Condenser duty', MW(Math.abs(e.condenser_duty)), est?.Qc != null ? MW(Math.abs(est.Qc)) : DASH, pc.partial ? 'partial condenser' : 'total condenser'],
    ['Reboiler duty', MW(e.reboiler_duty), est?.Qr != null ? MW(est.Qr) : est?.reboilerNone ? 'none possible' : DASH, est?.reboilerNone ? `the energy balance asks for ${MW(est.Qr_balance)}: the feed brings more vapour than the column can use, so these specs fail with this feed` : null],
    ['Diameter', units(e.diameter, 'm'), units(est?.diameter, 'm')],
    ['Height', units(e.height, 'm'), est?.height != null ? `≈ ${units(est.height, 'm')} (±1 tray, estimate)` : DASH,
      edited ? (needsN ? `from the tray count; yours ${needsN}` : `from the estimated tray count; one tray adds ${units(pc.calibration.TS, 'm')}`) : null],
  ];
  const footer = edited
    ? 'Your design is computed by the lab, not by BioSTEAM. Theoretical stages, Rmin, R and feed stage follow BioSTEAM’s McCabe–Thiele method (checked against live BioSTEAM runs at changed reflux: identical). Actual trays and height (±1 tray), duties, flows and diameter are estimates scaled from the plant (its tray efficiency, constant molar overflow, its latent heat per kmol condensed and its enthalpy balance).'
    : `Mole fractions of ${LK} on the ${pc.LHK.join('+')} basis; mass fractions after the dot. Plant values as exported by BioSTEAM for scenario ${sid}.`;

  // step counter under the diagram
  const st = d.stages;
  const nSteps = st ? Math.max(0, st.y.length - 1) : 0;
  let stepInfo = '';
  if (st && nSteps > 0) {
    if (stepLimit != null) stepInfo = `step ${Math.min(stepLimit, nSteps)} of ${nSteps}${d.N == null ? ' drawn' : ''} from the reboiler`;
    else stepInfo = d.N != null ? `${nSteps} steps, N = ${d.N}` : `${nSteps} steps drawn, no finite N (the staircase stalls)`;
  }

  // stage table
  const caption = d.N != null
    ? `${d.N - 1} equilibrium steps of ${pc.unit.label}, top first (BioSTEAM’s N = ${d.N}). x, y: mole fraction ${LK}. Focus a row to find the stage on the diagram.`
    : null;

  // the message under the sliders
  let designMsg = null;
  if (edited) {
    const changed = Object.keys(edits).map((k) => EDIT_LABEL[k] ?? k).join(', ');
    let body;
    if (d.N != null && (d.status === STATUS.OK || d.status === STATUS.NOT_TEXTBOOK)) {
      body = `${d.N} theoretical stages (plant ${count(e.theoretical_stages)}), about ${est?.Nactual != null ? count(est.Nactual) : DASH} actual trays (plant ${count(e.actual_stages)}, estimate ±1), reboiler ${est?.Qr_MW != null ? `${sig(est.Qr_MW, 3)} MW` : DASH} (plant ${sig(e.reboiler_duty / 3.6e6, 3)} MW, estimate).`;
      if (est?.reboilerNone) body += ' But the feed is so hot that the energy balance asks for a negative reboiler duty: it brings more vapour than the stripping section can carry, so these specs cannot be met with this feed (lower q is a hotter feed; q < 0 is superheated vapour).';
    } else {
      body = none ?? 'No feasible column: see the message under the diagram.';
      if (d.status === STATUS.BELOW_MIN_REFLUX && d.Rmin_pinch > 0 && d.R != null) body += ` Here R = ${gsig(d.R)} and the pinch needs R > ${gsig(d.Rmin_pinch)}.`;
    }
    designMsg = `Changed: ${changed}. ${body}`;
  }

  const strip = [
    ['N', d.N != null ? count(d.N) : 'no finite N'], ['feed stage', d.N != null && d.feed?.fromTop != null ? count(d.feed.fromTop) : DASH], ['R', gsig(d.R)], ['R/Rmin', d.k != null ? gsig(d.k) : DASH],
    ['x_D', comp(d.spec.y_top)], ['x_B', comp(d.spec.x_bot)], ['reboiler', est?.Qr != null ? MW(est.Qr) : DASH],
  ];
  const title = d.N != null
    ? `McCabe-Thiele diagram of ${pc.unit.label}: ${d.N} theoretical stages, feed stage ${d.feed?.fromTop ?? DASH} from the top, R = ${gsig(d.R)}.`
    : `McCabe-Thiele diagram of ${pc.unit.label}: no finite number of stages at R = ${gsig(d.R)}.`;

  return { rows, footer, counting: COUNTING, stepInfo, caption, designMsg, strip, title, noStages: none };
}
