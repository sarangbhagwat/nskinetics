// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Distillation lab: studies built on the McCabe-Thiele core (the reflux
// trade-off, the approach to the azeotrope) and the CSV export. Pure, no DOM.

import { designColumn, totalReflux, STATUS, stageTable } from './dl_mt.js';
import { estimatePerformance } from './dl_plant.js';
import { massFrac } from './dl_eq.js';

/** R/Rmin grid for the trade-off charts: dense near 1. */
export function kGrid(kMax = 3, n = 36) {
  const out = [];
  for (let i = 0; i < n; i++) {
    const t = i / (n - 1);
    out.push(1 + 0.01 + (kMax - 1.01) * t * t);
  }
  return out;
}

/**
 * Stages and duties along R/Rmin for the current specs (everything but R held).
 * Returns {points: [{k, R, N, Qr_MW, Qc_MW, status}], Nmin, fenske, RminPinch, kPinch}.
 */
export function refluxTradeoff(pc, spec, { kMax = 3, n = 36 } = {}) {
  const base = designColumn(pc.eq, { ...spec, R: undefined, k: 1.2 });
  const points = [];
  if (base.status === STATUS.BAD_SPEC || base.status === STATUS.AZEOTROPE) return { points, base };
  for (const k of kGrid(kMax, n)) {
    const d = designColumn(pc.eq, { ...spec, R: undefined, k }, { pinch: false });
    const below = base.Rmin_pinch > 0 && d.R <= base.Rmin_pinch;
    const est = d.N != null ? estimatePerformance(pc, d) : null;
    points.push({ k, R: d.R, N: below || d.N == null ? null : d.N, status: below ? STATUS.BELOW_MIN_REFLUX : d.status,
      Qr_MW: est?.Qr_MW ?? null, Qc_MW: est?.Qc_MW ?? null });
  }
  const tr = totalReflux(pc.eq, spec);
  return { points, base, Nmin: tr.N, NminFrac: tr.Nfrac, fenske: tr.fenske, totalReflux: tr,
    RminPinch: base.Rmin_pinch, kPinch: base.Rmin > 0 ? base.Rmin_pinch / base.Rmin : null };
}

/**
 * Why distillation stops at the azeotrope: for distillate specs approaching
 * the curve's crossing of y = x, the minimum stages (total reflux), the
 * minimum reflux (pinch) and the stages at 1.2 x that minimum.
 */
export function azeotropeStudy(eq, spec, { n = 24 } = {}) {
  const xaz = eq.crossing;
  if (xaz == null) return null;
  const lo = Math.min(spec.y_top, xaz - 0.05);
  const pts = [];
  for (let i = 0; i < n; i++) {
    // geometric approach: gaps to the azeotrope from (xaz - lo) down to 1e-4
    const gap = Math.exp(Math.log(xaz - lo) + (Math.log(1e-4) - Math.log(xaz - lo)) * (i / (n - 1)));
    const yTop = xaz - gap;
    const tr = totalReflux(eq, { x_bot: spec.x_bot, y_top: yTop }, { maxSteps: 2000 });
    const d = designColumn(eq, { ...spec, y_top: yTop, R: undefined, k: 1, RminFloor: 0 }, { maxSteps: 400 });
    let N12 = null, R12 = null;
    if (d.Rmin_pinch > 0 && Number.isFinite(d.Rmin_pinch)) {
      R12 = 1.2 * d.Rmin_pinch;
      const d12 = designColumn(eq, { ...spec, y_top: yTop, R: R12, RminFloor: 0 }, { maxSteps: 400, pinch: false });
      N12 = d12.N;
    }
    pts.push({ y_top: yTop, gap, Nmin: tr.N === Infinity ? null : tr.N, RminPinch: d.Rmin_pinch ?? null, R12, N12,
      alphaTop: eq.alpha(yTop) });
  }
  return { x_az: xaz, T_az: eq.azeotrope?.T ?? null, points: pts };
}

/** Relative volatility along x, for the azeotrope view. */
export function alphaCurve(eq, { n = 120, from = 0, to = 1 } = {}) {
  const x = [], a = [];
  for (let i = 0; i <= n; i++) {
    const xi = from + ((to - from) * i) / n;
    x.push(xi); a.push(eq.alpha(Math.min(Math.max(xi, 1e-7), 1 - 1e-7)));
  }
  return { x, alpha: a };
}

/** CSV of a construction's stages (top first), with a comment header. */
export function stagesCSV(d, pc, { label = 'design', scenario = '' } = {}) {
  const rows = stageTable(d);
  if (!rows.length) return '';
  const [LK, HK] = pc.LHK;
  const lines = [
    `# ${pc.unit.label} ${pc.unit.name}; scenario ${scenario}; ${label}`,
    `# One row per equilibrium step (top first). BioSTEAM counts N = steps + 1 = ${d.N} theoretical stages and numbers step j from the reboiler as stage N - j from the top; light key ${LK}, heavy key ${HK}; mole fractions on the ${LK}+${HK} basis`,
    `# x_D=${d.spec.y_top}, x_B=${d.spec.x_bot}, z_F=${d.spec.zf}, q=${d.q}, R=${d.R}, Rmin=${d.Rmin}, N=${d.N}, feed stage from top=${d.feed?.fromTop ?? ''}${d.valid === false ? `; not a textbook construction: ${d.reason}` : ''}`,
    'stage_from_top,step_from_reboiler,section,x_liquid,y_vapour,T_K,w_liquid_mass_fraction,x_next_on_operating_line',
  ];
  for (const r of [...rows].reverse()) {
    lines.push([r.fromTop, r.step, r.section, fmt(r.x), fmt(r.y), r.T == null ? '' : r.T.toFixed(3),
      fmt(massFrac(r.x, pc.MW[0], pc.MW[1])), fmt(r.xNext)].join(','));
  }
  return lines.join('\n') + '\n';
}
const fmt = (v) => (v == null ? '' : Number(v.toPrecision(6)).toString());
