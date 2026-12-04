// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Distillation lab: the McCabe-Thiele design of a binary column, written to
// follow BioSTEAM's `BinaryDistillation._run_McCabeThiele` step for step, so
// that the lab redraws what the plant model solved and responds to a changed
// specification the way the plant model would. Pure, no DOM; importable in
// node (tests/dl.test.mjs).
//
// Conventions (all compositions: light-key mole fraction, keys-only basis):
//   q-line          y = q/(q-1) x - zf/(q-1)          (BioSTEAM nudges q = 1 to 0.9999)
//   rectifying line y = R/(R+1) x + y_top/(R+1)         (through (y_top, y_top))
//   stripping line  through (x_bot, x_bot) and the intersection (x_m, y_m)
//                   of the rectifying line with the q-line
//   Rmin (BioSTEAM) from the q-line/equilibrium intersection (x*, y*):
//                   m = (y* - y_top)/(x* - y_top), Rmin = m/(1 - m),
//                   raised to the enforced floor Rmin_floor when below it
//   stepping        from the reboiler (x_bot, x_bot) up to the equilibrium
//                   curve and across to the stripping line while x < x_m
//                   (the step that passes x_m is clipped to x_m), then that
//                   last x is replaced by the rectifying line's x at the same
//                   y (0.99999 if it lands beyond 1), then up and across the
//                   rectifying line until x reaches y_top (clipped to y_top).
//                   N theoretical = number of x points INCLUDING the
//                   reboiler point; feed stage from the top = N - i, i the
//                   last step whose vapour straddles y_m.
//   At most 100 steps per section (BioSTEAM raises "stages > 100").

import { alphaOf } from './dl_eq.js';
import { sci, DASH } from './dl_fmt.js';

export const MAX_STEPS_PER_SECTION = 100;
export const Q_NUDGE = 1e-4;

export const STATUS = Object.freeze({
  OK: 'ok',                       // a construction like BioSTEAM's
  NOT_TEXTBOOK: 'not_textbook',   // stepped, but not a textbook construction (see reason)
  BELOW_MIN_REFLUX: 'below_min_reflux', // R at or below the pinch minimum: infinite stages
  TOO_MANY: 'too_many_stages',    // more than 100 steps in a section
  AZEOTROPE: 'beyond_azeotrope',  // distillate spec at or past the azeotrope
  BAD_SPEC: 'bad_spec',           // x_bot < zf < y_top violated, or out of (0, 1)
});

/** The feed quality BioSTEAM uses (q = 1 is nudged to 1 - 1e-4). */
export const nudgeQ = (q) => (Math.abs(q - 1) < Q_NUDGE ? 1 - Q_NUDGE : q);

export function qLine(q, zf) {
  const qq = nudgeQ(q);
  return { q: qq, slope: qq / (qq - 1), intercept: -zf / (qq - 1) };
}

/** Root of f on [a, b] by bisection (f(a), f(b) of opposite sign), else null. */
export function bisect(f, a, b, { tol = 1e-13, iter = 200 } = {}) {
  let fa = f(a), fb = f(b);
  if (!Number.isFinite(fa) || !Number.isFinite(fb)) return null;
  if (fa === 0) return a;
  if (fb === 0) return b;
  if (fa * fb > 0) return null;
  for (let i = 0; i < iter && b - a > tol; i++) {
    const m = 0.5 * (a + b), fm = f(m);
    if (fm === 0) return m;
    if (fa * fm < 0) { b = m; fb = fm; } else { a = m; fa = fm; }
  }
  return 0.5 * (a + b);
}

/**
 * BioSTEAM's minimum reflux: where the q-line meets the equilibrium curve.
 * Returns {Rmin (raw, may be negative), x, y, ok}.
 */
export function rminIntersection(eq, { q, zf, y_top }) {
  const ql = qLine(q, zf);
  const f = (x) => ql.slope * x + ql.intercept - eq.y(x);
  // brentq on [0, 1] in BioSTEAM; scan for the first sign change so that a
  // second root past an azeotrope cannot be picked
  let x0 = 0, f0 = f(0), xr = null;
  const n = 400;
  for (let i = 1; i <= n && xr == null; i++) {
    const x1 = i / n, f1 = f(x1);
    if (f0 === 0) xr = x0;
    else if (f0 * f1 <= 0) xr = bisect(f, x0, x1);
    x0 = x1; f0 = f1;
  }
  if (xr == null) return { Rmin: null, x: null, y: null, ok: false };
  const yr = ql.slope * xr + ql.intercept;
  const m = (yr - y_top) / (xr - y_top);
  return { Rmin: m / (1 - m), x: xr, y: yr, m, ok: true };
}

/** Operating lines for a reflux ratio R (BioSTEAM's construction). */
export function operatingLines({ q, zf, y_top, x_bot, R }) {
  const qq = nudgeQ(q);
  const m1 = R / (R + 1);
  const b1 = y_top - m1 * y_top;
  const y_m = (qq * b1 + m1 * zf) / (qq - m1 * (qq - 1));
  const x_m = (y_m - b1) / m1;
  const m2 = (x_bot - y_m) / (x_bot - x_m);
  const b2 = y_m - m2 * x_m;
  return {
    q: qq,
    rectifying: { slope: m1, intercept: b1 },
    stripping: { slope: m2, intercept: b2 },
    qline: { slope: qq / (qq - 1), intercept: -zf / (qq - 1) },
    x_m, y_m,
  };
}

/**
 * Where (if anywhere) the operating lines of reflux R touch or cross the
 * equilibrium curve between x_bot and y_top. Returns null when they stay
 * strictly below it, else {x, y, section: 'stripping' | 'rectifying'}.
 */
export function operatingLinesCross(eq, spec, R) {
  if (!(R > 0)) return { x: spec.x_bot, y: spec.x_bot, section: 'stripping' };
  const L = operatingLines({ ...spec, R });
  const { x_bot, y_top } = spec;
  if (!(L.x_m > x_bot) || !(L.x_m < y_top + 1e-12)) {
    // intersection outside the column range: the lines are not a valid pair
    return { x: Math.min(Math.max(L.x_m, x_bot), y_top), y: L.y_m, section: 'feed' };
  }
  const nS = 240, nR = 240;
  const lb = Math.log(Math.max(x_bot, 1e-12)), lm = Math.log(L.x_m);
  for (let i = 1; i <= nS; i++) {
    const x = Math.exp(lb + ((lm - lb) * i) / nS);
    const yo = L.stripping.slope * x + L.stripping.intercept;
    if (yo >= eq.y(x)) return { x, y: yo, section: i === nS ? 'feed' : 'stripping' };
  }
  for (let i = 0; i < nR; i++) {
    const x = L.x_m + ((y_top - L.x_m) * i) / nR;
    const yo = L.rectifying.slope * x + L.rectifying.intercept;
    if (yo >= eq.y(x)) return { x, y: yo, section: i === 0 ? 'feed' : 'rectifying' };
  }
  return null;
}

/**
 * The geometric minimum reflux: the smallest R whose operating lines stay
 * below the equilibrium curve from x_bot to y_top. It equals the
 * intersection value when the pinch is at the feed, and exceeds it when the
 * curve pinches elsewhere first (the tangent pinch of ethanol-water's
 * inflected curve). Returns {Rmin, pinch: {x, y, section, kind}}.
 */
export function rminPinch(eq, spec, { Rmax = 1e4 } = {}) {
  if (!operatingLinesCross(eq, spec, 1e-9)) return { Rmin: 0, pinch: null };
  if (operatingLinesCross(eq, spec, Rmax)) return { Rmin: Infinity, pinch: operatingLinesCross(eq, spec, Rmax) };
  let lo = 1e-9, hi = 1;
  while (operatingLinesCross(eq, spec, hi) && hi < Rmax) hi *= 2;
  for (let i = 0; i < 60 && (hi - lo) > 1e-7 * hi; i++) {
    const m = 0.5 * (lo + hi);
    if (operatingLinesCross(eq, spec, m)) lo = m; else hi = m;
  }
  const pinch = operatingLinesCross(eq, spec, lo) || null;
  if (pinch) pinch.kind = pinch.section === 'feed' ? 'feed pinch (q-line meets the curve)' : `tangent pinch in the ${pinch.section} section`;
  return { Rmin: hi, pinch };
}

/**
 * Step off stages exactly as BioSTEAM does. lines from operatingLines().
 * Returns {x, y, T, error: null | 'too_many' | 'stall', section}.
 */
export function stepStages(eq, lines, { x_bot, y_top }, { maxSteps = MAX_STEPS_PER_SECTION } = {}) {
  const { rectifying: r, stripping: s, x_m } = lines;
  const rs = (y) => (y - r.intercept) / r.slope;
  const ss = (y) => (y - s.intercept) / s.slope;
  const x = [x_bot], y = [x_bot], T = [];
  let error = null, section = 'stripping';
  const run = (op, limit) => {
    let i = 0, xi = x[x.length - 1];
    while (xi < limit) {
      if (i > maxSteps) { error = 'too_many'; return; }
      i++;
      const yi = eq.y(xi);
      T.push(eq.T(xi)); y.push(yi);
      let xn = op(yi);
      if (xn > limit) xn = limit;
      if (!(xn > xi + 1e-15)) { x.push(xn); error = 'stall'; return; }
      x.push(xn); xi = xn;
    }
  };
  run(ss, x_m);
  if (!error) {
    const xi = rs(y[y.length - 1]);
    x[x.length - 1] = xi < 1 ? xi : 0.99999;
    section = 'rectifying';
    run(rs, y_top);
  }
  return { x, y, T, error, section };
}

/** BioSTEAM's feed stage: theoretical feed stage counted from the top, and the index of the switch. */
export function feedStage(stages, y_m) {
  const N = stages.x.length;
  let fs = Math.ceil(N / 2);
  for (let i = 0; i < stages.y.length - 1; i++) {
    if (stages.y[i] < y_m && y_m < stages.y[i + 1]) fs = i + 1;
  }
  return { fromTop: N - fs, index: fs };
}

/** The exporter's validity test (export_plant_data.mccabe_thiele), in plain words. */
export function validity({ x }, { y_top, R }) {
  const fmt3 = (v) => Number(v).toPrecision(3).replace(/\.?0+$/, '').replace(/\.?0+e/, 'e');
  for (let i = 1; i < x.length; i++) if (!(x[i] > x[i - 1])) return { valid: false, reason: 'the steps do not advance monotonically', code: 'not_monotonic' };
  if (Math.max(...x) >= 0.99998 && y_top < 0.9999) {
    return { valid: false, code: 'reboiled_stripper',
      reason: `reflux ratio ${fmt3(R)}: the rectifying line is nearly flat, the switch to it at the feed stage lands beyond x = 1 and BioSTEAM clips it to 0.99999; the column is in effect a reboiled stripper, so only the steps below the last one are meaningful` };
  }
  if (x[x.length - 1] > y_top + 1e-6) {
    return { valid: false, code: 'overshoot',
      reason: `the step that switches to the rectifying line lands at x = ${fmt3(x[x.length - 1])}, beyond the distillate composition y_top = ${fmt3(y_top)}; the steps below the last one are meaningful` };
  }
  return { valid: true, reason: null, code: null };
}

/** The stage-counting convention, stated once and shown wherever counts sit side by side. */
export const COUNTING = 'Stage counts: N is BioSTEAM\u2019s count, the points of the McCabe\u2013Thiele staircase = equilibrium steps + 1 (feed stage, actual trays and the N/actual efficiency are on this basis, as in the flowsheet). Fenske and the fractional stepping count equilibrium steps; next to N the lab adds 1 to put them on N\u2019s count.';

/**
 * Minimum stages at total reflux on both bases, for a readout:
 * {N (BioSTEAM count), steps, stepsFrac, fenske (steps basis), fenskeAsN = fenske + 1}.
 */
export function minimumStagesSummary(tr) {
  if (!tr || tr.status !== 'ok') return null;
  return { N: tr.N, steps: tr.steps, stepsFrac: tr.Nfrac, fenske: tr.fenske.Nmin, fenskeAsN: tr.fenske.Nmin + 1 };
}

/**
 * Minimum stages at total reflux: (a) stepping between the curve and y = x,
 * (b) Fenske with the geometric mean of alpha at the two ends.
 *
 * Counting convention (one for the whole lab, see COUNTING):
 *   N       BioSTEAM's count, the points of the staircase = equilibrium steps + 1
 *   steps   equilibrium steps (each step is one theoretical stage, reboiler included)
 *   Nfrac   steps with a fractional last step
 *   fenske.Nmin  Fenske's minimum, which counts equilibrium steps (same basis as steps/Nfrac)
 */
export function totalReflux(eq, { x_bot, y_top }, { maxSteps = 400 } = {}) {
  const x = [x_bot], y = [x_bot];
  let xi = x_bot, status = 'ok';
  for (let i = 0; xi < y_top; i++) {
    if (i >= maxSteps) { status = 'too_many'; break; }
    const yi = eq.y(xi);
    y.push(yi);
    let xn = yi;
    if (!(xn > xi + 1e-15)) { status = 'pinch'; x.push(xn); break; }
    if (xn > y_top) xn = y_top;
    x.push(xn); xi = xn;
  }
  // fractional count: the last step only part-way to y_top
  let frac = x.length - 1;
  if (status === 'ok' && x.length > 2) {
    const a = x[x.length - 2], full = y[y.length - 1];
    if (full > a) frac = x.length - 2 + (y_top - a) / (full - a);
  }
  const aTop = eq.alpha(Math.min(y_top, 1 - 1e-9)), aBot = eq.alpha(Math.max(x_bot, 1e-12));
  const aAvg = Math.sqrt(aTop * aBot);
  const sep = Math.log((y_top / (1 - y_top)) * ((1 - x_bot) / x_bot));
  const fenske = aAvg > 1 ? sep / Math.log(aAvg) : Infinity;
  return { N: status === 'ok' ? x.length : Infinity, steps: status === 'ok' ? x.length - 1 : Infinity, Nfrac: status === 'ok' ? frac : Infinity, stages: { x, y }, status,
    fenske: { Nmin: fenske, alphaTop: aTop, alphaBottom: aBot, alphaMean: aAvg } };
}

/**
 * Actual trays from theoretical stages, BioSTEAM's rule:
 * N_rect = ceil((f - 0.5)/E), N_strip = ceil((N - f + 0.5)/E), f the
 * theoretical feed stage from the top.
 */
export function actualStages(N, feedFromTop, E) {
  if (!(E > 0) || !Number.isFinite(N)) return null;
  const mid = feedFromTop - 0.5;
  return Math.ceil(mid / E - 1e-9) + Math.ceil((N - mid) / E - 1e-9);
}

/**
 * A single overall efficiency that reproduces the plant's actual tray count
 * with the rule above (BioSTEAM computes one per section with O'Connell's
 * correlation from viscosities the data do not carry). Returns the middle
 * of the interval of E that gives exactly N_actual, or N/N_actual if none.
 */
export function effectiveEfficiency(N, feedFromTop, Nactual) {
  if (!(Nactual > 0)) return null;
  const ok = [];
  for (let i = 1; i <= 2000; i++) {
    const E = i / 2000;
    if (actualStages(N, feedFromTop, E) === Nactual) ok.push(E);
  }
  if (!ok.length) return N / Nactual;
  return 0.5 * (ok[0] + ok[ok.length - 1]);
}

/** Tower height [m] from actual trays and tray spacing [m] (BioSTEAM: TS (N-2) + 1.2672 m top + 3 m sump, then x 3.28 ft/m and back). */
export function towerHeight(Nactual, TS = 0.45) {
  if (!(Nactual > 0)) return null;
  const H = TS * Math.max(Nactual - 2, 0) + 1.2672 + 3.0;   // m, compute_tower_height(TS, N-2)
  return H * 3.28 * 0.3048;                                   // BioSTEAM's ft conversion, exporter's ft->m
}

/**
 * The whole design for one set of specifications.
 * spec: {y_top, x_bot, zf, q, R? | k?, RminFloor?}
 *   k is R / Rmin with Rmin = max(intersection value, RminFloor), as in BioSTEAM.
 */
export function designColumn(eq, spec, { maxSteps = MAX_STEPS_PER_SECTION, pinch = true } = {}) {
  const { y_top, x_bot, zf } = spec;
  const q = nudgeQ(spec.q);
  const out = { spec: { ...spec }, q, status: STATUS.OK, messages: [], stages: null, N: null, feed: null };
  const bad = (msg) => { out.status = STATUS.BAD_SPEC; out.messages.push(msg); return out; };
  if (!(x_bot > 0 && x_bot < 1 && y_top > 0 && y_top < 1 && zf > 0 && zf < 1)) return bad('Compositions must lie strictly between 0 and 1.');
  if (!(x_bot < zf)) return bad(`The bottoms spec x_B = ${g(x_bot)} must be below the feed composition z_F = ${g(zf)}: a column cannot put more light key in the bottoms than it is fed.`);
  if (!(zf < y_top)) return bad(`The distillate spec x_D = ${g(y_top)} must be above the feed composition z_F = ${g(zf)}: otherwise there is nothing to enrich.`);
  if (!Number.isFinite(q)) return bad('Feed quality q must be a number.');
  if (eq.crossing != null && y_top >= eq.crossing) {
    out.status = STATUS.AZEOTROPE;
    out.messages.push(`x_D = ${g(y_top)} is at or past the azeotrope (x = ${g(eq.crossing, 4)} on this curve): there the vapour has the same composition as the liquid (alpha = 1), so no number of stages can enrich it further.`);
    return out;
  }
  const inter = rminIntersection(eq, { q, zf, y_top });
  out.Rmin_intersection = inter.Rmin;
  out.intersection = inter;
  out.RminFloor = spec.RminFloor ?? 0;
  out.Rmin = inter.ok ? Math.max(inter.Rmin, out.RminFloor) : out.RminFloor;
  out.floorActive = inter.ok && inter.Rmin < out.RminFloor;
  const R = spec.R != null ? spec.R : (spec.k ?? 1.2) * out.Rmin;
  out.R = R;
  out.k = out.Rmin > 0 ? R / out.Rmin : null;
  if (pinch) {
    const p = rminPinch(eq, { q, zf, y_top, x_bot });
    out.Rmin_pinch = p.Rmin;
    out.pinch = p.pinch;
  }
  if (!(R > 0)) {
    out.status = STATUS.BELOW_MIN_REFLUX;
    out.messages.push('The reflux ratio must be positive: with no liquid returned the rectifying line is flat and no stage can be stepped.');
    return out;
  }
  const lines = operatingLines({ q, zf, y_top, x_bot, R });
  out.lines = lines;
  out.x_m = lines.x_m; out.y_m = lines.y_m;
  if (pinch && out.Rmin_pinch > 0 && R <= out.Rmin_pinch * (1 + 1e-6)) {
    out.status = STATUS.BELOW_MIN_REFLUX;
    out.messages.push(`R = ${g(R)} is at or below the minimum reflux of ${g(out.Rmin_pinch)} (${out.pinch?.kind ?? 'pinch'} near x = ${g(out.pinch?.x ?? 0)}): an operating line touches the equilibrium curve, the steps shrink to nothing there and the column would need infinitely many stages.`);
  }
  const st = stepStages(eq, lines, { x_bot, y_top }, { maxSteps });
  out.stages = st;
  if (st.error === 'too_many' && out.status === STATUS.OK) {
    out.status = STATUS.TOO_MANY;
    out.messages.push(`More than ${maxSteps} stages in the ${st.section} section: the design is impractical (BioSTEAM stops here too, with "stages > 100"). Raise the reflux or relax the purity.`);
  } else if (st.error === 'stall' && out.status === STATUS.OK) {
    out.status = STATUS.BELOW_MIN_REFLUX;
    out.messages.push('The operating line meets the equilibrium curve: the staircase stalls in a pinch. Raise the reflux ratio.');
  }
  if (!st.error) {
    out.N = st.x.length;
    out.feed = feedStage(st, lines.y_m);
    const v = validity(st, { y_top, R });
    out.valid = v.valid; out.reason = v.reason; out.reasonCode = v.code;
    if (!v.valid && out.status === STATUS.OK) out.status = STATUS.NOT_TEXTBOOK;
  }
  return out;
}

/**
 * One row per equilibrium step, bottom (reboiler) first. Step j (1-based)
 * goes up from x[j-1] to the curve: its liquid is x[j-1], its vapour y[j],
 * its temperature T[j-1]. BioSTEAM numbers it N - j from the top (N = the
 * number of staircase points, i.e. steps + 1), which is also how it counts
 * the feed stage. Section: steps below the feed step strip, steps above it
 * rectify; step 1 is the reboiler.
 */
export function stageTable(design) {
  const st = design?.stages;
  if (!st || st.x.length < 2) return [];
  const N = st.x.length, rows = [];
  const fs = design.feed?.index ?? null;
  for (let j = 1; j < N && j < st.y.length; j++) {
    rows.push({
      step: j, fromTop: N - j,
      x: st.x[j - 1], y: st.y[j], T: st.T[j - 1] ?? null,
      xNext: st.x[j],                     // where the step lands on the operating line
      section: j === 1 ? 'reboiler' : fs == null ? '' : j < fs ? 'stripping' : j === fs ? 'feed' : 'rectifying',
      feed: fs != null && j === fs,
    });
  }
  return rows;
}

/** N (theoretical) along R/Rmin, for the trade-off chart. */
export function sweepReflux(eq, spec, ks, opts = {}) {
  return ks.map((k) => {
    const d = designColumn(eq, { ...spec, R: undefined, k }, { ...opts, pinch: false });
    return { k, R: d.R, N: d.N, status: d.status, feed: d.feed?.fromTop ?? null };
  });
}

/** Local alpha at each stage point (y over x of the equilibrium step). */
export function stageAlphas(eq, st) {
  return st.x.slice(0, st.y.length - 1).map((x, i) => alphaOf(x, st.y[i + 1]));
}

function g(v, d = 3) {
  if (v == null || !Number.isFinite(v)) return DASH;
  const a = Math.abs(v);
  if (a !== 0 && (a < 1e-3 || a >= 1e5)) return sci(v, d);
  return Number(v.toPrecision(d)).toString();
}
export { g as sig };
