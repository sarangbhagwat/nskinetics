// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Distillation lab: binary vapour-liquid equilibrium read from
// `plant_data.thermo` (the flowsheet's own property package). Pure, no DOM.
//
// Between grid points the curve is read the way the exporter prescribes:
// interpolate the relative volatility alpha = (y/x)/((1-y)/(1-x)) linearly in
// x and set y = alpha x / (1 + (alpha - 1) x). Alpha is smooth and finite at
// both ends (the end values are the infinite-dilution limits), so the dilute
// bottoms the columns make (x ~ 1e-5 to 1e-4) are read correctly, which
// interpolating y itself is not.
//
// Every composition handed to or returned by an equilibrium object is the
// mole fraction of the column's LIGHT KEY on a keys-only (binary) basis. For
// the isobutanol drying column the light key is water, the SECOND species of
// the isobutanol-water system, so x_LK = 1 - x_IBO and alpha_LK = 1/alpha_IBO.

/** Index i with xs[i] <= x <= xs[i+1] (xs increasing), clamped to the grid. */
export function bracket(xs, x) {
  const n = xs.length;
  if (x <= xs[0]) return 0;
  if (x >= xs[n - 1]) return n - 2;
  let lo = 0, hi = n - 1;
  while (hi - lo > 1) {
    const mid = (lo + hi) >> 1;
    if (xs[mid] <= x) lo = mid; else hi = mid;
  }
  return lo;
}

/** Linear interpolation of ys over increasing xs (clamped extrapolation: end segments). */
export function interp(xs, ys, x) {
  const i = bracket(xs, x);
  const x0 = xs[i], x1 = xs[i + 1];
  const t = x1 === x0 ? 0 : (x - x0) / (x1 - x0);
  return ys[i] + t * (ys[i + 1] - ys[i]);
}

/** y of a binary from its relative volatility. */
export const yFromAlpha = (alpha, x) => (alpha * x) / (1 + (alpha - 1) * x);

/** Relative volatility of a point (x, y). */
export const alphaOf = (x, y) => (y / x) / ((1 - y) / (1 - x));

/**
 * The curve record of `thermo` a column stepped on.
 * spec = {system: 'ethanol_water' | 'isobutanol_water', curve: 'vle' | 'homogeneous'}.
 * 'vle' of isobutanol-water is the physical diagram (flat across the gap).
 */
export function curveRecord(thermo, spec) {
  const sys = thermo?.[spec?.system];
  if (!sys) return null;
  const rec = spec.curve === 'homogeneous' ? sys.homogeneous : sys;
  if (!rec?.x?.length || !rec?.relative_volatility?.length) return null;
  return rec;
}

/**
 * Equilibrium object for a column.
 *   spec: {system, curve, x_is_first_species} (the column's extra.mccabe_thiele.equilibrium)
 * Returns {y(x), T(x), alpha(x), xOfY(y), azeotrope, system, curve, lightIsFirst, species, P}
 * or null when the data are missing. x, y in light-key mole fraction.
 */
export function makeEquilibrium(thermo, spec) {
  const rec = curveRecord(thermo, spec);
  if (!rec) return null;
  const sys = thermo[spec.system];
  const first = spec.x_is_first_species !== false;
  const X = rec.x, A = rec.relative_volatility, TT = rec.T;
  const alphaFirst = (xf) => interp(X, A, Math.min(1, Math.max(0, xf)));
  const alpha = first ? (x) => alphaFirst(x) : (x) => 1 / alphaFirst(1 - x);
  const y = (x) => {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    return yFromAlpha(alpha(x), x);
  };
  const T = first ? (x) => interp(X, TT, Math.min(1, Math.max(0, x)))
    : (x) => interp(X, TT, Math.min(1, Math.max(0, 1 - x)));
  // azeotrope in light-key terms
  let azeotrope = null;
  if (spec.system === 'ethanol_water' && sys.azeotrope) {
    const xa = first ? sys.azeotrope.x : 1 - sys.azeotrope.x;
    azeotrope = { x: xa, y: xa, T: sys.azeotrope.T, kind: 'homogeneous' };
  } else if (spec.system === 'isobutanol_water' && sys.lle) {
    // The heteroazeotrope: vapour y_azeotrope in equilibrium with both liquids.
    const ya = first ? sys.lle.y_azeotrope : 1 - sys.lle.y_azeotrope;
    azeotrope = { x: ya, y: ya, T: sys.lle.T, kind: 'heterogeneous',
      x_aqueous: first ? sys.lle.x_aqueous : 1 - sys.lle.x_aqueous,
      x_organic: first ? sys.lle.x_organic : 1 - sys.lle.x_organic };
  }
  // Where the curve crosses y = x inside (0, 1) on THIS curve (light-key terms).
  const crossing = findCrossing(y);
  /** Inverse on the increasing branch [0, xMax]: x with y(x) = yv (bisection). */
  const xOfY = (yv, xMax = crossing ?? 1) => {
    let lo = 0, hi = xMax;
    if (yv <= 0) return 0;
    if (yv >= y(hi)) return hi;
    for (let i = 0; i < 80; i++) {
      const mid = 0.5 * (lo + hi);
      if (y(mid) < yv) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
  };
  return {
    system: spec.system, curve: spec.curve || 'vle', lightIsFirst: first,
    species: first ? sys.species : [...sys.species].reverse(),
    P: sys.P, y, T, alpha, xOfY, azeotrope, crossing,
    grid: first ? X : X.map((v) => 1 - v).reverse(),
  };
}

/** First x in (0.01, 0.9999) where y(x) - x changes sign from + to -, or null. */
function findCrossing(y) {
  const n = 2000;
  let xp = 0.01, fp = y(xp) - xp;
  for (let i = 1; i <= n; i++) {
    const x = 0.01 + (0.9899 * i) / n;
    const f = y(x) - x;
    if (fp > 0 && f <= 0) {
      let lo = xp, hi = x;
      for (let k = 0; k < 60; k++) {
        const mid = 0.5 * (lo + hi);
        if (y(mid) - mid > 0) lo = mid; else hi = mid;
      }
      return 0.5 * (lo + hi);
    }
    xp = x; fp = f;
  }
  return null;
}

/**
 * Binodal of isobutanol-water (mole fraction isobutanol of the aqueous and
 * organic liquids vs T), with LLE-solver outliers flagged: a point whose
 * composition departs from the straight line through its two neighbours by
 * more than `tol` (absolute mole fraction) on either branch is skipped by
 * `at(T)` and listed in `outliers`.
 *
 * In the exported data (thermo.isobutanol_water.binodal) two points are such
 * outliers, at 330.65 K (57.5 °C) and 358.15 K (85.0 °C): they kink the
 * binodal by up to several hundredths in mole fraction against their
 * neighbours, which a smooth LLE curve cannot do. The data file is left as
 * exported; the lab drops them from every drawn binodal and from `at(T)`
 * (tie lines, lever rule, what-if) and shows them as hollow rings.
 */
export function makeBinodal(thermo, { tol = 0.004 } = {}) {
  const b = thermo?.isobutanol_water?.binodal;
  if (!b?.T?.length) return null;
  const n = b.T.length;
  const bad = new Set();
  for (let i = 1; i < n - 1; i++) {
    for (const key of ['x_aqueous', 'x_organic']) {
      const v = b[key];
      const t = (b.T[i] - b.T[i - 1]) / (b.T[i + 1] - b.T[i - 1]);
      const mid = v[i - 1] + t * (v[i + 1] - v[i - 1]);
      if (Math.abs(v[i] - mid) > tol) bad.add(i);
    }
  }
  // an outlier also spoils its neighbours' midpoint test: keep a neighbour if
  // it is consistent with the points on its far side
  for (const i of [...bad]) {
    for (const j of [i - 1, i + 1]) {
      if (!bad.has(j) || j <= 0 || j >= n - 1) continue;
      const k0 = j - 1 === i ? j - 2 : j - 1, k1 = j + 1 === i ? j + 2 : j + 1;
      if (k0 < 0 || k1 >= n) continue;
      let ok = true;
      for (const key of ['x_aqueous', 'x_organic']) {
        const v = b[key];
        const t = (b.T[j] - b.T[k0]) / (b.T[k1] - b.T[k0]);
        if (Math.abs(v[j] - (v[k0] + t * (v[k1] - v[k0]))) > tol) ok = false;
      }
      if (ok) bad.delete(j);
    }
  }
  const keep = [...Array(n).keys()].filter((i) => !bad.has(i));
  const T = keep.map((i) => b.T[i]);
  const xa = keep.map((i) => b.x_aqueous[i]);
  const xo = keep.map((i) => b.x_organic[i]);
  return {
    T: b.T, x_aqueous: b.x_aqueous, x_organic: b.x_organic,
    outliers: [...bad].sort((a, c) => a - c).map((i) => ({ index: i, T: b.T[i], x_aqueous: b.x_aqueous[i], x_organic: b.x_organic[i] })),
    Tmin: T[0], Tmax: T[T.length - 1],
    at(Tv) { return { T: Tv, x_aqueous: interp(T, xa, Tv), x_organic: interp(T, xo, Tv) }; },
  };
}

/** Mass fraction of species 1 from its mole fraction in a binary. */
export const massFrac = (x, MW1, MW2) => (x * MW1) / (x * MW1 + (1 - x) * MW2);
/** Mole fraction of species 1 from its mass fraction in a binary. */
export const moleFrac = (w, MW1, MW2) => (w / MW1) / (w / MW1 + (1 - w) / MW2);
