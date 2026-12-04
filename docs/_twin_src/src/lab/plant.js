// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// What a batch means for the plant. Pure (no DOM); tested in tests/lab.test.mjs.
//
// 1. Fermentor battery sizing, the way BioSTEAM does it for V406
//    (biosteam/units/design_tools/batch.py `size_batch`, called by
//    NRELAnaerobicBatchBioreactor._design with the unit's V_max; V406 is an
//    NSKBatchReactor whose V_max defaults to 3785 m3, nskinetics/units/
//    batch_reactor.py). `sizeBattery` is that function for the case V406
//    uses (maximum vessel volume given, loading time solved); it reproduces
//    the exported design of every scenario from the exported broth flow.
//    What the lab cannot know without the flowsheet is the broth flow of a
//    CHANGED batch; `estimateBattery` scales it with the sugar loading and
//    says so.
//
// 2. The plant's response to the feeding strategy, read from the optional
//    `feeding_surface` of plant_data.json (export_plant_data.py,
//    run_surface_worker: full flowsheet re-simulations over a grid of glucose
//    target x spike cap, the threshold following the target). `plantResponse`
//    decides whether the student's edits are covered by it and interpolates.

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);

// ------------------------------------------------------------------ battery
/**
 * Batch reactor battery for a continuous broth flow (BioSTEAM `size_batch`,
 * V_max given, loading time not given: every vessel is being filled, reacting
 * or cleaned at any time, with no storage upstream).
 *
 * @param {object} a
 * @param {number} a.F_vol   broth leaving the fermentors, m3/h
 * @param {number} a.tau     reaction time, h
 * @param {number} [a.tau_0] cleaning and unloading time, h
 * @param {number} [a.V_wf]  working fraction of a vessel
 * @param {number} [a.V_max] largest vessel allowed, m3
 * @returns {{N, reactor_volume, working_volume, loading_time, batch_time, total_working_volume,
 *            N_continuous, F_vol, tau, tau_0, V_wf, V_max}|null}
 */
export function sizeBattery({ F_vol, tau, tau_0 = 3, V_wf = 0.9, V_max = 3785 }) {
  if (!(F_vol > 0) || !(tau > 0) || !(V_wf > 0) || !(V_max > 0) || !(tau_0 >= 0)) return null;
  // time to fill a vessel of the maximum working volume
  const tauLoadingMax = V_max * V_wf / F_vol;
  // minimum number of vessels (>= 2: one fills while another reacts)
  const N_continuous = F_vol * (tau + tau_0 + tauLoadingMax) / (V_max * V_wf);
  const N = Math.ceil(N_continuous);
  // total working volume with N vessels and no downtime
  const V_T = F_vol * (tau + tau_0) / (1 - 1 / N);
  const working_volume = V_T / N;
  const loading_time = working_volume / F_vol;
  return {
    N, N_continuous,
    reactor_volume: working_volume / V_wf,
    working_volume,
    loading_time,
    batch_time: tau + tau_0 + loading_time,
    total_working_volume: V_T,
    F_vol, tau, tau_0, V_wf, V_max,
  };
}

/**
 * The exported design of V406 in a scenario (`scenarios[id].units.V406`), in
 * the shape of `sizeBattery`. The broth flow is recovered from the design
 * itself: BioSTEAM sets 'Recirculation flow rate' = F_vol / N.
 */
export function exportedBattery(unitState) {
  const x = unitState?.extra;
  if (!x || !isNum(x.number_of_reactors) || !isNum(x.recirculation_flow)) return null;
  return {
    N: x.number_of_reactors,
    reactor_volume: x.reactor_volume,
    working_volume: x.working_volume ?? x.reactor_volume * x.working_volume_fraction,
    loading_time: x.loading_time,
    batch_time: x.batch_time,
    F_vol: x.recirculation_flow * x.number_of_reactors,
    tau: x.tau,
    tau_0: x.cleaning_and_unloading_time,
    V_wf: x.working_volume_fraction,
    V_max: x.V_max,
  };
}

/**
 * Glucose added per litre of water at harvest, g/L: all the sugar of the
 * batch (charge plus spikes) over its final water volume. Equals titer/yield
 * for any product, because the yield of V406 is titer*volume / glucose added.
 */
export function sugarLoading(results) {
  if (!results) return null;
  if (isNum(results.glucose_fed) && results.volume_ratio > 0) return results.glucose_fed / results.volume_ratio;
  const titer = (results.ethanol_titer ?? 0) + (results.isobutanol_titer ?? 0);
  const y = results.combined_yield ?? ((results.ethanol_yield ?? 0) + (results.isobutanol_yield ?? 0));
  return y > 0 && titer > 0 ? titer / y : null;
}

/** Glucose entering V406, kg/h (sum over its inlet streams of the scenario). */
export function glucoseThroughput(scenario, unit) {
  let g = 0;
  for (const sid of unit?.ins ?? []) g += scenario?.streams?.[sid]?.comp?.Glucose ?? 0;
  return g > 0 ? g : null;
}

/**
 * Battery for the student's batch.
 *
 * Exact: the sizing arithmetic (given a broth flow and tau) and the sugar
 * loading of both batches. Estimate: the broth flow of the changed batch,
 * taken as the baseline flow scaled by the sugar loading at the same sugar
 * throughput, F_vol = F_vol,base * c_base / c (the water needed per kg of
 * sugar changes; the volume the solutes and solids add per m3 of water is
 * assumed unchanged).
 *
 * @param {object} a
 * @param {object} a.exported      exportedBattery(...) of the scenario
 * @param {object} a.baseResults   results of the scenario's own batch
 * @param {object} a.results       results of the student's batch
 * @param {number} [a.glucose]     glucose to V406, kg/h
 * @returns {object|null}
 */
export function estimateBattery({ exported, baseResults, results, glucose = null }) {
  if (!exported || !results || !isNum(results.tau)) return null;
  const cBase = sugarLoading(baseResults), c = sugarLoading(results);
  if (!(cBase > 0) || !(c > 0)) return null;
  const flowScale = cBase / c;
  const F_vol = exported.F_vol * flowScale;
  const size = sizeBattery({ F_vol, tau: results.tau, tau_0: exported.tau_0, V_wf: exported.V_wf, V_max: exported.V_max });
  if (!size) return null;
  const made = (y) => (isNum(glucose) && isNum(y) ? glucose * y : null);
  return {
    ...size,
    sugar_loading: c, sugar_loading_base: cBase, flow_scale: flowScale,
    glucose,
    water_flow: isNum(glucose) ? glucose / c : null,              // m3/h of water (g/L = kg/m3)
    water_flow_base: isNum(glucose) ? glucose / cBase : null,
    ethanol_made: made(results.ethanol_yield), isobutanol_made: made(results.isobutanol_yield),
    ethanol_made_base: made(baseResults?.ethanol_yield), isobutanol_made_base: made(baseResults?.isobutanol_yield),
    sameAsBaseline: Math.abs(flowScale - 1) < 1e-9 && Math.abs(results.tau - exported.tau) < 1e-6,
  };
}

// ------------------------------------------------------------------ surface
/** Feeding variables the surface's axes cover (keys of the lab's edits). */
export const SURFACE_EDIT_KEYS = { target_conc: 'feeding.target_conc', max_n_spikes: 'feeding.max_n_spikes' };

/** The surface of a scenario, or null (key absent, null, or not in a usable shape). */
export function surfaceOf(plantData, scenarioId) {
  const s = plantData?.feeding_surface?.[scenarioId];
  if (!s || !Array.isArray(s.axes?.target_conc) || !Array.isArray(s.axes?.max_n_spikes) || !s.metrics) return null;
  if (s.axes.target_conc.length < 1 || s.axes.max_n_spikes.length < 1) return null;
  return s;
}

/** Is grid point (i, j) a converged simulation? */
export function pointOk(surface, i, j) {
  const st = surface.status?.[i]?.[j];
  if (st !== undefined) return st === 'ok';
  const first = Object.values(surface.metrics)[0];
  return isNum(first?.[i]?.[j]);
}

function bracket(axis, v) {
  const n = axis.length;
  if (v <= axis[0]) return [0, 0, 0];
  if (v >= axis[n - 1]) return [n - 1, n - 1, 0];
  let lo = 0;
  while (lo < n - 2 && axis[lo + 1] <= v) lo += 1;
  const f = (v - axis[lo]) / (axis[lo + 1] - axis[lo]);
  return f < 1e-12 ? [lo, lo, 0] : [lo, lo + 1, f];
}

/**
 * Bilinear interpolation of every metric at (target, cap) between the
 * nearest simulated grid points.
 *
 * @returns {{ok: boolean, reason?: string, values?: Object<string, number|null>, exact?: boolean,
 *            corners: Array<{i, j, target_conc, max_n_spikes, weight, ok}>}}
 *   `exact` is true when the point is itself a grid point. `ok` is false when
 *   the point lies outside the grid or a needed grid point has no result.
 */
export function interpolateSurface(surface, target, cap) {
  const T = surface.axes.target_conc, C = surface.axes.max_n_spikes;
  if (!isNum(target) || !isNum(cap)) return { ok: false, reason: 'no point', corners: [] };
  const tol = 1e-9 * Math.max(1, Math.abs(target));
  if (target < T[0] - tol || target > T[T.length - 1] + tol) {
    return { ok: false, reason: 'target_outside', corners: [] };
  }
  if (cap < C[0] || cap > C[C.length - 1]) return { ok: false, reason: 'cap_outside', corners: [] };
  const [i0, i1, fi] = bracket(T, target);
  const [j0, j1, fj] = bracket(C, cap);
  const corners = [];
  for (const [i, wi] of i0 === i1 ? [[i0, 1]] : [[i0, 1 - fi], [i1, fi]]) {
    for (const [j, wj] of j0 === j1 ? [[j0, 1]] : [[j0, 1 - fj], [j1, fj]]) {
      corners.push({ i, j, target_conc: T[i], max_n_spikes: C[j], weight: wi * wj, ok: pointOk(surface, i, j) });
    }
  }
  if (corners.some((c) => !c.ok)) return { ok: false, reason: 'missing_point', corners };
  const values = {};
  for (const [name, grid] of Object.entries(surface.metrics)) {
    let v = 0, valid = true;
    for (const c of corners) {
      const g = grid?.[c.i]?.[c.j];
      if (!isNum(g)) { valid = false; break; }
      v += c.weight * g;
    }
    values[name] = valid ? v : null;
  }
  return { ok: true, values, exact: corners.length === 1, corners };
}

/**
 * Spike caps above the grid give the same plant once the batch cannot absorb
 * more spikes (surface notes): true when, at the largest simulated cap, the
 * grid points bracketing `target` fired fewer spikes than that cap.
 */
export function capSaturated(surface, target) {
  const T = surface.axes.target_conc, C = surface.axes.max_n_spikes;
  const n = surface.metrics.n_spikes;
  if (!n || target < T[0] || target > T[T.length - 1]) return false;
  const [i0, i1] = bracket(T, target);
  const j = C.length - 1;
  return [i0, i1].every((i) => pointOk(surface, i, j) && isNum(n[i][j]) && n[i][j] < C[j]);
}

/**
 * Plant-level response to the student's batch from the feeding surface.
 *
 * Available only when a surface exists for the scenario and the student
 * changed nothing but the variables on its axes (glucose target, spike cap);
 * the threshold must still follow the target, as it does on the surface.
 *
 * @param {object} a
 * @param {object} a.plantData        plant_data.json
 * @param {string} a.scenarioId
 * @param {Object<string, number>} a.edits      the lab's edits
 * @param {Object<string, number>} a.values     effective control values (resolveInputs)
 * @returns {{available: boolean, code: string, message: string, surface?: object, point?: {target_conc, max_n_spikes},
 *            interpolation?: object, baseline?: object, capClamped?: boolean}}
 */
export function plantResponse({ plantData, scenarioId, edits, values }) {
  if (!plantData || plantData.feeding_surface === null || plantData.feeding_surface === undefined) {
    return { available: false, code: 'no_surface',
      message: 'This build of the data has no plant-wide feeding surface yet. Only the fermentor-level numbers above can be shown.' };
  }
  const surface = surfaceOf(plantData, scenarioId);
  if (!surface) {
    const have = Object.keys(plantData.feeding_surface);
    const names = have.map((id) => `“${plantData.scenarios?.[id]?.label ?? id}”`);
    const list = names.length > 1 ? `${names.slice(0, -1).join(', ')} and ${names[names.length - 1]}` : names[0];
    return { available: false, code: 'scenario_not_covered',
      message: `The plant was re-simulated over feeding strategies only for ${have.length ? `the scenario${have.length > 1 ? 's' : ''} ${list}` : 'other scenarios'}. Switch to ${have.length > 1 ? 'one of them' : 'it'} to see the plant-wide response.`,
      covered: have };
  }
  const allowed = new Set(Object.values(SURFACE_EDIT_KEYS));
  const others = Object.keys(edits ?? {}).filter((k) => !allowed.has(k));
  const base = { surface, baseline: surface.baseline_point ?? null };
  if (others.length) {
    const strain = others.some((k) => k.startsWith('parameters.') && !/\.(kLa|C_O2_sat|anaerobic_growth_mult)$/.test(k));
    const what = strain ? 'Strain parameters changed'
      : others.some((k) => k.startsWith('aeration.') || k.startsWith('parameters.')) ? 'Aeration changed'
        : others.some((k) => k.startsWith('initial.')) ? 'The inoculum changed'
          : 'A feeding variable outside the simulated grid changed (threshold, spike feed or maximum time)';
    return { ...base, available: false, code: strain ? 'strain_changed' : 'other_changed', others,
      message: `${what}: the plant-wide response needs a full flowsheet simulation. Reset those inputs to read it from the precomputed surface.` };
  }
  const T = surface.axes.target_conc, C = surface.axes.max_n_spikes;
  const target = values['feeding.target_conc'];
  let cap = values['feeding.max_n_spikes'];
  let capClamped = false;
  if (cap > C[C.length - 1] && capSaturated(surface, target)) { cap = C[C.length - 1]; capClamped = true; }
  const interpolation = interpolateSurface(surface, target, cap);
  const point = { target_conc: target, max_n_spikes: values['feeding.max_n_spikes'] };
  if (!interpolation.ok) {
    const message = interpolation.reason === 'target_outside'
      ? `The glucose target is outside the simulated range (${T[0]} to ${T[T.length - 1]} g/L).`
      : interpolation.reason === 'cap_outside'
        ? `The spike cap is outside the simulated range (${C[0]} to ${C[C.length - 1]}).`
        : 'The flowsheet did not converge (or was not run) at one of the neighbouring grid points.';
    return { ...base, available: false, code: interpolation.reason, point, interpolation, message };
  }
  return { ...base, available: true, code: 'ok', point, interpolation, capClamped,
    message: interpolation.exact ? 'This point was simulated with the full flowsheet.'
      : `Interpolated between ${interpolation.corners.length} flowsheet simulations.` };
}

/** Metrics worth showing first, with how to print them. */
export const SURFACE_METRICS = [
  { id: 'MPSP_ethanol', label: 'Ethanol MPSP', units: '$/kg', decimals: 3, lowerIsBetter: true },
  { id: 'MPSP_isobutanol', label: 'Isobutanol MPSP', units: '$/kg', decimals: 3, lowerIsBetter: true },
  { id: 'IRR', label: 'IRR', units: '%', decimals: 1, scale: 100, lowerIsBetter: false },
  { id: 'TCI', label: 'Total capital investment', units: 'M$', decimals: 1, scale: 1e-6, lowerIsBetter: true },
  { id: 'AOC', label: 'Annual operating cost', units: 'M$/y', decimals: 1, scale: 1e-6, lowerIsBetter: true },
  { id: 'ethanol_production', label: 'Ethanol product', units: 'kg/h', decimals: 0, lowerIsBetter: false },
  { id: 'isobutanol_production', label: 'Isobutanol product', units: 'kg/h', decimals: 0, lowerIsBetter: false },
  { id: 'tau', label: 'Batch time', units: 'h', decimals: 1, lowerIsBetter: true },
];

/** Finite range of a metric over the converged grid points: {min, max, n} or null. */
export function metricRange(surface, metric) {
  const grid = surface.metrics?.[metric];
  if (!grid) return null;
  let min = Infinity, max = -Infinity, n = 0;
  grid.forEach((row, i) => row.forEach((v, j) => {
    if (isNum(v) && pointOk(surface, i, j)) { min = Math.min(min, v); max = Math.max(max, v); n += 1; }
  }));
  return n ? { min, max, n } : null;
}
