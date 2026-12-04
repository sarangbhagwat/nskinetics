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
//    CHANGED batch; `estimateBattery` estimates it from the water the batch
//    carries per kilogram of sugar and says so.
//
// 2. The plant's response to the feeding strategy, read from the optional
//    `feeding_surface` of plant_data.json (export_plant_data.py,
//    run_surface_worker: full flowsheet re-simulations over a grid of glucose
//    target x spike cap, the threshold following the target). The response is
//    NOT smooth: the number of spikes the batch absorbs and the number of
//    fermentors change in whole steps, and the cost steps with them. So
//    `plantResponse` never blends across such a step and never along the
//    spike-cap axis (a cap is an integer):
//      - a strategy that is a simulated node, or provably the same plant as
//        one (a cap above the spikes the batch fires), returns that node;
//      - between two simulated targets it returns both nodes, and a blended
//        value with its bracket only when no discrete outcome differs
//        between them;
//      - a cap that was not simulated and does change the batch returns the
//        nearest simulated cap, labelled as such.
//    Batch-level numbers (batch time, titer, yield, productivity) are never
//    read from the surface: the lab computes them itself.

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
 * The fermentor battery of a simulated plant of the feeding surface, in the
 * shape of `sizeBattery`: the node's own number of fermentors, vessel size
 * and batch time (flowsheet results), and what follows from them by the
 * sizing arithmetic run backwards: V = F·(τ + τ₀) ÷ (N − 1) ÷ f gives the
 * broth flow F, and with it the filling time and the cycle.
 *
 * @param {object} exported  exportedBattery(...) of the scenario (τ₀, f, V_max are the design's)
 * @param {object} values    node values (nodeValues): number_of_reactors, reactor_volume, tau
 * @returns {object|null} null when the node does not carry the three numbers
 */
export function nodeBattery(exported, values) {
  const N = values?.number_of_reactors, V = values?.reactor_volume, tau = values?.tau;
  if (!exported || !isNum(N) || !isNum(V) || !isNum(tau) || !(N > 1) || !(V > 0) || !(tau > 0)) return null;
  const working_volume = V * exported.V_wf;
  const F_vol = working_volume * (N - 1) / (tau + exported.tau_0);
  const loading_time = working_volume / F_vol;
  return {
    N, reactor_volume: V, working_volume, loading_time, batch_time: tau + exported.tau_0 + loading_time,
    total_working_volume: working_volume * N, F_vol, tau, tau_0: exported.tau_0, V_wf: exported.V_wf, V_max: exported.V_max,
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
 * From the kinetics: the batch time and the sugar loading of both batches.
 * Exact arithmetic: the sizing, given a broth flow and tau. Estimate: the
 * broth flow of the changed batch. The plant mills the same corn whatever the
 * feeding strategy, so the same sugar and solids arrive per hour and only the
 * water changes: F = F(plant) + G·(1/c − 1/c(plant)), with G the glucose to
 * V406 (kg/h) and c the sugar loading (kg per m3 of water). Against full
 * flowsheet simulations of 14 feeding strategies in two scenarios this flow
 * is within 0.7 % (4 % in one case where a third of the sugar is left
 * unfermented). The number of fermentors is a ceiling of a number that the
 * flow and the batch time move continuously, so it can come out one off where
 * that number is close to a whole one: at the simulated plants of the shipped
 * feeding surfaces the estimate has the flowsheet's count at all but a few
 * (tests/lab.test.mjs counts them). It remains an estimate, because the
 * volume of the dissolved products and the evaporator are not modelled, and
 * the lab shows the simulated plant instead wherever there is one
 * (nodeBattery). Without G the flow is scaled by c(plant)/c.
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
  let F_vol = exported.F_vol * cBase / c;
  if (isNum(glucose) && glucose > 0) {
    const f = exported.F_vol + glucose * (1 / c - 1 / cBase);
    if (f > 0) F_vol = f;
  }
  const flowScale = F_vol / exported.F_vol;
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
    sameAsBaseline: Math.abs(c / cBase - 1) < 1e-9 && Math.abs(results.tau - exported.tau) < 1e-6,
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

const sameJSON = (a, b) => JSON.stringify(a ?? null) === JSON.stringify(b ?? null);
const shaped = (grid, nT, nC) => Array.isArray(grid) && grid.length === nT && grid.every((row) => Array.isArray(row) && row.length === nC);

/** Batch-level outcomes: the lab computes these itself and never reads them from the surface. */
export const BATCH_METRICS = new Set(['tau', 'ethanol_titer', 'isobutanol_titer', 'ethanol_yield', 'isobutanol_yield',
  'ethanol_productivity', 'isobutanol_productivity']);

const fieldCache = new WeakMap();
/**
 * The per-node fields of a surface: `metrics` and any other grid-shaped array
 * at its top level (except `status`), each classed as discrete or continuous.
 * Discrete = an outcome that moves in steps, across which nothing may be
 * blended: every field whose node values are not plain numbers (booleans,
 * arrays, strings), every field the data lists in `surface.discrete`, and
 * every field whose values are all whole numbers and which counts something:
 * no unit ("-", "1", "count" or none), a unit that names things ("reactors")
 * or a name that says so (n_..., number_of_..., ..._count). Whole dollars are
 * not counts. The test errs on the side of "discrete": a field wrongly held
 * to be discrete only withholds an estimate.
 *
 * @returns {{grids: Object<string, Array>, discrete: string[], continuous: string[]}}
 */
export function surfaceFields(surface) {
  if (fieldCache.has(surface)) return fieldCache.get(surface);
  const nT = surface.axes.target_conc.length, nC = surface.axes.max_n_spikes.length;
  const grids = {};
  for (const [name, grid] of Object.entries(surface.metrics ?? {})) if (shaped(grid, nT, nC)) grids[name] = grid;
  for (const [name, grid] of Object.entries(surface)) {
    if (name === 'status' || name === 'metrics' || name in grids) continue;
    if (shaped(grid, nT, nC)) grids[name] = grid;
  }
  const listed = new Set(Array.isArray(surface.discrete) ? surface.discrete : []);
  // a count: no unit (missing, "", "-", "1", "count", ...) or a unit that names things, or a name that says so
  const countUnit = (name) => {
    const u = surface.units?.[name];
    return u === undefined || u === null || /^\s*(|-|1|count|counts|integer|dimensionless|number)\s*$/i.test(u)
      || /^\s*(reactors?|fermentors?|vessels?|spikes?|units?|trains?|stages?|trays?|effects?)\s*$/i.test(u)
      || /^(n|num|number|count)_|_(count|number)$|reactors$/i.test(name);
  };
  const discrete = [], continuous = [];
  for (const [name, grid] of Object.entries(grids)) {
    let numeric = true, whole = true, seen = 0;
    for (const row of grid) for (const v of row) {
      if (v === null || v === undefined) continue;
      seen += 1;
      if (typeof v !== 'number') numeric = false;
      else if (!Number.isInteger(v)) whole = false;
    }
    const isDiscrete = listed.has(name) || !numeric || (seen > 0 && whole && countUnit(name));
    (isDiscrete ? discrete : continuous).push(name);
  }
  const out = { grids, discrete, continuous };
  fieldCache.set(surface, out);
  return out;
}

/** Every field of node (i, j): {name: value}. */
export function nodeValues(surface, i, j) {
  const { grids } = surfaceFields(surface);
  return Object.fromEntries(Object.entries(grids).map(([name, grid]) => [name, grid[i][j] ?? null]));
}

/** Discrete fields in which two nodes differ: [{name, a, b}]. */
export function discreteDifferences(surface, [i0, j0], [i1, j1]) {
  const { grids, discrete } = surfaceFields(surface);
  return discrete.filter((name) => !sameJSON(grids[name][i0][j0], grids[name][i1][j1]))
    .map((name) => ({ name, a: grids[name][i0][j0], b: grids[name][i1][j1] }));
}

/**
 * The simulated column that stands for a spike cap at target row i. A cap is
 * an integer and is never interpolated:
 *   'exact'       the cap is a simulated column;
 *   'equivalent'  the cap was not simulated, but a simulated batch of this
 *                 row fired fewer spikes than its own cap and no more than
 *                 the requested one: both caps are above what the batch can
 *                 absorb, so the plant is the same one (effective cap =
 *                 min(cap, spikes fired));
 *   'nearest'     neither: the nearest simulated cap, which is a DIFFERENT
 *                 plant and must be labelled as such.
 * Returns null when the row has no converged node.
 *
 * @returns {{j: number, mode: 'exact'|'equivalent'|'nearest', cap: number, fired: number|null}|null}
 */
export function capColumn(surface, i, cap) {
  const C = surface.axes.max_n_spikes, n = surface.metrics?.n_spikes;
  const ok = C.map((_, j) => j).filter((j) => pointOk(surface, i, j));
  if (!ok.length || !isNum(cap)) return null;
  const fired = (j) => (isNum(n?.[i]?.[j]) ? n[i][j] : null);
  const near = (list) => list.reduce((best, j) => (Math.abs(C[j] - cap) < Math.abs(C[best] - cap) ? j : best), list[0]);
  const hit = ok.find((j) => C[j] === cap);
  if (hit !== undefined) return { j: hit, mode: 'exact', cap: C[hit], fired: fired(hit) };
  const same = ok.filter((j) => fired(j) !== null && fired(j) < C[j] && fired(j) <= cap);
  if (same.length) { const j = near(same); return { j, mode: 'equivalent', cap: C[j], fired: fired(j) }; }
  const j = near(ok);
  return { j, mode: 'nearest', cap: C[j], fired: fired(j) };
}

function targetRows(axis, v) {
  const n = axis.length;
  const tol = 1e-9 * Math.max(1, Math.abs(v));
  if (v < axis[0] - tol || v > axis[n - 1] + tol) return null;
  for (let i = 0; i < n; i += 1) if (Math.abs(axis[i] - v) <= tol) return [i, i, 0];
  let lo = 0;
  while (lo < n - 2 && axis[lo + 1] <= v) lo += 1;
  return [lo, lo + 1, (v - axis[lo]) / (axis[lo + 1] - axis[lo])];
}

/**
 * What the surface says about a feeding strategy (target, cap).
 *
 * @param {object} surface
 * @param {number} target        glucose target, g/L
 * @param {number} cap           spike cap
 * @param {object} [o]
 * @param {number} [o.fired]     spikes the lab's own batch fired at this strategy; when given, a
 *                               blend also needs both nodes to have fired exactly that many
 * @returns {{ok: boolean, reason?: string, kind?: 'node'|'between'|'nearest',
 *            nodes: Array<{i, j, target_conc, max_n_spikes, cap_mode, fired, values}>,
 *            exact?: boolean, fraction?: number, smooth?: boolean, differences?: Array<{name, a, b}>,
 *            blended?: Object<string, {value, min, max}>|null}}
 *   kind 'node': the strategy is a simulated plant (`nodes[0]`), `exact` is true.
 *   kind 'between': the target lies between two simulated targets (`nodes[0]`, `nodes[1]`).
 *     `smooth` says that no discrete outcome differs between them; only then `blended` holds, for
 *     every continuous plant-level metric, the linear blend and its bracket (the two node values).
 *   kind 'nearest': the cap is not simulated and not equivalent to a simulated one; `nodes` are
 *     the simulated plants at the nearest cap (one or two targets). Nothing is blended.
 */
export function surfaceLookup(surface, target, cap, { fired = null } = {}) {
  const T = surface.axes.target_conc;
  if (!isNum(target) || !isNum(cap)) return { ok: false, reason: 'no_point', nodes: [] };
  const rows = targetRows(T, target);
  if (!rows) return { ok: false, reason: 'target_outside', nodes: [] };
  const [i0, i1, f] = rows;
  const nodes = [];
  for (const i of i0 === i1 ? [i0] : [i0, i1]) {
    const col = capColumn(surface, i, cap);
    if (!col) return { ok: false, reason: 'missing_point', nodes };
    nodes.push({ i, j: col.j, target_conc: T[i], max_n_spikes: col.cap, cap_mode: col.mode, fired: col.fired, values: nodeValues(surface, i, col.j) });
  }
  if (nodes.some((n) => n.cap_mode === 'nearest')) {
    // one cap for both targets, so that the two plants shown differ in the target only
    if (nodes.length === 2 && nodes[0].j !== nodes[1].j) {
      const j = nodes.find((n) => n.cap_mode === 'nearest').j;
      for (const n of nodes) {
        if (n.j === j || !pointOk(surface, n.i, j)) continue;
        n.j = j; n.max_n_spikes = surface.axes.max_n_spikes[j]; n.cap_mode = 'nearest';
        n.fired = surface.metrics?.n_spikes?.[n.i]?.[j] ?? null; n.values = nodeValues(surface, n.i, j);
      }
    }
    return { ok: true, kind: 'nearest', nodes, exact: false, fraction: f, smooth: false, differences: [], blended: null };
  }
  if (nodes.length === 1) return { ok: true, kind: 'node', nodes, exact: true, fraction: 0, smooth: true, differences: [], blended: null };
  const differences = discreteDifferences(surface, [nodes[0].i, nodes[0].j], [nodes[1].i, nodes[1].j]);
  const firedDiffers = isNum(fired) && nodes.some((n) => isNum(n.fired) && n.fired !== fired);
  const smooth = differences.length === 0 && !firedDiffers;
  let blended = null;
  if (smooth) {
    blended = {};
    for (const name of surfaceFields(surface).continuous) {
      if (BATCH_METRICS.has(name)) continue;
      const a = nodes[0].values[name], b = nodes[1].values[name];
      if (!isNum(a) || !isNum(b)) continue;
      blended[name] = { value: a + f * (b - a), min: Math.min(a, b), max: Math.max(a, b) };
    }
  }
  return { ok: true, kind: 'between', nodes, exact: false, fraction: f, smooth, differences, firedDiffers, blended };
}

/**
 * Plant-level response to the student's batch from the feeding surface.
 *
 * Available only when a surface exists for the scenario and the student
 * changed nothing but the variables on its axes (glucose target, spike cap);
 * the threshold and the inoculum must still follow the target, as they do in
 * the flowsheet.
 *
 * @param {object} a
 * @param {object} a.plantData        plant_data.json
 * @param {string} a.scenarioId
 * @param {Object<string, number>} a.edits      the lab's edits
 * @param {Object<string, number>} a.values     effective control values (resolveInputs)
 * @param {number} [a.fired]          spikes the lab's batch fired (results.n_spikes)
 * @returns {{available: boolean, code: string, message: string, surface?: object, baseline?: object,
 *            point?: {target_conc, max_n_spikes}, lookup?: object}}
 *   `lookup` is the result of `surfaceLookup`. Only `lookup.kind === 'node'` describes the
 *   student's own plant; nothing else may carry a better/worse verdict for it.
 */
export function plantResponse({ plantData, scenarioId, edits, values, fired = null }) {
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
      message: `${what}: the plant-wide response needs a full flowsheet simulation. Reset those inputs to read it from the simulated plants.` };
  }
  const T = surface.axes.target_conc;
  const point = { target_conc: values['feeding.target_conc'], max_n_spikes: values['feeding.max_n_spikes'] };
  const lookup = surfaceLookup(surface, point.target_conc, point.max_n_spikes, { fired });
  if (!lookup.ok) {
    const message = lookup.reason === 'target_outside'
      ? `The glucose target is outside the simulated range (${T[0]} to ${T[T.length - 1]} g/L).`
      : 'The flowsheet did not converge (or was not run) at a neighbouring simulated strategy.';
    return { ...base, available: false, code: lookup.reason, point, lookup, message };
  }
  const message = lookup.kind === 'node' ? 'This feeding strategy was simulated with the full flowsheet.'
    : lookup.kind === 'nearest' ? 'No plant was simulated with this spike cap; the nearest simulated cap is shown.'
      : lookup.smooth ? 'Between two simulated plants with the same discrete outcomes.'
        : 'Between two simulated plants that differ in a step; nothing is blended.';
  return { ...base, available: true, code: 'ok', point, lookup, message };
}

/**
 * Plant-level metrics worth showing, with how to print them. Batch-level
 * outcomes (BATCH_METRICS) are deliberately absent.
 */
export const SURFACE_METRICS = [
  { id: 'MPSP_ethanol', label: 'Ethanol MPSP', units: '$/kg', decimals: 3, lowerIsBetter: true },
  { id: 'MPSP_isobutanol', label: 'Isobutanol MPSP', units: '$/kg', decimals: 3, lowerIsBetter: true },
  { id: 'IRR', label: 'IRR', units: '%', decimals: 1, scale: 100, lowerIsBetter: false },
  { id: 'TCI', label: 'Total capital investment', units: 'M$', decimals: 1, scale: 1e-6, lowerIsBetter: true },
  { id: 'AOC', label: 'Annual operating cost', units: 'M$/y', decimals: 1, scale: 1e-6, lowerIsBetter: true },
  { id: 'ethanol_production', label: 'Ethanol product', units: 'kg/h', decimals: 0, lowerIsBetter: false },
  { id: 'isobutanol_production', label: 'Isobutanol product', units: 'kg/h', decimals: 0, lowerIsBetter: false },
];

/**
 * The simulation noise of a metric on a surface, as a fraction of the value:
 * `repeatability.relative_spread[metric]` of the data (how far apart repeated
 * simulations of one strategy lie). 0 when the data does not state it.
 */
export function relativeSpread(surface, metricId) {
  const v = surface?.repeatability?.relative_spread?.[metricId];
  return isNum(v) && v > 0 ? v : 0;
}

/**
 * Margin on the stated spread. The data's `relative_spread` is the largest
 * spread seen among the repeated simulations that were made; one more
 * simulation can fall a little outside it (a live run of A at (240, 2) was
 * 1.2 times the stated spread from its node). A difference from the plant
 * counts as a response only beyond twice the stated spread.
 */
export const REPEATABILITY_MARGIN = 2;

/** What the panel says where a difference is inside the simulation noise. */
export const WITHIN_REPEATABILITY = 'no measurable difference (within the simulation’s repeatability)';

/**
 * Better or worse than the plant's own strategy, for a value that IS a
 * simulated node. Never call this with a blended value.
 *
 * `verdict` is 'better' or 'worse' only when the difference is larger than
 * BOTH floors; otherwise it is null and `within` says which floor it is under:
 * - 'repeatability': not larger than REPEATABILITY_MARGIN (2) times `spread`
 *   (a fraction, see relativeSpread) of the larger of the two values. Repeated
 *   simulations of one strategy differ by about that much, so the difference
 *   is not a response of the plant;
 * - 'precision': it does not show at the printed precision;
 * - 'same': the two values are identical.
 */
export function verdict(metric, value, baseValue, spread = 0) {
  if (!isNum(value) || !isNum(baseValue)) return null;
  const d = (value - baseValue) * (metric.scale ?? 1);
  if (value === baseValue) return { delta: d, verdict: null, within: 'same' };
  const noise = REPEATABILITY_MARGIN * spread * Math.max(Math.abs(value), Math.abs(baseValue));
  if (Math.abs(value - baseValue) <= noise) return { delta: d, verdict: null, within: 'repeatability' };
  if (Math.abs(d) <= 0.5 * 10 ** -metric.decimals) return { delta: d, verdict: null, within: 'precision' };
  return { delta: d, verdict: (d < 0) === !!metric.lowerIsBetter ? 'better' : 'worse', within: null };
}

/**
 * What the plant-response panel prints for a lookup: one row per plant-level
 * metric. A verdict (better/worse than the plant's own strategy) exists only
 * on node values, which are flowsheet simulations, and only where the
 * difference exceeds the simulation's repeatability; a blend is a value with
 * its bracket and nothing else.
 *
 * @returns {Array<{metric: object, spread: number, nodes: Array<{value, delta, verdict, within}>, blend: {value, min, max}|null}>}
 */
export function responseRows(surface, lookup) {
  const base = surface.baseline_point?.metrics;
  const first = lookup?.nodes?.[0]?.values;
  if (!first) return [];
  return SURFACE_METRICS.filter((m) => {
    const v = first[m.id];
    if (!surface.metrics[m.id] || !isNum(v)) return false;
    // a product this scenario does not make
    return !(Math.abs(v) < 1e-12 && /isobutanol|ethanol_production/.test(m.id) && !(base?.[m.id] > 0));
  }).map((metric) => {
    const spread = relativeSpread(surface, metric.id);
    return {
      metric,
      spread,
      nodes: lookup.nodes.map((n) => ({ value: n.values[metric.id], ...(verdict(metric, n.values[metric.id], base?.[metric.id], spread) ?? { delta: null, verdict: null, within: null }) })),
      blend: lookup.blended?.[metric.id] ?? null,
    };
  });
}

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
