// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// The fermentor-level logic of V406 around the kinetic model: one call of
// `simulateBatch` is one call of
//   FermentationSaccharomycesEthanolIsobutanol.simulate_kinetics
//   (nskinetics/units/fermentation.py on NSKBatchReactor._nsk_te_simulate_kinetics,
//    nskinetics/units/batch_reactor.py)
// with the feeding strategy and aeration imposed on the model as
//   FedBatchStrategySpecification.load_specifications
//   (nskinetics/units/_feeding_strategy_specification.py) and
//   nskinetics/processes/sugar_prep_and_fermentation.py do.
//
// Mapping, Python -> here
// -----------------------
// initial charge   NSKBatchReactor._reset_and_simulate: the model is reset
//                  (env = 1, is_aerobic = 1, no spikes, X_a/X_AcDH at their
//                  init values, intermediates 0) and glucose, cells, ethanol,
//                  isobutanol and acetate are set to (mass in the charge)/
//                  (volume of its water): concentrations are g per litre of
//                  WATER throughout.                       -> `initial`
// glucose spikes   nsk.FeedSpike (nskinetics/engine/events.py), compiled as
//                  three SBML events sharing the trigger
//                  `s_glu <= threshold && n_glu_spikes < max_n_glu_spikes`:
//                  a) dV = env*(target - s_glu)/(feed_conc - target)
//                  b) env += dV, tot_vol += dV  (amounts are conserved, so
//                     every species is diluted by env_old/env_new)
//                  c) s_glu = target, n_glu_spikes += 1
//                  An SBML event fires when its trigger goes from false to
//                  true: a trigger that is already true at t = 0 never fires.
//                                                           -> applySpike()
// aeration         nsk.Event('time >= stage_1_max_time') and
//                  nsk.Event('x >= stage_1_max_x') set is_aerobic = 0 (same
//                  false -> true rule).                     -> integrate()
// spike retry      SpikeReduceRetry.run with the factory's stop rule
//                  round(s_glu, 2) == 0 at the end of the run: a full run at
//                  the requested cap, then, while glucose is left at tau_max
//                  and the cap is > 0, a rerun with the cap one lower,
//                  starting from (spikes fired by the full run) - 1.
//                                                           -> simulateBatch()
// validators       _negative_concentration_validator and
//                  _yield_over_theoretical_validator (fermentation.py); they
//                  raise MassBalanceError in Python, here they set `status`.
// tau              select_tau_index on the output rows at or after the row
//                  of the last spike (batch_reactor.py).    -> selectTauIndex()
// aeration end,    AerationSpec.resolve_stop_index / compute_cumulative_O2.
// cumulative O2                                             -> aerationStop()
// volume guard     _check_fed_batch_volume_ratio with
//                  parameters['max_fed_batch_volume_ratio'] = 20
//                  (nskinetics/biorefineries/isobutanol/system.py).
// results          the metric getters of
//                  nskinetics/biorefineries/isobutanol/kinetic_optimization.py
//                  (OBJECTIVE_REGISTRY): values of the tau row.
//
// What is NOT here: the flowsheet around the fermentor (feed conditioning
// trains, the spike-feed reconciliation that re-derives the feed split, the
// enzyme burden that derates k_7/k_8, vent stripping, TEA). Their effect on
// the kinetics enters only through the inputs: `parameters` (as used) and
// `initial` (the charge actually delivered).

import { createRodas4 } from './integrator.js';
import {
  createModel, resolveParameters, DEFAULT_INITIAL_FRACTIONS, CARBON_FRACTION,
  SPECIES_IDS, N_SPECIES, N_DYN, N_STATE, N_RATES, S, R_ID, SATURATION_CONSTANTS,
} from './model.js';
import { SERIES } from './metadata.js';

/** Defaults of the isobutanol biorefinery's fermentor (factory + system.py). */
export const V406_DEFAULTS = Object.freeze({
  feeding: Object.freeze({
    target_conc: 221.25, threshold_conc: 217.125, spike_conc: 600.0,
    max_n_spikes: 16, tau_max: 120.0, spike_retry: true,
  }),
  aeration: Object.freeze({
    stage_1_max_time: 25.0, stage_1_max_x: 5.0,
    stop_when_cell_density_plateaus: false, factor_for_cell_density_plateau: 0.5,
  }),
  options: Object.freeze({
    n_points: 1000,                        // V406.n_simulation_steps (output rows)
    tau_update_policy: Object.freeze(['min', '[s_glu]']),
    n_decimals: 0,
    tau: null,                             // used only when tau_update_policy is null
    max_fed_batch_volume_ratio: 20.0,
    rtol: 1e-6, atol: 1e-10,              // see integrator.js for the measured accuracy
    max_steps: 200000,
    diagnostics: true,
  }),
  /** Seed-diluted cell density of the initial charge when none is given, g/L. */
  initial_x: 0.0035,
});

/** Values of `status`, with what they mean for a reader of the result. */
export const STATUS = Object.freeze({
  ok: 'The batch ran to tau_max and the tau rule found its row.',
  stalled: 'The run is complete but the tau rule failed (the variable never moved, or no row matched): '
    + 'the end of the run is reported as tau. Typical of washout or a dead culture.',
  volume_ratio_exceeded: 'The working volume grew more than max_fed_batch_volume_ratio (20x in the plant): '
    + 'FeedingStrategyError in the package. The trajectory is returned.',
  mass_balance_error: 'A package validator failed at the end of the run (negative concentration, or a yield over '
    + 'the theoretical maximum): MassBalanceError in the package. The trajectory is returned.',
  max_steps: 'The integrator used options.max_steps before reaching tau_max; rows up to there are returned.',
  integration_failed: 'The integrator could not continue (non-finite rates); rows up to there are returned.',
  invalid_input: 'The inputs cannot be simulated (see message); nothing was integrated.',
});

/**
 * Smallest spike threshold that can be simulated, g/L. At a threshold of zero
 * the spike event `s_glu <= threshold` is ill-conditioned: glucose approaches
 * zero asymptotically and the moment the trigger turns true is decided by
 * integrator noise (CVODE's in RoadRunner, the clipping of round-off here), so
 * the two implementations fire the spike up to four output rows apart and the
 * batch times differ by up to 3 %. From 0.001 g/L upwards they agree
 * (data/kinetics_range_audit.json holds the cases at this minimum); the limit
 * leaves a factor of ten. A plain batch is `max_n_spikes: 0`, where the
 * threshold is never read and any value below the target is accepted.
 */
export const MIN_SPIKE_THRESHOLD = 0.01;

// Beyond this working-volume growth the run is abandoned (the package has no
// such stop: its volume guard acts after the run, see `status`).
const HARD_VOLUME_RATIO = 1e6;
const EVENT_NONE = 0, EVENT_SPIKE = 1, EVENT_X = 2;
// Concentrations below this (g/L; 1000x under the absolute tolerance) are reported as 0.
const ROUND_OFF = 1e-13;
// A step that drives a concentration below -NEGATIVE_TOL (g/L) is rejected and
// retried shorter. Without this guard the stepper can jump over the narrow
// zero of a rate law that is even in its substrate (r3 ~ pyr^4/(pyr^4 + K_3),
// half-saturated at 0.027 g/L): a step from +1 g/L that lands on -1 g/L finds
// the same rate on both sides, passes the error test, and pyruvate then
// drains to -100 g/L while ethanol exceeds its theoretical yield. CVODE does
// not do this (checked on scenario opt_PI_TRY_informed with k_13 = 0); the
// tolerance is 20x below the smallest pole of a rate law (-K_2 = -2e-5 g/L).
const NEGATIVE_TOL = 1e-6;

// Global quantities of the RoadRunner model that are not rate-law constants
// (events, bookkeeping, rate-rule states): accepted in `parameters` silently.
const NON_CONSTANT_KEYS = new Set([
  'threshold_conc_glu_spike', 'target_conc_glu_spike', 'conc_glu_feed_spike', 'max_n_glu_spikes',
  'stage_1_max_time', 'stage_1_max_x', 'is_aerobic', 'n_glu_spikes', 'curr_n_glu_spikes',
  'tot_vol_glu_feed_added', 'last_vol_glu_feed_added', 'curr_tot_vol_glu_feed_added',
  'X_a', 'X_AcDH', 'env', 'curr_env',
  // declared by the Antimony for the events; the second one is used by nothing
  'glucose_feed_spikeDelay', 'glucose_feed_spike_dissolveDelay',
]);

// ------------------------------------------------------------ small helpers
const isNum = (v) => typeof v === 'number' && Number.isFinite(v);

function pick(...candidates) {
  for (const c of candidates) if (isNum(c)) return c;
  return undefined;
}

/** A limit that may be "never": null / Infinity / non-number -> Infinity. */
function limit(value, fallback) {
  if (value === undefined) return fallback;
  if (isNum(value)) return value;
  return Infinity;
}

/** numpy.rint: round half to even. */
function rint(v) {
  const r = Math.round(v);
  return (Math.abs(v % 1) === 0.5 && r % 2 !== 0) ? r - 1 : r;
}

/** numpy.round(v, n). */
function npRound(v, n) {
  if (n === 0) return rint(v);
  const f = Math.pow(10, n);
  return rint(v * f) / f;
}

function finiteOrNull(v) { return Number.isFinite(v) ? v : null; }

function toArray(typed, n) {
  const out = new Array(n);
  for (let i = 0; i < n; i++) { const v = typed[i]; out[i] = Number.isFinite(v) ? v : null; }
  return out;
}

/** Model selection ('[s_glu]', 's_glu', 'time', series key, ...) -> series key. */
function seriesKeyOf(selection) {
  if (typeof selection !== 'string') return null;
  const plain = selection.replace(/^\[|\]$/g, '');
  if (plain === 'time') return 'time';
  for (const s of SERIES) {
    if (s.key === selection || s.var === selection || s.var === `[${plain}]` || s.var === plain) return s.key;
  }
  return null;
}

// ------------------------------------------------------------------ inputs
/**
 * Resolve the inputs of `simulateBatch` into one complete, validated
 * configuration (also returned to the caller as `result.inputs`).
 */
export function normalizeInputs({ parameters, initial, feeding, aeration, options } = {}) {
  const raw = parameters ?? {};
  const { p, ignored } = resolveParameters(raw);
  const f = feeding ?? {}, a = aeration ?? {}, o = options ?? {}, ini = initial ?? {};
  const D = V406_DEFAULTS;
  const warnings = [];

  // Oxygen-transfer settings may be given with the aeration block (the data
  // exporter lists them there as well as in `parameters`).
  for (const key of ['kLa', 'C_O2_sat', 'anaerobic_growth_mult']) if (isNum(a[key])) p[key] = a[key];

  const feed = {
    target_conc: pick(f.target_conc, raw.target_conc_glu_spike, D.feeding.target_conc),
    threshold_conc: pick(f.threshold_conc, raw.threshold_conc_glu_spike, D.feeding.threshold_conc),
    spike_conc: pick(f.spike_conc, f.feed_conc, raw.conc_glu_feed_spike, D.feeding.spike_conc),
    max_n_spikes: pick(f.max_n_spikes, raw.max_n_glu_spikes, D.feeding.max_n_spikes),
    tau_max: pick(f.tau_max, o.t_end, D.feeding.tau_max),
    spike_retry: f.spike_retry === undefined ? D.feeding.spike_retry : !!f.spike_retry,
  };
  const aer = {
    stage_1_max_time: limit(a.stage_1_max_time, limit(raw.stage_1_max_time, D.aeration.stage_1_max_time)),
    stage_1_max_x: limit(a.stage_1_max_x, limit(raw.stage_1_max_x, D.aeration.stage_1_max_x)),
    stop_when_cell_density_plateaus: !!(a.stop_when_cell_density_plateaus
      ?? D.aeration.stop_when_cell_density_plateaus),
    factor_for_cell_density_plateau: pick(a.factor_for_cell_density_plateau,
      D.aeration.factor_for_cell_density_plateau),
  };
  let policy = o.tau_update_policy === undefined ? D.options.tau_update_policy : o.tau_update_policy;
  if (policy !== null && !Array.isArray(policy)) policy = D.options.tau_update_policy;
  const opt = {
    n_points: Math.round(pick(o.n_points, o.nPoints, D.options.n_points)),
    tau_update_policy: policy === null ? null : [...policy],
    n_decimals: Math.round(pick(o.n_decimals, o.decimals, D.options.n_decimals)),
    tau: pick(o.tau) ?? null,
    max_fed_batch_volume_ratio: pick(o.max_fed_batch_volume_ratio, D.options.max_fed_batch_volume_ratio),
    rtol: pick(o.rtol, D.options.rtol),
    atol: pick(o.atol, D.options.atol),
    max_steps: Math.round(pick(o.max_steps, D.options.max_steps)),
    diagnostics: o.diagnostics === undefined ? D.options.diagnostics : !!o.diagnostics,
  };

  // Initial state: every species defaults to 0 except glucose (the target
  // concentration) and cells; '[s_glu]' style keys are accepted too.
  const get = (id) => pick(ini[id], ini[`[${id}]`]);
  const init = {};
  for (const id of SPECIES_IDS) init[id] = get(id) ?? 0;
  if (get('s_glu') === undefined) init.s_glu = feed.target_conc;
  if (get('x') === undefined) init.x = D.initial_x;
  init.X_a = get('X_a') ?? DEFAULT_INITIAL_FRACTIONS.X_a;
  init.X_AcDH = get('X_AcDH') ?? DEFAULT_INITIAL_FRACTIONS.X_AcDH;
  init.env = get('env') ?? 1;

  // ---- validation (messages are shown to students: say what to change) ----
  let error = null;
  const fail = (msg) => { if (!error) error = msg; };
  if (!(feed.tau_max > 0)) fail('The maximum batch time tau_max must be positive.');
  if (!(opt.n_points >= 2)) fail('At least 2 output points are needed.');
  if (opt.n_points > 200000) fail('Too many output points (limit 200000).');
  if (!(feed.max_n_spikes >= 0)) fail('The maximum number of spikes must be 0 or more.');
  // FedBatchStrategySpecification.load_specifications
  if (!(feed.threshold_conc < feed.target_conc && feed.target_conc < feed.spike_conc)) {
    fail('The feeding strategy needs threshold < target < spike-feed concentration '
      + `(got ${feed.threshold_conc} < ${feed.target_conc} < ${feed.spike_conc} g/L).`);
  }
  if (!(feed.threshold_conc >= 0)) fail('The spike threshold cannot be negative.');
  if (feed.max_n_spikes > 0 && feed.threshold_conc < MIN_SPIKE_THRESHOLD) {
    fail(`The spike threshold must be at least ${MIN_SPIKE_THRESHOLD} g/L (got ${feed.threshold_conc}). At zero the spike would fire `
      + 'when glucose "reaches" a level it only approaches, so its timing is set by numerical noise and the result cannot be '
      + `reproduced. Use ${MIN_SPIKE_THRESHOLD} g/L or more, or set the maximum number of spikes to 0 for a batch without feeding.`);
  }
  if (!(init.x > 0)) fail('The initial charge needs some yeast (cell density x > 0).');
  if (!(init.env > 0)) fail('The initial volume must be positive.');
  for (const id of SPECIES_IDS) if (init[id] < 0) fail(`The initial concentration of ${id} cannot be negative.`);
  if (!(init.X_a >= 0 && init.X_a <= 1) || !(init.X_AcDH >= 0 && init.X_AcDH <= 1)) {
    fail('The initial biomass fractions X_a and X_AcDH must lie between 0 and 1.');
  }
  if (!(opt.rtol > 0) || !(opt.atol > 0)) fail('Integration tolerances must be positive.');
  const zeroK = SATURATION_CONSTANTS.filter((k) => !(p[k] > 0));
  if (zeroK.length) {
    fail(`Saturation constants must be above 0 (${zeroK.join(', ')}): with K = 0 a step keeps `
      + 'running at full speed after its substrate has run out.');
  }
  const negative = Object.keys(p).filter((k) => p[k] < 0);
  if (negative.length) fail(`Model parameters cannot be negative (${negative.join(', ')}).`);
  if (opt.tau_update_policy) {
    const [kind, sel] = opt.tau_update_policy;
    if (!['min', 'max', 'equals'].includes(kind)) fail(`Unknown tau_update_policy ${JSON.stringify(opt.tau_update_policy)}.`);
    else if (!seriesKeyOf(sel)) fail(`tau_update_policy refers to an unknown variable ${JSON.stringify(sel)}.`);
  }
  // Model variables that are not constants of the rate laws: the feeding and
  // aeration settings are read above, the rest is state (given in `initial`).
  // The delay of the spike events (FeedSpike(delay='glucose_feed_spikeDelay'))
  // is 0 in the shipped model; a non-zero delay is not modelled here.
  if (isNum(raw.glucose_feed_spikeDelay) && raw.glucose_feed_spikeDelay !== 0) {
    warnings.push('The spike-event delay glucose_feed_spikeDelay is not modelled (treated as 0).');
  }
  const unknown = ignored.filter((k) => !NON_CONSTANT_KEYS.has(k));
  if (unknown.length) warnings.push(`Ignored unknown parameters: ${unknown.join(', ')}.`);

  return { parameters: p, initial: init, feeding: feed, aeration: aer, options: opt, warnings, error };
}

// ------------------------------------------------------------- tau selection
/**
 * `select_tau_index` of nskinetics/units/batch_reactor.py on rows
 * [offset, n): returns [index, success] with `index` an absolute row.
 */
export function selectTauIndex(t, column, n, offset, tau, policy, nDecimals) {
  if (policy === null) {
    // get_index_nearest_element_from_sorted_array (nskinetics/utils/_indexing.py)
    // on the whole time column (the reactor passes offset 0 with policy None).
    let idx = 0;                                   // numpy.searchsorted(side='left')
    while (idx < n && t[idx] < tau) idx++;
    if (idx === n) return [n - 1, true];           // Python index -1
    if (idx === 0) return [0, true];
    return [Math.abs(tau - t[idx - 1]) < Math.abs(tau - t[idx]) ? idx - 1 : idx, true];
  }
  const kind = policy[0];
  if (kind === 'max' || kind === 'min') {
    let lo = Infinity, hi = -Infinity;
    for (let i = offset; i < n; i++) { const v = column[i]; if (v < lo) lo = v; if (v > hi) hi = v; }
    // A variable that never moved has no extremum: report the last row.
    if (hi - lo <= 0.5 * Math.pow(10, -nDecimals)) return [n - 1, false];
    const target = npRound(kind === 'max' ? hi : lo, nDecimals);
    for (let i = offset; i < n; i++) if (npRound(column[i], nDecimals) === target) return [i, true];
    return [n - 1, false];   // unreachable for finite data
  }
  if (kind === 'equals') {
    const target = npRound(policy[2], nDecimals);
    for (let i = offset; i < n; i++) if (npRound(column[i], nDecimals) === target) return [i, true];
    // Python: index -1 relative to the searched rows, then `+= offset`: the
    // row before the last spike, or (offset 0) row -1 = the last row.
    return [offset > 0 ? offset - 1 : n - 1, false];
  }
  throw new Error(`Unknown tau_update_policy ${JSON.stringify(policy)}.`);
}

/**
 * How well defined the harvest time of a finished run is.
 *
 * With the plant's rule (tau_update_policy ['min', '[s_glu]'], n_decimals 0)
 * the batch is harvested at the first row where glucose, ROUNDED to whole
 * g/L, equals its rounded minimum. Where glucose runs out steeply that row is
 * sharp. Where it levels off (a stalled batch that leaves sugar, or a tail
 * that creeps towards 0.5 g/L) the row is decided by which side of a rounding
 * boundary the level falls on, and by where a nearly flat curve crosses that
 * boundary: a change of the charge in the fifth digit can then move tau by
 * tens of hours. RoadRunner does the same on the same inputs (the port agrees
 * with it to the row); the sensitivity belongs to the rule, not to a solver.
 *
 * The test: apply the rule again with the tau variable shifted by every
 * amount between -`shift` and +`shift` (default 0.01 g/L, twice the largest
 * difference seen between the lab's charge and the flowsheet's) and collect
 * the harvest rows it can give. `ill` is true when they spread over more than
 * `material` (default 10 %) of the reported batch time.
 *
 * @param {object} out            a result of simulateBatch
 * @param {object} [o]
 * @param {number} [o.shift]      half-width of the shifts tried, in units of the tau variable
 * @param {number} [o.steps]      shifts tried on each side
 * @param {number} [o.material]   spread, as a fraction of tau, from which the harvest counts as ill-defined
 * @returns {null | {variable: string, decimals: number, shift: number, row: number, tau: number,
 *            rows: number[], candidates: Array<{rowFrom, rowTo, from, to, own}>, low: number, high: number,
 *            span: number, level: number, boundary: number, ill: boolean}}
 *   null when the run has no harvest row chosen by a 'min' or 'max' rule.
 *   `candidates`: the harvest times the shifts give, grouped into separate
 *   stretches of time (h), earliest first; `own` marks the one holding the
 *   reported tau. `level`: the extreme value the variable settles at;
 *   `boundary`: the rounding boundary nearest to it.
 */
export function harvestConditioning(out, { shift = 0.01, steps = 20, material = 0.1 } = {}) {
  const opt = out?.inputs?.options, policy = opt?.tau_update_policy;
  const r = out?.results;
  if (!Array.isArray(policy) || (policy[0] !== 'min' && policy[0] !== 'max')) return null;
  if (!r || !Number.isInteger(r.tau_index) || r.tau_update_success !== true) return null;
  const key = seriesKeyOf(policy[1]);
  const t = out.t, column = key === 'time' ? t : out.series?.[key], counts = out.series?.n_spikes;
  const n = t?.length ?? 0;
  if (!column || column.length !== n || n < 3 || !counts) return null;
  const decimals = opt.n_decimals ?? 0;
  let offset = 0;                                  // rows at or after the last spike, as in assemble()
  while (offset < n - 1 && counts[offset] !== counts[n - 1]) offset++;
  const shifted = new Float64Array(n);
  const found = new Set();
  for (let i = -steps; i <= steps; i++) {
    const d = shift * i / steps;
    for (let k = 0; k < n; k++) shifted[k] = column[k] + d;
    const [row, ok] = selectTauIndex(t, shifted, n, offset, null, policy, decimals);
    if (ok) found.add(row);
  }
  found.add(r.tau_index);
  const rows = [...found].sort((a, b) => a - b);
  // separate stretches: rows more than 5 % of the run apart do not belong together
  const gap = Math.max(3, Math.round(0.05 * (n - 1)));
  const candidates = [];
  for (const row of rows) {
    const last = candidates[candidates.length - 1];
    if (last && row - last.rowTo <= gap) { last.rowTo = row; last.to = t[row]; } else candidates.push({ rowFrom: row, rowTo: row, from: t[row], to: t[row], own: false });
  }
  for (const c of candidates) c.own = r.tau_index >= c.rowFrom && r.tau_index <= c.rowTo;
  let level = policy[0] === 'min' ? Infinity : -Infinity;
  for (let k = offset; k < n; k++) level = policy[0] === 'min' ? Math.min(level, column[k]) : Math.max(level, column[k]);
  const unit = Math.pow(10, -decimals);
  const boundary = (Math.floor(level / unit) + 0.5) * unit;
  const low = t[rows[0]], high = t[rows[rows.length - 1]], tau = t[r.tau_index];
  const span = high - low;
  return {
    variable: key, decimals, shift, row: r.tau_index, tau, rows, candidates, low, high, span, level, boundary,
    ill: span > material * Math.max(tau, t[1] - t[0]) && rows.length > 1,
  };
}

// -------------------------------------------------------------- simulation
/**
 * Simulate one fed-batch fermentation the way V406 does. Pure and
 * synchronous; never throws: problems are reported through `status`.
 *
 * Every field is optional; the defaults are the plant's baseline (scenario A
 * kinetics, V406_DEFAULTS).
 *
 * @param {object} input
 * @param {object} [input.parameters]
 *   Model constants by Antimony id (k_1h ... k_17ie, kLa, C_O2_sat,
 *   anaerobic_growth_mult, D, S_f; see PARAMETERS). Missing ones keep the
 *   shipped value. The feeding/aeration variables of the RoadRunner model
 *   (threshold_conc_glu_spike, target_conc_glu_spike, conc_glu_feed_spike,
 *   max_n_glu_spikes, stage_1_max_time, stage_1_max_x) are also read from
 *   here when `feeding`/`aeration` do not give them.
 * @param {object} [input.initial]
 *   State at t = 0, g per litre of water: s_glu (default: the target), x
 *   (default 0.0035), s_EtOH, s_IBO, s_acetate, s_pyr, s_acetald, s_AL,
 *   s_DHI, s_KIV, s_isobutald (default 0); the biomass fractions X_a (0.1)
 *   and X_AcDH (0.0075); env (1), the working volume at t = 0.
 * @param {object} [input.feeding]
 *   target_conc, threshold_conc, spike_conc (g/L), max_n_spikes, tau_max (h),
 *   spike_retry (true: the plant's reduce-then-retry loop on the spike cap;
 *   false: integrate once with max_n_spikes).
 * @param {object} [input.aeration]
 *   stage_1_max_time (h), stage_1_max_x (g/L): air is switched off at the
 *   first of the two; null = no such limit. stop_when_cell_density_plateaus,
 *   factor_for_cell_density_plateau (AerationSpec). kLa, C_O2_sat and
 *   anaerobic_growth_mult are accepted here as well as in `parameters`.
 * @param {object} [input.options]
 *   n_points (output rows, linspace(0, tau_max, n_points); default 1000),
 *   tau_update_policy (['min'|'max', variable] | ['equals', variable, value]
 *   | null; default ['min', '[s_glu]']), n_decimals (0), tau (h, used when
 *   the policy is null), max_fed_batch_volume_ratio (20), rtol (1e-6),
 *   atol (1e-10), max_steps (200000), diagnostics (true: also return the
 *   diagnostic series).
 * @returns {{t: number[], series: object, seriesMeta: object, events: object,
 *            results: object, status: string, ok: boolean, message: string,
 *            warnings: string[], stats: object, inputs: object}}
 *   t, series, seriesMeta, events {spikes, aeration_end, tau, tau_max} and
 *   results have the shape of scenarios[id].fermentation in plant_data.json
 *   (see SERIES for all series). Extra: events.spike_times/spike_volumes (the
 *   event instants, between output rows), events.aeration_switch (instant the
 *   air went off, null if never), events.tau_index; results.tau_index,
 *   tau_update_success, aeration_end, cumulative_O2, cap_accepted,
 *   feed_volume_added, glucose_fed, carbon_recovery; `status` (see STATUS),
 *   `message` (plain language, empty when ok), `warnings`, `stats`
 *   (integrator counters, kinetic_runs) and `inputs` (the complete resolved
 *   inputs, which can be passed back in). A run that is abandoned (max_steps,
 *   integration_failed, runaway volume) returns the rows computed so far and
 *   empty results.
 */
export function simulateBatch(input = {}) {
  let cfg;
  try {
    cfg = normalizeInputs(input ?? {});
  } catch (err) {
    cfg = { error: `Could not read the inputs: ${err?.message ?? err}`, warnings: [] };
  }
  if (cfg.error) return emptyResult(cfg, 'invalid_input', cfg.error);
  try {
    return run(cfg);
  } catch (err) {   // never throw into the UI
    return emptyResult(cfg, 'integration_failed', `Unexpected failure: ${err?.message ?? err}`);
  }
}

function emptyResult(cfg, status, message) {
  return {
    t: [], series: {}, seriesMeta: {},
    events: { spikes: [], aeration_end: null, tau: null, tau_max: cfg?.feeding?.tau_max ?? null },
    results: {},
    status, ok: false, message, warnings: cfg?.warnings ?? [],
    stats: { steps: 0, accepted: 0, rejected: 0, rhs_evaluations: 0, jacobians: 0, kinetic_runs: 0 },
    inputs: cfg?.parameters ? inputsEcho(cfg) : null,
  };
}

function inputsEcho(cfg) {
  const inf = (v) => (Number.isFinite(v) ? v : null);
  return {
    parameters: { ...cfg.parameters },
    initial: { ...cfg.initial },
    feeding: { ...cfg.feeding },
    aeration: { ...cfg.aeration, stage_1_max_time: inf(cfg.aeration.stage_1_max_time),
                stage_1_max_x: inf(cfg.aeration.stage_1_max_x) },
    options: { ...cfg.options },
  };
}

function run(cfg) {
  const { parameters: p, initial: init, feeding: feed, aeration: aer, options: opt } = cfg;
  const model = createModel(p);
  const st = createRodas4(N_STATE, model.rhs, { nJac: N_DYN });
  const atol = new Float64Array(N_STATE).fill(opt.atol);
  atol[S.CO2] = Math.max(opt.atol, 1e-8); atol[S.O2] = Math.max(opt.atol, 1e-8);
  st.setTolerances(opt.rtol, atol);

  const nPts = opt.n_points;
  const tEnd = feed.tau_max;
  const thr = feed.threshold_conc, target = feed.target_conc, feedConc = feed.spike_conc;
  const xMax = aer.stage_1_max_x, tStage = aer.stage_1_max_time;
  const dtOut = tEnd / (nPts - 1);
  const gridTime = (i) => (i === nPts - 1 ? tEnd : i * dtOut);

  // Output rows of the run being integrated.
  const rowsY = new Float64Array(nPts * N_STATE);
  const rowEnv = new Float64Array(nPts), rowTot = new Float64Array(nPts);
  const rowN = new Float64Array(nPts), rowAer = new Float64Array(nPts);
  const tmp = new Float64Array(N_STATE);

  // Mutable state of the run (everything the events touch).
  const run_ = {
    t: 0, env: init.env, totVol: 0, lastVol: 0, nSp: 0, aer: 1,
    trigS: false, trigX: false, nextRow: 0, aerSwitch: null,
  };
  const spikeTimes = [], spikeVolumes = [], checkpoints = [];
  let status = 'ok', message = '';
  let steps = 0;
  const y = st.y;

  const tolG = (level) => 1e-11 * Math.max(1, Math.abs(level));

  function record(row, src) {
    const o = row * N_STATE;
    for (let i = 0; i < N_STATE; i++) rowsY[o + i] = src[i];
    rowEnv[row] = run_.env; rowTot[row] = run_.totVol; rowN[row] = run_.nSp; rowAer[row] = run_.aer;
  }

  // Did the last ATTEMPTED step push a concentration below zero (see NEGATIVE_TOL)?
  function crossedZero() {
    const yn = st.yNew;
    for (let i = 0; i < N_SPECIES; i++) if (yn[i] < -NEGATIVE_TOL && yn[i] < y[i]) return true;
    return false;
  }

  // Root of s*(dense(theta) - level) on (0, 1] of the last ATTEMPTED step,
  // positive at 0 and <= 0 at 1 (Illinois-type regula falsi).
  function rootTrial(idx, level, sgn) {
    let a = 0, fa = sgn * (y[idx] - level);
    let b = 1, fb = sgn * (st.yNew[idx] - level);
    // already on the level (within the event tolerance): the step ends on it
    if (!(fa > 0) || !(fb < -tolG(level))) return 1;
    let side = 0;
    for (let it = 0; it < 80; it++) {
      let c = (a * fb - b * fa) / (fb - fa);
      if (!(c > a && c < b)) c = 0.5 * (a + b);
      const fc = sgn * (st.denseTrialAt(c, idx) - level);
      if (fc === 0 || (b - a) < 1e-15) return c;
      if (fc > 0) { a = c; fa = fc; if (side === 1) fb *= 0.5; side = 1; }
      else { b = c; fb = fc; if (side === -1) fa *= 0.5; side = -1; }
    }
    return b;
  }

  // Earliest state event inside the last attempted step: sets evType/evTheta.
  let evType = EVENT_NONE, evTheta = 1, cap = 0;
  function detect() {
    evType = EVENT_NONE; evTheta = 1;
    // glucose spike: `s_glu <= threshold && n < max` turning true
    if (!run_.trigS && run_.nSp < cap && st.yNew[S.GLU] - thr <= tolG(thr)) {
      evType = EVENT_SPIKE; evTheta = rootTrial(S.GLU, thr, 1);
    }
    // end of stage 1: `x >= stage_1_max_x` turning true
    if (run_.aer && !run_.trigX && xMax < Infinity && xMax - st.yNew[S.X] <= tolG(xMax)) {
      const th = rootTrial(S.X, xMax, -1);
      if (evType === EVENT_NONE || th < evTheta) { evType = EVENT_X; evTheta = th; }
    }
  }

  function applySpike() {
    // Checkpoint of the instant before the spike: with a cap one lower, the
    // run is identical up to here and simply does not spike.
    checkpoints.push({
      t: run_.t, y: Float64Array.from(y), env: run_.env, totVol: run_.totVol, lastVol: run_.lastVol,
      nSp: run_.nSp, aer: run_.aer, trigX: run_.trigX, nextRow: run_.nextRow, aerSwitch: run_.aerSwitch,
    });
    // event a (values at trigger time): volume of feed that restores the target
    const dV = run_.env * (target - y[S.GLU]) / (feedConc - target);
    // event b: the volume grows; amounts are conserved, concentrations dilute
    const envNew = run_.env + dV;
    const dil = run_.env / envNew;
    for (let i = 0; i < N_SPECIES; i++) y[i] *= dil;
    run_.env = envNew; run_.totVol += dV; run_.lastVol = dV;
    // event c: glucose is set to the target, the counter increments
    y[S.GLU] = target;
    run_.nSp += 1;
    spikeTimes.push(run_.t); spikeVolumes.push(dV);
    model.setVolume(run_.env, init.env);
    run_.trigS = (y[S.GLU] <= thr) && (run_.nSp < cap);
    run_.trigX = y[S.X] >= xMax;
  }

  /** Integrate the current run state to tEnd with spike cap `cap_`. */
  function integrate(cap_) {
    cap = cap_;
    model.setAerobic(run_.aer); model.setVolume(run_.env, init.env);
    st.stateChanged();
    st.t = run_.t;
    // rows at the current time carry the current (post-event) state
    while (run_.nextRow < nPts && gridTime(run_.nextRow) <= run_.t) record(run_.nextRow++, y);
    let h = st.initialStep(tEnd - run_.t);
    while (run_.t < tEnd) {
      // the clock event `time >= stage_1_max_time` (false at t = 0, so > 0)
      let tStop = tEnd, stopIsStage = false;
      if (run_.aer && tStage > 0 && tStage > run_.t && tStage <= tEnd) { tStop = tStage; stopIsStage = true; }
      const left = tStop - run_.t;
      let hTry = h, hitStop = false;
      if (!(hTry < left / 1.01)) { hTry = left; hitStop = true; }
      if (++steps > opt.max_steps) {
        status = 'max_steps';
        message = `The integrator used its ${opt.max_steps} steps at t = ${run_.t.toPrecision(4)} h.`;
        return false;
      }
      let err = st.attempt(hTry);
      const wentNegative = err <= 1 && crossedZero();
      if (!(err <= 1) || wentNegative) {
        st.reject();
        h = wentNegative ? 0.25 * hTry : hTry * st.factorFor(err);
        if (!(h > 1e-14 * Math.max(1, run_.t))) {
          status = 'integration_failed';
          message = `The step size collapsed at t = ${run_.t.toPrecision(4)} h `
            + '(the rate laws returned non-finite numbers or the system became too stiff).';
          return false;
        }
        continue;
      }
      // State events: shorten the step until it ends on the event.
      detect();
      let redoFailed = false;
      for (let it = 0; evType !== EVENT_NONE && evTheta < 1 - 1e-13 && it < 12; it++) {
        hTry *= evTheta; hitStop = false;
        steps++;
        err = st.attempt(hTry);
        if (!(err <= 1) || crossedZero()) { redoFailed = true; break; }
        detect();
      }
      if (redoFailed) { st.reject(); h = err <= 1 ? 0.25 * hTry : hTry * st.factorFor(err); continue; }

      st.accept(err);
      const tOld = st.tOld, hOld = st.hOld;
      const tNew = hitStop ? tStop : st.t;
      st.t = tNew; run_.t = tNew;
      h = st.h;
      const eventHere = evType !== EVENT_NONE || (hitStop && stopIsStage);
      // output rows inside the step (strictly before an event at its end)
      while (run_.nextRow < nPts) {
        const tg = gridTime(run_.nextRow);
        if (tg > tNew || (eventHere && tg >= tNew)) break;
        if (tg >= tNew) record(run_.nextRow, y);
        else { st.dense((tg - tOld) / hOld, tmp); record(run_.nextRow, tmp); }
        run_.nextRow++;
      }
      if (eventHere) {
        if (evType === EVENT_SPIKE) {
          applySpike();
          if (run_.env / init.env > HARD_VOLUME_RATIO) {
            status = 'volume_ratio_exceeded';
            message = `The working volume grew more than ${HARD_VOLUME_RATIO}x after ${run_.nSp} spikes: `
              + 'the spike feed is too dilute compared with the target concentration.';
            return false;
          }
        }
        if (evType === EVENT_X || (hitStop && stopIsStage)) {
          // either stage-1 event: is_aerobic = 0
          run_.aer = 0; run_.aerSwitch = tNew; run_.trigX = y[S.X] >= xMax;
          model.setAerobic(0);
        }
        st.stateChanged();
        while (run_.nextRow < nPts && gridTime(run_.nextRow) <= tNew) record(run_.nextRow++, y);
        if (run_.t < tEnd) h = Math.min(h, st.initialStep(tEnd - run_.t));
      } else {
        // Trigger values at the accepted state. A trigger that is true
        // without having fired (true since t = 0) stays latched until its
        // condition turns false again (possible only with dilution, D > 0).
        run_.trigS = (y[S.GLU] <= thr) && (run_.nSp < cap);
        run_.trigX = y[S.X] >= xMax;
      }
    }
    return true;
  }

  // ---- initial charge (NSKBatchReactor._reset_and_simulate) ----------------
  for (let i = 0; i < N_SPECIES; i++) y[i] = init[SPECIES_IDS[i]];
  y[S.XA] = init.X_a; y[S.XACDH] = init.X_AcDH; y[S.CO2] = 0; y[S.O2] = 0;
  st.reset(0, y, 0);
  model.rates(y);
  let rateSum = 0;
  for (let i = 0; i < N_RATES; i++) rateSum += model.R[i];
  if (!Number.isFinite(rateSum)) {
    return emptyResult(cfg, 'invalid_input',
      'The rate laws are not finite for this initial state: check for extreme parameter values.');
  }
  const carbonInitial = carbonOf(y, init.env);

  // ---- full run, then the reduce-then-retry loop ---------------------------
  const cap0 = feed.max_n_spikes;
  run_.trigS = (y[S.GLU] <= thr) && (0 < cap0);   // already-true triggers never fire
  run_.trigX = y[S.X] >= xMax;
  let completed = integrate(cap0);
  let kineticRuns = 1;
  if (completed && feed.spike_retry) {
    // setattr(model, 'max_n_glu_spikes', count - 1); SpikeReduceRetry.run
    let retryCap = run_.nSp - 1;
    while (completed && !(Math.abs(y[S.GLU]) < 0.005) && retryCap > 0) {
      const ck = checkpoints[retryCap];
      y.set(ck.y);
      run_.t = ck.t; run_.env = ck.env; run_.totVol = ck.totVol; run_.lastVol = ck.lastVol;
      run_.nSp = ck.nSp; run_.aer = ck.aer; run_.trigX = ck.trigX; run_.nextRow = ck.nextRow;
      run_.aerSwitch = ck.aerSwitch;
      run_.trigS = false;                       // n == cap: the trigger is false from here on
      spikeTimes.length = retryCap; spikeVolumes.length = retryCap; checkpoints.length = retryCap;
      completed = integrate(retryCap);
      kineticRuns++;
      retryCap -= 1;
    }
  }

  const nRows = completed ? nPts : run_.nextRow;
  const stats = {
    steps: st.nSteps, accepted: st.nAccepted, rejected: st.nRejected,
    rhs_evaluations: st.nRhs, jacobians: st.nJacEvals, kinetic_runs: kineticRuns,
  };
  if (nRows < 1) {
    const r = emptyResult(cfg, status, message);
    r.stats = stats;
    return r;
  }
  return assemble(cfg, model, {
    nRows, completed, status, message, stats, rowsY, rowEnv, rowTot, rowN, rowAer, gridTime,
    spikeTimes, spikeVolumes, aerSwitch: run_.aerSwitch, capAccepted: run_.nSp, carbonInitial,
  });

  function carbonOf(state, env) {
    let c = 0;
    for (let i = 0; i < N_SPECIES; i++) c += CARBON_FRACTION[SPECIES_IDS[i]] * state[i];
    return c * env;
  }
}

// ---------------------------------------------------------- post-processing
function assemble(cfg, model, sim) {
  const { parameters: p, initial: init, feeding: feed, aeration: aer, options: opt } = cfg;
  const { nRows: n, rowsY, rowEnv, rowTot, rowN, rowAer, gridTime } = sim;
  const warnings = [...cfg.warnings];
  let { status, message } = sim;

  const t = new Float64Array(n);
  const col = {};
  for (const s of SERIES) if (opt.diagnostics || !s.diagnostic) col[s.key] = new Float64Array(n);
  const yRow = new Float64Array(N_STATE);
  const R = model.R;
  const target = feed.target_conc, feedConc = feed.spike_conc;
  const CF = CARBON_FRACTION;
  for (let i = 0; i < n; i++) {
    const o = i * N_STATE;
    for (let k = 0; k < N_STATE; k++) yRow[k] = rowsY[o + k];
    // An empty pool (no flux in or out, e.g. the isobutanol branch of the wild
    // type) picks up round-off of either sign in the linear algebra; report 0.
    for (let k = 0; k < N_SPECIES; k++) if (Math.abs(yRow[k]) < ROUND_OFF) yRow[k] = 0;
    const env = rowEnv[i], tot = rowTot[i], time = gridTime(i);
    t[i] = time;
    model.setAerobic(rowAer[i]); model.setVolume(env);
    model.rates(yRow);
    const e = yRow[S.ETOH], ibo = yRow[S.IBO], g = yRow[S.GLU];
    // tot_mass_glu := conc_glu_feed_spike*tot_vol + target_conc_glu_spike*(env - tot_vol)
    const totMassGlu = feedConc * tot + target * (env - tot);
    col.glucose[i] = g; col.ethanol[i] = e; col.isobutanol[i] = ibo; col.cells[i] = yRow[S.X];
    col.active_cells[i] = R[R_ID.a]; col.acetate[i] = yRow[S.ACE];
    col.acetaldehyde[i] = yRow[S.ALD]; col.pyruvate[i] = yRow[S.PYR];
    col.volume[i] = env; col.aerobic[i] = rowAer[i];
    col.qO2[i] = R[R_ID.qO2]; col.f_O2[i] = R[R_ID.f_O2];
    col.n_spikes[i] = rowN[i]; col.feed_volume_added[i] = tot;
    col.ethanol_yield[i] = e * env / totMassGlu;
    col.isobutanol_yield[i] = ibo * env / totMassGlu;
    col.ethanol_yield_consumed[i] = e * env / (totMassGlu - g * env);
    col.isobutanol_yield_consumed[i] = ibo * env / (totMassGlu - g * env);
    col.ethanol_productivity[i] = time > 0 ? e / time : 0;        // prod_EtOH := s_EtOH/time
    col.isobutanol_productivity[i] = time > 0 ? ibo / time : 0;
    if (!opt.diagnostics) continue;
    col.acetolactate[i] = yRow[S.AL]; col.dihydroxyisovalerate[i] = yRow[S.DHI];
    col.ketoisovalerate[i] = yRow[S.KIV]; col.isobutyraldehyde[i] = yRow[S.IBA];
    col.active_fraction[i] = yRow[S.XA]; col.acdh_fraction[i] = yRow[S.XACDH];
    col.r1[i] = R[0]; col.r2[i] = R[1]; col.r3[i] = R[2]; col.r4[i] = R[3]; col.r5[i] = R[4];
    col.r6[i] = R[5]; col.r7[i] = R[6]; col.r8[i] = R[7]; col.r9[i] = R[8]; col.r10[i] = R[9];
    col.r11[i] = R[10]; col.r13[i] = R[11]; col.r14[i] = R[12]; col.r15[i] = R[13];
    col.r16[i] = R[14]; col.r17[i] = R[15];
    col.mu[i] = R[R_ID.mu]; col.qCO2[i] = R[R_ID.qCO2];
    col.OUR[i] = R[R_ID.O2_rate]; col.OUR_demand[i] = R[R_ID.OUR_demand];
    col.OTR_max[i] = R[R_ID.OTR_max]; col.CER[i] = R[R_ID.CO2_rate];
    col.qs[i] = (R[0] + R[6]) / yRow[S.X];                        // specific glucose uptake
    col.glucose_fed[i] = totMassGlu;
    col.CO2_evolved[i] = yRow[S.CO2]; col.O2_consumed[i] = yRow[S.O2];
    // carbon in the broth + CO2 evolved, over carbon charged + fed
    let carbon = 0;
    for (let k = 0; k < N_SPECIES; k++) carbon += CF[SPECIES_IDS[k]] * yRow[k];
    carbon = carbon * env + CF.CO2 * yRow[S.CO2];
    col.carbon_recovery[i] = carbon / (sim.carbonInitial + CF.s_glu * feedConc * tot);
  }

  // ---- validators, on the model state at the end of the run -----------------
  let tauIndex = n - 1, tauOk = false, stopIndex = n - 1, cumulativeO2 = 0;
  if (sim.completed) {
    const last = n - 1;
    // _negative_concentration_validator: round(c, 2) < 0
    const negative = ['cells', 'glucose', 'ethanol', 'isobutanol', 'acetate']
      .filter((k) => npRound(col[k][last], 2) < 0);
    if (negative.length) {
      status = 'mass_balance_error';
      message = `Negative concentration at the end of the run (${negative.join(', ')}).`;
    } else if (col.ethanol_yield[last] > 0.511 || col.isobutanol_yield[last] > 0.410) {
      // _yield_over_theoretical_validator
      status = 'mass_balance_error';
      message = 'Yield over the theoretical maximum (0.511 g ethanol or 0.410 g isobutanol per g glucose '
        + 'added) at the end of the run. Glucose added is counted from the target concentration, so an '
        + 'initial charge richer than the target, or product already in the charge, also trips this check.';
    }

    // ---- tau: rows at or after the last spike (NSKBatchReactor._last_spike_row)
    const policy = opt.tau_update_policy;
    let offset = 0;
    if (policy !== null) {
      const finalCount = rowN[last];
      while (offset < last && rowN[offset] !== finalCount) offset++;
    }
    const tauCol = policy === null ? null
      : (seriesKeyOf(policy[1]) === 'time' ? t : columnFor(seriesKeyOf(policy[1])));
    [tauIndex, tauOk] = selectTauIndex(t, tauCol, n, offset, opt.tau ?? feed.tau_max, policy, opt.n_decimals);

    // ---- aeration bookkeeping (AerationSpec) ------------------------------
    [stopIndex, cumulativeO2] = aerationStop(t, col, n, tauIndex, aer);
  }

  function columnFor(key) {
    if (col[key]) return col[key];
    // a diagnostic series requested by the tau policy while diagnostics are off
    throw new Error(`tau_update_policy needs the series "${key}": enable options.diagnostics.`);
  }

  // ---- results: the tau row -------------------------------------------------
  const k = tauIndex;
  const tau = t[k];
  const env = rowEnv[k], added = rowTot[k];
  const volumeRatio = env - added > 0 ? env / (env - added) : Infinity;
  const results = {
    ethanol_titer: col.ethanol[k],
    ethanol_yield: finiteOrNull(col.ethanol_yield[k]),
    ethanol_productivity: tau > 0 ? col.ethanol[k] / tau : 0,
    isobutanol_titer: col.isobutanol[k],
    isobutanol_yield: finiteOrNull(col.isobutanol_yield[k]),
    isobutanol_productivity: tau > 0 ? col.isobutanol[k] / tau : 0,
    n_spikes: Math.round(rowN[k]),
    tau,
    cell_density: col.cells[k],
    active_cell_density: col.active_cells[k],
    glucose_residual: col.glucose[k],
    acetate: col.acetate[k],
    combined_yield: finiteOrNull(col.ethanol_yield[k] + col.isobutanol_yield[k]),
    ethanol_yield_consumed: finiteOrNull(col.ethanol_yield_consumed[k]),
    isobutanol_yield_consumed: finiteOrNull(col.isobutanol_yield_consumed[k]),
    volume_ratio: volumeRatio,
    feed_volume_added: added,
    glucose_fed: feedConc * added + target * (env - added),
    tau_index: k,
    tau_update_success: tauOk,
    aeration_end: t[stopIndex],
    cumulative_O2: cumulativeO2,
    cap_accepted: sim.capAccepted,          // spikes of the accepted run (= its effective cap)
  };
  if (opt.diagnostics) results.carbon_recovery = col.carbon_recovery[k];

  // ---- status ----------------------------------------------------------------
  if (status === 'ok' && sim.completed) {
    if (volumeRatio > opt.max_fed_batch_volume_ratio) {
      // _check_fed_batch_volume_ratio (FeedingStrategyError in the package)
      status = 'volume_ratio_exceeded';
      message = `The working volume grew ${volumeRatio.toPrecision(4)}x over the batch `
        + `(${results.n_spikes} spikes), more than the ${opt.max_fed_batch_volume_ratio}x the plant allows: `
        + 'the initial charge would be too small a share of the fermentor. '
        + 'Use a more concentrated spike feed, a narrower band or fewer spikes.';
    } else if (!tauOk) {
      status = 'stalled';
      message = opt.tau_update_policy && opt.tau_update_policy[0] === 'equals'
        ? 'The tau rule found no matching row; the end of the run is reported.'
        : 'The culture never got going: the tau variable stayed flat, so the end of the run is reported.';
    }
  }
  if (status === 'ok' && !(Math.abs(col.glucose[n - 1]) < 0.005)) {
    warnings.push('Glucose is left at the end of the run (the culture stopped before using the sugar).');
  }

  // ---- events ----------------------------------------------------------------
  // `spikes`: first output row that shows the new spike count (what a reader
  // of the package's results table sees); `spike_times`: the event instants.
  const spikes = [];
  for (let i = 1; i < n; i++) {
    for (let c = Math.round(rowN[i] - rowN[i - 1]); c > 0; c--) spikes.push(t[i]);
  }
  const events = {
    spikes,
    aeration_end: sim.completed ? t[stopIndex] : null,
    tau: sim.completed ? tau : null,
    tau_max: feed.tau_max,
    spike_times: sim.spikeTimes.filter((ts) => ts <= t[n - 1]),
    spike_volumes: sim.spikeVolumes.slice(0, sim.spikeTimes.filter((ts) => ts <= t[n - 1]).length),
    aeration_switch: sim.aerSwitch,
    tau_index: sim.completed ? k : null,
  };

  const series = {}, seriesMeta = {};
  for (const s of SERIES) {
    if (!col[s.key]) continue;
    series[s.key] = toArray(col[s.key], n);
    seriesMeta[s.key] = { label: s.label, units: s.units, var: s.var };
    if (s.basis) seriesMeta[s.key].basis = s.basis;
    if (s.group) seriesMeta[s.key].group = s.group;
    if (s.description) seriesMeta[s.key].description = s.description;
  }

  return {
    t: toArray(t, n), series, seriesMeta, events,
    results: sim.completed ? results : {},
    status, ok: status === 'ok', message, warnings,
    stats: sim.stats,
    inputs: inputsEcho(cfg),
  };
}

/**
 * AerationSpec.resolve_stop_index and compute_cumulative_O2
 * (nskinetics/units/batch_reactor.py): returns [stop row, cumulative O2].
 * cumulative O2 = sum over the rows before the stop row of qO2*x*dt, i.e.
 * mmol O2 per litre (left Riemann sum on the output grid).
 */
function aerationStop(t, col, n, tauIndex, aer) {
  let stop = tauIndex;
  if (aer.stop_when_cell_density_plateaus) {
    // _tau_index_cell_density_plateau
    const x = col.cells;
    let maxGrowth = -Infinity, iMax = 0;
    for (let i = 0; i < n - 1; i++) {
      const gr = x[i + 1] - x[i];
      if (gr > maxGrowth) { maxGrowth = gr; iMax = i; }
    }
    stop = n - 1;
    for (let i = iMax; i < n - 1; i++) {
      if (x[i + 1] - x[i] < aer.factor_for_cell_density_plateau * maxGrowth) { stop = i - 1; break; }
    }
    // Python index -1 (plateau at the very first row): time[-1], stepwise[:-1]
    if (stop < 0) {
      let all = 0;
      for (let i = 0; i < n - 2; i++) all += col.qO2[i] * col.cells[i] * (t[i + 1] - t[i]);
      return [n - 1, all];
    }
  } else {
    for (let i = 0; i < n; i++) if (col.aerobic[i] === 0) { stop = Math.min(tauIndex, i); break; }
  }
  let sum = 0;
  for (let i = 0; i < stop && i < n - 1; i++) sum += col.qO2[i] * col.cells[i] * (t[i + 1] - t[i]);
  return [stop, sum];
}
