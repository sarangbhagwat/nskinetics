// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Kinetics of the fermentor (README section 7): a dependency-free port of the
// S. cerevisiae fed-batch model `bhagwat2026`
// (nskinetics/models/s_cerevisiae_ferm_fb_inhib_mod_ibo) and of the way V406
// (nskinetics/units/fermentation.py, batch_reactor.py) runs it. Pure and
// synchronous: no DOM, no globals, no imports outside this folder.
//
//   model.js       the Antimony right-hand side as RoadRunner evaluates it
//   integrator.js  RODAS4, an L-stable Rosenbrock method with dense output
//   batch.js       V406: charge, spikes, aeration, spike retry, tau, results
//   metadata.js    parameters, species, reactions, series described for a UI
//
// Quick use
// ---------
//   import { simulateBatch, inputsFromScenario } from './kinetics/index.js';
//   const run = simulateBatch(inputsFromScenario(plantData.scenarios.A));
//   run.t, run.series.ethanol, run.events.tau, run.results.ethanol_titer
//   run.status   // a key of STATUS: 'ok' | 'stalled' | 'volume_ratio_exceeded' |
//                // 'mass_balance_error' | 'max_steps' | 'integration_failed' | 'invalid_input'
//   run.message  // plain-language explanation when status is not 'ok'
//
// The inputs of simulateBatch are documented on the function (batch.js);
// PARAMETERS, OPERATING_VARIABLES, SPECIES, REACTIONS and SERIES describe
// them and the outputs for a UI.

export { simulateBatch, normalizeInputs, selectTauIndex, harvestConditioning, V406_DEFAULTS, STATUS, MIN_SPIKE_THRESHOLD } from './batch.js';
export {
  createModel, resolveParameters, DEFAULT_PARAMETERS, DEFAULT_INITIAL_FRACTIONS, CARBON_FRACTION,
  SATURATION_CONSTANTS, SPECIES_IDS, STATE_IDS, RATE_IDS, S as STATE_INDEX, R_ID as RATE_INDEX, N_SPECIES, N_DYN, N_STATE,
} from './model.js';
export { createRodas4 } from './integrator.js';
export {
  PARAMETERS, PARAMETER_BY_ID, OPERATING_VARIABLES, SPECIES, REACTIONS, SERIES, SERIES_BY_KEY,
  ROLES, MODULES,
} from './metadata.js';

/**
 * Build the inputs of `simulateBatch` from one scenario record of
 * plant_data.json (`plantData.scenarios[id]`, or just its `kinetics` block).
 *
 * @param {object} scenario
 * @param {object} [how]
 * @param {boolean} [how.replay=true]
 *   true: reproduce the exported trajectory, i.e. integrate once with the
 *   spike cap the plant accepted (`kinetics.spike.cap_accepted`, no retry).
 *   false: start again from the cap the scenario asked for
 *   (`kinetics.spike.cap_requested`) with the spike retry on, which is what
 *   to use as the starting point for sliders.
 * @returns {{parameters, initial, feeding, aeration, options}}
 */
export function inputsFromScenario(scenario, { replay = true } = {}) {
  const k = scenario?.kinetics ?? scenario ?? {};
  const spike = k.spike ?? {}, aer = k.aeration ?? {}, integ = k.integration ?? {}, rule = k.tau_rule ?? {};
  const feedingRecord = scenario?.feeding ?? {};
  const num = (...c) => c.find((v) => typeof v === 'number' && Number.isFinite(v));
  const cap = replay ? num(spike.cap_accepted, feedingRecord.n_spikes, spike.cap_requested, feedingRecord.max_n_spikes)
    : num(spike.cap_requested, feedingRecord.max_n_spikes, spike.cap_accepted);
  // a limit that is absent or null means "never" (JSON cannot carry Infinity)
  const lim = (v) => (v === undefined ? undefined : (typeof v === 'number' ? v : null));
  const feeding = {
    target_conc: num(spike.target_conc, feedingRecord.target_conc),
    threshold_conc: num(spike.threshold_conc, feedingRecord.threshold_conc),
    spike_conc: num(spike.feed_conc, feedingRecord.spike_conc),
    max_n_spikes: cap,
    tau_max: num(integ.t_end, feedingRecord.tau_max),
    spike_retry: !replay,
  };
  const aeration = {
    stage_1_max_time: lim(aer.stage_1_max_time),
    stage_1_max_x: lim(aer.stage_1_max_x),
    stop_when_cell_density_plateaus: !!aer.stop_when_cell_density_plateaus,
  };
  const options = { n_points: num(integ.n_points) };
  if (rule.policy !== undefined) options.tau_update_policy = rule.policy;
  if (typeof rule.decimals === 'number') options.n_decimals = rule.decimals;
  if (typeof rule.tau === 'number') options.tau = rule.tau;
  for (const o of [feeding, aeration, options]) for (const key of Object.keys(o)) if (o[key] === undefined) delete o[key];
  return { parameters: { ...(k.parameters ?? {}) }, initial: { ...(k.initial ?? {}) }, feeding, aeration, options };
}
