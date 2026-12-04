// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Step 1 of the range audit of the fermentation lab: list one batch for every end of every input
// range the lab offers (slider and typed entry share the range), built with the lab's own input
// resolution, plus every preset that goes beyond a range (guided experiments, corners of the
// whole-plant map) and the hand-made hard cases below. Step 2 runs them through the real fermentor
// (RoadRunner) and writes data/kinetics_range_audit.json, which tests/kinetics.test.mjs compares
// the JavaScript kinetics against, case by case:
//
//   node docs/_twin_src/tests/make_range_audit_cases.mjs /tmp/audit_cases.json
//   python docs/_twin_src/tests/make_kinetics_reference.py --audit /tmp/audit_cases.json
//
// Step 2 keeps the runs of data/kinetics_range_audit.json whose inputs have not changed and runs
// only the new ones (a full run of some 230 cases takes about half an hour).
// No flowsheet is simulated. Re-run both steps when a range in src/kinetics/metadata.js or a
// lever in src/lab/inputs.js changes; tests/lab.test.mjs fails when a range end has no case.
import fs from 'node:fs';
import { fileURLToPath } from 'node:url';
import { DEFAULT_PARAMETERS, MIN_SPIKE_THRESHOLD, simulateBatch } from '../src/kinetics/index.js';
import { buildControls, resolveInputs, applyPatch, baselineInputs, LEVERS, leverControl, leverPatch, sameValue } from '../src/lab/inputs.js';
import { EXPERIMENTS } from '../src/lab/experiments.js';
import { surfaceOf, pointOk } from '../src/lab/plant.js';

const here = (p) => fileURLToPath(new URL(p, import.meta.url));
const data = JSON.parse(fs.readFileSync(here('../data/plant_data.json'), 'utf8'));

/** Scenario and controls audited: everything in the flagship (both products), the operating
 *  variables again in the wild-type ethanol scenario. */
export const AUDIT_SCENARIOS = [
  { id: 'opt_PI_TRY_informed', tag: 'TRY', pick: () => true, levers: true },
  { id: 'A', tag: 'A', pick: (c) => c.kind !== 'strain', levers: false },
];

/** Id of the audit case of one end of a control's range. */
export const auditId = (tag, key, end) => `range_${tag}_${key.replace(/^(parameters|feeding|initial|aeration)\./, '').replace(/^lever\./, 'lever_')}_${end}`;

/** [{id, group, scenario, description, patch}] for every range end (the baseline value itself is skipped). */
export function rangeCases(plantData = data) {
  const out = [];
  for (const sc of AUDIT_SCENARIOS) {
    const scenario = plantData.scenarios[sc.id];
    for (const c of buildControls(scenario)) {
      if (c.readOnly || !sc.pick(c)) continue;
      for (const end of ['min', 'max']) {
        if (sameValue(c[end], c.base)) continue;
        out.push({ id: auditId(sc.tag, c.key, end), group: 'range', scenario: sc.id, patch: { [c.key]: c[end] },
          description: `Range audit: ${c.label} at its ${end === 'min' ? 'lowest' : 'highest'} value (${c[end]}${c.units ? ` ${c.units}` : ''}) in scenario ${sc.id}; everything else as the plant ran it.` });
      }
    }
    if (!sc.levers) continue;
    for (const lever of LEVERS) {
      if (lever.type === 'parameter') continue;            // the parameter itself is a control above
      const c = leverControl(lever, scenario);
      for (const end of ['min', 'max']) {
        if (sameValue(c[end], c.base)) continue;
        out.push({ id: auditId(sc.tag, c.key, end), group: 'range', scenario: sc.id, patch: leverPatch(lever, scenario, c[end]),
          description: `Range audit: strain lever "${lever.label}" at its ${end === 'min' ? 'lowest' : 'highest'} value (${c[end]}) in scenario ${sc.id}.` });
      }
    }
  }
  return out;
}

const slug = (x) => String(x).replace(/[^A-Za-z0-9]+/g, '_');

/** Controls of a resolved batch that sit outside the range their slider offers: [{key, value, min, max}]. */
export function outsideRanges(scenario, edits) {
  const { values } = resolveInputs(scenario, edits);
  const out = [];
  for (const c of buildControls(scenario)) {
    const v = values[c.key];
    if (c.readOnly || typeof v !== 'number' || !Number.isFinite(v)) continue;
    if (v < c.min - 1e-12 || v > c.max + 1e-12) out.push({ key: c.key, value: v, min: c.min, max: c.max });
  }
  return out;
}

/**
 * The batches the lab runs with a value OUTSIDE a slider's range, which the range ends do not
 * cover: guided experiments set some inputs beyond them on purpose (a spike feed 5 % above the
 * target, glycolysis doubled, all the sugar in the first charge), and the whole-plant map lets
 * the student jump to the corners of its grid. Each is a case of its own.
 */
export function presetCases(plantData = data) {
  const out = [];
  for (const [id, scenario] of Object.entries(plantData.scenarios)) {
    const base = baselineInputs(scenario);
    let baseRun = null;
    for (const ex of EXPERIMENTS) {
      baseRun ??= simulateBatch(base);
      const env = { scenario, base, baseRun, plantData };
      if (!ex.applies(env)) continue;
      const reference = ex.reference(env);
      const refRun = simulateBatch(resolveInputs(scenario, reference).inputs);
      const runs = { reference, test: ex.test({ ...env, refRun }) };
      if (ex.also) runs.also = ex.also({ ...env, refRun });
      for (const [run, edits] of Object.entries(runs)) {
        const outside = outsideRanges(scenario, edits);
        if (!outside.length) continue;
        out.push({ id: `experiment_${slug(id)}_${slug(ex.id)}_${run}`, group: 'experiment', scenario: id, patch: applyPatch(scenario, {}, edits),
          description: `Guided experiment "${ex.title}" in scenario ${id}, its ${run} run: sets ${outside.map((o) => `${o.key} = ${o.value}`).join(', ')}, outside the slider range.` });
      }
    }
    const surface = surfaceOf(plantData, id);
    if (!surface) continue;
    const T = surface.axes.target_conc, C = surface.axes.max_n_spikes;
    for (const i of [0, T.length - 1]) for (const j of [0, C.length - 1]) {
      if (!pointOk(surface, i, j)) continue;
      out.push({ id: `surface_${slug(id)}_${i ? 'highest' : 'lowest'}_target_${j ? 'highest' : 'lowest'}_cap`, group: 'surface', scenario: id,
        patch: applyPatch(scenario, {}, { 'feeding.target_conc': T[i], 'feeding.max_n_spikes': C[j] }),
        description: `Corner of the whole-plant map of scenario ${id}: target ${T[i]} g/L, at most ${C[j]} spikes (the map sets the feeding strategy to its nodes).` });
    }
  }
  return out;
}

// The simulation-fidelity review's cases with the spike threshold at zero (where RoadRunner and
// this port fire the spike up to four output rows apart), re-run at the smallest threshold the
// kinetics accepts, and its other hard combinations that the lab's ranges still allow.
const T = MIN_SPIKE_THRESHOLD;
const HARD = [
  ['threshold_min_A_target_100', 'A', { 'feeding.target_conc': 100, 'feeding.threshold_conc': T }],
  ['threshold_min_B_target_20_cap_50', 'B', { 'feeding.target_conc': 20, 'feeding.threshold_conc': T, 'feeding.max_n_spikes': 50, 'initial.x': 2 }],
  ['threshold_min_TRY_cap_5_240h', 'opt_PI_TRY_informed', { 'feeding.threshold_conc': T, 'feeding.max_n_spikes': 5, 'feeding.tau_max': 240 }],
  ['threshold_min_A_target_20_feed_800_12h', 'A', { 'feeding.target_conc': 20, 'feeding.threshold_conc': T, 'feeding.max_n_spikes': 16, 'feeding.spike_conc': 800, 'feeding.tau_max': 12, 'initial.x': 1 }],
  ['threshold_min_B_cap_3', 'B', { 'feeding.threshold_conc': T, 'feeding.max_n_spikes': 3 }],
  ['hard_A_fast_tolerant_350_50_spikes', 'A', { 'parameters.k_1l': 4, 'parameters.k_1h': 4, 'parameters.k_1e': 4, 'parameters.k_1ie': 0.25, 'parameters.k_4ie': 0.25, 'parameters.k_7ie': 0.25, 'parameters.k_10ie': 0.25, 'parameters.k_17ie': 0.25, 'feeding.target_conc': 350, 'feeding.max_n_spikes': 50, 'feeding.tau_max': 240 }, 'factors'],
  ['hard_A_tight_band_dilute_feed_50_spikes', 'A', { 'feeding.target_conc': 150, 'feeding.threshold_conc': 149.9, 'feeding.max_n_spikes': 50, 'feeding.spike_conc': 300, 'feeding.tau_max': 240 }],
  ['hard_TRY_low_kLa_short_aeration_tiny_inoculum', 'opt_PI_TRY_informed', { 'parameters.kLa': 10, 'parameters.C_O2_sat': 0.05, 'aeration.stage_1_max_time': 0.5, 'initial.x': 0.0005 }],
  ['hard_TRY_high_kLa_long_aeration_no_anaerobic_growth', 'opt_PI_TRY_informed', { 'parameters.kLa': 500, 'parameters.C_O2_sat': 0.3, 'aeration.stage_1_max_time': 60, 'aeration.stage_1_max_x': 30, 'parameters.anaerobic_growth_mult': 0, 'feeding.target_conc': 60, 'feeding.max_n_spikes': 20 }],
  ['hard_EtOH_titer_345_tight_band', 'opt_EtOH_titer', { 'feeding.target_conc': 345, 'feeding.threshold_conc': 344.5, 'feeding.max_n_spikes': 50, 'feeding.spike_conc': 400 }],
  ['hard_B_Adh6_off_Pdc_low', 'B', { 'parameters.k_17': 0, 'parameters.k_3': 0.5, 'feeding.max_n_spikes': 3, 'aeration.stage_1_max_x': 0.5 }],
  ['hard_A_tiny_inoculum_12h', 'A', { 'initial.x': 0.0005, 'feeding.tau_max': 12 }],
  ['hard_A_short_aeration_low_active_fraction', 'A', { 'parameters.anaerobic_growth_mult': 1, 'aeration.stage_1_max_time': 0.5, 'initial.X_a': 0.01, 'initial.X_AcDH': 0 }],
  ['hard_IBO_yield_threshold_1', 'opt_IBO_yield', { 'feeding.threshold_conc': 1, 'feeding.max_n_spikes': 10 }],
  ['hard_A_plain_batch_350', 'A', { 'feeding.target_conc': 350, 'feeding.max_n_spikes': 0, 'feeding.tau_max': 240 }],
  ['hard_TRY_off_grid_187_cap_4', 'opt_PI_TRY_informed', { 'feeding.target_conc': 187, 'feeding.max_n_spikes': 4 }],
];

/** Every audit case with the complete inputs of simulateBatch (parameters: only those that differ from the model's). */
export function auditCases(plantData = data) {
  const list = rangeCases(plantData);
  for (const [id, scenario, patch0, mode] of HARD) {
    let patch = patch0;
    if (mode === 'factors') {       // strain entries are factors on the scenario's values
      const base = plantData.scenarios[scenario].kinetics.parameters;
      patch = Object.fromEntries(Object.entries(patch0).map(([k, v]) => (k.startsWith('parameters.') ? [k, (base[k.slice(11)] ?? DEFAULT_PARAMETERS[k.slice(11)]) * v] : [k, v])));
    }
    list.push({ id, group: id.startsWith('threshold') ? 'threshold' : 'hard', scenario, patch,
      description: `${id.startsWith('threshold') ? `Spike threshold at the minimum the kinetics accepts (${T} g/L)` : 'Hard combination from the simulation-fidelity review'}: ${JSON.stringify(patch)} in scenario ${scenario}.` });
  }
  list.push(...presetCases(plantData));
  return list.map((c) => ({ ...c, ...fermentorInputs(plantData.scenarios[c.scenario], c.patch) }));
}

/** The inputs of the fermentor for a scenario with a patch applied, as the audit lists them
 *  (parameters: only those that differ from the model's). */
function fermentorInputs(scenario, patch = {}) {
  const { inputs } = resolveInputs(scenario, applyPatch(scenario, {}, patch));
  const parameters = {};
  for (const [k, v] of Object.entries(inputs.parameters)) if (k in DEFAULT_PARAMETERS && v !== DEFAULT_PARAMETERS[k]) parameters[k] = v;
  const pick = (o, keys) => Object.fromEntries(keys.filter((k) => o[k] !== undefined).map((k) => [k, o[k]]));
  return {
    parameters,
    initial: pick(inputs.initial, ['s_glu', 'x', 's_EtOH', 's_IBO', 's_acetate', 'X_a', 'X_AcDH']),
    feeding: pick(inputs.feeding, ['target_conc', 'threshold_conc', 'spike_conc', 'max_n_spikes', 'tau_max']),
    aeration: { stage_1_max_time: inputs.aeration.stage_1_max_time ?? null, stage_1_max_x: inputs.aeration.stage_1_max_x ?? null },
    options: { n_points: 1000, tau_update_policy: inputs.options.tau_update_policy ?? ['min', '[s_glu]'], n_decimals: inputs.options.n_decimals ?? 0 },
  };
}

/** The own batch of every scenario the cases refer to: the audit file stores each case as its
 *  differences from it. */
export function scenarioBases(cases, plantData = data) {
  const out = {};
  for (const id of new Set(cases.map((c) => c.scenario))) {
    const { options, ...base } = fermentorInputs(plantData.scenarios[id]);
    out[id] = base;
  }
  return out;
}

if (process.argv[1] === here('./make_range_audit_cases.mjs')) {
  const cases = auditCases();
  const out = process.argv[2];
  if (!out) { console.error('usage: node make_range_audit_cases.mjs OUT.json'); process.exit(2); }
  fs.writeFileSync(out, JSON.stringify({ scenarios: scenarioBases(cases), cases }));
  const groups = {};
  for (const c of cases) groups[c.group] = (groups[c.group] ?? 0) + 1;
  console.error(`wrote ${out}: ${cases.length} cases ${JSON.stringify(groups)}`);
}
