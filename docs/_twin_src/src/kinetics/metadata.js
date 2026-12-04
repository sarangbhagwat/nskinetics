// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Model metadata for user interfaces: parameters, species, reactions, series.
// Plain data, no DOM. Sources:
//   - values, units and rationale: the Antimony model
//     (s_cerevisiae_ferm_fb_inhib_mod_ibo_antimony.txt);
//   - roles, modules, effectors: KINETIC_PARAMETERS / REACTION_MODULES /
//     OPERATION_PARAMETERS of parameter_categories.py (same folder);
//   - reaction names: flux_map_spec.py and the comments of the Antimony;
//   - scenario-B values of the isobutanol pathway: scenarios.py (SCENARIO_B_EHRLICH).
// tests/kinetics.test.mjs checks that every model constant is described here
// and that every default equals the model's.

import { DEFAULT_PARAMETERS, DEFAULT_INITIAL_FRACTIONS, CARBON_FRACTION } from './model.js';

/** Parameter roles (parameter_categories.ROLES) plus 'operation' for the non-kinetic constants. */
export const ROLES = Object.freeze({
  capacity: { label: 'Capacity (maximum rate)', description: 'Multiplies the whole rate term, like a Vmax: more enzyme, faster step.' },
  affinity: { label: 'Affinity (saturation constant)', description: 'Substrate concentration at which the term runs at half its capacity; lower means the enzyme saturates earlier.' },
  substrate_regulation: { label: 'Substrate regulation', description: 'Repression (or signal saturation) of the step by a substrate, a 1/(1 + K*S) term.' },
  product_inhibition: { label: 'Product inhibition', description: 'Exponential slow-down of the step by a product it does not make itself, exp(-k*P).' },
  product_self_inhibition: { label: 'Product self-inhibition', description: 'The step\'s own product competes for the enzyme (K*P in the denominator) or drives it backwards (k_r*P).' },
  lethality: { label: 'Lethality (steepness)', description: 'How fast the death of active biomass accelerates once a product passes its onset concentration.' },
  lethality_threshold: { label: 'Lethality (onset)', description: 'Product concentration above which it starts to kill active biomass.' },
  operation: { label: 'Operation', description: 'How the vessel is run, not a property of the yeast.' },
  initial_state: { label: 'Initial physiological state', description: 'Make-up of the inoculum at t = 0 (the biomass fractions X_a and X_AcDH).' },
});

/** Pathway modules (parameter_categories.MODULES / MODULE_LABELS). */
export const MODULES = Object.freeze({
  glycolysis_fermentation: { label: 'Glycolysis and fermentation', reactions: ['r1', 'r3', 'r6'] },
  respiration: { label: 'Respiration', reactions: ['r2', 'r5'] },
  overflow_acetate: { label: 'Overflow to acetate', reactions: ['r4'] },
  growth: { label: 'Growth', reactions: ['r7', 'r8'] },
  physiological_state: { label: 'Physiological state', reactions: ['r9', 'r10', 'r11'] },
  // The Python source names this module "ehrlich"; strictly only its last two
  // steps (KDC r16, ADH r17) are the Ehrlich pathway. ALS, KARI and DHAD
  // (r13-r15) are valine-biosynthesis enzymes, and the label says so.
  ehrlich: { label: 'Isobutanol pathway: valine-biosynthesis steps, then Ehrlich steps', reactions: ['r13', 'r14', 'r15', 'r16', 'r17'] },
  operation: { label: 'Operation', reactions: [] },
});

const REACTION_MODULE = {
  r1: 'glycolysis_fermentation', r3: 'glycolysis_fermentation', r6: 'glycolysis_fermentation',
  r2: 'respiration', r5: 'respiration', r4: 'overflow_acetate', r7: 'growth', r8: 'growth',
  r9: 'physiological_state', r10: 'physiological_state', r11: 'physiological_state',
  r13: 'ehrlich', r14: 'ehrlich', r15: 'ehrlich', r16: 'ehrlich', r17: 'ehrlich',
};

// Units. The Antimony declares capacities as g/L/h; because every rate law is
// multiplied by the active cell density (g/L), their working unit is
// g substrate per g active biomass per hour.
const U_CAP = 'g/g active cells/h', U_K = 'g/L', U_INH = 'L/g', U_NONE = '-';

// [id, role, reactions, effector, units, label, meaning, range override, inert]
// range: [min, max, 'lin' | 'log']; null = derived from the role (see below).
const P = [
  // ---- glycolysis r1
  ['k_1h', 'capacity', ['r1'], null, U_CAP, 'Glycolysis: high-affinity uptake capacity',
    'Maximum glycolytic flux carried by the high-affinity glucose uptake system, which works down to traces of sugar.'],
  ['K_1h', 'affinity', ['r1'], null, U_K, 'Glycolysis: high-affinity saturation constant',
    'Glucose concentration at which the high-affinity uptake runs at half capacity.'],
  ['k_1l', 'capacity', ['r1'], null, U_CAP, 'Glycolysis: low-affinity uptake capacity',
    'Maximum glycolytic flux carried by the low-affinity glucose uptake system, active at high sugar.'],
  ['K_1l', 'affinity', ['r1'], null, U_K, 'Glycolysis: low-affinity saturation constant',
    'Glucose concentration at which the low-affinity uptake runs at half capacity.'],
  ['k_1e', 'capacity', ['r1'], null, 'L/g active cells/h', 'Glycolysis: acetaldehyde-triggered capacity',
    'Extra glycolytic flux switched on by the acetaldehyde signal: the overflow (Crabtree) response that sends sugar to ethanol.'],
  ['K_1e', 'affinity', ['r1'], null, U_K, 'Glycolysis: saturation constant of the triggered term',
    'Glucose saturation constant of the acetaldehyde-triggered part of glycolysis.'],
  ['K_1i', 'substrate_regulation', ['r1'], 'acetaldehyde', U_INH, 'Glycolysis: saturation of the acetaldehyde signal',
    'How quickly the acetaldehyde signal saturates; larger values cap the triggered glycolytic flux at a lower level.'],
  ['k_1ie', 'product_inhibition', ['r1'], 'ethanol', U_INH, 'Ethanol inhibition of glycolysis',
    'Exponential slow-down of glycolysis by ethanol (half the strength of its effect on growth).'],
  ['k_1ia', 'product_inhibition', ['r1'], 'acetate', U_INH, 'Acetate inhibition of glycolysis',
    'Exponential slow-down of glycolysis by acetate.'],
  ['k_1ii', 'product_inhibition', ['r1'], 'isobutanol', U_INH, 'Isobutanol inhibition of glycolysis',
    'Exponential slow-down of glycolysis by isobutanol.'],
  // ---- respiration r2
  ['k_2', 'capacity', ['r2'], null, U_CAP, 'Pyruvate oxidation (TCA) capacity',
    'Maximum rate at which pyruvate is burnt to CO2 by respiration. Needs oxygen.'],
  ['K_2', 'affinity', ['r2'], null, U_K, 'Pyruvate oxidation saturation constant',
    'Pyruvate concentration at which respiration runs at half capacity (very low: respiration is served first).'],
  ['K_2i', 'substrate_regulation', ['r2'], 'glucose', U_INH, 'Glucose repression of pyruvate oxidation',
    'Strength of the repression of respiration by glucose (the Crabtree effect).'],
  // ---- pyruvate decarboxylase r3
  ['k_3', 'capacity', ['r3'], null, U_CAP, 'Pyruvate decarboxylase (Pdc) capacity',
    'Maximum rate of pyruvate to acetaldehyde, the entry to ethanol. The competitor of acetolactate synthase for pyruvate.'],
  ['K_3', 'affinity', ['r3'], null, '(g/L)^4', 'Pdc saturation constant (Hill, n = 4)',
    'Sets the pyruvate level at which the sigmoidal overflow switch opens: half capacity at pyruvate = K_3^(1/4) = 0.027 g/L.'],
  // ---- overflow r4
  ['k_4', 'capacity', ['r4'], null, 'g/g AcDH cells/h', 'Acetaldehyde dehydrogenase capacity',
    'Maximum rate of acetaldehyde to acetate; scales with the AcDH-containing biomass fraction X_AcDH.'],
  ['K_4', 'affinity', ['r4'], null, U_K, 'Acetaldehyde dehydrogenase saturation constant',
    'Acetaldehyde concentration at which acetate formation runs at half capacity.'],
  ['k_4ie', 'product_inhibition', ['r4'], 'ethanol', U_INH, 'Ethanol inhibition of acetate formation', 'Exponential slow-down of acetaldehyde to acetate by ethanol.'],
  ['k_4ia', 'product_inhibition', ['r4'], 'acetate', U_INH, 'Acetate inhibition of acetate formation', 'Exponential slow-down of acetaldehyde to acetate by acetate itself.'],
  ['k_4ii', 'product_inhibition', ['r4'], 'isobutanol', U_INH, 'Isobutanol inhibition of acetate formation', 'Exponential slow-down of acetaldehyde to acetate by isobutanol.'],
  // ---- acetate respiration r5 (K_5e, K_5i shared with r8)
  ['k_5', 'capacity', ['r5'], null, U_CAP, 'Acetate oxidation capacity (constitutive)',
    'Small part of acetate respiration that is always present.'],
  ['K_5', 'affinity', ['r5'], null, U_K, 'Acetate oxidation saturation constant (constitutive)',
    'Acetate concentration at which the constitutive acetate respiration runs at half capacity.'],
  ['k_5e', 'capacity', ['r5'], null, U_CAP, 'Acetate oxidation capacity (glucose-repressed)',
    'Main part of acetate respiration, available only once glucose is nearly gone.'],
  ['K_5e', 'affinity', ['r5', 'r8'], null, U_K, 'Acetate saturation constant (respiration and growth)',
    'Acetate concentration at which glucose-repressed acetate respiration and growth on acetate run at half capacity.'],
  ['K_5i', 'substrate_regulation', ['r5', 'r8'], 'glucose', U_INH, 'Glucose repression of acetate use',
    'Strength of the repression of acetate respiration and growth on acetate by glucose (very strong: 440 L/g).'],
  // ---- alcohol dehydrogenase r6
  ['k_6', 'capacity', ['r6'], null, U_CAP, 'Alcohol dehydrogenase (Adh1) capacity',
    'Maximum rate of acetaldehyde to ethanol.'],
  ['K_6', 'affinity', ['r6'], null, U_K, 'Adh1 saturation constant',
    'Acetaldehyde concentration at which ethanol formation runs at half capacity.'],
  ['k_6r', 'product_self_inhibition', ['r6'], 'ethanol', U_NONE, 'Adh1 reverse term',
    'Weight of the reverse reaction (ethanol back to acetaldehyde): ethanol formation stops when acetaldehyde = k_6r x ethanol.'],
  ['K_6e', 'product_self_inhibition', ['r6'], 'ethanol', U_NONE, 'Adh1 competitive ethanol term',
    'Ethanol competing with acetaldehyde for Adh1 (K_6e x ethanol is added to the saturation constant).'],
  ['k_6ia', 'product_inhibition', ['r6'], 'acetate', U_INH, 'Acetate inhibition of Adh1', 'Exponential slow-down of ethanol formation by acetate.'],
  ['k_6ii', 'product_inhibition', ['r6'], 'isobutanol', U_INH, 'Isobutanol inhibition of Adh1', 'Exponential slow-down of ethanol formation by isobutanol.'],
  // ---- growth r7, r8
  ['k_7', 'capacity', ['r7'], null, U_CAP, 'Growth capacity on glucose',
    'Maximum rate at which glucose is turned into biomass (0.732 g cells per g). In the plant this is the value the enzyme burden derates when extra pathway enzymes are expressed.'],
  ['K_7', 'affinity', ['r7'], null, U_K, 'Growth saturation constant (glucose)',
    'Glucose concentration at which growth on glucose runs at half capacity.'],
  ['k_7ie', 'product_inhibition', ['r7'], 'ethanol', U_INH, 'Ethanol inhibition of growth', 'Exponential slow-down of growth by ethanol.'],
  ['k_7ia', 'product_inhibition', ['r7'], 'acetate', U_INH, 'Acetate inhibition of growth', 'Exponential slow-down of growth by acetate.'],
  ['k_7ii', 'product_inhibition', ['r7'], 'isobutanol', U_INH, 'Isobutanol inhibition of growth', 'Exponential slow-down of growth by isobutanol (the most toxic product per gram).'],
  ['k_8', 'capacity', ['r8'], null, U_CAP, 'Growth capacity on acetate',
    'Maximum rate at which acetate is turned into biomass (0.619 g cells per g). Needs oxygen and low glucose.'],
  // ---- physiological state r9, r10, r11
  ['k_9', 'capacity', ['r9'], null, '1/h', 'AcDH synthesis (glucose-induced)',
    'Rate at which active biomass builds acetaldehyde dehydrogenase in response to glucose (repressed at high glucose).'],
  ['K_9', 'affinity', ['r9'], null, U_K, 'AcDH synthesis saturation constant (glucose)',
    'Glucose concentration at which glucose-driven AcDH synthesis runs at half capacity (practically an on/off switch).'],
  ['k_9e', 'capacity', ['r9'], null, '1/h', 'AcDH synthesis (ethanol-induced)',
    'Rate at which active biomass builds acetaldehyde dehydrogenase in response to ethanol.'],
  ['K_9e', 'affinity', ['r9'], null, U_K, 'AcDH synthesis saturation constant (ethanol)',
    'Ethanol concentration at which ethanol-driven AcDH synthesis runs at half capacity.'],
  ['K_9i', 'substrate_regulation', ['r9'], 'glucose', U_INH, 'Glucose repression of AcDH synthesis',
    'Strength of the repression of AcDH synthesis by glucose.'],
  ['k_9c', 'capacity', ['r9'], null, '1/h', 'AcDH synthesis (constitutive)',
    'AcDH synthesis that is not repressed by glucose.'],
  ['k_10', 'capacity', ['r10'], null, '1/h', 'Active-biomass decay rate',
    'First-order rate at which the active part of the biomass is lost. Multiplied by the lethality factors once a product passes its onset.'],
  ['k_10ie', 'lethality', ['r10'], 'ethanol', U_INH, 'Ethanol lethality steepness', 'Death accelerates as exp(k x (ethanol - onset)) above the ethanol onset.'],
  ['k_10ia', 'lethality', ['r10'], 'acetate', U_INH, 'Acetate lethality steepness', 'Death accelerates as exp(k x (acetate - onset)) above the acetate onset.'],
  ['k_10ii', 'lethality', ['r10'], 'isobutanol', U_INH, 'Isobutanol lethality steepness', 'Death accelerates as exp(k x (isobutanol - onset)) above the isobutanol onset.'],
  ['P_10e', 'lethality_threshold', ['r10'], 'ethanol', U_K, 'Ethanol death onset', 'Ethanol concentration above which ethanol starts to kill active biomass.'],
  ['P_10a', 'lethality_threshold', ['r10'], 'acetate', U_K, 'Acetate death onset', 'Acetate concentration above which acetate starts to kill active biomass.'],
  ['P_10i', 'lethality_threshold', ['r10'], 'isobutanol', U_K, 'Isobutanol death onset', 'Isobutanol concentration above which isobutanol starts to kill active biomass.'],
  ['k_11', 'capacity', ['r11'], null, '1/h', 'AcDH degradation rate', 'First-order turnover of the acetaldehyde dehydrogenase compartment.'],
  // ---- isobutanol pathway r13-r17 (module "ehrlich": valine-biosynthesis steps r13-r15, Ehrlich steps r16-r17)
  ['k_13', 'capacity', ['r13'], null, U_CAP, 'Acetolactate synthase (ALS) capacity',
    'Maximum rate of pyruvate to acetolactate, the engineered entry to isobutanol. 0 in the wild type (scenario A); 5.81 in scenario B.', [0, 12, 'lin']],
  ['K_13', 'affinity', ['r13'], null, U_K, 'ALS saturation constant', 'Pyruvate concentration at which ALS runs at half capacity; ALS competes with Pdc for pyruvate.'],
  ['k_14', 'capacity', ['r14'], null, U_CAP, 'Ketol-acid reductoisomerase (KARI) capacity',
    'Maximum rate of acetolactate to dihydroxyisovalerate. 0 in the wild type; 4.8 in scenario B.', [0, 10, 'lin']],
  ['K_14', 'affinity', ['r14'], null, U_K, 'KARI saturation constant', 'Acetolactate concentration at which KARI runs at half capacity.'],
  ['k_15', 'capacity', ['r15'], null, U_CAP, 'Dihydroxyacid dehydratase (DHAD) capacity',
    'Maximum rate of dihydroxyisovalerate to ketoisovalerate. 0 in the wild type; 4.8 in scenario B.', [0, 10, 'lin']],
  ['K_15', 'affinity', ['r15'], null, U_K, 'DHAD saturation constant', 'Dihydroxyisovalerate concentration at which DHAD runs at half capacity.'],
  ['k_16', 'capacity', ['r16'], null, U_CAP, 'Ketoacid decarboxylase (Aro10) capacity',
    'Maximum rate of ketoisovalerate to isobutyraldehyde. Native enzyme (0.021 by default); overexpressed to 2.82 in scenario B.', [0, 6, 'lin']],
  ['K_16', 'affinity', ['r16'], null, U_K, 'Aro10 saturation constant', 'Ketoisovalerate concentration at which Aro10 runs at half capacity.'],
  ['k_17', 'capacity', ['r17'], null, U_CAP, 'Isobutanol dehydrogenase (Adh6) capacity',
    'Maximum rate of isobutyraldehyde to isobutanol. Native enzyme (0.108 by default).', [0, 50, 'lin']],
  ['K_17', 'affinity', ['r17'], null, U_K, 'Adh6 saturation constant', 'Isobutyraldehyde concentration at which Adh6 runs at half capacity.'],
  ['k_17r', 'product_self_inhibition', ['r17'], 'isobutanol', U_NONE, 'Adh6 reverse term',
    'Weight of the reverse reaction (isobutanol back to isobutyraldehyde).'],
  ['K_17e', 'product_self_inhibition', ['r17'], 'isobutanol', U_NONE, 'Adh6 competitive isobutanol term',
    'Isobutanol competing with isobutyraldehyde for Adh6.'],
  ['k_17ia', 'product_inhibition', ['r17'], 'acetate', U_INH, 'Acetate inhibition of Adh6', 'Exponential slow-down of isobutanol formation by acetate.'],
  ['k_17ie', 'product_inhibition', ['r17'], 'ethanol', U_INH, 'Ethanol inhibition of Adh6', 'Exponential slow-down of isobutanol formation by ethanol.'],
  // ---- inert: declared by the Antimony and classified under r16 by
  // parameter_categories.py, but the r16 rate law (irreversible Michaelis-
  // Menten) uses none of them. Kept so parameter sets that carry them resolve.
  ['k_16r', 'product_self_inhibition', ['r16'], 'isobutanol', U_NONE, 'Aro10 reverse term (inert)', 'Declared by the model but used by no rate law: r16 is irreversible. Changing it has no effect.', [0, 0, 'lin'], true],
  ['K_16i', 'product_self_inhibition', ['r16'], 'isobutanol', U_NONE, 'Aro10 isobutanol term (inert)', 'Declared by the model but used by no rate law. Changing it has no effect.', [0, 0, 'lin'], true],
  ['k_16ia', 'product_inhibition', ['r16'], 'acetate', U_INH, 'Acetate inhibition of Aro10 (inert)', 'Declared by the model but used by no rate law (the live coefficient is k_17ia, on r17). Changing it has no effect.', [0, 0, 'lin'], true],
  ['k_16ie', 'product_inhibition', ['r16'], 'ethanol', U_INH, 'Ethanol inhibition of Aro10 (inert)', 'Declared by the model but used by no rate law (the live coefficient is k_17ie, on r17). Changing it has no effect.', [0, 0, 'lin'], true],
  // ---- operation
  ['kLa', 'operation', ['r2', 'r5', 'r7', 'r8'], null, '1/h', 'Oxygen-transfer coefficient kLa',
    'How fast the vessel can dissolve oxygen. With the oxygen solubility it caps the respiratory oxygen uptake at kLa x C_O2_sat.', [10, 500, 'lin']],
  ['C_O2_sat', 'operation', ['r2', 'r5', 'r7', 'r8'], null, 'mmol O2/L', 'Oxygen solubility in the broth',
    'Dissolved-oxygen saturation concentration (air-saturated medium at 32 C, depressed by sugar and salts).', [0.05, 0.3, 'lin']],
  ['anaerobic_growth_mult', 'operation', ['r7'], null, U_NONE, 'Share of growth that needs no oxygen',
    'Fraction of the glucose growth capacity that remains without oxygen; the rest is scaled by the oxygen-transfer factor f_O2.', [0, 1, 'lin']],
  ['D', 'operation', [], null, '1/h', 'Dilution rate (continuous mode)',
    'Continuous feed and withdrawal rate per unit volume. 0 in the fed-batch fermentor; kept from the chemostat model this one descends from.', [0, 0.5, 'lin']],
  ['S_f', 'operation', [], null, 'g/L', 'Glucose in the continuous feed',
    'Glucose concentration of the continuous feed; only matters when the dilution rate D is above 0.', [0, 300, 'lin']],
];

function defaultRange(role, def) {
  switch (role) {
    case 'capacity': return [0, def > 0 ? 3 * def : 1, 'lin'];
    case 'affinity': return [def / 10, def * 10, 'log'];
    case 'substrate_regulation': return [def / 10, def * 10, 'log'];
    case 'product_inhibition':
    case 'lethality':
    case 'product_self_inhibition': return [0, 3 * def, 'lin'];
    case 'lethality_threshold': return [def / 4, def * 2, 'lin'];
    default: return [def, def, 'lin'];
  }
}

/**
 * Every constant of the model, described for a UI:
 * {id, label, units, default, meaning, role, category (role label),
 *  modules, reactions, effector, min, max, scale, inert, adjustable}
 * role, reactions, modules and effector are those of KINETIC_PARAMETERS in
 * parameter_categories.py (tests/kinetics.test.mjs checks them against it);
 * the oxygen-transfer and dilution constants have role 'operation'.
 * `min`/`max`/`scale` are a suggested slider range around the default
 * (scale 'log' for constants spanning decades). `inert` constants appear in
 * no rate law; `adjustable` is false for them. `advanced` marks the two
 * continuous-mode constants (D, S_f) that the fed-batch fermentor never uses.
 */
export const PARAMETERS = Object.freeze(P.map(([id, role, reactions, effector, units, label, meaning, range, inert]) => {
  const def = DEFAULT_PARAMETERS[id];
  const [min, max, scale] = range ?? defaultRange(role, def);
  const modules = role === 'operation' ? ['operation']
    : [...new Set(reactions.map((r) => REACTION_MODULE[r]))];
  return Object.freeze({
    id, label, units, default: def, meaning, role, category: ROLES[role].label,
    modules: Object.freeze(modules), reactions: Object.freeze([...reactions]), effector,
    min, max, scale, inert: !!inert, adjustable: !inert,
    // continuous-mode constants: not a setting of the fed-batch fermentor (D = 0 there)
    advanced: id === 'D' || id === 'S_f',
  });
}));

/** {id: parameter record}. */
export const PARAMETER_BY_ID = Object.freeze(Object.fromEntries(PARAMETERS.map((p) => [p.id, p])));

/**
 * Operating variables of the fermentor (inputs `feeding`, `aeration`,
 * `initial` of simulateBatch), with the plant's baseline (scenario A) values
 * and suggested slider ranges.
 */
export const OPERATING_VARIABLES = Object.freeze([
  { id: 'target_conc', group: 'feeding', label: 'Glucose target', units: 'g/L', default: 221.25, min: 20, max: 350, scale: 'lin',
    meaning: 'Glucose concentration of the initial charge and the level every spike restores.' },
  // min: MIN_SPIKE_THRESHOLD of batch.js (a threshold of zero is ill-conditioned and is refused there)
  { id: 'threshold_conc', group: 'feeding', label: 'Spike threshold', units: 'g/L', default: 217.125, min: 0.01, max: 345, scale: 'lin',
    meaning: 'A spike of concentrated feed is added when glucose falls to this level. Must stay below the target, and cannot be zero: glucose only approaches zero, so a spike “at zero” would fire at a moment set by numerical noise.' },
  { id: 'spike_conc', group: 'feeding', label: 'Spike-feed glucose', units: 'g/L', default: 600, min: 300, max: 800, scale: 'lin',
    meaning: 'Glucose concentration of the spike feed. A dilute feed (close to the target) means large volumes per spike.' },
  { id: 'max_n_spikes', group: 'feeding', label: 'Maximum number of spikes', units: '-', default: 16, min: 0, max: 50, scale: 'lin', integer: true,
    meaning: 'Cap on the spikes. 0 is a plain batch. If sugar is left at the end, the plant removes spikes one at a time and reruns the batch.' },
  { id: 'tau_max', group: 'feeding', label: 'Maximum batch time', units: 'h', default: 120, min: 12, max: 240, scale: 'lin',
    meaning: 'Longest time simulated. The reported batch time tau is the first time glucose reaches its minimum after the last spike.' },
  { id: 'stage_1_max_time', group: 'aeration', label: 'Aeration: time limit', units: 'h', default: 25, min: 0, max: 60, scale: 'lin', nullable: true,
    meaning: 'Air is switched off at this time at the latest (null = no time limit).' },
  { id: 'stage_1_max_x', group: 'aeration', label: 'Aeration: cell-density limit', units: 'g/L', default: 5, min: 0.5, max: 30, scale: 'lin', nullable: true,
    meaning: 'Air is switched off when the cell density reaches this level (null = no limit).' },
  { id: 's_glu', group: 'initial', label: 'Initial glucose', units: 'g/L', default: 221.25, min: 20, max: 350, scale: 'lin',
    meaning: 'Glucose in the initial charge, per litre of water (the plant conditions it to the target).' },
  { id: 'x', group: 'initial', label: 'Inoculum (initial cell density)', units: 'g/L', default: 0.0035, min: 0.0005, max: 5, scale: 'log',
    meaning: 'Dry yeast in the initial charge, per litre of water.' },
  { id: 'X_a', group: 'initial', role: 'initial_state', modules: ['physiological_state'], label: 'Initial active fraction', units: '-', default: DEFAULT_INITIAL_FRACTIONS.X_a, min: 0.01, max: 0.9, scale: 'lin',
    meaning: 'Fraction of the inoculum that is catalytically active biomass.' },
  { id: 'X_AcDH', group: 'initial', role: 'initial_state', modules: ['physiological_state'], label: 'Initial AcDH fraction', units: '-', default: DEFAULT_INITIAL_FRACTIONS.X_AcDH, min: 0, max: 0.1, scale: 'lin',
    meaning: 'Fraction of the inoculum that is the acetaldehyde dehydrogenase compartment.' },
].map(Object.freeze));

/** State species (and the two biomass fractions), for legends and tables. */
export const SPECIES = Object.freeze([
  { id: 's_glu', key: 'glucose', label: 'Glucose', formula: 'C6H12O6', MW: 180.156, role: 'substrate', description: 'The sugar fed to the yeast.' },
  { id: 's_pyr', key: 'pyruvate', label: 'Pyruvate', formula: 'C3H4O3', MW: 88.062, role: 'intermediate', description: 'End of glycolysis and the branch point between respiration, ethanol and isobutanol.' },
  { id: 's_acetald', key: 'acetaldehyde', label: 'Acetaldehyde', formula: 'C2H4O', MW: 44.053, role: 'intermediate', description: 'Branch point between ethanol and acetate; also the signal that boosts glycolysis.' },
  { id: 's_acetate', key: 'acetate', label: 'Acetate', formula: 'C2H4O2', MW: 60.052, role: 'by-product', description: 'Overflow by-product; inhibitory, and food once glucose is gone and oxygen is present.' },
  { id: 's_EtOH', key: 'ethanol', label: 'Ethanol', formula: 'C2H6O', MW: 46.069, role: 'product', description: 'Main fermentation product.' },
  { id: 'x', key: 'cells', label: 'Cell density', formula: null, MW: null, role: 'biomass', description: 'Dry yeast biomass.' },
  { id: 's_AL', key: 'acetolactate', label: 'Acetolactate', formula: 'C5H8O4', MW: 132.115, role: 'intermediate', description: 'First intermediate of the isobutanol branch.' },
  { id: 's_DHI', key: 'dihydroxyisovalerate', label: 'Dihydroxyisovalerate', formula: 'C5H10O4', MW: 134.131, role: 'intermediate', description: 'Second intermediate of the isobutanol branch.' },
  { id: 's_KIV', key: 'ketoisovalerate', label: 'Ketoisovalerate', formula: 'C5H8O3', MW: 116.116, role: 'intermediate', description: 'Keto acid that is decarboxylated to isobutyraldehyde.' },
  { id: 's_isobutald', key: 'isobutyraldehyde', label: 'Isobutyraldehyde', formula: 'C4H8O', MW: 72.107, role: 'intermediate', description: 'Aldehyde reduced to isobutanol.' },
  { id: 's_IBO', key: 'isobutanol', label: 'Isobutanol', formula: 'C4H10O', MW: 74.123, role: 'product', description: 'Advanced biofuel made by the engineered isobutanol pathway: three valine-biosynthesis steps (ALS, KARI, DHAD) to ketoisovalerate, then the two Ehrlich steps (KDC, ADH).' },
  { id: 'X_a', key: 'active_fraction', label: 'Active biomass fraction', formula: null, MW: null, role: 'state', description: 'Share of the biomass that carries the catalytic machinery; all rates scale with it.' },
  { id: 'X_AcDH', key: 'acdh_fraction', label: 'AcDH biomass fraction', formula: null, MW: null, role: 'state', description: 'Share of the biomass that is acetaldehyde dehydrogenase; sets the capacity to make acetate.' },
].map((s) => Object.freeze({ ...s, carbon_fraction: CARBON_FRACTION[s.id] ?? null })));

// [id, name, enzyme, reactants, products, description, rate law (volumetric), note?]
// Stoichiometry in grams per gram of the first reactant, as in the Antimony.
// `Red` (reducing equivalents, 16 g O-equivalent per mole NAD(P)H) and `CO2`
// are boundary species of the model: bookkept in the stoichiometry, not states.
// CO2 coefficients are those of the model's qCO2 rule (see the two notes).
const RX = [
  ['r1', 'Glycolysis', 'glucose uptake and glycolysis', { s_glu: 1 }, { s_pyr: 0.978, Red: 0.178 },
    'Glucose is split into pyruvate. Two uptake systems (high and low affinity) plus a part that the acetaldehyde signal switches on when sugar is plentiful; slowed by ethanol, acetate and isobutanol.',
    '(k_1l*glu/(glu + K_1l) + k_1h*glu/(glu + K_1h) + k_1e*acetald*glu/(glu*(K_1i*acetald + 1) + K_1e)) * exp(-k_1ie*EtOH - k_1ia*acetate - k_1ii*IBO) * a'],
  ['r2', 'Pyruvate oxidation (TCA cycle)', 'pyruvate dehydrogenase and TCA cycle', { s_pyr: 1 }, { CO2: 1.499, Red: 0.908 },
    'Respiration: pyruvate is burnt to CO2. Repressed by glucose and scaled by the oxygen-transfer factor f_O2 (0 without air).',
    'f_O2 * k_2*pyr/((pyr + K_2)*(K_2i*glu + 1)) * a'],
  ['r3', 'Pyruvate decarboxylation', 'pyruvate decarboxylase (Pdc)', { s_pyr: 1 }, { s_acetald: 0.5, CO2: 0.5 },
    'Pyruvate to acetaldehyde, the first step towards ethanol. A steep (Hill, n = 4) overflow switch on pyruvate.',
    'k_3*pyr^4/(pyr^4 + K_3) * a',
    'The Antimony reaction line lists 0.33 CO2; CO2 is a boundary species there, and the model\'s CO2 accounting (the qCO2 rule) uses the stoichiometric 0.5 shown here.'],
  ['r4', 'Acetate formation', 'acetaldehyde dehydrogenase (AcDH)', { s_acetald: 1 }, { s_acetate: 1.363, Red: 0.363 },
    'Acetaldehyde is oxidised to acetate by the AcDH compartment of the biomass.',
    'k_4*acetald/(acetald + K_4) * exp(-k_4ie*EtOH - k_4ia*acetate - k_4ii*IBO) * a * X_AcDH'],
  ['r5', 'Acetate oxidation (TCA cycle)', 'acetyl-CoA synthetase and TCA cycle', { s_acetate: 1 }, { CO2: 1.466, Red: 1.066 },
    'Respiration of acetate; mostly repressed while glucose is present, and it needs oxygen.',
    'f_O2 * (k_5*acetate/(acetate + K_5) + k_5e*acetate/((acetate + K_5e)*(1 + K_5i*glu))) * a',
    'The Antimony reaction line lists 1.446 CO2; the model\'s CO2 accounting (the qCO2 rule) uses the stoichiometric 1.466 shown here.'],
  ['r6', 'Ethanol formation', 'alcohol dehydrogenase (Adh1)', { s_acetald: 1, Red: 0.363 }, { s_EtOH: 1.045 },
    'Acetaldehyde is reduced to ethanol. Reversible and competitively inhibited by ethanol itself; slowed by acetate and isobutanol.',
    'k_6*(acetald - k_6r*EtOH)/(acetald + K_6 + K_6e*EtOH) * exp(-k_6ia*acetate - k_6ii*IBO) * a'],
  ['r7', 'Growth on glucose', 'biosynthesis', { s_glu: 1 }, { x: 0.732, CO2: 0.127, Red: 0.063 },
    'Glucose is built into new cells. A share (anaerobic_growth_mult) runs without oxygen, the rest follows f_O2; slowed by ethanol, acetate and isobutanol.',
    '(anaerobic_growth_mult + (1 - anaerobic_growth_mult)*f_O2) * k_7*glu/(glu + K_7) * exp(-k_7ie*EtOH - k_7ia*acetate - k_7ii*IBO) * a'],
  ['r8', 'Growth on acetate', 'biosynthesis', { s_acetate: 1 }, { x: 0.619, CO2: 0.325, Red: 0.214 },
    'Acetate is built into new cells once glucose is nearly gone; needs oxygen.',
    'f_O2 * k_8*acetate/((acetate + K_5e)*(1 + K_5i*glu)) * a'],
  ['r9', 'AcDH synthesis', 'protein synthesis', { a: 1 }, { AcDH: 1 },
    'Active biomass is converted into the acetaldehyde dehydrogenase compartment (induced by glucose and ethanol, repressed by high glucose). Changes the fractions X_a and X_AcDH, not the total biomass.',
    '((k_9*glu/(glu + K_9) + k_9e*EtOH/(EtOH + K_9e))/(K_9i*glu + 1) + k_9c*glu/(glu + K_9)) * a'],
  ['r10', 'Active-biomass decay', 'cell death', { a: 1 }, {},
    'Loss of active biomass. Constant below the death-onset concentrations, exponentially faster above them (ethanol above P_10e, acetate above P_10a, isobutanol above P_10i).',
    'k_10 * exp(k_10ie*max(EtOH - P_10e, 0) + k_10ia*max(acetate - P_10a, 0) + k_10ii*max(IBO - P_10i, 0)) * a'],
  ['r11', 'AcDH degradation', 'protein turnover', { AcDH: 1 }, {},
    'First-order turnover of the acetaldehyde dehydrogenase compartment.',
    'k_11 * AcDH'],
  ['r13', 'Acetolactate synthesis', 'acetolactate synthase (ALS: Ilv2/Ilv6 or AlsS)', { s_pyr: 1 }, { s_AL: 0.750, CO2: 0.250 },
    'Engineered entry of the isobutanol pathway and the first of its three valine-biosynthesis steps: two pyruvate make one acetolactate and one CO2. Competes with Pdc (r3) for pyruvate.',
    'k_13*pyr/(K_13 + pyr) * a'],
  ['r14', 'Acetolactate reduction', 'ketol-acid reductoisomerase (KARI, Ilv5)', { s_AL: 1, Red: 0.121 }, { s_DHI: 1.015 },
    'Valine-biosynthesis step: acetolactate to dihydroxyisovalerate, using one NADPH.',
    'k_14*AL/(K_14 + AL) * a'],
  ['r15', 'Dihydroxyisovalerate dehydration', 'dihydroxyacid dehydratase (DHAD, Ilv3)', { s_DHI: 1 }, { s_KIV: 0.866 },
    'Valine-biosynthesis step: dihydroxyisovalerate to ketoisovalerate (the keto acid of valine), releasing water.',
    'k_15*DHI/(K_15 + DHI) * a'],
  ['r16', 'Ketoisovalerate decarboxylation', 'ketoacid decarboxylase (KDC, Aro10)', { s_KIV: 1 }, { s_isobutald: 0.621, CO2: 0.379 },
    'First Ehrlich step: the keto acid ketoisovalerate is decarboxylated to isobutyraldehyde and CO2; irreversible.',
    'k_16*KIV/(KIV + K_16) * a'],
  ['r17', 'Isobutanol formation', 'alcohol dehydrogenase (Adh6)', { s_isobutald: 1, Red: 0.222 }, { s_IBO: 1.028 },
    'Second Ehrlich step: isobutyraldehyde is reduced to isobutanol with one NADPH. Reversible and inhibited by isobutanol itself; slowed by acetate and ethanol.',
    'k_17*(isobutald - k_17r*IBO)/(isobutald + K_17 + K_17e*IBO) * exp(-k_17ia*acetate - k_17ie*EtOH) * a'],
];

// labels used in reaction equations
const SPECIES_LABEL = {
  s_glu: 'glucose', s_pyr: 'pyruvate', s_acetate: 'acetate', s_acetald: 'acetaldehyde', s_EtOH: 'ethanol',
  x: 'cells', s_AL: 'acetolactate', s_DHI: 'dihydroxyisovalerate', s_KIV: 'ketoisovalerate',
  s_isobutald: 'isobutyraldehyde', s_IBO: 'isobutanol', CO2: 'CO2', Red: 'Red', a: 'active biomass', AcDH: 'AcDH biomass',
};

/**
 * Kinetic reactions: {id, name, enzyme, module, reactants, products (g per g),
 * equation, description, rate_law, note, parameters}. `a` is the active cell
 * density x*X_a, `AcDH` = x*X_AcDH. Rates are per litre of water (g/L/h).
 */
export const REACTIONS = Object.freeze(RX.map(([id, name, enzyme, reactants, products, description, rateLaw, note]) => {
  const side = (o) => Object.entries(o).map(([s, c]) => `${c === 1 ? '' : `${c} `}${SPECIES_LABEL[s] ?? s}`).join(' + ') || '(lost)';
  return Object.freeze({
    id, name, enzyme, module: REACTION_MODULE[id],
    reactants: Object.freeze({ ...reactants }), products: Object.freeze({ ...products }),
    equation: `${side(reactants)} -> ${side(products)}`,
    description, rate_law: rateLaw, note: note ?? null,
    parameters: Object.freeze(PARAMETERS.filter((p) => p.reactions.includes(id) && p.role !== 'operation' && !p.inert).map((p) => p.id)),
  });
}));

const WATER = 'per litre of water';
const rxSeries = RX.map(([id, name]) => ({
  key: id, var: id, label: `${id}: ${name}`, units: 'g/L/h', group: 'rate', diagnostic: true, basis: WATER,
  description: `Volumetric rate of ${id} in g of its first reactant per litre of water per hour (the model's extensive ${id} divided by the working volume).`,
}));

/**
 * Time series returned by simulateBatch, in order. `var` is the RoadRunner
 * selection the series reproduces (null where the package has none);
 * `diagnostic: true` series are only produced with options.diagnostics.
 * The first twelve keys are those of scenarios[id].fermentation in
 * plant_data.json.
 */
export const SERIES = Object.freeze([
  { key: 'glucose', var: '[s_glu]', label: 'Glucose', units: 'g/L', group: 'concentration', basis: WATER },
  { key: 'ethanol', var: '[s_EtOH]', label: 'Ethanol', units: 'g/L', group: 'concentration', basis: WATER },
  { key: 'isobutanol', var: '[s_IBO]', label: 'Isobutanol', units: 'g/L', group: 'concentration', basis: WATER },
  { key: 'cells', var: '[x]', label: 'Cell density', units: 'g/L', group: 'concentration', basis: WATER },
  { key: 'active_cells', var: 'curr_a', label: 'Active cell density', units: 'g/L', group: 'concentration', basis: WATER },
  { key: 'acetate', var: '[s_acetate]', label: 'Acetate', units: 'g/L', group: 'concentration', basis: WATER },
  { key: 'acetaldehyde', var: '[s_acetald]', label: 'Acetaldehyde', units: 'g/L', group: 'concentration', basis: WATER },
  { key: 'pyruvate', var: '[s_pyr]', label: 'Pyruvate', units: 'g/L', group: 'concentration', basis: WATER },
  { key: 'volume', var: 'curr_env', label: 'Working volume (relative to the initial charge)', units: '-', group: 'operation' },
  { key: 'aerobic', var: 'is_aerobic', label: 'Aeration on', units: '0/1', group: 'operation' },
  { key: 'qO2', var: 'qO2', label: 'Specific oxygen uptake rate', units: 'mmol O2/g cells/h', group: 'gas' },
  { key: 'f_O2', var: 'f_O2', label: 'Oxygen-transfer factor', units: '-', group: 'gas',
    description: '1 while oxygen transfer keeps up with demand, below 1 when the kLa limit throttles respiration, 0 without air.' },
  { key: 'n_spikes', var: 'curr_n_glu_spikes', label: 'Glucose spikes so far', units: '-', group: 'operation' },
  { key: 'feed_volume_added', var: 'curr_tot_vol_glu_feed_added', label: 'Spike feed added (relative to the initial charge)', units: '-', group: 'operation' },
  { key: 'ethanol_yield', var: 'y_EtOH_glu_added', label: 'Ethanol yield on glucose added', units: 'g/g', group: 'performance' },
  { key: 'isobutanol_yield', var: 'y_IBO_glu_added', label: 'Isobutanol yield on glucose added', units: 'g/g', group: 'performance' },
  { key: 'ethanol_yield_consumed', var: 'y_EtOH_glu_consumed', label: 'Ethanol yield on glucose consumed', units: 'g/g', group: 'performance' },
  { key: 'isobutanol_yield_consumed', var: 'y_IBO_glu_consumed', label: 'Isobutanol yield on glucose consumed', units: 'g/g', group: 'performance' },
  { key: 'ethanol_productivity', var: 'prod_EtOH', label: 'Ethanol productivity (titer / time)', units: 'g/L/h', group: 'performance', basis: WATER },
  { key: 'isobutanol_productivity', var: null, label: 'Isobutanol productivity (titer / time)', units: 'g/L/h', group: 'performance', basis: WATER },
  // ---- diagnostics
  { key: 'acetolactate', var: '[s_AL]', label: 'Acetolactate', units: 'g/L', group: 'concentration', diagnostic: true, basis: WATER },
  { key: 'dihydroxyisovalerate', var: '[s_DHI]', label: 'Dihydroxyisovalerate', units: 'g/L', group: 'concentration', diagnostic: true, basis: WATER },
  { key: 'ketoisovalerate', var: '[s_KIV]', label: 'Ketoisovalerate', units: 'g/L', group: 'concentration', diagnostic: true, basis: WATER },
  { key: 'isobutyraldehyde', var: '[s_isobutald]', label: 'Isobutyraldehyde', units: 'g/L', group: 'concentration', diagnostic: true, basis: WATER },
  { key: 'active_fraction', var: 'X_a', label: 'Active biomass fraction', units: '-', group: 'state', diagnostic: true },
  { key: 'acdh_fraction', var: 'X_AcDH', label: 'AcDH biomass fraction', units: '-', group: 'state', diagnostic: true },
  ...rxSeries,
  { key: 'mu', var: null, label: 'Specific growth rate', units: '1/h', group: 'rate', diagnostic: true,
    description: '(0.732*r7 + 0.619*r8)/x: new cells per unit of cells per hour.' },
  { key: 'qs', var: null, label: 'Specific glucose uptake rate', units: 'g/g cells/h', group: 'rate', diagnostic: true,
    description: '(r1 + r7)/x.' },
  { key: 'qCO2', var: 'qCO2', label: 'Specific CO2 evolution rate', units: 'mmol CO2/g cells/h', group: 'gas', diagnostic: true },
  { key: 'OUR', var: null, label: 'Oxygen uptake rate', units: 'mmol O2/L/h', group: 'gas', diagnostic: true, basis: WATER,
    description: 'qO2 times the cell density: what the air supply must deliver.' },
  { key: 'OUR_demand', var: 'OUR_demand', label: 'Respiratory oxygen demand', units: 'mmol O2/L/h', group: 'gas', diagnostic: true, basis: WATER,
    description: 'Oxygen the respiratory and growth fluxes would take up without a transfer limit; compared with OTR_max to set f_O2.' },
  { key: 'OTR_max', var: 'OTR_max', label: 'Maximum oxygen transfer rate', units: 'mmol O2/L/h', group: 'gas', diagnostic: true, basis: WATER,
    description: 'kLa times the oxygen solubility.' },
  { key: 'CER', var: null, label: 'CO2 evolution rate', units: 'g CO2/L/h', group: 'gas', diagnostic: true, basis: WATER },
  { key: 'glucose_fed', var: 'tot_mass_glu', label: 'Glucose charged and fed', units: 'g per L of initial charge', group: 'balance', diagnostic: true,
    description: 'The package\'s tot_mass_glu: target concentration times the initial volume plus spike-feed concentration times the feed volume added.' },
  { key: 'CO2_evolved', var: null, label: 'CO2 evolved (cumulative)', units: 'g per L of initial charge', group: 'balance', diagnostic: true },
  { key: 'O2_consumed', var: null, label: 'O2 consumed (cumulative)', units: 'mmol per L of initial charge', group: 'balance', diagnostic: true },
  { key: 'carbon_recovery', var: null, label: 'Carbon recovery', units: '-', group: 'balance', diagnostic: true,
    description: 'Carbon in the broth species plus CO2 evolved, divided by the carbon charged and fed. Stays within about 1 % of 1: the model conserves carbon.' },
].map(Object.freeze));

/** {series key: record}. */
export const SERIES_BY_KEY = Object.freeze(Object.fromEntries(SERIES.map((s) => [s.key, s])));
