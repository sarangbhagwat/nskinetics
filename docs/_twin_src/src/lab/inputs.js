// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Inputs of the fermentation lab. Pure (no DOM); tested in tests/lab.test.mjs.
//
// The lab always starts from the active scenario exactly as V406 ran it,
//   inputsFromScenario(scenario, {replay: false})      (src/kinetics/index.js)
// and keeps what the student changed as EDITS: a plain object
//   {'feeding.target_conc': 250, 'parameters.k_13': 3, ...}
// holding the edited VALUE of each control (not a difference), so an edit
// survives a change of scenario and can be shown as "modified" against any
// baseline. An edit equal to the baseline value is dropped.
//
//   const controls = buildControls(scenario);          // every adjustable input, described
//   let edits = setEdit(scenario, {}, 'feeding.target_conc', 250);
//   const { inputs, values } = resolveInputs(scenario, edits);
//   const run = simulateBatch(inputs);
//
// Couplings the plant has and the lab keeps (resolveInputs):
//   - the spike threshold follows the glucose target at the scenario's own
//     offset (threshold = target - (baseline target - baseline threshold)),
//     as the registered scenarios and the plant's feeding surface do
//     (export_plant_data.py, run_surface_worker), unless it is edited itself;
//   - the glucose of the initial charge follows the target (the plant
//     conditions the first feed to it); it is never an input of its own,
//     because the yield of V406 counts the sugar of the charge from the
//     target (nskinetics/units/fermentation.py, y_*_glu_added), and a charge
//     richer than the target trips the mass-balance validator;
//   - the inoculum follows the target too, unless it is edited itself: the
//     plant doses yeast per kilogram of mash (system.py,
//     correct_saccharification_feed_flows: yeast.F_mass = yeast_loading *
//     mash.F_mass) and the model's cell density is that yeast per litre of
//     WATER in the charge, so a more dilute charge (less sugar and solids per
//     litre of water) starts with fewer cells per litre. The dilution of
//     the charge by the yeast stream grows with that dose (chargeGlucose).
//     With this coupling the lab's batch is the flowsheet's batch at every
//     feeding strategy of the plant's feeding surface (same titers and
//     yields to 0.02 %, batch time to one output row); without it they
//     drift apart by up to 4 %. One exception, which no coupling removes:
//     a batch whose harvest time is not well defined (harvestConditioning
//     of the kinetics: glucose levels off on a rounding boundary of the
//     harvest rule), where the batch time of the flowsheet and of the lab
//     can differ by tens of hours. The lab detects and labels those.
//
// LEVERS are the strain design variables of the package's own kinetic
// optimisation (nskinetics/biorefineries/isobutanol/kinetic_optimization.py,
// preset `metabolic_split_12d`): single enzyme capacities, the glycolysis
// capacity group, the balanced downstream capacities of the isobutanol pathway
// (the Python source calls them "Ehrlich downstream") and the three
// product-inhibition families. A lever only writes ordinary parameter edits.
import {
  inputsFromScenario, PARAMETERS, PARAMETER_BY_ID, OPERATING_VARIABLES, MODULES, REACTIONS, MIN_SPIKE_THRESHOLD,
} from '../kinetics/index.js';
import { decimalsFor } from './fmt.js';

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);
const has = (o, k) => Object.prototype.hasOwnProperty.call(o, k);

/** Key of a control: `<block>.<id>` with block = feeding | initial | aeration | parameters. */
export const keyOf = (block, id) => `${block}.${id}`;

const baselineCache = new WeakMap();
/** The scenario's own inputs (requested spike cap, spike retry on). Cached; treat as read-only. */
export function baselineInputs(scenario) {
  if (!baselineCache.has(scenario)) baselineCache.set(scenario, inputsFromScenario(scenario, { replay: false }));
  return baselineCache.get(scenario);
}

function readValue(inputs, key) {
  const dot = key.indexOf('.');
  const block = key.slice(0, dot), id = key.slice(dot + 1);
  const v = inputs?.[block]?.[id];
  return v === undefined ? null : v;
}

/** Baseline value of a control in a scenario (null = "no limit" for the nullable aeration limits). */
export function baseValue(scenario, key) {
  return readValue(baselineInputs(scenario), key);
}

/** Two control values are the same setting (numbers to 1e-9 relative, null = null). */
export function sameValue(a, b) {
  if (a === null || b === null || a === undefined || b === undefined) return (a ?? null) === (b ?? null);
  return Math.abs(a - b) <= 1e-9 * Math.max(1, Math.abs(a), Math.abs(b));
}

// ------------------------------------------------------------ control list
const OP = Object.fromEntries(OPERATING_VARIABLES.map((v) => [v.id, v]));

/** Sections of the control panel, in display order. */
export const SECTIONS = [
  { id: 'feeding', title: 'Feeding strategy',
    intro: 'How the sugar is charged and fed. The plant chooses these; they need no new strain.' },
  { id: 'initial', title: 'Initial charge',
    intro: 'What is in the vessel at time zero.' },
  { id: 'aeration', title: 'Aeration',
    intro: 'Air is on during stage 1 to grow cells, then off so the sugar goes to product.' },
  { id: 'strain', title: 'Strain',
    intro: 'Properties of the yeast. Changing one means engineering a new strain.' },
];

function niceStep(span) {
  if (!(span > 0)) return 1;
  const raw = span / 200;
  const mag = 10 ** Math.floor(Math.log10(raw));
  const f = raw / mag;
  return (f <= 1 ? 1 : f <= 2 ? 2 : f <= 5 ? 5 : 10) * mag;
}

function describe(kind, block, meta, base, extra = {}) {
  let { min, max } = meta;
  let scale = meta.scale === 'log' ? 'log' : 'lin';
  // A scenario may sit outside the textbook range: the range then ends at the scenario's own value
  // (a batch that is checked against RoadRunner), never beyond it. Every end of every range is a
  // batch with a RoadRunner reference (data/kinetics_range_audit.json, tests/kinetics.test.mjs).
  if (isNum(base)) {
    if (base < min) min = base;
    if (base > max) max = base;
  }
  if (scale === 'log' && !(min > 0)) scale = 'lin';
  const step = meta.integer ? 1 : scale === 'log' ? null : niceStep(max - min);
  return {
    key: keyOf(block, meta.id), kind, block, id: meta.id,
    label: meta.label, units: meta.units === '-' ? '' : meta.units, meaning: meta.meaning,
    min, max, scale, step, integer: !!meta.integer, nullable: !!meta.nullable,
    decimals: meta.integer ? 0 : scale === 'log' ? null : Math.min(6, decimalsFor(step)),
    base: base ?? null,
    role: meta.role ?? null, module: meta.modules?.[0] ?? null, modules: meta.modules ?? [],
    reactions: meta.reactions ?? [], effector: meta.effector ?? null,
    ...extra,
  };
}

const controlCache = new WeakMap();
/**
 * Every adjustable input of the lab for one scenario, in display order.
 * Never lists the continuous-mode constants D and S_f nor the inert
 * parameters (metadata flags `advanced`, `inert`, `adjustable: false`).
 *
 * @returns {Array<{key, kind, block, id, label, units, meaning, min, max, scale, step, integer,
 *   nullable, decimals, base, role, module, modules, reactions, effector, section, readOnly?, featured?}>}
 */
export function buildControls(scenario) {
  if (controlCache.has(scenario)) return controlCache.get(scenario);
  const base = baselineInputs(scenario);
  const list = [];
  const op = (section, block, id, extra) => list.push(describe(section, block, OP[id], readValue(base, keyOf(block, id)), { section, ...extra }));
  const par = (section, id, extra) => {
    const meta = PARAMETER_BY_ID[id];
    list.push(describe(section === 'strain' ? 'strain' : section, 'parameters', meta, base.parameters[id] ?? meta.default, { section, ...extra }));
  };
  op('feeding', 'feeding', 'target_conc', { featured: true });
  op('feeding', 'feeding', 'max_n_spikes', { featured: true });
  op('feeding', 'feeding', 'threshold_conc', { featured: true, follows: 'feeding.target_conc' });
  op('feeding', 'feeding', 'spike_conc', { featured: true });
  op('feeding', 'feeding', 'tau_max', { featured: true });
  op('initial', 'initial', 's_glu', { featured: true, readOnly: true, follows: 'feeding.target_conc' });
  op('initial', 'initial', 'x', { featured: true, follows: 'feeding.target_conc',
    followsNote: 'Follows the glucose target until you set it: the plant doses yeast per kilogram of mash, so a more dilute charge starts with fewer cells per litre.' });
  op('initial', 'initial', 'X_a', {});
  op('initial', 'initial', 'X_AcDH', {});
  // The SBML event that ends aeration at the time limit fires when its trigger
  // BECOMES true; at 0 h it is true from the start and never fires (RoadRunner
  // behaves the same), so the lab does not offer times below half an hour.
  op('aeration', 'aeration', 'stage_1_max_time', { featured: true, min: 0.5, nullable: false,
    meaning: 'Air is switched off at this time at the latest (or earlier, when the cell-density limit is reached). The lab stops at 0.5 h: the model has no "never aerated" setting.' });
  op('aeration', 'aeration', 'stage_1_max_x', { featured: true, nullable: false,
    meaning: 'Air is switched off as soon as the cell density reaches this level: enough cells have been grown.' });
  par('aeration', 'kLa', { featured: true });
  par('aeration', 'C_O2_sat', { featured: true });
  par('aeration', 'anaerobic_growth_mult', {});
  for (const meta of PARAMETERS) {
    if (meta.inert || meta.advanced || meta.adjustable === false || meta.role === 'operation') continue;
    par('strain', meta.id, {});
  }
  controlCache.set(scenario, list);
  return list;
}

/** Control descriptor by key, or undefined. */
export function controlByKey(scenario, key) {
  return buildControls(scenario).find((c) => c.key === key);
}

/** Display range of a control, widened so that `value` (e.g. set by an experiment) fits. */
export function rangeFor(control, value) {
  let { min, max } = control;
  if (isNum(value)) { min = Math.min(min, value); max = Math.max(max, value); }
  return { min, max };
}

/** Number of decimals to print a value of this control with. */
export function decimalsOf(control, value) {
  if (control.decimals !== null) {
    // a value off the slider's grid (a plant value such as 217.125, the 0.01 g/L floor of the
    // spike threshold) is printed as it is, with up to three more decimals, not rounded to the step
    let d = control.decimals;
    if (isNum(value) && !control.integer) {
      const cap = Math.min(8, control.decimals + 3);
      while (d < cap && Math.abs(value - Number(value.toFixed(d))) > 1e-9 * Math.max(1, Math.abs(value))) d += 1;
    }
    return d;
  }
  const a = Math.abs(isNum(value) && value !== 0 ? value : control.base || control.min || 1);   // log scale: 3 significant figures
  return Math.max(0, Math.min(8, 2 - Math.floor(Math.log10(a))));
}

/** Slider position (0..1000) of a value, and back (snapped to the control's step). */
export function toSlider(control, value, range = control) {
  const { min, max } = range;
  if (!isNum(value) || !(max > min)) return 0;
  const f = control.scale === 'log'
    ? Math.log(Math.max(value, min) / min) / Math.log(max / min)
    : (value - min) / (max - min);
  return Math.round(1000 * Math.min(1, Math.max(0, f)));
}
export function fromSlider(control, position, range = control) {
  const { min, max } = range;
  const f = Math.min(1, Math.max(0, position / 1000));
  if (control.scale === 'log') return Number((min * (max / min) ** f).toPrecision(3));
  const raw = min + f * (max - min);
  if (!control.step) return raw;
  const snapped = Math.round(raw / control.step) * control.step;
  return Math.min(max, Math.max(min, Number(snapped.toPrecision(12))));
}

// -------------------------------------------------------------------- edits
/** Set (or with `value === undefined` remove) one edit; returns a new edits object. */
export function setEdit(scenario, edits, key, value) {
  const next = { ...edits };
  if (value === undefined || sameValue(value, baseValue(scenario, key))) delete next[key];
  else next[key] = value;
  return next;
}

/** Apply several edits at once (`patch` values of undefined remove an edit). */
export function applyPatch(scenario, edits, patch) {
  let next = edits;
  for (const [key, value] of Object.entries(patch)) next = setEdit(scenario, next, key, value);
  return next;
}

/** Edits that still differ from the baseline of (another) scenario, known controls only. */
export function carryEdits(edits, scenario) {
  const known = new Map(buildControls(scenario).map((c) => [c.key, c]));
  const next = {};
  for (const [key, value0] of Object.entries(edits)) {
    const c = known.get(key);
    if (!c) continue;
    // ranges differ between scenarios (a strain value beyond the textbook range extends its own
    // scenario's slider): a carried value is held inside the range of the scenario it arrives in
    const value = isNum(value0) && isNum(c.min) && isNum(c.max) ? Math.min(c.max, Math.max(c.min, value0)) : value0;
    if (!sameValue(value, baseValue(scenario, key))) next[key] = value;
  }
  return next;
}

export const isModified = (edits, key) => has(edits, key);

/**
 * Inputs of `simulateBatch` for a scenario with the student's edits applied.
 *
 * @returns {{inputs: object, values: Object<string, number|null>, notes: string[], inoculum: 'follows'|'set'|'held'}}
 *   `values[key]` is the effective value of every control (edited, coupled or baseline).
 *   `inoculum`: 'follows' = the plant's yeast dosing rule is applied (the batch is the flowsheet's
 *   batch at this feeding strategy), 'set' = the student set the cell density, 'held' = the data
 *   has no mash stream, so the scenario's density is kept.
 */
export function resolveInputs(scenario, edits = {}) {
  const base = baselineInputs(scenario);
  const inputs = {
    parameters: { ...base.parameters }, initial: { ...base.initial },
    feeding: { ...base.feeding }, aeration: { ...base.aeration }, options: { ...base.options },
  };
  const notes = [];
  for (const [key, value] of Object.entries(edits)) {
    const dot = key.indexOf('.');
    const block = key.slice(0, dot), id = key.slice(dot + 1);
    if (!inputs[block] || block === 'options') continue;
    if (key === 'initial.s_glu') continue;                     // follows the target
    inputs[block][id] = value;
  }
  const f = inputs.feeding, bf = base.feeding;
  // the threshold keeps its distance to the target unless edited itself; it never goes below the
  // smallest threshold the kinetics accepts (a spike "at zero glucose" is ill-conditioned)
  if (!has(edits, 'feeding.threshold_conc')) {
    f.threshold_conc = Math.max(MIN_SPIKE_THRESHOLD, f.target_conc - (bf.target_conc - bf.threshold_conc));
  } else if (f.threshold_conc >= f.target_conc) {
    f.threshold_conc = Math.max(MIN_SPIKE_THRESHOLD, f.target_conc - 0.1);
    notes.push('The spike threshold must stay below the target; it is held just under it.');
  } else if (f.threshold_conc < MIN_SPIKE_THRESHOLD) {
    f.threshold_conc = MIN_SPIKE_THRESHOLD;
    notes.push(`The spike threshold is held at ${MIN_SPIKE_THRESHOLD} g/L: at zero the spike would fire at a moment set by numerical noise.`);
  }
  // The charge is conditioned to the target, and the yeast stream then dilutes it a little
  // (0.01 % in the plant's own batch: initial.s_glu against the target). Yeast is dosed per
  // kilogram of mash, so that dilution grows with the dose as the inoculum does (inoculumDilution).
  // With it the lab's charge is within 0.001 g/L of the flowsheet's at other targets (15 flowsheet
  // runs of scenario A between 270 and 350 g/L); with a fixed dilution it was 0.005 g/L off.
  const dose = inoculumDilution(scenario, f.target_conc);
  inputs.initial.s_glu = chargeGlucose(base, f.target_conc, dose ?? 1);
  // the inoculum follows the plant's yeast dosing unless edited itself
  let inoculum = 'held';
  if (has(edits, 'initial.x')) inoculum = 'set';
  else if (dose !== null) { inputs.initial.x = base.initial.x * dose; inoculum = 'follows'; }

  const values = {};
  for (const c of buildControls(scenario)) values[c.key] = readValue(inputs, c.key);
  return { inputs, values, notes, inoculum };
}

/**
 * Glucose of the initial charge at a glucose target, g/L: the target, diluted
 * by the yeast stream. `dose` is the yeast dose relative to the plant's own
 * batch (inoculumDilution); the plant's batch (dose 1, its own target) gets
 * its exported charge back exactly.
 */
export function chargeGlucose(base, target, dose = 1) {
  const t0 = base?.feeding?.target_conc, s0 = base?.initial?.s_glu;
  if (!(t0 > 0) || !isNum(s0) || !(s0 > 0)) return target;
  if (target === t0 && dose === 1) return s0;   // the plant's own batch, to the last bit
  const dilution = t0 / s0 - 1;                 // water the yeast stream adds, per unit of mash water
  return target / (1 + dilution * dose);
}

/** The mash charged to V406 (V406.ins[0] of the flowsheet, system.py). */
export const MASH_STREAM_ID = 'glucose_initial_feed';

/**
 * Factor on the scenario's inoculum density when the glucose target moves, as
 * the flowsheet has it: yeast is dosed per kilogram of mash, and the density
 * is counted per litre of water, so x0 is proportional to (1 + s), with s the
 * kilograms of sugar and solids per kilogram of water in the mash. The solids
 * come with the sugar (same corn), so s scales with the target.
 *
 * @returns {number|null} null when the scenario's mash stream is not in the data
 */
export function inoculumDilution(scenario, target) {
  const mash = scenario?.streams?.[MASH_STREAM_ID];
  const water = mash?.comp?.Water, baseTarget = baselineInputs(scenario).feeding.target_conc;
  if (!isNum(mash?.F_mass) || !(water > 0) || !(baseTarget > 0) || !isNum(target)) return null;
  const s = (mash.F_mass - water) / water;
  if (!(s >= 0)) return null;
  return (1 + s * target / baseTarget) / (1 + s);
}

/** What the student changed, for display and export: [{key, label, units, from, to, kind}]. */
export function describeEdits(scenario, edits) {
  const out = [];
  for (const c of buildControls(scenario)) {
    if (has(edits, c.key)) out.push({ key: c.key, label: c.label, units: c.units, from: c.base, to: edits[c.key], kind: c.kind });
  }
  return out;
}

/** Number of edits by kind: {feeding, initial, aeration, strain, total}. */
export function editKinds(scenario, edits) {
  const n = { feeding: 0, initial: 0, aeration: 0, strain: 0, total: 0 };
  for (const e of describeEdits(scenario, edits)) { n[e.kind] += 1; n.total += 1; }
  return n;
}

// ------------------------------------------------------------------- levers
const product = (rid, species) => REACTIONS.find((r) => r.id === rid)?.products?.[species];
// Stoichiometric weights of the balanced downstream capacities of the isobutanol pathway
// (kinetic_optimization.EHRLICH_DOWNSTREAM_WEIGHTS): per unit of r14 capacity,
// r15 needs coeff(r14, DHIV) and r16 needs coeff(r14, DHIV)*coeff(r15, KIV).
const W15 = product('r14', 's_DHI') ?? 1.015;
const W16 = W15 * (product('r15', 's_KIV') ?? 0.866);

/**
 * Strain levers shown first. `type`:
 *   'parameter'  one parameter (`param`);
 *   'multiplier' scales every member from its BASELINE value by the same factor;
 *   'anchored'   sets the members to value*weight (absolute; the anchor has weight 1).
 */
export const LEVERS = [
  { id: 'glycolysis', type: 'multiplier', members: ['k_1l', 'k_1h', 'k_1e'], min: 0.2, max: 4, scale: 'log',
    label: 'Glycolysis capacity', units: '× baseline', reactions: ['r1'], module: 'glycolysis_fermentation',
    meaning: 'How fast active cells can take up glucose and split it to pyruvate (all three uptake terms of r1 together).' },
  { id: 'k_3', type: 'parameter', param: 'k_3', reactions: ['r3'], module: 'glycolysis_fermentation',
    label: 'Pdc capacity (to ethanol)',
    meaning: 'Pyruvate decarboxylase: the first step of the ethanol branch. It competes with ALS (r13) for pyruvate.' },
  { id: 'k_6', type: 'parameter', param: 'k_6', reactions: ['r6'], module: 'glycolysis_fermentation',
    label: 'Adh1 capacity (ethanol formation)',
    meaning: 'Alcohol dehydrogenase: reduces acetaldehyde to ethanol. Too little and acetaldehyde spills over to acetate.' },
  { id: 'k_13', type: 'parameter', param: 'k_13', reactions: ['r13'], module: 'ehrlich',
    label: 'ALS capacity (isobutanol branch entry)',
    meaning: 'Acetolactate synthase, a valine-biosynthesis enzyme: pulls pyruvate into the engineered isobutanol pathway. Zero in the wild type.' },
  { id: 'ehrlich_downstream', type: 'anchored', members: ['k_14', 'k_15', 'k_16'], weights: { k_14: 1, k_15: W15, k_16: W16 },
    min: 0, max: 10, scale: 'lin', units: 'g/g active cells/h', reactions: ['r14', 'r15', 'r16'], module: 'ehrlich',
    label: 'KARI, DHAD, KDC capacity (balanced)',
    meaning: 'The three middle steps of the isobutanol pathway, kept in stoichiometric balance: KARI and DHAD (valine biosynthesis), then KDC (the first Ehrlich step). The value is the KARI capacity (r14).' },
  { id: 'k_17', type: 'parameter', param: 'k_17', reactions: ['r17'], module: 'ehrlich',
    label: 'Adh6 capacity (isobutanol formation)',
    meaning: 'The last step, and the second Ehrlich step: reduces isobutyraldehyde to isobutanol.' },
  { id: 'inhib_ethanol', type: 'multiplier', members: ['k_1ie', 'k_4ie', 'k_7ie', 'k_10ie', 'k_17ie'], min: 0.25, max: 2, scale: 'log',
    label: 'Ethanol sensitivity', units: '× baseline', effector: 'ethanol', reactions: ['r1', 'r4', 'r7', 'r10', 'r17'],
    meaning: 'How strongly ethanol slows glycolysis, growth and the other steps, and kills cells. Below 1 is a more tolerant strain.' },
  { id: 'inhib_isobutanol', type: 'multiplier', members: ['k_1ii', 'k_4ii', 'k_6ii', 'k_7ii', 'k_10ii'], min: 0.25, max: 2, scale: 'log',
    label: 'Isobutanol sensitivity', units: '× baseline', effector: 'isobutanol', reactions: ['r1', 'r4', 'r6', 'r7', 'r10'],
    meaning: 'How strongly isobutanol slows the cell. Isobutanol is several times more toxic than ethanol per gram.' },
  { id: 'inhib_acetate', type: 'multiplier', members: ['k_1ia', 'k_4ia', 'k_6ia', 'k_7ia', 'k_10ia', 'k_17ia'], min: 0.25, max: 2, scale: 'log',
    label: 'Acetate sensitivity', units: '× baseline', effector: 'acetate', reactions: ['r1', 'r4', 'r6', 'r7', 'r10', 'r17'],
    meaning: 'How strongly the by-product acetate slows the cell.' },
];
export const LEVER_BY_ID = Object.fromEntries(LEVERS.map((l) => [l.id, l]));

/** Slider description of a lever in a scenario (same shape as a control where it matters). */
export function leverControl(lever, scenario) {
  if (lever.type === 'parameter') {
    const c = controlByKey(scenario, keyOf('parameters', lever.param));
    return { ...c, label: lever.label, meaning: lever.meaning, lever: lever.id };
  }
  const base = lever.type === 'multiplier' ? 1 : baseValue(scenario, keyOf('parameters', lever.members[0]));
  const max = Math.max(lever.max, base ?? 0);      // never beyond the scenario's own value (see describe)
  const step = lever.scale === 'log' ? null : niceStep(max - lever.min);
  return {
    key: `lever.${lever.id}`, lever: lever.id, kind: 'strain', section: 'strain', id: lever.id,
    label: lever.label, units: lever.units, meaning: lever.meaning,
    min: lever.min, max, scale: lever.scale, step, integer: false, nullable: false,
    decimals: lever.scale === 'log' ? 2 : decimalsFor(step), base,
    reactions: lever.reactions ?? [], module: lever.module ?? null, effector: lever.effector ?? null,
  };
}

/**
 * Current setting of a lever: {value, base, modified, mixed, disabled}.
 * `mixed` is true when its members were edited individually to different
 * ratios (the value is then the geometric mean); `disabled` when a multiplier
 * has nothing to scale (every member is zero in this scenario).
 */
export function leverState(lever, scenario, edits) {
  const k = (id) => keyOf('parameters', id);
  const cur = (id) => (has(edits, k(id)) ? edits[k(id)] : baseValue(scenario, k(id)));
  if (lever.type === 'parameter') {
    return { value: cur(lever.param), base: baseValue(scenario, k(lever.param)), modified: has(edits, k(lever.param)), mixed: false, disabled: false };
  }
  const modified = lever.members.some((id) => has(edits, k(id)));
  if (lever.type === 'anchored') {
    const anchor = lever.members[0];
    const value = cur(anchor);
    const mixed = lever.members.some((id) => !sameValue(cur(id), value * lever.weights[id]));
    return { value, base: baseValue(scenario, k(anchor)), modified, mixed: mixed && modified, disabled: false };
  }
  const ratios = lever.members.filter((id) => baseValue(scenario, k(id)) > 0).map((id) => cur(id) / baseValue(scenario, k(id)));
  if (!ratios.length) return { value: 1, base: 1, modified: false, mixed: false, disabled: true };
  const mixed = ratios.some((r) => Math.abs(r - ratios[0]) > 1e-6 * Math.max(1, ratios[0]));
  const value = mixed
    ? (ratios.every((r) => r > 0) ? Math.exp(ratios.reduce((s, r) => s + Math.log(r), 0) / ratios.length) : ratios.reduce((s, r) => s + r, 0) / ratios.length)
    : ratios[0];
  return { value, base: 1, modified, mixed, disabled: false };
}

/** The parameter edits a lever setting stands for: {key: value}. */
export function leverPatch(lever, scenario, value) {
  const k = (id) => keyOf('parameters', id);
  if (lever.type === 'parameter') return { [k(lever.param)]: value };
  const patch = {};
  for (const id of lever.members) {
    if (lever.type === 'anchored') patch[k(id)] = value * lever.weights[id];
    else {
      const b = baseValue(scenario, k(id));
      if (b > 0) patch[k(id)] = b * value;
    }
  }
  return patch;
}

/** Remove a lever's edits: patch of undefined values. */
export function leverReset(lever) {
  const ids = lever.type === 'parameter' ? [lever.param] : lever.members;
  return Object.fromEntries(ids.map((id) => [keyOf('parameters', id), undefined]));
}

/** Strain controls grouped by pathway module, in the model's order: [{id, label, reactions, controls}]. */
export function strainGroups(scenario) {
  const controls = buildControls(scenario).filter((c) => c.kind === 'strain');
  return Object.entries(MODULES)
    .map(([id, m]) => ({ id, label: m.label, reactions: m.reactions, controls: controls.filter((c) => c.module === id) }))
    .filter((g) => g.controls.length);
}
