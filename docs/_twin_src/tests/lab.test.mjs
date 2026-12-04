// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Tests of the fermentation lab's pure logic (no DOM): input deltas and
// couplings, strain levers, battery sizing against every scenario's exported
// V406 design, the feeding-surface interpolation, batch times that are not
// well defined (against flowsheet runs of the simulation-fidelity review),
// the lab's batch against every simulated plant of the shipped surfaces,
// playback frames, exports, and every guided experiment in every scenario it
// applies to.
//
//   cd docs/_twin_src && node --test tests/lab.test.mjs
import test from 'node:test';
import assert from 'node:assert/strict';
import { data } from '../src/core/app.js';
import { simulateBatch, inputsFromScenario, PARAMETERS, SERIES, MIN_SPIKE_THRESHOLD, DEFAULT_PARAMETERS, harvestConditioning } from '../src/kinetics/index.js';
import { loadReference } from './reference_io.mjs';
import { rangeCases, auditCases, presetCases, outsideRanges } from './make_range_audit_cases.mjs';
import {
  baselineInputs, baseValue, buildControls, controlByKey, setEdit, applyPatch, carryEdits, resolveInputs,
  describeEdits, editKinds, toSlider, fromSlider, rangeFor, decimalsOf, LEVERS, LEVER_BY_ID, leverControl,
  leverState, leverPatch, leverReset, strainGroups, SECTIONS, inoculumDilution, MASH_STREAM_ID, chargeGlucose,
} from '../src/lab/inputs.js';
import {
  sizeBattery, exportedBattery, estimateBattery, sugarLoading, glucoseThroughput, surfaceLookup, capColumn,
  surfaceFields, nodeValues, discreteDifferences, responseRows, verdict, relativeSpread, WITHIN_REPEATABILITY, BATCH_METRICS,
  plantResponse, surfaceOf, pointOk, SURFACE_METRICS, metricRange, nodeBattery, REPEATABILITY_MARGIN,
} from '../src/lab/plant.js';
import { frameAt, frames, createClock, valueAt, sampleAt, harvestTime, locate } from '../src/lab/playback.js';
import {
  THEORY, statusReport, cumulativeFluxes, fluxesAt, peakFlux, regulationAt, productRows, FLUX_REACTIONS,
  harvestReport, harvestExplanation, resultsAtRow,
} from '../src/lab/analysis.js';
import { trajectoryCSV, inputsJSON, runComments, csvColumns } from '../src/lab/exporters.js';
import { EXPERIMENTS, EXPERIMENT_BY_ID, allowedStatuses, comparison, harvestCaveats } from '../src/lab/experiments.js';
import { fix, sig, delta, pct, plain, parseNumber, DASH } from '../src/lab/fmt.js';
import { sci } from '../src/ui/format.js';
import { PATHWAY, pathwayGeometry } from '../src/lab/pathway_data.js';
import { syntheticFeedingSurface } from '../src/dev/lab_fake_surface.js';

const raw = data.raw;
const ids = data.scenarioIds;
const sc = (id) => raw.scenarios[id];
const close = (a, b, rel = 1e-9, msg = '') => assert.ok(Math.abs(a - b) <= rel * Math.max(1, Math.abs(a), Math.abs(b)), `${msg} ${a} != ${b}`);
const runs = new Map();
const baseRun = (id) => {
  if (!runs.has(id)) runs.set(id, simulateBatch(baselineInputs(sc(id))));
  return runs.get(id);
};
const runWith = (id, edits) => simulateBatch(resolveInputs(sc(id), edits).inputs);

// ------------------------------------------------------------- formatting
test('fmt: fixed and significant figures, true minus, missing values', () => {
  assert.equal(fix(12.345, 1), '12.3');
  assert.equal(fix(-0.5, 1), '−0.5');
  assert.equal(fix(null), DASH);
  assert.equal(fix(NaN), DASH);
  assert.equal(sig(0.012345, 3), '0.0123');
  assert.equal(sig(123456, 3), '123,000');
  assert.equal(delta(0.25, 1), '+0.3');
  assert.equal(delta(-2, 0), '−2');
  assert.match(pct(0.256, 0), /^26\s%$/u);
  assert.equal(plain(1 / 3), '0.333333');
  assert.equal(plain(null), '');
});

test('fmt: scientific notation is the application\'s one style on screen, plain e-notation in exports', () => {
  // on screen: the shared helper of src/ui/format.js, superscript exponent and a true minus
  assert.equal(sig(0.0000408635, 3), '4.09×10⁻⁵');
  assert.equal(sig(0.00001, 2), '1.0×10⁻⁵');
  assert.equal(sig(0.0001, 2), '0.00010', 'from 1e-4 up, no exponent');
  assert.equal(sig(-0.00001234, 2), '−1.2×10⁻⁵');
  assert.equal(sig(2.5e7, 2), '2.5×10⁷');
  assert.equal(sig(0, 3), '0');
  assert.equal(sig(undefined), DASH);
  for (const v of [9.99e-5, 1.2345e-7, -3.3e-12, 1e6, 7.77e9, 1e-300]) {
    for (const d of [1, 2, 3, 4]) assert.equal(sig(v, d), sci(v, d), `sig(${v}, ${d}) is sci(${v}, ${d})`);
    assert.doesNotMatch(sig(v), /e[-+]?\d|\^|x10/, 'no "e-5", no "^", no letter x');
  }
  // between 1e-4 and 1e6: no exponent
  for (const v of [0.0001234, 0.5, 12.5, 999999]) assert.doesNotMatch(sig(v), /×/);
  // files the lab writes: what a spreadsheet or a script reads
  assert.equal(plain(0.0001), '0.0001');
  assert.equal(plain(1.0e-7), '1e-7');
  assert.equal(plain(4.08635e-5), '0.0000408635');
  assert.doesNotMatch(plain(1.23e-9), /×|⁻/);
});

test('fmt: what a person types into a number field', () => {
  assert.equal(parseNumber('0.5'), 0.5);
  assert.equal(parseNumber('0,5'), 0.5, 'a decimal comma is a decimal point');
  assert.equal(parseNumber(' 221,25 '), 221.25);
  assert.equal(parseNumber('−2'), -2, 'typographic minus');
  assert.equal(parseNumber('1e-4'), 1e-4);
  assert.equal(parseNumber('1.0×10⁻⁴'), 1e-4, 'the notation the lab prints can be typed back');
  assert.equal(parseNumber('2,5e3'), 2500);
  assert.equal(parseNumber('.5'), 0.5);
  assert.equal(parseNumber('5.'), 5);
  assert.equal(parseNumber('+7'), 7);
  for (const bad of ['', '   ', 'abc', '1,2,3', '1.2.3', '1,2.3', '12abc', 'e5', '--1', 'NaN', 'Infinity', '1e999', '0x10', null, undefined]) {
    assert.equal(parseNumber(bad), null, `${JSON.stringify(bad)} is not a number`);
  }
  // sig and parseNumber round-trip
  for (const v of [1.5e-7, -2.25e-5, 3.5e8]) assert.equal(parseNumber(sig(v, 3)), v);
});

// ----------------------------------------------------------------- inputs
test('controls: grouped, with units, ranges and a meaning; never D, S_f or inert parameters', () => {
  const inert = new Set(PARAMETERS.filter((p) => p.inert || p.advanced || p.adjustable === false).map((p) => p.id));
  for (const id of ids) {
    const controls = buildControls(sc(id));
    const keys = controls.map((c) => c.key);
    assert.equal(new Set(keys).size, keys.length, 'unique keys');
    for (const c of controls) {
      assert.ok(SECTIONS.some((s) => s.id === c.section), `${c.key} section`);
      assert.ok(c.label && c.meaning, `${c.key} has a label and a meaning`);
      assert.equal(typeof c.units, 'string');
      assert.ok(c.max > c.min, `${c.key} range`);
      if (c.base !== null) assert.ok(c.base >= c.min - 1e-12 && c.base <= c.max + 1e-12, `${id} ${c.key}: baseline ${c.base} within [${c.min}, ${c.max}]`);
      if (c.block === 'parameters') {
        assert.ok(!inert.has(c.id), `${c.key} must not be exposed`);
        assert.ok(!['D', 'S_f'].includes(c.id));
      }
    }
    for (const k of ['feeding.target_conc', 'feeding.threshold_conc', 'feeding.max_n_spikes', 'feeding.spike_conc', 'feeding.tau_max',
      'initial.x', 'aeration.stage_1_max_time', 'aeration.stage_1_max_x', 'parameters.kLa', 'parameters.C_O2_sat']) {
      assert.ok(keys.includes(k), `${k} is a control`);
    }
    assert.ok(strainGroups(sc(id)).length >= 4, 'strain parameters grouped by module');
  }
});

test('edits are deltas: equal to baseline disappears, undefined resets, edits carry across scenarios', () => {
  const A = sc('A');
  let edits = {};
  edits = setEdit(A, edits, 'feeding.target_conc', 150);
  assert.deepEqual(edits, { 'feeding.target_conc': 150 });
  edits = setEdit(A, edits, 'feeding.target_conc', baseValue(A, 'feeding.target_conc'));
  assert.deepEqual(edits, {});
  edits = applyPatch(A, edits, { 'initial.x': 1, 'parameters.k_3': 2, 'feeding.max_n_spikes': 3 });
  assert.equal(Object.keys(edits).length, 3);
  assert.deepEqual(editKinds(A, edits), { feeding: 1, initial: 1, aeration: 0, strain: 1, total: 3 });
  const described = describeEdits(A, edits);
  assert.equal(described.length, 3);
  for (const d of described) assert.ok(d.label && d.from !== undefined && d.to !== undefined);
  edits = setEdit(A, edits, 'parameters.k_3', undefined);
  assert.equal('parameters.k_3' in edits, false);
  // carried to a scenario whose baseline equals the edit: the edit disappears there
  const other = ids.find((i) => i !== 'A');
  const same = { 'feeding.max_n_spikes': baseValue(sc(other), 'feeding.max_n_spikes'), 'initial.x': 1.2345, 'nonsense.key': 5 };
  assert.deepEqual(carryEdits(same, sc(other)), { 'initial.x': 1.2345 });
});

test('resolveInputs: no edits reproduce the plant batch; threshold and charge follow the target', () => {
  for (const id of ids) {
    const s = sc(id);
    const { inputs, values } = resolveInputs(s, {});
    const base = inputsFromScenario(s, { replay: false });
    assert.deepEqual(inputs.feeding, base.feeding);
    assert.deepEqual(inputs.aeration, base.aeration);
    close(inputs.initial.s_glu, base.initial.s_glu, 1e-12);
    assert.deepEqual(inputs.parameters, base.parameters);
    assert.equal(values['feeding.target_conc'], base.feeding.target_conc);
    // the live model reproduces the exported outcome of the scenario
    const r = baseRun(id);
    assert.equal(r.status, 'ok', `${id} baseline status`);
    const k = s.fermentation?.results ?? {};
    close(r.results.tau, k.tau, 2e-3, `${id} tau`);
    close(r.results.ethanol_titer, k.ethanol_titer, 2e-3, `${id} ethanol titer`);
    close(r.results.isobutanol_titer, k.isobutanol_titer, 2e-3, `${id} isobutanol titer`);
    assert.equal(r.results.n_spikes, k.n_spikes, `${id} spikes`);
  }
  const A = sc('A');
  const base = baselineInputs(A);
  const offset = base.feeding.target_conc - base.feeding.threshold_conc;
  const r = resolveInputs(A, { 'feeding.target_conc': base.feeding.target_conc + 40 });
  close(r.inputs.feeding.threshold_conc, base.feeding.target_conc + 40 - offset);
  // the charge: the target diluted by the yeast stream, whose share follows the yeast dose
  const dose = inoculumDilution(A, base.feeding.target_conc + 40);
  close(r.inputs.initial.s_glu, chargeGlucose(base, base.feeding.target_conc + 40, dose), 1e-12);
  close(r.inputs.initial.s_glu, (base.feeding.target_conc + 40) / (1 + (base.feeding.target_conc / base.initial.s_glu - 1) * dose), 1e-12);
  assert.ok(r.inputs.initial.s_glu < base.feeding.target_conc + 40);
  assert.equal(r.values['initial.s_glu'], r.inputs.initial.s_glu);
  // an edited threshold is kept, but never at or above the target
  const t = resolveInputs(A, { 'feeding.threshold_conc': base.feeding.target_conc + 10 });
  assert.ok(t.inputs.feeding.threshold_conc < t.inputs.feeding.target_conc);
  assert.equal(t.notes.length, 1);
  // the charge cannot be edited on its own
  assert.equal(resolveInputs(A, { 'initial.s_glu': 1 }).inputs.initial.s_glu, base.initial.s_glu);
});

test('resolveInputs: the spike threshold never goes under the minimum the kinetics accepts', () => {
  const A = sc('A');
  const c = controlByKey(A, 'feeding.threshold_conc');
  assert.equal(c.min, MIN_SPIKE_THRESHOLD, 'the slider and the typed value start at the minimum');
  assert.match(c.meaning, /cannot be zero/);
  for (const v of [0, 1e-9, MIN_SPIKE_THRESHOLD / 2]) {
    const r = resolveInputs(A, { 'feeding.threshold_conc': v });
    assert.equal(r.inputs.feeding.threshold_conc, MIN_SPIKE_THRESHOLD, `threshold ${v}`);
    assert.equal(r.values['feeding.threshold_conc'], MIN_SPIKE_THRESHOLD, 'the control shows what ran');
    assert.ok(r.notes.some((n) => /threshold/i.test(n)), 'and the page says that it was held');
    assert.equal(simulateBatch(r.inputs).status, 'ok');
  }
  // called directly, the kinetics refuses it instead of running silently
  const direct = simulateBatch({ ...baselineInputs(A), feeding: { ...baselineInputs(A).feeding, threshold_conc: 0 } });
  assert.equal(direct.status, 'invalid_input');
  const rep = statusReport(direct, resolveInputs(A, {}).values);
  assert.ok(rep.label && rep.text && rep.tone !== 'good');
});

test('resolveInputs: the inoculum follows the dilution of the charge, as in the flowsheet', () => {
  for (const id of ids) {
    const s = sc(id), base = baselineInputs(s);
    assert.equal(inoculumDilution(s, base.feeding.target_conc), 1, `${id}: no change at the plant's own target`);
    const r0 = resolveInputs(s, {});
    assert.equal(r0.inputs.initial.x, base.initial.x, `${id}: the plant batch is untouched`);
    assert.equal(r0.inoculum, 'follows');
    // yeast is dosed per kg of mash; a more dilute charge (lower target) has less mash per litre
    const lo = resolveInputs(s, { 'feeding.target_conc': base.feeding.target_conc * 0.5 });
    const hi = resolveInputs(s, { 'feeding.target_conc': base.feeding.target_conc * 1.4 });
    assert.ok(lo.inputs.initial.x < base.initial.x && hi.inputs.initial.x > base.initial.x, id);
    close(lo.inputs.initial.x, base.initial.x * inoculumDilution(s, base.feeding.target_conc * 0.5), 1e-12);
    assert.equal(lo.values['initial.x'], lo.inputs.initial.x, 'the control shows the density that ran');
    // x0 is proportional to (water + solids) / water of the charge
    const mash = s.streams[MASH_STREAM_ID];
    const solids = (mash.F_mass - mash.comp.Water) / mash.comp.Water;
    close(inoculumDilution(s, base.feeding.target_conc * 0.5), (1 + solids / 2) / (1 + solids), 1e-12);
    // a density set by hand is kept as typed
    const set = resolveInputs(s, { 'feeding.target_conc': base.feeding.target_conc * 0.5, 'initial.x': 0.02 });
    assert.equal(set.inputs.initial.x, 0.02);
    assert.equal(set.inoculum, 'set');
  }
  assert.equal(inoculumDilution({ streams: {} }, 100), null, 'no mash stream: no coupling');
  assert.equal(inoculumDilution(sc('A'), null), null);
});

test('input ranges: values stay inside them; every range end and every preset beyond one has a RoadRunner reference run', () => {
  // the range of a control is fixed: a scenario value outside the textbook range extends it
  // exactly to that value, nothing else does (src/lab/controls.js clamps typed values to it)
  for (const id of ids) {
    for (const c of buildControls(sc(id))) {
      if (c.readOnly || c.base === null) continue;
      assert.ok(c.min <= c.base && c.base <= c.max, `${id} ${c.key}: ${c.min} <= ${c.base} <= ${c.max}`);
      const meta = c.block === 'parameters' ? PARAMETERS.find((p) => p.id === c.id) : null;
      if (meta && c.scale === meta.scale && c.base >= meta.min && c.base <= meta.max) {
        assert.deepEqual([c.min, c.max], [meta.min, meta.max], `${id} ${c.key} keeps the documented range`);
      }
      assert.deepEqual(rangeFor(c, c.base), { min: c.min, max: c.max });
    }
  }
  // an edit carried to a scenario with a narrower range arrives at that range's end
  let carried = 0;
  for (const from of ids) for (const to of ids) {
    if (from === to) continue;
    const there = new Map(buildControls(sc(to)).map((c) => [c.key, c]));
    for (const c of buildControls(sc(from))) {
      const d = there.get(c.key);
      if (!d || c.readOnly || !(c.max > d.max)) continue;
      const moved = carryEdits({ [c.key]: c.max }, sc(to));
      const v = resolveInputs(sc(to), moved).values[c.key];
      assert.ok(v <= d.max && v >= d.min, `${c.key} from ${from} to ${to}: ${v} is inside ${d.min} to ${d.max}`);
      carried += 1;
    }
  }
  assert.ok(carried > 0, 'some ranges differ between scenarios');
  // a preset that goes beyond a range (guided experiments, corners of the plant map) is a case of its own
  const presets = presetCases(raw);
  assert.ok(presets.some((c) => c.group === 'experiment'));
  for (const c of presets.filter((k) => k.group === 'experiment')) assert.ok(outsideRanges(sc(c.scenario), c.patch).length > 0, c.id);
  for (const id of ids) for (const ex of EXPERIMENTS) {
    const env = { scenario: sc(id), base: baselineInputs(sc(id)), baseRun: baseRun(id), plantData: raw };
    if (!ex.applies(env)) continue;
    const refRun = runWith(id, ex.reference(env));
    for (const [run, edits] of Object.entries({ reference: ex.reference(env), test: ex.test({ ...env, refRun }), ...(ex.also ? { also: ex.also({ ...env, refRun }) } : {}) })) {
      const covered = presets.some((c) => c.scenario === id && c.group === 'experiment' && c.id.endsWith(`_${run}`) && JSON.stringify(c.patch) === JSON.stringify(applyPatch(sc(id), {}, edits)));
      assert.ok(covered || outsideRanges(sc(id), edits).length === 0, `${id} ${ex.id} ${run}: outside a range and not in the audit`);
    }
  }
  const audit = loadReference('kinetics_range_audit.json');
  assert.ok(audit, 'data/kinetics_range_audit.json is missing');
  const byId = new Map(audit.cases.map((c) => [c.id, c]));
  assert.ok(rangeCases(raw).length >= 150, `${rangeCases(raw).length} range ends`);
  for (const w of auditCases(raw)) {
    const c = byId.get(w.id);
    assert.ok(c, `no RoadRunner run for ${w.id} (${JSON.stringify(w.patch)}): re-run tests/make_range_audit_cases.mjs and make_kinetics_reference.py --audit, or narrow the range`);
    assert.deepEqual(c.patch, w.patch, `${w.id}: the audited value is today's range end`);
    // the batch RoadRunner ran is the batch the lab runs at that end
    for (const k of new Set([...Object.keys(c.inputs.parameters), ...Object.keys(w.parameters)])) {
      close(c.inputs.parameters[k] ?? DEFAULT_PARAMETERS[k], w.parameters[k] ?? DEFAULT_PARAMETERS[k], 1e-9, `${w.id} parameter ${k}`);
    }
    for (const group of ['feeding', 'aeration', 'initial']) for (const [k, v] of Object.entries(w[group])) {
      if (typeof v === 'number') close(c.inputs[group][k], v, 1e-9, `${w.id} ${group}.${k}`);
      else assert.equal(c.inputs[group][k] ?? null, v ?? null, `${w.id} ${group}.${k}`);
    }
  }
});

test('sliders: positions map back to values, snapped to the step; ranges widen for out-of-range values', () => {
  for (const c of buildControls(sc('A'))) {
    if (c.base === null) continue;
    const range = rangeFor(c, c.base);
    const back = fromSlider(c, toSlider(c, c.base, range), range);
    const tol = c.scale === 'log' ? 0.02 * Math.abs(c.base) + 1e-12 : Math.max(c.step ?? 0, (range.max - range.min) / 1000) + 1e-9;
    assert.ok(Math.abs(back - c.base) <= tol, `${c.key}: ${c.base} -> ${back}`);
    assert.ok(decimalsOf(c, c.base) >= 0);
    assert.equal(toSlider(c, range.min, range), 0);
    assert.equal(toSlider(c, range.max, range), 1000);
  }
  const cap = controlByKey(sc('A'), 'feeding.max_n_spikes');
  assert.ok(Number.isInteger(fromSlider(cap, 333)), 'integer control snaps to integers');
  assert.deepEqual(rangeFor(cap, cap.max + 30), { min: cap.min, max: cap.max + 30 });
});

test('levers: patches scale the members; state reads them back; reset removes them', () => {
  const B = sc('B');
  for (const lever of LEVERS) {
    const c = leverControl(lever, B);
    assert.ok(c.label && c.meaning && c.max > c.min, lever.id);
    const st0 = leverState(lever, B, {});
    assert.equal(st0.modified, false);
    if (st0.disabled) continue;
    const v = lever.type === 'multiplier' ? 0.5 : (st0.base || 1) * 0.5 + 0.1;
    const edits = applyPatch(B, {}, leverPatch(lever, B, v));
    const st = leverState(lever, B, edits);
    close(st.value, v, 1e-9, lever.id);
    assert.equal(st.modified, true);
    assert.equal(st.mixed, false);
    assert.deepEqual(applyPatch(B, edits, leverReset(lever)), {});
  }
  // multiplier: every member scaled from ITS baseline
  const g = LEVER_BY_ID.glycolysis;
  const patch = leverPatch(g, B, 2);
  for (const id of g.members) {
    const b = baseValue(B, `parameters.${id}`);
    if (b > 0) close(patch[`parameters.${id}`], 2 * b);
  }
  // editing one member alone makes the lever "mixed"
  const one = setEdit(B, {}, 'parameters.k_1h', baseValue(B, 'parameters.k_1h') * 3);
  assert.equal(leverState(g, B, one).mixed, true);
});

// --------------------------------------------------------------- analysis
test('theoretical yields: stoichiometry and the model chain agree', () => {
  close(THEORY.ethanol.value, 2 * 46.069 / 180.156, 1e-4);
  close(THEORY.isobutanol.value, 74.123 / 180.156, 1e-4);
  close(THEORY.ethanol.model, THEORY.ethanol.value, 2e-3);
  close(THEORY.isobutanol.model, THEORY.isobutanol.value, 2e-3);
  for (const id of ids) {
    for (const row of productRows(baseRun(id).results, baseRun(id).results)) {
      assert.ok(row.ofTheory === null || (row.ofTheory >= 0 && row.ofTheory <= 1.0), `${id} ${row.id} ${row.ofTheory}`);
      assert.equal(row.titer, row.titerBase);
    }
  }
});

test('status in plain words for every outcome', () => {
  const ok = statusReport(baseRun('A'), resolveInputs(sc('A'), {}).values);
  assert.equal(ok.tone, 'good');
  for (const status of ['stalled', 'volume_ratio_exceeded', 'mass_balance_error', 'invalid_input', 'max_steps', 'integration_failed', undefined]) {
    const rep = statusReport({ status, message: '', results: {} });
    assert.ok(rep.label && rep.text, String(status));
    assert.ok(['warn', 'bad'].includes(rep.tone));
    if (status) assert.ok(rep.advice.length >= 1, `${status} tells what to change`);
  }
  // a real overfilled run
  const A = sc('A'), b = baselineInputs(A);
  const over = runWith('A', { 'feeding.spike_conc': b.feeding.target_conc * 1.05, 'feeding.max_n_spikes': 30 });
  assert.equal(over.status, 'volume_ratio_exceeded');
  assert.equal(statusReport(over).tone, 'bad');
});

test('fluxes: cumulative r1 equals the glucose that left through glycolysis; regulation fractions in [0, 1]', () => {
  for (const id of ids) {
    const run = baseRun(id);
    const cum = cumulativeFluxes(run);
    const tau = harvestTime(run);
    for (const rid of FLUX_REACTIONS) assert.ok(cum[rid] >= -1e-9 && Number.isFinite(cum[rid]), `${id} ${rid}`);
    // glucose balance per litre of initial charge: fed - left = r1 + r7 (growth on glucose) + r9
    const fed = run.results.glucose_fed, left = valueAt(run, 'glucose', tau) * valueAt(run, 'volume', tau);
    const used = fed - left;
    assert.ok(cum.r1 <= used * 1.01 + 1e-6, `${id}: r1 ${cum.r1} cannot exceed the glucose used ${used}`);
    assert.ok(cum.r1 > 0.6 * used, `${id}: glycolysis carries most of the glucose (${cum.r1} of ${used})`);
    assert.ok(peakFlux(run) > 0);
    const f = fluxesAt(run, tau / 2);
    assert.equal(Object.keys(f).length, FLUX_REACTIONS.length);
    const reg = regulationAt(run, tau);
    for (const rid of ['r1', 'r4', 'r6', 'r7', 'r17']) {
      const inh = reg[rid].inhibition;
      assert.ok(inh.total >= 0 && inh.total <= 1, `${id} ${rid} ${inh.total}`);
      for (const k of ['ethanol', 'acetate', 'isobutanol']) assert.ok(inh[k] >= 0 && inh[k] <= inh.total + 1e-12);
    }
    for (const rid of ['r2', 'r5', 'r8']) assert.ok(reg[rid].repression >= 0 && reg[rid].repression <= 1 && reg[rid].oxygen >= 0 && reg[rid].oxygen <= 1);
    assert.ok(reg.death >= 1);
  }
});

test('pathway data: the topology of the paper figure, every flux reaction drawn once', () => {
  const ids13 = PATHWAY.edges.map((e) => e.id).sort();
  assert.deepEqual(ids13, [...FLUX_REACTIONS].sort());
  const nodeIds = new Set(PATHWAY.nodes.map((n) => n.id));
  for (const e of PATHWAY.edges) assert.ok(nodeIds.has(e.from) && nodeIds.has(e.to), e.id);
  const by = Object.fromEntries(PATHWAY.edges.map((e) => [e.id, e]));
  assert.deepEqual([by.r1.from, by.r1.to, by.r3.from, by.r3.to, by.r6.to], ['glu', 'pyr', 'pyr', 'ald', 'eth']);
  assert.deepEqual([by.r13.from, by.r14.to, by.r15.to, by.r16.to, by.r17.to], ['pyr', 'dhi', 'kiv', 'iald', 'ibo']);
  const geo = pathwayGeometry();
  assert.equal(geo.edges.length, PATHWAY.edges.length);
  for (const e of geo.edges) assert.ok(e.len > 0 && Number.isFinite(e.x1 + e.y1 + e.x2 + e.y2), e.id);
  for (const n of geo.nodes) assert.ok(n.x >= 0 && n.x <= geo.width && n.y >= 0 && n.y <= geo.height, n.id);
});

// ------------------------------------------------------------------ plant
test('battery sizing reproduces the exported V406 design of every scenario', () => {
  for (const id of ids) {
    const exported = exportedBattery(data.unitState('V406', id));
    assert.ok(exported, `${id} has a V406 design`);
    const size = sizeBattery(exported);
    assert.equal(size.N, exported.N, `${id} number of reactors`);
    close(size.reactor_volume, exported.reactor_volume, 1e-5, `${id} reactor volume`);
    close(size.batch_time, exported.batch_time, 1e-5, `${id} batch time`);
    close(size.loading_time, exported.loading_time, 1e-5, `${id} loading time`);
    assert.ok(size.reactor_volume <= exported.V_max * (1 + 1e-9), `${id} under the volume cap`);
    // the student's unchanged batch gives the exported design back (tau from the live model)
    const run = baseRun(id);
    const glucose = glucoseThroughput(sc(id), data.unit('V406'));
    assert.ok(glucose > 1000, `${id} glucose to V406`);
    const est = estimateBattery({ exported, baseResults: run.results, results: run.results, glucose });
    close(est.flow_scale, 1, 1e-12);
    assert.equal(est.N, exported.N, `${id} N from the live batch`);
    close(est.reactor_volume, exported.reactor_volume, 5e-3, `${id} volume from the live batch`);
    // sugar loading = titer / yield
    const r = run.results;
    close(sugarLoading(r), (r.ethanol_titer + r.isobutanol_titer) / (r.ethanol_yield + r.isobutanol_yield), 1e-6, `${id} loading`);
    close(est.ethanol_made, glucose * r.ethanol_yield, 1e-12);
  }
  // Full flowsheet runs of the simulation-fidelity review (its exp_A.json, exp_TRY.json): broth
  // flow, number of fermentors and vessel volume at feeding strategies away from the baseline.
  // The lab's estimate (its own batch + the water the charge needs) gives the same number of
  // fermentors and the vessel volume within 1 % (4.1 % where a third of the sugar is left).
  const LIVE = {
    A: [[100, 0, 418.7, 4, 2831, 15.26], [250, 5, 185.0, 5, 3696, 68.95], [330, 16, 143.1, 4, 3559, 64.14], [235, 16, 189.6, 5, 2954, 53.09],
      [190, 8, 207.6, 4, 2697, 32.07], [226, 16, 190.3, 4, 3759, 50.33], [245, 0, 191.0, 4, 3627, 48.29]],
    opt_PI_TRY_informed: [[160, 5, 239.1, 3, 3446, 22.94], [200, 1, 218.6, 4, 2908, 32.91], [187, 3, 226.9, 4, 2715, 29.31],
      [175, 8, 229.0, 4, 2557, 27.15], [210, 0, 213.6, 4, 2813, 32.55]],
  };
  for (const [id, points] of Object.entries(LIVE)) {
    const exported = exportedBattery(data.unitState('V406', id));
    const glucose = glucoseThroughput(sc(id), data.unit('V406'));
    for (const [target, cap, F, N, V, tau] of points) {
      const run = runWith(id, applyPatch(sc(id), {}, { 'feeding.target_conc': target, 'feeding.max_n_spikes': cap }));
      const est = estimateBattery({ exported, baseResults: baseRun(id).results, results: run.results, glucose });
      const where = `${id} (${target}, ${cap})`;
      assert.ok(Math.abs(run.results.tau - tau) <= 0.13, `${where}: batch time ${run.results.tau} vs ${tau} h in the flowsheet`);
      assert.equal(est.N, N, `${where}: number of fermentors`);
      const loose = target === 330 ? 0.05 : 0.01;
      close(est.F_vol, F, loose, `${where}: broth flow`);
      close(est.reactor_volume, V, loose, `${where}: vessel volume`);
      assert.equal(est.sameAsBaseline, false);
    }
  }
  // without the glucose throughput the flow falls back to the ratio of the sugar loadings
  const rA = runWith('A', { 'feeding.target_conc': 100, 'feeding.max_n_spikes': 0 });
  const fallback = estimateBattery({ exported: exportedBattery(data.unitState('V406', 'A')), baseResults: baseRun('A').results, results: rA.results });
  close(fallback.flow_scale, sugarLoading(baseRun('A').results) / sugarLoading(rA.results), 1e-12);
  assert.equal(sizeBattery({ F_vol: 0, tau: 10 }), null);
  // a longer batch needs more or larger vessels; N is the ceiling of the continuous count
  const s1 = sizeBattery({ F_vol: 500, tau: 30 }), s2 = sizeBattery({ F_vol: 500, tau: 90 });
  assert.equal(s1.N, Math.ceil(s1.N_continuous));
  assert.ok(s2.N * s2.reactor_volume > s1.N * s1.reactor_volume);
  close(s1.working_volume * s1.N, s1.total_working_volume);
});

// ------------------------------------------- a batch time that is not well defined
// Full flowsheet runs of scenario A as a plain batch (spike cap 0), made by the
// simulation-fidelity review (its r2_pts2_A.json, r2_pts3_A.json): glucose target, glucose of
// the charge in the flowsheet (g/L), its batch time (h), its fermentors and their size (m³).
const PLAIN_A = [
  [350, 349.96062813362903, 107.62762762762763, 6, 3370.6526906410845],
  [345, 344.96060429423625, 108.10810810810811, 6, 3430.7237627521],
  [342, 341.9612273799371, 109.30930930930931, 6, 3496.006772813355],
  [340.3, 340.26156314406137, 66.66666666666667, 4, 3629.8494280401246],
  [340, 339.961619721793, 110.3903903903904, 6, 3548.914746936073],
  [338, 337.9619962807279, 111.47147147147147, 6, 3602.4198335137708],
  [337, 336.9621792494725, 112.1921921921922, 6, 3635.085676553441],
  [336, 335.9623590105506, 112.91291291291292, 6, 3667.9362065423284],
  [335, 334.96253577050766, 113.75375375375376, 6, 3704.7847967610237],
  [333, 332.9628810778896, 115.7957957957958, 7, 3158.8419327633883],
  [325, 324.9642802386097, 63.42342342342342, 4, 3611.467596106682],
  [320, 319.9649928865335, 63.54354354354354, 4, 3670.633216791952],
  [310, 309.9663201162391, 63.54354354354354, 4, 3780.9439946900766],
  [270, 269.97144901785606, 64.62462462462463, 5, 3280.4369973744997],
];
const plainA = (target) => {
  const r = resolveInputs(sc('A'), applyPatch(sc('A'), {}, { 'feeding.target_conc': target, 'feeding.max_n_spikes': 0 }));
  return { ...r, run: simulateBatch(r.inputs) };
};

test('the charge of a changed batch is the flowsheet\'s charge to 0.001 g/L', (t) => {
  const base = baselineInputs(sc('A'));
  let worst = 0, worstFixed = 0;
  for (const [target, charge] of PLAIN_A) {
    const lab = plainA(target).inputs.initial.s_glu;
    worst = Math.max(worst, Math.abs(lab - charge));
    assert.ok(Math.abs(lab - charge) < 1e-3, `target ${target}: charge ${lab} g/L here, ${charge} g/L in the flowsheet`);
    // a fixed dilution (the charge as a constant fraction of the target) is several times further off
    worstFixed = Math.max(worstFixed, Math.abs(target * base.initial.s_glu / base.feeding.target_conc - charge));
  }
  assert.ok(worstFixed > 4 * worst, `${worstFixed} against ${worst}`);
  t.diagnostic(`${PLAIN_A.length} flowsheet charges: worst difference ${worst.toExponential(2)} g/L (${worstFixed.toExponential(2)} g/L with a fixed dilution)`);
  // no mash stream to read the yeast dose from: the plant's own dilution
  close(chargeGlucose(base, 300), 300 * base.initial.s_glu / base.feeding.target_conc, 1e-12);
  assert.equal(chargeGlucose(base, base.feeding.target_conc), base.initial.s_glu, 'the plant batch, to the last bit');
  assert.equal(chargeGlucose({}, 300), 300);
});

test('batch time: a stalled batch that levels off on a rounding boundary is reported as not well defined', (t) => {
  const step = 120 / 999;                      // one output row of scenario A, h
  const seen = [];
  // (a) scenario A as a plain batch at whole-number targets: about 250.5 g/L is consumed, so the
  // residual sits at x.50 g/L and the harvest rule (glucose rounded to whole g/L) has two answers
  for (const target of [335, 340, 345, 350]) {
    const { run, values } = plainA(target);
    assert.equal(run.status, 'ok');
    assert.ok(run.results.glucose_residual > 50, 'sugar is left');
    const hv = harvestReport(run);
    assert.equal(hv.ill, true, `target ${target}: the batch time is not well defined`);
    assert.equal(hv.candidates.length, 2, `target ${target}: ${hv.text}`);
    assert.ok(Math.abs(hv.level - hv.boundary) < 0.01, `levels off at ${hv.level}, boundary ${hv.boundary}`);
    assert.ok(hv.low.tau < 70 && hv.high.tau > 100 && hv.span > 30, `${hv.low.tau} to ${hv.high.tau} h`);
    assert.equal(hv.tau, run.results.tau);
    assert.ok(hv.candidates.some((c) => c.own.tau === run.results.tau), 'one candidate holds this run\'s harvest');
    // the flowsheet's own harvest is one of the candidates the lab shows
    const flowsheet = PLAIN_A.find((p) => p[0] === target)[2];
    assert.ok(hv.candidates.some((c) => flowsheet >= c.from - step && flowsheet <= c.to + step), `target ${target}: flowsheet ${flowsheet} h is not among ${hv.text}`);
    // productivity = titer / batch time: a range; titer and yield hardly move (the batch has stalled)
    const p = hv.range('ethanol_productivity');
    assert.ok(p[1] / p[0] > 1.5, `productivity ${p}`);
    close(p[1], hv.low.ethanol_titer / hv.low.tau, 1e-12);
    const titer = hv.range('ethanol_titer');
    assert.ok(titer[1] - titer[0] < 0.5, `titer ${titer}`);
    assert.deepEqual(hv.range('tau'), [hv.low.tau, hv.high.tau]);
    // what the page says
    const text = harvestExplanation(hv);
    assert.match(text, /^The batch time is not well defined: [\d.]+ h or \d+–\d+ h\. /);
    assert.match(text, /rounded to whole g\/L, stops falling/);
    assert.match(text, /rounding boundary \(\d+\.5 g\/L\)/);
    assert.match(text, /fifth digit of the charge/);
    assert.ok(text.includes(`This run gives ${run.results.tau.toFixed(1)} h`));
    const rep = statusReport(run, values);
    assert.equal(rep.label, 'Sugar left at harvest');
    assert.equal(rep.harvest, text);
    // the exports say it too
    const comments = runComments({ scenario: sc('A'), edits: { 'feeding.target_conc': target }, run });
    assert.ok(comments.some((c) => /^tau is not well defined \(/.test(c)), comments.join('\n'));
    const doc = JSON.parse(inputsJSON({ scenario: sc('A'), edits: {}, inputs: run.inputs, run }));
    assert.equal(doc.outcome.batch_time.well_defined, false);
    assert.equal(doc.outcome.batch_time.candidates_h.length, 2);
    // the battery estimate at the two ends: different numbers of fermentors, the flowsheet's in between
    const exported = exportedBattery(data.unitState('V406', 'A'));
    const glucose = glucoseThroughput(sc('A'), data.unit('V406'));
    const size = (results) => estimateBattery({ exported, baseResults: baseRun('A').results, results, glucose });
    const lo = size(hv.low), hi = size(hv.high), N = PLAIN_A.find((p) => p[0] === target)[3];
    assert.ok(lo.N < hi.N && N >= lo.N && N <= hi.N, `target ${target}: ${lo.N} to ${hi.N} fermentors estimated, ${N} in the flowsheet`);
    seen.push(`${target}: ${hv.text} (flowsheet ${flowsheet.toFixed(1)} h, ${N} fermentors; estimate ${lo.N} to ${hi.N})`);
  }
  t.diagnostic(seen.join('; '));
  // (b) every flowsheet run of the review: where the lab calls the batch time well defined it is
  // the flowsheet's, to one output row; where it does not, the flowsheet's is among its candidates
  let ill = 0;
  for (const [target, , tau] of PLAIN_A) {
    const { run } = plainA(target);
    const hv = harvestReport(run);
    if (hv.ill) {
      ill += 1;
      assert.ok(hv.candidates.some((c) => tau >= c.from - step && tau <= c.to + step), `target ${target}: flowsheet ${tau} h, lab ${hv.text}`);
    } else assert.ok(Math.abs(run.results.tau - tau) <= step + 0.01, `target ${target}: ${run.results.tau} h here, ${tau} h in the flowsheet`);
  }
  assert.ok(ill >= 8 && ill < PLAIN_A.length, `${ill} of ${PLAIN_A.length} not well defined`);
  // (c) controls. A target off the whole numbers: the residual is off the boundary, one harvest
  const off = plainA(340.3);
  const hvOff = harvestReport(off.run);
  assert.equal(hvOff.ill, false);
  assert.ok(off.run.results.glucose_residual > 50 && Math.abs(hvOff.level - hvOff.boundary) > 0.005);
  assert.equal(harvestExplanation(hvOff), '');
  assert.ok(!statusReport(off.run, off.values).harvest);
  assert.ok(!runComments({ scenario: sc('A'), edits: {}, run: off.run }).some((c) => /not well defined/.test(c)));
  assert.equal(JSON.parse(inputsJSON({ scenario: sc('A'), edits: {}, inputs: off.run.inputs, run: off.run })).outcome.batch_time, undefined);
  // the flagship stalls too at a high target, but sharply: its batch time is well defined
  const F = 'opt_PI_TRY_informed';
  for (const [target, cap] of [[300, 0], [300, 2], [400, 0]]) {
    const run = runWith(F, applyPatch(sc(F), {}, { 'feeding.target_conc': target, 'feeding.max_n_spikes': cap }));
    assert.ok(run.results.glucose_residual > 50, `${F} (${target}, ${cap}) stalls`);
    const hv = harvestReport(run);
    assert.equal(hv.ill, false, `${F} (${target}, ${cap}): ${hv.text}`);
    assert.ok(hv.span < 0.05 * run.results.tau);
  }
  // the plant's own batch of every scenario is well defined, and not reported otherwise
  for (const id of ids) {
    const hv = harvestReport(baseRun(id));
    assert.equal(hv.ill, false, `${id}: ${hv.text}`);
    assert.ok(!statusReport(baseRun(id), resolveInputs(sc(id), {}).values).harvest, id);
    // the results at the harvest row, recomputed from the series, are the run's results
    const again = resultsAtRow(baseRun(id), baseRun(id).results.tau_index);
    for (const [k, v] of Object.entries(again)) close(v, baseRun(id).results[k], 1e-9, `${id} ${k}`);
  }
  // no harvest, no report
  assert.equal(harvestReport(null), null);
  assert.equal(harvestReport({ status: 'invalid_input' }), null);
  assert.equal(harvestConditioning({}), null);
});

test('simulated plants: the lab\'s batch time is the node\'s unless it is not well defined; the fermentors shown are the node\'s', (t) => {
  const surfaces = raw.feeding_surface ?? {};
  const flagged = {}, countOff = {};
  let nodes = 0;
  for (const [id, surface] of Object.entries(surfaces)) {
    const exported = exportedBattery(data.unitState('V406', id));
    const glucose = glucoseThroughput(sc(id), data.unit('V406'));
    const T = surface.axes.target_conc, C = surface.axes.max_n_spikes;
    flagged[id] = []; countOff[id] = [];
    let worstTau = 0, worstFlowDone = 0, worstFlowLeft = 0;
    T.forEach((target, i) => C.forEach((cap, j) => {
      if (!pointOk(surface, i, j)) return;
      nodes += 1;
      const v = nodeValues(surface, i, j), where = `${id} (${target}, ${cap})`;
      const run = runWith(id, applyPatch(sc(id), {}, { 'feeding.target_conc': target, 'feeding.max_n_spikes': cap }));
      const step = run.t[1] - run.t[0];
      assert.equal(run.results.n_spikes, v.n_spikes, `${where}: spikes fired`);
      const hv = harvestReport(run);
      if (hv.ill) {
        // flagged on the page ("not well defined"): the node's batch time is one of the candidates
        flagged[id].push(`${target},${cap}`);
        assert.ok(hv.candidates.some((c) => v.tau >= c.from - step && v.tau <= c.to + step), `${where}: node ${v.tau} h, lab ${hv.text}`);
      } else {
        worstTau = Math.max(worstTau, Math.abs(run.results.tau - v.tau));
        assert.ok(Math.abs(run.results.tau - v.tau) <= step + 0.01, `${where}: batch time ${run.results.tau} h here, ${v.tau} h in the flowsheet`);
      }
      // what the Plant tab prints at a node: the node's fermentors, size and batch time, and the
      // broth flow the sizing rule gives back from them
      const sim = nodeBattery(exported, v);
      assert.deepEqual([sim.N, sim.reactor_volume, sim.tau], [v.number_of_reactors, v.reactor_volume, v.tau]);
      const forward = sizeBattery({ ...exported, F_vol: sim.F_vol, tau: sim.tau });
      assert.equal(forward.N, sim.N, `${where}: BioSTEAM's sizing rule returns the node's count from the recovered flow`);
      close(forward.reactor_volume, sim.reactor_volume, 1e-9, where);
      close(sim.batch_time, sim.tau + exported.tau_0 + sim.loading_time, 1e-12);
      // the lab's estimate, which is NOT shown at a node: its count is one off at a few
      const est = estimateBattery({ exported, baseResults: baseRun(id).results, results: run.results, glucose });
      if (est.N !== sim.N) { countOff[id].push(`${target},${cap}`); assert.equal(Math.abs(est.N - sim.N), 1, where); }
      if (!hv.ill) {
        const off = Math.abs(est.F_vol / sim.F_vol - 1);
        if (run.results.glucose_residual < 1) worstFlowDone = Math.max(worstFlowDone, off); else worstFlowLeft = Math.max(worstFlowLeft, off);
      }
    }));
    // the claims of the estimate's note in the Plant tab
    assert.ok(worstFlowDone < 0.01, `${id}: broth flow ${worstFlowDone} off where the sugar is used up`);
    assert.ok(worstFlowLeft < 0.08, `${id}: broth flow ${worstFlowLeft} off where sugar is left`);
    t.diagnostic(`${id}: batch time within ${worstTau.toFixed(3)} h of the node at every well-defined node; not well defined at ${flagged[id].length} (${flagged[id].join('; ')}); `
      + `estimated fermentor count one off at ${countOff[id].length} (${countOff[id].join('; ')}); broth flow within ${(100 * worstFlowDone).toFixed(2)} % (sugar used up), ${(100 * worstFlowLeft).toFixed(1)} % (sugar left)`);
  }
  if (surfaces.A && surfaces.opt_PI_TRY_informed && nodes === 465) {
    // the shipped grid: three stalled plain batches of A are flagged, none of the flagship
    assert.deepEqual(flagged, { A: ['330,0', '360,0', '400,0'], opt_PI_TRY_informed: [] });
    assert.equal(countOff.A.length + countOff.opt_PI_TRY_informed.length, 10);
    assert.ok(countOff.opt_PI_TRY_informed.includes('260,1'));
  }
  // the reviewer's plain batch at 350 g/L: 6 fermentors of 3,370.65 m³ at 107.63 h
  const exported = exportedBattery(data.unitState('V406', 'A'));
  const sim = nodeBattery(exported, { number_of_reactors: 6, reactor_volume: 3370.6526906410845, tau: 107.62762762762763 });
  close(sim.F_vol, 3370.6526906410845 * exported.V_wf * 5 / (107.62762762762763 + exported.tau_0), 1e-12);
  close(sim.loading_time, (107.62762762762763 + exported.tau_0) / 5, 1e-12);
  // the plant's own node gives the exported design back
  for (const [id, surface] of Object.entries(surfaces)) {
    const e = exportedBattery(data.unitState('V406', id));
    const own = nodeBattery(e, surface.baseline_point.metrics);
    if (!own) continue;
    assert.equal(own.N, e.N);
    close(own.F_vol, e.F_vol, 2e-3, `${id}: flow recovered from the plant's own node`);
    close(own.loading_time, e.loading_time, 2e-3);
  }
  assert.equal(nodeBattery(exported, {}), null);
  assert.equal(nodeBattery(exported, { number_of_reactors: 1, reactor_volume: 3000, tau: 60 }), null);
  assert.equal(nodeBattery(null, { number_of_reactors: 5, reactor_volume: 3000, tau: 60 }), null);
});

// A small hand-made surface with the features of the real ones: the batch absorbs fewer spikes
// at high targets (so the cap stops binding), and a cost that steps with the spikes fired.
function toySurface() {
  const T = [50, 100, 200, 300], C = [0, 2, 6];
  const absorbs = { 50: 9, 100: 9, 200: 3, 300: 1 };
  const fired = (t, c) => Math.min(c, absorbs[t]);
  const cost = (t, c) => 3 + 0.01 * t - 0.2 * fired(t, c);
  const grid = (g) => T.map((t) => C.map((c) => g(t, c)));
  return {
    axes: { target_conc: T, max_n_spikes: C },
    status: grid(() => 'ok'),
    units: { MPSP_ethanol: '$/kg', n_spikes: '-', tau: 'h', TCI: '$', number_of_reactors: '-' },
    metrics: { MPSP_ethanol: grid(cost), n_spikes: grid(fired), tau: grid((t) => t / 5), TCI: grid((t) => 1e6 * Math.round(t)) },
    baseline_point: { target_conc: 100, max_n_spikes: 2, index: [1, 1], metrics: { MPSP_ethanol: cost(100, 2), n_spikes: 2, TCI: 1e8, tau: 20 } },
  };
}

test('feeding surface: nodes are returned exactly; nothing is blended across a step or along the cap axis', () => {
  const surface = toySurface();
  const { discrete, continuous } = surfaceFields(surface);
  assert.deepEqual(discrete, ['n_spikes'], 'whole-number counts are discrete; TCI (whole dollars) is not');
  assert.ok(continuous.includes('MPSP_ethanol') && continuous.includes('TCI') && continuous.includes('tau'));

  // a node
  const node = surfaceLookup(surface, 100, 2);
  assert.equal(node.kind, 'node');
  assert.equal(node.exact, true);
  assert.deepEqual(node.nodes[0].values, nodeValues(surface, 1, 1));
  assert.equal(node.blended, null);

  // between two targets with the same spikes fired: both nodes, and a blend with its bracket
  const smooth = surfaceLookup(surface, 60, 2);
  assert.equal(smooth.kind, 'between');
  assert.equal(smooth.exact, false);
  assert.equal(smooth.smooth, true);
  assert.deepEqual(smooth.nodes.map((n) => [n.i, n.j]), [[0, 1], [1, 1]]);
  const b = smooth.blended.MPSP_ethanol;
  close(b.value, 0.8 * surface.metrics.MPSP_ethanol[0][1] + 0.2 * surface.metrics.MPSP_ethanol[1][1], 1e-12);
  assert.ok(b.min <= b.value && b.value <= b.max);
  assert.deepEqual(Object.keys(b).sort(), ['max', 'min', 'value'], 'a blend carries a bracket and no verdict');
  for (const name of BATCH_METRICS) assert.ok(!(name in smooth.blended), `${name} is never read from the surface`);
  assert.ok(!('n_spikes' in smooth.blended), 'a discrete field is never blended');

  // between two targets whose batches fire different numbers of spikes: no blend
  const step = surfaceLookup(surface, 150, 6);
  assert.equal(step.kind, 'between');
  assert.equal(step.smooth, false);
  assert.equal(step.blended, null);
  assert.deepEqual(step.differences, [{ name: 'n_spikes', a: 6, b: 3 }]);
  // the lab's own batch fires another number of spikes than both nodes: no blend either
  assert.equal(surfaceLookup(surface, 60, 2, { fired: 1 }).blended, null);
  assert.ok(surfaceLookup(surface, 60, 2, { fired: 2 }).blended);

  // the cap axis: exact column, or the same plant because the cap does not bind, or the nearest cap
  assert.deepEqual(capColumn(surface, 2, 6), { j: 2, mode: 'exact', cap: 6, fired: 3 });
  assert.deepEqual(capColumn(surface, 2, 4), { j: 2, mode: 'equivalent', cap: 6, fired: 3 }, 'cap 4 >= 3 spikes fired: the plant of cap 6');
  assert.deepEqual(capColumn(surface, 2, 40), { j: 2, mode: 'equivalent', cap: 6, fired: 3 }, 'a cap above the grid that does not bind');
  assert.equal(capColumn(surface, 0, 4).mode, 'nearest', 'at 50 g/L the batch would fire 4 spikes: not simulated');
  assert.equal(capColumn(surface, 0, 40).mode, 'nearest');
  assert.equal(capColumn(surface, 3, 1).mode, 'equivalent', 'cap 1 = the one spike the batch fires under cap 2');
  const eq = surfaceLookup(surface, 200, 4);
  assert.equal(eq.kind, 'node');
  assert.deepEqual(eq.nodes[0].values, nodeValues(surface, 2, 2));
  const near = surfaceLookup(surface, 50, 4);
  assert.equal(near.kind, 'nearest');
  assert.equal(near.exact, false);
  assert.equal(near.blended, null);
  const near2 = surfaceLookup(surface, 60, 4);
  assert.equal(near2.kind, 'nearest');
  assert.equal(near2.blended, null);
  assert.equal(near2.nodes.length, 2);
  assert.equal(near2.nodes[0].j, near2.nodes[1].j, 'both targets at the same nearest cap');

  // outside, missing, other discrete fields
  assert.equal(surfaceLookup(surface, 20, 2).reason, 'target_outside');
  assert.equal(surfaceLookup(surface, 301, 2).reason, 'target_outside');
  surface.status[1][1] = 'failed';
  assert.equal(pointOk(surface, 1, 1), false);
  assert.equal(surfaceLookup(surface, 60, 2).kind, 'nearest', 'the failed node is not used: the nearest converged cap is');
  assert.equal(surfaceLookup(surface, 250, 2).ok, true, 'points away from the failed one still work');
  assert.deepEqual(metricRange(surface, 'MPSP_ethanol').n, 11);
  // any integer, boolean or array-valued node field is discrete, wherever it sits
  const more = toySurface();
  more.metrics.number_of_reactors = more.axes.target_conc.map((t) => more.axes.max_n_spikes.map(() => (t < 100 ? 4 : 5)));
  more.bypassed_units = more.axes.target_conc.map((t) => more.axes.max_n_spikes.map(() => (t > 250 ? ['F302'] : [])));
  more.metrics.converged = more.axes.target_conc.map(() => more.axes.max_n_spikes.map(() => true));
  assert.deepEqual(surfaceFields(more).discrete.sort(), ['bypassed_units', 'converged', 'n_spikes', 'number_of_reactors']);
  assert.deepEqual(surfaceLookup(more, 60, 2).differences.map((d) => d.name), ['number_of_reactors']);
  assert.equal(surfaceLookup(more, 60, 2).blended, null, 'the fermentor count differs: never blended');
  assert.deepEqual(discreteDifferences(more, [2, 0], [3, 0]).map((d) => d.name).sort(), ['bypassed_units']);
  // counts are recognised by a unit that names things or by their name, whatever the units table says
  const named = toySurface();
  named.metrics.fermentor_trains = named.axes.target_conc.map((t) => named.axes.max_n_spikes.map(() => (t < 250 ? 1 : 2)));
  named.units.fermentor_trains = 'trains';
  named.metrics.number_of_reactors = named.axes.target_conc.map((t) => named.axes.max_n_spikes.map(() => (t < 100 ? 4 : 5)));
  named.units.number_of_reactors = 'm3';        // a wrong unit does not make a count continuous
  named.metrics.ethanol_production = named.axes.target_conc.map((t) => named.axes.max_n_spikes.map(() => 18000 + t));
  named.units.ethanol_production = 'kg/h';      // whole numbers with a physical unit stay continuous
  assert.deepEqual(surfaceFields(named).discrete.sort(), ['fermentor_trains', 'n_spikes', 'number_of_reactors']);
  // the data can also say it outright
  const listed = toySurface();
  listed.discrete = ['TCI'];
  assert.ok(surfaceFields(listed).discrete.includes('TCI'));
  // the synthetic surface of the dev page carries all three kinds
  const fake = Object.values(syntheticFeedingSurface(raw))[0];
  assert.deepEqual(surfaceFields(fake).discrete.sort(), ['changed_units', 'n_spikes', 'number_of_reactors']);
});

test('feeding surface: every node of every shipped surface is returned exactly; verdicts only beyond the repeatability, none off the nodes', (t) => {
  const surfaces = { ...(raw.feeding_surface ?? {}) };
  for (const [id, s] of Object.entries(syntheticFeedingSurface(raw))) surfaces[`synthetic ${id}`] = s;
  let nodes = 0, offNode = 0, blends = 0, verdicts = 0, withinNoise = 0;
  const rescued = [];
  for (const [id, surface] of Object.entries(surfaces)) {
    const T = surface.axes.target_conc, C = surface.axes.max_n_spikes;
    const base = surface.baseline_point?.metrics;
    // (a) at every node the panel has the node itself
    T.forEach((t, i) => C.forEach((c, j) => {
      if (!pointOk(surface, i, j)) return;
      const at = surfaceLookup(surface, t, c);
      assert.equal(at.kind, 'node', `${id} (${t}, ${c})`);
      assert.equal(at.exact, true);
      assert.deepEqual([at.nodes[0].i, at.nodes[0].j], [i, j]);
      for (const [name, grid] of Object.entries(surface.metrics)) assert.deepEqual(at.nodes[0].values[name], grid[i][j], `${id} ${name} (${t}, ${c})`);
      for (const row of responseRows(surface, at)) {
        assert.equal(row.blend, null);
        assert.equal(row.nodes.length, 1);
        assert.equal(row.nodes[0].value, surface.metrics[row.metric.id][i][j]);
        // (b) a verdict is about a simulated value, and only about a difference larger than the
        // spread of repeated simulations of one strategy (repeatability.relative_spread)
        const value = row.nodes[0].value, plant = base?.[row.metric.id];
        const spread = relativeSpread(surface, row.metric.id);
        assert.equal(row.spread, spread);
        const v = verdict(row.metric, value, plant, spread);
        assert.deepEqual([row.nodes[0].delta, row.nodes[0].verdict, row.nodes[0].within], v ? [v.delta, v.verdict, v.within] : [null, null, null]);
        if (!v) continue;
        const inNoise = Math.abs(value - plant) <= REPEATABILITY_MARGIN * spread * Math.max(Math.abs(value), Math.abs(plant));
        if (v.verdict) {
          verdicts += 1;
          assert.ok(!inNoise, `${id} ${row.metric.id} (${t}, ${c}): ${v.verdict} for a difference inside the repeatability`);
          assert.equal(v.verdict, (value < plant) === !!row.metric.lowerIsBetter ? 'better' : 'worse');
        } else if (inNoise && value !== plant) {
          withinNoise += 1;
          assert.equal(v.within, 'repeatability', `${id} ${row.metric.id} (${t}, ${c})`);
          // ... which the plain printed-precision rule alone would have called better or worse
          if (verdict(row.metric, value, plant, 0).verdict) rescued.push(`${id} ${row.metric.id} (${t}, ${c})`);
        }
      }
      nodes += 1;
    }));
    // (c) off the nodes: caps from 0 to above the grid, targets between the simulated ones
    const caps = [...Array(C[C.length - 1] + 6).keys()];
    for (let i = 0; i + 1 < T.length; i += 1) for (const f of [0.25, 0.5, 0.9]) for (const cap of caps) {
      const target = T[i] + f * (T[i + 1] - T[i]);
      const at = surfaceLookup(surface, target, cap);
      if (!at.ok) continue;
      offNode += 1;
      assert.notEqual(at.kind, 'node', `${id} (${target}, ${cap}) is not a simulated target`);
      assert.equal(at.exact, false);
      for (const n of at.nodes) {
        assert.ok(pointOk(surface, n.i, n.j));
        assert.deepEqual(n.values, nodeValues(surface, n.i, n.j), 'node columns hold simulated values, untouched');
        if (n.cap_mode === 'equivalent') assert.ok(n.fired < n.max_n_spikes && n.fired <= cap, 'equivalent cap: neither cap binds');
        if (n.cap_mode === 'exact') assert.equal(n.max_n_spikes, cap);
      }
      const differ = at.nodes.length === 2 && discreteDifferences(surface, [at.nodes[0].i, at.nodes[0].j], [at.nodes[1].i, at.nodes[1].j]).length > 0;
      if (at.kind === 'nearest' || differ) assert.equal(at.blended, null, `${id} (${target}, ${cap}) must not be blended`);
      for (const row of responseRows(surface, at)) {
        if (row.blend) {
          blends += 1;
          assert.deepEqual(Object.keys(row.blend).sort(), ['max', 'min', 'value'], 'no verdict, no delta on an interpolated value');
          assert.ok(row.blend.min <= row.blend.value && row.blend.value <= row.blend.max);
          assert.deepEqual([row.blend.min, row.blend.max], [Math.min(...row.nodes.map((n) => n.value)), Math.max(...row.nodes.map((n) => n.value))], 'the bracket is the two simulated plants');
        }
        assert.ok(!BATCH_METRICS.has(row.metric.id));
      }
    }
  }
  assert.ok(nodes > 50 && offNode > 100 && blends > 10, `${nodes} nodes, ${offNode} off-node points, ${blends} blends`);
  for (const m of SURFACE_METRICS) assert.ok(!BATCH_METRICS.has(m.id), `${m.id}: batch-level numbers come from the lab's kinetics`);
  assert.ok(verdicts > 100, `${verdicts} verdicts`);
  t.diagnostic(`${nodes} nodes, ${verdicts} better/worse verdicts; ${withinNoise} differences inside the repeatability, `
    + `${rescued.length} of which would have read better or worse at the printed precision${rescued.length ? ` (e.g. ${rescued.slice(0, 3).join('; ')})` : ''}`);
  // every shipped surface states its repeatability for every metric the panel prints
  for (const [id, surface] of Object.entries(raw.feeding_surface ?? {})) {
    for (const m of SURFACE_METRICS) {
      if (surface.metrics[m.id]) assert.ok(surface.repeatability?.relative_spread?.[m.id] >= 0, `${id}: repeatability of ${m.id}`);
    }
  }
  // the verdict helper
  const m = SURFACE_METRICS.find((x) => x.id === 'MPSP_ethanol');
  assert.deepEqual(verdict(m, 0.85, 0.86), { delta: 0.85 - 0.86, verdict: 'better', within: null });
  assert.deepEqual(verdict(m, 0.87, 0.86, 1e-3), { delta: 0.87 - 0.86, verdict: 'worse', within: null });
  // not visible at the printed precision
  assert.deepEqual([verdict(m, 0.8602, 0.86).verdict, verdict(m, 0.8602, 0.86).within], [null, 'precision']);
  // the same value
  assert.deepEqual([verdict(m, 0.86, 0.86, 1e-3).verdict, verdict(m, 0.86, 0.86, 1e-3).within], [null, 'same']);
  // visible at the printed precision, but inside the simulation noise: no verdict, and it says why
  // (the flagship: ethanol MPSP repeats to about 0.1 %, i.e. 0.0005 $/kg at 0.49 $/kg)
  assert.equal(verdict(m, 0.4900, 0.4895, 0).verdict, 'worse');
  assert.deepEqual([verdict(m, 0.4900, 0.4895, 1.07e-3).verdict, verdict(m, 0.4900, 0.4895, 1.07e-3).within], [null, 'repeatability']);
  assert.equal(verdict(m, 0.4895, 0.4900, 1.07e-3).within, 'repeatability', 'in either direction');
  // the margin: the stated spread is the largest seen in the repeats that were made, and one more
  // run can fall a little outside it, so a response starts at twice the spread
  assert.equal(REPEATABILITY_MARGIN, 2);
  assert.equal(verdict(m, 0.4895 + 1.5 * 1.07e-3 * 0.49, 0.4895, 1.07e-3).within, 'repeatability', '1.5 times the spread: still noise');
  assert.equal(verdict(m, 0.4895 + 1.9 * 1.07e-3 * 0.49, 0.4895, 1.07e-3).within, 'repeatability');
  assert.equal(verdict(m, 0.4895 + 2.2 * 1.07e-3 * 0.49, 0.4895, 1.07e-3).verdict, 'worse', 'just outside twice the spread');
  assert.equal(verdict(m, 0.4910, 0.4895, 1.07e-3).verdict, 'worse', 'outside the noise');
  // a spread the data does not state is no floor
  assert.equal(relativeSpread({}, 'MPSP_ethanol'), 0);
  assert.equal(relativeSpread({ repeatability: { relative_spread: { MPSP_ethanol: 'x' } } }, 'MPSP_ethanol'), 0);
  assert.equal(verdict(m, null, 0.86), null);
  assert.match(WITHIN_REPEATABILITY, /^no measurable difference \(within the simulation.s repeatability\)$/);
});

// Full flowsheet simulations at feeding strategies that were off the grid when the
// simulation-fidelity review ran them (its scratch files exp_A.json, exp_TRY.json; values
// rounded to 6 significant digits). `fired` is the spikes the flowsheet's batch fired.
const LIVE_POINTS = {
  A: [
    { shown: 'node', target: 235, cap: 16, fired: 3, MPSP_ethanol: 0.854496, IRR: 0.132697, TCI: 136474000, AOC: 115305000, ethanol_production: 18645.6 },
    { shown: 'node', target: 226, cap: 16, fired: 5, MPSP_ethanol: 0.857174, IRR: 0.130319, TCI: 136875000, AOC: 115564000, ethanol_production: 18637.6 },
    { shown: 'node', target: 245, cap: 0, fired: 0, MPSP_ethanol: 0.895079, IRR: 0.0975124, TCI: 145820000, AOC: 119177000, ethanol_production: 18634.0 },
    { shown: 'node', target: 190, cap: 8, fired: 8, MPSP_ethanol: 0.878418, IRR: 0.111768, TCI: 140387000, AOC: 117047000, ethanol_production: 18487.3 },
    // round 2 of the review (r2_exp_A.json): the one live node check outside the stated spread
    // (TCI 7.2e-5 off against a stated 6.5e-5), which is why the verdicts use twice the spread
    { shown: 'node', target: 240, cap: 2, fired: 2, MPSP_ethanol: 0.890973, IRR: 0.101239, TCI: 145436000, AOC: 118766000, ethanol_production: 18650.7 },
    // between two simulated plants (r2_pts_A.json). `outside`: the live value is NOT between the
    // two plants, which is why the page says "usually", not "always"
    { shown: 'bracket', target: 247.5, cap: 5, fired: 1, outside: ['TCI'], MPSP_ethanol: 0.900192, IRR: 0.0937151, TCI: 147536000, AOC: 119042000, ethanol_production: 18506.3 },
    { shown: 'bracket', target: 233, cap: 0, fired: 0, MPSP_ethanol: 0.856782, IRR: 0.130396, TCI: 134337000, AOC: 115529000, ethanol_production: 18550.5 },
  ],
  opt_PI_TRY_informed: [
    { shown: 'node', target: 200, cap: 1, fired: 1, MPSP_ethanol: 0.488957, MPSP_isobutanol: 1.13761, IRR: 0.269735, TCI: 132069000, AOC: 115131000, ethanol_production: 8065.88, isobutanol_production: 7316.35 },
    { shown: 'node', target: 187, cap: 3, fired: 2, MPSP_ethanol: 0.49896, MPSP_isobutanol: 1.13526, IRR: 0.269392, TCI: 133636000, AOC: 115520000, ethanol_production: 8378.30, isobutanol_production: 7332.56 },
    { shown: 'node', target: 175, cap: 8, fired: 4, MPSP_ethanol: 0.553948, MPSP_isobutanol: 1.17763, IRR: 0.251752, TCI: 134284000, AOC: 115412000, ethanol_production: 8465.62, isobutanol_production: 7010.46 },
    { shown: 'bracket', target: 210, cap: 0, fired: 0, MPSP_ethanol: 0.502522, MPSP_isobutanol: 1.1512, IRR: 0.26502, TCI: 129430000, AOC: 114575000, ethanol_production: 7875.87, isobutanol_production: 7131.17 },
    // round 2 (r2_pts_TRY.json): capital cost outside the two plants; the largest error of the straight line
    { shown: 'bracket', target: 216, cap: 2, fired: 1, outside: ['TCI'], MPSP_ethanol: 0.537001, MPSP_isobutanol: 1.19188, IRR: 0.249720, TCI: 128815000, AOC: 114170000, ethanol_production: 7494.17, isobutanol_production: 6884.26 },
    { shown: 'bracket', target: 197, cap: 0, fired: 0, MPSP_ethanol: 0.484890, MPSP_isobutanol: 1.12175, IRR: 0.275268, TCI: 132038000, AOC: 115242000, ethanol_production: 8371.88, isobutanol_production: 7361.23 },
  ],
};

test('feeding surface against live flowsheet runs: a node, a refusal to blend, or an estimate between two plants that usually hold the truth', (t) => {
  const seen = { node: 0, refused: 0, bracket: 0 };
  const ROUNDING = 1e-6;      // the live values are rounded to 6 significant digits
  const brackets = [];
  let worstNode = 0, checked = 0, worstBlend = 0;
  const beyondStated = [], outsideBracket = [];
  for (const [id, points] of Object.entries(LIVE_POINTS)) {
    const surface = surfaceOf(raw, id);
    if (!surface) { t.diagnostic(`${id}: no feeding surface in this build of the data`); continue; }
    for (const p of points) {
      // the lab's own batch at this strategy fires what the flowsheet's batch fired
      const edits = applyPatch(sc(id), {}, { 'feeding.target_conc': p.target, 'feeding.max_n_spikes': p.cap });
      const resolved = resolveInputs(sc(id), edits);
      const run = simulateBatch(resolved.inputs);
      assert.equal(run.results.n_spikes, p.fired, `${id} (${p.target}, ${p.cap}): spikes fired by the lab's batch`);
      const res = plantResponse({ plantData: raw, scenarioId: id, edits, values: resolved.values, fired: run.results.n_spikes });
      assert.equal(res.available, true, res.message);
      const at = res.lookup;
      checked += 1;
      const names = Object.keys(p).filter((k) => !['target', 'cap', 'fired', 'shown', 'outside'].includes(k));
      // how the shipped surface shows this strategy (a change of the grid changes this on purpose)
      assert.equal(at.kind === 'node' ? 'node' : at.blended ? 'bracket' : 'refused', p.shown, `${id} (${p.target}, ${p.cap}) is shown as ${p.shown}`);
      if (at.kind === 'node') {
        // the grid has been refined to this strategy: the node is the live run, to within the
        // spread of repeated simulations of one strategy (the live values have 6 digits)
        seen.node += 1;
        assert.equal(at.nodes[0].values.n_spikes, p.fired);
        for (const k of names) {
          const off = Math.abs(at.nodes[0].values[k] - p[k]) / Math.abs(p[k]);
          // the floor of the verdicts: REPEATABILITY_MARGIN (2) times the stated spread
          const floor = REPEATABILITY_MARGIN * relativeSpread(surface, k) + ROUNDING;
          worstNode = Math.max(worstNode, off / (relativeSpread(surface, k) + ROUNDING));
          if (off > relativeSpread(surface, k) + ROUNDING) beyondStated.push(`${id} (${p.target}, ${p.cap}) ${k}`);
          assert.ok(off <= floor, `${id} (${p.target}, ${p.cap}) ${k}: node ${at.nodes[0].values[k]} vs live ${p[k]}, `
            + `${off.toExponential(2)} apart, repeatability ${relativeSpread(surface, k).toExponential(2)}`);
        }
      } else if (at.blended) {
        seen.bracket += 1;
        brackets.push(`${id} (${p.target}, ${p.cap}) between targets ${at.nodes.map((n) => n.target_conc).join(' and ')}`);
        for (const k of names) {
          // "between" to within the noise of one simulation (the margin the verdicts use)
          const slack = (REPEATABILITY_MARGIN * relativeSpread(surface, k) + ROUNDING) * Math.abs(p[k]);
          const inside = p[k] >= at.blended[k].min - slack && p[k] <= at.blended[k].max + slack;
          worstBlend = Math.max(worstBlend, Math.abs(at.blended[k].value / p[k] - 1));
          if (p.outside?.includes(k)) {
            // the known exceptions: the page says "usually", and prints the two plants, not a bound
            outsideBracket.push(`${id} (${p.target}, ${p.cap}) ${k}: live ${p[k]}, the two plants ${at.blended[k].min} and ${at.blended[k].max}`);
            assert.ok(!inside, `${id} (${p.target}, ${p.cap}) ${k} is listed as outside the two plants but lies between them`);
            // not far outside: within 1 % of the nearer plant
            assert.ok(Math.min(Math.abs(p[k] - at.blended[k].min), Math.abs(p[k] - at.blended[k].max)) < 0.01 * Math.abs(p[k]));
          } else {
            assert.ok(inside, `${id} (${p.target}, ${p.cap}) ${k}: live ${p[k]} outside the two plants ${at.blended[k].min} and ${at.blended[k].max}`);
          }
        }
      } else {
        seen.refused += 1;
        assert.ok(at.kind === 'nearest' || !at.smooth, 'not blended because of a step or an unsimulated cap');
        for (const row of responseRows(surface, at)) assert.equal(row.blend, null);
      }
    }
  }
  t.diagnostic(`live points: ${seen.node} are nodes (worst ${worstNode.toFixed(2)} times the stated repeatability; beyond it: ${beyondStated.join(', ') || 'none'}), `
    + `${seen.bracket} shown as an estimate between two plants (${brackets.join('; ')}), ${seen.refused} not blended`);
  assert.ok(worstNode < REPEATABILITY_MARGIN, 'every live node run is within the margin the verdicts use');
  t.diagnostic(`straight-line estimates: worst ${(100 * worstBlend).toFixed(1)} % off the live value; outside the two plants: ${outsideBracket.join('; ') || 'none'}`);
  if (checked === 13) {
    assert.deepEqual(seen, { node: 8, refused: 0, bracket: 5 });
    // what INTERPOLATION_NOTE says of the estimate: usually between the two plants, capital cost
    // not always, and the straight line itself up to a few percent off
    assert.equal(outsideBracket.length, 2);
    assert.ok(outsideBracket.every((x) => / TCI: /.test(x)));
    assert.ok(worstBlend > 0.01 && worstBlend < 0.05, `worst error of a straight-line estimate ${worstBlend}`);
  }
});

test('plant response: explains itself when unavailable, activates on feeding-only edits', () => {
  const values = (id, edits) => resolveInputs(sc(id), edits).values;
  // the data as shipped (null surface or a real one): never throws, always a message
  const shipped = plantResponse({ plantData: raw, scenarioId: 'A', edits: {}, values: values('A', {}) });
  assert.ok(shipped.message.length > 10);
  if (raw.feeding_surface === null || raw.feeding_surface === undefined) assert.equal(shipped.code, 'no_surface');
  else for (const id of Object.keys(raw.feeding_surface)) {
    const s = surfaceOf(raw, id);
    assert.ok(s, `real surface of ${id} is usable`);
    const b = plantResponse({ plantData: raw, scenarioId: id, edits: {}, values: values(id, {}), fired: baseRun(id).results.n_spikes });
    assert.equal(b.available, true, `${id}: ${b.message}`);
    assert.equal(b.lookup.kind, 'node', `${id}: the plant's own strategy is a simulated node`);
    // the baseline node is the scenario itself: no difference to the plant at the printed precision
    for (const row of responseRows(s, b.lookup)) assert.equal(row.nodes[0].verdict, null, `${id} ${row.metric.id}`);
    // the lab's own batch is the flowsheet's batch at that node
    assert.equal(b.lookup.nodes[0].values.n_spikes, baseRun(id).results.n_spikes);
  }
  const fake = { ...raw, feeding_surface: syntheticFeedingSurface(raw) };
  const covered = Object.keys(fake.feeding_surface);
  assert.ok(covered.length >= 1);
  const id = covered[0];
  const base = plantResponse({ plantData: fake, scenarioId: id, edits: {}, values: values(id, {}) });
  assert.equal(base.code, 'ok');
  assert.equal(base.lookup.exact, true, 'the baseline is a grid point');
  for (const m of SURFACE_METRICS) assert.ok(m.id in base.lookup.nodes[0].values, m.id);
  const T = fake.feeding_surface[id].axes.target_conc;
  const mid = (T[1] + T[2]) / 2;
  const e1 = { 'feeding.target_conc': mid };
  const moved = plantResponse({ plantData: fake, scenarioId: id, edits: e1, values: values(id, e1) });
  assert.equal(moved.code, 'ok');
  assert.equal(moved.lookup.nodes.length, 2);
  assert.equal(moved.lookup.exact, false);
  const e2 = { ...e1, 'parameters.k_3': 1 };
  assert.equal(plantResponse({ plantData: fake, scenarioId: id, edits: e2, values: values(id, e2) }).code, 'strain_changed');
  const e3 = { 'initial.x': 2 };
  assert.equal(plantResponse({ plantData: fake, scenarioId: id, edits: e3, values: values(id, e3) }).code, 'other_changed');
  const e4 = { 'feeding.target_conc': T[T.length - 1] + 50 };
  assert.equal(plantResponse({ plantData: fake, scenarioId: id, edits: e4, values: values(id, e4) }).code, 'target_outside');
  const notCovered = ids.find((i) => !covered.includes(i));
  const nc = plantResponse({ plantData: fake, scenarioId: notCovered, edits: {}, values: values(notCovered, {}) });
  assert.equal(nc.code, 'scenario_not_covered');
  // names the covered scenarios the way the scenario picker does, not by id
  for (const c of covered) assert.ok(nc.message.includes(raw.scenarios[c].label), nc.message);
  for (const r of [base, moved]) assert.equal(r.available, true);
});

// --------------------------------------------------------------- playback
test('frames: the fermentor:frame payload over a batch', () => {
  for (const id of ids) {
    const run = baseRun(id);
    const tau = harvestTime(run);
    const list = frames(run, 60);
    assert.equal(list.length, 60);
    assert.equal(list[0].t, 0);
    close(list[59].t, tau);
    close(list[59].volumeFraction, 1, 1e-9);
    let last = 0;
    for (const f of list) {
      // the README fields, unchanged, plus the additive ones for the 3D view
      for (const k of ['t', 'tau', 'volumeFraction', 'glucose', 'ethanol', 'isobutanol', 'cells', 'aerated', 'spike']) assert.ok(k in f, k);
      assert.deepEqual(Object.keys(f).sort(), ['aerated', 'cells', 'cellsFraction', 'ethanol', 'ethanolFraction', 'glucose', 'glucoseFraction',
        'isobutanol', 'isobutanolFraction', 'label', 'progress', 'spike', 't', 'tau', 'volumeFraction']);
      close(f.progress, tau > 0 ? f.t / tau : 1, 1e-12);
      for (const k of ['glucoseFraction', 'ethanolFraction', 'isobutanolFraction', 'cellsFraction', 'progress']) assert.ok(f[k] >= 0 && f[k] <= 1, `${id} ${k} ${f[k]}`);
      assert.match(f.label, /^t \d+\.\d h · glucose \d+(\.\d)? g\/L · ethanol \d+(\.\d)? g\/L( · isobutanol \d+(\.\d)? g\/L)?$/);
      assert.equal(/isobutanol/.test(f.label), run.results.isobutanol_titer > 0.05, `${id}: isobutanol in the label only for a batch that makes it`);
      assert.equal(f.tau, tau);
      assert.ok(f.volumeFraction > 0 && f.volumeFraction <= 1);
      assert.ok(f.volumeFraction >= last - 1e-9, 'the volume never shrinks');
      last = f.volumeFraction;
      for (const k of ['glucose', 'ethanol', 'isobutanol', 'cells']) assert.ok(f[k] >= 0 && Number.isFinite(f[k]));
      assert.equal(typeof f.aerated, 'boolean');
      assert.equal(typeof f.spike, 'boolean');
    }
    // fractions are relative to the largest value of the batch: each pool reaches 1 once, glucose early, the main product at the end
    for (const k of ['glucose', 'ethanol', 'cells']) if (Math.max(...list.map((f) => f[k])) > 1e-6) assert.ok(Math.max(...list.map((f) => f[`${k}Fraction`])) > 0.97, `${id} ${k}Fraction reaches 1`);
    assert.ok(list[0].glucoseFraction > 0.8 && list[59].glucoseFraction < list[0].glucoseFraction);
    assert.equal(list[0].progress, 0);
    close(list[59].progress, 1, 1e-12);
    assert.equal(list[0].aerated, true, 'the batch starts aerated');
    assert.equal(list[59].aerated, false);
    // spike is true right after each spike time and false before the first one
    const times = run.events.spike_times ?? [];
    for (const s of times.filter((x) => x < tau)) assert.equal(frameAt(run, s + 1e-6).spike, true, `${id} spike at ${s}`);
    if (times.length) assert.equal(frameAt(run, Math.max(0, times[0] - 1e-3)).spike && times[0] > 0.5, false);
    assert.equal(frameAt(run, tau + 100).t, tau, 'clamped to harvest');
  }
  assert.equal(frameAt(null, 0), null);
  assert.equal(frameAt({ t: [], series: {} }, 0), null);
});

test('interpolation and the playback clock', () => {
  const run = { t: [0, 1, 2, 3], series: { glucose: [10, 8, 4, 0], n_spikes: [0, 0, 1, 1], aerobic: [1, 1, 0, 0] }, events: { tau: 3 } };
  assert.deepEqual(locate(run.t, 1.5), { i: 1, f: 0.5 });
  assert.equal(valueAt(run, 'glucose', 1.5), 6);
  assert.equal(valueAt(run, 'n_spikes', 1.9), 0, 'counters step');
  assert.equal(valueAt(run, 'glucose', 99), 0);
  assert.equal(valueAt(run, 'nope', 1), null);
  assert.equal(sampleAt(run, 2).glucose, 4);
  const clock = createClock({ duration: 48, seconds: 24 });
  assert.equal(clock.t, 48, 'starts at harvest');
  clock.play(1000);
  assert.equal(clock.t, 0, 'play from the end restarts');
  clock.tick(1100);
  close(clock.t, 0.2);
  clock.setSpeed(4, 1100);
  clock.tick(1200);
  close(clock.t, 1.0);
  clock.tick(900000);
  close(clock.t, 1.0 + 0.25 * 8, 1e-9, 'a long gap advances a quarter second at most');
  clock.pause();
  clock.tick(900100);
  close(clock.t, 3.0);
  clock.seek(47.99);
  clock.play(0);
  clock.tick(200);
  assert.equal(clock.t, 48);
  assert.equal(clock.playing, false, 'stops at the end');
  clock.setDuration(30);
  assert.equal(clock.t, 30);
});

// ----------------------------------------------------------------- export
test('CSV and JSON exports', () => {
  const A = sc('A');
  const edits = { 'feeding.max_n_spikes': 3, 'parameters.k_3': 1.5 };
  const { inputs } = resolveInputs(A, edits);
  const run = simulateBatch(inputs);
  const csv = trajectoryCSV(run, { comments: runComments({ scenario: A, edits, run }) });
  const lines = csv.trimEnd().split('\n');
  const comments = lines.filter((l) => l.startsWith('# '));
  assert.ok(comments.length >= 3);
  assert.ok(comments.some((l) => l.includes('feeding.max_n_spikes = 3')));
  assert.ok(comments.some((l) => /JavaScript port/.test(l) && /not an export of the BioSTEAM flowsheet/.test(l)), 'the file says where its numbers come from');
  const header = lines[comments.length].split(',');
  assert.equal(header[0], 'time (h)');
  assert.ok(header.includes('Glucose (g/L)') && header.includes('Ethanol (g/L)'));
  const rows = lines.slice(comments.length + 1);
  assert.equal(rows.length, run.t.length);
  for (const row of [rows[0], rows[rows.length - 1]]) {
    const cells = row.split(',');
    assert.equal(cells.length, header.length);
    for (const c of cells) assert.ok(c === '' || Number.isFinite(Number(c)), c);
  }
  assert.equal(Number(rows[0].split(',')[0]), 0);
  const cols = csvColumns(run);
  assert.equal(cols.length, header.length - 1);
  assert.ok(cols.every((c) => !c.diagnostic));
  assert.ok(csvColumns(run, { diagnostics: true }).length > cols.length);
  assert.ok(csvColumns(run, { diagnostics: true }).length <= SERIES.length);
  const toTau = trajectoryCSV(run, { toHarvest: true }).trimEnd().split('\n');
  assert.ok(toTau.length - 1 < run.t.length);
  assert.ok(Number(toTau[toTau.length - 1].split(',')[0]) <= run.events.tau + 1e-9);

  const doc = JSON.parse(inputsJSON({ scenario: A, edits, inputs, run }));
  assert.equal(doc.scenario.id, 'A');
  assert.equal(doc.changed.length, 2);
  assert.equal(doc.outcome.status, run.status);
  const again = simulateBatch(doc.inputs);
  close(again.results.tau, run.results.tau, 1e-12, 'the exported inputs repeat the run');
  close(again.results.ethanol_titer, run.results.ethanol_titer, 1e-12);
});

// ------------------------------------------------------------ experiments
test('guided experiments: definitions are complete', () => {
  assert.ok(EXPERIMENTS.length >= 6 && EXPERIMENTS.length <= 10);
  for (const e of EXPERIMENTS) {
    assert.equal(EXPERIMENT_BY_ID[e.id], e);
    assert.ok(e.title && e.summary && e.question.endsWith('?'), e.id);
    assert.ok(e.choices.length >= 3 && new Set(e.choices.map((c) => c.id)).size === e.choices.length);
    assert.ok(e.labels.ref && e.labels.test && e.lookAt.text && e.lookAt.chart);
    for (const fn of ['applies', 'reference', 'test', 'outcome', 'explain']) assert.equal(typeof e[fn], 'function', `${e.id}.${fn}`);
    // optional parts: what to know before predicting, a third batch (with its column label), the experiment to do next
    if (e.intro !== undefined) assert.ok(typeof e.intro === 'string' && e.intro.length > 40, e.id);
    if (e.also) assert.ok(typeof e.also === 'function' && e.labels.also, `${e.id}: a third batch needs a label`);
    if (e.next) assert.ok(EXPERIMENT_BY_ID[e.next] && e.next !== e.id, `${e.id}.next`);
  }
  // the model has no substrate or osmotic inhibition: the batch / fed-batch experiment says so before the prediction
  const bvf = EXPERIMENT_BY_ID.batch_vs_fed;
  assert.match(bvf.intro, /no substrate or osmotic inhibition/);
  assert.equal(bvf.next, 'volume_guard');
});

test('guided experiments: every one runs in every scenario it applies to and explains itself from the runs', (t) => {
  const illRuns = [];
  const counts = Object.fromEntries(EXPERIMENTS.map((e) => [e.id, 0]));
  const outcomes = Object.fromEntries(EXPERIMENTS.map((e) => [e.id, new Set()]));
  for (const id of ids) {
    const scenario = sc(id);
    const env = { scenario, base: baselineInputs(scenario), baseRun: baseRun(id), plantData: raw };
    let applicable = 0;
    for (const e of EXPERIMENTS) {
      if (!e.applies(env)) continue;
      applicable += 1;
      counts[e.id] += 1;
      const refEdits = applyPatch(scenario, {}, e.reference(env));
      const ref = Object.keys(refEdits).length ? runWith(id, refEdits) : env.baseRun;
      assert.equal(ref.status, 'ok', `${id}/${e.id} reference: ${ref.message}`);
      const testEdits = applyPatch(scenario, {}, e.test({ ...env, refRun: ref }));
      assert.ok(Object.keys(testEdits).length >= 1, `${id}/${e.id} changes something`);
      for (const key of Object.keys(testEdits)) assert.ok(controlByKey(scenario, key), `${id}/${e.id}: ${key} is a lab control`);
      const run = runWith(id, testEdits);
      assert.ok(allowedStatuses(e).includes(run.status), `${id}/${e.id} test ended ${run.status}: ${run.message}`);
      const outcome = e.outcome(ref, run);
      assert.equal(typeof outcome, 'string');
      assert.ok(outcome === 'other' || e.choices.some((c) => c.id === outcome), `${id}/${e.id} outcome ${outcome}`);
      outcomes[e.id].add(outcome);
      // offered only where it gives a contrast: a tenth of the kLa must throttle the culture
      if (e.id === 'oxygen_transfer') assert.equal(outcome, 'limited', `${id}/oxygen_transfer is a null result`);
      let also;
      if (e.also) {
        const alsoEdits = applyPatch(scenario, {}, e.also({ ...env, refRun: ref }));
        for (const key of Object.keys(alsoEdits)) assert.ok(controlByKey(scenario, key), `${id}/${e.id}: ${key} is a lab control`);
        also = runWith(id, alsoEdits);
        assert.equal(also.status, 'ok', `${id}/${e.id} third batch: ${also.message}`);
      }
      if (e.id === 'batch_vs_fed') {
        // a headline with a contrast in every scenario it is offered in: the spikes buy product and cost time
        const sum = (r) => r.results.ethanol_titer + r.results.isobutanol_titer;
        assert.notEqual(outcome, 'nothing', `${id}: no contrast`);
        assert.ok(sum(ref) > 1.03 * sum(run) && ref.results.tau > 1.2 * run.results.tau, `${id}: ${sum(ref)} vs ${sum(run)} g/L, ${ref.results.tau} vs ${run.results.tau} h`);
        // and the model's blind spot, shown rather than hidden: all the sugar at once ends at the fed-batch's titer
        close(sum(also), sum(ref), 0.01);
      }
      const text = e.explain(ref, run, also);
      assert.ok(Array.isArray(text) && text.length >= 2, `${id}/${e.id} explanation`);
      for (const p of text) {
        assert.equal(typeof p, 'string');
        assert.ok(p.length > 30, p);
        assert.ok(!/NaN|undefined|null|Infinity|\[object/.test(p), `${id}/${e.id}: ${p}`);
        assert.ok(!p.includes(DASH), `${id}/${e.id} has a missing number: ${p}`);
        assert.ok(!/\b1 spikes\b/.test(p), p);
      }
      // a batch time that is not well defined is said under the explanation, run by run
      const caveats = harvestCaveats(e.labels, { ref, test: run, also });
      const shaky = [ref, run, also].filter((r) => r && harvestReport(r)?.ill).length;
      assert.equal(caveats.length, shaky, `${id}/${e.id}`);
      for (const c of caveats) {
        assert.match(c, /^The batch time of “.+” is not well defined: .+ \(this run gives [\d.]+ h\)\. /);
        assert.ok(!/NaN|undefined|null/.test(c), c);
        illRuns.push(`${id}/${e.id}`);
      }
      if (shaky) assert.ok(!text.some((p) => /even ran .* longer/.test(p)), `${id}/${e.id}: a longer batch is claimed from a batch time that is not well defined`);
      const rows = comparison(ref, run);
      assert.ok(rows.length >= 6);
      for (const r of rows) assert.ok(r.label && r.ref !== undefined && r.test !== undefined);
    }
    assert.ok(applicable >= 6, `${id}: ${applicable} experiments apply`);
  }
  for (const e of EXPERIMENTS) {
    assert.ok(counts[e.id] >= 1, `${e.id} applies somewhere`);
    // every outcome is one of the answers offered: no experiment ends in "none of the answers"
    assert.ok(![...outcomes[e.id]].includes('other'), `${e.id} outcomes: ${[...outcomes[e.id]]}`);
  }
  t.diagnostic(`experiment runs whose batch time is not well defined (said on the page): ${illRuns.join(', ') || 'none'}`);
  assert.deepEqual(harvestCaveats({}, {}), []);
  assert.deepEqual(harvestCaveats({ ref: 'Plant' }, { ref: baseRun('A') }), []);
});
