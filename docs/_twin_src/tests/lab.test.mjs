// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Tests of the fermentation lab's pure logic (no DOM): input deltas and
// couplings, strain levers, battery sizing against every scenario's exported
// V406 design, the feeding-surface interpolation, playback frames, exports,
// and every guided experiment in every scenario it applies to.
//
//   cd docs/_twin_src && node --test tests/lab.test.mjs
import test from 'node:test';
import assert from 'node:assert/strict';
import { data } from '../src/core/app.js';
import { simulateBatch, inputsFromScenario, PARAMETERS, SERIES } from '../src/kinetics/index.js';
import {
  baselineInputs, baseValue, buildControls, controlByKey, setEdit, applyPatch, carryEdits, resolveInputs,
  describeEdits, editKinds, toSlider, fromSlider, rangeFor, decimalsOf, LEVERS, LEVER_BY_ID, leverControl,
  leverState, leverPatch, leverReset, strainGroups, SECTIONS,
} from '../src/lab/inputs.js';
import {
  sizeBattery, exportedBattery, estimateBattery, sugarLoading, glucoseThroughput, interpolateSurface,
  plantResponse, surfaceOf, capSaturated, SURFACE_METRICS, metricRange,
} from '../src/lab/plant.js';
import { frameAt, frames, createClock, valueAt, sampleAt, harvestTime, locate } from '../src/lab/playback.js';
import {
  THEORY, statusReport, cumulativeFluxes, fluxesAt, peakFlux, regulationAt, productRows, FLUX_REACTIONS,
} from '../src/lab/analysis.js';
import { trajectoryCSV, inputsJSON, runComments, csvColumns } from '../src/lab/exporters.js';
import { EXPERIMENTS, EXPERIMENT_BY_ID, allowedStatuses, comparison } from '../src/lab/experiments.js';
import { fix, sig, delta, pct, plain, DASH } from '../src/lab/fmt.js';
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
  close(r.inputs.initial.s_glu / r.inputs.feeding.target_conc, base.initial.s_glu / base.feeding.target_conc);
  assert.equal(r.values['initial.s_glu'], r.inputs.initial.s_glu);
  // an edited threshold is kept, but never at or above the target
  const t = resolveInputs(A, { 'feeding.threshold_conc': base.feeding.target_conc + 10 });
  assert.ok(t.inputs.feeding.threshold_conc < t.inputs.feeding.target_conc);
  assert.equal(t.notes.length, 1);
  // the charge cannot be edited on its own
  assert.equal(resolveInputs(A, { 'initial.s_glu': 1 }).inputs.initial.s_glu, base.initial.s_glu);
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
  assert.equal(sizeBattery({ F_vol: 0, tau: 10 }), null);
  // a longer batch needs more or larger vessels; N is the ceiling of the continuous count
  const s1 = sizeBattery({ F_vol: 500, tau: 30 }), s2 = sizeBattery({ F_vol: 500, tau: 90 });
  assert.equal(s1.N, Math.ceil(s1.N_continuous));
  assert.ok(s2.N * s2.reactor_volume > s1.N * s1.reactor_volume);
  close(s1.working_volume * s1.N, s1.total_working_volume);
});

test('feeding surface: bilinear interpolation, grid points, missing points, outside the grid', () => {
  // a plane is reproduced exactly by bilinear interpolation
  const T = [50, 100, 200], C = [0, 2, 6];
  const plane = (t, c) => 3 + 0.01 * t - 0.2 * c;
  const surface = {
    axes: { target_conc: T, max_n_spikes: C },
    status: T.map(() => C.map(() => 'ok')),
    metrics: { MPSP_ethanol: T.map((t) => C.map((c) => plane(t, c))), n_spikes: T.map(() => C.map((c) => Math.min(c, 3))) },
  };
  const at = interpolateSurface(surface, 130, 3);
  assert.equal(at.ok, true);
  assert.equal(at.exact, false);
  assert.equal(at.corners.length, 4);
  close(at.corners.reduce((s, c) => s + c.weight, 0), 1);
  close(at.values.MPSP_ethanol, plane(130, 3), 1e-12);
  const grid = interpolateSurface(surface, 100, 2);
  assert.equal(grid.exact, true);
  assert.equal(grid.corners.length, 1);
  close(grid.values.MPSP_ethanol, plane(100, 2));
  assert.equal(interpolateSurface(surface, 100, 4).corners.length, 2);
  assert.equal(interpolateSurface(surface, 20, 2).reason, 'target_outside');
  assert.equal(interpolateSurface(surface, 100, 9).reason, 'cap_outside');
  surface.status[1][1] = 'failed';
  assert.equal(interpolateSurface(surface, 130, 3).reason, 'missing_point');
  assert.equal(interpolateSurface(surface, 60, 0).ok, true, 'points away from the failed one still work');
  // caps above the grid: allowed once the batch cannot use more spikes
  assert.equal(capSaturated(surface, 150), true);
  assert.deepEqual(metricRange(surface, 'MPSP_ethanol').n, 8);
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
    const b = plantResponse({ plantData: raw, scenarioId: id, edits: {}, values: values(id, {}) });
    assert.equal(b.available, true, `${id}: ${b.message}`);
  }
  const fake = { ...raw, feeding_surface: syntheticFeedingSurface(raw) };
  const covered = Object.keys(fake.feeding_surface);
  assert.ok(covered.length >= 1);
  const id = covered[0];
  const base = plantResponse({ plantData: fake, scenarioId: id, edits: {}, values: values(id, {}) });
  assert.equal(base.code, 'ok');
  assert.equal(base.interpolation.exact, true, 'the baseline is a grid point');
  for (const m of SURFACE_METRICS) assert.ok(m.id in base.interpolation.values, m.id);
  const T = fake.feeding_surface[id].axes.target_conc;
  const mid = (T[1] + T[2]) / 2;
  const e1 = { 'feeding.target_conc': mid };
  const moved = plantResponse({ plantData: fake, scenarioId: id, edits: e1, values: values(id, e1) });
  assert.equal(moved.code, 'ok');
  assert.ok(moved.interpolation.corners.length >= 2);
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

test('guided experiments: every one runs in every scenario it applies to and explains itself from the runs', () => {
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
});
