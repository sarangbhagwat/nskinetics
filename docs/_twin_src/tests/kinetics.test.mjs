// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Tests of the JavaScript kinetics port (src/kinetics) against RoadRunner.
//
//   cd docs/_twin_src && node --test tests/kinetics.test.mjs
//
// No dependencies and no Python: the RoadRunner output was written by
// tests/make_kinetics_reference.py, which drives the real V406 code path (see
// that file), to
//   data/kinetics_reference.json    21 reference batches: the rows a comparison
//                                   needs (every 25th, the rows around every
//                                   event and every sharp turn) and the range
//                                   of each column over the whole run;
//   data/kinetics_range_audit.json  229 batches at the ends of every input range
//                                   of the lab, in a compact form;
// both read through tests/reference_io.mjs (NSK_REFERENCE_DIR=<dir> reads
// freshly generated files from <dir> instead, before they replace the stored
// ones). data/plant_data.json and data/fermentation_reference.json, written
// by export_plant_data.py from the full flowsheet, are used too. All four
// files are committed: a test whose file is missing FAILS with the name of
// the file and how to regenerate it; none is skipped.
//
// The constants of the port are compared one by one, exactly, with the values
// RoadRunner reports for the Antimony model ("model defaults equal ...").
//
// A negative control moves every rate constant by 0.1 % and requires the
// comparison to fail. No test asserts a wall-clock time (see "Cost" below):
// `npm run bench` does.
//
// Acceptance limits (the contract of the port):
//   - every series within 0.5 % of its range of the RoadRunner value at every
//     stored row that is not next to a discontinuity (spike, end of aeration);
//   - results at tau within 0.5 %;
//   - tau within one output step; identical spike counts.
// The port is in fact far closer (about 0.003 % of range at the default
// tolerance, see the diagnostics each test prints), so a second, 20x tighter
// limit guards against regressions.

import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

import * as K from '../src/kinetics/index.js';
import { loadReference } from './reference_io.mjs';

const HERE = path.dirname(fileURLToPath(import.meta.url));
const DATA = path.join(HERE, '..', 'data');
const SRC = path.join(HERE, '..', 'src', 'kinetics');
const readJSON = (name) => {
  const file = path.join(DATA, name);
  return fs.existsSync(file) ? JSON.parse(fs.readFileSync(file, 'utf8')) : null;
};

// The fixtures are committed with the tests. A missing one is a failure that names the file,
// never a skipped test: a skip would report the whole comparison with RoadRunner as passed.
const HOW = {
  'kinetics_reference.json': 'python tests/make_kinetics_reference.py',
  'kinetics_range_audit.json': 'node tests/make_range_audit_cases.mjs CASES.json, then python tests/make_kinetics_reference.py --audit CASES.json',
  'plant_data.json': 'the data export (README, "Regenerating the data")',
  'fermentation_reference.json': 'the data export (README, "Regenerating the data")',
};
const need = (fixture, name) => {
  const file = name.split(' ')[0];
  assert.ok(fixture, `data/${name} is missing, so this test cannot run. The file is committed with the tests; restore it from git or regenerate it with ${HOW[file]}.`);
};

const REF = loadReference('kinetics_reference.json');
// One RoadRunner run for every end of every input range of the fermentation lab, plus the
// spike-threshold minimum and hard combinations (tests/make_range_audit_cases.mjs lists them,
// tests/make_kinetics_reference.py --audit runs them).
const AUDIT = loadReference('kinetics_range_audit.json');
const PLANT = readJSON('plant_data.json');
const FERM_REF = readJSON('fermentation_reference.json');

const LIMIT = 0.005;          // 0.5 % of the series' range (the contract)
const TIGHT = 0.00025;        // regression guard, about 10x the measured error
const RESULT_LIMIT = 0.005;   // 0.5 % on results
const EMPTY = 1e-9;            // g/L: below this a pool is numerically empty
// Cost. `npm test` asserts no wall-clock time at all: it runs next to other test files, builds
// and browsers, and a time limit that holds on a quiet machine fails on a loaded one. What it
// asserts instead is the work done, counted by the integrator itself (evaluations of the right-hand
// side, all spike retries included): the same number on every machine under any load, and the
// quantity a regression would change (an integrator that needs ten times the steps). The times are
// still measured and reported; `npm run bench` (tests/kinetics_bench.mjs, NSK_BENCH=1) asserts
// them against the wall-clock budgets on a quiet machine.
const STRICT_TIMING = process.env.NSK_BENCH === '1';
const BUDGET_MS = 100;         // one V406 call, spike retries included (typically 5 ms; 50 ms with 46 retries)
// Work limits, in right-hand-side evaluations per call: about three times what the code needs
// today (the tests print the measured numbers), twice for the odd inputs, which run into max_steps.
const REFERENCE_WORK = 400_000;      // measured 121 922 (opt_IBO_titer_retry, 46 kinetic runs)
const SINGLE_RUN_WORK = 35_000;      // measured 10 974 (opt_EtOH_yield)
const INTERACTIVE_WORK = 30_000;     // measured 9 126 (500 points, 120 h, 7 spikes)
const ODD_INPUT_WORK = 5_000_000;    // measured 2 400 001 (a hairline spike threshold, 1e9 spikes allowed)
const RANDOM_INPUT_WORK = 1_200_000; // measured 381 480 over 400 random batches
const wallClock = (ms, limit, label) => {
  if (STRICT_TIMING) assert.ok(ms < limit, `${label}: ${ms.toFixed(1)} ms (budget ${limit} ms)`);
};

const STATUSES = Object.keys(K.STATUS);
const VAR_TO_KEY = Object.fromEntries(K.SERIES.filter((s) => s.var).map((s) => [s.var, s.key]));
const CONCENTRATIONS = ['glucose', 'pyruvate', 'acetate', 'acetaldehyde', 'ethanol', 'cells',
  'acetolactate', 'dihydroxyisovalerate', 'ketoisovalerate', 'isobutyraldehyde', 'isobutanol'];

// ------------------------------------------------------------------ helpers
function rangeOf(values) {
  let lo = Infinity, hi = -Infinity, big = 0;
  for (const v of values) {
    if (v === null) continue;
    if (v < lo) lo = v;
    if (v > hi) hi = v;
    if (Math.abs(v) > big) big = Math.abs(v);
  }
  return { range: hi - lo, big };
}

/**
 * Largest |js - ref| over the compared rows, as a fraction of the reference
 * series' range. A series that hardly moves has no meaningful range: the
 * scale then falls back to `floor` times its magnitude (the integrator's own
 * relative tolerance, or the rounding of the stored reference), and never
 * below EMPTY: both integrators run at an absolute tolerance of 1e-10, so a
 * pool that stays under 1e-9 g/L is numerically empty (round-off around 0).
 */
function worstDeviation(jsAt, refValues, rows, skip, floor, fullRange) {
  // fullRange: [min, max - min] of the reference series over the whole run (the stored rows
  // are a sample: a pool's peak can fall between them)
  const { range, big } = fullRange
    ? { range: fullRange[1], big: Math.max(Math.abs(fullRange[0]), Math.abs(fullRange[0] + fullRange[1])) }
    : rangeOf(refValues);
  const scale = Math.max(range, floor * big, EMPTY);
  let worst = 0, at = -1;
  for (let i = 0; i < refValues.length; i++) {
    if (refValues[i] === null || skip(rows[i])) continue;
    const d = Math.abs(jsAt(rows[i]) - refValues[i]) / scale;
    if (at < 0 || !(d <= worst)) { worst = d; at = i; }
  }
  return { worst, at };
}

function relDiff(a, b, absFloor = 1e-9) {
  return Math.abs(a - b) / Math.max(Math.abs(b), absFloor);
}

function minTime(fn, repeats = 5) {
  let best = Infinity, out;
  for (let i = 0; i < repeats; i++) {
    const t0 = performance.now();
    out = fn();
    best = Math.min(best, performance.now() - t0);
  }
  return [best, out];
}

function expectedStatus(c) {
  if (c.expected.error) return 'mass_balance_error';
  // The plant refuses a batch whose volume grows more than 20x (max_fed_batch_volume_ratio, a
  // guard of the fermentor unit that the reference driver, which calls its kinetics directly,
  // does not apply). The port applies it: such a run is reported, not passed off as a result.
  const env = c.expected.column_range?.curr_env;
  const grown = env ? env[0] + env[1] : Math.max(...c.columns.curr_env);
  if (grown > 20) return 'volume_ratio_exceeded';
  return c.expected.tau_update_success ? 'ok' : 'stalled';
}

/** Rows next to a discontinuity of the reference run (full-resolution indices). */
function discontinuityFilter(expected) {
  const rows = [...(expected.spike_rows ?? [])];
  if (expected.aeration_off_row !== null && expected.aeration_off_row !== undefined) rows.push(expected.aeration_off_row);
  return (row) => rows.some((r) => Math.abs(row - r) <= 1);
}

// ------------------------------------------------------------ module hygiene
test('the kinetics module is dependency-free (imports only its own files)', () => {
  const files = fs.readdirSync(SRC).filter((f) => f.endsWith('.js'));
  assert.deepEqual(files.sort(), ['batch.js', 'index.js', 'integrator.js', 'metadata.js', 'model.js']);
  for (const f of files) {
    const text = fs.readFileSync(path.join(SRC, f), 'utf8');
    const specifiers = [...text.matchAll(/^\s*(?:import|export)\b[^'"]*?\bfrom\s*['"]([^'"]+)['"]/gm)].map((m) => m[1]);
    for (const s of specifiers) assert.match(s, /^\.\/(batch|index|integrator|metadata|model)\.js$/, `${f} imports ${s}`);
    assert.doesNotMatch(text, /\b(require\s*\(|import\s*\(|document\.|window\.|globalThis\.)/, `${f} uses a global or a dynamic import`);
    assert.match(text, /MIT open-source license/, `${f} lacks the license header`);
  }
});

// ------------------------------------------------------ RoadRunner reference
test('reference file is present', () => {
  assert.ok(REF, 'data/kinetics_reference.json is missing: run tests/make_kinetics_reference.py');
  assert.ok(REF.cases.length >= 18);
  assert.equal(REF.meta.integrator.name, 'cvode');
});

test('model defaults equal the Antimony values RoadRunner reports', () => {
  need(REF, 'kinetics_reference.json');
  const js = K.DEFAULT_PARAMETERS;
  for (const [id, value] of Object.entries(REF.defaults)) {
    if (/Delay$/.test(id)) continue;                 // FeedSpike event delays, 0
    assert.ok(id in js, `model constant ${id} is missing from DEFAULT_PARAMETERS`);
    assert.equal(js[id], value, `default of ${id}`);
  }
  for (const id of Object.keys(js)) assert.ok(id in REF.defaults, `${id} is not a constant of the RoadRunner model`);
  // This is the check that covers the constants the trajectories barely feel (WEAKLY_IDENTIFIED,
  // which the negative control only catches when 10 % off): every one is compared here, exactly.
  for (const id of WEAKLY_IDENTIFIED) assert.equal(js[id], REF.defaults[id], `default of ${id}`);
  assert.ok(Object.keys(REF.defaults).length >= 70, `${Object.keys(REF.defaults).length} constants compared`);
});

test('rate laws and assignment rules: pointwise equal to RoadRunner at its own states', (t) => {
  need(REF, 'kinetics_reference.json');
  // Independent of the integrator: feed RoadRunner's state rows to the port's
  // right-hand side and compare every reaction rate and rule it stored.
  const STATE = ['[s_glu]', '[s_pyr]', '[s_acetate]', '[s_acetald]', '[s_EtOH]', '[x]', '[s_AL]',
    '[s_DHI]', '[s_KIV]', '[s_isobutald]', '[s_IBO]', 'X_a', 'X_AcDH'];
  const RULES = { qO2: 'qO2', f_O2: 'f_O2', qCO2: 'qCO2', OUR_demand: 'OUR_demand', OUR_gated: 'OUR_gated',
    OUR_committed: 'OUR_committed', qO2_TCA_growth_only: 'qO2_TCA_growth_only', curr_a: 'a' };
  const reactions = K.RATE_IDS.filter((id) => /^r\d+$/.test(id));
  assert.deepEqual(reactions, ['r1', 'r2', 'r3', 'r4', 'r5', 'r6', 'r7', 'r8', 'r9', 'r10', 'r11',
    'r13', 'r14', 'r15', 'r16', 'r17']);
  let worst = 0, where = '', nChecked = 0, nCases = 0;
  const y = new Float64Array(K.N_STATE);
  for (const c of REF.cases) {
    if (!c.columns.r1) continue;
    nCases++;
    const model = K.createModel(K.normalizeInputs(c.inputs).parameters);
    const cols = c.columns;
    const scale = {};
    for (const id of [...reactions, ...Object.keys(RULES)]) scale[id] = rangeOf(cols[id]).big;
    for (let i = 0; i < c.t.length; i++) {
      STATE.forEach((name, k) => { y[k] = cols[name][i]; });
      model.setAerobic(cols.is_aerobic[i]);
      const env = cols.curr_env[i];
      const R = model.rates(y);
      const check = (id, value) => {
        if (scale[id] === 0) { assert.ok(value === 0, `${c.id} ${id} = ${value}`); return; }
        const d = Math.abs(value - cols[id][i]) / scale[id];
        nChecked++;
        if (d > worst) { worst = d; where = `${c.id} ${id} t=${c.t[i]}`; }
      };
      for (const id of reactions) check(id, R[K.RATE_INDEX[id]] * env);   // RoadRunner rates are extensive
      for (const [name, id] of Object.entries(RULES)) check(name, R[K.RATE_INDEX[id]]);
    }
  }
  t.diagnostic(`${nChecked} values in ${nCases} cases; worst deviation ${worst.toExponential(2)} of the column maximum (${where})`);
  assert.ok(nCases >= 3);
  // the reference states are rounded to 9 digits; the stiff pools amplify that
  assert.ok(worst < 2e-5, `rate laws differ from RoadRunner: ${worst} at ${where}`);
});

/** One reference case: the port against RoadRunner's rows, events and results. Returns a summary line. */
function checkReferenceCase(c, t, repeats = 5, tight = TIGHT) {
    const e = c.expected;
    const [ms, out] = minTime(() => K.simulateBatch(c.inputs), repeats);
    const n = c.inputs.options.n_points;
    const dt = c.inputs.feeding.tau_max / (n - 1);

    assert.equal(out.status, expectedStatus(c), out.message);
    assert.equal(out.ok, out.status === 'ok');
    // A run whose volume runs away (thousands of times the charge) is abandoned where the guard
    // trips; the rows computed until then are returned and compared, nothing after them.
    const cut = out.t.length < n;
    if (cut) {
      assert.equal(out.status, 'volume_ratio_exceeded', 'only a runaway volume cuts a run short');
      assert.ok(out.t.length >= 1 && out.message.length > 10);
    } else assert.equal(out.t.length, n);
    for (let i = 0; i < c.rows.length; i++) {
      if (c.rows[i] < out.t.length) assert.ok(Math.abs(out.t[c.rows[i]] - c.t[i]) < 1e-9 * Math.max(1, c.t[i]), 'output grid');
    }

    // ---- trajectories ----------------------------------------------------
    const near = discontinuityFilter(e);
    const skip = (row) => row >= out.t.length || near(row);
    let guardWorst = 0;
    let worst = 0, where = '';
    let compared = 0;
    for (const [name, ref] of Object.entries(c.columns)) {
      const isRate = /^r\d+$/.test(name);
      const key = isRate ? name : VAR_TO_KEY[name];
      if (!key) continue;                    // OUR_gated etc.: checked in the rate-law test
      assert.ok(out.series[key], `series ${key} is missing`);
      const jsAt = isRate ? (row) => out.series[key][row] * out.series.volume[row] : (row) => out.series[key][row];
      const stored = e.column_range?.[name];
      const full = stored && stored[0] !== null && stored[1] !== null ? stored : undefined;
      const { worst: w, at } = worstDeviation(jsAt, ref, c.rows, skip, 2e-6, full);
      compared++;
      if (w > worst) { worst = w; where = `${name} at t = ${c.t[at]} h`; }
      assert.ok(w <= LIMIT, `${name}: ${(100 * w).toFixed(4)} % of range at t = ${c.t[at]} h (limit 0.5 %)`);
      // regression guard; a nearly flat series is judged against 1e-4 of its magnitude
      const guard = worstDeviation(jsAt, ref, c.rows, skip, 1e-4, full);
      assert.ok(guard.worst <= tight, `accuracy regression in ${name}: ${(100 * guard.worst).toFixed(5)} % at t = ${c.t[guard.at]} h`);
      guardWorst = Math.max(guardWorst, guard.worst);
    }
    // (the range audit stores the state, the bookkeeping and the oxygen uptake: 19 series)
    assert.ok(compared >= (c.group ? 19 : 24), `too few series compared (${compared})`);
    if (cut) {
      // the spikes fired before the run was abandoned are RoadRunner's
      const refSpikes = e.spike_times.flatMap((ts, i) => Array(e.spike_counts?.[i] ?? 1).fill(ts));
      assert.ok(out.events.spikes.length >= 1 && out.events.spikes.length <= refSpikes.length);
      out.events.spikes.forEach((ts, i) => assert.ok(Math.abs(ts - refSpikes[i]) <= dt * 1.000001, `spike ${i + 1} at ${ts} vs ${refSpikes[i]}`));
      t.diagnostic(`worst ${(100 * worst).toExponential(2)} % of range (${where}) over the ${out.t.length} rows before the volume guard stopped the run `
        + `(RoadRunner goes on to ${e.column_range ? e.column_range.curr_env[0] + e.column_range.curr_env[1] : '?'}x the charge); ${out.events.spikes.length} spikes; ${ms.toFixed(1)} ms`);
      return { id: c.id, ms, worst, guardWorst, steps: out.stats.steps, runs: out.stats.kinetic_runs, exact: true, status: out.status, cut };
    }

    // ---- tau, spikes, aeration ---------------------------------------------
    assert.ok(Math.abs(out.results.tau - e.tau) <= dt * 1.000001, `tau ${out.results.tau} vs ${e.tau}`);
    assert.equal(out.events.tau, out.results.tau);
    assert.equal(out.results.tau_update_success, e.tau_update_success);
    assert.equal(out.results.n_spikes, e.n_spikes, 'spike count at tau');
    assert.equal(out.series.n_spikes[n - 1], e.n_spikes_end, 'spike count of the accepted run');
    assert.equal(out.results.cap_accepted, e.n_spikes_end);
    assert.equal(out.stats.kinetic_runs, e.n_kinetic_runs, 'runs of the reduce-then-retry loop');
    // the reference lists the output rows in which the spike count rises (and, in the range
    // audit, by how much: with a hairline band two spikes can fall into one row); the port
    // lists one row time per spike
    const refSpikes = e.spike_times.flatMap((ts, i) => Array(e.spike_counts?.[i] ?? 1).fill(ts));
    assert.equal(out.events.spikes.length, refSpikes.length, 'spikes of the accepted run');
    out.events.spikes.forEach((ts, i) => assert.ok(Math.abs(ts - refSpikes[i]) <= dt * 1.000001, `spike ${i + 1} at ${ts} vs ${refSpikes[i]}`));
    assert.equal(out.events.spike_times.length, e.n_spikes_end);
    out.events.spike_times.forEach((ts, i) => assert.ok(ts <= out.events.spikes[i] + 1e-9 && ts > out.events.spikes[i] - dt - 1e-9, 'event instant lies in the step before its row'));
    assert.ok(Math.abs(out.results.aeration_end - e.tau_stop_aeration) <= dt * 1.000001, 'end of aeration');
    assert.equal(out.events.aeration_end, out.results.aeration_end);
    assert.ok(relDiff(out.results.cumulative_O2, e.cumulative_O2, 1e-6) <= RESULT_LIMIT, `cumulative O2 ${out.results.cumulative_O2} vs ${e.cumulative_O2}`);
    const exact = out.results.tau_index === e.tau_index;

    // ---- results at tau (definitions of kinetic_optimization.OBJECTIVE_REGISTRY)
    if (exact) {
      const a = e.at_tau;
      const pairs = {
        ethanol_titer: a['[s_EtOH]'], isobutanol_titer: a['[s_IBO]'],
        ethanol_yield: a.y_EtOH_glu_added, isobutanol_yield: a.y_IBO_glu_added,
        ethanol_productivity: a.prod_EtOH,
        isobutanol_productivity: a.time > 0 ? a['[s_IBO]'] / a.time : 0,
        cell_density: a['[x]'], active_cell_density: a.curr_a, glucose_residual: a['[s_glu]'],
        acetate: a['[s_acetate]'], volume_ratio: a.curr_env,
        ethanol_yield_consumed: a.y_EtOH_glu_consumed, isobutanol_yield_consumed: a.y_IBO_glu_consumed,
      };
      if (a.y_EtOH_IBO_glu_added !== undefined) pairs.combined_yield = a.y_EtOH_IBO_glu_added;
      for (const [key, ref] of Object.entries(pairs)) {
        if (ref === null || ref === undefined) continue;
        // values that are numerically zero at tau (spent pools) compare absolutely
        const floor = /titer|residual|acetate|density/.test(key) ? 1e-4 : 1e-6;
        assert.ok(relDiff(out.results[key], ref, floor) <= RESULT_LIMIT, `${key}: ${out.results[key]} vs ${ref}`);
      }
    }
    t.diagnostic(`worst ${(100 * worst).toExponential(2)} % of range (${where}); tau ${out.results.tau.toFixed(4)} h `
      + `(RoadRunner ${e.tau.toFixed(4)}${exact ? ', same row' : ''}); ${out.results.n_spikes} spikes; `
      + `${out.stats.kinetic_runs} kinetic run(s), ${out.stats.steps} steps, ${ms.toFixed(1)} ms`);
    return { id: c.id, ms, worst, guardWorst, steps: out.stats.steps, rhs: out.stats.rhs_evaluations, runs: out.stats.kinetic_runs, exact, status: out.status, cut };
}

const summary = [];
for (const c of REF?.cases ?? []) {
  test(`reference case ${c.id}`, (t) => { summary.push(checkReferenceCase(c, t)); });
}

test('cost of the reference calls: bounded work in every case (wall-clock budgets: npm run bench)', (t) => {
  need(REF, 'kinetics_reference.json');
  // cases whose comparison failed are reported by their own test; this one looks at the rest
  assert.ok(summary.length > 0, 'no reference case completed');
  const slowest = summary.reduce((a, b) => (b.ms > a.ms ? b : a));
  const single = summary.filter((s) => s.runs === 1);
  const slowestSingle = single.reduce((a, b) => (b.ms > a.ms ? b : a));
  const busiest = summary.reduce((a, b) => (b.rhs > a.rhs ? b : a));
  const busiestSingle = single.reduce((a, b) => (b.rhs > a.rhs ? b : a));
  t.diagnostic(`most work ${busiest.rhs} right-hand-side evaluations (${busiest.id}, ${busiest.runs} kinetic runs); `
    + `single run ${busiestSingle.rhs} (${busiestSingle.id}); `
    + `slowest call here ${slowest.ms.toFixed(1)} ms (${slowest.id}); slowest single run ${slowestSingle.ms.toFixed(1)} ms; `
    + `median ${summary.map((s) => s.ms).sort((a, b) => a - b)[summary.length >> 1].toFixed(1)} ms`);
  for (const s of summary) assert.ok(s.rhs < REFERENCE_WORK, `${s.id}: ${s.rhs} right-hand-side evaluations`);
  for (const s of single) assert.ok(s.rhs < SINGLE_RUN_WORK, `${s.id}: ${s.rhs} right-hand-side evaluations in one run`);
  for (const s of summary) wallClock(s.ms, BUDGET_MS, s.id);
  for (const s of single) wallClock(s.ms, BUDGET_MS / 2, `${s.id} (single run)`);
});

test('tau lands on RoadRunner\'s row in every reference case', () => {
  need(REF, 'kinetics_reference.json');
  assert.equal(summary.length, REF.cases.length, 'a reference case did not complete (see its own test)');
  assert.deepEqual(summary.filter((s) => !s.exact).map((s) => s.id), []);
});

test('harvestConditioning: a harvest decided by the fifth digit of the charge is flagged, a sharp one is not', () => {
  need(PLANT, 'plant_data.json');
  // Scenario A as a plain batch at a glucose target of 340 g/L: the culture stalls after about
  // 250.5 g/L, so glucose levels off at 89.50 g/L, on the boundary of the harvest rule (glucose
  // rounded to whole g/L). Two charges 0.0046 g/L apart (the fermentation lab's former charge
  // and the flowsheet's, simulation-fidelity review round 2) are harvested 47 h apart, here as
  // in RoadRunner (63.423 h on the first, 110.39 h in the flowsheet run on the second).
  const base = K.inputsFromScenario(PLANT.scenarios.A, { replay: false });
  const gap = base.feeding.target_conc - base.feeding.threshold_conc;
  const plain = (s_glu, target) => K.simulateBatch({
    ...base,
    initial: { ...base.initial, s_glu, x: 0.005342415761050379 },
    feeding: { ...base.feeding, target_conc: target, threshold_conc: target - gap, max_n_spikes: 0 },
  });
  const early = plain(339.9662, 340), late = plain(339.9616, 340);
  assert.equal(early.status, 'ok');
  assert.equal(late.status, 'ok');
  assert.ok(Math.abs(early.results.tau - 63.423) < 0.01, `tau ${early.results.tau}`);
  assert.ok(Math.abs(late.results.tau - 110.390) < 0.01, `tau ${late.results.tau}`);
  assert.ok(Math.abs(early.results.ethanol_titer - late.results.ethanol_titer) < 0.005 * late.results.ethanol_titer,
    `the same stalled batch: ${early.results.ethanol_titer} and ${late.results.ethanol_titer} g/L ethanol`);
  for (const out of [early, late]) {
    const c = K.harvestConditioning(out);
    assert.equal(c.ill, true);
    assert.equal(c.variable, 'glucose');
    assert.equal(c.decimals, 0);
    assert.equal(c.boundary, 89.5);
    assert.ok(Math.abs(c.level - 89.5) < 0.005, `levels off at ${c.level}`);
    assert.equal(c.row, out.results.tau_index);
    assert.equal(c.tau, out.results.tau);
    // both harvests are among the candidates of either run
    assert.equal(c.candidates.length, 2);
    assert.equal(c.candidates.filter((x) => x.own).length, 1);
    for (const tau of [early.results.tau, late.results.tau]) {
      assert.ok(c.candidates.some((x) => tau >= x.from - 1e-9 && tau <= x.to + 1e-9), `${tau} h is not a candidate`);
    }
    assert.ok(c.candidates[0].to < 70 && c.candidates[1].from > 95);
    assert.equal(c.low, c.candidates[0].from);
    assert.equal(c.high, c.candidates[1].to);
    assert.ok(Math.abs(c.span - (c.high - c.low)) < 1e-12 && c.span > 40);
    assert.ok(c.rows.includes(out.results.tau_index) && c.rows.every((row, k) => k === 0 || row > c.rows[k - 1]));
    // the test is a perturbation of the rounding decision: none, no finding
    assert.equal(K.harvestConditioning(out, { shift: 0 }).ill, false);
    // "material" is a fraction of the batch time
    assert.equal(K.harvestConditioning(out, { material: 1 }).ill, false);
  }
  assert.equal(early.results.tau > 0 && K.harvestConditioning(early, { shift: 1e-4 }).ill, false, 'a shift smaller than the distance to the boundary');
  // a charge that leaves the residual off the boundary (89.80 g/L): one harvest
  const sharp = plain(340.26156, 340.3);
  const c = K.harvestConditioning(sharp);
  assert.equal(c.ill, false);
  assert.equal(c.candidates.length, 1);
  assert.ok(c.span < 0.5 && Math.abs(c.level - c.boundary) > 0.2);
  // the plant's own batch of every scenario
  for (const [id, scenario] of Object.entries(PLANT.scenarios)) {
    const out = K.simulateBatch(K.inputsFromScenario(scenario, { replay: false }));
    const own = K.harvestConditioning(out);
    assert.equal(own.ill, false, `${id}: ${JSON.stringify(own.candidates)}`);
    assert.ok(own.span < 0.05 * own.tau, `${id}: span ${own.span} h of ${own.tau} h`);
  }
  // nothing to judge: no harvest, a failed run, another harvest policy
  assert.equal(K.harvestConditioning(null), null);
  assert.equal(K.harvestConditioning({}), null);
  assert.equal(K.harvestConditioning(K.simulateBatch({ ...base, feeding: { ...base.feeding, threshold_conc: 0 } })), null);
  const fixed = K.simulateBatch({ ...base, options: { ...base.options, tau_update_policy: null } });
  assert.equal(K.harvestConditioning(fixed), null);
});

// ------------------------------------------------------------ negative control
// The comparison above must be able to fail. Every adjustable constant of the model is moved by
// 0.1 % in turn and the port, run with that constant, is compared with the stored RoadRunner rows
// exactly as above: at least one reference case has to reject it. This is what the sparse rows of
// the reference file must preserve (the rows where a trajectory turns sharply are stored for
// this: a pool running out half a row later is where most constants show).
//
// Eight constants are too weakly identified for that: over all rows of all 21 runs their 0.1 %
// effect stays below the 0.025 % regression guard (measured 0.004 to 0.03 % of a series' range, on
// the full 1000-row trajectories as well as on the stored rows), so no comparison at this guard
// can see it. They are named here, not skipped silently, and must be caught when 10 % off.
const WEAKLY_IDENTIFIED = ['K_1h', 'K_4', 'K_7', 'k_9', 'K_9', 'k_10ia', 'P_10a', 'k_17ia'];
const quietContext = { diagnostic() {} };
function firstCaseThatRejects(cases, id, factor, tight) {
  for (const c of cases) {
    const base = c.inputs.parameters[id] ?? K.DEFAULT_PARAMETERS[id];
    if (!(base > 0)) continue;
    const off = { ...c, inputs: { ...c.inputs, parameters: { ...c.inputs.parameters, [id]: base * factor } } };
    try { checkReferenceCase(off, quietContext, 1, tight); } catch { return c.id; }
  }
  return null;
}

test('negative control: a rate constant 0.1 % off is caught by the reference comparison', (t) => {
  need(REF, 'kinetics_reference.json');
  const ids = K.PARAMETERS.filter((p) => p.adjustable).map((p) => p.id);
  for (const id of WEAKLY_IDENTIFIED) assert.ok(ids.includes(id), `${id} is a constant of the model`);
  // the unperturbed port passes every case (otherwise "rejected" below would prove nothing)
  for (const c of REF.cases) checkReferenceCase(c, quietContext, 1, TIGHT);
  const caught = [], missed = [], weak = [];
  for (const id of ids) {
    if (WEAKLY_IDENTIFIED.includes(id)) {
      const by = firstCaseThatRejects(REF.cases, id, 1.1, TIGHT);
      if (by) weak.push(`${id} (${by})`); else missed.push(`${id} x 1.1`);
      continue;
    }
    const by = firstCaseThatRejects(REF.cases, id, 1.001, TIGHT);
    if (by) caught.push(id); else missed.push(`${id} x 1.001`);
  }
  t.diagnostic(`${caught.length} of ${ids.length} constants rejected when 0.1 % off; `
    + `${weak.length} weakly identified ones rejected when 10 % off: ${weak.join(', ')}`);
  assert.deepEqual(missed, [], 'constants whose perturbation no reference case rejects');
  assert.ok(caught.length >= 60, `${caught.length} constants caught at 0.1 %`);
});

// ------------------------------------------------- range audit (every slider end)
test('range audit file is present and made with the reference integrator', () => {
  assert.ok(AUDIT, 'data/kinetics_range_audit.json is missing: run tests/make_range_audit_cases.mjs, then tests/make_kinetics_reference.py --audit');
  assert.ok(AUDIT.cases.length >= 150, `${AUDIT.cases.length} cases`);
  assert.equal(AUDIT.meta.integrator.name, 'cvode');
  assert.equal(new Set(AUDIT.cases.map((c) => c.id)).size, AUDIT.cases.length, 'case ids are unique');
});

// Regression guard of the audit: 0.1 % of a series' range, five times inside the contract. The
// guard of the reference cases (0.025 %) is calibrated on those 26 batches; at the ends of the
// ranges a trace pool can sit just above it (the summary below reports how many do).
const AUDIT_TIGHT = 0.001;
const auditSummary = [];
const AUDIT_GROUPS = [...new Set((AUDIT?.cases ?? []).map((c) => c.group ?? 'other'))];
for (const group of AUDIT_GROUPS) {
  const cases = AUDIT.cases.filter((c) => (c.group ?? 'other') === group);
  test(`range audit, ${group}: ${cases.length} RoadRunner runs`, async (t) => {
    for (const c of cases) {
      await t.test(c.id, (tt) => { auditSummary.push({ group, ...checkReferenceCase(c, tt, 1, AUDIT_TIGHT) }); });
    }
  });
}

test('range audit: every case agrees with RoadRunner; tau lands on its row', (t) => {
  need(AUDIT, 'kinetics_range_audit.json');
  assert.equal(auditSummary.length, AUDIT.cases.length);
  const worst = auditSummary.reduce((a, b) => (b.worst > a.worst ? b : a));
  const offRow = auditSummary.filter((s) => !s.exact);
  const statuses = {};
  for (const s of auditSummary) statuses[s.status] = (statuses[s.status] ?? 0) + 1;
  const aboveGuard = auditSummary.filter((s) => s.guardWorst > TIGHT);
  t.diagnostic(`${auditSummary.length} cases; statuses ${JSON.stringify(statuses)}; worst trajectory deviation `
    + `${(100 * worst.worst).toExponential(2)} % of range (${worst.id}); tau one output row away from RoadRunner in ${offRow.length} `
    + `case(s)${offRow.length ? `: ${offRow.map((s) => s.id).join(', ')}` : ''}; ${auditSummary.filter((s) => s.cut).length} runaway-volume run(s) `
    + `compared up to the guard; above the ${100 * TIGHT} % guard of the reference cases: ${aboveGuard.length ? aboveGuard.map((s) => `${s.id} (${(100 * s.guardWorst).toFixed(4)} %)`).join(', ') : 'none'}`);
  assert.ok(aboveGuard.length <= 2, `${aboveGuard.length} cases above the guard of the reference cases`);
  // a tau one row off is inside the stated tolerance of tau (one output step), but it must stay rare
  assert.ok(offRow.length <= Math.ceil(0.02 * auditSummary.length), `${offRow.length} cases with tau on a neighbouring row`);
});

// ------------------------------------------ the spike threshold cannot be zero
// With a threshold of 0 g/L the spike fires when glucose "reaches" a level it only approaches
// asymptotically: RoadRunner's CVODE fires on integration noise, this port on its own, and the
// two disagree by up to four output rows (2.8 % in tau, 1.1 % in titer, simulation-fidelity
// review, round 1). From 0.001 g/L upward they agree to the printed digits; the minimum is 0.01.
test('spike threshold: zero (or anything under the minimum) is refused when spikes are allowed', () => {
  assert.equal(K.MIN_SPIKE_THRESHOLD, 0.01);
  const meta = K.OPERATING_VARIABLES.find((p) => p.id === 'threshold_conc');
  assert.equal(meta.min, K.MIN_SPIKE_THRESHOLD, 'the suggested range starts at the minimum');
  assert.match(meta.meaning, /zero/i, 'the description says why it cannot be zero');
  for (const threshold of [0, 1e-12, 0.001, 0.0099, -1]) {
    for (const cap of [1, 5, 50]) {
      const out = K.simulateBatch({ feeding: { threshold_conc: threshold, max_n_spikes: cap } });
      assert.equal(out.status, 'invalid_input', `threshold ${threshold}, cap ${cap}`);
      assert.equal(out.ok, false);
      if (threshold >= 0) assert.match(out.message, /at least 0\.01 g\/L/);
      assert.equal(out.t.length, 0, 'no trajectory is returned');
    }
  }
  // the four combinations of the review, at zero
  for (const c of (AUDIT?.cases ?? []).filter((k) => k.group === 'threshold')) {
    const zero = K.simulateBatch({ ...c.inputs, feeding: { ...c.inputs.feeding, threshold_conc: 0 } });
    assert.equal(zero.status, 'invalid_input', c.id);
    assert.equal(c.inputs.feeding.threshold_conc, K.MIN_SPIKE_THRESHOLD, `${c.id} is run at the minimum`);
  }
  assert.ok(!AUDIT || AUDIT.cases.filter((k) => k.group === 'threshold').length >= 4, 'threshold cases at the minimum are in the audit');
  // at the minimum, and without spikes (the threshold is then never read), the batch runs
  assert.equal(K.simulateBatch({ feeding: { threshold_conc: K.MIN_SPIKE_THRESHOLD, max_n_spikes: 5 } }).status, 'ok');
  const plain = K.simulateBatch({ feeding: { threshold_conc: 0, max_n_spikes: 0 } });
  assert.equal(plain.status, 'ok', plain.message);
  assert.equal(plain.results.n_spikes, 0);
});

test('a 500-point, 120 h batch (the interactive case) is cheap: bounded work (a few ms)', (t) => {
  const inputs = { options: { n_points: 500, diagnostics: false }, feeding: { spike_retry: false, max_n_spikes: 7 } };
  K.simulateBatch(inputs);
  const [ms, out] = minTime(() => K.simulateBatch(inputs), 9);
  assert.equal(out.status, 'ok');
  assert.equal(out.t.length, 500);
  t.diagnostic(`${out.stats.rhs_evaluations} right-hand-side evaluations, ${out.stats.steps} steps, ${ms.toFixed(1)} ms here`);
  assert.ok(out.stats.rhs_evaluations < INTERACTIVE_WORK, `${out.stats.rhs_evaluations} right-hand-side evaluations`);
  wallClock(ms, 30, 'interactive batch');
});

test('tolerance: results converge as rtol is tightened', (t) => {
  need(REF, 'kinetics_reference.json');
  const c = REF.cases.find((k) => k.id === 'A_fed_batch');
  const skip = discontinuityFilter(c.expected);
  const line = [];
  let previous = Infinity;
  for (const rtol of [1e-4, 1e-5, 1e-6, 1e-7]) {
    const [ms, out] = minTime(() => K.simulateBatch({ ...c.inputs, options: { ...c.inputs.options, rtol } }), 3);
    let worst = 0;
    for (const name of ['[s_glu]', '[s_EtOH]', '[x]', '[s_acetate]', '[s_pyr]', '[s_acetald]', 'X_a', 'X_AcDH']) {
      worst = Math.max(worst, worstDeviation((row) => out.series[VAR_TO_KEY[name]][row], c.columns[name], c.rows, skip, 2e-6).worst);
    }
    line.push(`rtol ${rtol}: ${(100 * worst).toExponential(1)} % in ${ms.toFixed(1)} ms`);
    assert.ok(worst <= LIMIT, `rtol ${rtol}: ${worst}`);
    assert.ok(worst < previous * 1.5, 'error does not grow when the tolerance is tightened');
    previous = worst;
  }
  t.diagnostic(line.join('; '));
});

// -------------------------------------------------------------- sanity tests
test('carbon balance closes (model stoichiometry conserves carbon)', (t) => {
  need(REF, 'kinetics_reference.json');
  let worst = 0;
  for (const c of REF.cases) {
    if (c.inputs.parameters.D > 0) continue;       // outflow carries carbon away
    const out = K.simulateBatch(c.inputs);
    for (const v of out.series.carbon_recovery) worst = Math.max(worst, Math.abs(v - 1));
    assert.ok(Math.abs(out.results.carbon_recovery - 1) < 0.005);
  }
  t.diagnostic(`largest |carbon recovery - 1| over all rows of all cases: ${(100 * worst).toFixed(3)} %`);
  // the stoichiometric coefficients have 3 digits: closure to a few 0.01 %
  assert.ok(worst < 0.005, `carbon recovery off by ${worst}`);
});

test('reaction stoichiometry in the metadata conserves carbon', () => {
  const CF = { ...K.CARBON_FRACTION, Red: 0 };
  for (const r of K.REACTIONS) {
    const species = [...Object.keys(r.reactants), ...Object.keys(r.products)];
    if (species.some((s) => !(s in CF))) continue;           // r9-r11 act on biomass fractions
    const carbon = (side) => Object.entries(side).reduce((sum, [s, c]) => sum + CF[s] * c, 0);
    const cin = carbon(r.reactants), cout = carbon(r.products);
    assert.ok(Math.abs(cout - cin) / cin < 0.01, `${r.id}: carbon in ${cin.toFixed(4)}, out ${cout.toFixed(4)}`);
  }
});

test('monotone quantities are monotone; nothing goes negative', () => {
  need(REF, 'kinetics_reference.json');
  for (const c of REF.cases) {
    const out = K.simulateBatch(c.inputs);
    const s = out.series, n = out.t.length;
    const batch = !(c.inputs.parameters.D > 0);
    const nonDecreasing = (name, values, tol) => {
      for (let i = 1; i < n; i++) assert.ok(values[i] >= values[i - 1] - tol, `${c.id}: ${name} decreases at row ${i}`);
    };
    for (let i = 1; i < n; i++) assert.ok(out.t[i] > out.t[i - 1]);
    nonDecreasing('n_spikes', s.n_spikes, 0);
    nonDecreasing('volume', s.volume, 0);
    nonDecreasing('feed volume', s.feed_volume_added, 0);
    nonDecreasing('CO2 evolved', s.CO2_evolved, 1e-9);   // (qO2 is a redox balance and may be negative)
    nonDecreasing('glucose fed', s.glucose_fed, 0);
    nonDecreasing('aeration off', s.aerobic.map((v) => -v), 0);
    if (batch) {
      // total biomass (growth is never negative) and glucose consumed
      nonDecreasing('cell mass', s.cells.map((v, i) => v * s.volume[i]), 1e-9);
      nonDecreasing('glucose consumed', s.glucose_fed.map((v, i) => v - s.glucose[i] * s.volume[i]), 1e-7);
    }
    for (const key of CONCENTRATIONS) for (const v of s[key]) assert.ok(v >= -1e-9, `${c.id}: ${key} = ${v}`);
    for (const key of ['active_fraction', 'acdh_fraction', 'f_O2']) {
      for (const v of s[key]) assert.ok(v >= -1e-12 && v <= 1 + 1e-12, `${c.id}: ${key} = ${v}`);
    }
    for (const v of s.aerobic) assert.ok(v === 0 || v === 1);
    // oxygen is only taken up while aeration is on, and never beyond the transfer limit
    for (let i = 0; i < n; i++) {
      if (s.aerobic[i] === 0) assert.ok(s.qO2[i] === 0, `${c.id}: qO2 = ${s.qO2[i]} without air`);
      assert.ok(s.OUR_demand[i] * s.f_O2[i] <= s.OTR_max[i] * (1 + 1e-9) || s.f_O2[i] === 1);
    }
  }
});

test('positivity: a step cannot jump over the zero of an even rate law (pyruvate through r3)', () => {
  need(REF, 'kinetics_reference.json');
  // r3 ~ pyr^4/(pyr^4 + K_3) has the same value at +pyr and -pyr. With ALS off and
  // a weak Pdc, pyruvate piles up and then drains at full rate into that zero; a
  // step that lands beyond it would pass the error test and keep draining
  // (found in the fermentation lab: -122 g/L pyruvate, 145 g/L ethanol, yield 0.73).
  const c = REF.cases.find((k) => k.id === 'opt_PI_TRY_informed_no_ALS');
  assert.ok(c, 'reference case opt_PI_TRY_informed_no_ALS is missing');
  const out = K.simulateBatch(c.inputs);
  assert.equal(out.status, 'ok', out.message);
  assert.ok(Math.max(...out.series.pyruvate) > 50, 'pyruvate should pile up in this case');
  for (const key of CONCENTRATIONS) assert.ok(Math.min(...out.series[key]) >= -1e-9, `${key} went negative`);
  const last = out.t.length - 1;
  assert.ok(out.series.ethanol_yield[last] < 0.511, `ethanol yield ${out.series.ethanol_yield[last]}`);
  const end = c.expected.end_state;
  assert.ok(Math.abs(out.series.ethanol[last] - end['[s_EtOH]']) < 0.05, `ethanol at the end ${out.series.ethanol[last]} vs ${end['[s_EtOH]']}`);
  assert.ok(Math.abs(out.series.pyruvate[last] - end['[s_pyr]']) < 1e-4, `pyruvate at the end ${out.series.pyruvate[last]}`);
});

test('stiffness: the fast pools relax in seconds, the batch takes days', (t) => {
  need(REF, 'kinetics_reference.json');
  // Spectral radius of the Jacobian (power iteration on a finite-difference
  // Jacobian) along the trajectory: the reason an implicit, L-stable
  // integrator is used. An explicit Runge-Kutta step is stable only for
  // h < ~3.3/|lambda| (Dormand-Prince), so such a method needs at least
  // integral(|lambda| dt)/3.3 steps whatever the accuracy asked for.
  const lines = [];
  for (const id of ['A_fed_batch', 'B_batch', 'aerobic_O2_limited']) {
    const c = REF.cases.find((k) => k.id === id);
    const cfg = K.normalizeInputs(c.inputs);
    // one kinetic run: the accepted spike cap, no retry
    const out = K.simulateBatch({ ...c.inputs, feeding: { ...c.inputs.feeding, max_n_spikes: c.expected.n_spikes_end, spike_retry: false } });
    assert.equal(out.stats.kinetic_runs, 1);
    const model = K.createModel(cfg.parameters);
    const keys = ['glucose', 'pyruvate', 'acetate', 'acetaldehyde', 'ethanol', 'cells', 'acetolactate',
      'dihydroxyisovalerate', 'ketoisovalerate', 'isobutyraldehyde', 'isobutanol', 'active_fraction', 'acdh_fraction'];
    const nd = K.N_DYN;
    let rhoMax = 0, tAt = 0, explicitSteps = 0;
    const stride = 10;
    const y = new Float64Array(K.N_STATE), f0 = new Float64Array(K.N_STATE), f1 = new Float64Array(K.N_STATE);
    for (let row = stride; row < out.t.length; row += stride) {
      keys.forEach((k, i) => { y[i] = out.series[k][row]; });
      model.setAerobic(out.series.aerobic[row]); model.setVolume(out.series.volume[row]);
      model.rhs(y, f0);
      const J = new Float64Array(nd * nd);
      for (let j = 0; j < nd; j++) {
        const keep = y[j], d = Math.sqrt(1e-16 * Math.max(1e-5, Math.abs(keep)));
        y[j] = keep + d; model.rhs(y, f1); y[j] = keep;
        for (let i = 0; i < nd; i++) J[i * nd + j] = (f1[i] - f0[i]) / d;
      }
      let v = new Float64Array(nd).fill(1), rho = 0;
      for (let it = 0; it < 200; it++) {
        const w = new Float64Array(nd);
        for (let i = 0; i < nd; i++) for (let j = 0; j < nd; j++) w[i] += J[i * nd + j] * v[j];
        rho = Math.hypot(...w);
        if (!(rho > 0)) break;
        for (let i = 0; i < nd; i++) w[i] /= rho;
        v = w;
      }
      if (rho > rhoMax) { rhoMax = rho; tAt = out.t[row]; }
      explicitSteps += rho * (out.t[row] - out.t[row - stride]) / 3.3;
    }
    lines.push(`${id}: |lambda|max ${rhoMax.toExponential(2)} /h at ${tAt.toFixed(1)} h (time constant ${(3600 / rhoMax).toPrecision(2)} s); `
      + `an explicit RK pair needs >= ${Math.round(explicitSteps)} steps for stability, RODAS4 took ${out.stats.steps}`);
    assert.ok(rhoMax > 500, `${id}: expected a stiff system, spectral radius ${rhoMax}`);
    assert.ok(out.stats.steps < explicitSteps / 3, 'the implicit method takes far fewer steps than stability would allow an explicit one');
  }
  for (const l of lines) t.diagnostic(l);
});

test('RODAS4: order 4, dense output, stiff accuracy, pivoting', () => {
  // Prothero-Robinson: y' = lambda (y - cos t) - sin t, y(0) = 1, y = cos t
  // (time carried as a second state: the stepper is for autonomous systems).
  const run = (lambda, nSteps) => {
    const rhs = (y, d) => { d[0] = lambda * (y[0] - Math.cos(y[1])) - Math.sin(y[1]); d[1] = 1; };
    const st = K.createRodas4(2, rhs);
    st.reset(0, Float64Array.of(1, 0), 0);
    const h = 1 / nSteps;
    let denseErr = 0;
    const mid = new Float64Array(2);
    for (let i = 0; i < nSteps; i++) {
      const err = st.attempt(h);
      assert.ok(Number.isFinite(err));
      st.accept(err);
      st.dense(0.5, mid);
      denseErr = Math.max(denseErr, Math.abs(mid[0] - Math.cos(st.tOld + 0.5 * h)));
    }
    return [Math.abs(st.y[0] - Math.cos(1)), denseErr];
  };
  // non-stiff: classical order 4 for the solution, 3 for the dense output
  const [e1, d1] = run(-1, 10), [e2, d2] = run(-1, 20);
  assert.ok(e1 < 1e-6, `error ${e1}`);
  assert.ok(Math.log2(e1 / e2) > 3.6 && Math.log2(e1 / e2) < 4.6, `order ${Math.log2(e1 / e2)}`);
  assert.ok(Math.log2(d1 / d2) > 2.6, `dense output order ${Math.log2(d1 / d2)}, errors ${d1}, ${d2}`);
  // stiff (h*lambda = -50 and -25): stable and accurate with steps far above 1/|lambda|
  const [s1, sd1] = run(-1000, 20), [s2] = run(-1000, 40);
  assert.ok(s1 < 1e-6 && s2 < s1 && sd1 < 1e-4, `stiff errors ${s1}, ${s2}, dense ${sd1}`);
  // an adaptive, pivoting 3-state case against its analytic solution
  const A = [[-1001, 999, 0], [999, -1001, 0], [1, 1, -0.5]];           // eigenvalues -2, -2000, -0.5
  const lin = (y, d) => { for (let i = 0; i < 3; i++) d[i] = A[i][0] * y[0] + A[i][1] * y[1] + A[i][2] * y[2]; };
  const st = K.createRodas4(3, lin);
  st.setTolerances(1e-8, 1e-12);
  st.reset(0, Float64Array.of(2, 0, 0), 0);
  let h = st.initialStep(1), steps = 0;
  while (st.t < 1 && steps++ < 5000) {
    h = Math.min(h, 1 - st.t);
    const err = st.attempt(h);
    if (err <= 1) { st.accept(err); h = st.h; } else { st.reject(); h *= st.factorFor(err); }
  }
  const exact0 = Math.exp(-2) + Math.exp(-2000), exact1 = Math.exp(-2) - Math.exp(-2000);
  assert.ok(Math.abs(st.t - 1) < 1e-12);
  assert.ok(Math.abs(st.y[0] - exact0) < 1e-7 && Math.abs(st.y[1] - exact1) < 1e-7, `${st.y[0]} vs ${exact0}`);
  // y3' = y1 + y2 - y3/2 with y1 + y2 = 2 exp(-2t): y3 = (4/3) (exp(-t/2) - exp(-2t))
  assert.ok(Math.abs(st.y[2] - (4 / 3) * (Math.exp(-0.5) - Math.exp(-2))) < 1e-7, `${st.y[2]}`);
  assert.ok(steps < 400, `${steps} steps`);
});

// ------------------------------------------------- V406 logic, unit by unit
test('selectTauIndex follows select_tau_index of batch_reactor.py', () => {
  const t = [0, 1, 2, 3, 4, 5];
  const glu = [10, 6, 2.4, 0.6, 0.4, 0.2];
  // min at 0 decimals: first row whose rounded value equals the rounded minimum
  assert.deepEqual(K.selectTauIndex(t, glu, 6, 0, null, ['min', '[s_glu]'], 0), [4, true]);
  assert.deepEqual(K.selectTauIndex(t, glu, 6, 0, null, ['min', '[s_glu]'], 1), [5, true]);
  // numpy rounds half to even: 0.5 -> 0, 1.5 -> 2, 2.5 -> 2
  assert.deepEqual(K.selectTauIndex(t, [3, 2.5, 1.5, 0.5, 0.5, 0.5], 6, 0, null, ['min', 'x'], 0), [3, true]);
  assert.deepEqual(K.selectTauIndex(t, [9, 1.5, 2.5, 2, 3, 3], 6, 0, null, ['min', 'x'], 0), [1, true]);
  // rows before `offset` (the row of the last spike) are not searched
  assert.deepEqual(K.selectTauIndex(t, [0, 0, 9, 5, 1, 1], 6, 2, null, ['min', 'x'], 0), [4, true]);
  assert.deepEqual(K.selectTauIndex(t, [0, 9, 3, 7, 8, 8], 6, 2, null, ['max', 'x'], 0), [4, true]);
  // a variable that never moved: last row, success false
  assert.deepEqual(K.selectTauIndex(t, [5, 5.2, 5.4, 5.1, 5, 5.5], 6, 0, null, ['min', 'x'], 0), [5, false]);
  // equals: first match; none -> Python index -1 (+ offset), success false
  assert.deepEqual(K.selectTauIndex(t, glu, 6, 0, null, ['equals', 'x', 2], 0), [2, true]);
  assert.deepEqual(K.selectTauIndex(t, glu, 6, 0, null, ['equals', 'x', 50], 0), [5, false]);
  assert.deepEqual(K.selectTauIndex(t, glu, 6, 3, null, ['equals', 'x', 50], 0), [2, false]);
  // policy None: get_index_nearest_element_from_sorted_array (ties go to the later row)
  assert.deepEqual(K.selectTauIndex(t, null, 6, 0, 2.4, null, 0), [2, true]);
  assert.deepEqual(K.selectTauIndex(t, null, 6, 0, 2.5, null, 0), [3, true]);
  assert.deepEqual(K.selectTauIndex(t, null, 6, 0, 2.6, null, 0), [3, true]);
  assert.deepEqual(K.selectTauIndex(t, null, 6, 0, -1, null, 0), [0, true]);
  assert.deepEqual(K.selectTauIndex(t, null, 6, 0, 99, null, 0), [5, true]);
  assert.throws(() => K.selectTauIndex(t, glu, 6, 0, null, ['median', 'x'], 0));
});

test('a glucose spike conserves every amount and restores the target', () => {
  const out = K.simulateBatch({ feeding: { max_n_spikes: 1, spike_retry: false }, options: { n_points: 2001 } });
  assert.equal(out.status, 'ok');
  assert.equal(out.events.spike_times.length, 1);
  const s = out.series, row = out.t.findIndex((v) => v >= out.events.spike_times[0]);
  assert.equal(out.t[row], out.events.spikes[0]);
  const F = K.V406_DEFAULTS.feeding;
  // dV = env (target - threshold)/(feed - target), glucose at the trigger = threshold
  const dV = (F.target_conc - F.threshold_conc) / (F.spike_conc - F.target_conc);
  assert.ok(Math.abs(out.events.spike_volumes[0] - dV) < 1e-8, `${out.events.spike_volumes[0]} vs ${dV}`);
  assert.ok(Math.abs(s.volume[row] - (1 + dV)) < 1e-8);
  assert.ok(Math.abs(s.feed_volume_added[row] - dV) < 1e-8);
  assert.equal(s.n_spikes[row - 1], 0);
  assert.equal(s.n_spikes[row], 1);
  // glucose is back near the target one row later, never above it
  assert.ok(s.glucose[row] <= F.target_conc && s.glucose[row] > F.threshold_conc);
  // amounts are continuous through the spike (cells, ethanol), concentrations drop
  for (const key of ['cells', 'ethanol']) {
    const before = s[key][row - 1] * s.volume[row - 1], after = s[key][row] * s.volume[row];
    const slope = Math.abs(s[key][row - 1] * s.volume[row - 1] - s[key][row - 2] * s.volume[row - 2]);
    assert.ok(Math.abs(after - before) < 3 * slope + 1e-9, `${key} amount jumps at the spike`);
  }
  // the biomass fractions are intensive: not diluted
  assert.ok(Math.abs(s.active_fraction[row] - s.active_fraction[row - 1]) < 0.01);
  // glucose mass balance: fed - consumed = in the broth
  assert.ok(Math.abs(s.glucose_fed[row] - (F.target_conc + F.spike_conc * dV)) < 1e-6);
});

test('SBML event rule: a trigger that is already true at t = 0 does not fire', () => {
  const base = { feeding: { target_conc: 140, threshold_conc: 100, max_n_spikes: 5, tau_max: 48, spike_retry: false } };
  const atThreshold = K.simulateBatch({ ...base, initial: { s_glu: 100, x: 1 } });
  assert.equal(atThreshold.series.n_spikes.at(-1), 0);
  const above = K.simulateBatch({ ...base, initial: { s_glu: 100.5, x: 1 } });
  assert.equal(above.series.n_spikes.at(-1), 5);
  // cells above stage_1_max_x at t = 0: only the clock ends aeration
  const dense = K.simulateBatch({ initial: { x: 6 }, aeration: { stage_1_max_time: 4, stage_1_max_x: 5 } });
  assert.ok(Math.abs(dense.events.aeration_switch - 4) < 1e-9);
  // a stage time of 0 is `time >= 0`, true at t = 0: never fires either
  const zero = K.simulateBatch({ aeration: { stage_1_max_time: 0, stage_1_max_x: null }, feeding: { tau_max: 30 } });
  assert.equal(zero.events.aeration_switch, null);
  assert.ok(zero.series.aerobic.every((v) => v === 1));
});

test('aeration: null limits mean never; the earlier of the two limits wins', () => {
  const never = K.simulateBatch({ aeration: { stage_1_max_time: null, stage_1_max_x: null }, feeding: { tau_max: 40 } });
  assert.ok(never.series.aerobic.every((v) => v === 1));
  assert.equal(never.events.aeration_switch, null);
  assert.equal(never.events.aeration_end, never.events.tau);     // AerationSpec: stop index = tau index
  const byTime = K.simulateBatch({ aeration: { stage_1_max_time: 6, stage_1_max_x: 50 } });
  assert.ok(Math.abs(byTime.events.aeration_switch - 6) < 1e-9);
  const byCells = K.simulateBatch({ aeration: { stage_1_max_time: 60, stage_1_max_x: 2 } });
  const row = byCells.t.findIndex((v) => v >= byCells.events.aeration_switch);
  assert.ok(byCells.series.cells[row] >= 2 - 1e-6 && byCells.series.cells[row - 1] < 2);
  assert.equal(byCells.series.aerobic[row - 1], 1);
  assert.equal(byCells.series.aerobic[row], 0);
  // cumulative O2 is the package's left Riemann sum of qO2*x*dt up to the stop row
  const s = byCells.series;
  const stop = byCells.t.indexOf(byCells.events.aeration_end);
  let sum = 0;
  for (let i = 0; i < stop; i++) sum += s.qO2[i] * s.cells[i] * (byCells.t[i + 1] - byCells.t[i]);
  assert.ok(Math.abs(sum - byCells.results.cumulative_O2) < 1e-9);
  // and close to the exact integral the port carries as a quadrature state
  assert.ok(relDiff(byCells.results.cumulative_O2, s.O2_consumed[stop]) < 0.05);
});

test('spike retry: reduce-then-retry gives the same run as a fixed cap', () => {
  need(REF, 'kinetics_reference.json');
  const c = REF.cases.find((k) => k.id === 'A_fed_batch');
  const retried = K.simulateBatch(c.inputs);
  assert.equal(retried.stats.kinetic_runs, 10);
  const fixed = K.simulateBatch({ ...c.inputs, feeding: { ...c.inputs.feeding, max_n_spikes: retried.results.cap_accepted, spike_retry: false } });
  assert.equal(fixed.stats.kinetic_runs, 1);
  assert.equal(fixed.results.n_spikes, retried.results.n_spikes);
  assert.equal(fixed.results.tau, retried.results.tau);
  for (const key of ['glucose', 'ethanol', 'cells', 'volume']) {
    const { range } = rangeOf(fixed.series[key]);
    for (let i = 0; i < fixed.t.length; i++) assert.ok(Math.abs(fixed.series[key][i] - retried.series[key][i]) <= 1e-5 * range, key);
  }
  // without the retry the full 16 spikes are kept and sugar is left over
  const full = K.simulateBatch({ ...c.inputs, feeding: { ...c.inputs.feeding, spike_retry: false } });
  assert.equal(full.series.n_spikes.at(-1), 16);
  assert.ok(full.series.glucose.at(-1) > 1);
  assert.ok(full.warnings.some((w) => /Glucose is left/.test(w)));
});

// ------------------------------------------------------------- output shape
test('output shape: same keys as scenarios[id].fermentation, JSON-safe, deterministic', () => {
  const a = K.simulateBatch();
  assert.equal(a.status, 'ok');
  assert.deepEqual(Object.keys(a).sort(), ['events', 'inputs', 'message', 'ok', 'results', 'series', 'seriesMeta',
    'stats', 'status', 't', 'warnings'].sort());
  assert.equal(a.t.length, 1000);
  const first12 = ['glucose', 'ethanol', 'isobutanol', 'cells', 'active_cells', 'acetate', 'acetaldehyde',
    'pyruvate', 'volume', 'aerobic', 'qO2', 'f_O2'];
  assert.deepEqual(Object.keys(a.series).slice(0, 12), first12);
  assert.deepEqual(Object.keys(a.series), K.SERIES.map((s) => s.key));
  for (const [key, values] of Object.entries(a.series)) {
    assert.ok(Array.isArray(values) && values.length === a.t.length, key);
    for (const v of values) assert.ok(v === null || Number.isFinite(v), `${key} holds ${v}`);
    const meta = a.seriesMeta[key];
    assert.ok(meta && typeof meta.label === 'string' && typeof meta.units === 'string' && 'var' in meta, key);
  }
  for (const key of ['spikes', 'aeration_end', 'tau', 'tau_max']) assert.ok(key in a.events, key);
  for (const key of ['ethanol_titer', 'ethanol_yield', 'ethanol_productivity', 'isobutanol_titer', 'isobutanol_yield',
    'isobutanol_productivity', 'n_spikes', 'tau', 'cell_density', 'active_cell_density', 'glucose_residual', 'acetate',
    'combined_yield', 'ethanol_yield_consumed', 'isobutanol_yield_consumed', 'volume_ratio']) {
    assert.ok(Number.isFinite(a.results[key]), `results.${key} = ${a.results[key]}`);
  }
  // titer/tau, yield on glucose added: the package definitions
  const k = a.results.tau_index;
  assert.equal(a.results.ethanol_titer, a.series.ethanol[k]);
  assert.ok(Math.abs(a.results.ethanol_productivity - a.results.ethanol_titer / a.results.tau) < 1e-12);
  assert.ok(Math.abs(a.results.ethanol_yield - a.series.ethanol[k] * a.series.volume[k] / a.series.glucose_fed[k]) < 1e-12);
  assert.doesNotThrow(() => JSON.parse(JSON.stringify(a)));
  assert.deepEqual(JSON.parse(JSON.stringify(a)).results, a.results);
  // deterministic, and independent of the diagnostics switch
  const b = K.simulateBatch();
  assert.deepEqual(b.series.ethanol, a.series.ethanol);
  const lean = K.simulateBatch({ options: { diagnostics: false } });
  assert.deepEqual(Object.keys(lean.series), K.SERIES.filter((s) => !s.diagnostic).map((s) => s.key));
  assert.deepEqual(lean.series.glucose, a.series.glucose);
  assert.equal(lean.results.tau, a.results.tau);
  // inputs are echoed completely and can be fed back
  const again = K.simulateBatch(a.inputs);
  assert.deepEqual(again.series.ethanol, a.series.ethanol);
});

test('inputs are not modified; frozen inputs are accepted', () => {
  const inputs = { parameters: { k_13: 5.81, k_14: 4.8, k_15: 4.8, k_16: 2.82, k_17: 44 }, initial: { s_glu: 140, x: 0.004 },
    feeding: { target_conc: 140, threshold_conc: 34.25, max_n_spikes: 0 }, aeration: { stage_1_max_x: 5 }, options: { n_points: 300 } };
  const copy = JSON.parse(JSON.stringify(inputs));
  const freeze = (o) => { Object.values(o).forEach((v) => v && typeof v === 'object' && freeze(v)); return Object.freeze(o); };
  const out = K.simulateBatch(freeze(inputs));
  assert.equal(out.status, 'ok');
  assert.ok(out.results.isobutanol_titer > 20);
  assert.deepEqual(inputs, copy);
});

// ---------------------------------------------------------------- robustness
test('robustness: odd inputs return a status and a message, never throw', (t) => {
  const cases = [
    [undefined, 'ok'],
    [null, 'ok'],
    [{ feeding: { threshold_conc: 250 } }, 'invalid_input'],                 // threshold above target
    [{ feeding: { threshold_conc: 0 } }, 'invalid_input'],                   // ill-conditioned spike trigger
    [{ feeding: { threshold_conc: 0, max_n_spikes: 0 } }, 'ok'],             // no spikes: the threshold is not read
    [{ feeding: { spike_conc: 200 } }, 'invalid_input'],                    // feed more dilute than the target
    [{ feeding: { tau_max: -5 } }, 'invalid_input'],
    [{ feeding: { tau_max: 0 } }, 'invalid_input'],
    [{ feeding: { max_n_spikes: -1 } }, 'invalid_input'],
    [{ initial: { x: 0 } }, 'invalid_input'],
    [{ initial: { s_EtOH: -1 } }, 'invalid_input'],
    [{ initial: { X_a: 1.5 } }, 'invalid_input'],
    [{ parameters: { K_3: 0 } }, 'invalid_input'],
    [{ parameters: { k_7: -1 } }, 'invalid_input'],
    [{ options: { n_points: 1 } }, 'invalid_input'],
    [{ options: { tau_update_policy: ['min', 'no_such_variable'] } }, 'invalid_input'],
    [{ options: { tau_update_policy: ['median', '[s_glu]'] } }, 'invalid_input'],
    [{ options: { max_steps: 50 } }, 'max_steps'],
    [{ parameters: { k_7: 0, k_8: 0 }, feeding: { tau_max: 24 } }, 'stalled'],     // no growth: washout-like
    [{ parameters: { k_1l: 0, k_1h: 0, k_1e: 0, k_7: 0 } }, 'stalled'],          // nothing consumes glucose
    [{ initial: { x: 1e-12 }, feeding: { tau_max: 12 } }, 'stalled'],
    [{ initial: { s_EtOH: 150 } }, 'mass_balance_error'],                    // product in the charge
    // dilute spike feed: every spike multiplies the volume
    [{ initial: { x: 2 }, feeding: { target_conc: 300, threshold_conc: 250, spike_conc: 310, max_n_spikes: 3, spike_retry: false } }, 'volume_ratio_exceeded'],
    // 1000x per spike: abandoned in the run (the rows computed so far are returned)
    [{ initial: { x: 2 }, feeding: { target_conc: 300, threshold_conc: 299, spike_conc: 300.001, max_n_spikes: 50, spike_retry: false } }, 'volume_ratio_exceeded'],
    [{ parameters: { k_1l: 1e6 } }, null],
    [{ parameters: { k_17: 1e6, k_13: 1e3, k_14: 1e3, k_15: 1e3, k_16: 1e3 } }, null],
    [{ parameters: { kLa: 0 } }, null],
    [{ parameters: { C_O2_sat: 0, anaerobic_growth_mult: 0 } }, null],
    [{ parameters: { D: 5, S_f: 0 } }, null],                               // washout by dilution
    [{ parameters: { k_10: 50 } }, null],                                   // instant death
    [{ parameters: { K_7: 1e-30, K_2: 1e-30 } }, null],
    [{ parameters: { k_1ie: 50, k_7ie: 50 } }, null],
    [{ parameters: { nonsense: 3, k_7: 'fast', k_8: NaN } }, 'ok'],
    [{ initial: { s_glu: 0 } }, null],
    [{ initial: { s_glu: 1e4, x: 100 } }, null],
    [{ feeding: { tau_max: 1e-6 } }, null],
    [{ feeding: { tau_max: 5000 }, options: { n_points: 50 } }, null],
    [{ feeding: { max_n_spikes: 1e9, threshold_conc: 221.2499999 } }, null],
    [{ options: { n_points: 2 } }, null],
    [{ options: { rtol: 1e-2 } }, null],
    [{ options: { tau_update_policy: ['equals', '[s_glu]', 1e9] } }, 'stalled'],
    [{ options: { tau_update_policy: null, tau: 1e9 } }, 'ok'],
    [{ aeration: { stop_when_cell_density_plateaus: true } }, 'ok'],
    ['not an object', null],
    [{ parameters: 5, initial: 'x', feeding: [], aeration: 0, options: false }, null],
  ];
  let mostWork = 0;
  for (const [input, expected] of cases) {
    const label = JSON.stringify(input);
    let out;
    const t0 = performance.now();
    assert.doesNotThrow(() => { out = K.simulateBatch(input); }, label);
    const ms = performance.now() - t0;
    assert.ok(STATUSES.includes(out.status), `${label}: status ${out.status}`);
    if (expected) assert.equal(out.status, expected, `${label}: ${out.message}`);
    assert.equal(out.ok, out.status === 'ok');
    if (!out.ok) assert.ok(out.message.length > 10, `${label}: no message`);
    // every run is bounded by max_steps. The costliest case here (a hairline spike threshold with
    // 1e9 spikes allowed) needs about 1.2 s on a quiet machine.
    mostWork = Math.max(mostWork, out.stats?.rhs_evaluations ?? 0);
    assert.ok((out.stats?.rhs_evaluations ?? 0) < ODD_INPUT_WORK, `${label}: ${out.stats?.rhs_evaluations} right-hand-side evaluations`);
    wallClock(ms, 2000, label);
    assert.ok(Array.isArray(out.t) && typeof out.series === 'object' && typeof out.results === 'object');
    for (const values of Object.values(out.series)) for (const v of values) assert.ok(v === null || Number.isFinite(v), label);
    assert.doesNotThrow(() => JSON.stringify(out), label);
  }
  t.diagnostic(`most work ${mostWork} right-hand-side evaluations in one call`);
  const warned = K.simulateBatch({ parameters: { nonsense: 3 } });
  assert.ok(warned.warnings.some((w) => /nonsense/.test(w)));
  // model variables that are not constants are accepted silently (the data exporter lists them)
  const quiet = K.simulateBatch({ parameters: { threshold_conc_glu_spike: 217.125, target_conc_glu_spike: 221.25,
    conc_glu_feed_spike: 600, glucose_feed_spikeDelay: 0, glucose_feed_spike_dissolveDelay: 0.001, stage_1_max_x: 5 } });
  assert.deepEqual(quiet.warnings, []);
});

test('robustness: the volume guard of the plant (max_fed_batch_volume_ratio = 20)', () => {
  // each spike multiplies the volume by 1 + (300-250)/(310-300) = 6
  const base = { initial: { x: 2 }, feeding: { target_conc: 300, threshold_conc: 250, spike_conc: 310, spike_retry: false } };
  const one = K.simulateBatch({ ...base, feeding: { ...base.feeding, max_n_spikes: 1 } });
  assert.equal(one.status, 'ok');
  assert.ok(Math.abs(one.series.volume.at(-1) - 6) < 1e-6);
  const two = K.simulateBatch({ ...base, feeding: { ...base.feeding, max_n_spikes: 2 } });
  assert.equal(two.status, 'volume_ratio_exceeded');
  assert.ok(Math.abs(two.results.volume_ratio - 36) < 1e-5);
  assert.match(two.message, /20x/);
  assert.equal(two.t.length, 1000);                      // the trajectory is still returned
  const relaxed = K.simulateBatch({ ...base, feeding: { ...base.feeding, max_n_spikes: 2 }, options: { max_fed_batch_volume_ratio: 50 } });
  assert.equal(relaxed.status, 'ok');
});

test('robustness: 400 random slider combinations', (t) => {
  let seed = 20261204;
  const rnd = () => (seed = (seed * 1664525 + 1013904223) >>> 0) / 4294967296;
  const B = { k_13: 5.81, k_14: 4.8, k_15: 4.8, k_16: 2.82, k_17: 44 };
  const adjustable = K.PARAMETERS.filter((p) => p.adjustable);
  const counts = {};
  let slowest = 0, mostWork = 0;
  for (let n = 0; n < 400; n++) {
    const parameters = rnd() < 0.5 ? { ...B } : {};
    for (let j = 1 + Math.floor(rnd() * 8); j > 0; j--) {
      const p = adjustable[Math.floor(rnd() * adjustable.length)];
      const u = rnd(), edge = rnd();
      let v = p.scale === 'log' ? p.min * Math.pow(p.max / p.min, u) : p.min + (p.max - p.min) * u;
      if (edge < 0.1) v = p.min; else if (edge < 0.2) v = p.max;
      parameters[p.id] = v;
    }
    const target = 20 + rnd() * 330;
    const feeding = { target_conc: target, threshold_conc: rnd() < 0.2 ? K.MIN_SPIKE_THRESHOLD : Math.max(K.MIN_SPIKE_THRESHOLD, target * rnd()),
      spike_conc: rnd() < 0.15 ? target * (1.01 + rnd() * 0.2) : Math.max(target + 1, 300 + rnd() * 500),
      max_n_spikes: Math.floor(rnd() * 50), tau_max: 12 + rnd() * 228 };
    const aeration = { stage_1_max_time: rnd() < 0.2 ? null : rnd() * 60, stage_1_max_x: rnd() < 0.2 ? null : 0.5 + rnd() * 30 };
    const initial = { s_glu: target, x: 0.0005 * Math.pow(1e4, rnd()), X_a: 0.01 + rnd() * 0.89, X_AcDH: rnd() * 0.1 };
    const input = { parameters, initial, feeding, aeration, options: { n_points: 500 } };
    const t0 = performance.now();
    let out;
    assert.doesNotThrow(() => { out = K.simulateBatch(input); }, JSON.stringify(input));
    slowest = Math.max(slowest, performance.now() - t0);
    mostWork = Math.max(mostWork, out.stats.rhs_evaluations);
    counts[out.status] = (counts[out.status] ?? 0) + 1;
    assert.ok(STATUSES.includes(out.status));
    // within the suggested slider ranges the integrator itself never gives up
    assert.ok(!['integration_failed', 'max_steps', 'invalid_input'].includes(out.status), `${out.status}: ${out.message} ${JSON.stringify(input)}`);
    // a run abandoned for runaway volume growth returns the rows it computed
    if (out.status === 'volume_ratio_exceeded') assert.ok(out.t.length >= 1 && out.t.length <= 500);
    else assert.equal(out.t.length, 500);
    for (const key of CONCENTRATIONS) for (const v of out.series[key]) assert.ok(v >= -1e-7, `${key} = ${v}: ${JSON.stringify(input)}`);
    if (!(parameters.D > 0)) for (const v of out.series.carbon_recovery) assert.ok(Math.abs(v - 1) < 0.01, `carbon recovery ${v}`);
  }
  t.diagnostic(`statuses ${JSON.stringify(counts)}; most work ${mostWork} right-hand-side evaluations; slowest call ${slowest.toFixed(0)} ms here`);
  assert.ok(mostWork < RANDOM_INPUT_WORK, `${mostWork} right-hand-side evaluations in one call`);
  wallClock(slowest, 1000, 'slowest call');   // typically 130 ms
});

// ------------------------------------------------------------------ metadata
test('metadata: every model constant is described; ranges contain the defaults', () => {
  const ids = K.PARAMETERS.map((p) => p.id);
  assert.equal(new Set(ids).size, ids.length);
  assert.deepEqual([...ids].sort(), Object.keys(K.DEFAULT_PARAMETERS).sort());
  for (const p of K.PARAMETERS) {
    assert.equal(p.default, K.DEFAULT_PARAMETERS[p.id], p.id);
    assert.ok(p.label.length > 3 && p.meaning.length > 10 && typeof p.units === 'string', p.id);
    assert.ok(p.role in K.ROLES, `${p.id}: role ${p.role}`);
    assert.equal(p.category, K.ROLES[p.role].label);
    for (const m of p.modules) assert.ok(m in K.MODULES, `${p.id}: module ${m}`);
    assert.ok(p.min <= p.default && p.default <= p.max, `${p.id}: ${p.min} <= ${p.default} <= ${p.max}`);
    assert.ok(['lin', 'log'].includes(p.scale));
    if (p.scale === 'log') assert.ok(p.min > 0, p.id);
    if (p.adjustable) assert.ok(p.max > p.min, `${p.id} has an empty range`);
    assert.equal(K.PARAMETER_BY_ID[p.id], p);
  }
  for (const id of K.SATURATION_CONSTANTS) assert.ok(K.PARAMETER_BY_ID[id].min > 0, `${id}: slider reaches 0`);
  // scenario B (SCENARIO_B_EHRLICH) lies inside the suggested ranges
  for (const [id, v] of Object.entries({ k_13: 5.81, k_14: 4.8, k_15: 4.8, k_16: 2.82, k_17: 44 })) {
    assert.ok(K.PARAMETER_BY_ID[id].min <= v && v <= K.PARAMETER_BY_ID[id].max, id);
  }
  for (const v of K.OPERATING_VARIABLES) {
    assert.ok(['feeding', 'aeration', 'initial'].includes(v.group));
    assert.ok(v.min <= v.default && v.default <= v.max, v.id);
  }
});

test('metadata: roles, reactions, modules and effectors are those of parameter_categories.py', () => {
  need(REF?.categories, 'kinetics_reference.json (its categories block)');
  const pc = REF.categories;
  for (const role of pc.roles) assert.ok(role in K.ROLES, `role ${role}`);
  for (const m of pc.modules) assert.ok(m in K.MODULES, `module ${m}`);
  for (const [rx, m] of Object.entries(pc.reaction_modules)) {
    assert.ok(K.MODULES[m].reactions.includes(rx), `${rx} in ${m}`);
    assert.equal(K.REACTIONS.find((r) => r.id === rx).module, m);
  }
  const initial = Object.fromEntries(K.OPERATING_VARIABLES.map((v) => [v.id, v]));
  for (const [id, info] of Object.entries(pc.kinetic)) {
    const p = info.role === 'initial_state' ? initial[id] : K.PARAMETER_BY_ID[id];
    assert.ok(p, `${id} is not described`);
    assert.equal(p.role, info.role, `${id}: role`);
    assert.deepEqual([...p.modules].sort(), [...info.modules].sort(), `${id}: modules`);
    if (info.role === 'initial_state') continue;
    assert.deepEqual([...p.reactions].sort(), [...info.reactions].sort(), `${id}: reactions`);
    assert.equal(p.effector ?? null, info.effector ?? null, `${id}: effector`);
  }
  // everything else the port calls a parameter is an operation parameter of the package (or S_f)
  for (const p of K.PARAMETERS) {
    if (p.id in pc.kinetic) continue;
    assert.equal(p.role, 'operation', p.id);
    assert.ok(pc.operation.includes(p.id) || p.id === 'S_f', `${p.id} is unknown to parameter_categories.py`);
  }
});

test('metadata: species, reactions and series are complete and consistent', () => {
  assert.deepEqual(K.SPECIES.slice(0, 13).map((s) => s.id).sort(), K.STATE_IDS.slice(0, 13).slice().sort());
  for (const s of K.SPECIES) assert.ok(s.key in K.SERIES_BY_KEY, `species ${s.id} has no series ${s.key}`);
  assert.deepEqual(K.REACTIONS.map((r) => r.id), K.RATE_IDS.filter((id) => /^r\d+$/.test(id)));
  const used = new Set();
  for (const r of K.REACTIONS) {
    assert.ok(r.name && r.description.length > 20 && r.rate_law && r.equation.includes('->'), r.id);
    assert.ok(r.module in K.MODULES && K.MODULES[r.module].reactions.includes(r.id), r.id);
    assert.ok(r.parameters.length >= 1, r.id);
    for (const id of r.parameters) {
      assert.ok(id in K.DEFAULT_PARAMETERS, `${r.id}: ${id}`);
      assert.ok(new RegExp(`\\b${id}\\b`).test(r.rate_law), `${r.id}: ${id} is not in its rate law text`);
      used.add(id);
    }
    assert.ok(r.id in K.SERIES_BY_KEY);
  }
  // every kinetic constant that is not inert belongs to a reaction
  for (const p of K.PARAMETERS) {
    if (p.role === 'operation' || p.inert) continue;
    assert.ok(used.has(p.id), `${p.id} belongs to no reaction`);
  }
  const keys = K.SERIES.map((s) => s.key);
  assert.equal(new Set(keys).size, keys.length);
  for (const s of K.SERIES) assert.ok(s.label && typeof s.units === 'string' && s.group, s.key);
});

// --------------------------------------------- exported plant scenarios (V406)
test('plant_data.json: every scenario trajectory is reproduced from its kinetics inputs', (t) => {
  need(PLANT, 'plant_data.json');
  const ids = Object.keys(PLANT.scenarios);
  assert.ok(ids.length >= 1);
  for (const id of ids) {
    const sc = PLANT.scenarios[id];
    const f = sc.fermentation, kin = sc.kinetics;
    const inputs = K.inputsFromScenario(sc);
    assert.equal(inputs.feeding.max_n_spikes, kin.spike.cap_accepted);
    assert.equal(inputs.feeding.spike_retry, false);
    const out = K.simulateBatch(inputs);
    assert.equal(out.status, kin.tau_rule.success === false ? 'stalled' : 'ok', `${id}: ${out.message}`);
    assert.deepEqual(out.warnings.filter((w) => !/Glucose is left/.test(w)), [], id);
    // plant_data.json carries a downsampled view of the trajectory:
    // f.downsampling.rows are the rows of the full output that it kept
    const n = f.n_full ?? f.t.length, dt = f.events.tau_max / (n - 1);
    const rows = f.downsampling?.rows ?? Array.from({ length: n }, (_, i) => i);
    assert.equal(out.t.length, n);
    for (let k = 0; k < rows.length; k += 7) assert.ok(Math.abs(out.t[rows[k]] - f.t[k]) <= 1e-4 * Math.max(1, f.t[k]));

    // series: same keys, same meta, values within 0.5 % of range away from events
    const eventRows = [...f.events.spikes, f.events.aeration_end].map((ts) => Math.round(ts / dt));
    const skip = (row) => eventRows.some((r) => Math.abs(row - r) <= 1);
    let worst = 0, where = '';
    for (const [key, ref] of Object.entries(f.series)) {
      assert.ok(out.series[key], `${id}: series ${key}`);
      assert.equal(out.seriesMeta[key].var, f.seriesMeta[key].var, `${id}: ${key}.var`);
      assert.equal(out.seriesMeta[key].units, f.seriesMeta[key].units, `${id}: ${key}.units`);
      // exported values carry 5 significant digits
      const { worst: w, at } = worstDeviation((row) => out.series[key][row], ref, rows, skip, 2e-5);
      if (w > worst) { worst = w; where = `${key} at t = ${f.t[at]} h`; }
      assert.ok(w <= LIMIT, `${id} ${key}: ${(100 * w).toFixed(3)} % of range at t = ${f.t[at]} h`);
    }
    // events
    assert.equal(out.events.spikes.length, f.events.spikes.length, `${id}: spike count`);
    out.events.spikes.forEach((ts, i) => assert.ok(Math.abs(ts - f.events.spikes[i]) <= dt * 1.01, `${id}: spike ${i + 1}`));
    assert.ok(Math.abs(out.events.tau - f.events.tau) <= dt * 1.01, `${id}: tau ${out.events.tau} vs ${f.events.tau}`);
    assert.ok(Math.abs(out.events.aeration_end - f.events.aeration_end) <= dt * 1.01, `${id}: aeration end`);
    assert.equal(out.events.tau_max, f.events.tau_max);
    assert.ok(Math.abs(out.results.aeration_end - kin.aeration.tau_stop_aeration) <= dt * 1.01);
    assert.ok(relDiff(out.results.cumulative_O2, kin.aeration.cumulative_O2, 1e-6) <= RESULT_LIMIT, `${id}: cumulative O2`);
    // results
    const sameRow = Math.abs(out.events.tau - f.events.tau) <= 1e-4 * f.events.tau;
    for (const [key, ref] of Object.entries(f.results)) {
      assert.ok(key in out.results, `${id}: results.${key} is missing`);
      if (ref === null) continue;
      if (key === 'n_spikes') { assert.equal(out.results.n_spikes, ref, `${id}: n_spikes`); continue; }
      if (!sameRow && key !== 'tau') continue;
      const floor = /titer|residual|acetate|density/.test(key) ? 1e-3 : 1e-6;
      assert.ok(relDiff(out.results[key], ref, floor) <= RESULT_LIMIT, `${id} results.${key}: ${out.results[key]} vs ${ref}`);
    }
    // starting again from the requested cap with the retry on (what a slider UI does)
    const fresh = K.simulateBatch(K.inputsFromScenario(sc, { replay: false }));
    t.diagnostic(`${id}: worst ${(100 * worst).toExponential(2)} % of range (${where}); tau ${out.events.tau.toFixed(4)} h vs ${f.events.tau}; `
      + `${out.results.n_spikes} spikes; replay from cap_requested ${kin.spike.cap_requested} with retry: `
      + `${fresh.results.n_spikes} spikes, tau ${fresh.results.tau.toFixed(4)} h, ${fresh.stats.kinetic_runs} runs`);
    assert.ok(STATUSES.includes(fresh.status));
    assert.ok(fresh.results.n_spikes <= kin.spike.cap_requested);
  }
});

// data/fermentation_reference.json holds the RoadRunner output of V406 inside the flowsheet for all
// ten plant scenarios: every row for three of them (`scenarios`), sampled rows with the range of
// each column over the whole run for the other seven (`sparse_scenarios`, inputs in
// plant_data.json). Both kinds go through the same comparison.
function checkPlantScenario(id, r, inputs, t) {
  const COLS = { env: 'volume', n_glu_spikes: 'n_spikes', tot_vol_glu_feed_added: 'feed_volume_added', is_aerobic: 'aerobic' };
  const out = K.simulateBatch(K.inputsFromScenario(inputs));
  const sparse = Array.isArray(r.row_indices);
  const n = sparse ? r.n_rows : r.rows.length, timeCol = r.columns.indexOf('time');
  const rows = sparse ? r.row_indices : Array.from({ length: n }, (_, i) => i);
  assert.equal(out.t.length, n, id);
  assert.equal(rows.length, r.rows.length, `${id}: one stored row per row index`);
  const dt = r.events.tau_max / (n - 1);
  rows.forEach((row, k) => assert.ok(Math.abs(r.rows[k][timeCol] - row * dt) <= 1e-4 * r.events.tau_max, `${id}: stored row ${k} is output row ${row}`));
  const count = r.columns.indexOf('n_glu_spikes'), aer = r.columns.indexOf('is_aerobic');
  // rows next to a step of the spike count or of the aeration flag (the step may fall one row apart)
  const eventRows = [];
  for (let k = 1; k < rows.length; k++) {
    if (r.rows[k][count] !== r.rows[k - 1][count] || r.rows[k][aer] !== r.rows[k - 1][aer]) eventRows.push(rows[k]);
  }
  const skip = (row) => eventRows.some((e) => Math.abs(row - e) <= 1);
  let worst = 0, where = '', compared = 0;
  r.columns.forEach((name, j) => {
    if (j === timeCol) return;
    const key = COLS[name] ?? VAR_TO_KEY[name];
    assert.ok(key && out.series[key], `${id}: no series for column ${name}`);
    const ref = r.rows.map((row) => row[j]);
    // the scale is the column's range over the whole run: stored as [min, max] for sampled rows
    const stored = sparse ? r.column_range[name] : null;
    if (sparse) assert.ok(Array.isArray(stored) && stored[1] >= stored[0], `${id}: column_range of ${name}`);
    const fullRange = stored ? [stored[0], stored[1] - stored[0]] : undefined;
    const { worst: w, at } = worstDeviation((row) => out.series[key][row], ref, rows, skip, 2e-5, fullRange);
    compared++;
    if (w > worst) { worst = w; where = `${name} at t = ${r.rows[at][timeCol]} h`; }
    assert.ok(w <= LIMIT, `${id} ${name}: ${(100 * w).toFixed(3)} % of range at t = ${r.rows[at][timeCol]} h`);
  });
  assert.ok(compared >= 20, `${id}: ${compared} columns compared`);
  const notSkipped = rows.filter((row) => !skip(row)).length;
  assert.ok(notSkipped >= 25, `${id}: ${notSkipped} rows compared`);
  // tau row, end of aeration, spikes
  assert.ok(Math.abs(out.results.tau_index - r.tau_index) <= 1, `${id}: tau row ${out.results.tau_index} vs ${r.tau_index}`);
  assert.ok(Math.abs(out.events.tau - r.events.tau) <= dt * 1.01, `${id}: tau ${out.events.tau} vs ${r.events.tau}`);
  assert.ok(Math.abs(out.results.aeration_end - r.tau_index_stop_aeration * dt) <= dt * 1.01, `${id}: aeration stop row`);
  assert.ok(Math.abs(out.events.aeration_end - r.events.aeration_end) <= dt * 1.01, `${id}: end of aeration`);
  assert.equal(out.series.n_spikes[n - 1], r.rows[r.rows.length - 1][count], `${id}: spikes at the last row`);
  assert.equal(rows[rows.length - 1], n - 1, `${id}: the last row is stored`);
  assert.equal(out.events.spikes.length, r.events.spikes.length, `${id}: spike count`);
  out.events.spikes.forEach((ts, i) => assert.ok(Math.abs(ts - r.events.spikes[i]) <= dt * 1.01, `${id}: spike ${i + 1} at ${ts} vs ${r.events.spikes[i]}`));
  assert.equal(out.results.n_spikes, r.results.n_spikes, `${id}: spikes at tau`);
  t.diagnostic(`${id}: ${compared} columns on ${notSkipped} of ${n} rows${sparse ? ' (sampled)' : ''}, worst ${(100 * worst).toExponential(2)} % of range (${where}); `
    + `tau row ${out.results.tau_index} (RoadRunner ${r.tau_index}); ${out.events.spikes.length} spikes`);
  return worst;
}

test('fermentation_reference.json: the RoadRunner state of all ten plant scenarios is reproduced', (t) => {
  need(FERM_REF, 'fermentation_reference.json');
  const full = Object.keys(FERM_REF.scenarios), sparse = Object.keys(FERM_REF.sparse_scenarios ?? {});
  for (const id of full) {
    const r = FERM_REF.scenarios[id];
    checkPlantScenario(id, r, { kinetics: r.kinetics, feeding: r.feeding }, t);
    // the inputs repeated in the reference are the ones the application ships
    if (PLANT?.scenarios?.[id]) assert.deepEqual(r.feeding, PLANT.scenarios[id].feeding, `${id}: feeding inputs`);
  }
  for (const id of sparse) {
    const sc = PLANT?.scenarios?.[id];
    assert.ok(sc, `${id}: inputs of a sampled scenario come from plant_data.json`);
    checkPlantScenario(id, FERM_REF.sparse_scenarios[id], { kinetics: sc.kinetics, feeding: sc.feeding }, t);
  }
  // every scenario of the plant is covered, each once
  if (PLANT) assert.deepEqual([...full, ...sparse].sort(), Object.keys(PLANT.scenarios).sort());
  assert.equal(full.length + sparse.length, 10);
});
