// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Tests of the distillation lab's numerical core (src/lab/dl_eq.js,
// dl_mt.js, dl_plant.js, dl_analysis.js; no DOM) against what BioSTEAM
// exported for every distillation column in every scenario.
//
//   cd docs/_twin_src && node --test tests/dl.test.mjs
//
// Tolerances (and why):
//   equilibrium y at the exported stage liquids   <= 0.1 % relative  (alpha interpolated on the
//                                                  exported grid vs. BioSTEAM's bubble-point solver)
//   equilibrium T                                  <= 0.1 K
//   q-line intersection Rmin vs exported Rmin      pinch slope m = Rmin/(Rmin+1) within 0.1 % where
//                                                  BioSTEAM did not floor it (Rmin itself: 0.1 % x (Rmin+1))
//   operating lines, x_m, y_m from exported R      <= 1e-5 relative (same formulas)
//   independent stepping: N theoretical, feed stage, actual trays, height   exact
//   independent stepping: stage x                  |ln(x_lab / x_BioSTEAM)| <= 0.07 (errors of 1e-4 in y
//                                                  compound over up to 45 steps near a pinch)
//   duty/diameter estimate at the plant's own specs: 1e-5 (calibrated there; 6-digit export rounding)
//   decanter lever rule (binodal tie line) vs simulated organic share: <= 1e-3 relative
import test from 'node:test';
import assert from 'node:assert/strict';
import raw from '../data/plant_data.json' with { type: 'json' };
import { makeEquilibrium, makeBinodal, interp, yFromAlpha } from '../src/lab/dl_eq.js';
import {
  designColumn, rminIntersection, rminPinch, operatingLines, stepStages, feedStage, totalReflux,
  actualStages, towerHeight, STATUS, stageTable, nudgeQ, validity, minimumStagesSummary, COUNTING, MAX_STEPS_PER_SECTION,
} from '../src/lab/dl_mt.js';
import {
  listColumns, plantColumn, estimatePerformance, redesign, decanterAnalysis, sieveAnalysis,
  isobutanolScenarios, ethanolRectifier,
} from '../src/lab/dl_plant.js';
import { refluxTradeoff, azeotropeStudy, stagesCSV } from '../src/lab/dl_analysis.js';

const scenarioIds = Object.keys(raw.scenarios);
const columnIds = raw.units.filter((u) => u.kind === 'distillation_column').map((u) => u.id);
const designed = [];
for (const sid of scenarioIds) {
  for (const id of columnIds) {
    const us = raw.scenarios[sid].units[id];
    if (us?.active && us.extra?.mccabe_thiele && us.extra.stages) designed.push([sid, id]);
  }
}
const rel = (a, b) => Math.abs(a - b) / Math.max(Math.abs(b), 1e-300);

test('there are designed columns to check, found by kind and active flag', () => {
  assert.ok(designed.length >= 10, `only ${designed.length} designed columns`);
  for (const sid of scenarioIds) {
    const list = listColumns(raw, sid);
    assert.equal(list.length, columnIds.length);
    // designed ones come first
    const firstIdle = list.findIndex((c) => !c.designed);
    if (firstIdle >= 0) assert.ok(list.slice(firstIdle).every((c) => !c.designed), sid);
    for (const c of list) if (!c.designed) assert.ok(c.why, `${sid} ${c.id} has no explanation`);
  }
});

test('equilibrium: alpha interpolation reproduces the exported grid and the exported stages', () => {
  for (const [system, curve] of [['ethanol_water', 'vle'], ['isobutanol_water', 'homogeneous'], ['isobutanol_water', 'vle']]) {
    const eq = makeEquilibrium(raw.thermo, { system, curve, x_is_first_species: true });
    const rec = curve === 'homogeneous' ? raw.thermo[system].homogeneous : raw.thermo[system];
    for (let i = 0; i < rec.x.length; i++) {
      const x = rec.x[i];
      if (x <= 0 || x >= 1) continue;
      assert.ok(rel(eq.y(x), rec.y[i]) < 1e-4, `${system}/${curve} grid y at x=${x}: ${eq.y(x)} vs ${rec.y[i]}`);
    }
  }
  // the water-light-key view is the mirror image
  const ibo = makeEquilibrium(raw.thermo, { system: 'isobutanol_water', curve: 'homogeneous', x_is_first_species: true });
  const wat = makeEquilibrium(raw.thermo, { system: 'isobutanol_water', curve: 'homogeneous', x_is_first_species: false });
  for (const x of [0.001, 0.1, 0.37, 0.8, 0.999]) assert.ok(Math.abs(wat.y(x) - (1 - ibo.y(1 - x))) < 1e-12);
  let worstY = 0, worstT = 0;
  for (const [sid, id] of designed) {
    const pc = plantColumn(raw, sid, id);
    const st = pc.exported.stages;
    for (let i = 0; i < st.T.length; i++) {
      // the exported step i+1 rises from x[i] to y[i+1] = y_eq(x[i]) at T[i]
      worstY = Math.max(worstY, rel(pc.eq.y(st.x[i]), st.y[i + 1]));
      worstT = Math.max(worstT, Math.abs(pc.eq.T(st.x[i]) - st.T[i]));
      assert.ok(rel(pc.eq.y(st.x[i]), st.y[i + 1]) < 1e-3, `${sid} ${id} step ${i + 1}: y ${pc.eq.y(st.x[i])} vs ${st.y[i + 1]}`);
      assert.ok(Math.abs(pc.eq.T(st.x[i]) - st.T[i]) < 0.1, `${sid} ${id} step ${i + 1}: T ${pc.eq.T(st.x[i])} vs ${st.T[i]}`);
    }
  }
  console.log(`  equilibrium at exported stages: max |dy|/y = ${worstY.toExponential(2)}, max |dT| = ${worstT.toFixed(3)} K`);
  // interpolating y directly would be worse at the dilute end (why alpha is interpolated)
  const ew = raw.thermo.ethanol_water;
  const x = 1e-4;
  const yAlpha = yFromAlpha(interp(ew.x, ew.relative_volatility, x), x);
  const yLin = interp(ew.x, ew.y, x);
  assert.ok(Math.abs(yLin - yAlpha) / yAlpha > 0.01, 'linear y interpolation should be visibly off at x = 1e-4');
});

test('exported construction: lines, intersection and staircase conventions', () => {
  for (const [sid, id] of designed) {
    const mt = raw.scenarios[sid].units[id].extra.mccabe_thiele;
    const L = operatingLines({ q: mt.q, zf: mt.zf, y_top: mt.y_top, x_bot: mt.x_bot, R: mt.R });
    assert.ok(rel(L.rectifying.slope, mt.rectifying_line.slope) < 1e-5, `${sid} ${id} rect slope`);
    assert.ok(Math.abs(L.rectifying.intercept - mt.rectifying_line.intercept) < 1e-5 * Math.max(1, Math.abs(mt.rectifying_line.intercept)), `${sid} ${id} rect b`);
    assert.ok(rel(L.x_m, mt.x_m) < 1e-4, `${sid} ${id} x_m ${L.x_m} vs ${mt.x_m}`);
    assert.ok(rel(L.y_m, mt.y_m) < 1e-4, `${sid} ${id} y_m`);
    assert.ok(rel(L.stripping.slope, mt.stripping_line.slope) < 1e-4, `${sid} ${id} strip slope`);
    // q is exported to 6 digits; q/(q-1) amplifies that rounding when q is near 1
    assert.ok(rel(L.qline.slope, mt.q_line.slope) < 1e-5 / Math.abs(mt.q * (mt.q - 1)) + 1e-5, `${sid} ${id} q slope`);
    const st = raw.scenarios[sid].units[id].extra.stages;
    // stages are exported to 5 digits, the specs to 6
    assert.ok(rel(st.x[0], mt.x_bot) < 1e-4 && rel(st.y[0], mt.x_bot) < 1e-4, `${sid} ${id} staircase start`);
    assert.equal(st.T.length, st.x.length - 1);
  }
});

test('Rmin: q-line/equilibrium intersection matches BioSTEAM; the floor explains every other case', () => {
  const rows = [];
  let worstRmin = 0;
  for (const [sid, id] of designed) {
    const pc = plantColumn(raw, sid, id);
    const mt = pc.mt;
    const inter = rminIntersection(pc.eq, mt);
    assert.ok(inter.ok, `${sid} ${id}: no intersection`);
    if (!pc.floorActive) {
      // compare the pinch slope m = Rmin/(Rmin+1): Rmin = m/(1-m) amplifies
      // a slope error by 1/(1-m) = Rmin + 1 (25x for the dilute rectifier feeds)
      const mE = mt.Rmin / (mt.Rmin + 1);
      assert.ok(rel(inter.m, mE) < 1e-3, `${sid} ${id}: slope ${inter.m} vs ${mE}`);
      assert.ok(rel(inter.Rmin, mt.Rmin) < 1e-3 * (mt.Rmin + 1), `${sid} ${id}: Rmin ${inter.Rmin} vs ${mt.Rmin}`);
      worstRmin = Math.max(worstRmin, rel(inter.Rmin, mt.Rmin));
    } else {
      // BioSTEAM raised it to the enforced floor
      assert.ok(inter.Rmin < mt.Rmin, `${sid} ${id}: floor active but intersection ${inter.Rmin} >= ${mt.Rmin}`);
      assert.equal(pc.design.Rmin, mt.Rmin);
    }
    // the geometric (pinch) minimum is never below the intersection value, and
    // the plant's R lies above it, otherwise BioSTEAM could not have stepped
    const p = rminPinch(pc.eq, { q: mt.q, zf: mt.zf, y_top: mt.y_top, x_bot: mt.x_bot });
    assert.ok(p.Rmin >= Math.max(0, inter.Rmin) * (1 - 1e-3), `${sid} ${id}: pinch ${p.Rmin} < intersection ${inter.Rmin}`);
    assert.ok(mt.R > p.Rmin, `${sid} ${id}: plant R ${mt.R} <= pinch Rmin ${p.Rmin}`);
    rows.push(`${sid}/${id}: exported ${mt.Rmin}, intersection ${inter.Rmin.toPrecision(6)}, pinch ${p.Rmin.toPrecision(5)}${pc.floorActive ? ' (floor)' : ''}`);
  }
  // The ethanol rectifier: tangent pinch above the q-line value, below the enforced 1.2
  const A = plantColumn(raw, raw.defaultScenario, ethanolRectifier(raw, raw.defaultScenario).id);
  const pA = rminPinch(A.eq, A.mt);
  assert.ok(pA.Rmin > A.intersection.Rmin * 1.05, 'ethanol-water tangent pinch should exceed the q-line value');
  assert.match(pA.pinch.kind, /tangent/);
  console.log(`  Rmin (q-line intersection, floor inactive): max relative deviation ${worstRmin.toExponential(2)}`);
  console.log('  ' + rows.join('\n  '));
});

test('independent stepping reproduces N, feed stage, trays and height of every column', () => {
  let worst = 0;
  for (const [sid, id] of designed) {
    const pc = plantColumn(raw, sid, id);
    const e = pc.extra, d = pc.design;
    assert.equal(d.N, e.theoretical_stages, `${sid} ${id} N`);
    assert.equal(d.feed.fromTop, e.theoretical_feed_stage, `${sid} ${id} feed stage`);
    assert.equal(d.stages.x.length, e.stages.x.length);
    for (let i = 0; i < e.stages.x.length; i++) {
      const dl = Math.abs(Math.log(d.stages.x[i] / e.stages.x[i]));
      worst = Math.max(worst, dl);
      assert.ok(dl < 0.07, `${sid} ${id} x[${i}] ${d.stages.x[i]} vs ${e.stages.x[i]}`);
    }
    assert.equal(d.valid, e.mccabe_thiele_valid, `${sid} ${id} validity`);
    if (!d.valid) assert.equal(d.reason.split(' ')[0], e.mccabe_thiele_reason.split(' ')[0]);
    assert.equal(actualStages(d.N, d.feed.fromTop, pc.calibration.E), e.actual_stages, `${sid} ${id} actual trays`);
    assert.ok(Math.abs(towerHeight(e.actual_stages, pc.calibration.TS) - e.height) < 1e-3, `${sid} ${id} height`);
    const t = stageTable(d);
    assert.equal(t.length, d.N - 1);
    assert.equal(t.find((r) => r.feed)?.fromTop, e.theoretical_feed_stage);
  }
  console.log(`  stage x: max |ln(x_lab/x_BioSTEAM)| = ${worst.toExponential(2)}`);
});

test('duty and size estimate: exact at the plant point, monotonic in R', () => {
  for (const [sid, id] of designed) {
    const pc = plantColumn(raw, sid, id);
    const est = estimatePerformance(pc, pc.design);
    const e = pc.extra;
    // exact up to the 6-digit rounding of the exported flows
    assert.ok(rel(est.Qc, e.condenser_duty) < 1e-5, `${sid} ${id} Qc ${est.Qc} vs ${e.condenser_duty}`);
    assert.ok(rel(est.Qr, e.reboiler_duty) < 1e-5, `${sid} ${id} Qr ${est.Qr} vs ${e.reboiler_duty}`);
    assert.ok(rel(est.D, e.distillate_kmol_per_h) < 1e-3, `${sid} ${id} D ${est.D} vs ${e.distillate_kmol_per_h}`);
    assert.ok(rel(est.diameter, e.diameter) < 1e-5);
    assert.equal(est.Nactual, e.actual_stages);
    // more reflux, more duty
    const hi = estimatePerformance(pc, redesign(pc, { R: pc.mt.R * 1.5 }));
    assert.ok(hi.Qr > est.Qr && Math.abs(hi.Qc) > Math.abs(est.Qc), `${sid} ${id} duty must grow with R`);
    // condenser duty is linear in (R+1) (or R for a partial condenser)
    const f = pc.partial ? (1.5 * pc.mt.R) / pc.mt.R : (1.5 * pc.mt.R + 1) / (pc.mt.R + 1);
    assert.ok(rel(hi.Qc / est.Qc, f) < 1e-9);
    // a colder feed (larger q) needs more reboiler duty
    const cold = estimatePerformance(pc, redesign(pc, { q: pc.mt.q + 0.1 }));
    assert.ok(cold.Qr > est.Qr);
  }
});

test('the reflux trade-off: fewer stages and more duty as R/Rmin grows; Nmin below N', () => {
  for (const [sid, id] of designed) {
    const pc = plantColumn(raw, sid, id);
    const tr = refluxTradeoff(pc, pc.spec);
    const ok = tr.points.filter((p) => p.N != null);
    assert.ok(ok.length > 5, `${sid} ${id}`);
    for (let i = 1; i < ok.length; i++) {
      assert.ok(ok[i].N <= ok[i - 1].N, `${sid} ${id} N not monotonic`);
      assert.ok(ok[i].Qr_MW >= ok[i - 1].Qr_MW - 1e-9, `${sid} ${id} Qr not monotonic`);
    }
    assert.ok(tr.Nmin <= pc.design.N, `${sid} ${id} Nmin ${tr.Nmin} > N ${pc.design.N}`);
    assert.ok(Number.isFinite(tr.fenske.Nmin) && tr.fenske.Nmin > 0);
  }
});

// 115,596 top-level equilibrium evaluations for these cases today (deterministic); the budget leaves
// room for refinements but catches a loop that runs away (a hang would never return at all).
const EVAL_BUDGET = 300000;
test('infeasible and odd inputs return a status within a bounded amount of work instead of hanging or throwing', () => {
  const pc0 = plantColumn(raw, raw.defaultScenario, ethanolRectifier(raw, raw.defaultScenario).id);
  // Bounded by work, not by wall-clock time: every equilibrium evaluation (y, x, T, alpha, ...)
  // goes through a counter, and the whole set of cases must stay under a fixed budget.
  let calls = 0;
  const eq = new Proxy(pc0.eq, { get(t, k) { const v = t[k]; return typeof v === 'function' ? (...a) => { calls++; return v.apply(t, a); } : v; } });
  const pc = { ...pc0, eq };
  const cases = [
    [{ y_top: 0.95 }, STATUS.AZEOTROPE],
    [{ y_top: pc.eq.crossing }, STATUS.AZEOTROPE],
    [{ x_bot: 0.6 }, STATUS.BAD_SPEC],
    [{ zf: 0.9, y_top: 0.85 }, STATUS.BAD_SPEC],
    [{ x_bot: 0 }, STATUS.BAD_SPEC],
    [{ y_top: 1.2 }, STATUS.BAD_SPEC],
    [{ zf: NaN }, STATUS.BAD_SPEC],
    [{ R: 0 }, STATUS.BELOW_MIN_REFLUX],
    [{ R: -1 }, STATUS.BELOW_MIN_REFLUX],
    [{ R: 0.5 }, STATUS.BELOW_MIN_REFLUX],
    [{ R: 1.0 }, STATUS.BELOW_MIN_REFLUX],     // above the q-line value 0.96, below the tangent pinch 1.07
    [{ x_bot: 1e-12, R: 1.07 }, null],
  ];
  for (const [ch, want] of cases) {
    const d = designColumn(pc.eq, { ...pc.spec, ...ch });
    if (want) assert.equal(d.status, want, `${JSON.stringify(ch)} -> ${d.status}`);
    assert.ok(Object.values(STATUS).includes(d.status));
    if (d.status !== STATUS.OK && d.status !== STATUS.NOT_TEXTBOOK) assert.ok(d.messages.length > 0, JSON.stringify(ch));
    const est = estimatePerformance(pc, d);   // never throws
    void est;
  }
  // q exactly 1 is nudged like BioSTEAM; saturated vapour and superheated feeds work
  assert.equal(nudgeQ(1), 0.9999);
  for (const q of [1, 0, -0.3, 1.5]) {
    const d = designColumn(pc.eq, { ...pc.spec, q, R: undefined, k: 1.3 });
    assert.ok([STATUS.OK, STATUS.NOT_TEXTBOOK].includes(d.status), `q=${q}: ${d.status} ${d.messages}`);
  }
  // runaway stage counts are capped
  const near = designColumn(pc.eq, { ...pc.spec, R: undefined, k: 1, RminFloor: 0, y_top: pc.eq.crossing - 1e-6 }, { pinch: false });
  assert.ok([STATUS.TOO_MANY, STATUS.BELOW_MIN_REFLUX].includes(near.status), near.status);
  const st = stepStages(pc.eq, operatingLines({ ...pc.spec, R: 0.2 }), pc.spec);
  assert.ok(st.error === 'stall' || st.error === 'too_many');
  // stepping is capped per section, and the whole set stays within a fixed number of evaluations
  assert.ok(st.x.length <= 2 * MAX_STEPS_PER_SECTION + 2, `stall stepped ${st.x.length}`);
  assert.ok(!near.stages || near.stages.x.length <= 2 * MAX_STEPS_PER_SECTION + 2, `near-azeotrope stepped ${near.stages?.x.length}`);
  assert.ok(calls > 0 && calls < EVAL_BUDGET, `${calls} equilibrium evaluations (budget ${EVAL_BUDGET})`);
});

test('azeotrope study: minimum stages grow without bound toward the azeotrope', () => {
  const pc = ethanolRectifier(raw, raw.defaultScenario);
  const az = azeotropeStudy(pc.eq, pc.spec);
  assert.ok(Math.abs(az.x_az - raw.thermo.ethanol_water.azeotrope.x) < 2e-3, `crossing ${az.x_az}`);
  const N = az.points.map((p) => p.Nmin);
  for (let i = 1; i < N.length; i++) assert.ok(N[i] >= N[i - 1]);
  assert.ok(N[N.length - 1] > 3 * N[0]);
  const tr = totalReflux(pc.eq, { x_bot: pc.spec.x_bot, y_top: pc.spec.y_top });
  assert.equal(tr.status, 'ok');
});

test('decanter: lever rule on the binodal tie line reproduces the simulated split', () => {
  const ibo = isobutanolScenarios(raw);
  assert.ok(ibo.length >= 1);
  for (const sid of ibo) {
    const dec = decanterAnalysis(raw, sid);
    assert.ok(dec, sid);
    // the layers' compositions are the binodal at the decanter temperature
    assert.ok(Math.abs(dec.organic.bin.x - dec.tie.x_organic) < 1e-3, `${sid} organic ${dec.organic.bin.x} vs ${dec.tie.x_organic}`);
    assert.ok(Math.abs(dec.aqueous.bin.x - dec.tie.x_aqueous) < 1e-3, `${sid} aqueous`);
    assert.ok(rel(dec.lever.fracOrgLever, dec.lever.fracOrgSim) < 1e-3, `${sid} lever ${dec.lever.fracOrgLever} vs ${dec.lever.fracOrgSim}`);
    assert.ok(rel(dec.lever.orgFlowLever, dec.lever.orgFlowSim) < 1e-3);
    // mass balance of the decanter
    assert.ok(rel(dec.organic.bin.F + dec.aqueous.bin.F, dec.feed.bin.F) < 1e-4);
    // the organic layer feeds a column whose product is nearly dry isobutanol
    assert.equal(dec.organic.dest?.kind, 'distillation_column');
    assert.ok(dec.product && dec.product.purity_w > 0.99, `${sid} product purity`);
    // what-if: warmer decanter, less isobutanol in the organic layer, wider... (binodal narrows)
    const cold = decanterAnalysis(raw, sid, { T: 300 }), hot = decanterAnalysis(raw, sid, { T: 350 });
    assert.ok(hot.whatIf.x_organic < cold.whatIf.x_organic);
  }
  const b = makeBinodal(raw.thermo);
  assert.ok(b.outliers.length <= 3, 'binodal outliers');
  for (const o of b.outliers) assert.ok(o.T > b.Tmin && o.T < b.Tmax);
  // no decanter analysis where the isobutanol train is idle
  for (const sid of scenarioIds.filter((s) => !ibo.includes(s))) assert.equal(decanterAnalysis(raw, sid), null);
});

test('molecular sieve: dries the rectifier distillate past the azeotrope', () => {
  const xaz = raw.thermo.ethanol_water.azeotrope.x;
  for (const sid of scenarioIds) {
    const sv = sieveAnalysis(raw, sid);
    if (!sv) continue;
    assert.equal(sv.column?.kind, 'distillation_column');
    assert.ok(sv.inlet.bin.x < xaz, `${sid}: sieve feed beyond azeotrope?`);
    assert.ok(sv.product.bin.x > xaz, `${sid}: sieve product not past the azeotrope`);
  }
});

test('CSV export of a construction', () => {
  const [sid, id] = designed[0];
  const pc = plantColumn(raw, sid, id);
  const csv = stagesCSV(pc.design, pc, { scenario: sid });
  const lines = csv.trim().split('\n').filter((l) => !l.startsWith('#'));
  assert.equal(lines.length, pc.design.N);    // header + N - 1 steps
  assert.match(lines[0], /^stage_from_top,/);
  assert.equal(validity(pc.design.stages, pc.spec).valid, pc.extra.mccabe_thiele_valid);
});

test('predict-then-check questions: 5-8 per scenario, every number finite', async () => {
  const { buildQuestions } = await import('../src/lab/dl_questions.js');
  for (const sid of Object.keys(raw.scenarios)) {
    const qs = buildQuestions(raw, sid);
    assert.ok(qs.length >= 5 && qs.length <= 8, `${sid}: ${qs.length} questions`);
    for (const q of qs) {
      assert.ok(q.prompt && q.answer, `${sid} ${q.id}: prompt and answer`);
      assert.doesNotMatch(q.prompt + q.answer, /NaN|undefined|Infinity|null/, `${sid} ${q.id}`);
    }
  }
});

test('stage counting: N is BioSTEAM\u2019s count (steps + 1); Fenske and fractional stepping are compared on one basis', () => {
  assert.match(COUNTING, /steps \+ 1/);
  for (const [sid, id] of designed) {
    const pc = plantColumn(raw, sid, id);
    const st = pc.us.extra.stages;
    // the exported staircase has N points and N - 1 equilibrium steps
    assert.equal(pc.design.N, pc.us.extra.theoretical_stages, `${sid} ${id}`);
    assert.equal(st.x.length ?? st.length, pc.design.N, `${sid} ${id}: exported points = N`);
    assert.equal(stageTable(pc.design).length, pc.design.N - 1, `${sid} ${id}: one table row per step`);
    const tr = totalReflux(pc.eq, pc.spec);
    if (tr.status !== 'ok') continue;
    const m = minimumStagesSummary(tr);
    assert.equal(m.N, m.steps + 1, `${sid} ${id}`);
    assert.ok(m.stepsFrac <= m.steps && m.stepsFrac > m.steps - 1, `${sid} ${id}: fractional steps within the last step`);
    assert.equal(m.fenskeAsN, m.fenske + 1);
  }
  // the reviewer's case: D202 in A, 11 (count) vs Fenske 10.3 (steps) -> 11.3 vs 10.64 on N's basis
  const pc = plantColumn(raw, 'A', 'D202');
  const m = minimumStagesSummary(totalReflux(pc.eq, pc.spec));
  assert.equal(m.N, 11); assert.equal(m.steps, 10);
  assert.ok(Math.abs(m.stepsFrac - 9.64) < 0.01, `fractional steps ${m.stepsFrac}`);
  assert.ok(Math.abs(m.fenske - 10.3) < 0.05, `Fenske ${m.fenske}`);
  // on one basis Fenske and the staircase differ by the constant-alpha error only (< 10 %), not by a count offset
  assert.ok(Math.abs(m.fenskeAsN - (m.stepsFrac + 1)) / (m.stepsFrac + 1) < 0.1);
});

test('binodal: the two exported LLE outliers (57.5 and 85.0 \u00b0C) are dropped, leaving a smooth curve', () => {
  const b = makeBinodal(raw.thermo);
  assert.deepEqual(b.outliers.map((o) => Math.round((o.T - 273.15) * 10) / 10), [57.5, 85]);
  // at the outlier temperatures at(T) follows the neighbours, not the outlier
  for (const o of b.outliers) {
    const t = b.at(o.T);
    const i = o.index;
    for (const key of ['x_aqueous', 'x_organic']) {
      const v = raw.thermo.isobutanol_water.binodal[key], T = raw.thermo.isobutanol_water.binodal.T;
      const lin = v[i - 1] + (o.T - T[i - 1]) / (T[i + 1] - T[i - 1]) * (v[i + 1] - v[i - 1]);
      assert.ok(Math.abs((key === 'x_aqueous' ? t.x_aqueous : t.x_organic) - lin) < 1e-9, key);
    }
  }
  // no kink left: second differences of the kept points stay small
  const keep = b.T.map((_, i) => i).filter((i) => !b.outliers.some((o) => o.index === i));
  for (const key of ['x_aqueous', 'x_organic']) {
    for (let j = 1; j < keep.length - 1; j++) {
      const [a, c, d] = [keep[j - 1], keep[j], keep[j + 1]];
      const t = (b.T[c] - b.T[a]) / (b.T[d] - b.T[a]);
      assert.ok(Math.abs(b[key][c] - (b[key][a] + t * (b[key][d] - b[key][a]))) <= 0.004, `${key} at ${b.T[c]}`);
    }
  }
});

// Live BioSTEAM at changed reflux (simulation-fidelity review, round 1): the flowsheet's own
// BinaryDistillation re-simulated with k = R/Rmin changed, numbers copied here.
// [scenario, column, k, Rmin, R, N theoretical, feed stage, actual trays, height (ft), diameter (ft), condenser duty (kJ/h), reboiler duty (kJ/h)]
const BIOSTEAM_CHANGED_REFLUX = [
  ["A", "D202", 1.05, 1.2, 1.26, 27, 19, 45, 77.4644, 9.4739, -28416232, 46214862],
  ["A", "D202", 1.5, 1.2, 1.7999999999999998, 17, 10, 29, 53.8484, 10.5792, -40594706, 59034309],
  ["A", "D202", 2.0, 1.2, 2.4, 15, 8, 25, 47.9444, 11.6848, -54126363, 73278158],
  ["A", "D202", 3.0, 1.2, 3.5999999999999996, 13, 7, 21, 42.0404, 13.6291, -81189707, 101765888],
  ["A", "D201", 1.05, 0.43797270859281645, 0.4598713440224573, 16, 5, 29, 53.8484, 7.6683, -41213070, 98853425],
  ["A", "D201", 1.5, 0.43797270859281645, 0.6569590628892247, 12, 3, 21, 42.0404, 8.1972, -46776978, 104710170],
  ["A", "D201", 2.5, 0.43797270859281645, 1.0949317714820412, 10, 3, 18, 37.6124, 9.2634, -59141218, 117725160],
  ["A", "D201", 4.0, 0.43797270859281645, 1.7518908343712658, 9, 3, 16, 34.6604, 10.6634, -77687578, 137247644],
  ["opt_PI_TRY_informed", "D202", 1.05, 1.2, 1.26, 30, 22, 51, 86.3204, 6.3162, -12630581, 21858425],
  ["opt_PI_TRY_informed", "D202", 1.5, 1.2, 1.7999999999999998, 19, 12, 33, 59.7524, 7.0531, -18043727, 27556473],
  ["opt_PI_TRY_informed", "D202", 2.0, 1.2, 2.4, 16, 9, 28, 52.3724, 7.7902, -24058341, 33887647],
  ["opt_PI_TRY_informed", "D202", 3.0, 1.2, 3.5999999999999996, 14, 8, 24, 46.4684, 9.0864, -36087584, 46550007],
  ["opt_PI_TRY_informed", "D201", 1.05, 0.3, 0.315, 6, 1, 11, 27.2804, 7.2074, -31557229, 100464333],
  ["opt_PI_TRY_informed", "D201", 1.5, 0.3, 0.44999999999999996, 6, 2, 11, 27.2804, 7.392, -34796945, 103874560],
  ["opt_PI_TRY_informed", "D201", 2.5, 0.3, 0.75, 6, 2, 11, 27.2804, 7.7972, -41996313, 111452842],
  ["opt_PI_TRY_informed", "D201", 4.0, 0.3, 1.2, 6, 2, 11, 27.2804, 8.7664, -52795365, 122820265]

];

test('changed reflux against live BioSTEAM: exact stage design, labelled estimates within their stated bounds', () => {
  let trayMiss = 0;
  for (const [sid, id, k, Rmin, R, N, feed, actual, Hft, Dft, Qc, Qr] of BIOSTEAM_CHANGED_REFLUX) {
    const pc = plantColumn(raw, sid, id);
    const d = designColumn(pc.eq, { ...pc.spec, R: undefined, k, RminFloor: pc.RminFloor });
    const tag = `${sid} ${id} k=${k}`;
    // re-solved exactly as BioSTEAM does
    assert.ok(Math.abs(d.Rmin - Rmin) <= 1e-3 * Rmin, `${tag} Rmin ${d.Rmin} vs ${Rmin}`);
    assert.ok(Math.abs(d.R - R) <= 1e-3 * R, `${tag} R`);
    assert.equal(d.N, N, `${tag} N`);
    assert.equal(d.feed.fromTop, feed, `${tag} feed stage`);
    const e = estimatePerformance(pc, d);
    assert.ok(Math.abs(e.Qc - Qc) / Math.abs(Qc) < 1e-3, `${tag} condenser ${e.Qc} vs ${Qc}`);
    // estimates, tagged as such in the lab: trays and height +-1 tray, reboiler within 3 %, diameter within 6 %
    assert.ok(Math.abs(e.Nactual - actual) <= 1, `${tag} actual trays ${e.Nactual} vs ${actual}`);
    if (e.Nactual !== actual) trayMiss++;
    assert.ok(Math.abs(e.height - Hft * 0.3048) <= 0.46, `${tag} height ${e.height} vs ${Hft * 0.3048}`);
    assert.ok(Math.abs(e.Qr - Qr) / Qr < 0.03, `${tag} reboiler ${e.Qr} vs ${Qr}`);
    assert.ok(Math.abs(e.diameter - Dft * 0.3048) / (Dft * 0.3048) < 0.06, `${tag} diameter ${e.diameter} vs ${Dft * 0.3048}`);
  }
  // the tray count is an estimate (BioSTEAM's O'Connell efficiency needs liquid viscosities the export does not carry)
  assert.ok(trayMiss <= 6, `${trayMiss} of 16 tray counts off by one`);
});

// ---------------------------------------------------------------------------
// The text of the McCabe-Thiele tab at every slider extreme (code review, round 1):
// no "null", "undefined", "NaN", "Infinity", e-notation or negative counts anywhere.
import { mtText, sliderBounds, noStagesReason } from '../src/lab/dl_mtmodel.js';
import { buildQuestions } from '../src/lab/dl_questions.js';
import { sci as dlSci, parseNum } from '../src/lab/dl_fmt.js';
import { sci as uiSci } from '../src/ui/format.js';
import { fmtc, tickLabel } from '../src/lab/dl_svg.js';
import { comp } from '../src/lab/dl_ui.js';

const BAD_TEXT = /\b(null|undefined|NaN|Infinity)\b|\d(e[-+]?\d)/;
function cases(pc) {
  const B = sliderBounds(pc);
  const out = [{}];
  for (const [key, r] of Object.entries(B)) for (const v of [r.min, r.max]) out.push({ [key]: v });
  // values a person could type before the box holds them to the range, and the classic edge cases
  out.push({ k: 1 }, { R: 1e-12 }, { R: 0 }, { R: 1e6 }, { q: 0 }, { q: 1 }, { k: 1e-9 }, { y_top: 0.999999 }, { x_bot: 1e-12 });
  return out;
}
test('McCabe-Thiele tab text: clean at every slider extreme, in every scenario the review named', () => {
  const sids = ['A', 'B', 'opt_PI_TRY_informed', 'opt_IBO_titer'];
  let n = 0, noN = 0;
  for (const sid of sids) {
    for (const c of listColumns(raw, sid).filter((x) => x.designed)) {
      const pc = plantColumn(raw, sid, c.id);
      for (const edits of cases(pc)) {
        const edited = Object.keys(edits).length > 0;
        const spec = { ...pc.spec, ...edits };
        if (edits.k != null) spec.R = undefined;
        const design = edited ? designColumn(pc.eq, spec) : pc.design;
        const est = estimatePerformance(pc, design);
        const trade = refluxTradeoff(pc, spec);
        pc.plantTotalReflux ??= totalReflux(pc.eq, pc.spec);
        for (const stepLimit of [null, 1, 999]) {
          const t = mtText(pc, { design, est, trade, spec }, { edited, sid, edits, stepLimit });
          const all = [t.footer, t.counting, t.stepInfo, t.caption ?? '', t.designMsg ?? '', t.title, ...t.rows.flat().filter((x) => x != null), ...t.strip.flat(), ...(design.messages ?? [])].join('\n');
          const tag = `${sid} ${c.id} ${JSON.stringify(edits)} step ${stepLimit}`;
          assert.ok(!BAD_TEXT.test(all), `${tag}: ${all.match(BAD_TEXT)?.[0]} in\n${all.split('\n').find((l) => BAD_TEXT.test(l))}`);
          // counts: plant and yours, never negative, either a whole number or a dash
          for (const i of [0, 1, 2, 7]) for (const cell of t.rows[i].slice(1, 3)) if (cell != null) assert.match(String(cell), /^(—|≈ \d+ \(±1, estimate\)|\d+)$/, `${tag} row ${t.rows[i][0]}: ${cell}`);
          assert.ok(!/(^|[^\w.])[-−]\d+ (equilibrium )?steps/.test(all), `${tag}: negative step count`);
          if (design.N == null) {
            assert.equal(t.caption, null, `${tag}: no stage table without N`);
            assert.ok(t.noStages && t.noStages === noStagesReason(design));
            if (design.status === STATUS.BELOW_MIN_REFLUX) assert.match(t.designMsg ?? t.noStages, /pinches the equilibrium curve/);
            for (const i of [0, 1, 2]) assert.equal(t.rows[i][2], '—', `${tag}: ${t.rows[i][0]} hidden without N`);
            assert.equal(t.rows[16][2], '—', `${tag}: height hidden without N`);
          }
          n++; if (design.N == null) noN++;
        }
        // CSV keeps machine-readable e-notation for numbers; it must still have no missing values
        if (design.N != null) {
          const bad = stagesCSV(design, pc, { scenario: sid }).split('\n').find((l) => /\b(null|undefined|NaN|Infinity)\b/.test(l));
          assert.equal(bad, undefined, `${sid} ${c.id} ${JSON.stringify(edits)} CSV: ${bad}`);
        }
      }
    }
    const strings = (o) => (typeof o === 'string' ? [o] : o && typeof o === 'object' ? Object.values(o).flatMap(strings) : []);
    for (const q of buildQuestions(raw, sid)) for (const str of strings(q)) assert.ok(!BAD_TEXT.test(str), `${sid} question: ${str}`);
  }
  assert.ok(n > 300 && noN > 10, `${n} texts, ${noN} without a finite N`);
});

test('numbers: one scientific style (×10 with superscripts, true minus) and forgiving typed input', () => {
  assert.equal(dlSci, uiSci, 'the lab uses the shared formatter');
  assert.equal(dlSci(1e-4, 2), '1.0×10⁻⁴');
  // the lab's annotations, tick labels, compositions and messages use it
  assert.equal(fmtc(1e-4), '1.0×10⁻⁴');
  assert.equal(tickLabel(1e-4, true), '10⁻⁴');
  assert.equal(tickLabel(2e-5), '2×10⁻⁵');
  assert.equal(comp(3.9e-6), '3.9×10⁻⁶');
  assert.match(designColumn(plantColumn(raw, 'A', 'D201').eq, { ...plantColumn(raw, 'A', 'D201').spec, R: 1e-12 }).messages.join(' '), /1\.00×10⁻¹²/);
  const ok = { '0.5': 0.5, '0,5': 0.5, ' 2 ': 2, '1e-4': 1e-4, '1.0×10⁻⁴': 1e-4, '−2': -2, '2x10^-3': 0.002, '.5': 0.5 };
  for (const [s, v] of Object.entries(ok)) assert.equal(parseNum(s), v, s);
  for (const s of ['abc', '', '1,2,3', '1.000,5', 'NaN', 'Infinity', '1e400', '0x10', '--1', '1..2']) assert.equal(parseNum(s), null, s);
});
