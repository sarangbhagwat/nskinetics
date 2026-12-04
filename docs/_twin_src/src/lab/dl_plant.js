// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Distillation lab: everything the lab reads from plant_data.json, and the
// estimates it builds on top of it. Pure, no DOM; takes the raw data object
// (`data.raw` in the app, the parsed JSON in node).
//
//   listColumns(raw, sid)          distillation columns, active ones first
//   plantColumn(raw, sid, id)      the plant's design of one column + calibration
//   estimatePerformance(pc, d)     duties, flows, diameter, height of a design (ESTIMATE)
//   decanterAnalysis(raw, sid, T?) U202-type decanter: tie line, lever rule vs. simulation
//   sieveAnalysis(raw, sid)        molecular sieve after the ethanol rectifier
//   isobutanolScenarios(raw)       scenarios whose decanter loop runs
//
// Nothing here hard-codes a unit or scenario id: units are found by kind
// (`distillation_column`, `decanter`, `molecular_sieve`) and by following
// the stream topology.

import { makeEquilibrium, makeBinodal, massFrac } from './dl_eq.js';
import { designColumn, effectiveEfficiency, actualStages, towerHeight, rminIntersection } from './dl_mt.js';

const KJH_PER_MW = 3.6e6;

export const unitById = (raw, id) => raw.units.find((u) => u.id === id) ?? null;
const streamById = (raw, id) => raw.streams.find((s) => s.id === id) ?? null;
const MWof = (raw, chem) => raw.chemicals.find((c) => c.id === chem)?.MW ?? null;
export const scenarioOf = (raw, sid) => raw.scenarios[sid] ?? raw.scenarios[raw.defaultScenario];

/** Molar flows (kmol/h) by chemical of a stream state. */
export function molarComp(raw, st) {
  const out = {};
  for (const [c, kg] of Object.entries(st?.comp ?? {})) {
    const mw = MWof(raw, c);
    if (mw) out[c] = kg / mw;
  }
  return out;
}

/** Inactive-unit explanation from the content, passed in by the UI (keeps this module data-only). */
export function listColumns(raw, sid, { inactiveText } = {}) {
  const sc = scenarioOf(raw, sid);
  const cols = raw.units.filter((u) => u.kind === 'distillation_column').map((u, order) => {
    const us = sc.units[u.id] ?? {};
    const e = us.extra ?? {};
    const mt = e.mccabe_thiele ?? null;
    let why = null;
    if (!us.active) why = inactiveText?.(u.id) || `${u.label} carries no flow in this scenario (inactive).`;
    else if (e.bypassed) why = inactiveText?.(u.id) || `${u.label} is bypassed in this scenario: its light key (${(e.LHK ?? [])[0] ?? '?'}) is absent, so it has no design, duty or cost.`;
    else if (!mt) why = `${u.label} has no McCabe-Thiele design in the data for this scenario.`;
    return {
      id: u.id, label: u.label, name: u.name, order,
      active: !!us.active, bypassed: !!e.bypassed, designed: !!(us.active && mt && e.stages),
      LHK: e.LHK ?? null, valid: e.mccabe_thiele_valid ?? null, reason: e.mccabe_thiele_reason ?? null, why,
    };
  });
  // designed first (process order kept), then bypassed, then idle
  const rank = (c) => (c.designed ? 0 : c.active ? 1 : 2);
  return cols.sort((a, b) => rank(a) - rank(b) || topoOrder(raw, a.id) - topoOrder(raw, b.id) || a.order - b.order);
}

/** Process order of a unit: its index in the areas' unit lists (else large). */
function topoOrder(raw, id) {
  let k = 0;
  for (const a of raw.areas) for (const u of a.units) { if (u === id) return k; k++; }
  return 1e6;
}

/** Feed keys from the column's inlet streams: {F_LHK, F_mol, LK, HK, zf}. */
function feedKeys(raw, sc, unit, LHK) {
  let L = 0, H = 0, Ftot = 0, Hin = 0;
  for (const sid of unit.ins) {
    if (!sid) continue;
    const st = sc.streams[sid];
    if (!st) continue;
    const m = molarComp(raw, st);
    L += m[LHK[0]] ?? 0; H += m[LHK[1]] ?? 0;
    Ftot += st.F_mol ?? 0; Hin += st.H ?? 0;
  }
  return { L, H, F_LHK: L + H, F_mol: Ftot, zf: L / (L + H), H_in: Hin };
}

/**
 * The plant's design of a column in a scenario, with everything the lab
 * needs to redraw it and to estimate how it responds to new specs.
 * Returns null if the column has no McCabe-Thiele design there.
 */
export function plantColumn(raw, sid, id) {
  const sc = scenarioOf(raw, sid);
  const unit = unitById(raw, id);
  const us = sc?.units?.[id];
  const e = us?.extra;
  const mt = e?.mccabe_thiele;
  if (!unit || !us?.active || !mt || !e.stages) return null;
  const eq = makeEquilibrium(raw.thermo, mt.equilibrium);
  if (!eq) return null;
  const LHK = [mt.light_key, mt.heavy_key];
  // The enforced floor BioSTEAM applied (Rmin = max(intersection, floor)): known
  // only when it was active, i.e. when the q-line intersection gives less.
  const inter = rminIntersection(eq, mt);
  const floorActive = !(inter.ok && inter.Rmin >= mt.Rmin * (1 - 2e-3));
  const RminFloor = floorActive ? mt.Rmin : 0;
  const spec = { y_top: mt.y_top, x_bot: mt.x_bot, zf: mt.zf, q: mt.q, R: mt.R, RminFloor };
  const design = designColumn(eq, spec);
  const feed = feedKeys(raw, sc, unit, LHK);
  const D = e.distillate_kmol_per_h;
  const D_LHK = feed.F_LHK * (mt.zf - mt.x_bot) / (mt.y_top - mt.x_bot);
  const partial = !!e.partial_condenser;
  const condensed = partial ? mt.R * D : (mt.R + 1) * D;   // kmol/h the condenser condenses
  const Qc = e.condenser_duty, Qr = e.reboiler_duty;
  const lambda = Qc != null && condensed > 0 ? -Qc / condensed : null;   // kJ/kmol, calibrated
  const Vtop = (mt.R + 1) * D;
  const Vboil = e.boilup_kmol_per_h ?? null;
  const E = effectiveEfficiency(e.theoretical_stages, e.theoretical_feed_stage, e.actual_stages);
  const outs = unit.outs.map((s) => (s ? sc.streams[s] : null));
  const H_out = outs.reduce((a, s) => a + (s?.H ?? 0), 0);
  const MW = LHK.map((c) => MWof(raw, c));
  return {
    sid, id, unit, us, extra: e, mt, eq, LHK, MW, spec, RminFloor, floorActive,
    intersection: inter, design,
    exported: { stages: e.stages, N: e.theoretical_stages, feed: e.theoretical_feed_stage, Rmin: mt.Rmin, R: mt.R,
      valid: e.mccabe_thiele_valid, reason: e.mccabe_thiele_reason ?? null },
    feed, D, D_LHK, D_nonkey: D - D_LHK, partial,
    calibration: { lambda, Qc, Qr, Vtop, Vboil, q: mt.q, R: mt.R, D, H_in: feed.H_in, H_out,
      diameter: e.diameter, height: e.height, E, TS: e.tray_spacing ?? 0.45, Nactual: e.actual_stages },
    T: { distillate: e.T_distillate, bottoms: e.T_bottoms },
  };
}

/**
 * Duties, flows and size of a design, scaled from the plant's own numbers
 * (an ESTIMATE, exact at the plant's specification):
 *   distillate D = F_keys (zf - x_B)/(x_D - x_B) + light non-keys (unchanged)
 *   condenser   |Q_C| = lambda (R + 1) D   (total condenser; lambda R D for a partial one)
 *               lambda = the plant's |Q_C| per kmol condensed (constant molar overflow)
 *   reboiler    Q_R = Q_R,plant + (|Q_C| - |Q_C,plant|) + (q - q_plant) F lambda
 *               (overall energy balance with the product and feed enthalpies of the plant;
 *               a colder feed, larger q, must be heated to its bubble point inside the column)
 *   boil-up     V' = V'_plant + [(R + 1) D - (R + 1)_plant D_plant] + (q - q_plant) F
 *   diameter    scales with the square root of the larger vapour-flow ratio of the two sections
 *   height      BioSTEAM's rule from actual trays = theoretical stages / the plant's effective efficiency
 */
export function estimatePerformance(pc, d) {
  const cal = pc.calibration;
  if (!d || d.R == null) return null;
  const zf = d.spec.zf, xB = d.spec.x_bot, xD = d.spec.y_top;
  const F = pc.feed.F_LHK;
  const D_LHK = F * (zf - xB) / (xD - xB);
  // shift the plant's distillate by the change of its keys: exact at the plant point
  const D = Math.max(1e-9, pc.D + (D_LHK - pc.D_LHK));
  const B_LHK = F - D_LHK;
  const condensed = pc.partial ? d.R * D : (d.R + 1) * D;
  const Qc = cal.lambda != null ? -cal.lambda * condensed : null;
  const dq = (d.q - cal.q);
  const Qr0 = cal.lambda != null ? cal.Qr + (Math.abs(Qc) - Math.abs(cal.Qc)) + dq * pc.feed.F_mol * cal.lambda : null;
  // a hot (vapour) feed can bring more vapour than the column boils up: the balance then asks
  // for a negative reboiler duty, i.e. these specifications cannot be met with this feed
  const reboilerNone = Qr0 != null && Qr0 <= 0;
  const Qr = reboilerNone ? null : Qr0;
  const Vtop = (d.R + 1) * D;
  const Vboil = cal.Vboil != null ? cal.Vboil + (Vtop - cal.Vtop) + dq * pc.feed.F_mol : null;
  const ratio = Math.max(Vtop / cal.Vtop, Vboil != null && cal.Vboil > 0 ? Vboil / cal.Vboil : 0);
  const diameter = cal.diameter != null && ratio > 0 ? cal.diameter * Math.sqrt(ratio) : null;
  const Nact = d.N != null && d.feed ? actualStages(d.N, d.feed.fromTop, cal.E) : null;
  return {
    D, D_LHK, B_LHK, L: d.R * D, Vtop, Vboil,
    Qc, Qr, Qc_MW: Qc != null ? Qc / KJH_PER_MW : null, Qr_MW: Qr != null ? Qr / KJH_PER_MW : null,
    diameter, Nactual: Nact, height: Nact != null ? towerHeight(Nact, cal.TS) : null,
    w_top: massFrac(xD, pc.MW[0], pc.MW[1]), w_bot: massFrac(xB, pc.MW[0], pc.MW[1]),
    boilupNegative: Vboil != null && Vboil <= 0, reboilerNone, Qr_balance: Qr0,
  };
}

/** The design of pc with some specs changed (k or R, y_top, x_bot, q, zf). */
export function redesign(pc, changes = {}) {
  const spec = { ...pc.spec, ...changes };
  if (changes.k != null && changes.R == null) spec.R = undefined;
  return designColumn(pc.eq, spec);
}

// ------------------------------------------------------------- topology
/** Units upstream of a stream through units of the given kinds (inclusive walk). */
function sourceThrough(raw, streamId, passKinds = ['heat_exchanger', 'pump', 'mixer']) {
  const seen = new Set();
  const found = [];
  const walk = (sid, depth) => {
    if (!sid || depth > 6) return;
    const s = streamById(raw, sid);
    const src = s?.source ? unitById(raw, s.source) : null;
    if (!src || seen.has(src.id)) return;
    seen.add(src.id);
    if (passKinds.includes(src.kind)) { for (const i of src.ins) walk(i, depth + 1); }
    else found.push({ unit: src, stream: sid });
  };
  walk(streamId, 0);
  return found;
}
/** Units downstream of a stream through pass-through kinds. */
function sinkThrough(raw, streamId, passKinds = ['heat_exchanger', 'pump']) {
  const out = [];
  const walk = (sid, depth) => {
    if (!sid || depth > 6) return;
    const s = streamById(raw, sid);
    const snk = s?.sink ? unitById(raw, s.sink) : null;
    if (!snk) { out.push({ unit: null, stream: sid }); return; }
    if (passKinds.includes(snk.kind)) { for (const o of snk.outs) walk(o, depth + 1); }
    else out.push({ unit: snk, stream: sid });
  };
  walk(streamId, 0);
  return out;
}

/** Binary composition of a stream: {x (mole frac of chem a, a+b basis), w (mass), F (kmol/h of a+b), Fm (kg/h of a+b), other}. */
export function binaryOf(raw, st, a, b) {
  const m = molarComp(raw, st);
  const na = m[a] ?? 0, nb = m[b] ?? 0;
  const ma = st?.comp?.[a] ?? 0, mb = st?.comp?.[b] ?? 0;
  const totalMol = Object.values(m).reduce((s, v) => s + v, 0);
  return { x: na + nb > 0 ? na / (na + nb) : null, w: ma + mb > 0 ? ma / (ma + mb) : null,
    F: na + nb, Fm: ma + mb, n: { [a]: na, [b]: nb }, kg: { [a]: ma, [b]: mb },
    other: totalMol - na - nb, xTotal: totalMol > 0 ? na / totalMol : null, T: st?.T ?? null, F_mass: st?.F_mass ?? 0, F_mol: st?.F_mol ?? 0 };
}

/** Scenarios in which a decanter carries flow (the isobutanol train runs). */
export function isobutanolScenarios(raw) {
  const dec = raw.units.filter((u) => u.kind === 'decanter');
  const order = raw.meta?.scenario_order ?? Object.keys(raw.scenarios);
  return order.filter((sid) => dec.some((u) => raw.scenarios[sid]?.units?.[u.id]?.active && (raw.scenarios[sid].streams[u.ins[0]]?.F_mass ?? 0) > 0));
}

/**
 * The decanter of the isobutanol loop: feed, the two layers as simulated, the
 * tie line of the binodal at the decanter temperature and the lever rule.
 * `T` (K) overrides the temperature for the what-if (same feed, binodal at T).
 */
export function decanterAnalysis(raw, sid, { T: Tover = null } = {}) {
  const sc = scenarioOf(raw, sid);
  const dec = raw.units.find((u) => u.kind === 'decanter' && sc.units[u.id]?.active);
  if (!dec) return null;
  const A = 'Isobutanol', W = 'Water';
  const feedSt = sc.streams[dec.ins[0]];
  if (!feedSt || !(feedSt.F_mass > 0)) return null;
  const binodal = makeBinodal(raw.thermo);
  const outs = dec.outs.map((s) => ({ id: s, st: sc.streams[s], bin: binaryOf(raw, sc.streams[s], A, W) }));
  // organic = the layer richer in isobutanol
  const [organic, aqueous] = outs[0].bin.x >= outs[1].bin.x ? [outs[0], outs[1]] : [outs[1], outs[0]];
  const feed = binaryOf(raw, feedSt, A, W);
  const Tsim = organic.st?.T ?? feedSt.T;
  const T = Tover ?? Tsim;
  const tie = binodal ? binodal.at(T) : null;
  const tieSim = binodal ? binodal.at(Tsim) : null;
  const lever = (z, xa, xo) => (z - xa) / (xo - xa);        // mole fraction of the feed (keys) to the organic layer
  const fracOrgSim = organic.bin.F / (organic.bin.F + aqueous.bin.F);
  const fracOrgLever = tieSim ? lever(feed.x, tieSim.x_aqueous, tieSim.x_organic) : null;
  const fracOrgLeverSimX = lever(feed.x, aqueous.bin.x, organic.bin.x);
  const two = tie ? feed.x > tie.x_aqueous && feed.x < tie.x_organic : null;
  const fracOrgT = tie && two ? lever(feed.x, tie.x_aqueous, tie.x_organic) : null;
  const MWa = MWof(raw, A), MWw = MWof(raw, W);
  const layerAt = (frac, x) => {
    const F = feed.F * frac;
    const nA = F * x, nW = F * (1 - x);
    return { F, nA, nW, kg: nA * MWa + nW * MWw, w: massFrac(x, MWa, MWw), x };
  };
  const whatIf = fracOrgT != null ? {
    T, x_aqueous: tie.x_aqueous, x_organic: tie.x_organic,
    organic: layerAt(fracOrgT, tie.x_organic), aqueous: layerAt(1 - fracOrgT, tie.x_aqueous),
    recovery: (feed.F * fracOrgT * tie.x_organic) / (feed.F * feed.x),   // share of the isobutanol to the organic layer
  } : { T, x_aqueous: tie?.x_aqueous ?? null, x_organic: tie?.x_organic ?? null, singlePhase: two === false };
  // topology: where each layer goes, what feeds the decanter
  const destOrg = sinkThrough(raw, organic.id)[0]?.unit ?? null;
  const destAq = sinkThrough(raw, aqueous.id)[0]?.unit ?? null;
  const sources = sourceThrough(raw, dec.ins[0]);
  const feedPath = [];
  { let s = streamById(raw, dec.ins[0]); let k = 0;
    while (s?.source && k++ < 4) { const u = unitById(raw, s.source); if (!u || !['heat_exchanger', 'mixer', 'pump'].includes(u.kind)) break; feedPath.unshift(u); s = streamById(raw, u.ins[0]); } }
  let product = null;
  if (destOrg?.kind === 'distillation_column') {
    const pcol = sc.units[destOrg.id]?.extra;
    // the column's product is the outlet that does not return to the decanter loop
    for (const o of destOrg.outs) {
      const back = sinkThrough(raw, o, ['heat_exchanger', 'pump', 'mixer']).some((d) => d.unit?.id === dec.id);
      if (!back && o) product = { id: o, st: sc.streams[o], bin: binaryOf(raw, sc.streams[o], A, W), column: destOrg, purity_w: (sc.streams[o]?.comp?.[A] ?? 0) / (sc.streams[o]?.F_mass || 1) };
    }
    void pcol;
  }
  return {
    sid, unit: dec, T: Tsim, feed: { id: dec.ins[0], st: feedSt, bin: feed },
    organic: { ...organic, dest: destOrg }, aqueous: { ...aqueous, dest: destAq },
    binodal, tie: tieSim, sources, feedPath, product,
    lever: { fracOrgSim, fracOrgLever, fracOrgLeverSimX,
      orgFlowSim: organic.bin.F, orgFlowLever: fracOrgLever != null ? fracOrgLever * feed.F : null,
      aqFlowSim: aqueous.bin.F, aqFlowLever: fracOrgLever != null ? (1 - fracOrgLever) * feed.F : null },
    whatIf, heteroazeotrope: raw.thermo?.isobutanol_water?.lle ?? null,
    MW: { [A]: MWa, [W]: MWw },
  };
}

/** The molecular sieve that dries the rectifier distillate: inlet and outlet compositions. */
export function sieveAnalysis(raw, sid) {
  const sc = scenarioOf(raw, sid);
  const sieves = raw.units.filter((u) => u.kind === 'molecular_sieve' && sc.units[u.id]?.active);
  const u = sieves[0];
  if (!u) return null;
  const E = 'Ethanol', W = 'Water';
  const inlet = { id: u.ins[0], st: sc.streams[u.ins[0]], bin: binaryOf(raw, sc.streams[u.ins[0]], E, W) };
  const outs = u.outs.map((s) => ({ id: s, st: sc.streams[s], bin: binaryOf(raw, sc.streams[s], E, W) }));
  const [product, recycle] = (outs[0].bin.w ?? 0) >= (outs[1].bin.w ?? 0) ? [outs[0], outs[1]] : [outs[1], outs[0]];
  const col = sourceThrough(raw, u.ins[0]).find((f) => f.unit.kind === 'distillation_column')?.unit ?? null;
  const recycleTo = sinkThrough(raw, recycle.id)[0]?.unit ?? null;
  return { unit: u, extra: sc.units[u.id].extra ?? {}, inlet, product: { ...product }, recycle: { ...recycle, dest: recycleTo }, column: col };
}

/** The active ethanol-water column with the richest distillate (the rectifier). */
export function ethanolRectifier(raw, sid) {
  const sc = scenarioOf(raw, sid);
  let best = null;
  for (const u of raw.units.filter((v) => v.kind === 'distillation_column')) {
    const mt = sc.units[u.id]?.extra?.mccabe_thiele;
    if (!sc.units[u.id]?.active || !mt || mt.equilibrium?.system !== 'ethanol_water') continue;
    if (!best || mt.y_top > best.mt.y_top) best = { id: u.id, mt };
  }
  return best ? plantColumn(raw, sid, best.id) : null;
}

/** Stage temperatures of the exported staircase, reboiler (bottom) to top, with the condenser. */
export function stageTemperatures(pc) {
  const st = pc.exported.stages;
  return st.T.map((T, i) => ({ T, x: st.x[i], y: st.y[i + 1], fromTop: st.x.length - i }));
}
