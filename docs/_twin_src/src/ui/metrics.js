// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Quantities the shell derives from plant_data.json: unit mass and energy
// balances, plant-level ratios, KPI and comparison-column definitions, labels
// of the class-specific `extra` results. Pure: every function takes the raw
// data object (data.raw) and a scenario id; unit-tested in tests/ui.test.mjs.

import { agentName, num, pct } from './format.js';
import { getUnitInfo, unitNoteTexts, noteApplies } from '../content/units.js';
import { renderText } from '../content/placeholders.js';

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);
const sum = (a) => a.reduce((s, x) => s + (isNum(x) ? x : 0), 0);

function topo(raw) {
  if (!raw.__twIndex) {
    Object.defineProperty(raw, '__twIndex', {
      value: {
        unit: new Map(raw.units.map((u) => [u.id, u])),
        stream: new Map(raw.streams.map((s) => [s.id, s])),
        chem: new Map(raw.chemicals.map((c) => [c.id, c])),
        area: new Map(raw.areas.map((a) => [a.id, a])),
      },
      enumerable: false,
    });
  }
  return raw.__twIndex;
}

/**
 * Display tag of a unit: its label, or its id when another unit shares the
 * label (MX6 and MX6_2 are both labelled "MX6").
 */
export function unitTag(raw, unitId) {
  const T = topo(raw);
  if (!T.labelCount) {
    T.labelCount = new Map();
    for (const u of raw.units) T.labelCount.set(u.label, (T.labelCount.get(u.label) ?? 0) + 1);
  }
  const u = T.unit.get(unitId);
  if (!u) return unitId ?? '';
  return (T.labelCount.get(u.label) ?? 0) > 1 ? u.id : (u.label ?? u.id);
}

// ------------------------------------------------------------ mass balance
/**
 * Mass balance of one unit from its connected streams.
 * @returns {{in, out, diff, closure, byComp: [{id, in, out, diff}], inStreams, outStreams}}
 *   in/out kg/h; closure = out/in (1 = closed) or null with no inflow.
 */
export function unitBalance(raw, unitId, scId) {
  const u = topo(raw).unit.get(unitId);
  const sc = raw.scenarios[scId];
  if (!u || !sc) return null;
  const side = (ids) => ids.filter(Boolean).map((id) => sc.streams[id]).filter(Boolean);
  const ins = side(u.ins);
  const outs = side(u.outs);
  const comps = new Map();
  const add = (s, k) => {
    for (const [c, f] of Object.entries(s.comp ?? {})) {
      if (!comps.has(c)) comps.set(c, { id: c, in: 0, out: 0 });
      comps.get(c)[k] += f;
    }
  };
  ins.forEach((s) => add(s, 'in'));
  outs.forEach((s) => add(s, 'out'));
  const fin = sum(ins.map((s) => s.F_mass));
  const fout = sum(outs.map((s) => s.F_mass));
  const byComp = [...comps.values()].map((c) => ({ ...c, diff: c.in - c.out }))
    .sort((a, b) => Math.abs(b.diff) - Math.abs(a.diff) || b.in - a.in);
  return {
    in: fin, out: fout, diff: fin - fout, closure: fin > 0 ? fout / fin : null,
    byComp, inStreams: ins.length, outStreams: outs.length,
  };
}

/** Closure tone: within 0.1 % good, within 1 % warn, else bad. */
export function closureTone(closure) {
  if (!isNum(closure)) return 'neutral';
  const e = Math.abs(1 - closure);
  return e <= 1e-3 ? 'good' : e <= 1e-2 ? 'warn' : 'bad';
}

// ----------------------------------------------------------------- energy
/**
 * Heat utilities of one unit grouped by agent.
 * BioSTEAM books the heat utility of some units twice (the exporter flags
 * them with extra.heat_utilities_counted_twice: the fermentors V406 and the
 * air compressor K330). heating/cooling/net are AS BOOKED; `once` holds the
 * same totals counted once, and `headline` the duty the inspector leads with:
 * the unit's own design duty (extra.reactor_duty) when it has one, else the
 * counted-once net.
 * @returns {{agents: [{agent, kind, T, duty, flow, cost, n}], heating, cooling,
 *   net, power, utilityCost, countedTwice, once: {heating, cooling, net},
 *   headline: {duty, source: 'design'|'once'|'booked'} | null}}
 *   duties kJ/h, flow kmol/h, cost $/h, power kW.
 */
export function unitEnergy(raw, unitId, scId) {
  const st = raw.scenarios[scId]?.units?.[unitId];
  if (!st) return null;
  const meta = new Map((raw.meta.utility_agents ?? []).map((a) => [a.id, a]));
  // A heat-utility entry with a negative flow is a SUPPLY: the unit produces or
  // regenerates that utility for the plant (boiler steam, cooling-tower water,
  // chiller chilled water, the HXN's saved utilities). Positive flow: the unit
  // USES the utility (a reboiler's steam, a condenser's cooling water).
  const role = (hu) => (isNum(hu.flow) && hu.flow !== 0 ? (hu.flow < 0 ? 'supply' : 'use')
    : ((meta.get(hu.agent)?.kind === 'heating') === (hu.duty > 0) ? 'use' : 'supply'));
  const groups = new Map();
  for (const hu of st.heat_utilities ?? []) {
    const r = role(hu);
    const key = `${hu.agent}|${r}`;
    if (!groups.has(key)) {
      const m = meta.get(hu.agent);
      groups.set(key, { agent: hu.agent, kind: m?.kind ?? null, T: m?.T ?? null, role: r, duty: 0, flow: 0, cost: 0, n: 0 });
    }
    const g = groups.get(key);
    g.duty += hu.duty ?? 0; g.flow += hu.flow ?? 0; g.cost += hu.cost ?? 0; g.n += 1;
  }
  const agents = [...groups.values()];
  const hus = st.heat_utilities ?? [];
  const countedTwice = !!st.extra?.heat_utilities_counted_twice;
  const used = agents.filter((a) => a.role === 'use');
  // heating / cooling: utilities the unit USES, by agent kind (as booked)
  const heating = sum(used.filter((a) => a.kind === 'heating').map((a) => a.duty));
  const cooling = sum(used.filter((a) => a.kind === 'cooling').map((a) => a.duty));
  const supplied = agents.filter((a) => a.role === 'supply');
  const net = isNum(st.duty) ? st.duty : sum(hus.map((h) => h.duty));
  const f = countedTwice ? 0.5 : 1;
  const once = { heating: heating * f, cooling: cooling * f, net: net * f };
  let headline = null;
  if (countedTwice && isNum(st.extra?.reactor_duty)) headline = { duty: st.extra.reactor_duty, source: 'design' };
  else if (hus.length) headline = { duty: once.net, source: countedTwice ? 'once' : 'booked' };
  return { agents, heating, cooling, supplied, net, power: st.power ?? 0, utilityCost: st.utility_cost ?? 0, countedTwice, once, headline };
}

/**
 * Heat lines of a unit's operating summary, in the right sense:
 *  - a unit that SUPPLIES a utility: "<agent> produced" (steam) or "<agent>
 *    supplied" (cooling media); the heat exchanger network: "Heating / Cooling
 *    utility saved";
 *  - a utility a facility USES: "<agent> used";
 *  - a process unit: "Heating duty" / "Cooling duty" (counted once), or the
 *    reactor's design duty when the unit's utility is double-booked.
 * @returns {Array<{key, label, duty, tip}>}  duty: kJ/h, positive (magnitude).
 */
export function energySummaryRows(raw, unitId, scId) {
  const en = unitEnergy(raw, unitId, scId);
  const u = topo(raw).unit.get(unitId);
  if (!en || !en.agents.length) return [];
  const rows = [];
  const MW = (x) => `${(Math.abs(x) / 3.6e6).toPrecision(3)} MW`;
  const booked = en.countedTwice ? ` BioSTEAM books this unit's utility twice (net ${MW(en.net)} as booked, sign ${en.net < 0 ? '−' : '+'}); the Energy section shows both.` : '';
  const hxn = u?.kind === 'heat_exchanger_network';
  const x = raw.scenarios[scId].units[unitId].extra ?? {};
  if (hxn && isNum(x.heating_saved) && isNum(x.cooling_saved)) {
    const tip = (w) => `${w} utility the process units no longer buy because the network exchanges heat between hot and cold process streams. BioSTEAM books it on this unit as negative-flow (returned) utility entries.`;
    return [{ key: 'heating_saved', label: 'Heating utility saved', duty: x.heating_saved, tip: tip('Heating') },
      { key: 'cooling_saved', label: 'Cooling utility saved', duty: x.cooling_saved, tip: tip('Cooling') }];
  }
  if (u?.facility || en.supplied.length) {
    for (const a of en.agents) {
      const name = agentName(a.agent);
      const steam = /steam/.test(a.agent);
      if (a.role === 'supply') {
        if (hxn) {
          rows.push({ key: `saved_${a.agent}`, label: a.kind === 'heating' ? `Heating utility saved (${name.toLowerCase()})` : `Cooling utility saved (${name.toLowerCase()})`, duty: Math.abs(a.duty),
            tip: `${a.kind === 'heating' ? 'Heating' : 'Cooling'} utility the process units no longer need because the network exchanges heat between process streams. Booked by BioSTEAM as a negative-flow ${name.toLowerCase()} entry.` });
        } else {
          rows.push({ key: `supply_${a.agent}`, label: steam ? `${name} produced` : `${name} supplied`, duty: Math.abs(a.duty),
            tip: steam ? `Heat delivered to the plant as ${name.toLowerCase()} raised in this unit.` : `Heat this unit takes back from the plant's ${name.toLowerCase()} loop, so the process units can use it for cooling.` });
        }
      } else if (u?.facility) {
        rows.push({ key: `use_${a.agent}`, label: `${name} used`, duty: Math.abs(a.duty),
          tip: a.kind === 'cooling' ? `Heat this unit itself rejects to ${name.toLowerCase()} (for example a turbine condenser or a chiller's condenser).` : `${name} this unit consumes.` });
      }
    }
    if (u?.facility) return rows;
  }
  if (en.headline?.source === 'design') {
    const d = en.headline.duty;
    rows.push({ key: 'reactor', label: `Reactor duty, ${d < 0 ? 'cooling' : 'heating'}`, duty: Math.abs(d), tip: `Heat ${d < 0 ? 'removed from' : 'added to'} the broth, from the reactor's own design.${booked}` });
    return rows;
  }
  const suffix = en.countedTwice ? ' (counted once)' : '';
  if (en.once.heating > 0) rows.push({ key: 'heating', label: `Heating duty${suffix}`, duty: en.once.heating, tip: `Heat supplied to this unit by heating utilities (steam, fired heat), for example a reboiler.${booked}` });
  if (en.once.cooling < 0) rows.push({ key: 'cooling', label: `Cooling duty${suffix}`, duty: -en.once.cooling, tip: `Heat removed from this unit by cooling utilities (cooling or chilled water), for example a condenser.${booked}` });
  return rows;
}

/**
 * Process heating of one scenario, gross of heat integration (kJ/h):
 *  - heating-agent duties of the process units (facilities excluded), each
 *    unit counted once (units flagged as double-booked are halved);
 *  - live steam injected into a process unit (the jet cooker's purchased HP
 *    steam, a boundary vapour stream of water): the heat it gives the mash,
 *    its enthalpy minus that of its condensate at the unit's outlet
 *    temperature (cp of liquid water, 4.18 kJ/kg/K; enthalpies are relative to
 *    liquid at 25 °C).
 * The heat exchanger network's saving (extra.heating_saved) is reported
 * separately so the net (after integration) figure can be shown too.
 */
export const CP_WATER = 4.18; // kJ/kg/K, near 25 °C (kept for simple estimates)
/**
 * Enthalpy of liquid water relative to liquid at 25 °C, kJ/kg, as the model
 * computes it: a fit of ThermoSTEAM's liquid water (the package that produced
 * the export) over 25–250 °C, within 0.15 kJ/kg. At 210 °C it gives 791.8 kJ/kg
 * (steam tables: 897.7 − 104.8 = 792.9; a constant 4.18 kJ/(kg K) would give 773).
 */
const HW = [4.1723983, 2.33681121e-4, -1.11024698e-6, 1.61808818e-8];
export function waterLiquidH(T) {
  const x = T - 298.15;
  return x * (HW[0] + x * (HW[1] + x * (HW[2] + x * HW[3])));
}
export function processHeating(raw, scId) {
  const sc = raw.scenarios[scId];
  const kindOf = new Map((raw.meta.utility_agents ?? []).map((a) => [a.id, a.kind]));
  let utility = 0;
  const doubleBooked = [];
  for (const u of raw.units) {
    if (u.facility) continue;
    const us = sc.units[u.id];
    if (!us) continue;
    const twice = !!us.extra?.heat_utilities_counted_twice;
    let h = 0;
    for (const hu of us.heat_utilities ?? []) if (kindOf.get(hu.agent) === 'heating' && hu.duty > 0) h += hu.duty;
    if (twice && h > 0) doubleBooked.push({ unit: u.id, booked: h, counted: h / 2 });
    utility += twice ? h / 2 : h;
  }
  const liveSteam = [];
  for (const s of raw.streams) {
    if (s.source || !s.sink) continue;
    const x = sc.streams[s.id];
    const unit = raw.units.find((u) => u.id === s.sink);
    if (!x || !(x.F_mass > 0) || x.phase !== 'g' || !unit || unit.facility) continue;
    if ((x.comp?.Water ?? 0) / x.F_mass < PURE_WATER || !isNum(x.H)) continue;
    const outs = (unit.outs ?? []).map((id) => sc.streams[id]).filter((o) => o && o.F_mass > 0);
    const mOut = sum(outs.map((o) => o.F_mass));
    const Tout = mOut > 0 ? sum(outs.map((o) => o.F_mass * o.T)) / mOut : 298.15;
    const duty = x.H - x.F_mass * waterLiquidH(Tout); // the condensate stays in the mash as liquid at Tout
    liveSteam.push({ id: s.id, unit: unit.id, duty, enthalpy: x.H, F_mass: x.F_mass, Tout, cost: x.cost ?? 0 });
  }
  const steam = sum(liveSteam.map((l) => l.duty));
  const hxnSaved = sum(raw.units.filter((u) => u.facility).map((u) => sc.units[u.id]?.extra?.heating_saved).filter(isNum));
  const gross = utility + steam;
  return { utility, steam, gross, net: gross - hxnSaved, hxnSaved, liveSteam, doubleBooked };
}

// ------------------------------------------------------------ plant level
const PURE_WATER = 0.99;
/**
 * Plant-level ratios of one scenario, all computed from the data.
 * Water intake: pure-water inlets that cross the boundary (Water >= 99 wt %,
 * liquid), excluding streams the process water center supplies (recycle).
 */
export function plantMetrics(raw, scId) {
  const sc = raw.scenarios[scId];
  const tea = sc.tea ?? {};
  const T = topo(raw);
  const st = (id) => sc.streams[id];
  const boundary = raw.streams.filter((s) => !s.source && s.sink);
  const exits = raw.streams.filter((s) => s.source && !s.sink);
  const flowOf = (s) => st(s.id)?.F_mass ?? 0;
  const feeds = boundary.filter((s) => s.role === 'feed' && flowOf(s) > 0)
    .map((s) => ({ id: s.id, name: s.name || s.label || s.id, F_mass: flowOf(s), cost: st(s.id)?.cost ?? 0, price: st(s.id)?.price ?? 0 }))
    .sort((a, b) => b.F_mass - a.F_mass);
  const products = exits.filter((s) => s.role === 'product')
    .map((s) => ({ id: s.id, name: s.name || s.label || s.id, F_mass: flowOf(s), cost: st(s.id)?.cost ?? 0, price: st(s.id)?.price ?? 0 }))
    .sort((a, b) => b.F_mass - a.F_mass);

  // feedstock: the largest priced solid feed (corn here), found from data
  const feedstock = feeds.find((f) => st(f.id)?.phase === 's') ?? feeds[0] ?? null;
  const prod = tea.production ?? {};
  const etoh = prod.ethanol ?? 0;
  const ibo = prod.isobutanol ?? 0;
  const alcoholProduct = etoh + ibo; // product streams, kg/h (the ethanol product is denatured)
  // pure alcohol in the product streams: the ONE basis of every "per kg of alcohol" ratio
  const pureEtOH = st('ethanol')?.comp?.Ethanol ?? null;
  const pureIBO = st('isobutanol')?.comp?.Isobutanol ?? null;
  const alcohol = (pureEtOH ?? etoh) + (pureIBO ?? ibo); // kg/h of ethanol + isobutanol contained

  const waterIn = boundary.filter((s) => {
    const x = st(s.id);
    return x && x.F_mass > 0 && x.phase === 'l' && !s.supplied_by
      && (x.comp?.Water ?? 0) / x.F_mass >= PURE_WATER;
  }).map((s) => ({ id: s.id, name: s.name || s.label || s.id, water: st(s.id).comp.Water }))
    .sort((a, b) => b.water - a.water);
  const water = sum(waterIn.map((w) => w.water));

  const heat = processHeating(raw, scId);
  const heating = heat.gross;
  const methaneIn = sum(boundary.map((s) => st(s.id)?.comp?.CH4 ?? 0));
  const elec = tea.electricity ?? {};
  const hours = raw.meta.operating_hours;
  const feedRate = feedstock?.F_mass ?? null;
  return {
    feeds, products, feedstock, waterIn,
    production: prod,
    alcohol, // kg/h of alcohol CONTAINED in the products: basis of every *PerAlcohol ratio
    alcoholProduct, // kg/h of the product streams (denatured ethanol + isobutanol product)
    pureEthanol: pureEtOH,
    pureIsobutanol: pureIBO,
    ethanolPerFeed: feedRate ? (pureEtOH ?? etoh) / feedRate : null,
    isobutanolPerFeed: feedRate ? (pureIBO ?? ibo) / feedRate : null,
    alcoholPerFeed: feedRate ? ((pureEtOH ?? etoh) + (pureIBO ?? ibo)) / feedRate : null,
    waterIntake: water,
    waterPerAlcohol: alcohol > 0 ? water / alcohol : null,
    heat, // processHeating(): gross, net, steam, hxnSaved, liveSteam, doubleBooked (kJ/h)
    heatingDemand: heating, // kJ/h, gross of heat integration
    heatingPerAlcohol: alcohol > 0 ? heating / alcohol / 1000 : null, // MJ/kg, gross
    heatingNetPerAlcohol: alcohol > 0 ? heat.net / alcohol / 1000 : null, // MJ/kg, after the HXN
    methaneIn,
    methanePerAlcohol: alcohol > 0 ? methaneIn / alcohol : null,
    electricityConsumed: elec.consumed ?? null, // kW
    electricityProduced: elec.produced ?? null,
    electricityPerAlcohol: alcohol > 0 && isNum(elec.consumed) ? elec.consumed / alcohol : null, // kWh/kg
    feedstockCostShare: tea.AOC && feedstock ? (feedstock.cost * hours) / tea.AOC : null,
    massBalance: sc.mass_balance ?? null,
  };
}

/**
 * Installed cost of every area, complete. tea.by_area follows BioSTEAM's unit
 * groups, which can leave part of a unit's cost in a unit-less group of
 * tea.other_groups (the turbogenerator share of BT801 sits outside area 800).
 * Rule, generic: an other_groups entry with installed cost is added to the one
 * area whose by_area total falls short of the sum of its units' installed costs
 * by that group's cost (within 0.1 %). Then each area total >= each of its
 * units, and the area totals add up to installed_equipment_cost.
 * @returns {{areas: Array<{area, reported, unitSum, installed, groups: [{group, installed}]}>,
 *   unassigned: Array<{group, installed_cost}>, total}}  $.
 */
export function areaCosts(raw, scId) {
  const sc = raw.scenarios[scId];
  const tea = sc?.tea ?? {};
  const areas = raw.areas.map((a) => {
    const rec = (tea.by_area ?? []).find((r) => r.area === a.id);
    const unitSum = sum(a.units.map((id) => sc.units[id]?.installed_cost));
    const reported = rec?.installed_cost ?? unitSum;
    return { area: a.id, reported, unitSum, installed: reported, groups: [] };
  });
  const unassigned = [];
  for (const g of tea.other_groups ?? []) {
    if (!(g.installed_cost > 0)) continue;
    const fits = areas.filter((r) => {
      const gap = r.unitSum - r.installed;
      return gap > 0 && Math.abs(gap - g.installed_cost) <= 1e-3 * Math.max(r.unitSum, 1) + 1;
    });
    if (fits.length === 1) {
      fits[0].groups.push({ group: g.group, installed: g.installed_cost });
      fits[0].installed += g.installed_cost;
    } else unassigned.push(g);
  }
  return { areas, unassigned, total: tea.installed_equipment_cost ?? sum(areas.map((r) => r.installed)) };
}

/**
 * Heat utilities and power by area (tea.by_area), with units whose heat
 * utility BioSTEAM books twice counted once (their extra half removed).
 * Duties are magnitudes, kJ/h, as tea.by_area reports them (the heat
 * exchanger network's are negative: utility saved).
 * @returns {Array<{area, heating, cooling, power, booked: {heating, cooling}, corrected: string[]}>}
 */
export function areaUtilities(raw, scId) {
  const sc = raw.scenarios[scId];
  return (sc.tea?.by_area ?? []).map((r) => {
    const a = topo(raw).area.get(r.area);
    let dh = 0; let dc = 0; const corrected = [];
    for (const id of a?.units ?? []) {
      const en = unitEnergy(raw, id, scId);
      if (!en?.countedTwice) continue;
      corrected.push(id);
      dh += en.heating - en.once.heating;
      dc += Math.abs(en.cooling - en.once.cooling);
    }
    return { area: r.area, heating: r.heating_duty - dh, cooling: r.cooling_duty - dc, power: r.power,
      booked: { heating: r.heating_duty, cooling: r.cooling_duty }, corrected };
  });
}

/** Cost and utility totals of one area (installed cost complete: areaCosts). */
export function areaSummary(raw, areaId, scId) {
  const sc = raw.scenarios[scId];
  const area = topo(raw).area.get(areaId);
  if (!area || !sc) return null;
  const rec = (sc.tea?.by_area ?? []).find((r) => r.area === areaId) ?? null;
  const units = area.units.map((id) => ({ unit: topo(raw).unit.get(id), state: sc.units[id] })).filter((x) => x.unit);
  const total = sc.tea?.installed_equipment_cost ?? null;
  const ac = areaCosts(raw, scId).areas.find((r) => r.area === areaId);
  const installed = ac?.installed ?? sum(units.map((x) => x.state?.installed_cost));
  const util = areaUtilities(raw, scId).find((r) => r.area === areaId) ?? null;
  return {
    area, rec, units, util,
    installed,
    groups: ac?.groups ?? [],
    share: total ? installed / total : null,
    active: units.filter((x) => x.state?.active !== false).length,
  };
}

// --------------------------------------------------------------- KPIs
// A KPI reads one number of a scenario record. `better`: 'up' | 'down' | null.
// `spec` is the display number format; `filters` the placeholder conversions.
const R = (sc) => sc?.fermentation?.results ?? {};
const tea = (sc) => sc?.tea ?? {};

// ------------------------------------------------------ product prices
// A scenario lists in validation.trace_products the alcohols it makes only in
// traces; their minimum selling prices (and the MESP, an ethanol price) are
// numerically defined but meaningless, so they are never shown as numbers.
export const TRACE_NOTE = 'trace product here; its selling price is not meaningful';
export const PRODUCTS = ['ethanol', 'isobutanol'];
export const traceProducts = (sc) => (Array.isArray(sc?.validation?.trace_products) ? sc.validation.trace_products : []);
export const isTrace = (sc, product) => traceProducts(sc).includes(product);
/** The scenario's main product: the first alcohol that is made and is not a trace product. */
export function mainProduct(sc) {
  return PRODUCTS.find((p) => !isTrace(sc, p) && (tea(sc).production?.[p] ?? 0) > 0) ?? 'ethanol';
}
/** Minimum product selling price of a product, $/kg contained, or null (trace or not made). */
export function mpspOf(sc, product) {
  if (isTrace(sc, product)) return null;
  const v = tea(sc).MPSP?.[product];
  return isNum(v) ? v : null;
}
/** MESP ($/GGE), an ethanol price: null when ethanol is a trace product. */
export const mespOf = (sc) => (isTrace(sc, 'ethanol') || !isNum(tea(sc).MESP_per_GGE) ? null : tea(sc).MESP_per_GGE);
/** Why a product's price is not shown, as a sentence, or null when it is shown. */
export function priceNA(sc, product) {
  const P = product[0].toUpperCase() + product.slice(1);
  if (!((tea(sc).production?.[product] ?? 0) > 0) || (!isTrace(sc, product) && !isNum(tea(sc).MPSP?.[product]))) {
    return `No ${product} is made in this scenario, so it has no selling price.`;
  }
  if (isTrace(sc, product)) return `${P} is a ${TRACE_NOTE}.`;
  return null;
}
export const NO_IRR = 'no positive rate of return exists at market prices';

/**
 * The price part of the Economics narrative, built on the scenario's main
 * product: [[title, sentence], ...]. Never quotes a trace product's price and
 * never puts a missing value inside a sentence.
 */
export function marketStory(sc) {
  const t = tea(sc);
  const items = [];
  const main = mainProduct(sc);
  const Main = main[0].toUpperCase() + main.slice(1);
  const mp = mpspOf(sc, main);
  const market = t.prices?.[main];
  if (isNum(mp) && isNum(market)) {
    const gap = market - mp;
    const irr = isNum(t.IRR) ? `the IRR (${pct(t.IRR, 1)})` : null;
    const verdict = gap > 0
      ? `The ${num(gap, '0.3f')} $/kg margin is why ${irr ?? 'the return'} beats the hurdle.`
      : irr ? `It falls ${num(-gap, '0.3f')} $/kg short, so ${irr} misses the hurdle.`
        : `It falls ${num(-gap, '0.3f')} $/kg short, and ${NO_IRR}.`;
    items.push(['Market vs. minimum price', `${Main} sells at ${num(market, '0.3f')} $/kg of ${main} contained; the plant needs ${num(mp, '0.3f')} $/kg (same basis) to earn 15 %. ${verdict}`]);
  } else if (!isNum(t.IRR)) {
    items.push(['Return', `At market prices ${NO_IRR}.`]);
  }
  const traces = PRODUCTS.filter((p) => p !== main && isTrace(sc, p) && (t.production?.[p] ?? 0) > 0);
  if (traces.length) {
    items.push(['Trace products', traces.map((p) => `${priceNA(sc, p)} Only ${num(t.production[p], 'sig3')} kg/h is made, so its minimum price is left out.`).join(' ')]);
  }
  return items;
}

export const KPIS = [
  { id: 'ethanol', label: 'Ethanol', group: 'Production', units: 'kt/y', filters: ['kt/y'], spec: 'sig3', better: 'up',
    get: (sc) => tea(sc).production?.ethanol,
    def: 'Fuel-ethanol product (denatured) leaving storage, kilotonnes per year of operation.' },
  { id: 'isobutanol', label: 'Isobutanol', group: 'Production', units: 'kt/y', filters: ['kt/y'], spec: 'sig3', better: 'up',
    get: (sc) => tea(sc).production?.isobutanol,
    def: 'Isobutanol product leaving storage, kilotonnes per year. Zero for the ethanol-only strain.' },
  { id: 'mpsp_etoh', label: 'MPSP ethanol', group: 'Price', units: '$/kg', spec: '0.3f', better: 'down',
    product: 'ethanol', get: (sc) => mpspOf(sc, 'ethanol'),
    def: 'Minimum product selling price of ethanol, per kg of ethanol contained in the (denatured) product: the price that gives a 15 % IRR with every other product at its market price.' },
  { id: 'mpsp_ibo', label: 'MPSP isobutanol', group: 'Price', units: '$/kg', spec: '0.3f', better: 'down',
    product: 'isobutanol', get: (sc) => mpspOf(sc, 'isobutanol'),
    def: 'Minimum selling price of isobutanol, per kg of isobutanol contained in the product, at a 15 % IRR with ethanol at its market price. Empty when the plant makes no isobutanol.' },
  { id: 'mesp', label: 'MESP', group: 'Price', units: '$/GGE', spec: '0.2f', better: 'down',
    product: 'ethanol', get: mespOf,
    def: 'Minimum ethanol selling price per gallon of gasoline equivalent (same energy as one gallon of gasoline).' },
  { id: 'irr', label: 'IRR', group: 'Return', units: '%', spec: '1f', better: 'up', scale: 100,
    get: (sc) => tea(sc).IRR,
    def: 'Internal rate of return at market prices: the discount rate at which the net present value is zero.' },
  { id: 'tci', label: 'TCI', group: 'Capital', units: 'M$', filters: ['M$'], spec: '1f', better: 'down',
    get: (sc) => tea(sc).TCI,
    def: 'Total capital investment: fixed capital plus working capital needed to build and start the plant.' },
  { id: 'titer_etoh', label: 'Titer EtOH', group: 'Fermentation', units: 'g/L', spec: '1f', better: 'up',
    get: (sc) => R(sc).ethanol_titer,
    def: 'Ethanol concentration at the end of the batch, grams per litre of water in the broth.' },
  { id: 'titer_ibo', label: 'Titer IBO', group: 'Fermentation', units: 'g/L', spec: '1f', better: 'up',
    get: (sc) => R(sc).isobutanol_titer,
    def: 'Isobutanol concentration at the end of the batch, grams per litre of water.' },
  { id: 'tau', label: 'τ batch', group: 'Fermentation', units: 'h', spec: '1f', better: 'down',
    get: (sc) => R(sc).tau ?? sc?.fermentation?.events?.tau,
    def: 'Fermentation time τ of one batch: from inoculation to glucose exhaustion or the time cap.' },
];

/** Value of a KPI for display (scaled, converted), or null. */
export function kpiValue(kpi, sc, hours) {
  const v = kpi.get(sc);
  if (!isNum(v)) return null;
  let x = v * (kpi.scale ?? 1);
  if (kpi.filters?.includes('kt/y')) x = (x * hours) / 1e6;
  else if (kpi.filters?.includes('M$')) x /= 1e6;
  return x;
}

// ---------------------------------------------------- comparison columns
// Columns of the all-scenario comparison table, in groups. get(sc) returns the
// displayed number (already converted); units are those of the shown value.
const P = (sc) => tea(sc).production ?? {};
export function compareGroups(raw) {
  const h = raw.meta.operating_hours;
  const M = (x) => (isNum(x) ? x / 1e6 : null);
  const kty = (x) => (isNum(x) ? (x * h) / 1e6 : null);
  const groups = [
    { id: 'fermentation', label: 'Fermentation', cols: [
      { id: 'titer_etoh', label: 'Titer EtOH', units: 'g/L', spec: '1f', better: 'up', get: (sc) => R(sc).ethanol_titer },
      { id: 'titer_ibo', label: 'Titer IBO', units: 'g/L', spec: '1f', better: 'up', get: (sc) => R(sc).isobutanol_titer },
      { id: 'yield_etoh', label: 'Yield EtOH', units: 'g/g', spec: '0.3f', better: 'up', get: (sc) => R(sc).ethanol_yield },
      { id: 'yield_ibo', label: 'Yield IBO', units: 'g/g', spec: '0.3f', better: 'up', get: (sc) => R(sc).isobutanol_yield },
      { id: 'prod_etoh', label: 'Productivity EtOH', units: 'g/(L·h)', spec: '0.3f', better: 'up', get: (sc) => R(sc).ethanol_productivity },
      { id: 'prod_ibo', label: 'Productivity IBO', units: 'g/(L·h)', spec: '0.3f', better: 'up', get: (sc) => R(sc).isobutanol_productivity },
      { id: 'tau', label: 'τ', units: 'h', spec: '1f', better: 'down', get: (sc) => R(sc).tau },
      { id: 'spikes', label: 'Spikes', units: '', spec: '0f', better: null, get: (sc) => R(sc).n_spikes },
    ] },
    { id: 'market', label: 'Production and price', cols: [
      { id: 'p_etoh', label: 'Ethanol', units: 'kt/y', spec: 'sig3', better: 'up', get: (sc) => kty(P(sc).ethanol) },
      { id: 'p_ibo', label: 'Isobutanol', units: 'kt/y', spec: 'sig3', better: 'up', get: (sc) => kty(P(sc).isobutanol) },
      { id: 'p_ddgs', label: 'DDGS', units: 'kt/y', spec: 'sig3', better: null, get: (sc) => kty(P(sc).DDGS) },
      { id: 'mpsp_etoh', label: 'MPSP EtOH', units: '$/kg', spec: '0.3f', better: 'down', product: 'ethanol', get: (sc) => mpspOf(sc, 'ethanol') },
      { id: 'mpsp_ibo', label: 'MPSP IBO', units: '$/kg', spec: '0.3f', better: 'down', product: 'isobutanol', get: (sc) => mpspOf(sc, 'isobutanol') },
      { id: 'mesp', label: 'MESP', units: '$/GGE', spec: '0.2f', better: 'down', product: 'ethanol', get: mespOf },
      { id: 'irr', label: 'IRR', units: '%', spec: '1f', better: 'up', get: (sc) => (isNum(tea(sc).IRR) ? tea(sc).IRR * 100 : null) },
      { id: 'npv', label: 'NPV', units: 'M$', spec: '1f', better: 'up', get: (sc) => M(tea(sc).NPV) },
    ] },
    { id: 'cost', label: 'Capital and operating cost', cols: [
      { id: 'tci', label: 'TCI', units: 'M$', spec: '1f', better: 'down', get: (sc) => M(tea(sc).TCI) },
      { id: 'iec', label: 'Installed equipment', units: 'M$', spec: '1f', better: 'down', get: (sc) => M(tea(sc).installed_equipment_cost) },
      { id: 'aoc', label: 'AOC', units: 'M$/y', spec: '1f', better: 'down', get: (sc) => M(tea(sc).AOC) },
      { id: 'mat', label: 'Materials', units: 'M$/y', spec: '1f', better: 'down', get: (sc) => M(tea(sc).material_cost) },
      { id: 'util', label: 'Utilities', units: 'M$/y', spec: '1f', better: 'down', get: (sc) => M(tea(sc).utility_cost) },
      { id: 'foc', label: 'FOC', units: 'M$/y', spec: '1f', better: 'down', get: (sc) => M(tea(sc).FOC) },
      { id: 'sales', label: 'Sales', units: 'M$/y', spec: '1f', better: 'up', get: (sc) => M(tea(sc).sales) },
    ] },
    { id: 'areas', label: 'Installed cost by area', cols: [
      ...raw.areas.map((a) => ({
        id: `area_${a.id}`, label: a.name, code: a.code, units: 'M$', spec: '2f', better: 'down',
        get: (sc) => M(areaCosts(raw, sc.id).areas.find((r) => r.area === a.id)?.installed),
      })),
      // cost groups no area could take (none in the current data)
      ...[...new Set(raw.scenarios ? Object.keys(raw.scenarios).flatMap((id) => areaCosts(raw, id).unassigned.map((g) => g.group)) : [])].map((g) => ({
        id: `group_${g}`, label: `${g} (no area)`, units: 'M$', spec: '2f', better: 'down',
        get: (sc) => M(areaCosts(raw, sc.id).unassigned.find((x) => x.group === g)?.installed_cost ?? 0),
      })),
    ] },
  ];
  return groups;
}

// ------------------------------------------------------ extra (class results)
// SI quantities of `extra` and how to show them. `to` is a placeholder
// conversion filter applied for display.
const Q = {
  K: { units: '°C', to: ['C'] }, dK: { units: 'K' },
  Pa: { units: 'bar', to: ['bar'] },
  kJh: { units: 'MW', to: ['MW'] },
  kW: { units: 'kW' }, m: { units: 'm' }, m2: { units: 'm²' }, m3: { units: 'm³' }, h: { units: 'h' },
  kgh: { units: 'kg/h' }, kmolh: { units: 'kmol/h' }, m3h: { units: 'm³/h' }, gL: { units: 'g/L' },
  frac: { units: '', pct: true }, x: { units: 'mol frac.' }, w: { units: 'mass frac.' }, n: { units: '' },
  kWm3: { units: 'kW/m³' }, U: { units: 'kW/(m²·K)' },
};
const EXTRA = {
  mccabe_thiele_valid: ['McCabe–Thiele construction valid', Q.n],
  T: ['Temperature', Q.K], P: ['Pressure', Q.Pa], T_in: ['Inlet temperature', Q.K], T_out: ['Outlet temperature', Q.K],
  P_in: ['Inlet pressure', Q.Pa], P_out: ['Outlet pressure', Q.Pa], T_bottoms: ['Bottoms temperature', Q.K],
  T_distillate: ['Distillate temperature', Q.K], T_min_approach: ['Minimum approach ΔT', Q.dK], LMTD: ['Log-mean ΔT', Q.dK],
  U: ['Overall heat-transfer coefficient', Q.U], area: ['Heat-transfer area', Q.m2], duty: ['Duty', Q.kJh],
  theoretical_stages: ['Theoretical stages', Q.n], theoretical_feed_stage: ['Feed stage (theoretical)', Q.n],
  actual_stages: ['Actual trays', Q.n], stage_efficiency: ['Stage efficiency', Q.frac], tray_spacing: ['Tray spacing', Q.m],
  reflux: ['Reflux ratio', Q.n], minimum_reflux: ['Minimum reflux ratio', Q.n], k_reflux_over_minimum: ['Reflux / minimum', Q.n],
  feed_quality_q: ['Feed quality q', Q.n], z_feed: ['Light key in feed', Q.x], y_top: ['Light key in distillate (spec)', Q.x],
  x_bot: ['Light key in bottoms (spec)', Q.x], condenser_duty: ['Condenser duty', Q.kJh], reboiler_duty: ['Reboiler duty', Q.kJh],
  distillate_kmol_per_h: ['Distillate', Q.kmolh], condensate_kmol_per_h: ['Reflux flow', Q.kmolh], boilup_kmol_per_h: ['Boil-up', Q.kmolh],
  height: ['Height', Q.m], diameter: ['Diameter', Q.m], length: ['Length', Q.m], partial_condenser: ['Partial condenser', Q.n],
  is_divided: ['Divided column', Q.n],
  tau: ['Fermentation time τ', Q.h], tau_max: ['Time cap', Q.h], tau_stop_aeration: ['Aeration stops at', Q.h],
  number_of_reactors: ['Reactors in parallel', Q.n], reactor_volume: ['Volume per reactor', Q.m3], working_volume: ['Working volume per reactor', Q.m3],
  working_volume_fraction: ['Working volume fraction', Q.frac], V_max: ['Maximum reactor size', Q.m3],
  batch_time: ['Batch cycle', Q.h], loading_time: ['Loading time', Q.h], cleaning_and_unloading_time: ['Cleaning and unloading', Q.h],
  recirculation_flow: ['Recirculation flow', Q.m3h], reactor_duty: ['Reactor duty (net)', Q.kJh], n_spikes: ['Glucose spikes fed', Q.n],
  ethanol_titer: ['Ethanol titer', Q.gL], isobutanol_titer: ['Isobutanol titer', Q.gL], cell_density: ['Cell density', Q.gL],
  air_flow_kmol_per_h: ['Air to fermentors', Q.kmolh], stoichiometric_O2_kmol_per_h: ['O₂ demand (stoichiometric)', Q.kmolh],
  spike_feed_residual: ['Spike-feed balance residual', Q.n],
  head: ['Head', Q.m], efficiency: ['Efficiency', Q.frac], power: ['Power', Q.kW], ideal_power: ['Ideal power', Q.kW],
  eta: ['Efficiency', Q.frac], compressors_in_parallel: ['Compressors in parallel', Q.n], driver: ['Driver', Q.n], type: ['Type', Q.n],
  flow: ['Flow', Q.m3h],
  residence_time: ['Residence time', Q.h], volume: ['Volume', Q.m3], vessel_volume: ['Vessel volume', Q.m3], liquid_volume: ['Liquid volume', Q.m3],
  agitation_kW_per_m3: ['Agitation power', Q.kWm3], vessel_type: ['Vessel', Q.n], vessel_material: ['Material', Q.n],
  V: ['Vapor fraction', Q.frac], V_first_effect: ['Vapor fraction, first effect', Q.frac], number_of_effects: ['Effects', Q.n],
  P_effects: ['Effect pressures', Q.Pa], effect_areas: ['Effect areas', Q.m2], water_evaporated: ['Water evaporated', Q.kgh],
  steam_duty: ['Steam duty', Q.kJh],
  electricity_produced: ['Electricity produced', Q.kW], electricity_consumed: ['Electricity consumed (own use)', Q.kW],
  steam_produced_kmol_per_h: ['Steam produced', Q.kmolh], turbine_condenser_duty: ['Turbine condenser duty', Q.kJh],
  boiler_efficiency: ['Boiler efficiency', Q.frac], turbogenerator_efficiency: ['Turbogenerator efficiency', Q.frac],
  natural_gas: ['Natural gas', Q.kgh], biogas: ['Biogas', Q.kgh], solids: ['Solid fuel', Q.kgh], combustion_air: ['Combustion air', Q.kgh],
  flue_gas: ['Flue gas', Q.kgh], CO2_emitted: ['CO₂ emitted', Q.kgh], total_steam_flow: ['Steam flow', Q.kgh], ash: ['Ash', Q.kgh],
  air: ['Air', Q.kgh], evaporation: ['Evaporation', Q.kgh], blowdown: ['Blowdown', Q.kgh], makeup_water: ['Makeup water', Q.kgh],
  process_water: ['Process water', Q.kgh], wash_water: ['Wash water', Q.kgh], gas_flow: ['Gas flow', Q.kgh],
  cooling_water_kmol_per_h: ['Cooling water circulated', Q.kmolh], L_over_G_molar: ['L/G (molar)', Q.n],
  ethanol_recovered: ['Ethanol recovered', Q.kgh], isobutanol_recovered: ['Isobutanol recovered', Q.kgh],
  ethanol_recovery: ['Ethanol recovery', Q.frac], product_w_Ethanol: ['Ethanol in product', Q.w],
  HRT: ['Hydraulic retention time', Q.h], methane: ['Methane', Q.kgh], membrane_modules: ['Membrane modules', Q.n],
  treatment_trains: ['Treatment trains', Q.n], filter_diameter: ['Filter diameter', Q.m], number_of_filters: ['Filters', Q.n],
  number_of_vessels: ['Vessels', Q.n], moisture_content: ['Moisture content', Q.frac], peripheral_area: ['Peripheral area', Q.m2],
  water_recovery: ['Water recovery', Q.frac], split: ['Split to first outlet', Q.frac],
  heating_saved: ['Heating utility saved', Q.kJh], cooling_saved: ['Cooling utility saved', Q.kJh],
  heating_with_integration: ['Heating with integration', Q.kJh], heating_without_integration: ['Heating without integration', Q.kJh],
  cooling_with_integration: ['Cooling with integration', Q.kJh], cooling_without_integration: ['Cooling without integration', Q.kJh],
  new_process_exchangers: ['New process-process exchangers', Q.n], new_utility_exchangers: ['New utility exchangers', Q.n],
  integrated_units: ['Integrated units', Q.n], LHK: ['Light / heavy key', Q.n],
};
// mccabe_thiele_reason is shown as a note with the stage profile (inspector design view)
const HIDDEN_EXTRA = new Set(['stages', 'flow_units', 'bypassed', 'heat_utilities_counted_twice', 'mccabe_thiele_reason']);

/**
 * Readable rows of a unit's `extra`: [{key, label, value, units, raw}].
 * `value` is converted for display (number, string, or array of numbers).
 */
export function extraRows(extra) {
  const rows = [];
  for (const [key, raw] of Object.entries(extra ?? {})) {
    if (HIDDEN_EXTRA.has(key) || raw == null) continue;
    // structured results (stage profiles, McCabe-Thiele construction) have their own
    // views (stage chart, distillation lab); a key-value row cannot show them
    if (typeof raw === 'object' && !Array.isArray(raw)) continue;
    if (Array.isArray(raw) && raw.some((v) => v != null && typeof v === 'object')) continue;
    let label; let q; let auto = false;
    const m = /^(distillate|bottoms|aqueous|organic|product)_([wx])_(.+)$/.exec(key);
    if (EXTRA[key]) [label, q] = EXTRA[key];
    else if (m) {
      label = `${m[3]} in ${m[1]}`;
      q = m[2] === 'x' ? Q.x : Q.w;
    } else { label = key.replace(/_/g, ' '); q = Q.n; auto = true; }
    let units = q.units;
    if (key === 'flow' && extra.flow_units) units = extra.flow_units.replace('hr', 'h');
    const convert = (v) => {
      if (typeof v !== 'number') return v;
      if (q.to?.[0] === 'C') return v - 273.15;
      if (q.to?.[0] === 'bar') return v / 1e5;
      if (q.to?.[0] === 'MW') return v / 3.6e6;
      return v;
    };
    const value = Array.isArray(raw) ? raw.map(convert) : convert(raw);
    rows.push({ key, label: label.charAt(0).toUpperCase() + label.slice(1), value, units, pct: !!q.pct, raw, auto });
  }
  return rows;
}

export { sum as _sum };

// ------------------------------------------------------------ stream table
/**
 * One row per stream of a scenario, in SI-based display units, for the
 * Streams workspace and its CSV export.
 * {id, label, name, source, sink, role, phase, areas: [areaIds], F_mass (kg/h),
 *  F_mol (kmol/h), F_vol (m3/h), T_C, P_bar, H_MW, price ($/kg), cost ($/h),
 *  x_solids, comp: {chem: kg/h}}
 */
export function streamTableRows(raw, scId) {
  const sc = raw.scenarios[scId];
  const T = topo(raw);
  return raw.streams.map((s) => {
    const st = sc.streams[s.id] ?? {};
    const areas = [s.source, s.sink].map((u) => T.unit.get(u)?.area).filter(Boolean);
    return {
      id: s.id, label: s.label ?? '', name: s.name ?? '', source: s.source ?? '', sink: s.sink ?? '',
      sourceLabel: s.source ? unitTag(raw, s.source) : '', sinkLabel: s.sink ? unitTag(raw, s.sink) : '',
      role: s.role, phase: st.F_mass > 0 ? st.phase : null, areas: [...new Set(areas)],
      F_mass: st.F_mass ?? 0, F_mol: st.F_mol ?? 0, F_vol: st.F_vol ?? 0,
      T_C: isNum(st.T) ? st.T - 273.15 : null, P_bar: isNum(st.P) ? st.P / 1e5 : null,
      H_MW: isNum(st.H) ? st.H / 3.6e6 : null, price: st.price ?? 0, cost: st.cost ?? 0,
      x_solids: st.x_solids ?? null, comp: st.comp ?? {},
    };
  });
}

/** Columns of the stream table / export: [{key, label, units, get(row), spec}]. */
export function streamColumns(raw) {
  const base = [
    { key: 'id', label: 'Stream', get: (r) => r.id, text: true },
    { key: 'name', label: 'Name', get: (r) => r.name, text: true },
    { key: 'source', label: 'From', get: (r) => r.sourceLabel, text: true },
    { key: 'sink', label: 'To', get: (r) => r.sinkLabel, text: true },
    { key: 'role', label: 'Role', get: (r) => r.role, text: true },
    { key: 'phase', label: 'Phase', get: (r) => r.phase, text: true },
    { key: 'F_mass', label: 'Mass flow', units: 'kg/h', get: (r) => r.F_mass, spec: 'auto' },
    { key: 'F_mol', label: 'Molar flow', units: 'kmol/h', get: (r) => r.F_mol, spec: 'auto' },
    { key: 'F_vol', label: 'Volumetric flow', units: 'm³/h', get: (r) => r.F_vol, spec: 'auto' },
    { key: 'T_C', label: 'T', units: '°C', get: (r) => (r.F_mass > 0 ? r.T_C : null), spec: '1f' },
    { key: 'P_bar', label: 'P', units: 'bar', get: (r) => (r.F_mass > 0 ? r.P_bar : null), spec: 'sig3' },
    { key: 'H_MW', label: 'Enthalpy flow', units: 'MW', get: (r) => r.H_MW, spec: 'sig3' },
    { key: 'price', label: 'Price', units: '$/kg', get: (r) => r.price || null, spec: 'sig3' },
    { key: 'cost', label: 'Value', units: '$/h', get: (r) => r.cost || null, spec: 'auto' },
  ];
  const comps = raw.chemicals.map((c) => ({ key: `comp:${c.id}`, label: c.name ?? c.id, units: 'kg/h', chem: c.id,
    get: (r) => r.comp[c.id] ?? 0, spec: 'auto' }));
  return { base, comps };
}

// ------------------------------------------------------------ prices
/**
 * Price of a stream with its basis. BioSTEAM prices a stream per kg of the
 * stream (st.price; cost = price x F_mass). The TEA's market price of a main
 * product can be per kg of the chemical it contains (tea.prices.ethanol is per
 * kg of ethanol; the denatured product is 95 % ethanol), so the two differ.
 * @returns {{stream: number, market: number|null, chem: string|null, purity: number|null,
 *   sameBasis: boolean, text: string}|null}  $/kg.
 */
export function priceBasis(raw, scId, streamId) {
  const sc = raw.scenarios[scId];
  const st = sc?.streams?.[streamId];
  if (!st || !isNum(st.price) || st.price === 0) return null;
  const market = sc.tea?.prices?.[streamId];
  const p3 = (x) => x.toFixed(3);
  if (!isNum(market) || Math.abs(market - st.price) <= 1e-3 * Math.abs(st.price)) {
    return { stream: st.price, market: isNum(market) ? market : null, chem: null, purity: null, sameBasis: true, text: `${p3(st.price)} $/kg` };
  }
  // find the chemical whose mass fraction reconciles the two prices
  let chem = null; let purity = null;
  for (const [c, f] of Object.entries(st.comp ?? {})) {
    const x = f / st.F_mass;
    if (x > 0 && Math.abs(market * x - st.price) <= 2e-3 * st.price) { chem = c; purity = x; break; }
  }
  const name = chem ? chem.toLowerCase() : 'the main chemical';
  return { stream: st.price, market, chem, purity, sameBasis: false,
    text: `${p3(st.price)} $/kg of product (= ${p3(market)} $/kg of ${name} contained)` };
}

// ------------------------------------------------------------ composition
/** Pseudo-component: no true molecular weight (BioSTEAM gives such solids MW = 1). */
export const isPseudo = (c) => !!c && isNum(c.MW) && c.MW <= 1.5;

/**
 * Composition rows of a stream: mass flow, wt % and mol %. Mole fractions are
 * over the true molecules only; pseudo-components (isPseudo) get mol: null.
 * @returns {{rows: Array<{id, name, formula, group, kg, wt, mol, pseudo}>, pseudo: string[]}}
 */
export function compositionRows(chemicals, ss) {
  const chem = new Map(chemicals.map((c) => [c.id, c]));
  const entries = Object.entries(ss?.comp ?? {});
  const kmol = (id, f) => { const c = chem.get(id); return c?.MW && !isPseudo(c) ? f / c.MW : null; };
  const molTotal = sum(entries.map(([id, f]) => kmol(id, f)));
  const rows = entries.map(([id, f]) => {
    const c = chem.get(id);
    const m = kmol(id, f);
    return { id, name: c?.name ?? id, formula: c?.formula ?? '', group: c?.group, kg: f, wt: ss.F_mass ? f / ss.F_mass : null,
      mol: m != null && molTotal > 0 ? m / molTotal : null, pseudo: isPseudo(c), conc: ss.F_vol ? f / ss.F_vol : null };
  });
  return { rows, pseudo: rows.filter((r) => r.pseudo).map((r) => r.name) };
}

// ------------------------------------------------------- phase sanity
// Antoine constants, log10(P / bar) = A - B / (T / K + C) (NIST WebBook fits;
// used only to flag obviously impossible states, not for any displayed value).
const ANTOINE = {
  Water: [5.0768, 1659.793, -45.854],
  Ethanol: [5.24677, 1598.673, -46.424],
  Isobutanol: [4.43126, 1236.911, -101.528],
};
/** Boiling temperature of a pure volatile component at P (Pa), °C, or null. */
export function tsatC(chem, P) {
  const k = ANTOINE[chem];
  if (!k || !isNum(P) || P <= 0) return null;
  const [A, B, C] = k;
  return B / (A - Math.log10(P / 1e5)) - C - 273.15;
}
/** Water's boiling temperature at P (Pa), °C. */
export const waterTsatC = (P) => tsatC('Water', P);

/**
 * A stream the simulation reports in a phase its conditions contradict: a
 * liquid made (>= 99 wt %) of volatile components that is hotter than every one
 * of them boils at its pressure, or a mostly-water liquid (>= 50 wt %) hotter
 * than water boils. BioSTEAM does not re-flash every stream, so such states are
 * carried as computed. Returns a short note, or null.
 */
export function phaseOddity(ss) {
  if (!ss || !(ss.F_mass > 0) || ss.phase !== 'l') return null;
  const T = ss.T - 273.15;
  const frac = (c) => (ss.comp?.[c] ?? 0) / ss.F_mass;
  const vol = Object.keys(ANTOINE).filter((c) => frac(c) >= 0.01);
  const volFrac = Object.keys(ANTOINE).reduce((a, c) => a + frac(c), 0);
  let limit = null; let why = '';
  if (volFrac >= 0.99 && vol.length) {
    limit = Math.max(...vol.map((c) => tsatC(c, ss.P)));
    why = `a liquid of ${vol.map((c) => c.toLowerCase()).join(' and ')} at ${T.toFixed(1)} °C, above the boiling point of each of them at ${(ss.P / 1e5).toFixed(2)} bar (highest ${limit.toFixed(0)} °C)`;
  } else if (frac('Water') >= 0.5) {
    limit = tsatC('Water', ss.P);
    why = `a liquid that is ${Math.round(frac('Water') * 100)} wt % water at ${T.toFixed(1)} °C, above the ${limit.toFixed(0)} °C at which water boils at ${(ss.P / 1e5).toFixed(2)} bar`;
  }
  if (limit == null || T <= limit + 1) return null;
  return `As reported by the simulation: ${why}. BioSTEAM does not re-flash every stream, so this state is carried as computed; a real stream would be partly or fully vapour.`;
}

// ------------------------------------------------- model notes on streams
// A unit note that explains a model idealisation or artefact (wording of
// src/content/units.js) and concerns a stream: shown on that stream too.
const IDEALISATION = /artefact|artifact|model default|Teaching point|treats .{0,40}as an ideal|ideali[sz]/i;
/**
 * Model notes of a stream's source and sink units that explain its state:
 * [{unit, text}]. A note qualifies when it describes an idealisation and
 * either names the stream ({{stream.<id>.…}} or the bare id) or belongs to
 * the source unit of which this stream is the only outlet (a compressor's
 * discharge, a mixer's product).
 */
export function streamModelNotes(raw, streamId, scId) {
  const s = raw.streams.find((x) => x.id === streamId);
  if (!s) return [];
  const out = [];
  const esc = streamId.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
  // {{stream.<id>.…}}, or the bare id when it cannot be an ordinary word (s87, dryer_air)
  const idRe = new RegExp(`\\{\\{\\s*stream\\.${esc}\\.${/[\d_]/.test(streamId) ? `|\\b${esc}\\b` : ''}`);
  for (const [uid, end] of [[s.source, 'source'], [s.sink, 'sink']]) {
    const u = uid ? raw.units.find((x) => x.id === uid) : null;
    if (!u) continue;
    const onlyOutlet = end === 'source' && (u.outs ?? []).filter(Boolean).length === 1;
    for (const n of unitNoteTexts(getUnitInfo(u).info)) {
      if (!IDEALISATION.test(n.text) || !noteApplies(n, raw, scId)) continue;
      if (!idRe.test(n.text) && !onlyOutlet) continue;
      const r = renderText(n.text, raw, scId);
      if (!r.missing.length && !out.some((o) => o.text === r.text)) out.push({ unit: uid, text: r.text });
    }
  }
  return out;
}
