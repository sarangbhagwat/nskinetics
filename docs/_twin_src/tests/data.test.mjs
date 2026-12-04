// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Integrity tests of data/plant_data.json (the output of export_plant_data.py).
//
//   cd docs/_twin_src && node --test tests/data.test.mjs
//
// No dependencies. The checks are structural (the schema of README section 1
// is complete and self-consistent) and physical (component flows add up, the
// plant mass balance closes, the cost breakdown reproduces the TEA totals,
// the documented headline numbers are met).
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, existsSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';

const here = dirname(fileURLToPath(import.meta.url));
// (the two environment variables let the exporter's author test a file
// before it replaces the one the app reads)
const dataPath = process.env.PLANT_DATA_JSON ?? join(here, '..', 'data', 'plant_data.json');
const referencePath = process.env.FERMENTATION_REFERENCE_JSON
  ?? join(here, '..', 'data', 'fermentation_reference.json');
const text = readFileSync(dataPath, 'utf8');
const data = JSON.parse(text);

const KINDS = new Set([
  'grain_handling', 'silo', 'hammer_mill', 'conveyor', 'hopper', 'tank',
  'mix_tank', 'storage_tank', 'jet_cooker', 'pump', 'compressor', 'valve',
  'heat_exchanger', 'evaporator', 'fermentor', 'scrubber',
  'distillation_column', 'molecular_sieve', 'decanter', 'centrifuge',
  'drum_dryer', 'thermal_oxidizer', 'mixer', 'splitter', 'anaerobic_reactor',
  'membrane_bioreactor', 'filter', 'belt_thickener', 'reverse_osmosis',
  'boiler_turbogenerator', 'cooling_tower', 'chiller',
  'heat_exchanger_network', 'process_water_center', 'cip_package',
  'air_package', 'fire_water_tank', 'biogas_upgrading', 'generic']);
const ROLES = new Set(['feed', 'product', 'waste', 'internal', 'utility']);
const GROUPS = new Set(['water', 'sugar', 'product', 'solid', 'gas', 'nutrient', 'other']);
const PHASES = new Set(['l', 'g', 's', 'mixed']);
// Model units that do not conserve mass by construction (combustion oxygen
// that is not an inlet, the kinetic model's carbon closure, biological
// reactors with fixed yields, a tank with no outlet, makeup chemicals).
const NON_CONSERVING_KINDS = new Set([
  'fermentor', 'anaerobic_reactor', 'membrane_bioreactor', 'filter',
  'drum_dryer', 'fire_water_tank', 'cooling_tower']);

const units = data.units;
const streams = data.streams;
const unitById = new Map(units.map((u) => [u.id, u]));
const streamById = new Map(streams.map((s) => [s.id, s]));
const scenarioIds = Object.keys(data.scenarios);

const has = (obj, key) => Object.prototype.hasOwnProperty.call(obj, key);
function requireKeys(obj, keys, where) {
  assert.ok(obj !== null && typeof obj === 'object', `${where} is not an object`);
  for (const key of keys) assert.ok(has(obj, key), `${where} lacks "${key}"`);
}
const isNumber = (x) => typeof x === 'number' && Number.isFinite(x);
const close = (a, b, rel, abs = 0) => Math.abs(a - b) <= rel * Math.max(Math.abs(a), Math.abs(b)) + abs;
const sum = (xs) => xs.reduce((a, b) => a + b, 0);

/** Linear interpolation of ys(xs) at x; xs strictly increasing. */
function interp(xs, ys, x) {
  if (x <= xs[0]) return ys[0];
  if (x >= xs[xs.length - 1]) return ys[ys.length - 1];
  let lo = 0;
  let hi = xs.length - 1;
  while (hi - lo > 1) {
    const mid = (lo + hi) >> 1;
    if (xs[mid] <= x) lo = mid; else hi = mid;
  }
  return ys[lo] + (ys[hi] - ys[lo]) * (x - xs[lo]) / (xs[hi] - xs[lo]);
}
const increasing = (xs) => xs.every((x, i) => i === 0 || x > xs[i - 1]);
const numberOrNull = (x) => x === null || isNumber(x);

/**
 * y(x) from a thermo curve the way thermo.notes says to read it: interpolate
 * the relative volatility, not y. columnEquilibrium: y(x) of the LIGHT key
 * of a column.
 */
function equilibriumY(curve, x) {
  const alpha = interp(curve.x, curve.relative_volatility, x);
  return alpha * x / (1 + (alpha - 1) * x);
}
function columnEquilibrium(mt) {
  const system = data.thermo[mt.equilibrium.system];
  const curve = mt.equilibrium.curve === 'homogeneous' ? system.homogeneous : system;
  const first = mt.equilibrium.x_is_first_species;
  return (x) => (first ? equilibriumY(curve, x) : 1 - equilibriumY(curve, 1 - x));
}

const SENSITIVITY_PARAMETERS = ['corn_price', 'ethanol_price', 'isobutanol_price', 'DDGS_price',
  'corn_oil_price', 'natural_gas_price', 'steam_price', 'enzyme_price',
  'installed_cost_multiplier', 'IRR_hurdle', 'operating_days', 'income_tax'];
const RESPONSES = ['MPSP_ethanol', 'MPSP_isobutanol', 'IRR', 'NPV'];
// a product's own market price is not an input of its minimum selling price,
// and the IRR is not a function of the hurdle IRR
const NOT_FUNCTIONS = { ethanol_price: 'MPSP_ethanol', isobutanol_price: 'MPSP_isobutanol',
  IRR_hurdle: 'IRR' };
// +1: the MPSPs rise (and the NPV falls) with the parameter
const MPSP_DIRECTION = { corn_price: 1, DDGS_price: -1, corn_oil_price: -1, natural_gas_price: 1,
  steam_price: 1, enzyme_price: 1, installed_cost_multiplier: 1, IRR_hurdle: 1,
  operating_days: -1, income_tax: 1 };
const THERMO_SPECIES = { ethanol_water: ['Ethanol', 'Water'], isobutanol_water: ['Isobutanol', 'Water'] };

const SURFACE_METRICS = ['tau', 'n_spikes', 'ethanol_titer', 'isobutanol_titer', 'ethanol_yield',
  'isobutanol_yield', 'ethanol_productivity', 'isobutanol_productivity', 'ethanol_production',
  'isobutanol_production', 'MPSP_ethanol', 'MPSP_isobutanol', 'IRR', 'NPV', 'TCI',
  'installed_equipment_cost', 'AOC', 'number_of_reactors', 'reactor_volume'];
// the per-node fields of a surface that are not continuous
const SURFACE_DISCRETE = ['n_spikes', 'number_of_reactors', 'changed_units'];
// targets [g/L] and spike caps added to the grids near the baselines, and the
// ends of the target axes, which stay where they were
const SURFACE_REFINEMENT = {
  A: { targets: [190, 205, 215, 226, 235, 245, 255], caps: [6, 8, 9], ends: [60, 400] },
  opt_PI_TRY_informed: { targets: [175, 187, 200, 212], caps: [4, 6, 7], ends: [100, 320] },
};

function walk(value, path, visit) {
  visit(value, path);
  if (Array.isArray(value)) value.forEach((v, i) => walk(v, `${path}[${i}]`, visit));
  else if (value !== null && typeof value === 'object') {
    for (const [k, v] of Object.entries(value)) walk(v, `${path}.${k}`, visit);
  }
}

test('file is strict JSON without NaN or Infinity', () => {
  assert.ok(!/\bNaN\b|\bInfinity\b/.test(text), 'NaN / Infinity token in the file');
  walk(data, 'data', (value, path) => {
    if (typeof value === 'number') assert.ok(Number.isFinite(value), `${path} is not finite`);
    assert.notEqual(value, undefined, `${path} is undefined`);
  });
});

test('top-level keys and meta', () => {
  requireKeys(data, ['meta', 'defaultScenario', 'chemicals', 'areas', 'units',
    'streams', 'scenarios', 'thermo', 'feeding_surface'], 'data');
  requireKeys(data.meta, ['generated', 'versions', 'operating_hours', 'cepci',
    'price_year', 'notes'], 'meta');
  requireKeys(data.meta.versions, ['nskinetics', 'biosteam', 'thermosteam',
    'biorefineries', 'hensmith'], 'meta.versions');
  for (const [name, version] of Object.entries(data.meta.versions)) {
    assert.equal(typeof version, 'string', `meta.versions.${name}`);
  }
  assert.equal(data.meta.operating_hours, 7920);
  assert.ok(close(data.meta.cepci, 797.9, 1e-9));
  assert.equal(data.meta.price_year, 2023);
  assert.ok(Array.isArray(data.meta.notes) && data.meta.notes.length > 0);
  assert.ok(data.meta.notes.every((n) => typeof n === 'string' && n.length > 20));
  assert.ok(data.meta.notes.some((n) => /PyPI/.test(n)),
    'meta.notes must say that the numbers come from the PyPI builds');
  assert.ok(has(data.scenarios, data.defaultScenario), 'defaultScenario is not exported');
  assert.ok(scenarioIds.length >= 1);
  assert.deepEqual(data.meta.excluded ?? [], [], 'a scenario failed and was excluded');
});

test('meta.notes: what they state about this export is true of it', () => {
  // how far the MPSPs are from the documented pins
  const pinNotes = data.meta.notes.filter((n) => /PyPI/.test(n));
  assert.equal(pinNotes.length, 1);
  const stated = pinNotes[0].match(/within ([0-9.]+) % of its pin/);
  assert.ok(stated, `no pin-deviation bound in the note: ${pinNotes[0]}`);
  const bound = Number(stated[1]) / 100;
  let worst = 0;
  let pinned = 0;
  for (const sid of scenarioIds) {
    const { pins, pin_deviation: deviation } = data.scenarios[sid].validation;
    const tea = data.scenarios[sid].tea;
    for (const [product, pin] of Object.entries(pins)) {
      if (pin === null) continue;
      pinned += 1;
      assert.ok(isNumber(deviation[product]), `${sid}: pin_deviation.${product}`);
      // the recorded deviation is the one of the exported MPSP
      assert.ok(Math.abs(deviation[product] - (tea.MPSP[product] / pin - 1)) < 2e-5,
        `${sid}: pin_deviation.${product} ${deviation[product]} vs MPSP ${tea.MPSP[product]} and pin ${pin}`);
      worst = Math.max(worst, Math.abs(deviation[product]), Math.abs(tea.MPSP[product] / pin - 1));
    }
  }
  assert.ok(pinned >= scenarioIds.length, 'a scenario without a documented pin');
  assert.ok(bound >= worst, `the notes say within ${stated[1]} %, the worst is ${100 * worst} %`);
  assert.ok(bound <= Math.max(2.5 * worst, 1e-4) * (1 + 1e-9),
    `the notes say within ${stated[1]} %, far above the worst deviation of ${100 * worst} %`);

  // which units are inactive
  const inactiveNotes = data.meta.notes.filter((n) => /active = false/.test(n));
  assert.equal(inactiveNotes.length, 1);
  const note = inactiveNotes[0];
  assert.match(note, /scenarios\[id\]\.units\[uid\]\.active/, 'the note must point to the per-scenario flag');
  const inactiveIn = (id) => scenarioIds.filter((sid) => !data.scenarios[sid].units[id].active);
  const idsIn = (text) => (text.match(/[A-Za-z_][A-Za-z0-9_]*/g) ?? []).filter((w) => unitById.has(w));
  // every unit the note names is inactive somewhere
  const named = idsIn(note);
  assert.ok(named.length > 0, 'the note names no unit');
  for (const id of named) {
    assert.ok(inactiveIn(id).length > 0, `the notes call ${id} inactive; it is active in every scenario`);
  }
  // and its two lists are exactly the units inactive everywhere / somewhere
  const list = (pattern) => {
    const found = note.match(pattern);
    assert.ok(found, `the note does not match ${pattern}`);
    assert.equal(idsIn(found[2] ?? '').length, Number(found[1]), 'count and list disagree');
    return idsIn(found[2] ?? '');
  };
  const always = list(/(\d+) units? (?:is|are) inactive in every scenario(?: \(([^)]*)\))?/);
  const some = list(/and (\d+) units? in some of them only(?: \(([^)]*)\))?/);
  const ids = units.map((u) => u.id);
  assert.deepEqual(always, ids.filter((id) => inactiveIn(id).length === scenarioIds.length));
  assert.deepEqual(some, ids.filter((id) => inactiveIn(id).length > 0
    && inactiveIn(id).length < scenarioIds.length));
});

test('chemicals', () => {
  const ids = data.chemicals.map((c) => c.id);
  assert.equal(new Set(ids).size, ids.length, 'duplicate chemical id');
  for (const c of data.chemicals) {
    requireKeys(c, ['id', 'name', 'formula', 'MW', 'group'], `chemical ${c.id}`);
    assert.ok(GROUPS.has(c.group), `chemical ${c.id}: group ${c.group}`);
    assert.ok(isNumber(c.MW) && c.MW > 0, `chemical ${c.id}: MW`);
  }
  for (const id of ['Water', 'Glucose', 'Ethanol', 'CO2']) assert.ok(ids.includes(id), id);
});

test('units: unique ids, required keys, known kinds', () => {
  assert.equal(unitById.size, units.length, 'duplicate unit id');
  for (const u of units) {
    requireKeys(u, ['id', 'label', 'cls', 'line', 'name', 'area', 'kind', 'ins',
      'outs', 'facility'], `unit ${u.id}`);
    assert.ok(KINDS.has(u.kind), `unit ${u.id}: kind ${u.kind} is not in the README list`);
    assert.notEqual(u.kind, 'generic', `unit ${u.id} has no specific kind`);
    assert.equal(typeof u.facility, 'boolean');
    assert.ok(typeof u.name === 'string' && u.name.length > 2, `unit ${u.id}: name`);
    assert.ok(u.id === u.label || u.id.startsWith(`${u.label}_`), `unit ${u.id}: label ${u.label}`);
  }
  // names say what the unit is, not what its Python class is called
  assert.match(unitById.get('V319').name, /sulfuric acid/i);
  assert.equal(unitById.get('V319').cls, 'AlphaAmylaseTank');
  assert.match(unitById.get('V317').name, /glucoamylase/i);
  assert.equal(unitById.get('V406').kind, 'fermentor');
  // the two BioSTEAM units called MX6
  assert.equal(unitById.get('MX6').label, 'MX6');
  assert.equal(unitById.get('MX6_2').label, 'MX6');
  assert.notEqual(unitById.get('MX6').area, unitById.get('MX6_2').area);
});

test('unit ports reference existing streams and agree with the stream ends', () => {
  for (const u of units) {
    for (const [side, end] of [['ins', 'sink'], ['outs', 'source']]) {
      assert.ok(Array.isArray(u[side]), `unit ${u.id}.${side}`);
      for (const sid of u[side]) {
        if (sid === null) continue;
        const s = streamById.get(sid);
        assert.ok(s, `unit ${u.id}.${side}: unknown stream ${sid}`);
        assert.equal(s[end], u.id, `stream ${sid}.${end} should be ${u.id}`);
      }
      const used = u[side].filter((sid) => sid !== null);
      assert.equal(new Set(used).size, used.length, `unit ${u.id}.${side}: repeated stream`);
    }
  }
});

test('streams: unique ids, ends reference existing units, roles', () => {
  assert.equal(streamById.size, streams.length, 'duplicate stream id');
  for (const s of streams) {
    requireKeys(s, ['id', 'source', 'sink', 'role'], `stream ${s.id}`);
    assert.ok(ROLES.has(s.role), `stream ${s.id}: role ${s.role}`);
    assert.ok(s.source !== null || s.sink !== null, `stream ${s.id} touches no unit`);
    if (s.source !== null) {
      assert.ok(unitById.get(s.source)?.outs.includes(s.id), `stream ${s.id}: source ${s.source}`);
    }
    if (s.sink !== null) {
      assert.ok(unitById.get(s.sink)?.ins.includes(s.id), `stream ${s.id}: sink ${s.sink}`);
    }
    assert.equal(s.role === 'internal', s.source !== null && s.sink !== null,
      `stream ${s.id}: role ${s.role} does not match its ends`);
    if (s.role === 'feed') assert.equal(s.source, null, `feed ${s.id} has a source`);
    if (s.role === 'product' || s.role === 'waste') assert.equal(s.sink, null, `${s.id} has a sink`);
  }
  for (const id of ['corn', 'ethanol', 'isobutanol', 'DDGS', 'crude_oil']) {
    assert.ok(streamById.has(id), `stream ${id}`);
  }
  assert.equal(streamById.get('corn').role, 'feed');
  for (const id of ['ethanol', 'isobutanol', 'DDGS', 'crude_oil']) {
    assert.equal(streamById.get(id).role, 'product');
  }
});

test('areas partition the units', () => {
  const areaIds = data.areas.map((a) => a.id);
  assert.equal(new Set(areaIds).size, areaIds.length, 'duplicate area id');
  const seen = new Map();
  for (const a of data.areas) {
    requireKeys(a, ['id', 'name', 'code', 'description', 'units'], `area ${a.id}`);
    assert.ok(a.units.length > 0, `area ${a.id} is empty`);
    for (const uid of a.units) {
      assert.ok(unitById.has(uid), `area ${a.id}: unknown unit ${uid}`);
      assert.ok(!seen.has(uid), `unit ${uid} is in areas ${seen.get(uid)} and ${a.id}`);
      seen.set(uid, a.id);
      assert.equal(unitById.get(uid).area, a.id, `unit ${uid}.area`);
    }
  }
  for (const u of units) assert.ok(seen.has(u.id), `unit ${u.id} is in no area`);
});

for (const sid of scenarioIds) {
  const scn = data.scenarios[sid];
  const where = `scenario ${sid}`;

  test(`${where}: required keys`, () => {
    requireKeys(scn, ['id', 'label', 'description', 'feeding', 'kinetics', 'streams',
      'units', 'fermentation', 'tea'], where);
    assert.equal(scn.id, sid);
    requireKeys(scn.feeding, ['threshold_conc', 'target_conc', 'max_n_spikes', 'tau_max'],
      `${where}.feeding`);
    requireKeys(scn.kinetics, ['parameters', 'initial', 'aeration', 'notes'], `${where}.kinetics`);
    assert.ok(Object.keys(scn.kinetics.parameters).length > 50, 'kinetic parameters');
    for (const [k, v] of Object.entries(scn.kinetics.parameters)) {
      assert.ok(isNumber(v), `${where}.kinetics.parameters.${k}`);
    }
    for (const k of ['s_glu', 'x', 's_EtOH', 's_IBO']) {
      assert.ok(isNumber(scn.kinetics.initial[k]), `${where}.kinetics.initial.${k}`);
    }
    assert.equal(scn.validation?.ok, true, `${where} did not pass the exporter's validation`);
  });

  test(`${where}: a stream record for every stream; flows add up`, () => {
    assert.deepEqual(Object.keys(scn.streams).sort(), [...streamById.keys()].sort());
    const chemicals = new Set(data.chemicals.map((c) => c.id));
    for (const [id, s] of Object.entries(scn.streams)) {
      requireKeys(s, ['F_mass', 'F_mol', 'F_vol', 'T', 'P', 'phase', 'H', 'price', 'cost',
        'comp'], `${where} stream ${id}`);
      for (const k of ['F_mass', 'F_mol', 'F_vol', 'T', 'P', 'H', 'price', 'cost']) {
        assert.ok(isNumber(s[k]), `${where} stream ${id}.${k} = ${s[k]}`);
      }
      assert.ok(PHASES.has(s.phase), `${where} stream ${id}: phase ${s.phase}`);
      assert.ok(s.F_mass >= 0 && s.F_mol >= 0 && s.F_vol >= 0, `${where} stream ${id}: negative flow`);
      assert.ok(s.T > 200 && s.T < 2500, `${where} stream ${id}: T = ${s.T} K`);
      assert.ok(s.P > 1000 && s.P < 1e8, `${where} stream ${id}: P = ${s.P} Pa`);
      let total = 0;
      for (const [chem, flow] of Object.entries(s.comp)) {
        assert.ok(chemicals.has(chem), `${where} stream ${id}: unknown chemical ${chem}`);
        assert.ok(isNumber(flow) && flow >= 1e-6, `${where} stream ${id}.comp.${chem} = ${flow}`);
        total += flow;
      }
      assert.ok(close(total, s.F_mass, 2e-5, 1e-4),
        `${where} stream ${id}: components sum to ${total}, F_mass is ${s.F_mass}`);
      assert.ok(close(s.cost, s.price * s.F_mass, 1e-4, 1e-6), `${where} stream ${id}: cost`);
    }
  });

  test(`${where}: a unit record for every unit`, () => {
    assert.deepEqual(Object.keys(scn.units).sort(), [...unitById.keys()].sort());
    for (const [id, u] of Object.entries(scn.units)) {
      requireKeys(u, ['active', 'design', 'purchase_costs', 'purchase_cost', 'installed_cost',
        'utility_cost', 'power', 'heat_utilities', 'duty', 'extra'], `${where} unit ${id}`);
      assert.equal(typeof u.active, 'boolean');
      for (const k of ['purchase_cost', 'installed_cost', 'utility_cost', 'power', 'duty']) {
        assert.ok(isNumber(u[k]), `${where} unit ${id}.${k}`);
      }
      assert.ok(u.purchase_cost >= 0 && u.installed_cost >= 0, `${where} unit ${id}: negative cost`);
      assert.ok(close(sum(Object.values(u.purchase_costs)), u.purchase_cost, 1e-4, 0.01),
        `${where} unit ${id}: purchase_costs do not sum to purchase_cost`);
      for (const [key, value] of Object.entries(u.design)) {
        assert.ok(Array.isArray(value) && value.length === 2 && typeof value[1] === 'string',
          `${where} unit ${id}.design.${key} must be [value, units]`);
      }
      for (const h of u.heat_utilities) {
        requireKeys(h, ['agent', 'duty', 'flow', 'cost'], `${where} unit ${id} heat utility`);
      }
      assert.ok(close(sum(u.heat_utilities.map((h) => h.duty)), u.duty, 0,
        1 + 1e-5 * sum(u.heat_utilities.map((h) => Math.abs(h.duty)))),
        `${where} unit ${id}: duty is not the sum of its heat utilities`);
      const st = unitById.get(id);
      const flow = sum([...st.ins, ...st.outs].filter((s) => s !== null)
        .map((s) => scn.streams[s].F_mass));
      if (st.ins.length + st.outs.length > 0) {
        assert.equal(u.active, flow > 1e-6, `${where} unit ${id}: active flag vs flow ${flow}`);
      }
      if (!u.active) {
        assert.equal(u.installed_cost, 0, `${where} unit ${id} is inactive but has a cost`);
        assert.deepEqual(u.design, {}, `${where} unit ${id} is inactive but has a design`);
      }
    }
    const fermentor = scn.units.V406;
    assert.ok(fermentor.active && fermentor.extra.number_of_reactors >= 1);
    assert.ok(close(fermentor.extra.tau, scn.fermentation.results.tau, 1e-6));
  });

  test(`${where}: unit and plant mass balances`, () => {
    const F = (id) => scn.streams[id].F_mass;
    let unitResidualSum = 0;
    for (const st of units) {
      const fin = sum(st.ins.filter((s) => s !== null).map(F));
      const fout = sum(st.outs.filter((s) => s !== null).map(F));
      const residual = fin - fout;
      unitResidualSum += residual;
      const throughput = Math.max(fin, fout);
      if (NON_CONSERVING_KINDS.has(st.kind)) {
        if (st.kind !== 'fire_water_tank') {
          assert.ok(Math.abs(residual) <= 0.02 * throughput + 1e-3,
            `${where} unit ${st.id}: residual ${residual} kg/h on ${throughput} kg/h`);
        }
      } else {
        // 6 significant digits per stream, and recycle loops that BioSTEAM
        // converges to a relative tolerance (largest seen: 1.3e-5)
        assert.ok(Math.abs(residual) <= 1e-4 * throughput + 1e-3,
          `${where} unit ${st.id} (${st.kind}) does not conserve mass: `
          + `in ${fin}, out ${fout} kg/h`);
      }
      const record = scn.units[st.id];
      assert.ok(close(record.F_mass_in, fin, 1e-5, 1e-3), `${where} unit ${st.id}.F_mass_in`);
      assert.ok(close(record.F_mass_out, fout, 1e-5, 1e-3), `${where} unit ${st.id}.F_mass_out`);
    }
    const fin = sum(streams.filter((s) => s.source === null).map((s) => F(s.id)));
    const fout = sum(streams.filter((s) => s.sink === null).map((s) => F(s.id)));
    assert.ok(fin > 1e5, `${where}: plant inflow ${fin} kg/h`);
    const mb = scn.mass_balance;
    assert.ok(close(mb.in, fin, 1e-5) && close(mb.out, fout, 1e-5), `${where}: mass_balance record`);
    // what crosses the plant boundary is exactly what the units create or destroy
    assert.ok(Math.abs((fin - fout) - unitResidualSum) <= 2e-5 * fin,
      `${where}: boundary residual ${fin - fout} vs unit residuals ${unitResidualSum}`);
    // and the plant closes to well under 1 % (all of it in the units listed
    // under mass_balance.unit_residuals)
    assert.ok(Math.abs(fin - fout) / fin < 5e-3,
      `${where}: plant mass balance residual ${(fin - fout) / fin}`);
    assert.ok(close(sum(Object.values(mb.unit_residuals)), mb.residual, 1e-4, 1),
      `${where}: mass_balance.unit_residuals do not explain the residual`);
    for (const id of Object.keys(mb.unit_residuals)) assert.ok(unitById.has(id));
  });

  test(`${where}: fermentation trajectory`, () => {
    const f = scn.fermentation;
    requireKeys(f, ['t', 'series', 'seriesMeta', 'events', 'results'], `${where}.fermentation`);
    requireKeys(f.events, ['spikes', 'aeration_end', 'tau'], `${where}.fermentation.events`);
    requireKeys(f.results, ['ethanol_titer', 'ethanol_yield', 'ethanol_productivity',
      'isobutanol_titer', 'isobutanol_yield', 'isobutanol_productivity', 'n_spikes', 'tau'],
    `${where}.fermentation.results`);
    const n = f.t.length;
    // t and series are a downsampled view of the simulation output (at most
    // 400 of its rows), unless the export kept all of it
    requireKeys(f, ['n_full', 'downsampling', 'definitions'], `${where}.fermentation`);
    assert.ok(Number.isInteger(f.n_full) && f.n_full >= n);
    assert.ok(n >= 50 && (n <= 400 || n === f.n_full), `${where}: ${n} trajectory points`);
    if (n < f.n_full) {
      assert.match(f.definitions, /downsampled/);
      assert.match(f.definitions, /fermentation_reference\.json/);
    }
    const rows = f.downsampling.rows;
    assert.equal(rows.length, n);
    assert.ok(rows.every(Number.isInteger) && increasing(rows));
    assert.equal(rows[0], 0);
    assert.equal(rows[1], 1, 't[1] - t[0] must stay the step of the simulation output');
    assert.equal(rows[n - 1], f.n_full - 1);
    assert.equal(f.downsampling.n_points, n);
    assert.equal(f.downsampling.n_full, f.n_full);
    assert.ok(f.downsampling.max_error <= 2e-3, `${where}: downsampling error ${f.downsampling.max_error}`);
    // both sides of every spike, of the end of aeration and of tau are kept:
    // the row of the event and the rows before and after it
    for (const time of [...f.events.spikes, f.events.aeration_end, f.events.tau]) {
      const k = f.t.findIndex((t) => close(t, time, 1e-4));
      assert.ok(k > 0 && k < n - 1, `${where}: event at ${time} h is not on the time grid`);
      assert.equal(rows[k] - rows[k - 1], 1, `${where}: the row before the event at ${time} h`);
      assert.equal(rows[k + 1] - rows[k], 1, `${where}: the row after the event at ${time} h`);
    }
    assert.equal(f.t[0], 0);
    for (let i = 1; i < n; i += 1) assert.ok(f.t[i] > f.t[i - 1], 't is not increasing');
    assert.ok(close(f.t[n - 1], scn.feeding.tau_max, 1e-9));
    for (const key of ['glucose', 'ethanol', 'isobutanol', 'cells']) {
      assert.ok(has(f.series, key), `${where}: series ${key}`);
    }
    for (const [key, values] of Object.entries(f.series)) {
      assert.equal(values.length, n, `${where}: series ${key} length`);
      assert.ok(values.every(isNumber), `${where}: series ${key} has a non-number`);
      requireKeys(f.seriesMeta[key], ['label', 'units'], `${where}.seriesMeta.${key}`);
    }
    const r = f.results;
    assert.ok(r.tau > 0 && r.tau <= scn.feeding.tau_max);
    assert.equal(f.events.tau, r.tau);
    assert.equal(f.events.spikes.length, r.n_spikes);
    assert.ok(r.n_spikes <= scn.feeding.max_n_spikes);
    assert.ok(f.events.spikes.every((t) => t > 0 && t <= r.tau), 'spike after tau');
    assert.ok(f.events.aeration_end > 0 && f.events.aeration_end <= r.tau);
    // the results are the trajectory read at tau
    const i = f.t.findIndex((t) => close(t, r.tau, 1e-4));
    assert.ok(i > 0, `${where}: tau is not on the time grid`);
    assert.ok(close(f.series.ethanol[i], r.ethanol_titer, 1e-3, 1e-6));
    assert.ok(close(f.series.isobutanol[i], r.isobutanol_titer, 1e-3, 1e-6));
    assert.ok(close(r.ethanol_productivity, r.ethanol_titer / r.tau, 1e-4, 1e-9));
    assert.ok(close(r.isobutanol_productivity, r.isobutanol_titer / r.tau, 1e-4, 1e-9));
    assert.ok(close(f.series.glucose[0], scn.kinetics.initial.s_glu, 1e-3));
    assert.ok(r.ethanol_yield + r.isobutanol_yield < 0.52, 'yield above the theoretical maximum');
    assert.ok(f.series.glucose.every((g) => g >= -1e-6 && g <= scn.kinetics.parameters.conc_glu_feed_spike));
  });

  test(`${where}: TEA`, () => {
    const tea = scn.tea;
    requireKeys(tea, ['IRR', 'MPSP', 'MESP_per_GGE', 'TCI', 'installed_equipment_cost', 'AOC',
      'FOC', 'VOC', 'material_cost', 'utility_cost', 'sales', 'NPV', 'production', 'prices',
      'by_area', 'cost_breakdown', 'sensitivity'], `${where}.tea`);
    requireKeys(tea.MPSP, ['ethanol', 'isobutanol'], `${where}.tea.MPSP`);
    requireKeys(tea.production, ['ethanol', 'isobutanol', 'DDGS', 'crude_oil'], `${where}.tea.production`);
    for (const k of ['TCI', 'installed_equipment_cost', 'AOC', 'FOC', 'VOC', 'material_cost',
      'utility_cost', 'sales', 'NPV']) {
      assert.ok(isNumber(tea[k]), `${where}.tea.${k}`);
    }
    assert.ok(Array.isArray(tea.sensitivity) && tea.sensitivity.length >= 12);
    assert.ok(close(tea.AOC, tea.FOC + tea.VOC, 1e-5));
    assert.ok(close(tea.VOC, tea.material_cost + tea.utility_cost, 1e-5));
    // production is the product streams; a product that is made has an MPSP
    for (const [product, flow] of Object.entries(tea.production)) {
      assert.ok(close(flow, scn.streams[product].F_mass, 1e-6, 1e-6), `${where}: production.${product}`);
    }
    // (a trace co-product, under 100 kg/h, has a huge and meaningless MPSP)
    const trace = new Set(scn.validation.trace_products);
    for (const product of ['ethanol', 'isobutanol']) {
      const flow = tea.production[product];
      assert.equal(trace.has(product), flow < 100, `${where}: trace_products vs ${product} flow`);
      if (flow === 0) assert.equal(tea.MPSP[product], null, `${where}: MPSP of a product not made`);
      if (tea.MPSP[product] === null) assert.ok(flow < 1, `${where}: no MPSP for ${flow} kg/h ${product}`);
      else assert.ok(tea.MPSP[product] > 0, `${where}: MPSP.${product}`);
      if (!trace.has(product)) {
        assert.ok(tea.MPSP[product] > 0.1 && tea.MPSP[product] < 10, `${where}: MPSP.${product}`);
      }
    }
    assert.ok(trace.size < 2, `${where}: makes neither product`);
    if (tea.MPSP.ethanol !== null) {
      assert.ok(close(tea.MESP_per_GGE, tea.MPSP.ethanol * 4.45775, 1e-4));
    }
    // areas
    const areaIds = data.areas.map((a) => a.id);
    assert.deepEqual(tea.by_area.map((a) => a.area), areaIds);
    for (const a of tea.by_area) {
      requireKeys(a, ['area', 'installed_cost', 'heating_duty', 'cooling_duty', 'power',
        'material_cost'], `${where}.tea.by_area ${a.area}`);
    }
    const groups = [...tea.by_area, ...(tea.other_groups ?? [])];
    assert.ok(close(sum(groups.map((g) => g.installed_cost)), tea.installed_equipment_cost, 1e-4),
      `${where}: area installed costs do not sum to the total`);
    assert.ok(close(sum(Object.values(scn.units).map((u) => u.installed_cost)),
      tea.installed_equipment_cost, 1e-4), `${where}: unit installed costs do not sum to the total`);
    // cost breakdown reproduces the TEA totals
    const total = (kind) => sum(tea.cost_breakdown.filter((i) => i.kind === kind)
      .map((i) => i.cost_per_year));
    for (const item of tea.cost_breakdown) {
      requireKeys(item, ['item', 'kind', 'cost_per_year'], `${where}.tea.cost_breakdown`);
      if (item.stream !== undefined) assert.ok(streamById.has(item.stream), item.stream);
    }
    assert.ok(close(total('material'), tea.material_cost, 1e-4), `${where}: material costs`);
    assert.ok(close(total('utility'), tea.utility_cost, 1e-4, 1), `${where}: utility costs`);
    assert.ok(close(total('fixed'), tea.FOC, 1e-4), `${where}: fixed costs`);
    assert.ok(close(total('sales'), tea.sales, 1e-4), `${where}: sales`);
    // documented pins (the exporter flags a deviation above 2 %; meta.notes
    // states the bound this export actually meets, see the test of the notes)
    for (const [product, pin] of Object.entries(scn.validation.pins)) {
      if (pin === null) assert.equal(tea.MPSP[product], null);
      else if (!trace.has(product)) {
        assert.ok(close(tea.MPSP[product], pin, 0.02),
          `${where}: ${product} MPSP ${tea.MPSP[product]} vs pin ${pin}`);
      }
    }
  });

  test(`${where}: TEA sensitivities`, () => {
    const tea = scn.tea;
    const byParameter = new Map(tea.sensitivity.map((s) => [s.parameter, s]));
    assert.equal(byParameter.size, tea.sensitivity.length, 'duplicate parameter');
    for (const parameter of SENSITIVITY_PARAMETERS) {
      assert.ok(byParameter.has(parameter), `${where}: sensitivity to ${parameter}`);
    }
    const baseline = { MPSP_ethanol: tea.MPSP.ethanol, MPSP_isobutanol: tea.MPSP.isobutanol,
      IRR: tea.IRR, NPV: tea.NPV };
    for (const s of tea.sensitivity) {
      const at = `${where}.tea.sensitivity ${s.parameter}`;
      requireKeys(s, ['parameter', 'label', 'units', 'baseline', 'baseline_index', 'values',
        'applied', 'applicable', ...RESPONSES], at);
      assert.equal(typeof s.label, 'string');
      assert.equal(typeof s.units, 'string');
      assert.ok(s.applied.length > 0, `${at}: how it is applied`);
      assert.ok(s.values.length >= 5 && s.values.every(isNumber) && increasing(s.values), `${at}: values`);
      assert.ok(close(s.values[s.baseline_index], s.baseline, 1e-9), `${at}: baseline is not a value`);
      for (const response of RESPONSES) {
        assert.equal(s[response].length, s.values.length, `${at}.${response} length`);
        assert.ok(s[response].every(numberOrNull), `${at}.${response}`);
        const notAFunction = NOT_FUNCTIONS[s.parameter] === response;
        if (!s.applicable || notAFunction || baseline[response] === null) {
          if (!s.applicable || notAFunction || response !== 'IRR') {
            assert.ok(s[response].every((v) => v === null), `${at}.${response} must be null`);
          }
          continue;
        }
        // the baseline value gives the baseline TEA
        assert.ok(close(s[response][s.baseline_index], baseline[response], 2e-5),
          `${at}.${response}: ${s[response][s.baseline_index]} at the baseline, tea has ${baseline[response]}`);
        if (response !== 'IRR') {
          assert.ok(s[response].every(isNumber), `${at}.${response} has a null`);
        }
      }
    }
    // the isobutanol price matters only when isobutanol is sold
    assert.equal(byParameter.get('isobutanol_price').applicable, tea.production.isobutanol > 0);
    // directions: costs up, selling prices up; credits up, selling prices down
    const direction = (values) => {
      const d = values.slice(1).map((v, i) => v - values[i]);
      if (d.every((x) => x > 0)) return 1;
      if (d.every((x) => x < 0)) return -1;
      return 0;
    };
    for (const [parameter, sign] of Object.entries(MPSP_DIRECTION)) {
      const s = byParameter.get(parameter);
      for (const response of ['MPSP_ethanol', 'MPSP_isobutanol']) {
        if (s[response].every(isNumber)) {
          assert.equal(direction(s[response]), sign, `${where}: ${response} against ${parameter}`);
        }
      }
      // (a plant that loses money has an NPV that RISES with the discount
      // rate and FALLS with the days it runs)
      if (parameter === 'IRR_hurdle' || parameter === 'operating_days') continue;
      const steps = s.NPV.slice(1).map((v, i) => (v - s.NPV[i]) * -sign);
      assert.ok(steps.every((x) => x >= -1e-6 * Math.abs(tea.NPV) - 1), `${where}: NPV against ${parameter}`);
    }
  });

  test(`${where}: McCabe-Thiele constructions of the columns`, () => {
    const columns = units.filter((u) => u.kind === 'distillation_column');
    assert.ok(columns.length >= 4);
    let stepped = 0;
    for (const unit of columns) {
      const extra = scn.units[unit.id].extra;
      if (!scn.units[unit.id].active || !extra.stages) continue;
      stepped += 1;
      const at = `${where} ${unit.id}`;
      requireKeys(extra, ['mccabe_thiele', 'mccabe_thiele_valid'], `${at}.extra`);
      assert.equal(typeof extra.mccabe_thiele_valid, 'boolean');
      const mt = extra.mccabe_thiele;
      requireKeys(mt, ['light_key', 'heavy_key', 'P', 'zf', 'q', 'y_top', 'x_bot', 'Rmin', 'R',
        'k', 'rectifying_line', 'stripping_line', 'q_line', 'x_m', 'y_m', 'equilibrium'],
      `${at}.extra.mccabe_thiele`);
      if (!extra.mccabe_thiele_valid) {
        assert.ok(extra.mccabe_thiele_reason.length > 20, `${at}: why the construction is not valid`);
      }
      const system = data.thermo[mt.equilibrium.system];
      assert.ok(system, `${at}: equilibrium system ${mt.equilibrium.system}`);
      assert.ok(data.thermo.column_pressures.some((P) => close(P, mt.P, 1e-9)), `${at}: column pressure`);
      const first = THERMO_SPECIES[mt.equilibrium.system][0];
      assert.equal(mt.equilibrium.x_is_first_species, mt.light_key === first);
      // the three lines
      const { rectifying_line: rect, stripping_line: strip, q_line: qline } = mt;
      assert.ok(close(mt.R, mt.k * mt.Rmin, 1e-4));
      assert.ok(close(rect.slope, mt.R / (mt.R + 1), 1e-4));
      assert.ok(close(rect.intercept, mt.y_top / (mt.R + 1), 1e-4));
      assert.ok(close(qline.slope, mt.q / (mt.q - 1), 1e-3));
      assert.ok(close(qline.intercept, -mt.zf / (mt.q - 1), 1e-3));
      for (const line of [rect, strip]) {  // they meet at (x_m, y_m) ...
        assert.ok(close(line.slope * mt.x_m + line.intercept, mt.y_m, 2e-4, 1e-6), `${at}: lines do not meet`);
      }
      // ... on the q-line, which runs from (zf, zf) with slope q / (q - 1)
      // (nearly vertical for a saturated liquid: not checked through its intercept)
      assert.ok(Math.abs(mt.q * (mt.x_m - mt.zf) - (mt.q - 1) * (mt.y_m - mt.zf)) < 2e-5,
        `${at}: the operating lines do not meet on the q-line`);
      assert.ok(close(strip.slope * mt.x_bot + strip.intercept, mt.x_bot, 1e-3, 1e-7),
        `${at}: the stripping line does not start at the bottoms composition`);
      // the steps: up to the equilibrium curve, across to an operating line
      const { x, y, T } = extra.stages;
      assert.equal(y.length, x.length);
      assert.equal(T.length, x.length - 1);
      assert.ok(close(x[0], mt.x_bot, 1e-4) && close(y[0], mt.x_bot, 1e-4), `${at}: first step`);
      const equilibrium = columnEquilibrium(mt);
      const last = x.length - 1;
      for (let i = 1; i <= last; i += 1) {
        assert.ok(close(y[i], equilibrium(x[i - 1]), 5e-3, 1e-6),
          `${at}: step ${i}: y ${y[i]} is not at equilibrium with x ${x[i - 1]} (${equilibrium(x[i - 1])})`);
        if (i === last && !extra.mccabe_thiele_valid) continue;  // the flagged step
        const onStripping = (y[i] - strip.intercept) / strip.slope;
        const onRectifying = (y[i] - rect.intercept) / rect.slope;
        assert.ok(close(x[i], onStripping, 1e-3, 1e-7) || close(x[i], onRectifying, 1e-3, 1e-7)
          || (i === last && close(x[i], mt.y_top, 1e-4)),
        `${at}: step ${i}: x ${x[i]} is on neither operating line (${onStripping}, ${onRectifying})`);
      }
      if (extra.mccabe_thiele_valid) {
        assert.ok(increasing(x), `${at}: steps do not climb`);
        assert.ok(close(x[last], mt.y_top, 1e-4), `${at}: the steps do not end at the distillate`);
      }
    }
    assert.ok(stepped >= 2, `${where}: only ${stepped} columns with stages`);
    // the isobutanol columns are reboiled strippers: flagged, never silently drawn
    for (const id of ['D203', 'D204']) {
      if (scn.units[id]?.active && scn.units[id].extra.stages) {
        assert.equal(scn.units[id].extra.mccabe_thiele_valid, false, `${where} ${id}`);
      }
    }
  });
}

test('thermo: ethanol-water vapour-liquid equilibrium', () => {
  const thermo = data.thermo;
  requireKeys(thermo, ['model', 'P', 'convention', 'column_pressures', 'ethanol_water',
    'isobutanol_water', 'notes'], 'thermo');
  assert.ok(thermo.model.length > 20);
  assert.ok(Array.isArray(thermo.notes) && thermo.notes.length > 0);
  const ew = thermo.ethanol_water;
  requireKeys(ew, ['species', 'P', 'x', 'y', 'T', 'relative_volatility', 'azeotrope', 'Tb',
    'by_pressure'], 'thermo.ethanol_water');
  assert.deepEqual(ew.species, THERMO_SPECIES.ethanol_water);
  assert.equal(ew.P, 101325);
  const n = ew.x.length;
  assert.ok(n >= 101);
  for (const key of ['y', 'T', 'relative_volatility']) {
    assert.equal(ew[key].length, n, `ethanol_water.${key}`);
    assert.ok(ew[key].every(isNumber));
  }
  assert.ok(increasing(ew.x) && ew.x[0] === 0 && ew.x[n - 1] === 1);
  assert.ok(ew.y[0] === 0 && ew.y[n - 1] === 1 && increasing(ew.y));
  // denser above x = 0.8, where the pinch and the azeotrope are
  const above = ew.x.filter((x) => x >= 0.8).length;
  assert.ok(above / 0.2 > 1.5 * (n - above) / 0.8, 'the grid is not denser above x = 0.8');
  // pure-component boiling points at the ends
  assert.ok(close(ew.T[0], ew.Tb.Water, 1e-5) && close(ew.T[n - 1], ew.Tb.Ethanol, 1e-5));
  assert.ok(close(ew.Tb.Water, 373.15, 5e-4) && close(ew.Tb.Ethanol, 351.4, 1e-3));
  // the azeotrope: literature x = 0.894, 78.15 to 78.2 C
  const az = ew.azeotrope;
  assert.ok(az.x > 0.88 && az.x < 0.905, `azeotrope x ${az.x}`);
  assert.ok(az.T > 351.15 && az.T < 351.55, `azeotrope T ${az.T}`);
  assert.ok(Math.abs(interp(ew.x, ew.y, az.x) - az.x) < 2e-4, 'y != x at the azeotrope');
  assert.ok(close(interp(ew.x, ew.relative_volatility, az.x), 1, 2e-3));
  assert.ok(close(Math.min(...ew.T), az.T, 1e-5), 'the azeotrope is not the minimum boiling point');
  for (let i = 1; i < n - 1; i += 1) {
    const { x, y } = { x: ew.x[i], y: ew.y[i] };
    assert.equal(y > x, x < az.x, `y - x has the wrong sign at x = ${x}`);
    assert.ok(close(ew.relative_volatility[i], (y / x) / ((1 - y) / (1 - x)), 1e-3),
      `relative volatility at x = ${x}`);
  }
  // one pressure only unless a column runs at another one
  for (const P of thermo.column_pressures) {
    assert.ok(close(P, ew.P, 1e-9) || has(ew.by_pressure, String(P)), `no curve at ${P} Pa`);
  }
});

test('thermo: isobutanol-water vapour-liquid-liquid equilibrium', () => {
  const iw = data.thermo.isobutanol_water;
  requireKeys(iw, ['species', 'P', 'x', 'y', 'T', 'relative_volatility', 'lle', 'homogeneous',
    'binodal', 'decanter', 'Tb'], 'thermo.isobutanol_water');
  requireKeys(iw.lle, ['x_aqueous', 'x_organic', 'T', 'y_azeotrope'], 'thermo.isobutanol_water.lle');
  assert.deepEqual(iw.species, THERMO_SPECIES.isobutanol_water);
  const n = iw.x.length;
  assert.ok(n >= 101);
  for (const key of ['y', 'T', 'relative_volatility']) assert.equal(iw[key].length, n);
  assert.ok(increasing(iw.x) && iw.x[0] === 0 && iw.x[n - 1] === 1);
  assert.ok(close(iw.T[0], iw.Tb.Water, 1e-5) && close(iw.T[n - 1], iw.Tb.Isobutanol, 1e-5));
  const { x_aqueous: xa, x_organic: xo, T: Th, y_azeotrope: ya } = iw.lle;
  // literature: 89.7 to 90 C, 67 mol % water in the vapour
  assert.ok(Th > 362.6 && Th < 363.4, `heteroazeotrope T ${Th}`);
  assert.ok(1 - ya > 0.64 && 1 - ya < 0.70, `heteroazeotrope y_water ${1 - ya}`);
  assert.ok(xa > 0.005 && xa < 0.05 && xo > 0.35 && xo < 0.7 && xa < ya && ya < xo);
  // the tie line: flat in T and y across the miscibility gap, ends on the grid
  const gap = iw.x.map((x, i) => i).filter((i) => iw.x[i] >= xa - 1e-9 && iw.x[i] <= xo + 1e-9);
  assert.ok(gap.length >= 3, 'no points inside the miscibility gap');
  assert.ok(close(iw.x[gap[0]], xa, 1e-6) && close(iw.x[gap[gap.length - 1]], xo, 1e-6));
  for (const i of gap) {
    assert.equal(iw.T[i], Th, `T inside the gap at x = ${iw.x[i]}`);
    assert.equal(iw.y[i], ya, `y inside the gap at x = ${iw.x[i]}`);
  }
  for (let i = 0; i < n; i += 1) {
    assert.ok(iw.T[i] >= Th, 'a point boils below the heteroazeotrope');
    if (i > 0) assert.ok(iw.y[i] >= iw.y[i - 1], 'y(x) is not monotonic');
    assert.equal(iw.y[i] > iw.x[i], iw.x[i] > 0 && iw.x[i] < ya, `y - x at x = ${iw.x[i]}`);
  }
  // the single-liquid curve BioSTEAM steps its stages on
  const hom = iw.homogeneous;
  requireKeys(hom, ['x', 'y', 'T', 'relative_volatility'], 'thermo.isobutanol_water.homogeneous');
  assert.ok(increasing(hom.x) && hom.x[0] === 0 && hom.x[hom.x.length - 1] === 1);
  for (const key of ['y', 'T', 'relative_volatility']) assert.equal(hom[key].length, hom.x.length);
  for (const x of [0.002, 0.01, xa * 0.9, (xo + 1) / 2, 0.95]) {  // the same outside the gap
    assert.ok(close(equilibriumY(hom, x), equilibriumY(iw, x), 1e-3), `homogeneous y at ${x}`);
  }
  // mutual solubilities from 20 C up to the heteroazeotrope
  const b = iw.binodal;
  assert.ok(increasing(b.T) && b.T.length >= 10);
  assert.equal(b.x_aqueous.length, b.T.length);
  assert.equal(b.x_organic.length, b.T.length);
  assert.ok(b.T[0] <= 293.15 + 1e-9);
  assert.equal(b.T[b.T.length - 1], Th);
  assert.equal(b.x_aqueous[b.T.length - 1], xa);
  assert.equal(b.x_organic[b.T.length - 1], xo);
  assert.ok(b.T.every((T, i) => b.x_aqueous[i] > 0 && b.x_aqueous[i] < b.x_organic[i] && b.x_organic[i] < 1));
  // the decanter of the flowsheet sits on the binodal
  const k = b.T.indexOf(iw.decanter.T);
  assert.ok(k >= 0, 'the decanter temperature is not on the binodal grid');
  assert.equal(b.x_aqueous[k], iw.decanter.x_aqueous);
  assert.equal(b.x_organic[k], iw.decanter.x_organic);
  for (const sid of scenarioIds) {
    const scn = data.scenarios[sid];
    const u = scn.units.U202;
    if (!u.active || scn.tea.production.isobutanol < 100) continue;
    assert.equal(u.extra.T, iw.decanter.T);
    assert.ok(close(u.extra.organic_x_Isobutanol, iw.decanter.x_organic, 2e-3),
      `${sid}: organic phase ${u.extra.organic_x_Isobutanol}`);
    assert.ok(close(u.extra.aqueous_x_Isobutanol, iw.decanter.x_aqueous, 2e-3),
      `${sid}: aqueous phase ${u.extra.aqueous_x_Isobutanol}`);
  }
});

test('feeding_surface: plant response to the feeding strategy', () => {
  const surfaces = data.feeding_surface;
  assert.ok(surfaces && has(surfaces, 'A'), 'no feeding surface of scenario A');
  for (const [sid, s] of Object.entries(surfaces)) {
    const at = `feeding_surface.${sid}`;
    const scn = data.scenarios[sid];
    assert.ok(scn, `${at}: not an exported scenario`);
    requireKeys(s, ['scenario', 'axes', 'axis_units', 'threshold_offset', 'threshold_conc',
      'spike_conc', 'tau_max', 'tau_step', 'indexing', 'status', 'messages', 'metrics',
      'changed_units', 'discrete', 'plant_states', 'units', 'definitions', 'baseline_point',
      'counts', 'repeatability', 'simulation_seconds', 'passes', 'notes'], at);
    const targets = s.axes.target_conc;
    const caps = s.axes.max_n_spikes;
    assert.ok(targets.length >= 8 && increasing(targets), `${at}: target axis`);
    assert.ok(caps.length >= 4 && increasing(caps) && caps.every(Number.isInteger), `${at}: cap axis`);
    assert.equal(s.threshold_conc.length, targets.length);
    targets.forEach((target, i) => {
      assert.ok(close(s.threshold_conc[i], target - s.threshold_offset, 1e-9));
      assert.ok(s.threshold_conc[i] < target, 'threshold is not below the target');
    });
    // status grid
    assert.equal(s.status.length, targets.length);
    const counts = { ok: 0, failed: 0, not_run: 0 };
    for (const row of s.status) {
      assert.equal(row.length, caps.length);
      for (const status of row) {
        assert.ok(has(counts, status), `${at}: status ${status}`);
        counts[status] += 1;
      }
    }
    assert.deepEqual(s.counts, counts);
    assert.ok(counts.ok >= 0.75 * targets.length * caps.length, `${at}: only ${counts.ok} points converged`);
    for (const [key, message] of Object.entries(s.messages)) {
      const [i, j] = key.split(',').map(Number);
      assert.notEqual(s.status[i][j], 'ok', `${at}: message for a converged point`);
      assert.ok(message.length > 0);
    }
    // metric grids
    for (const metric of SURFACE_METRICS) assert.ok(has(s.metrics, metric), `${at}: metric ${metric}`);
    const made = { MPSP_ethanol: scn.tea.MPSP.ethanol !== null,
      MPSP_isobutanol: scn.tea.MPSP.isobutanol !== null };
    for (const [metric, grid] of Object.entries(s.metrics)) {
      assert.equal(typeof s.units[metric], 'string', `${at}.units.${metric}`);
      assert.equal(typeof s.definitions[metric], 'string', `${at}.definitions.${metric}`);
      assert.equal(grid.length, targets.length, `${at}.metrics.${metric}`);
      grid.forEach((row, i) => {
        assert.equal(row.length, caps.length, `${at}.metrics.${metric}[${i}]`);
        row.forEach((value, j) => {
          if (s.status[i][j] !== 'ok') {
            assert.equal(value, null, `${at}.metrics.${metric}[${i}][${j}] of a point that is not ok`);
            assert.ok(has(s.messages, `${i},${j}`) || s.status[i][j] === 'not_run');
          } else if (metric === 'IRR' || made[metric] === false) assert.ok(numberOrNull(value));
          else assert.ok(isNumber(value), `${at}.metrics.${metric}[${i}][${j}]`);
        });
      });
    }
    targets.forEach((target, i) => caps.forEach((cap, j) => {
      if (s.status[i][j] !== 'ok') return;
      assert.ok(s.metrics.n_spikes[i][j] <= cap, `${at}: more spikes than the cap`);
      assert.ok(s.metrics.tau[i][j] > 0 && s.metrics.tau[i][j] <= s.tau_max + 1e-9);
      for (const m of ['ethanol', 'isobutanol']) {
        const titer = s.metrics[`${m}_titer`][i][j];
        assert.ok(close(s.metrics[`${m}_productivity`][i][j], titer / s.metrics.tau[i][j], 1e-4, 1e-9));
      }
      assert.ok(s.metrics.ethanol_yield[i][j] + s.metrics.isobutanol_yield[i][j] < 0.52);
      assert.ok(s.metrics.TCI[i][j] > s.metrics.installed_equipment_cost[i][j]);
    }));
    // the baseline strategy is a grid point and reproduces the scenario
    const bp = s.baseline_point;
    const [i0, j0] = bp.index;
    assert.equal(targets[i0], scn.feeding.target_conc);
    assert.equal(caps[j0], scn.feeding.max_n_spikes);
    assert.ok(close(bp.threshold_conc, scn.feeding.threshold_conc, 1e-9));
    assert.equal(s.status[i0][j0], 'ok');
    // (the grid point, baseline_point.metrics and metrics_resimulated_last are
    // three simulations of the same strategy, alike to the recycle tolerance)
    for (const again of [bp.metrics, bp.metrics_resimulated_last]) {
      for (const [metric, value] of Object.entries(again)) {
        if (value === null) assert.equal(s.metrics[metric][i0][j0], null);
        else {
          // (the NPV is a small difference of large numbers: compare it on the scale of the TCI)
          assert.ok(close(s.metrics[metric][i0][j0], value, 5e-4, metric === 'NPV' ? 5e-4 * bp.metrics.TCI : 1e-6),
            `${at}: baseline ${metric} ${value} vs grid ${s.metrics[metric][i0][j0]}`);
        }
      }
    }
    const r = scn.fermentation.results;
    const expected = { tau: r.tau, n_spikes: r.n_spikes, ethanol_titer: r.ethanol_titer,
      isobutanol_titer: r.isobutanol_titer, ethanol_yield: r.ethanol_yield,
      isobutanol_yield: r.isobutanol_yield, ethanol_production: scn.tea.production.ethanol,
      isobutanol_production: scn.tea.production.isobutanol, MPSP_ethanol: scn.tea.MPSP.ethanol,
      MPSP_isobutanol: scn.tea.MPSP.isobutanol, IRR: scn.tea.IRR, TCI: scn.tea.TCI,
      installed_equipment_cost: scn.tea.installed_equipment_cost, AOC: scn.tea.AOC };
    for (const [metric, value] of Object.entries(expected)) {
      if (value === null) assert.equal(bp.metrics[metric], null, `${at}: baseline ${metric}`);
      else {
        assert.ok(close(bp.metrics[metric], value, 2e-3, 1e-6),
          `${at}: baseline ${metric} ${bp.metrics[metric]} vs scenario ${value}`);
      }
    }
  }
});

test('feeding_surface: the discrete outcomes of every node', () => {
  for (const [sid, s] of Object.entries(data.feeding_surface ?? {})) {
    const at = `feeding_surface.${sid}`;
    const scn = data.scenarios[sid];
    const targets = s.axes.target_conc;
    const caps = s.axes.max_n_spikes;
    const ok = (i, j) => s.status[i][j] === 'ok';
    const nodes = [];
    targets.forEach((_, i) => caps.forEach((__, j) => nodes.push([i, j])));
    // the per-node fields: the metric grids and every other member shaped like the grid
    const shaped = (grid) => Array.isArray(grid) && grid.length === targets.length
      && grid.every((row) => Array.isArray(row) && row.length === caps.length);
    const fields = { ...s.metrics };
    for (const [name, value] of Object.entries(s)) {
      if (name !== 'status' && name !== 'metrics' && shaped(value)) fields[name] = value;
    }
    assert.ok(shaped(s.changed_units), `${at}.changed_units is not a grid`);
    // `discrete` names every field that is not continuous, and only such fields
    assert.ok(Array.isArray(s.discrete) && s.discrete.every((name) => typeof name === 'string'),
      `${at}.discrete is not a list of names`);
    assert.equal(new Set(s.discrete).size, s.discrete.length, `${at}.discrete repeats a name`);
    for (const name of SURFACE_DISCRETE) assert.ok(s.discrete.includes(name), `${at}.discrete lacks ${name}`);
    const steps = (value) => Number.isInteger(value) || typeof value === 'boolean' || Array.isArray(value);
    for (const name of s.discrete) {
      assert.ok(has(fields, name), `${at}.discrete: ${name} is not a per-node field`);
      for (const [i, j] of nodes) {
        const value = fields[name][i][j];
        if (ok(i, j)) assert.ok(steps(value), `${at}.${name}[${i}][${j}] = ${JSON.stringify(value)} is not discrete`);
        else assert.equal(value, null, `${at}.${name}[${i}][${j}] of a point that is not ok`);
      }
    }
    for (const [name, grid] of Object.entries(fields)) {
      const values = nodes.filter(([i, j]) => ok(i, j)).map(([i, j]) => grid[i][j]);
      const notNumbers = values.some((value) => value !== null && typeof value !== 'number');
      const counts = values.length > 0 && values.every((value) => Number.isInteger(value))
        && ['-', '', undefined].includes(s.units[name]);
      if (notNumbers || counts) {
        assert.ok(s.discrete.includes(name), `${at}: ${name} is not continuous but discrete does not list it`);
      }
    }
    assert.equal(typeof s.definitions.discrete, 'string');
    assert.equal(typeof s.definitions.changed_units, 'string');
    assert.equal(s.units.number_of_reactors, '-');
    // the plant states: which units are switched off, in the order of the units array
    const unitIds = units.map((u) => u.id);
    const inOrder = (ids) => ids.every((id, k) => unitById.has(id)
      && (k === 0 || unitIds.indexOf(id) > unitIds.indexOf(ids[k - 1])));
    assert.ok(s.plant_states.length >= 1, `${at}: no plant state`);
    const first = s.plant_states[0];
    s.plant_states.forEach((state, k) => {
      requireKeys(state, ['inactive_units', 'bypassed_units', 'changed_units', 'n_nodes'], `${at}.plant_states[${k}]`);
      for (const key of ['inactive_units', 'bypassed_units', 'changed_units']) {
        assert.ok(inOrder(state[key]), `${at}.plant_states[${k}].${key}: unknown unit or not in unit order`);
      }
      const differs = (key) => (id) => state[key].includes(id) !== first[key].includes(id);
      assert.deepEqual(state.changed_units,
        unitIds.filter((id) => differs('inactive_units')(id) || differs('bypassed_units')(id)),
        `${at}.plant_states[${k}].changed_units`);
    });
    assert.equal(new Set(s.plant_states.map((state) => state.changed_units.join())).size, s.plant_states.length,
      `${at}: two plant states change the same units`);
    // (state 0 is the baseline strategy: the units the scenario itself has switched off)
    assert.deepEqual(first.changed_units, []);
    assert.deepEqual(first.inactive_units, unitIds.filter((id) => scn.units[id].active === false),
      `${at}: plant_states[0].inactive_units is not the scenario's`);
    assert.deepEqual(first.bypassed_units, unitIds.filter((id) => scn.units[id].extra?.bypassed === true),
      `${at}: plant_states[0].bypassed_units is not the scenario's`);
    // every ok node: integers, a known plant state, tau on the kinetic model's output grid
    const V406 = scn.units.V406;
    const tally = s.plant_states.map(() => 0);
    assert.ok(close(s.tau_step, s.tau_max / 999, 1e-5), `${at}.tau_step ${s.tau_step}`);
    for (const [i, j] of nodes) {
      const here = `${at} [${i}][${j}]`;
      const reactors = s.metrics.number_of_reactors[i][j];
      const changed = s.changed_units[i][j];
      if (!ok(i, j)) {
        assert.equal(reactors, null, `${here}: number_of_reactors of a point that is not ok`);
        assert.equal(changed, null, `${here}: changed_units of a point that is not ok`);
        continue;
      }
      assert.ok(Number.isInteger(reactors) && reactors >= 1, `${here}: number_of_reactors ${reactors}`);
      const spikes = s.metrics.n_spikes[i][j];
      assert.ok(Number.isInteger(spikes) && spikes >= 0 && spikes <= caps[j], `${here}: n_spikes ${spikes}`);
      const volume = s.metrics.reactor_volume[i][j];
      assert.ok(volume > 0 && volume <= V406.extra.V_max * (1 + 1e-6), `${here}: reactor_volume ${volume}`);
      assert.ok(Array.isArray(changed), `${here}: changed_units is not a list`);
      const k = s.plant_states.findIndex((state) => state.changed_units.join() === changed.join());
      assert.ok(k >= 0, `${here}: changed_units ${changed} is not one of plant_states`);
      tally[k] += 1;
      const rows = s.metrics.tau[i][j] / s.tau_step;
      assert.ok(Math.abs(rows - Math.round(rows)) < 5e-3, `${here}: tau ${s.metrics.tau[i][j]} is off the tau_step grid`);
    }
    assert.deepEqual(tally, s.plant_states.map((state) => state.n_nodes), `${at}: plant_states n_nodes`);
    // a strategy that fires no spike leaves the spike-feed evaporator without flow
    for (const [i, j] of nodes) {
      if (!ok(i, j) || s.metrics.n_spikes[i][j] > 0 || !unitById.has('F302')) continue;
      const state = s.plant_states.find((p) => p.changed_units.join() === s.changed_units[i][j].join());
      assert.ok(state.inactive_units.includes('F302'), `${at} [${i}][${j}]: no spike fired but F302 is active`);
    }
    // the baseline node is the scenario's own fermentor design
    const bp = s.baseline_point;
    const [i0, j0] = bp.index;
    assert.deepEqual(bp.changed_units, [], `${at}.baseline_point.changed_units`);
    assert.deepEqual(s.changed_units[i0][j0], [], `${at}: the baseline node changes units`);
    for (const reactors of [bp.metrics.number_of_reactors, s.metrics.number_of_reactors[i0][j0]]) {
      assert.equal(reactors, V406.design['Number of reactors'][0], `${at}: baseline number_of_reactors`);
      assert.equal(reactors, V406.extra.number_of_reactors);
    }
    for (const volume of [bp.metrics.reactor_volume, s.metrics.reactor_volume[i0][j0]]) {
      assert.ok(close(volume, V406.design['Reactor volume'][0], 2e-3),
        `${at}: baseline reactor_volume ${volume} vs V406 ${V406.design['Reactor volume'][0]}`);
    }
    assert.equal(s.metrics.n_spikes[i0][j0], scn.fermentation.results.n_spikes);
  }
});

test('feeding_surface: the grids are refined near the baselines, pass by pass', () => {
  for (const [sid, s] of Object.entries(data.feeding_surface ?? {})) {
    const at = `feeding_surface.${sid}`;
    const scn = data.scenarios[sid];
    const targets = s.axes.target_conc;
    const caps = s.axes.max_n_spikes;
    assert.ok(targets.includes(scn.feeding.target_conc), `${at}: the baseline target is not on the grid`);
    assert.ok(caps.includes(scn.feeding.max_n_spikes), `${at}: the baseline cap is not on the grid`);
    const refinement = SURFACE_REFINEMENT[sid];
    if (refinement) {
      assert.deepEqual([targets[0], targets.at(-1)], refinement.ends, `${at}: the ends of the target axis moved`);
      for (const target of refinement.targets) {
        assert.ok(targets.includes(target), `${at}: target ${target} g/L is not on the grid`);
      }
      for (const cap of refinement.caps) assert.ok(caps.includes(cap), `${at}: cap ${cap} is not on the grid`);
      // (every added node was simulated and converged)
      targets.forEach((target, i) => caps.forEach((cap, j) => {
        if (!refinement.targets.includes(target) && !refinement.caps.includes(cap)) return;
        assert.equal(s.status[i][j], 'ok', `${at}: added node target ${target}, cap ${cap} is ${s.status[i][j]}`);
      }));
    }
    // the passes: every node of the grid was simulated by exactly one of them
    assert.ok(Array.isArray(s.passes) && s.passes.length >= 1, `${at}.passes`);
    assert.equal(typeof s.definitions.passes, 'string');
    const seen = new Set();
    const bp = s.baseline_point;
    s.passes.forEach((pass, n) => {
      const here = `${at}.passes[${n}]`;
      requireKeys(pass, ['pass', 'target_conc', 'later_target_conc', 'max_n_spikes', 'n_nodes', 'counts',
        'simulation_seconds', 'baseline_first', 'baseline_last'], here);
      assert.equal(pass.pass, n + 1, here);
      assert.equal(pass.n_nodes, pass.target_conc.length * pass.max_n_spikes.length, here);
      assert.equal(pass.counts.ok + pass.counts.failed + pass.counts.not_run, pass.n_nodes, here);
      assert.ok(pass.later_target_conc.every((target) => pass.target_conc.includes(target)), here);
      for (const target of pass.target_conc) {
        for (const cap of pass.max_n_spikes) {
          assert.ok(targets.includes(target) && caps.includes(cap), `${here}: node ${target}, ${cap} is off the grid`);
          assert.ok(!seen.has(`${target},${cap}`), `${here}: node ${target}, ${cap} was simulated twice`);
          seen.add(`${target},${cap}`);
        }
      }
      // each pass simulated the baseline strategy first and last: alike to the recycle tolerance
      for (const again of [pass.baseline_first, pass.baseline_last]) {
        for (const [metric, value] of Object.entries(again ?? {})) {
          if (value === null) assert.equal(bp.metrics[metric], null, `${here}: baseline ${metric}`);
          else {
            assert.ok(close(bp.metrics[metric], value, 5e-4, metric === 'NPV' ? 5e-4 * bp.metrics.TCI : 1e-6),
              `${here}: baseline ${metric} ${value} vs ${bp.metrics[metric]}`);
          }
        }
      }
    });
    assert.equal(seen.size, targets.length * caps.length, `${at}: nodes that no pass simulated`);
    // repeatability: how far apart the simulations of one strategy are (a cap that does
    // not bind gives the same strategy at several nodes)
    const rep = s.repeatability;
    requireKeys(rep, ['n_groups', 'n_simulations', 'relative_spread'], `${at}.repeatability`);
    assert.equal(typeof s.definitions.repeatability, 'string');
    assert.ok(rep.n_groups >= 1 && rep.n_simulations >= 2 * rep.n_groups, `${at}.repeatability counts`);
    const continuous = Object.keys(s.metrics).filter((name) => !s.discrete.includes(name));
    assert.deepEqual(Object.keys(rep.relative_spread).sort(), [...continuous].sort(), `${at}.repeatability metrics`);
    for (const metric of continuous) {
      const stated = rep.relative_spread[metric];
      assert.ok(isNumber(stated) && stated >= 0, `${at}.repeatability.relative_spread.${metric}`);
      let worst = 0;
      targets.forEach((_, i) => {
        const same = new Map();   // spikes fired -> values of the nodes of this target
        caps.forEach((__, j) => {
          const value = s.metrics[metric][i][j];
          if (s.status[i][j] !== 'ok' || value === null) return;
          const fired = s.metrics.n_spikes[i][j];
          same.set(fired, [...(same.get(fired) ?? []), value]);
        });
        for (const values of same.values()) {
          const lo = Math.min(...values), hi = Math.max(...values);
          if (hi > lo) worst = Math.max(worst, (hi - lo) / Math.max(Math.abs(hi), Math.abs(lo)));
        }
      });
      // (the stated spread also counts the baseline simulations of the passes; 6 digits are stored)
      assert.ok(worst <= stated * (1 + 1e-4) + 1e-9, `${at}: ${metric} repeats to ${worst}, stated ${stated}`);
    }
    // (the noise floor of the prices is far below the response the surface shows)
    for (const metric of ['MPSP_ethanol', 'MPSP_isobutanol', 'TCI', 'AOC']) {
      assert.ok(rep.relative_spread[metric] < 5e-3, `${at}: ${metric} repeats only to ${rep.relative_spread[metric]}`);
    }
    for (const metric of ['tau', 'ethanol_titer', 'isobutanol_titer']) {
      assert.ok(rep.relative_spread[metric] < 1e-9, `${at}: the kinetics are deterministic, ${metric} is not`);
    }
    assert.ok(close(s.passes.reduce((sum, pass) => sum + pass.simulation_seconds, 0), s.simulation_seconds, 1e-6, 0.11));
  }
});

test('documented headline numbers', () => {
  const A = data.scenarios.A;
  if (A) {
    const r = A.fermentation.results;
    assert.equal(r.n_spikes, 7);
    assert.ok(close(r.tau, 61.6, 0.01), `A: tau ${r.tau}`);
    assert.ok(close(r.ethanol_titer, 114.5, 0.01), `A: titer ${r.ethanol_titer}`);
    assert.ok(A.tea.MPSP.ethanol > 0.85 && A.tea.MPSP.ethanol < 0.87, `A: MPSP ${A.tea.MPSP.ethanol}`);
    assert.equal(A.tea.MPSP.isobutanol, null);
    assert.ok(r.isobutanol_titer < 1e-6);
    assert.equal(A.units.D204.active, false, 'A makes no isobutanol: drying column idle');
  }
  for (const id of ['B', 'opt_PI_TRY_informed']) {
    const scn = data.scenarios[id];
    if (!scn) continue;
    assert.ok(scn.fermentation.results.isobutanol_titer > 10, `${id}: isobutanol titer`);
    assert.ok(scn.tea.production.isobutanol > 1000, `${id}: isobutanol production`);
    assert.ok(scn.tea.MPSP.isobutanol > 0.5, `${id}: isobutanol MPSP`);
    assert.equal(scn.units.D204.active, true);
  }
  const B = data.scenarios.B;
  if (B) assert.equal(B.fermentation.results.n_spikes, 0, 'B is a plain batch');
});

test('fermentation reference trajectories', () => {
  assert.ok(existsSync(referencePath), 'data/fermentation_reference.json is committed and must be present');
  const reference = JSON.parse(readFileSync(referencePath, 'utf8'));
  requireKeys(reference, ['generated', 'versions', 'description', 'sparse_row_step', 'scenarios',
    'sparse_scenarios'], 'reference');
  assert.ok(Number.isInteger(reference.sparse_row_step) && reference.sparse_row_step >= 1);
  assert.ok(Object.keys(reference.scenarios).length >= 1, 'no scenario with its whole output');
  for (const sid of scenarioIds) {
    // every row of the output (scenarios) or a sample of its rows (sparse_scenarios)
    const full = reference.scenarios[sid];
    const sparse = reference.sparse_scenarios[sid];
    assert.ok(Boolean(full) !== Boolean(sparse), `${sid}: in one of scenarios and sparse_scenarios`);
    const ref = full ?? sparse;
    const scn = data.scenarios[sid];
    const f = scn.fermentation;
    const nRows = full ? ref.rows.length : ref.n_rows;
    assert.equal(nRows, f.n_full);
    const rowIndices = full ? ref.rows.map((_, row) => row) : ref.row_indices;
    assert.equal(ref.rows.length, rowIndices.length, `${sid}: one row per row index`);
    assert.ok(rowIndices.every(Number.isInteger) && increasing(rowIndices), `${sid}: row indices`);
    assert.ok(rowIndices[0] === 0 && rowIndices.at(-1) === nRows - 1, `${sid}: first and last row`);
    assert.ok(ref.rows.every((row) => row.length === ref.columns.length && row.every(isNumber)));
    const col = (name) => ref.columns.indexOf(name);
    assert.ok(col('time') === 0 && col('[s_glu]') > 0 && col('[s_EtOH]') > 0);
    const rowAt = new Map(rowIndices.map((row, k) => [row, ref.rows[k]]));
    // (the output is equally spaced in time)
    for (const [row, values] of rowAt) {
      assert.ok(close(values[0], row * f.events.tau_max / (nRows - 1), 1e-5, 1e-9), `${sid}: time of row ${row}`);
    }
    assert.ok(rowAt.has(ref.tau_index) && rowAt.has(ref.tau_index_stop_aeration), `${sid}: tau and aeration rows`);
    assert.deepEqual(ref.events, f.events);
    assert.deepEqual(ref.results, f.results);
    const results = f.results;
    assert.ok(close(rowAt.get(ref.tau_index)[col('time')], results.tau, 1e-5));
    assert.ok(close(rowAt.get(ref.tau_index)[col('[s_EtOH]')], results.ethanol_titer, 1e-5, 1e-9));
    // [min, max] of a column over the whole output
    let range;
    if (full) {
      // (the inputs of the run are repeated for the consumers of this file alone)
      assert.deepEqual(ref.kinetics, scn.kinetics, `${sid}: kinetics differ from plant_data.json`);
      assert.deepEqual(ref.feeding, scn.feeding, `${sid}: feeding differs from plant_data.json`);
      range = (name) => {
        const values = ref.rows.map((row) => row[col(name)]);
        return [Math.min(...values), Math.max(...values)];
      };
    } else {
      requireKeys(ref, ['events', 'results', 'columns', 'n_rows', 'row_indices', 'rows', 'column_range',
        'downsampling_check_rows', 'tau_index', 'tau_index_stop_aeration'], `sparse reference ${sid}`);
      for (const name of ref.columns) {
        const [lo, hi] = ref.column_range[name];
        assert.ok(lo <= hi && ref.rows.every((row) => row[col(name)] >= lo && row[col(name)] <= hi),
          `${sid}: column_range of ${name}`);
      }
      range = (name) => ref.column_range[name];
      // the sample: no stretch longer than the step, and both rows of every step of the counters
      rowIndices.forEach((row, k) => {
        if (k > 0) assert.ok(row - rowIndices[k - 1] <= reference.sparse_row_step, `${sid}: gap before row ${row}`);
      });
      assert.equal(rowAt.get(nRows - 1)[col('n_glu_spikes')], results.n_spikes, `${sid}: spikes of the last row`);
      let steps = 0;
      rowIndices.forEach((row, k) => {
        if (k === 0) return;
        const rise = ref.rows[k][col('n_glu_spikes')] - ref.rows[k - 1][col('n_glu_spikes')];
        assert.ok(rise === 0 || (rise === 1 && row - rowIndices[k - 1] === 1),
          `${sid}: the spike count steps between rows ${rowIndices[k - 1]} and ${row} that are not adjacent`);
        steps += rise;
        if (ref.rows[k][col('is_aerobic')] !== ref.rows[k - 1][col('is_aerobic')]) {
          assert.equal(row - rowIndices[k - 1], 1, `${sid}: the aeration flag steps between rows that are not adjacent`);
        }
      });
      assert.equal(steps, results.n_spikes, `${sid}: spike steps in the sample`);
    }
    // the trajectory of plant_data.json is rows of this output ...
    const columns = { glucose: '[s_glu]', ethanol: '[s_EtOH]', isobutanol: '[s_IBO]', cells: '[x]' };
    assert.equal(f.downsampling.rows[f.t.findIndex((t) => close(t, results.tau, 1e-4))], ref.tau_index);
    let shared = 0;
    f.downsampling.rows.forEach((row, k) => {
      const values = rowAt.get(row);
      if (!values) return;   // (a row that the sample does not have)
      shared += 1;
      // (5 significant digits here, 6 in the reference)
      assert.ok(close(f.t[k], values[0], 1e-4, 1e-9), `${sid}: t of row ${row}`);
      for (const [series, column] of Object.entries(columns)) {
        assert.ok(close(f.series[series][k], values[col(column)], 1e-4, 1e-9),
          `${sid}: ${series} of row ${row}`);
      }
    });
    assert.ok(full ? shared === f.downsampling.rows.length : shared >= 10, `${sid}: ${shared} rows in common`);
    // ... and straight lines between them reproduce all of it: at every row of the
    // output, or at the rows of the sample, which has the row where each series is
    // furthest off (found by the exporter on the whole output)
    // (straight lines over the row number: the output is equally spaced in time)
    const offBy = (series, column, row) => Math.abs(
      interp(f.downsampling.rows, f.series[series], row) - rowAt.get(row)[col(column)]);
    for (const [series, column] of Object.entries(columns)) {
      const [lo, hi] = range(column);
      const worst = Math.max(...rowIndices.map((row) => offBy(series, column, row)));
      assert.ok(worst <= 2e-3 * (hi - lo) + 1e-6, `${sid}: ${series} is off by ${worst} (range ${hi - lo})`);
    }
    if (sparse) {
      const checked = Object.entries(ref.downsampling_check_rows);
      assert.ok(checked.length >= Object.keys(columns).length, `${sid}: check rows`);
      for (const series of Object.keys(columns)) assert.ok(has(ref.downsampling_check_rows, series), `${sid}: no check row of ${series}`);
      for (const [series, row] of checked) {
        assert.ok(has(f.series, series) && rowAt.has(row), `${sid}: check row ${row} of ${series}`);
        const column = f.seriesMeta[series].var;
        assert.ok(col(column) > 0, `${sid}: ${series} has no column`);
        const [lo, hi] = range(column);
        const off = offBy(series, column, row);
        assert.ok(off <= 2e-3 * (hi - lo) + 1e-6, `${sid}: ${series} is off by ${off} at its worst row ${row}`);
        // (no other row of the sample is further off than the one found on the whole output)
        const worst = Math.max(...rowIndices.map((other) => offBy(series, column, other)));
        assert.ok(worst <= off + 1e-9 * Math.max(hi - lo, Math.abs(hi), 1e-9), `${sid}: ${series}: a sample row is further off than its check row`);
      }
    }
  }
});
