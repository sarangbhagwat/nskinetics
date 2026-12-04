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
const dataPath = join(here, '..', 'data', 'plant_data.json');
const referencePath = join(here, '..', 'data', 'fermentation_reference.json');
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
  assert.ok(data.meta.notes.some((n) => /PyPI/.test(n) && /1 %/.test(n)),
    'meta.notes must say that the numbers come from the PyPI builds');
  assert.ok(has(data.scenarios, data.defaultScenario), 'defaultScenario is not exported');
  assert.ok(scenarioIds.length >= 1);
  assert.deepEqual(data.meta.excluded ?? [], [], 'a scenario failed and was excluded');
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
    assert.ok(n >= 100);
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
    assert.ok(Array.isArray(tea.sensitivity));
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
    // documented pins (PyPI builds may differ from them by about 1 %)
    for (const [product, pin] of Object.entries(scn.validation.pins)) {
      if (pin === null) assert.equal(tea.MPSP[product], null);
      else if (!trace.has(product)) {
        assert.ok(close(tea.MPSP[product], pin, 0.02),
          `${where}: ${product} MPSP ${tea.MPSP[product]} vs pin ${pin}`);
      }
    }
  });
}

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

test('fermentation reference trajectories (if exported)', { skip: !existsSync(referencePath) }, () => {
  const reference = JSON.parse(readFileSync(referencePath, 'utf8'));
  for (const sid of scenarioIds) {
    const ref = reference.scenarios[sid];
    assert.ok(ref, `reference for scenario ${sid}`);
    const n = data.scenarios[sid].fermentation.t.length;
    assert.equal(ref.rows.length, n);
    assert.ok(ref.rows.every((row) => row.length === ref.columns.length && row.every(isNumber)));
    const col = (name) => ref.columns.indexOf(name);
    assert.ok(col('time') === 0 && col('[s_glu]') > 0 && col('[s_EtOH]') > 0);
    const results = data.scenarios[sid].fermentation.results;
    assert.ok(close(ref.rows[ref.tau_index][col('time')], results.tau, 1e-5));
    assert.ok(close(ref.rows[ref.tau_index][col('[s_EtOH]')], results.ethanol_titer, 1e-5, 1e-9));
  }
});
