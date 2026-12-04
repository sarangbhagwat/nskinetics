// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Unit tests of the UI shell's pure helpers (no DOM): number formatting, unit
// conversion, balances and plant ratios, KPI and comparison columns, CSV
// export, chart ticks.
//
//   cd docs/_twin_src && node --test tests/ui.test.mjs
import test from 'node:test';
import assert from 'node:assert/strict';
import { data } from '../src/core/app.js';
import {
  num, qty, pct, signed, delta, toSI, toDelimited, compareValues, money, conv, sci, humanize, DASH,
} from '../src/ui/format.js';
import {
  unitBalance, closureTone, unitEnergy, plantMetrics, processHeating, energySummaryRows, areaCosts, areaUtilities, priceBasis, areaSummary, KPIS, kpiValue, compareGroups,
  extraRows, streamTableRows, streamColumns, waterLiquidH,
} from '../src/ui/metrics.js';
import { niceTicks, logTicks, seriesColor, chemColor } from '../src/ui/charts.js';
import { firstSentence } from '../src/ui/topbar.js';

const raw = data.raw;
const ids = data.scenarioIds;
const close = (a, b, rel = 1e-9) => assert.ok(Math.abs(a - b) <= rel * Math.max(1, Math.abs(a), Math.abs(b)), `${a} != ${b}`);

// ------------------------------------------------------------- formatting
test('num: auto format, specs, true minus, missing values', () => {
  assert.equal(num(1234567), '1,234,570'); // 6 significant figures at most
  assert.equal(num(1883.73), '1,884'); // no fake trailing zero
  assert.equal(num(1044.15, 'sig3'), '1,044');
  assert.equal(num(56972, 'sig3'), '56,972');
  assert.equal(num(12.3456), '12.3');
  assert.equal(num(0.0123456), '0.0123');
  assert.equal(num(-5.4321), '−5.43');
  assert.equal(num(13), '13');                    // integers stay integers
  assert.equal(num(0), '0');
  assert.equal(num(1.5e-5), '1.5×10⁻⁵');
  assert.equal(num(null), DASH);
  assert.equal(num(NaN), DASH);
  assert.equal(num(0.8602, '0.3f'), '0.860');
  assert.equal(num(152309000, 'sig3'), '152,309,000');
});

test('num with conversion filters reuses the content formatter', () => {
  assert.equal(num(298.15, '1f', ['C']), '25.0');
  assert.equal(num(3.6e6, 'sig3', ['MW']), '1.00');
  assert.equal(num(1000, '0f', ['kt/y'], 7920), '8');
  close(conv(101325, 'bar'), 1.01325);
  close(conv(1, 'M$/y', 7920), 7920 / 1e6);
});

test('qty, pct, signed, money, sci', () => {
  assert.equal(qty(12.34, 'MW'), '12.3 MW');
  assert.equal(qty(undefined, 'MW'), DASH);
  assert.equal(pct(0.1234), '12.3 %');
  assert.equal(pct(0.5, 0), '50 %');
  assert.equal(signed(1.5), '+1.50');
  assert.equal(signed(-1.5), '−1.50');
  assert.equal(signed(0), '0');
  assert.equal(money(1.5e6), '1.50 M$');
  assert.equal(money(31700), '31.7 k$');
  assert.equal(money(950), '950 $');
  assert.equal(money(2e6, true), '2.00 M$/y');
  assert.equal(sci(-0.000123, 2), '−1.2×10⁻⁴');
  assert.equal(humanize('theoretical_feed_stage'), 'Theoretical feed stage');
});

test('delta: sign, relative change and tone by preferred direction', () => {
  const d = delta(110, 100, 'up');
  assert.equal(d.sign, 1); close(d.abs, 10); close(d.rel, 0.1); assert.equal(d.tone, 'good');
  assert.equal(delta(110, 100, 'down').tone, 'bad');
  assert.equal(delta(110, 100, null).tone, 'neutral');
  assert.equal(delta(100, 100, 'up').sign, 0);
  assert.equal(delta(100.00001, 100, 'up').sign, 0);   // below 0.05 %: no change
  assert.equal(delta(null, 1), null);
  assert.equal(delta(1, 0).rel, null);
});

// ------------------------------------------------------------ SI units
test('toSI converts every US-customary design unit BioSTEAM writes', () => {
  close(toSI(10, 'ft').value, 3.048); assert.equal(toSI(10, 'ft').units, 'm');
  close(toSI(1, 'in').value, 25.4); assert.equal(toSI(1, 'in').units, 'mm');
  close(toSI(100, 'ft^2').value, 9.290304);
  close(toSI(1000, 'lb').value, 453.59237);
  close(toSI(1, 'hp').value, 0.745699872);
  close(toSI(1, 'gpm').value, 0.227124707);
  close(toSI(14.5037738, 'psi').value, 1.0, 1e-6);
  close(toSI(3.6e6, 'kJ/hr').value, 1); assert.equal(toSI(3.6e6, 'kJ/hr').units, 'MW');
  close(toSI(3.6e6 / 1.05505585262, 'BTU/hr').value, 1, 1e-9);
  assert.equal(toSI(5, 'm3').converted, false);
  assert.equal(toSI(5, 'm3').units, 'm³');
  assert.equal(toSI(2, 'Ratio').units, '');
  assert.equal(toSI('Centrifugal', '').value, 'Centrifugal');
  assert.ok(toSI(10, 'ft').converted);
  assert.match(toSI(27.28, 'ft').original, /27\.3\s+ft/);
  // every units string in the data is known or dimensionless
  const seen = new Set();
  for (const sc of Object.values(raw.scenarios)) for (const u of Object.values(sc.units)) for (const p of Object.values(u.design ?? {})) if (Array.isArray(p)) seen.add(p[1]);
  const unknown = [...seen].filter((u) => u && !['m', 'K', 'kW'].includes(u) && toSI(1, u).units === u && !/^[a-zA-Z]+$/.test(u) === false && !['m', 'K', 'kW'].includes(toSI(1, u).units));
  assert.deepEqual(unknown, [], `design units without an SI rule: ${unknown}`);
});

// ------------------------------------------------------------------ CSV
test('toDelimited quotes per RFC 4180 and keeps full precision', () => {
  const rows = [{ a: 'x,y', b: 1.23456789, c: 'say "hi"' }, { a: 'line\nbreak', b: null, c: '' }];
  const cols = [{ key: 'a', label: 'A' }, { key: 'b', label: 'B (kg/h)' }, { key: 'c', label: 'C', get: (r) => r.c }];
  const csv = toDelimited(rows, cols, ',');
  assert.equal(csv, 'A,B (kg/h),C\r\n"x,y",1.23456789,"say ""hi"""\r\n"line\nbreak",,');
  const tsv = toDelimited(rows, cols, '\t');
  assert.equal(tsv.split('\r\n')[1], 'x,y\t1.23456789\t"say ""hi"""');
});

test('stream table rows and columns export the whole scenario', () => {
  for (const id of ids) {
    const rows = streamTableRows(raw, id);
    assert.equal(rows.length, raw.streams.length);
    const r = rows.find((x) => x.id === 'corn');
    close(r.F_mass, raw.scenarios[id].streams.corn.F_mass);
    close(r.T_C, raw.scenarios[id].streams.corn.T - 273.15);
  }
  const { base, comps } = streamColumns(raw);
  assert.equal(comps.length, raw.chemicals.length);
  const csv = toDelimited(streamTableRows(raw, ids[0]), [...base, comps[0]].map((c) => ({ label: c.label, get: c.get })));
  assert.equal(csv.split('\r\n').length, raw.streams.length + 1);
});

test('compareValues sorts numbers, nulls last, strings naturally', () => {
  assert.deepEqual([3, null, 1, 2].sort((a, b) => compareValues(a, b, 1)), [1, 2, 3, null]);
  assert.deepEqual([3, null, 1, 2].sort((a, b) => compareValues(a, b, -1)), [3, 2, 1, null]);
  assert.deepEqual(['s10', 's2', 's1'].sort((a, b) => compareValues(a, b, 1)), ['s1', 's2', 's10']);
});

// -------------------------------------------------------------- balances
test('unitBalance closes on conserving units and sums component flows', () => {
  for (const id of ids) {
    const b = unitBalance(raw, 'P406', id);
    assert.ok(b.in > 0);
    close(b.closure, 1, 1e-4);
    assert.equal(closureTone(b.closure), 'good');
    const sumIn = b.byComp.reduce((s, c) => s + c.in, 0);
    close(sumIn, b.in, 1e-3);
    // agrees with the exporter's F_mass_in / F_mass_out
    const st = raw.scenarios[id].units.D201;
    const d = unitBalance(raw, 'D201', id);
    if (st.F_mass_in) close(d.in, st.F_mass_in, 1e-4);
  }
  // the fermentor does not conserve mass by construction: the exporter lists it
  const sc = raw.scenarios[ids[0]];
  const v = unitBalance(raw, 'V406', ids[0]);
  close(v.diff, sc.mass_balance.unit_residuals.V406, 1e-3);
  assert.equal(closureTone(1.0005), 'good');
  assert.equal(closureTone(0.995), 'warn');
  assert.equal(closureTone(0.9), 'bad');
  assert.equal(closureTone(null), 'neutral');
});

test('unitEnergy groups heat utilities and reproduces the booked net duty', () => {
  for (const id of ids) {
    const e = unitEnergy(raw, 'D201', id);
    const st = raw.scenarios[id].units.D201;
    close(e.net, st.duty, 1e-6);
    close(e.heating + e.cooling, st.heat_utilities.reduce((s, h) => s + h.duty, 0), 1e-6);
    for (const a of e.agents) assert.ok(['heating', 'cooling', null].includes(a.kind));
  }
  const v = unitEnergy(raw, 'V406', ids[0]);
  assert.equal(v.countedTwice, true);
  assert.equal(v.agents.length, 1);
  assert.equal(v.agents[0].n, 2);
});

test('plantMetrics: ratios computed from the data, boundary balance as exported', () => {
  for (const id of ids) {
    const m = plantMetrics(raw, id);
    const sc = raw.scenarios[id];
    assert.equal(m.feedstock.id, 'corn');
    close(m.ethanolPerFeed, sc.streams.ethanol.comp.Ethanol / sc.streams.corn.F_mass, 1e-9);
    assert.ok(m.ethanolPerFeed >= 0 && m.alcoholPerFeed > 0.05 && m.alcoholPerFeed < 0.6);
    assert.ok(m.alcoholPerFeed >= m.ethanolPerFeed);
    assert.ok(m.waterPerAlcohol > 0);
    assert.ok(m.heatingPerAlcohol > 0);
    assert.ok(m.feedstockCostShare > 0 && m.feedstockCostShare < 1);
    close(m.feedstockCostShare, (sc.streams.corn.cost * raw.meta.operating_hours) / sc.tea.AOC, 1e-9);
    assert.equal(m.massBalance, sc.mass_balance);
    assert.ok(m.products.some((p) => p.id === 'ethanol'));
    for (const w of m.waterIn) assert.ok(!raw.streams.find((s) => s.id === w.id).supplied_by);
  }
});

test('areaSummary uses tea.by_area and its share of the installed cost', () => {
  const id = ids[0];
  const s = areaSummary(raw, 'fermentation', id);
  const rec = raw.scenarios[id].tea.by_area.find((r) => r.area === 'fermentation');
  close(s.installed, rec.installed_cost);
  close(s.share, rec.installed_cost / raw.scenarios[id].tea.installed_equipment_cost);
  assert.equal(s.units.length, raw.areas.find((a) => a.id === 'fermentation').units.length);
});

// ---------------------------------------------------- KPIs and comparison
test('KPIs read every scenario and convert units', () => {
  for (const id of ids) {
    const sc = raw.scenarios[id];
    for (const k of KPIS) {
      const v = kpiValue(k, sc, raw.meta.operating_hours);
      assert.ok(v === null || Number.isFinite(v), `${k.id} in ${id}`);
      assert.ok(k.def && k.units && k.label);
    }
    close(kpiValue(KPIS.find((k) => k.id === 'irr'), sc), sc.tea.IRR * 100);
    close(kpiValue(KPIS.find((k) => k.id === 'tci'), sc), sc.tea.TCI / 1e6);
    close(kpiValue(KPIS.find((k) => k.id === 'ethanol'), sc, 7920), (sc.tea.production.ethanol * 7920) / 1e6);
  }
});

test('comparison columns cover every area and give numbers for every scenario', () => {
  const groups = compareGroups(raw);
  const areaCols = groups.find((g) => g.id === 'areas').cols;
  assert.equal(areaCols.length, raw.areas.length);
  for (const g of groups) {
    for (const c of g.cols) {
      const vals = ids.map((id) => c.get(raw.scenarios[id]));
      assert.ok(vals.some((v) => Number.isFinite(v)), `${g.id}.${c.id} has no value in any scenario`);
    }
  }
  const sumAreas = (id) => areaCols.reduce((s, c) => s + (c.get(raw.scenarios[id]) ?? 0), 0);
  for (const id of ids) {
    const t = raw.scenarios[id].tea;
    // V2: area columns alone add up to the installed equipment cost
    close(sumAreas(id), t.installed_equipment_cost / 1e6, 1e-4);
  }
});

test('extraRows labels and converts class-specific results to display units', () => {
  const rows = extraRows(raw.scenarios[ids[0]].units.D201.extra);
  const T = rows.find((r) => r.key === 'T_bottoms');
  close(T.value, raw.scenarios[ids[0]].units.D201.extra.T_bottoms - 273.15);
  assert.equal(T.units, '°C');
  const q = rows.find((r) => r.key === 'reboiler_duty');
  assert.equal(q.units, 'MW');
  assert.ok(!rows.some((r) => r.key === 'stages'));
  const comp = rows.find((r) => r.key === 'distillate_x_Ethanol');
  assert.equal(comp.label, 'Ethanol in distillate');
  assert.equal(comp.units, 'mol frac.');
  for (const id of ids) for (const u of Object.values(raw.scenarios[id].units)) for (const r of extraRows(u.extra)) assert.ok(r.label.length > 1);
});

// ---------------------------------------------------------------- charts
test('niceTicks covers the range with 1-2-2.5-5 steps', () => {
  const t = niceTicks(0, 97, 5);
  assert.deepEqual(t.ticks, [0, 20, 40, 60, 80, 100]);
  assert.equal(t.step, 20);
  const u = niceTicks(0.013, 0.47, 5);
  assert.ok(u.min <= 0.013 && u.max >= 0.47);
  assert.equal(u.step, 0.1);
  const n = niceTicks(-3.2, 7.9, 4);
  assert.ok(n.ticks.includes(0));
  assert.deepEqual(niceTicks(5, 5, 4).ticks.length > 1, true);
  for (const x of niceTicks(0.1, 0.7, 6).ticks) assert.equal(x, Number(x.toPrecision(12)));
  assert.deepEqual(niceTicks(NaN, 1).ticks, []);
});

test('logTicks gives decades, or 1-2-5 on short ranges', () => {
  assert.deepEqual(logTicks(0.5, 2000), [1, 10, 100, 1000]);
  assert.deepEqual(logTicks(1, 30), [1, 2, 5, 10, 20]);
  assert.deepEqual(logTicks(0, 10), []);
});

test('series and chemical colours resolve to design tokens', () => {
  assert.equal(seriesColor('ethanol'), 'var(--c-ethanol)');
  assert.equal(seriesColor('accent'), 'var(--accent)');
  assert.equal(seriesColor('#123456'), '#123456');
  assert.match(seriesColor(null, 1), /^var\(--c-/);
  assert.equal(chemColor('Water'), 'var(--c-water)');
  assert.equal(chemColor('Foo', 'solid'), 'var(--c-solids)');
});

test('firstSentence keeps abbreviations such as "S. cerevisiae"', () => {
  assert.equal(firstSentence('Wild-type S. cerevisiae strain. Second one.'), 'Wild-type S. cerevisiae strain.');
  assert.equal(firstSentence('No period'), 'No period');
  for (const id of ids) assert.ok(firstSentence(raw.scenarios[id].description).length > 10);
});

// ------------------------------------------------- heat, counted once (U1-U3)
test('unitEnergy: double-booked units lead with the design or counted-once duty', () => {
  for (const id of ['A', 'B', 'opt_PI_TRY_informed']) {
    const sc = raw.scenarios[id];
    const v = unitEnergy(raw, 'V406', id);
    assert.equal(v.countedTwice, true);
    assert.equal(v.headline.source, 'design');
    close(v.headline.duty, sc.units.V406.extra.reactor_duty);
    close(v.once.net, sc.units.V406.duty / 2);
    const k = unitEnergy(raw, 'K330', id);
    assert.equal(k.headline.source, 'once');
    close(k.headline.duty, sc.units.K330.duty / 2);
    // a column: heating (reboiler) and cooling (condenser) kept apart, nothing halved
    const d = unitEnergy(raw, 'D201', id);
    assert.equal(d.countedTwice, false);
    assert.ok(d.once.heating > 0 && d.once.cooling < 0);
    close(d.once.heating, d.heating);
  }
  // scenario A: the fermentors are cooled at 4.72 MW (not the booked 9.45 MW)
  close(unitEnergy(raw, 'V406', 'A').headline.duty / 3.6e6, -4.7228, 1e-4);
});

const PIN = { A: 18.5, B: 26.1, opt_PI_TRY_informed: 22.2 }; // MJ/kg alcohol contained, gross
test('process heating: jet-cooker steam included, double-booked duty counted once, basis gross', () => {
  const MW = 3.6e6;
  const expect = {};
  for (const id of ['A', 'B', 'opt_PI_TRY_informed']) {
    const sc = raw.scenarios[id];
    // independent: every heating-agent duty of a non-facility unit, halving flagged units
    const heating = new Set(raw.meta.utility_agents.filter((a) => a.kind === 'heating').map((a) => a.id));
    let util = 0;
    for (const u of raw.units.filter((x) => !x.facility)) {
      const us = sc.units[u.id];
      const d = (us.heat_utilities ?? []).filter((x) => heating.has(x.agent) && x.duty > 0).reduce((a, x) => a + x.duty, 0);
      util += us.extra?.heat_utilities_counted_twice ? d / 2 : d;
    }
    // jet cooker: stream "steam" into E313, condensate leaves with s18
    const steam = sc.streams.steam;
    // condensate at the outlet: the model's liquid-water enthalpy (ThermoSTEAM),
    // i.e. the steam-table basis of the jet-cooker exercise (792.9 kJ/kg at 210 °C) within 0.15 %
    const live = steam.H - steam.F_mass * waterLiquidH(sc.streams.s18.T);
    close(waterLiquidH(sc.streams.s18.T) / 792.9, 1, 2e-3);
    // V7: one basis, alcohol CONTAINED in the products (ethanol in the denatured product + isobutanol)
    const alcohol = (sc.streams.ethanol.comp.Ethanol ?? 0) + (sc.streams.isobutanol.comp?.Isobutanol ?? 0);
    expect[id] = (util + live) / alcohol / 1000;
    const h = processHeating(raw, id);
    close(h.steam, live, 1e-9);
    close(h.gross, util + live, 1e-9);
    close(h.net, util + live - sc.units.HXN1001.extra.heating_saved, 1e-9);
    const m = plantMetrics(raw, id);
    close(m.heatingPerAlcohol, expect[id], 1e-9);
    close(m.heatingNetPerAlcohol, (util + live - sc.units.HXN1001.extra.heating_saved) / alcohol / 1000, 1e-9);
    assert.ok(h.steam / MW > 25 && h.steam / MW < 35, `jet-cooker steam ${h.steam / MW} MW`);
  }
  // pinned values (MJ/kg alcohol contained, gross)
  close(Number(expect.A.toFixed(1)), PIN.A); close(Number(expect.B.toFixed(1)), PIN.B); close(Number(expect.opt_PI_TRY_informed.toFixed(1)), PIN.opt_PI_TRY_informed);
  // the V406 heating artifact is flagged in B, counted once
  const b = processHeating(raw, 'B').doubleBooked;
  assert.deepEqual(b.map((d) => d.unit), ['V406']);
  close(b[0].counted / MW, 3.0149, 1e-4);
  assert.deepEqual(processHeating(raw, 'A').doubleBooked, []);
});

test('Explore area meta: cost, or "idle in this scenario (not built)"', async () => {
  const { areaMeta } = await import('../src/ui/explore.js');
  const sc = raw.scenarios.A;
  const meta = (id) => { const a = raw.areas.find((x) => x.id === id); return areaMeta(a, sc.tea.by_area.find((r) => r.area === id)?.installed_cost, sc); };
  assert.equal(meta('isobutanol_purification'), '6 units · idle in this scenario (not built)');
  assert.match(meta('fermentation'), /^5 units · 14 M\$$/);
  assert.equal(meta('heat_exchanger_network'), '1 unit · 1.2 M$');
});

test('jargon: PI and TRY expanded where scenario names use them', async () => {
  const { jargonLine, jargonIn } = await import('../src/ui/format.js');
  assert.match(jargonLine('PI optimum · TRY-informed (flagship)'), /^PI = profitability index.*; TRY = titer, rate and yield$/);
  assert.deepEqual(jargonIn('Isobutanol titer optimum'), []);
  assert.deepEqual(jargonIn('PIPE'), []);
  const named = ids.filter((id) => /\bPI\b/.test(raw.scenarios[id].label));
  assert.ok(named.length >= 2);
  for (const id of named) assert.match(jargonLine(raw.scenarios[id].label), /profitability index/);
});

// ------------------------------------------------------------ fidelity (V1-V9)
test('V1: utility facilities never show consumer-sense heat rows', () => {
  for (const id of ['A', 'opt_PI_TRY_informed']) {
    for (const u of raw.units.filter((x) => x.facility)) {
      const rows = energySummaryRows(raw, u.id, id);
      for (const r of rows) {
        assert.ok(!/^(Heating|Cooling) duty/.test(r.label), `${id} ${u.id}: "${r.label}"`);
        assert.ok(r.duty >= 0);
      }
    }
    const lab = (u) => energySummaryRows(raw, u, id).map((r) => r.label);
    assert.deepEqual(lab('CT901'), ['Cooling water supplied']);
    assert.ok(lab('BT801').includes('Low-pressure steam produced'));
    assert.deepEqual(lab('HXN1001'), ['Heating utility saved', 'Cooling utility saved']);
    assert.ok(lab('CWP901').includes('Chilled water supplied'));
    const hx = energySummaryRows(raw, 'HXN1001', id);
    close(hx[0].duty, raw.scenarios[id].units.HXN1001.extra.heating_saved);
    close(hx[1].duty, raw.scenarios[id].units.HXN1001.extra.cooling_saved);
    // a process column keeps heating (reboiler) and cooling (condenser)
    assert.deepEqual(lab('D201'), ['Heating duty', 'Cooling duty']);
  }
  const ct = energySummaryRows(raw, 'CT901', 'A')[0];
  close(ct.duty / 3.6e6, 93.4889, 1e-5);
});

test('V2: area totals are complete and cover their units', () => {
  for (const id of ids) {
    const c = areaCosts(raw, id);
    const total = raw.scenarios[id].tea.installed_equipment_cost;
    close(c.areas.reduce((a, r) => a + r.installed, 0) + c.unassigned.reduce((a, g) => a + g.installed_cost, 0), total, 1e-5);
    assert.equal(c.unassigned.length, 0, `${id}: unassigned cost groups`);
    for (const r of c.areas) {
      const area = raw.areas.find((a) => a.id === r.area);
      for (const u of area.units) {
        const uc = raw.scenarios[id].units[u]?.installed_cost ?? 0;
        assert.ok(r.installed >= uc * (1 - 1e-5), // within the data's 6-significant-figure rounding
          `${id} ${r.area} ${r.installed} < ${u} ${uc}`);
      }
    }
  }
  const b = areaCosts(raw, 'A').areas.find((r) => r.area === 'boiler');
  close(b.installed, raw.scenarios.A.units.BT801.installed_cost + raw.scenarios.A.units[raw.areas.find((a) => a.id === 'boiler').units.find((u) => u !== 'BT801')].installed_cost, 1e-4);
  assert.deepEqual(b.groups.map((g) => g.group), ['turbogenerator']);
});

test('V3: utilities by area count double-booked duties once', () => {
  const MW = 3.6e6;
  const a = areaUtilities(raw, 'A').find((r) => r.area === 'fermentation');
  close(a.cooling, a.booked.cooling - (raw.scenarios.A.units.V406.heat_utilities.reduce((s, h) => s + Math.abs(h.duty), 0) / 2)
    - (raw.scenarios.A.units.K330.heat_utilities.reduce((s, h) => s + Math.abs(h.duty), 0) / 2), 1e-9);
  assert.ok(a.cooling / MW > 5 && a.cooling / MW < 5.3, `${a.cooling / MW}`);
  const t = areaUtilities(raw, 'opt_PI_TRY_informed').find((r) => r.area === 'fermentation');
  close(t.heating / MW, 2.934, 1e-3);
});

test('V5: flow x displayed price = revenue / cost for every priced stream', () => {
  const hours = raw.meta.operating_hours;
  for (const id of ids) {
    const sc = raw.scenarios[id];
    for (const c of sc.tea.cost_breakdown.filter((x) => x.stream && (x.kind === 'sales' || x.kind === 'material'))) {
      const b = priceBasis(raw, id, c.stream);
      const st = sc.streams[c.stream];
      if (!b || !(st.F_mass > 0)) continue;
      close(st.F_mass * b.stream * hours, c.cost_per_year, 2e-3);
    }
  }
  const e = priceBasis(raw, 'A', 'ethanol');
  assert.equal(e.sameBasis, false);
  assert.equal(e.chem, 'Ethanol');
  close(e.market, raw.scenarios.A.tea.prices.ethanol);
  assert.match(e.text, /^0\.794 \$\/kg of product \(= 0\.835 \$\/kg of ethanol contained\)$/);
});

test('nits: extras render as plain values; net electricity noise is zero; mole basis skips pseudo-components', async () => {
  const { cleanZero } = await import('../src/ui/format.js');
  const { compositionRows } = await import('../src/ui/metrics.js');
  for (const id of ids) for (const u of Object.values(raw.scenarios[id].units)) for (const r of extraRows(u.extra)) {
    const ok = (v) => v == null || typeof v === 'number' || typeof v === 'string' || typeof v === 'boolean';
    assert.ok(Array.isArray(r.value) ? r.value.every(ok) : ok(r.value), `${r.key} is structured`);
  }
  const e = raw.scenarios.A.tea.electricity;
  assert.equal(cleanZero(e.net, Math.max(e.consumed, e.produced)), 0);
  assert.equal(cleanZero(12.5, 1000), 12.5);
  // the beer: Ash (MW = 1) has no mole fraction; the rest sum to 1
  const beer = Object.entries(raw.scenarios.A.streams).find(([, x]) => (x.comp?.Ash ?? 0) > 0 && (x.comp?.Ethanol ?? 0) > 0)[1];
  const { rows, pseudo } = compositionRows(raw.chemicals, beer);
  assert.deepEqual(pseudo, ['Ash']);
  assert.equal(rows.find((r) => r.id === 'Ash').mol, null);
  close(rows.reduce((a, r) => a + (r.mol ?? 0), 0), 1, 1e-9);
});

test('lowerName keeps acronyms; unitTag disambiguates shared labels', async () => {
  const { lowerName } = await import('../src/ui/format.js');
  const { unitTag } = await import('../src/ui/metrics.js');
  assert.equal(lowerName('DDGS'), 'DDGS');
  assert.equal(lowerName('Corn oil'), 'corn oil');
  assert.equal(lowerName('Fuel ethanol (denatured)'), 'fuel ethanol (denatured)');
  assert.equal(unitTag(raw, 'MX6_2'), 'MX6_2');
  assert.equal(unitTag(raw, 'D201'), 'D201');
  const tags = raw.units.map((u) => unitTag(raw, u.id));
  assert.equal(new Set(tags).size, tags.length);
});

test('phase oddities: liquid water above its boiling point is flagged', async () => {
  const { phaseOddity, waterTsatC } = await import('../src/ui/metrics.js');
  close(waterTsatC(101325), 100, 2e-3);
  assert.ok(Math.abs(waterTsatC(15.55e5) - 200) < 2);
  const A = raw.scenarios.A.streams;
  assert.match(phaseOddity(A.s87) ?? '', /As reported by the simulation/);
  assert.match(phaseOddity(A.s18) ?? '', /As reported by the simulation/);
  assert.equal(phaseOddity(A.corn), null);
  const flagged = Object.entries(A).filter(([, x]) => phaseOddity(x)).map(([k]) => k);
  assert.ok(flagged.length < 15, `flagged ${flagged}`);
});

// ------------------------------------------------- batch 4 (robustness)
test('W1: no trace-product price is a number anywhere; narratives name the main product', async () => {
  const M = await import('../src/ui/metrics.js');
  const hours = raw.meta.operating_hours;
  const priceCols = compareGroups(raw).flatMap((g) => g.cols).filter((c) => c.product);
  assert.deepEqual(priceCols.map((c) => c.id).sort(), ['mesp', 'mpsp_etoh', 'mpsp_ibo']);
  const priceKpis = KPIS.filter((k) => k.product);
  assert.deepEqual(priceKpis.map((k) => k.id).sort(), ['mesp', 'mpsp_etoh', 'mpsp_ibo']);
  const ec = await import('../src/ui/economics.js').catch(() => null); // DOM-free import
  const inds = ec ? ec.INDICATORS.filter((i) => i.product) : [];
  let traceSeen = 0;
  for (const id of ids) {
    const sc = data.scenario(id);
    const trace = M.traceProducts(sc);
    for (const p of trace) {
      traceSeen++;
      assert.equal(M.mpspOf(sc, p), null, `${id} ${p}`);
      assert.match(M.priceNA(sc, p), sc.tea.production[p] > 0 ? /trace product here; its selling price is not meaningful/ : /No \w+ is made/);
      for (const c of [...priceCols, ...priceKpis].filter((x) => x.product === p)) {
        assert.equal(c.get(sc), null, `${id} ${c.id}`);
        if (c.filters || c.scale) assert.equal(kpiValue(c, sc, hours), null);
      }
      for (const i of inds.filter((x) => x.product === p)) assert.equal(i.get(sc.tea, sc), null, `${id} ${i.id}`);
    }
    const main = M.mainProduct(sc);
    assert.ok(!trace.includes(main), `${id}: main product ${main} is a trace product`);
    assert.ok(Number.isFinite(M.mpspOf(sc, main)), `${id}: main MPSP`);
    const story = M.marketStory(sc);
    const text = story.map(([a, b]) => `${a} ${b}`).join(' ');
    assert.match(story[0][1], new RegExp(`^${main[0].toUpperCase()}${main.slice(1)} sells at`), id);
    for (const p of trace) {
      const v = sc.tea.MPSP?.[p];
      if (Number.isFinite(v)) assert.ok(!text.includes(num(v, '0.3f')), `${id}: ${p} MPSP quoted`);
    }
    assert.ok(!/—|\bnull\b|undefined|NaN/.test(text), `${id}: ${text}`);
    if (!Number.isFinite(sc.tea.IRR)) assert.match(text, /no positive rate of return exists at market prices/);
  }
  assert.equal(traceSeen, 8, 'trace products in the data');
  assert.equal(inds.length, 3, 'economics indicators importable without a DOM');
  assert.equal(M.mainProduct(data.scenario('opt_IBO_yield')), 'isobutanol');
  assert.match(M.marketStory(data.scenario('opt_IBO_yield'))[0][1], /needs 1\.853 \$\/kg/);
});

test('W2: every extra shown in the inspector has an explicit label (no raw keys)', () => {
  const auto = new Set();
  for (const id of ids) {
    for (const [uid, st] of Object.entries(raw.scenarios[id].units)) {
      for (const r of extraRows(st.extra)) if (r.auto) auto.add(`${uid}.${r.key}`);
    }
  }
  assert.deepEqual([...auto], []);
  const d = extraRows(raw.scenarios.B.units.D201.extra);
  assert.ok(d.some((r) => r.label === 'McCabe–Thiele construction valid'));
  assert.ok(!d.some((r) => r.key === 'mccabe_thiele_reason'));
});

// ------------------------------------------------- round 2 follow-ups
test('N1: liquid-water enthalpy matches the model (ThermoSTEAM) and the exercise basis', () => {
  // liquid pure-water streams of the export: H/m against the fit
  const S = raw.scenarios.A.streams;
  let n = 0;
  for (const x of Object.values(S)) {
    if (!(x.F_mass > 0) || x.phase !== 'l' || (x.comp?.Water ?? 0) / x.F_mass < 0.9999 || !Number.isFinite(x.H) || x.T < 300) continue;
    assert.ok(Math.abs(x.H / x.F_mass - waterLiquidH(x.T)) < 0.25, `${x.T} K: ${x.H / x.F_mass} vs ${waterLiquidH(x.T)}`);
    n++;
  }
  assert.ok(n >= 5);
  close(waterLiquidH(483.15), 791.8, 2e-4); // ThermoSTEAM at 210 °C; steam tables 792.9
  close(waterLiquidH(298.15) + 1, 1);
});

test('N6: unit model notes reach the streams they explain; shared unit labels are unique', async () => {
  const { streamModelNotes, unitTag } = await import('../src/ui/metrics.js');
  const units = (id) => streamModelNotes(raw, id, 'A').map((n) => n.unit);
  assert.deepEqual(units('dryer_air'), ['D610']);
  assert.deepEqual(units('s87'), ['M201']);
  assert.ok(units('pressurized_air').includes('K330'));
  assert.deepEqual(units('corn'), []);
  for (const n of streamModelNotes(raw, 'dryer_air', 'A')) assert.ok(!/\{\{|—/.test(n.text), n.text);
  const tags = raw.units.map((u) => unitTag(raw, u.id));
  assert.equal(new Set(tags).size, tags.length, 'unit tags are unique');
  assert.equal(unitTag(raw, 'MX6_2'), 'MX6_2');
});
