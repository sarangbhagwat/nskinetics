// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Economics workspace: indicators, what sets the price, capital by area,
// operating cost, revenue, utilities by area and the TEA sensitivity.
import { h, icon, nextId } from './dom.js';
import { section, pill, deltaEl } from './widgets.js';
import { num, pct, delta, conv, DASH, cleanZero } from './format.js';
import { barChart, lineChart } from './charts.js';
import { plantMetrics, areaCosts, areaUtilities, priceBasis, mpspOf, mespOf, priceNA, mainProduct, marketStory, NO_IRR } from './metrics.js';

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);
const M = (x) => (isNum(x) ? x / 1e6 : null);
/** M$ values for bars: 2 decimals from 1, 2 significant figures below, "< 0.001" for crumbs. */
/** Net electricity without float noise (consumed and produced cancel). */
const netKW = (e) => cleanZero(e.net, Math.max(Math.abs(e.consumed ?? 0), Math.abs(e.produced ?? 0)));
const fmtM = (v) => (!isNum(v) ? '—' : Math.abs(v) < 5e-7 ? '0' : Math.abs(v) < 1e-3 ? '< 0.001' : num(v, Math.abs(v) >= 1 ? '2f' : 'sig2'));

/** Indicator definitions: value getter returns the displayed number. */
export const INDICATORS = [
  { id: 'MPSP_e', label: 'MPSP, ethanol', units: '$/kg', spec: '0.3f', better: 'down', product: 'ethanol', get: (t, sc) => mpspOf(sc, 'ethanol'),
    def: 'Selling price of ethanol, per kg of ethanol contained in the denatured product, that makes the IRR exactly 15 %, other products at market price.' },
  { id: 'MPSP_i', label: 'MPSP, isobutanol', units: '$/kg', spec: '0.3f', better: 'down', product: 'isobutanol', get: (t, sc) => mpspOf(sc, 'isobutanol'),
    def: 'Same for isobutanol (per kg of isobutanol contained), with ethanol at its market price.' },
  { id: 'MESP', label: 'MESP', units: '$/GGE', spec: '0.2f', better: 'down', product: 'ethanol', get: (t, sc) => mespOf(sc),
    def: 'Ethanol MPSP per gallon of gasoline equivalent: same energy as a gallon of gasoline.' },
  { id: 'IRR', label: 'IRR', units: '%', spec: '1f', better: 'up', get: (t) => (isNum(t.IRR) ? t.IRR * 100 : null),
    def: 'Discount rate at which the project\'s net present value is zero, at market prices.' },
  { id: 'NPV', label: 'NPV', units: 'M$', spec: '1f', better: 'up', get: (t) => M(t.NPV),
    def: 'Present value of all cash flows at the 15 % hurdle rate. Positive: the plant beats the hurdle.' },
  { id: 'TCI', label: 'TCI', units: 'M$', spec: '1f', better: 'down', get: (t) => M(t.TCI),
    def: 'Total capital investment: fixed capital plus working capital.' },
  { id: 'FCI', label: 'FCI', units: 'M$', spec: '1f', better: 'down', get: (t) => M(t.FCI),
    def: 'Fixed capital investment: the installed plant itself.' },
  { id: 'WC', label: 'Working capital', units: 'M$', spec: '1f', better: 'down', get: (t) => M(t.working_capital),
    def: 'Cash tied up in stock and receivables; recovered at the end of the project.' },
  { id: 'AOC', label: 'AOC', units: 'M$/y', spec: '1f', better: 'down', get: (t) => M(t.AOC),
    def: 'Annual operating cost: VOC plus FOC.' },
  { id: 'VOC', label: 'VOC', units: 'M$/y', spec: '1f', better: 'down', get: (t) => M(t.VOC),
    def: 'Variable operating cost: materials and utilities, scaling with output.' },
  { id: 'FOC', label: 'FOC', units: 'M$/y', spec: '1f', better: 'down', get: (t) => M(t.FOC),
    def: 'Fixed operating cost: labour, maintenance, tax, insurance, administration.' },
  { id: 'sales', label: 'Sales', units: 'M$/y', spec: '1f', better: 'up', get: (t) => M(t.sales),
    def: 'Revenue from every product at market prices.' },
];

export function mountEconomics(el, ctx, ui) {
  const { bus, state, setState, data } = ctx;
  const hours = data.meta.operating_hours;
  const root = h('div', { class: 'tw-ws__pad tw-econ' });
  el.appendChild(root);
  let highlighted = null;
  let capChart = null;

  function clearHighlight() {
    if (highlighted) { bus.emit('scene:highlight', { units: [], streams: [] }); highlighted = null; }
  }
  bus.on('state:selection', ({ value }) => {
    if (highlighted && !(value?.type === 'area' && value.id === highlighted)) clearHighlight();
    capChart?.select(value?.type === 'area' ? value.id : null);
  });

  function render() {
    const sc = data.scenario();
    const t = sc.tea ?? {};
    const cid = state.compareScenario && state.compareScenario !== state.scenario ? state.compareScenario : null;
    const ref = cid ? data.scenario(cid).tea : null;
    root.replaceChildren(h('p', { class: 'tw-ws__lead' }, h('span', { class: 'tw-muted', text: 'Scenario ' }), h('strong', { text: sc.label }),
      cid ? h('span', { class: 'tw-muted', text: ` · Δ vs ${data.scenario(cid).label}` }) : null,
      h('span', { class: 'tw-muted', text: ` · ${data.meta.price_year ?? ''} dollars, ${num(hours, '0f')} h/y` })));

    // indicators
    const grid = h('dl', { class: 'tw-indicators' });
    for (const ind of INDICATORS) {
      const v = ind.get(t, sc);
      if (v == null && ind.product) {
        grid.appendChild(h('div', { class: 'tw-ind is-empty' }, h('dt', { text: ind.label }), h('dd', {}, h('span', { class: 'tw-ind__num', text: 'n/a' }), h('span', { class: 'tw-ind__def', text: priceNA(sc, ind.product) ?? '' }))));
        continue;
      }
      if (v == null && ind.id === 'IRR') {
        grid.appendChild(h('div', { class: 'tw-ind is-empty' }, h('dt', { text: ind.label }), h('dd', {}, h('span', { class: 'tw-ind__num', text: 'none' }), h('span', { class: 'tw-ind__def', text: `In this scenario ${NO_IRR}: the cash flows never break even at any discount rate.` }))));
        continue;
      }
      const d = ref ? delta(v, ind.get(ref, data.scenario(cid)), ind.better) : null;
      grid.appendChild(h('div', { class: 'tw-ind' },
        h('dt', { text: ind.label }),
        h('dd', {},
          h('span', { class: 'tw-ind__val' }, h('span', { class: 'tw-ind__num', text: num(v, ind.spec) }), h('span', { class: 'tw-ind__units', text: ind.units })),
          ref ? deltaEl(d, (x) => num(x, ind.spec), { relative: false }) : null,
          h('span', { class: 'tw-ind__def', text: ind.def }))));
    }
    root.appendChild(section('Key indicators', grid, { id: 'ind' }));
    root.appendChild(section('What sets the price', priceStory(sc), { id: 'story' }));
    root.appendChild(section('Installed cost by area', capitalByArea(sc), { id: 'capital' }));
    root.appendChild(section('Annual operating cost', operatingCost(sc), { id: 'aoc' }));
    root.appendChild(section('Revenue by product', revenue(sc), { id: 'revenue' }));
    root.appendChild(section('Utilities by area', utilities(sc), { id: 'utilities', open: false }));
    root.appendChild(section('Sensitivity', sensitivity(sc), { id: 'sens' }));
  }

  // --------------------------------------------------------- price story
  function priceStory(sc) {
    const t = sc.tea;
    const m = plantMetrics(data.raw, sc.id);
    const cb = t.cost_breakdown ?? [];
    const sumKind = (k) => cb.filter((c) => c.kind === k).reduce((a, c) => a + c.cost_per_year, 0);
    const mat = sumKind('material'); const util = sumKind('utility'); const fixed = sumKind('fixed');
    const aoc = t.AOC || mat + util + fixed;
    const top = cb.filter((c) => c.kind !== 'sales').sort((a, b) => b.cost_per_year - a.cost_per_year)[0];
    const sales = cb.filter((c) => c.kind === 'sales').sort((a, b) => b.cost_per_year - a.cost_per_year);
    const productIds = new Set(['ethanol', 'isobutanol']);
    const coproducts = sales.filter((s) => !productIds.has(s.stream));
    const coRevenue = coproducts.reduce((a, c) => a + c.cost_per_year, 0);
    const kgAlcohol = m.alcohol * hours;
    const biggestArea = [...areaCosts(data.raw, sc.id).areas].map((r) => ({ area: r.area, installed_cost: r.installed })).sort((a, b) => b.installed_cost - a.installed_cost)[0];
    const areaName = biggestArea ? data.area(biggestArea.area)?.name ?? biggestArea.area : null;
    const capitalPerYear = (t.annual_depreciation ?? 0);
    const items = [];
    if (top && aoc) items.push(['Feedstock dominates', `${top.item} costs ${num(M(top.cost_per_year), '1f')} M$/y: ${pct(top.cost_per_year / aoc, 0)} of the annual operating cost of ${num(M(aoc), '1f')} M$/y. A 10 % change in its price moves the operating cost by ${pct((0.1 * top.cost_per_year) / aoc, 1)}.`]);
    if (aoc) {
      const bought = m.heat.liveSteam.filter((l) => l.cost > 0);
      const boughtCost = bought.reduce((a, l) => a + l.cost * hours, 0);
      const steamNote = bought.length
        ? ` The jet cooker's high-pressure steam is the exception: it is bought (${num(M(boughtCost), '1f')} M$/y, under materials).`
        : '';
      items.push(['Operating cost split', `Materials ${pct(mat / aoc, 0)}, utilities ${pct(util / aoc, 0)} (bought natural gas and ash disposal), fixed costs ${pct(fixed / aoc, 0)}. Process steam comes from the on-site boiler, power from its turbogenerator and cooling from the cooling tower and chiller, so they cost only the natural gas they burn.${steamNote}`]);
    }
    if (coRevenue && aoc) items.push(['Co-products pay part of the bill', `${coproducts.map((c) => c.item).join(' and ')} earn ${num(M(coRevenue), '1f')} M$/y, offsetting ${pct(coRevenue / aoc, 0)} of the operating cost.`]);
    if (kgAlcohol > 0 && aoc) items.push(['Cost per kg of alcohol', `Operating cost ÷ alcohol contained in the products = ${num(aoc / kgAlcohol, '0.3f')} $/kg before co-product credits, ${num((aoc - coRevenue) / kgAlcohol, '0.3f')} $/kg after them.`]);
    if (biggestArea && t.installed_equipment_cost) items.push(['Capital', `${num(M(t.TCI), '0f')} M$ of capital must earn 15 % per year. ${areaName} is the most expensive area (${pct(biggestArea.installed_cost / t.installed_equipment_cost, 0)} of installed equipment).${capitalPerYear ? ` Depreciation alone is ${num(M(capitalPerYear), '1f')} M$/y.` : ''}`]);
    items.push(...marketStory(sc));
    return h('ul', { class: 'tw-story' }, ...items.map(([title, text]) => h('li', {}, h('strong', { text: title }), h('span', { text }))));
  }

  // ------------------------------------------------------ capital by area
  function capitalByArea(sc) {
    const t = sc.tea;
    const ac = areaCosts(data.raw, sc.id);
    const areaRows = ac.areas.filter((r) => r.installed > 0).sort((a, b) => b.installed - a.installed);
    const rows = [];
    for (const r of areaRows) {
      rows.push({ id: r.area, label: data.area(r.area)?.name ?? r.area, code: data.area(r.area)?.code, value: r.installed / 1e6 });
      // "of which": a unit-less cost group the area carries (the turbogenerator in 800)
      for (const g of r.groups) rows.push({ id: `group:${g.group}`, area: r.area, label: `of which ${g.group}`, value: g.installed / 1e6, sub: true,
        title: `BioSTEAM books this share of the area's equipment in a separate "${g.group}" cost group; it is counted in the area total above.` });
    }
    for (const g of ac.unassigned) rows.push({ id: `group:${g.group}`, label: `${g.group[0].toUpperCase()}${g.group.slice(1)} (no area)`, value: g.installed_cost / 1e6, group: true });
    const host = h('div');
    const sel = state.selection?.type === 'area' ? state.selection.id : null;
    capChart = barChart(host, {
      bars: rows.map((r) => ({ id: r.id, label: r.label, note: r.code ? ` ${r.code}` : '', value: r.value, sub: !!r.sub, area: r.area,
        title: r.title ?? (r.group ? 'A cost group without units of its own' : `Highlight and inspect ${r.label}`) })),
      units: 'M$', format: (v) => num(v, v >= 10 ? '1f' : '2f'), selected: sel,
      onClick: (b) => {
        const areaId = b.area ?? (b.id.startsWith('group:') ? null : b.id);
        if (!areaId) { ui.toast('This cost group has no units of its own to show.', 'info'); return; }
        const area = data.area(areaId);
        ui.select({ type: 'area', id: areaId });
        bus.emit('scene:highlight', { units: area.units, streams: [] });
        highlighted = areaId;
      },
      ariaLabel: `Installed cost by area in M$: ${rows.map((r) => `${r.label} ${num(r.value, '1f')}`).join(', ')}.`,
    });
    return h('div', {}, host,
      h('p', { class: 'tw-note', text: `Total installed equipment cost ${num(M(t.installed_equipment_cost), '1f')} M$. Click a bar to highlight that area in 3D and inspect it.` }));
  }

  // ----------------------------------------------------- operating cost
  function operatingCost(sc) {
    const t = sc.tea;
    const cb = (t.cost_breakdown ?? []).filter((c) => c.kind !== 'sales');
    const kinds = [['material', 'Materials', 'glucose'], ['utility', 'Utilities', 'oxygen'], ['fixed', 'Fixed', 'gas']];
    const totals = kinds.map(([k]) => cb.filter((c) => c.kind === k).reduce((a, c) => a + c.cost_per_year, 0) / 1e6);
    const stackHost = h('div');
    barChart(stackHost, { bars: [{ id: 'aoc', label: 'AOC', values: totals }], series: kinds.map(([, label, color]) => ({ id: label, label, color })), stacked: true, units: 'M$/y', format: (v) => num(v, '1f') });
    const itemsHost = h('div');
    const items = [...cb].sort((a, b) => b.cost_per_year - a.cost_per_year);
    const colorOf = Object.fromEntries(kinds.map(([k, , c]) => [k, c]));
    const TOP = 8;
    let showAll = false;
    const more = h('button', { type: 'button', class: 'tw-btn tw-btn--ghost tw-btn--sm' });
    const itemsChart = barChart(itemsHost, { bars: [], units: 'M$/y', format: fmtM,
      onClick: (b) => { if (b.stream) ui.select({ type: 'stream', id: b.stream }); else ui.toast(`${b.label} is a fixed cost; no stream carries it.`, 'info'); } });
    const drawItems = () => {
      const list = showAll ? items : items.slice(0, TOP);
      itemsChart.update({ bars: list.map((c) => ({ id: c.stream ?? c.item, label: c.item, value: c.cost_per_year / 1e6, color: colorOf[c.kind], title: c.stream ? 'Inspect this stream' : undefined, stream: c.stream })) });
      more.textContent = showAll ? `Show the top ${TOP}` : `Show all ${items.length} items`;
      more.setAttribute('aria-expanded', String(showAll));
    };
    more.addEventListener('click', () => { showAll = !showAll; drawItems(); });
    drawItems();
    return h('div', {}, stackHost, h('h4', { class: 'tw-subhead', text: 'By item (click one with a stream to inspect it)' }), itemsHost, items.length > TOP ? more : null,
      h('p', { class: 'tw-note', text: `Sum ${num(totals.reduce((a, b) => a + b, 0), '1f')} M$/y = AOC ${num(M(t.AOC), '1f')} M$/y.` }));
  }

  function revenue(sc) {
    const t = sc.tea;
    const sales = (t.cost_breakdown ?? []).filter((c) => c.kind === 'sales').sort((a, b) => b.cost_per_year - a.cost_per_year);
    const host = h('div');
    barChart(host, {
      bars: sales.map((c) => ({ id: c.stream ?? c.item, label: c.item, value: c.cost_per_year / 1e6, color: 'good', stream: c.stream,
        // the stream's own price, so flow x price = revenue; the market basis in the tooltip when it differs
        note: c.stream && priceBasis(data.raw, sc.id, c.stream) ? ` ${num(priceBasis(data.raw, sc.id, c.stream).stream, '0.3f')} $/kg` : '',
        title: c.stream && priceBasis(data.raw, sc.id, c.stream) ? `${c.item}: ${priceBasis(data.raw, sc.id, c.stream).text}. Inspect the stream.` : undefined })),
      units: 'M$/y', format: (v) => num(v, '1f'),
      onClick: (b) => b.stream && ui.select({ type: 'stream', id: b.stream }),
    });
    const basisNotes = sales.map((c) => (c.stream ? priceBasis(data.raw, sc.id, c.stream) : null)).map((b, i) => (b && !b.sameBasis ? `${sales[i].item}: ${b.text}.` : null)).filter(Boolean);
    return h('div', {}, host, h('p', { class: 'tw-note', text: `Total sales ${num(M(t.sales), '1f')} M$/y at market prices. Prices are per kg of the product stream, so flow × price = revenue.${basisNotes.length ? ` ${basisNotes.join(' ')}` : ''}` }));
  }

  function utilities(sc) {
    const t = sc.tea;
    // counted once: units BioSTEAM double-books (fermentors, air compressor) are halved
    const rows = areaUtilities(data.raw, sc.id).map((r) => ({ ...r, heating_duty: r.heating, cooling_duty: r.cooling, name: data.area(r.area)?.name ?? r.area }));
    const corrected = [...new Set(rows.flatMap((r) => r.corrected))];
    const maxH = Math.max(1, ...rows.map((r) => Math.abs(r.heating_duty)), ...rows.map((r) => Math.abs(r.cooling_duty)));
    const maxP = Math.max(1, ...rows.map((r) => Math.abs(r.power)));
    const bar = (v, max, cls) => h('span', { class: 'tw-inlinebar' }, h('span', { class: `tw-inlinebar__fill ${cls}`, style: { width: `${(Math.abs(v) / max) * 100}%` } }));
    const table = h('table', { class: 'tw-table tw-table--dense' },
      h('caption', { class: 'tw-sr', text: 'Utilities by area' }),
      h('thead', {}, h('tr', {}, h('th', { scope: 'col', text: 'Area' }),
        h('th', { scope: 'col', class: 'is-num' }, 'Heating', h('span', { class: 'tw-th__units', text: 'MW' })),
        h('th', { scope: 'col', class: 'is-num' }, 'Cooling', h('span', { class: 'tw-th__units', text: 'MW' })),
        h('th', { scope: 'col', class: 'is-num' }, 'Power', h('span', { class: 'tw-th__units', text: 'kW' })))),
      h('tbody', {}, ...rows.map((r) => h('tr', { class: 'is-clickable', tabindex: '0', on: { click: () => ui.select({ type: 'area', id: r.area }), keydown: (e) => { if (e.key === 'Enter') ui.select({ type: 'area', id: r.area }); } } },
        h('th', { scope: 'row', text: r.name }),
        h('td', { class: 'is-num' }, bar(r.heating_duty, maxH, r.heating_duty < 0 ? 'is-neg' : 'is-pos'), num(conv(r.heating_duty, 'MW'), 'sig2')),
        h('td', { class: 'is-num' }, bar(r.cooling_duty, maxH, 'is-neg'), num(conv(r.cooling_duty, 'MW'), 'sig2')),
        h('td', { class: 'is-num' }, bar(r.power, maxP, r.power < 0 ? 'is-good' : 'is-power'), num(r.power, 'sig3'))))));
    const e = t.electricity ?? {};
    return h('div', {}, h('div', { class: 'tw-tablewrap' }, table),
      h('p', { class: 'tw-note', text: `Heating and cooling utilities the process units use, from BioSTEAM's area totals, with ${corrected.length ? `the duties BioSTEAM books twice (${corrected.join(', ')}) counted once` : 'no double-booked duty to correct'}. The heat exchanger network row is negative: utility saved by heat integration. The boiler, cooling tower and chiller supply these utilities and show none here. Electricity: ${num(e.consumed)} kW consumed, ${num(e.produced)} kW produced on site, net ${num(netKW(e))} kW.` }));
  }

  // --------------------------------------------------------- sensitivity
  function sensitivity(sc) {
    const sens = (sc.tea?.sensitivity ?? []).filter((s) => Array.isArray(s.values) && s.values.length >= 2);
    if (!sens.length) {
      return h('div', { class: 'tw-callout tw-callout--idle' }, icon('info'),
        h('p', { text: 'Sensitivity not exported: this build of plant_data.json has no one-at-a-time TEA re-solves (tea.sensitivity is empty). When the exporter adds them, a tornado chart and a slider for each parameter appear here.' }));
    }
    // response: the main product's MPSP (a trace product's MPSP is meaningless)
    const main = mainProduct(sc);
    const key = sens.every((s) => Array.isArray(s[`MPSP_${main}`])) ? `MPSP_${main}` : 'MPSP_ethanol';
    const prod = key.slice(5);
    const Prod = prod[0].toUpperCase() + prod.slice(1);
    const base = mpspOf(sc, prod);
    const box = h('div', { class: 'tw-sens' });
    const tornadoHost = h('div');
    const flat = sens.filter((s) => !s[key].some(isNum));
    const bars = sens.filter((s) => s[key].some(isNum)).map((s) => {
      const ys = s[key].filter(isNum);
      return { id: s.parameter, label: s.label ?? s.parameter, low: Math.min(...ys), high: Math.max(...ys), note: ` ${num(Math.min(...s.values))}–${num(Math.max(...s.values))} ${s.units ?? ''}` };
    }).sort((a, b) => (b.high - b.low) - (a.high - a.low));
    barChart(tornadoHost, { bars, signed: true, baseline: base, units: '$/kg', format: (v) => num(v, '0.3f'),
      ariaLabel: `Tornado chart of ${prod} MPSP: ${bars.map((b) => `${b.label} ${num(b.low, '0.3f')} to ${num(b.high, '0.3f')} $/kg`).join('; ')}.` });
    box.append(h('h4', { class: 'tw-subhead', text: `${Prod} MPSP over each parameter's range` }), tornadoHost,
      flat.length ? h('p', { class: 'tw-note', text: `Not shown, no ${prod} MPSP was solved over ${flat.length === 1 ? 'its range' : 'their ranges'}: ${flat.map((s) => s.label ?? s.parameter).join(', ')}. The MPSP is itself a ${prod} price, so it does not depend on the ${prod} market price, nor on the price of a product the plant does not make.` }) : null);

    // one-parameter explorer
    const selId = nextId('tw-sp');
    const sel = h('select', { id: selId, class: 'tw-select' }, ...sens.map((s) => h('option', { value: s.parameter, text: s.label ?? s.parameter })));
    const slider = h('input', { type: 'range', class: 'tw-range', min: '0', step: '1', id: nextId('tw-rg') });
    const readout = h('output', { class: 'tw-readout', for: slider.id });
    const chartHost = h('div');
    let chart = null;
    function draw() {
      const s = sens.find((x) => x.parameter === sel.value) ?? sens[0];
      slider.max = String(s.values.length - 1);
      const i = Math.min(Number(slider.value) || 0, s.values.length - 1);
      const x = s.values[i];
      readout.replaceChildren(
        h('span', {}, h('span', { class: 'tw-muted', text: `${s.label ?? s.parameter} ` }), h('strong', { text: `${num(x)} ${s.units ?? ''}` })),
        h('span', {}, h('span', { class: 'tw-muted', text: `MPSP ${prod} ` }), h('strong', { text: `${num(s[key][i], '0.3f')} $/kg` })),
        Array.isArray(s.IRR) ? h('span', {}, h('span', { class: 'tw-muted', text: 'IRR ' }), h('strong', { text: isNum(s.IRR[i]) ? pct(s.IRR[i], 1) : 'none (no break-even rate)' })) : null);
      slider.setAttribute('aria-valuetext', `${num(x)} ${s.units ?? ''}, ${prod} MPSP ${num(s[key][i], '0.3f')} dollars per kg`);
      const opts = {
        series: [{ id: 'mpsp', label: `MPSP ${prod}`, color: prod, x: s.values, y: s[key] }],
        xLabel: s.label ?? s.parameter, xUnits: s.units, yLabel: `MPSP ${prod}`, yUnits: '$/kg', height: 200,
        markers: isNum(s.baseline) ? [{ x: s.baseline, label: 'baseline' }] : [],
        points: [{ x, y: s[key][i], color: 'accent' }],
        format: { y: (v) => num(v, '0.2f') }, legend: false,
      };
      if (chart) chart.update(opts); else chart = lineChart(chartHost, opts);
    }
    sel.addEventListener('change', () => { const s = sens.find((x) => x.parameter === sel.value); slider.value = String(Math.max(0, s.values.findIndex((v) => v === s.baseline))); draw(); });
    slider.addEventListener('input', draw);
    const s0 = sens[0];
    slider.value = String(Math.max(0, s0.values.findIndex((v) => v === s0.baseline)));
    box.append(h('h4', { class: 'tw-subhead', text: 'Move one parameter' }),
      h('div', { class: 'tw-sens__controls' }, h('label', { class: 'tw-fieldlabel', for: selId, text: 'Parameter' }), sel,
        h('label', { class: 'tw-sr', for: slider.id, text: 'Parameter value' }), slider), readout, chartHost);
    requestAnimationFrame(draw);
    return box;
  }

  bus.on('state:scenario', render);
  bus.on('state:compareScenario', render);
  render();
  return { onHide: clearHighlight };
}
