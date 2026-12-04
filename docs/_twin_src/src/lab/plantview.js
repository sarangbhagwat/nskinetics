// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// "What it means for the plant": (a) the fermentor battery sized the way
// BioSTEAM sizes a batch bioreactor (biosteam/units/design_tools/batch.py,
// size_batch; NRELAnaerobicBatchBioreactor with a volume cap), as a worked
// calculation next to the exported design of V406, and (b) the plant-wide
// response read from the precomputed feeding surface when it applies.
import { h, clear, add } from './dom.js';
import { fix, sig, pct, delta } from './fmt.js';
import { exportedBattery, estimateBattery, glucoseThroughput, plantResponse, SURFACE_METRICS, pointOk } from './plant.js';
import { createHeatmap } from './chart.js';

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);
const big = (v) => (isNum(v) ? Math.round(v).toLocaleString('en-US') : '—');

/**
 * @param {object} api  {plantData(), scenario(), scenarioId(), unitState(), unit(), edits(), values(), run(), baseRun(), resetNonFeeding()}
 * @returns {{el, update()}}
 */
export function createPlantView(api) {
  const battery = h('div', { class: 'lab-plant__battery' });
  const response = h('div', { class: 'lab-plant__response' });
  const el = h('div', { class: 'lab-plant' },
    h('section', { class: 'lab-sec' }, h('h3', { class: 'lab-sec__title', text: 'Fermentor battery' }),
      h('p', { class: 'lab-sec__intro', text: 'The batch time is not a setting: it comes out of the kinetics, and the plant buys fermentors to match it. This is the sizing BioSTEAM does for V406, redone for your batch.' }),
      battery),
    h('section', { class: 'lab-sec' }, h('h3', { class: 'lab-sec__title', text: 'Whole-plant response' }), response));
  let metric = SURFACE_METRICS[0].id;
  let heat = null, heatInfo = null, lastSurface = null;

  function row(label, formula, plant, yours, { tag, unit = '', strong = false } = {}) {
    const same = plant === yours;
    return h('tr', { class: strong ? 'lab-calc__strong' : null },
      h('th', { scope: 'row' }, h('span', { class: 'lab-calc__label', text: label }),
        tag ? h('span', { class: `lab-tag lab-tag--${tag === 'estimate' ? 'est' : 'exact'}`, text: tag }) : null,
        formula ? h('span', { class: 'lab-calc__formula', text: formula }) : null),
      h('td', { text: plant }), h('td', { class: same ? '' : 'is-diff', text: yours }),
      h('td', { class: 'lab-calc__unit', text: unit }));
  }

  function drawBattery() {
    clear(battery);
    const exported = exportedBattery(api.unitState());
    const run = api.run(), base = api.baseRun();
    if (!exported) { add(battery, h('p', { class: 'lab-note', text: 'This scenario has no exported design for V406.' })); return; }
    const glucose = glucoseThroughput(api.scenario(), api.unit());
    const est = run?.results && isNum(run.results.tau) ? estimateBattery({ exported, baseResults: base.results, results: run.results, glucose }) : null;
    const plantSize = estimateBattery({ exported, baseResults: base.results, results: base.results, glucose });
    if (!est || !plantSize) {
      add(battery, h('p', { class: 'lab-note', text: 'No battery can be sized for this batch: it has no harvest time or made no product. Fix the batch first (see the status above).' }));
      return;
    }
    const changedFlow = Math.abs(est.flow_scale - 1) > 1e-6;
    const f1 = (v) => fix(v, 1), f0 = (v) => big(v);
    const vol = (z) => z.N * z.reactor_volume;
    const dV = vol(est) / vol(exported) - 1;
    const headline = est.N === exported.N && Math.abs(dV) < 0.005
      ? `Your batch needs the same battery as the plant: ${exported.N} fermentors of ${f0(exported.reactor_volume)} m³.`
      : `Your batch needs ${est.N} fermentors of ${f0(est.reactor_volume)} m³ (plant: ${exported.N} of ${f0(exported.reactor_volume)} m³): ${pct(Math.abs(dV), 0)} ${dV > 0 ? 'more' : 'less'} installed fermentor volume.`;
    add(battery, 
      h('p', { class: 'lab-plant__headline', text: headline }),
      h('div', { class: 'lab-scroll' }, h('table', { class: 'lab-calc' },
        h('thead', h('tr', h('th', { scope: 'col', text: 'Step' }), h('th', { scope: 'col', text: 'Plant' }), h('th', { scope: 'col', text: 'Your batch' }), h('th', { scope: 'col' }, h('span', { class: 'lab-sr', text: 'Units' })))),
        h('tbody',
          row('Sugar per litre of final broth water', 'c = glucose added ÷ final volume = titer ÷ yield', f1(est.sugar_loading_base), f1(est.sugar_loading), { unit: 'g/L', tag: 'exact' }),
          row('Broth to ferment', changedFlow ? 'F = F(plant) × c(plant) ÷ c: same sugar per hour, different water' : 'F, from the exported design', f1(exported.F_vol), f1(est.F_vol), { unit: 'm³/h', tag: changedFlow ? 'estimate' : 'exact' }),
          row('Batch time', 'τ, read off the simulation when glucose bottoms out', f1(exported.tau), f1(est.tau), { unit: 'h', tag: 'exact' }),
          row('Cleaning and unloading', 'τ₀, fixed by the design', f1(exported.tau_0), f1(est.tau_0), { unit: 'h' }),
          row('Fermentors', `N = ⌈F·(τ + τ₀ + V_max·f ÷ F) ÷ (V_max·f)⌉ = ⌈${fix(est.N_continuous, 2)}⌉, with V_max = ${f0(est.V_max)} m³ and f = ${fix(est.V_wf, 1)} filled`, String(exported.N), String(est.N), { strong: true }),
          row('Size of each fermentor', 'V = F·(τ + τ₀) ÷ (N − 1) ÷ f', f0(exported.reactor_volume), f0(est.reactor_volume), { unit: 'm³', strong: true }),
          row('Time to fill one', 'V·f ÷ F', f1(exported.loading_time), f1(est.loading_time), { unit: 'h' }),
          row('Cycle of one fermentor', 'τ + τ₀ + filling', f1(exported.batch_time), f1(est.batch_time), { unit: 'h' }),
          isNum(glucose) ? row('Ethanol made in the battery', `glucose in (${f0(glucose)} kg/h) × yield`, f0(est.ethanol_made_base), f0(est.ethanol_made), { unit: 'kg/h', tag: 'exact' }) : null,
          isNum(glucose) && (est.isobutanol_made > 0.5 || est.isobutanol_made_base > 0.5) ? row('Isobutanol made in the battery', 'glucose in × yield', f0(est.isobutanol_made_base), f0(est.isobutanol_made), { unit: 'kg/h', tag: 'exact' }) : null,
          isNum(est.water_flow) ? row('Water carried through fermentation', 'glucose in ÷ c', f0(est.water_flow_base), f0(est.water_flow), { unit: 'm³/h', tag: changedFlow ? 'estimate' : 'exact' }) : null))),
      h('ul', { class: 'lab-plant__notes' },
        h('li', h('span', { class: 'lab-tag lab-tag--exact', text: 'exact' }), ' The sizing arithmetic is BioSTEAM’s own: with the plant’s flow and batch time it returns the exported design of V406 to the last digit. Sugar loading, batch time and yields come straight from the kinetic model.'),
        h('li', h('span', { class: 'lab-tag lab-tag--est', text: 'estimate' }), ' The broth flow of a changed batch. The plant mills the same corn, so the same sugar arrives per hour; a batch that takes more sugar per litre carries less water. The lab scales the plant’s flow by that ratio and ignores the change in dissolved solids. Only a full flowsheet simulation gives the true flow, the evaporator duty and the cost.'),
        h('li', 'The “Plant” column is the design exported from the flowsheet. Its batch time can differ from the live model in the last digit (', fix(exported.tau, 2), ' h exported, ', fix(base.results.tau, 2), ' h recomputed here).')));
  }

  function drawResponse() {
    const res = plantResponse({ plantData: api.plantData(), scenarioId: api.scenarioId(), edits: api.edits(), values: api.values() });
    clear(response);
    if (lastSurface !== (res.surface ?? null)) { heat?.destroy(); heat = null; lastSurface = res.surface ?? null; }
    const surface = res.surface;
    if (!surface) {
      add(response, h('p', { class: 'lab-plant__why', text: res.message }),
        h('p', { class: 'lab-note', text: 'When it is there, this section shows the minimum product selling price, IRR, capital cost and production of the whole plant for your feeding strategy, interpolated between real flowsheet simulations.' }));
      return;
    }
    const synthetic = surface.synthetic === true;
    if (synthetic) add(response, h('p', { class: 'lab-plant__dev', text: 'DEV: synthetic surface (invented numbers, not flowsheet results).' }));
    const base = surface.baseline_point;
    if (!res.available) {
      const canReset = res.code === 'strain_changed' || res.code === 'other_changed';
      add(response, h('p', { class: 'lab-plant__why' }, res.message, ' ',
        canReset ? h('button', { type: 'button', class: 'lab-link', onclick: () => api.resetNonFeeding(), text: 'Reset them' }) : null));
    } else {
      const v = res.interpolation.values;
      const tiles = SURFACE_METRICS.filter((m) => isNum(v[m.id]) && !(Math.abs(v[m.id]) < 1e-12 && /isobutanol|ethanol_production/.test(m.id) && !(base?.metrics?.[m.id] > 0))).map((m) => {
        const scale = m.scale ?? 1;
        const b = base?.metrics?.[m.id];
        const d = isNum(b) ? (v[m.id] - b) * scale : null;
        const better = isNum(d) && Math.abs(d) > 0.5 * 10 ** -m.decimals ? ((d < 0) === !!m.lowerIsBetter ? 'better' : 'worse') : null;
        return h('button', { type: 'button', class: `lab-tile lab-tile--btn${m.id === metric ? ' is-on' : ''}`, 'aria-pressed': String(m.id === metric),
          title: 'Show this metric on the map', onclick: () => { metric = m.id; drawResponse(); } },
        h('span', { class: 'lab-tile__label', text: m.label }),
        h('span', { class: 'lab-tile__value' }, fix(v[m.id] * scale, m.decimals), h('span', { class: 'lab-tile__unit', text: ` ${m.units}` })),
        h('span', { class: 'lab-tile__delta', text: d === null ? '' : better ? `${delta(d, m.decimals)} vs plant (${better})` : 'as the plant' }));
      });
      const corners = res.interpolation.corners;
      add(response, 
        h('p', { class: 'lab-plant__headline', text: res.interpolation.exact
          ? 'This feeding strategy was simulated with the full flowsheet:'
          : `Interpolated between ${corners.length} full flowsheet simulations (outlined on the map):` }),
        h('div', { class: 'lab-tiles lab-tiles--plant' }, tiles),
        res.capClamped ? h('p', { class: 'lab-note', text: 'Your spike cap is above the simulated range, but the batch cannot use more spikes than the largest simulated cap, so the plant is the same.' }) : null);
    }
    // the map
    const m = SURFACE_METRICS.find((x) => x.id === metric) ?? SURFACE_METRICS[0];
    const grid = surface.metrics[m.id];
    if (!grid) return;
    const T = surface.axes.target_conc, C = surface.axes.max_n_spikes;
    const frac = (axis, val) => {
      if (!isNum(val)) return null;
      if (val <= axis[0]) return 0;
      if (val >= axis[axis.length - 1]) return axis.length - 1;
      let k = 0;
      while (k < axis.length - 2 && axis[k + 1] <= val) k += 1;
      return k + (val - axis[k]) / (axis[k + 1] - axis[k]);
    };
    const scale = m.scale ?? 1;
    if (!heat) {
      heatInfo = h('p', { class: 'lab-heat__info' });
      heat = createHeatmap({ label: 'Plant-wide response over glucose target and spike cap', onCell: (cell) => showCell(cell) });
    }
    const select = h('select', { class: 'lab-select', 'aria-label': 'Metric shown on the map', onchange: (e) => { metric = e.target.value; drawResponse(); } },
      SURFACE_METRICS.filter((x) => surface.metrics[x.id]).map((x) => h('option', { value: x.id, selected: x.id === m.id, text: `${x.label} (${x.units})` })));
    const showCell = (cell) => {
      if (!cell) { heatInfo.textContent = 'Rows: glucose target (g/L). Columns: spike cap. A stronger colour is better. ◆ plant, ◎ your batch, × no converged simulation.'; return; }
      const ok = pointOk(surface, cell.i, cell.j);
      const msg = surface.messages?.[`${cell.i},${cell.j}`];
      heatInfo.textContent = `Target ${fix(T[cell.i], 0)} g/L, cap ${C[cell.j]}: ${ok ? `${m.label} ${fix(grid[cell.i][cell.j] * scale, m.decimals)} ${m.units}` : `no result${msg ? ` (${msg})` : ''}`}`;
    };
    add(response, h('div', { class: 'lab-heat__bar' }, h('span', { class: 'lab-heat__title', text: 'Simulated grid' }), select), heat.el, heatInfo);
    const p = res.point ?? (res.available ? null : { target_conc: api.values()['feeding.target_conc'], max_n_spikes: api.values()['feeding.max_n_spikes'] });
    const onGrid = res.available || ['missing_point', 'cap_outside'].includes(res.code);
    heat.setLayout({ minFont: api.minFont?.() ?? 12 });
    heat.update({
      rows: T, cols: C, values: grid.map((r) => r.map((x) => (isNum(x) ? x * scale : null))), status: surface.status,
      rowLabel: 'glucose target', colLabel: 'Spike cap (maximum number of spikes)', lowerIsBetter: m.lowerIsBetter,
      format: (x) => (Math.abs(x) >= 1000 ? sig(x, 3) : fix(x, Math.min(m.decimals, Math.abs(x) >= 100 ? 0 : m.decimals))),
      point: p && onGrid ? { fi: frac(T, p.target_conc), fj: frac(C, res.capClamped ? C[C.length - 1] : p.max_n_spikes) } : null,
      corners: res.available && !res.interpolation.exact ? res.interpolation.corners : [],
      baseline: base?.index ?? null,
    });
    showCell(null);
  }

  return { el, update() { drawBattery(); drawResponse(); } };
}
