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
// response read from the simulated plants of the feeding surface.
//
// Every number here says where it comes from, with one of three tags:
//   flowsheet     a value exported from the BioSTEAM flowsheet simulation;
//   lab kinetics  computed in the browser by the lab's kinetic model (a port
//                 of the plant's fermentation model, tested against the
//                 original RoadRunner model) for the batch as specified;
//   estimate      derived with a stated simplification, or interpolated
//                 between simulated plants.
// Better/worse verdicts are given only for flowsheet values.
//
// The battery of a changed batch comes from one of three sources, in this
// order: the simulated plant of the feeding strategy where there is one (its
// own fermentors, vessel size and batch time: flowsheet); both ends of the
// range where the batch time is not well defined (analysis.js, harvestReport),
// with no more/less verdict; otherwise the lab's estimate.
import { h, clear, add } from './dom.js';
import { fix, sig, pct, delta } from './fmt.js';
import {
  exportedBattery, estimateBattery, nodeBattery, glucoseThroughput, plantResponse, SURFACE_METRICS, pointOk, responseRows, surfaceFields,
  WITHIN_REPEATABILITY, REPEATABILITY_MARGIN,
} from './plant.js';
import { harvestExplanation } from './analysis.js';
import { createHeatmap } from './chart.js';

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);
const big = (v) => (isNum(v) ? Math.round(v).toLocaleString('en-US') : '—');

const TAGS = {
  flowsheet: ['sim', 'flowsheet'],
  kinetics: ['exact', 'lab kinetics'],
  estimate: ['est', 'estimate'],
  interpolated: ['est', 'interpolated'],
};
const tagEl = (kind) => (TAGS[kind] ? h('span', { class: `lab-tag lab-tag--${TAGS[kind][0]}`, text: TAGS[kind][1] }) : null);

// What the lab does between simulated plants, in the words the page uses (the README and the
// About notes say the same): node values at nodes; between two nodes of the same discrete plant
// state a labelled straight-line estimate with the two nodes as its bracket; nothing across a step.
export const INTERPOLATION_NOTE = 'The last column is a straight-line estimate between the two simulated plants, which fire the same number of spikes and differ in no other step (number of fermentors, units in use). The true value was not simulated. It usually lies between the values of the two plants (printed under the estimate), but not always: in checks against flowsheet runs between simulated plants, price, IRR and operating cost did every time, while capital cost fell just outside in a few cases, and the straight-line value itself was up to a few percent off. No better/worse verdict is given for an estimate.';
export const INTRO_NOTE = (nNodes) => `The plant was re-simulated with the full flowsheet at ${nNodes} feeding strategies (the grid below). Its response is not smooth: the spikes a batch absorbs and the number of fermentors change in whole steps, and cost steps with them. So a simulated plant is shown as such; between two simulated plants that differ in no such step a straight-line estimate is given, labelled as one, with the two plants as its range; across a step nothing is estimated.`;

// discrete outcomes of a simulated plant, in words
const DISCRETE_LABELS = { n_spikes: 'spikes fired', number_of_reactors: 'fermentors', N_reactors: 'fermentors' };
const discreteLabel = (name) => DISCRETE_LABELS[name] ?? name.replace(/_/g, ' ');
const discreteText = (v) => (Array.isArray(v) ? (v.length ? v.join(', ') : 'none') : v === null || v === undefined ? '—' : String(v));
const plural = (n, word) => `${n} ${word}${n === 1 ? '' : 's'}`;

/**
 * @param {object} api  {plantData(), scenario(), scenarioId(), unitState(), unit(), edits(), values(), run(), baseRun(),
 *                       inoculum() -> 'follows'|'set'|'held', resetNonFeeding(), minFont?()}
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
      h('th', { scope: 'row' }, h('span', { class: 'lab-calc__label', text: label }), tagEl(tag),
        formula ? h('span', { class: 'lab-calc__formula', text: formula }) : null),
      h('td', { text: plant }), h('td', { class: same ? '' : 'is-diff', text: yours }),
      h('td', { class: 'lab-calc__unit', text: unit }));
  }

  function inoculumSentence(ill) {
    const mode = api.inoculum?.() ?? 'held';
    if (mode === 'follows') {
      // the same batch as the flowsheet's; "the same harvest" only where the harvest is well defined
      return ill
        ? ' The inoculum follows the plant’s yeast dosing (yeast per kilogram of mash), as in the flowsheet. The harvest time of this batch is not well defined, though, so a flowsheet simulation of the same strategy need not be harvested when this run is.'
        : ' The inoculum follows the plant’s yeast dosing (yeast per kilogram of mash), so this is the batch the flowsheet runs at this feeding strategy.';
    }
    if (mode === 'set') return ' You set the inoculum yourself, so this is not the batch the flowsheet would run at this feeding strategy: there the yeast is dosed per kilogram of mash and the cell density at the start moves with the sugar charge.';
    return ' The inoculum is held at the scenario’s cell density; the flowsheet doses yeast per kilogram of mash, so at another glucose target its batch starts with slightly different cells per litre.';
  }

  function drawBattery(res) {
    clear(battery);
    const exported = exportedBattery(api.unitState());
    const run = api.run(), base = api.baseRun();
    if (!exported) { add(battery, h('p', { class: 'lab-note', text: 'This scenario has no exported design for V406.' })); return; }
    const glucose = glucoseThroughput(api.scenario(), api.unit());
    const sizeFor = (results) => (results && isNum(results.tau) ? estimateBattery({ exported, baseResults: base.results, results, glucose }) : null);
    const est = sizeFor(run?.results);
    const plantSize = sizeFor(base.results);
    if (!est || !plantSize) {
      add(battery, h('p', { class: 'lab-note', text: 'No battery can be sized for this batch: it has no harvest time or made no product. Fix the batch first (see the status above).' }));
      return;
    }
    const changedFlow = Math.abs(est.flow_scale - 1) > 1e-6;
    const changed = !est.sameAsBaseline;
    // Three sources for the "your batch" column, in this order:
    //   sim    the feeding strategy is a simulated plant of the grid: its own fermentors, vessel
    //          size and batch time (flowsheet), never the estimate;
    //   range  the batch time is not well defined: the estimate at the earliest and at the
    //          latest harvest the rule can give, and no more/less verdict;
    //   est    the estimate from the lab's batch.
    const node = changed && res?.available && res.lookup.kind === 'node' ? res.lookup.nodes[0] : null;
    const sim = node ? nodeBattery(exported, node.values) : null;
    const hv = changed ? api.harvest?.() ?? null : null;
    const ill = !!hv?.ill;
    const lo = ill ? sizeFor(hv.low) : null, hi = ill ? sizeFor(hv.high) : null;
    const range = !sim && lo && hi ? [lo, hi] : null;
    const sized = sim ? 'flowsheet' : changed ? 'estimate' : null;       // everything sized from an estimated flow is an estimate
    const f1 = (v) => fix(v, 1), f0 = (v) => big(v);
    const either = (a, b) => (a === b ? a : `${a} or ${b}`);
    // a design number of the column: from the simulated plant, both ends of the range, or the estimate
    const design = (get, fmt) => (sim ? fmt(get(sim)) : range ? either(fmt(get(lo)), fmt(get(hi))) : fmt(get(est)));
    const vol = (z) => z.N * z.reactor_volume;
    const battery_ = (z) => `${z.N} fermentors of ${f0(z.reactor_volume)} m³`;
    const versus = (z) => {
      const dV = vol(z) / vol(exported) - 1;
      return z.N === exported.N && Math.abs(dV) < 0.005 ? null : `about ${pct(Math.abs(dV), 0)} ${dV > 0 ? 'more' : 'less'} installed fermentor volume`;
    };
    let headline, headTag = null;
    if (sim) {
      headTag = 'flowsheet';
      const v = versus(sim);
      // the other end of the range: the candidate harvest farther from the simulated plant's
      const other = lo && hi ? (Math.abs(sim.tau - lo.tau) > Math.abs(sim.tau - hi.tau) ? lo : hi) : null;
      headline = ill
        ? `The flowsheet simulation of this feeding strategy, harvested at ${f1(sim.tau)} h, has ${battery_(sim)} (plant: ${exported.N} of ${f0(exported.reactor_volume)} m³). The batch time of this batch is not well defined (${hv.text}), and the battery moves with it${other ? `: harvested at ${f1(other.tau)} h it would need about ${battery_(other)}` : ''}.`
        : v ? `The flowsheet simulation of this feeding strategy has ${battery_(sim)} (plant: ${exported.N} of ${f0(exported.reactor_volume)} m³): ${v}.`
          : `The flowsheet simulation of this feeding strategy has the same battery as the plant: ${battery_(exported)}.`;
    } else if (range) {
      headTag = 'estimate';
      headline = `The fermentor battery of this batch is not well defined, because its batch time is not (${hv.text}): harvested at ${f1(lo.tau)} h it needs about ${battery_(lo)}, at ${f1(hi.tau)} h about ${battery_(hi)} (plant: ${exported.N} of ${f0(exported.reactor_volume)} m³).`;
    } else {
      const v = versus(est);
      headTag = v ? 'estimate' : null;
      headline = v ? `Your batch needs about ${battery_(est)} (plant: ${exported.N} of ${f0(exported.reactor_volume)} m³): ${v}.`
        : `Your batch needs the same battery as the plant: ${battery_(exported)}.`;
    }
    const flowFormula = sim ? 'F = V·f·(N − 1) ÷ (τ + τ₀): the flow the simulated design is sized for'
      : !changedFlow ? 'F, from the exported design'
        : isNum(glucose) ? 'F = F(plant) + glucose in × (1 ÷ c − 1 ÷ c(plant)): same corn per hour, different water'
          : 'F = F(plant) × c(plant) ÷ c: same sugar per hour, different water';
    const tauFormula = sim ? `τ of the flowsheet simulation of this strategy${ill ? `; the lab’s run: ${f1(est.tau)} h, not well defined` : Math.abs(est.tau - sim.tau) > 0.15 ? `; the lab’s run: ${f1(est.tau)} h` : ''}`
      : range ? 'τ, read off the simulation when glucose bottoms out: not well defined here, both ends shown'
        : 'τ, read off the simulation when glucose bottoms out';
    const nFormula = sim ? `N of the simulated plant (sizing rule: N = ⌈F·(τ + τ₀ + V_max·f ÷ F) ÷ (V_max·f)⌉, with V_max = ${f0(est.V_max)} m³ and f = ${fix(est.V_wf, 1)} filled)`
      : `N = ⌈F·(τ + τ₀ + V_max·f ÷ F) ÷ (V_max·f)⌉ = ${range ? either(`⌈${fix(lo.N_continuous, 2)}⌉`, `⌈${fix(hi.N_continuous, 2)}⌉`) : `⌈${fix(est.N_continuous, 2)}⌉`}, with V_max = ${f0(est.V_max)} m³ and f = ${fix(est.V_wf, 1)} filled`;
    const estimateAgrees = sim ? est.N === sim.N : null;
    add(battery,
      h('p', { class: 'lab-plant__headline' }, headline, ' ', tagEl(headTag)),
      h('div', { class: 'lab-scroll' }, h('table', { class: 'lab-calc' },
        h('thead', h('tr', h('th', { scope: 'col', text: 'Step' }), h('th', { scope: 'col' }, 'Plant ', tagEl('flowsheet')),
          h('th', { scope: 'col' }, sim ? 'This strategy ' : 'Your batch', sim ? tagEl('flowsheet') : null), h('th', { scope: 'col' }, h('span', { class: 'lab-sr', text: 'Units' })))),
        h('tbody',
          row('Sugar per litre of final broth water', 'c = glucose added ÷ final volume = titer ÷ yield', f1(est.sugar_loading_base), f1(est.sugar_loading), { unit: 'g/L', tag: 'kinetics' }),
          row('Broth to ferment', flowFormula, f1(exported.F_vol), design((z) => z.F_vol, f1), { unit: 'm³/h', tag: sim ? 'flowsheet' : changedFlow ? 'estimate' : null }),
          row('Batch time', tauFormula, f1(exported.tau), design((z) => z.tau, f1), { unit: 'h', tag: sim ? 'flowsheet' : 'kinetics' }),
          row('Cleaning and unloading', 'τ₀, fixed by the design', f1(exported.tau_0), f1(est.tau_0), { unit: 'h' }),
          row('Fermentors', nFormula, String(exported.N), design((z) => z.N, String), { strong: true, tag: sized }),
          row('Size of each fermentor', sim ? 'V of the simulated plant (sizing rule: V = F·(τ + τ₀) ÷ (N − 1) ÷ f)' : 'V = F·(τ + τ₀) ÷ (N − 1) ÷ f', f0(exported.reactor_volume), design((z) => z.reactor_volume, f0), { unit: 'm³', strong: true, tag: sized }),
          row('Time to fill one', 'V·f ÷ F', f1(exported.loading_time), design((z) => z.loading_time, f1), { unit: 'h', tag: sized }),
          row('Cycle of one fermentor', 'τ + τ₀ + filling', f1(exported.batch_time), design((z) => z.batch_time, f1), { unit: 'h', tag: sized }),
          isNum(glucose) ? row('Ethanol made in the battery', `glucose in (${f0(glucose)} kg/h, flowsheet) × yield`, f0(est.ethanol_made_base), f0(est.ethanol_made), { unit: 'kg/h', tag: 'kinetics' }) : null,
          isNum(glucose) && (est.isobutanol_made > 0.5 || est.isobutanol_made_base > 0.5) ? row('Isobutanol made in the battery', 'glucose in × yield', f0(est.isobutanol_made_base), f0(est.isobutanol_made), { unit: 'kg/h', tag: 'kinetics' }) : null,
          isNum(est.water_flow) ? row('Water carried through fermentation', 'glucose in ÷ c', f0(est.water_flow_base), f0(est.water_flow), { unit: 'm³/h', tag: 'kinetics' }) : null))),
      h('ul', { class: 'lab-plant__notes' },
        h('li', tagEl('flowsheet'), ' The “Plant” column: the design of V406 exported from the BioSTEAM flowsheet simulation of this scenario. The sizing arithmetic is BioSTEAM’s own; with the plant’s flow and batch time it returns that design to the last digit.',
          sim ? ' The “This strategy” column: the fermentors, their size and the batch time of the flowsheet simulation of this feeding strategy (one of the simulated plants of the grid below); the broth flow, the filling time and the cycle follow from those three by the same arithmetic.' : null),
        h('li', tagEl('kinetics'), ' Computed here by the lab’s kinetic model for the batch as specified in the controls: a JavaScript port of the plant’s fermentation model, tested against the original (RoadRunner) model.', inoculumSentence(ill)),
        ill ? h('li', { class: 'lab-plant__ill' }, h('b', { text: 'Batch time not well defined. ' }), harvestExplanation(hv).replace(/^The batch time is not well defined: /, 'Candidates: ')) : null,
        h('li', tagEl('estimate'), sim
          ? ` Not used above. From its own batch the lab would estimate ${battery_(est)}${estimateAgrees ? ', the fermentor count of the simulated plant' : `: ${est.N > sim.N ? 'one more' : 'fewer'} than the simulated plant has`}. The estimate takes the plant’s broth flow and changes only its water (same corn per hour), leaving out the volume of the dissolved products and the evaporator; the number of fermentors is a rounded-up number, so near a step of the count the estimate can be one fermentor off. Where a strategy was simulated, the simulated plant is shown.`
          : ' The broth flow of a changed batch, and the fermentors sized from it. The plant mills the same corn whatever the feeding strategy, so the same sugar and solids arrive per hour and only the water changes; the lab adds or removes that water and leaves out the volume of the dissolved products and the evaporator. Checked against the flowsheet simulations of the grid below, the flow was within 1 % where the batch uses up its sugar and within about 7 % where sugar is left. The number of fermentors is a rounded-up number, so near a step of the count the estimate can be one fermentor off (it is at a few of the simulated strategies); at a simulated strategy the lab shows the simulated plant instead. Only a flowsheet simulation gives the true design and its cost.'),
        h('li', 'The exported batch time can differ from the lab’s in the last digit (', fix(exported.tau, 2), ' h exported, ', fix(base.results.tau, 2), ' h recomputed here).')));
  }

  // ---- whole-plant response -------------------------------------------------
  const print = (m, v) => fix(v * (m.scale ?? 1), m.decimals);
  // only ever called with a node of responseRows: a flowsheet value
  // a difference inside the simulation's repeatability is not a response of the plant: no sign, no verdict
  const verdictText = (m, node) => {
    if (node.delta === null) return '';
    if (node.verdict) return `${delta(node.delta, m.decimals)} vs plant (${node.verdict})`;
    if (node.within === 'repeatability') return WITHIN_REPEATABILITY;
    return node.within === 'precision' ? 'as the plant at this precision' : 'as the plant';
  };

  function batchLine() {
    const r = api.run()?.results;
    if (!r || !isNum(r.tau)) return null;
    const hv = api.harvest?.()?.ill ? api.harvest() : null;
    // productivity is titer ÷ batch time: a range when the batch time is not well defined
    const prod = (id) => {
      const range = hv?.range(`${id}_productivity`);
      return range ? `${fix(range[0], 2)}–${fix(range[1], 2)}` : fix(r[`${id}_productivity`], 2);
    };
    const parts = [hv ? `batch time not well defined (${hv.text})` : `batch time ${fix(r.tau, 1)} h`];
    if (r.ethanol_titer > 0.05) parts.push(`ethanol ${fix(r.ethanol_titer, 1)} g/L (${fix(r.ethanol_yield, 3)} g/g, ${prod('ethanol')} g/L/h)`);
    if (r.isobutanol_titer > 0.05) parts.push(`isobutanol ${fix(r.isobutanol_titer, 1)} g/L (${fix(r.isobutanol_yield, 3)} g/g, ${prod('isobutanol')} g/L/h)`);
    parts.push(plural(r.n_spikes ?? 0, 'spike'));
    return h('p', { class: 'lab-plant__batch' }, tagEl('kinetics'), ` Your batch: ${parts.join(' · ')}.`,
      h('span', { class: 'lab-plant__batchnote', text: ' Batch time, titer, yield and productivity are always the lab’s own; the simulated plants below supply only plant-wide results.' }));
  }

  const nodeTitle = (n) => `Target ${fix(n.target_conc, n.target_conc % 1 ? 1 : 0)} g/L, cap ${n.max_n_spikes}`;
  const nodeSub = (n) => (isNum(n.fired) ? `${plural(n.fired, 'spike')} fired` : '');

  function nodeTiles(surface, lookup) {
    return responseRows(surface, lookup).map(({ metric: m, nodes: [node] }) => h('button', { type: 'button', class: `lab-tile lab-tile--btn${m.id === metric ? ' is-on' : ''}`, 'aria-pressed': String(m.id === metric),
      title: 'Show this metric on the map', onclick: () => { metric = m.id; drawResponse(); } },
    h('span', { class: 'lab-tile__label', text: m.label }),
    h('span', { class: 'lab-tile__value' }, print(m, node.value), h('span', { class: 'lab-tile__unit', text: ` ${m.units}` })),
    h('span', { class: 'lab-tile__delta', text: verdictText(m, node) })));
  }

  // two (or one) simulated plants side by side, and the blend with its bracket when it is allowed
  function nodeTable(surface, lookup, point) {
    const nodes = lookup.nodes;
    const rows = responseRows(surface, lookup);
    const blended = lookup.blended;
    const { discrete } = surfaceFields(surface);
    return h('div', { class: 'lab-scroll' }, h('table', { class: 'lab-calc lab-calc--nodes' },
      h('thead', h('tr', h('th', { scope: 'col' }, h('span', { class: 'lab-sr', text: 'Result' })),
        nodes.map((n) => h('th', { scope: 'col' }, h('span', { class: 'lab-calc__nodetitle', text: nodeTitle(n) }), ' ', tagEl('flowsheet'))),
        blended ? h('th', { scope: 'col' }, h('span', { class: 'lab-calc__nodetitle', text: `At your target, ${fix(point.target_conc, 1)} g/L` }), ' ', tagEl('interpolated')) : null)),
      h('tbody',
        discrete.map((name) => h('tr', { class: 'lab-calc__discrete' }, h('th', { scope: 'row' }, h('span', { class: 'lab-calc__label', text: discreteLabel(name).replace(/^./, (c) => c.toUpperCase()) })),
          nodes.map((n) => h('td', { class: lookup.differences?.some((d) => d.name === name) ? 'is-step' : '', text: discreteText(n.values[name]) })),
          blended ? h('td', { text: discreteText(nodes[0].values[name]) }) : null)),
        rows.map(({ metric: m, nodes: cells, blend }) => h('tr', h('th', { scope: 'row' }, h('span', { class: 'lab-calc__label', text: m.label }), h('span', { class: 'lab-calc__formula', text: m.units })),
          cells.map((cell) => h('td', print(m, cell.value), h('span', { class: 'lab-delta', text: verdictText(m, cell) }))),
          blended ? h('td', { class: 'lab-calc__blend' }, blend ? `≈ ${print(m, blend.value)}` : '—',
            h('span', { class: 'lab-delta', text: blend ? `the two plants: ${print(m, blend.min)} and ${print(m, blend.max)}` : '' })) : null)))));
  }

  // one sentence where the panel withheld a verdict because of the simulation's repeatability
  function repeatNote(surface, lookup) {
    const hit = responseRows(surface, lookup).filter((r) => r.nodes.some((n) => n.within === 'repeatability'));
    if (!hit.length) return null;
    const most = hit.reduce((a, b) => (b.spread > a.spread ? b : a));
    return h('p', { class: 'lab-note', text: `Repeated flowsheet simulations of one feeding strategy do not agree to the last digit (the recycle loops converge to a tolerance): ${most.metric.label} repeats to within about ${sig(100 * most.spread, 1)} % of its value. A difference from the plant of less than ${REPEATABILITY_MARGIN === 2 ? 'twice' : `${REPEATABILITY_MARGIN} times`} that is not taken as a response of the plant, so it is called neither better nor worse.` });
  }

  function capNote(lookup, point) {
    const eq = lookup.nodes.filter((n) => n.cap_mode === 'equivalent');
    if (!eq.length) return null;
    const n = eq[0];
    return h('p', { class: 'lab-note', text: `A cap of ${point.max_n_spikes} spikes was not simulated, but it does not bind: the batch fires only ${plural(n.fired, 'spike')}, as it does under the simulated cap of ${n.max_n_spikes}. The plant is the same one.` });
  }

  const lookUp = () => plantResponse({ plantData: api.plantData(), scenarioId: api.scenarioId(), edits: api.edits(), values: api.values(),
    fired: api.run()?.results?.n_spikes ?? null });

  function drawResponse(res = lookUp()) {
    const run = api.run();
    clear(response);
    if (lastSurface !== (res.surface ?? null)) { heat?.destroy(); heat = null; lastSurface = res.surface ?? null; }
    const surface = res.surface;
    if (!surface) {
      add(response, h('p', { class: 'lab-plant__why', text: res.message }),
        h('p', { class: 'lab-note', text: 'When it is there, this section shows the minimum product selling price, IRR, capital cost and production of the whole plant at simulated feeding strategies: full flowsheet simulations, not estimates.' }));
      return;
    }
    const synthetic = surface.synthetic === true;
    if (synthetic) add(response, h('p', { class: 'lab-plant__dev', text: 'DEV: synthetic surface (invented numbers, not flowsheet results).' }));
    const base = surface.baseline_point;
    const nNodes = surface.axes.target_conc.length * surface.axes.max_n_spikes.length;
    add(response, h('p', { class: 'lab-sec__intro', text: INTRO_NOTE(nNodes) }));
    add(response, batchLine());
    const lookup = res.lookup;
    if (!res.available) {
      const canReset = res.code === 'strain_changed' || res.code === 'other_changed';
      add(response, h('p', { class: 'lab-plant__why' }, res.message, ' ',
        canReset ? h('button', { type: 'button', class: 'lab-link', onclick: () => api.resetNonFeeding(), text: 'Reset them' }) : null));
    } else if (lookup.kind === 'node') {
      add(response,
        h('p', { class: 'lab-plant__headline' }, 'This feeding strategy is a simulated plant: ', tagEl('flowsheet')),
        h('div', { class: 'lab-tiles lab-tiles--plant' }, nodeTiles(surface, lookup)),
        repeatNote(surface, lookup),
        capNote(lookup, res.point));
    } else if (lookup.kind === 'nearest') {
      const n = lookup.nodes[0];
      add(response,
        h('p', { class: 'lab-plant__headline', text: `No plant was simulated with a cap of ${res.point.max_n_spikes} spikes, and here the cap decides how many spikes fire. Nearest simulated cap: ${n.max_n_spikes}.` }),
        h('p', { class: 'lab-note', text: `${lookup.nodes.length > 1 ? 'These are the simulated plants' : 'This is the simulated plant'} at that cap${lookup.nodes.length > 1 ? ', on either side of your glucose target' : ''}: a different feeding strategy from yours, shown for orientation. Nothing is interpolated, and no verdict is given for your batch.` }),
        nodeTable(surface, { ...lookup, blended: null }, res.point),
        repeatNote(surface, lookup));
    } else {
      const diffs = lookup.differences.map((d) => `${discreteLabel(d.name)}: ${discreteText(d.a)} and ${discreteText(d.b)}`);
      const firedNow = run?.results?.n_spikes;
      add(response,
        h('p', { class: 'lab-plant__headline', text: `Your glucose target lies between two simulated plants (outlined on the map):` }),
        nodeTable(surface, lookup, res.point),
        repeatNote(surface, lookup),
        lookup.smooth
          ? h('p', { class: 'lab-note' }, tagEl('interpolated'), ' ', INTERPOLATION_NOTE)
          : h('p', { class: 'lab-plant__why', text: `Nothing is interpolated here: the two simulated plants differ in a step (${diffs.length ? diffs.join('; ') : `your batch fires ${plural(firedNow, 'spike')}, the simulated plants ${lookup.nodes.map((n) => n.fired).join(' and ')}`}). Between them the plant jumps, and the true value need not even lie between the two. Move the target to one of the simulated values to read a simulated plant.` }),
        capNote(lookup, res.point));
    }
    // the map
    const { discrete } = surfaceFields(surface);
    const mapMetrics = [
      ...SURFACE_METRICS.filter((x) => surface.metrics[x.id]),
      ...discrete.filter((name) => surface.metrics[name] && surface.metrics[name].every((r) => r.every((v) => v === null || isNum(v))))
        .map((name) => ({ id: name, label: discreteLabel(name).replace(/^./, (c) => c.toUpperCase()), units: 'count', decimals: 0, count: true, lowerIsBetter: false })),
    ];
    const m = mapMetrics.find((x) => x.id === metric) ?? mapMetrics[0];
    const grid = m && surface.metrics[m.id];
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
      heat = createHeatmap({ label: 'Simulated plants over glucose target and spike cap', onCell: (cell) => showCell(cell) });
    }
    const select = h('select', { class: 'lab-select', 'aria-label': 'Result shown on the map', onchange: (e) => { metric = e.target.value; drawResponse(); } },
      mapMetrics.map((x) => h('option', { value: x.id, selected: x.id === m.id, text: x.count ? x.label : `${x.label} (${x.units})` })));
    const showCell = (cell) => {
      if (!cell) { heatInfo.textContent = `Rows: glucose target (g/L). Columns: spike cap. Every cell is one full flowsheet simulation. ${m.count ? 'A stronger colour is a larger count.' : 'A stronger colour is better.'} ◆ plant, ◎ your batch, × no converged simulation.`; return; }
      const ok = pointOk(surface, cell.i, cell.j);
      const msg = surface.messages?.[`${cell.i},${cell.j}`];
      const fired = surface.metrics.n_spikes?.[cell.i]?.[cell.j];
      heatInfo.textContent = `Target ${fix(T[cell.i], 0)} g/L, cap ${C[cell.j]}: ${ok ? `${m.label} ${fix(grid[cell.i][cell.j] * scale, m.decimals)}${m.count ? '' : ` ${m.units}`}${isNum(fired) && m.id !== 'n_spikes' ? ` (${plural(fired, 'spike')} fired)` : ''}` : `no result${msg ? ` (${msg})` : ''}`}`;
    };
    add(response, h('div', { class: 'lab-heat__bar' }, h('span', { class: 'lab-heat__title' }, 'Simulated plants ', tagEl('flowsheet')), select), heat.el, heatInfo);
    const p = res.point ?? { target_conc: api.values()['feeding.target_conc'], max_n_spikes: api.values()['feeding.max_n_spikes'] };
    const nodes = lookup?.nodes ?? [];
    const onGrid = res.available && nodes.length > 0;
    heat.setLayout({ minFont: api.minFont?.() ?? 12 });
    heat.update({
      rows: T, cols: C, values: grid.map((r) => r.map((x) => (isNum(x) ? x * scale : null))), status: surface.status,
      rowLabel: 'glucose target', colLabel: 'Spike cap (maximum number of spikes)', lowerIsBetter: m.lowerIsBetter,
      format: (x) => (Math.abs(x) >= 1000 ? sig(x, 3) : fix(x, Math.min(m.decimals, Math.abs(x) >= 100 ? 0 : m.decimals))),
      // the marker sits in the column of the simulated cap that stands for the student's cap: never between two caps
      point: p && onGrid ? { fi: frac(T, p.target_conc), fj: nodes[0].j } : null,
      corners: res.available && lookup.kind !== 'node' ? nodes : [],
      baseline: base?.index ?? null,
    });
    showCell(null);
  }

  return { el, update() { const res = lookUp(); drawBattery(res); drawResponse(res); } };
}
