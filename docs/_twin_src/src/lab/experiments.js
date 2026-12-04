// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Guided experiments of the fermentation lab, as data plus pure functions
// (no DOM); tested in tests/lab.test.mjs on every scenario they apply to.
//
// An experiment compares two batches of the active scenario:
//   the REFERENCE  edits `reference(env)` (usually none: the plant's batch)
//   the TEST       edits `test(env)`, which the lab then loads into its controls
// and never states a simulated number itself: `outcome(ref, test)` classifies
// what happened (one of the prediction choices, or another word when the
// model does something none of them describes) and `explain(ref, test)`
// writes the explanation from the two runs.
//
// Optional fields: `intro` (what the student must know about the model before
// predicting), `also(env)` + `labels.also` (a third batch that puts the result
// in context; passed to `explain(ref, test, also)`), `next` (the id of the
// experiment to do afterwards).
//
//   env = {scenario, base, baseRun, refRun?, plantData}
//     base     baselineInputs(scenario)
//     baseRun  the scenario's own batch (simulateBatch of the baseline inputs)
//     refRun   the reference batch (present when `test` is called)
import { fix, sig, pct } from './fmt.js';
import { LEVER_BY_ID, leverPatch, keyOf } from './inputs.js';
import { sugarLoading } from './plant.js';
import { peak, trough, regulationAt, harvestReport } from './analysis.js';
import { harvestTime, valueAt } from './playback.js';

const P = (id) => keyOf('parameters', id);
const rel = (b, a) => (a !== 0 ? (b - a) / Math.abs(a) : (b === 0 ? 0 : Infinity));
const R = (run) => run?.results ?? {};

/** The product the batch mostly makes: 'ethanol' or 'isobutanol'. */
export function mainProduct(run) {
  return (R(run).isobutanol_titer ?? 0) > (R(run).ethanol_titer ?? 0) ? 'isobutanol' : 'ethanol';
}
const titer = (run, p) => R(run)[`${p}_titer`] ?? 0;
const yieldOf = (run, p) => R(run)[`${p}_yield`] ?? 0;
const hours = (run) => R(run).tau;
const moreLess = (d, more = 'more', less = 'less') => (d >= 0 ? more : less);
const longerShorter = (d) => (d >= 0 ? 'longer' : 'shorter');
const spikes = (n) => `${n} spike${n === 1 ? '' : 's'}`;
const atHarvest = (run, key) => valueAt(run, key, harvestTime(run)) ?? 0;
const bothProducts = (run) => titer(run, 'ethanol') > 1 && titer(run, 'isobutanol') > 1;
/** "81.3 g/L ethanol", or both products when the strain makes both. */
const productText = (run, p = mainProduct(run)) => (bothProducts(run)
  ? `${fix(titer(run, 'ethanol'), 1)} g/L ethanol + ${fix(titer(run, 'isobutanol'), 1)} g/L isobutanol`
  : `${fix(titer(run, p), 1)} g/L ${p}`);
const productSum = (run) => titer(run, 'ethanol') + titer(run, 'isobutanol');
/** g of product (both alcohols) per litre and hour of batch time. */
const productivity = (run) => (hours(run) > 0 ? productSum(run) / hours(run) : 0);
/** The product that takes most of the glycolysis capacity away at harvest. */
export function limitingProduct(run) {
  const inh = regulationAt(run, harvestTime(run))?.r1?.inhibition;
  if (!inh) return mainProduct(run);
  return (inh.isobutanol ?? 0) > (inh.ethanol ?? 0) ? 'isobutanol' : 'ethanol';
}

/**
 * One sentence for every run of an experiment whose batch time is not well
 * defined (harvestReport): the comparison of batch times and productivities
 * then rests on a harvest that the fifth digit of the charge decides.
 *
 * @param {object} labels  {ref, test, also} column names of the experiment
 * @param {object} runs    {ref, test, also} the runs (missing ones are skipped)
 * @returns {string[]}
 */
export function harvestCaveats(labels, runs) {
  const out = [];
  for (const key of ['ref', 'test', 'also']) {
    const hv = runs?.[key] ? harvestReport(runs[key]) : null;
    if (!hv?.ill) continue;
    const sum = (r) => (r.ethanol_titer ?? 0) + (r.isobutanol_titer ?? 0);
    const steady = Math.abs(sum(hv.high) - sum(hv.low)) <= 0.02 * Math.max(sum(hv.high), sum(hv.low));
    out.push(`The batch time of “${labels?.[key] ?? key}” is not well defined: ${hv.text} (this run gives ${fix(hv.tau, 1)} h). `
      + 'The model harvests when glucose, rounded to whole g/L, stops falling, and here glucose levels off right on a rounding boundary, so a change in the fifth digit of the charge moves the harvest. '
      + `Read the batch times and productivities of this comparison with that in mind${steady ? '; titers and yields hardly differ between these harvests' : ''}.`);
  }
  return out;
}

/** Comparison rows shown under every experiment: [{label, units, decimals, ref, test}]. */
export function comparison(ref, test) {
  const a = R(ref), b = R(test);
  const row = (label, key, units, decimals) => ({ label, units, decimals, ref: a[key] ?? null, test: b[key] ?? null });
  return [
    row('Ethanol titer', 'ethanol_titer', 'g/L', 1),
    row('Isobutanol titer', 'isobutanol_titer', 'g/L', 1),
    row('Ethanol yield', 'ethanol_yield', 'g/g', 3),
    row('Isobutanol yield', 'isobutanol_yield', 'g/g', 3),
    row('Batch time τ', 'tau', 'h', 1),
    row('Spikes used', 'n_spikes', '', 0),
    row('Cell density', 'cell_density', 'g/L', 1),
    row('Glucose left', 'glucose_residual', 'g/L', 1),
    row('Volume ratio', 'volume_ratio', '', 2),
  ];
}

export const EXPERIMENTS = [
  // ------------------------------------------------------------------ 1
  {
    id: 'batch_vs_fed',
    title: 'Batch or fed-batch?',
    summary: 'Take the sugar spikes away and run a plain batch from the same first charge.',
    intro: 'Know this first: the kinetic model has no substrate or osmotic inhibition. A high sugar level by itself does not slow these cells, so this experiment shows what feeding does to titer, batch time and productivity. It cannot show what very high sugar does to real yeast; the explanation comes back to that.',
    question: 'The plant charges the fermentor once, then tops the sugar up with small spikes of syrup each time it runs low (fed-batch). Take the spikes away: one charge, no feeding (a plain batch). What do the spikes buy, and at what price?',
    choices: [
      { id: 'tradeoff', text: 'More product per litre, but slowly: productivity (g/L/h) falls.' },
      { id: 'both', text: 'More product per litre at no cost in productivity.' },
      { id: 'nothing', text: 'Hardly anything: the batch ends at about the same titer either way.' },
    ],
    labels: { ref: 'Fed-batch (plant)', test: 'Batch: no spikes', also: 'Batch: all sugar at once' },
    // only where the spikes are actually eaten: a batch that stalls with sugar left shows no contrast
    applies: ({ baseRun }) => (R(baseRun).n_spikes ?? 0) >= 1 && (R(baseRun).glucose_residual ?? 0) < 5 && sugarLoading(R(baseRun)) > 0,
    reference: () => ({}),
    test: () => ({ 'feeding.max_n_spikes': 0 }),
    // the same total sugar in one charge: equal to the fed-batch in this model, not in a real yeast
    also: ({ refRun }) => ({ 'feeding.max_n_spikes': 0, 'feeding.target_conc': sugarLoading(R(refRun)) }),
    next: 'volume_guard',
    lookAt: { chart: 'main', text: 'Follow the product curve: the two batches run together until the plain batch is out of sugar; the fed-batch then climbs on slowly, spike after spike.' },
    outcome(ref, test) {
      const dT = rel(productSum(ref), productSum(test));
      if (dT <= 0.03) return 'nothing';
      return rel(productivity(ref), productivity(test)) < -0.03 ? 'tradeoff' : 'both';
    },
    explain(ref, test, also) {
      const a = R(ref), b = R(test);
      const dP = productSum(ref) - productSum(test), dTau = a.tau - b.tau;
      const The = a.n_spikes === 1 ? 'The spike' : 'The spikes';
      const out = [
        `Plain batch: ${productText(test)} after ${fix(b.tau, 1)} h, ${fix(productivity(test), 2)} g/L/h. `
        + `Fed-batch: ${spikes(a.n_spikes)} raised the sugar from ${fix(sugarLoading(b), 0)} to ${fix(sugarLoading(a), 0)} g per litre of final broth (and the broth volume by ${fix((a.volume_ratio - 1) * 100, 0)} %); ${productText(ref)} after ${fix(a.tau, 1)} h, ${fix(productivity(ref), 2)} g/L/h.`,
      ];
      const dProd = rel(productivity(ref), productivity(test));
      const loss = (run) => regulationAt(run, harvestTime(run))?.r1?.inhibition?.total ?? 0;
      if (rel(productSum(ref), productSum(test)) <= 0.03) {
        out.push(`${The} changed the titer by only ${pct(Math.abs(rel(productSum(ref), productSum(test))), 1)}: the cells could not use the extra sugar (${fix(a.glucose_residual, 0)} g/L glucose left at harvest).`);
      } else if (dProd < -0.03) {
        out.push(`${The} bought ${fix(dP, 1)} g/L more product and cost ${fix(dTau, 1)} h: the plain batch made its ${fix(productSum(test), 1)} g/L in ${fix(b.tau, 1)} h, the extra ${fix(dP, 1)} g/L took ${dTau > b.tau ? 'even longer' : `another ${fix(dTau, 1)} h`}. `
          + `That product is made late, against product inhibition: by the fed-batch's harvest ${pct(loss(ref), 0)} of the glycolysis capacity is switched off (plain batch at its harvest: ${pct(loss(test), 0)}). Feeding raises the titer and pays for it in fermentor time.`);
      } else {
        const pyr = atHarvest(test, 'pyruvate');
        out.push(`${The} bought ${fix(dP, 1)} g/L more product in ${fix(dTau, 1)} h more, fast enough that productivity did not fall (${fix(productivity(test), 2)} → ${fix(productivity(ref), 2)} g/L/h): this strain still works well at the higher titer.`
          + (pyr > 5 ? ` The plain batch was also harvested with ${fix(pyr, 0)} g/L pyruvate not yet converted (the batch time is read when glucose runs out); feeding gave the later steps time to catch up.` : ''));
      }
      if (also) {
        const c = R(also);
        const same = Math.abs(rel(productSum(also), productSum(ref))) <= 0.03;
        out.push(`What the model leaves out: charge all that sugar at once (${fix(peak(also, 'glucose').value, 0)} g/L at the start) and it gives ${productText(also)} after ${fix(c.tau, 1)} h, `
          + `${same ? 'the same titer as the fed-batch' : `against ${productText(ref)} for the fed-batch`}, because nothing in it penalises a high sugar level. `
          + 'A real yeast would add osmotic stress: at very high sugar it grows more slowly, diverts carbon to glycerol and can stall. That is a main reason real plants feed in spikes, and this lab cannot show it.');
      }
      out.push('Feeding has a second price, volume: every spike dilutes the broth. The experiment “A spike feed that is too dilute” shows it.');
      return out;
    },
  },
  // ------------------------------------------------------------------ 2
  {
    id: 'aeration',
    title: 'What does stage-1 aeration buy?',
    summary: 'Switch the air off after half an hour instead of growing cells first.',
    question: 'The plant blows air through the broth for the first hours, then stops. Switch the air off after half an hour instead. What do you lose?',
    choices: [
      { id: 'cells', text: 'Cells: fewer of them, so a slower batch or less product.' },
      { id: 'nothing', text: 'Nothing that matters: yeast ferments without air anyway.' },
      { id: 'yield', text: 'Yield: without air more sugar ends up as CO₂.' },
    ],
    labels: { ref: 'With stage-1 air (plant)', test: 'Air off after 0.5 h' },
    applies: ({ base }) => !(base.aeration.stage_1_max_time !== null && base.aeration.stage_1_max_time <= 0.5),
    reference: () => ({}),
    test: () => ({ 'aeration.stage_1_max_time': 0.5 }),
    lookAt: { chart: 'cells', text: 'Open the “Cells” chart: the cell density at the end of aeration decides how fast the rest of the batch runs.' },
    outcome(ref, test) {
      const p = mainProduct(ref);
      const dTau = rel(hours(test), hours(ref)), dT = rel(titer(test, p), titer(ref, p));
      const dX = rel(R(test).cell_density, R(ref).cell_density);
      // fewer cells that cost neither time nor product are no loss
      if (dTau <= 0.03 && dT >= -0.02) return 'nothing';
      if (dX < -0.03 || dTau > 0.03 || dT < -0.02) return 'cells';
      return rel(yieldOf(test, p), yieldOf(ref, p)) < -0.01 ? 'yield' : 'other';
    },
    explain(ref, test) {
      const p = mainProduct(ref);
      const a = R(ref), b = R(test);
      const out = [
        `With air until ${fix(a.aeration_end, 1)} h the culture took up ${fix(a.cumulative_O2, 0)} mmol O₂ per litre and ended with ${fix(a.cell_density, 1)} g/L cells. Without it: ${fix(b.cell_density, 1)} g/L cells.`,
        `Product: ${fix(titer(ref, p), 1)} → ${fix(titer(test, p), 1)} g/L ${p}; batch time ${fix(a.tau, 1)} → ${fix(b.tau, 1)} h; spikes used ${a.n_spikes} → ${b.n_spikes}.`,
      ];
      const dy = yieldOf(test, p) - yieldOf(ref, p);
      if (rel(hours(test), hours(ref)) <= 0.03 && rel(titer(test, p), titer(ref, p)) >= -0.02) {
        out.push(`In this scenario the thinner culture costs neither time nor product (yield ${fix(yieldOf(ref, p), 3)} → ${fix(yieldOf(test, p), 3)} g/g): the batch is held back by product inhibition, not by the number of cells. Compare a strain that makes ethanol only: there the air decides how many spikes the culture can use.`);
        return out;
      }
      out.push(dy > 0.0005
        ? `The yield rose from ${fix(yieldOf(ref, p), 3)} to ${fix(yieldOf(test, p), 3)} g/g: with air, part of the sugar is respired to CO₂ and built into extra cells instead of product. The plant pays that price for a culture dense enough to finish the batch.`
        : `The yield moved from ${fix(yieldOf(ref, p), 3)} to ${fix(yieldOf(test, p), 3)} g/g. Air costs some sugar (respiration, extra cells) but the denser culture uses the sugar before the product stops it.`);
      return out;
    },
  },
  // ------------------------------------------------------------------ 3
  {
    id: 'product_ceiling',
    title: 'What caps the titer?',
    summary: 'Allow many more spikes, then make the strain more tolerant.',
    question: 'Allow the plant many more sugar spikes than it uses. The batch still stops at about the same titer. What is in the way?',
    choices: [
      { id: 'product', text: 'The product itself: it inhibits the cells before the extra sugar is used.' },
      { id: 'time', text: 'Time: the batch is simply too short.' },
      { id: 'oxygen', text: 'Oxygen: the cells run out of air.' },
    ],
    labels: { ref: 'More spikes allowed', test: 'Same, strain half as sensitive' },
    applies: () => true,
    reference: ({ base }) => ({ 'feeding.max_n_spikes': Math.max(50, base.feeding.max_n_spikes) }),
    test: ({ scenario, base, refRun }) => ({
      'feeding.max_n_spikes': Math.max(50, base.feeding.max_n_spikes),
      ...leverPatch(LEVER_BY_ID[limitingProduct(refRun) === 'isobutanol' ? 'inhib_isobutanol' : 'inhib_ethanol'], scenario, 0.5),
    }),
    lookAt: { chart: 'pathway', text: 'Open the pathway view at harvest and read the inhibition on glycolysis (r1).' },
    outcome(ref, test) {
      return rel(productSum(test), productSum(ref)) > 0.05 || R(test).n_spikes > R(ref).n_spikes ? 'product' : 'other';
    },
    explain(ref, test) {
      const q = limitingProduct(ref);
      const a = R(ref), b = R(test);
      const allowed = ref.inputs?.feeding?.max_n_spikes;
      const loss = regulationAt(ref, harvestTime(ref)).r1.inhibition;
      const out = [
        `With ${allowed ?? 'many'} spikes allowed the batch used ${a.n_spikes}: with more, sugar was still left at the time limit, so the plant took them back. It ends at ${productText(ref)}.`,
        `At that point product inhibition has removed ${pct(loss.total, 0)} of the glycolysis capacity (${q} alone: ${pct(loss[q], 0)}). The cells are not short of sugar or time; they are poisoned by what they make.`,
      ];
      const d = rel(productSum(test), productSum(ref));
      const pyr = atHarvest(test, 'pyruvate');
      if (d > 0.05) {
        out.push(`A strain half as sensitive to ${q} used ${spikes(b.n_spikes)} and reached ${productText(test)} in ${fix(b.tau, 1)} h. Titer is a property of the strain's tolerance; feeding can only use what the strain allows.`);
      } else if (b.n_spikes > a.n_spikes) {
        out.push(`A strain half as sensitive to ${q} kept eating: ${spikes(b.n_spikes)} instead of ${a.n_spikes}, so the product was the limit. But it is harvested at ${productText(test)}, no higher: `
          + (pyr > 5 ? `when the glucose ran out, ${fix(pyr, 0)} g/L pyruvate was still waiting to be converted. ` : 'the extra sugar did not end up as product. ')
          + 'Lifting one limit hands the batch to the next one, here the steps after glycolysis.');
      } else {
        out.push(`Halving the sensitivity to ${q} did not raise the titer here (${productText(test)}): in this scenario another step limits the batch. Look for an intermediate that piles up in the pathway view.`);
      }
      return out;
    },
  },
  // ------------------------------------------------------------------ 4
  {
    id: 'ehrlich_on',
    title: 'Switch on the isobutanol pathway',
    summary: 'Give the ethanol strain the five enzymes that lead from pyruvate to isobutanol.',
    question: 'Give this ethanol strain the five enzymes that turn pyruvate into isobutanol: three borrowed from valine biosynthesis (ALS, KARI, DHAD) and the two Ehrlich steps (KDC, ADH). Where does the sugar go now?',
    choices: [
      { id: 'split', text: 'It splits: part to isobutanol, part still to ethanol.' },
      { id: 'all_ibo', text: 'Nearly all of it to isobutanol.' },
      { id: 'none', text: 'Still nearly all to ethanol.' },
    ],
    labels: { ref: 'Ethanol strain (plant)', test: 'With the isobutanol pathway' },
    applies: ({ base, baseRun, plantData }) => !(base.parameters.k_13 > 0 && titer(baseRun, 'isobutanol') > 1) && !!donor(plantData),
    reference: () => ({}),
    test: ({ plantData }) => {
      const d = donor(plantData).kinetics.parameters;
      return Object.fromEntries(['k_13', 'k_14', 'k_15', 'k_16', 'k_17'].map((k) => [P(k), d[k]]));
    },
    lookAt: { chart: 'pathway', text: 'Open the pathway view: pyruvate now has two exits, Pdc (r3) to ethanol and ALS (r13) to isobutanol.' },
    outcome(ref, test) {
      const yi = yieldOf(test, 'isobutanol'), ye = yieldOf(test, 'ethanol');
      const share = yi + ye > 0 ? yi / (yi + ye) : 0;
      return share > 0.85 ? 'all_ibo' : share < 0.15 ? 'none' : 'split';
    },
    explain(ref, test) {
      const a = R(ref), b = R(test);
      const share = b.isobutanol_yield / Math.max(1e-12, b.isobutanol_yield + b.ethanol_yield);
      const out = [
        `Before: ${fix(a.ethanol_titer, 1)} g/L ethanol, no isobutanol. After: ${fix(b.ethanol_titer, 1)} g/L ethanol and ${fix(b.isobutanol_titer, 1)} g/L isobutanol; ${pct(share, 0)} of the product mass is isobutanol.`,
        'Pdc (r3) and ALS (r13) compete for the same pyruvate, so the split is set by their capacities and affinities, not by the feeding.',
      ];
      const left = b.glucose_residual;
      out.push(left > 5
        ? `The batch stopped with ${fix(left, 0)} g/L glucose unused after ${spikes(b.n_spikes)} (before: ${a.n_spikes}). Isobutanol is far more toxic per gram than ethanol, so the same feeding strategy now overloads the cells. A co-producing strain needs its own feeding strategy.`
        : `Combined yield: ${fix(a.combined_yield, 3)} → ${fix(b.combined_yield, 3)} g/g; batch time ${fix(a.tau, 1)} → ${fix(b.tau, 1)} h. Isobutanol is far more toxic per gram than ethanol, which is why the batch slows down.`);
      return out;
    },
  },
  {
    id: 'ehrlich_off',
    title: 'Knock out the isobutanol branch',
    summary: 'Set the ALS capacity to zero in the co-producing strain.',
    question: 'Knock out ALS, the entry of the isobutanol pathway (k₁₃ = 0), in this co-producing strain. What happens to the pyruvate it used to take?',
    choices: [
      { id: 'ethanol', text: 'The ethanol branch takes it: more ethanol, a faster batch.' },
      { id: 'pile', text: 'It piles up: the ethanol branch of this strain cannot take it all.' },
      { id: 'nothing', text: 'Little changes.' },
    ],
    labels: { ref: 'Co-producer (plant)', test: 'ALS knocked out' },
    applies: ({ base, baseRun }) => base.parameters.k_13 > 0 && titer(baseRun, 'isobutanol') > 1,
    reference: () => ({}),
    test: () => ({ [P('k_13')]: 0 }),
    lookAt: { chart: 'intermediates', text: 'Open the “Intermediates” chart and watch pyruvate.' },
    outcome(ref, test) {
      const pa = peak(ref, 'pyruvate').value, pb = peak(test, 'pyruvate').value;
      if (pb > 5 && pb > 3 * pa) return 'pile';
      return rel(yieldOf(test, 'ethanol'), yieldOf(ref, 'ethanol')) > 0.2 ? 'ethanol' : 'nothing';
    },
    explain(ref, test) {
      const a = R(ref), b = R(test);
      const pa = peak(ref, 'pyruvate'), pb = peak(test, 'pyruvate');
      const out = [
        `Ethanol at harvest: ${fix(a.ethanol_titer, 1)} → ${fix(b.ethanol_titer, 1)} g/L; isobutanol: ${fix(a.isobutanol_titer, 1)} → ${fix(b.isobutanol_titer, 1)} g/L; batch time ${fix(a.tau, 1)} → ${fix(b.tau, 1)} h.`,
        `Pyruvate peaked at ${sig(pb.value, 3)} g/L (before: ${sig(pa.value, 3)} g/L).`,
      ];
      out.push(pb.value > 5 && pb.value > 3 * pa.value
        ? 'This strain was tuned to share pyruvate between two branches, so its Pdc capacity (r3) is too small to take the whole glycolytic flux. The batch time is read off when GLUCOSE runs out; at that moment much of the carbon still sits in pyruvate. Capacities have to be balanced along a pathway, not maximised one by one.'
        : 'Here Pdc (r3) had enough spare capacity to take the freed pyruvate. Without the toxic isobutanol the cells also stay active longer.');
      return out;
    },
  },
  // ------------------------------------------------------------------ 5
  {
    id: 'oxygen_transfer',
    title: 'Starve the culture of oxygen',
    summary: 'Cut the oxygen-transfer coefficient kLa to a tenth.',
    question: 'Cut the oxygen-transfer coefficient kLa to a tenth (a poor sparger, or weak mixing). What changes during the aerated stage?',
    choices: [
      { id: 'limited', text: 'Respiration is throttled: the cells want more oxygen than the vessel delivers.' },
      { id: 'nothing', text: 'Nothing: the cells never needed that much oxygen.' },
      { id: 'dead', text: 'The culture dies.' },
    ],
    labels: { ref: 'kLa as in the plant', test: 'kLa ÷ 10' },
    // offered only where a tenth of the plant's transfer capacity is less than the culture asks for:
    // a culture that hardly respires (the isobutanol-yield strain) would give a null result
    applies: ({ base, baseRun }) => {
      const end = R(baseRun).aeration_end ?? 0;
      if (!(base.parameters.kLa > 0) || end <= 1 || !baseRun.series?.OUR_demand) return false;
      const demand = peak({ ...baseRun, events: { ...baseRun.events, tau: end } }, 'OUR_demand').value;
      return demand > 1.1 * (baseRun.series.OTR_max?.[0] ?? Infinity) / 10;
    },
    reference: () => ({}),
    test: ({ base }) => ({ [P('kLa')]: base.parameters.kLa / 10 }),
    lookAt: { chart: 'oxygen', text: 'Open the “Oxygen” chart: demand against the transfer limit OTRmax = kLa·C*.' },
    outcome(ref, test) {
      const end = R(test).aeration_end ?? harvestTime(test);
      const f = trough(test, 'f_O2', Math.max(0, end - 2 * (test.t[1] - test.t[0]))).value;
      if ((R(test).cell_density ?? 0) < 0.05 * (R(ref).cell_density ?? 0)) return 'dead';
      return f < 0.95 ? 'limited' : 'nothing';
    },
    explain(ref, test) {
      const a = R(ref), b = R(test);
      const end = b.aeration_end ?? harvestTime(test);
      const dt = test.t[1] - test.t[0];
      const f = trough(test, 'f_O2', Math.max(0, end - 2 * dt));
      const otr = test.series.OTR_max?.[0], otrRef = ref.series.OTR_max?.[0];
      const demand = peak({ ...test, events: { ...test.events, tau: end } }, 'OUR_demand').value;
      const out = [
        `The vessel can transfer at most OTRmax = kLa·C* = ${fix(otr, 1)} mmol O₂/L/h (plant: ${fix(otrRef, 0)}). The cells asked for up to ${fix(demand, demand < 10 ? 1 : 0)} mmol/L/h during aeration.`,
      ];
      out.push(f.value < 0.95
        ? `Demand passed supply, and the model scales respiration and oxygen-dependent growth down to what the vessel delivers: the factor f_O2 fell to ${fix(f.value, 2)} around ${fix(f.t, 1)} h. Growth does not stop, because ${pct(test.inputs?.parameters?.anaerobic_growth_mult ?? 0.75, 0)} of it needs no oxygen in this model.`
        : 'Supply still covered the demand at every moment (f_O2 stayed at 1), so nothing changed. Oxygen transfer only matters when the culture is dense and respiring fast.');
      out.push(`Cells at harvest: ${fix(a.cell_density, 1)} → ${fix(b.cell_density, 1)} g/L; air ran until ${fix(a.aeration_end, 1)} → ${fix(b.aeration_end, 1)} h; batch time ${fix(a.tau, 1)} → ${fix(b.tau, 1)} h. In a real vessel kLa is bought with agitator power and air flow: this is where the fermentor's compressor and motor come from.`);
      return out;
    },
  },
  // ------------------------------------------------------------------ 6
  {
    id: 'volume_guard',
    title: 'A spike feed that is too dilute',
    summary: 'Feed spikes only 5 % more concentrated than the target.',
    question: 'Make the spike feed only 5 % more concentrated than the glucose target (instead of the syrup the plant uses) and allow at least 20 spikes. What happens to the working volume?',
    choices: [
      { id: 'explodes', text: 'It explodes: every spike adds a large volume.' },
      { id: 'slightly', text: 'It grows a little more than before.' },
      { id: 'same', text: 'Nothing: a spike is a spike.' },
    ],
    labels: { ref: 'Concentrated feed (plant)', test: 'Feed 5 % above target' },
    statuses: ['ok', 'volume_ratio_exceeded'],
    applies: ({ base }) => base.feeding.target_conc < base.feeding.spike_conc / 1.06,
    reference: () => ({}),
    test: ({ base }) => ({
      'feeding.spike_conc': base.feeding.target_conc * 1.05,
      'feeding.max_n_spikes': Math.max(20, base.feeding.max_n_spikes),
    }),
    lookAt: { chart: 'volume', text: 'Open the “Volume and feed” chart.' },
    outcome(ref, test) {
      const vb = R(test).volume_ratio, va = R(ref).volume_ratio ?? 1;
      if (test.status === 'volume_ratio_exceeded' || vb > 3) return 'explodes';
      return vb > va * 1.05 ? 'slightly' : 'same';
    },
    explain(ref, test) {
      const frac = (run) => {
        const f = run.inputs?.feeding;
        return f ? (f.target_conc - f.threshold_conc) / (f.spike_conc - f.target_conc) : NaN;
      };
      const vb = R(test).volume_ratio;
      const out = [
        `A spike must lift glucose from the threshold back to the target. The volume it adds is V·(target − threshold)/(feed − target): ${pct(frac(ref), 1)} of the broth per spike with the plant's feed, ${pct(frac(test), 0)} with the dilute one.`,
      ];
      if (test.status === 'volume_ratio_exceeded') {
        out.push(Number.isFinite(vb)
          ? `After ${spikes(R(test).n_spikes)} the broth would be ${vb >= 100 ? sig(vb, 2) : fix(vb, 1)} times its starting volume. The plant rejects any strategy above 20-fold: the vessel would have to start almost empty.`
          : 'The volume grows without bound, and the run is abandoned. The plant rejects any strategy above 20-fold: the vessel would have to start almost empty.');
      } else {
        out.push(vb > 3
          ? `After only ${spikes(R(test).n_spikes)} the broth is ${fix(vb, 1)} times its starting volume (plant: ${fix(R(ref).volume_ratio, 2)}-fold): the vessel would have to start ${pct(1 / vb, 0)} full. The run passes the plant's 20-fold guard only because product inhibition stopped it this early.`
          : `Here the batch used only ${spikes(R(test).n_spikes)} (product inhibition stopped it first), so the volume grew ${fix(vb, 2)}-fold (plant: ${fix(R(ref).volume_ratio, 2)}-fold) and stays under the plant's 20-fold limit.`);
      }
      out.push('This is why the spike feed is concentrated syrup, and why the plant spends steam on an evaporator to make it.');
      return out;
    },
  },
  // ------------------------------------------------------------------ 7
  {
    id: 'tau_outcome',
    title: 'Why the batch time is an outcome',
    summary: 'Ten times more yeast in the inoculum.',
    question: 'Start with ten times more yeast. How much shorter is the batch?',
    choices: [
      { id: 'little', text: 'Hardly: only the start-up is quicker; the long tail stays.' },
      { id: 'half', text: 'About half the time.' },
      { id: 'tenth', text: 'About a tenth of the time.' },
    ],
    labels: { ref: 'Inoculum as in the plant', test: 'Inoculum × 10' },
    applies: () => true,
    reference: () => ({}),
    test: ({ base }) => ({ 'initial.x': base.initial.x * 10 }),
    lookAt: { chart: 'cells', text: 'Open the “Cells” chart: the two curves run in parallel, shifted in time.' },
    outcome(ref, test) {
      const r = hours(test) / hours(ref);
      return r < 0.2 ? 'tenth' : r < 0.6 ? 'half' : 'little';
    },
    explain(ref, test) {
      const a = R(ref), b = R(test);
      const mu = peak(ref, 'mu').value;
      const out = [
        `Ten times the yeast, and the batch time went from ${fix(a.tau, 1)} to ${fix(b.tau, 1)} h: ${fix(Math.abs(b.tau - a.tau), 1)} h ${longerShorter(b.tau - a.tau)} (${pct(Math.abs(rel(b.tau, a.tau)), 0)}).`,
      ];
      const airMoved = (a.aeration_end ?? 0) - (b.aeration_end ?? 0);
      if (mu > 0) {
        out.push(`Early on the cells multiply exponentially, at up to μ = ${fix(mu, 2)} 1/h in this run. Ten times more cells save the time the culture needs for one ten-fold increase: ln(10)/μ ≈ ${fix(Math.log(10) / mu, 1)} h at that rate, more where growth is slower.`
          + (airMoved > 0.05 ? ` You can see it in the aeration: the air went off at ${fix(b.aeration_end, 1)} h instead of ${fix(a.aeration_end, 1)} h.` : ''));
      }
      // "ran longer" is only said of batch times that are well defined
      const shaky = harvestReport(ref)?.ill || harvestReport(test)?.ill;
      out.push((b.tau > a.tau
        ? (shaky ? 'After that head start nothing more is gained. '
          : `After that head start nothing more is gained; here the rest of the batch even ran ${fix(b.tau - a.tau + Math.max(0, airMoved), 1)} h longer. `)
        : 'The long part of the batch is the product-inhibited tail, and the inoculum does not change it. ')
        + `The titer is unchanged (${productText(ref)} → ${productText(test)}). Nobody sets the batch time: it is read off the simulation as the moment glucose bottoms out, and the plant sizes its fermentors from it (see “Plant”).`);
      return out;
    },
  },
  // ------------------------------------------------------------------ 8
  {
    id: 'faster_glycolysis',
    title: 'Titer, rate or yield?',
    summary: 'Double the glycolysis capacity of the strain.',
    question: 'Double the glycolysis capacity: the cells can take up sugar twice as fast. Which changes most?',
    choices: [
      { id: 'rate', text: 'Rate: a much shorter batch; titer and yield barely move.' },
      { id: 'titer', text: 'Titer: much more product per litre.' },
      { id: 'worse', text: 'It backfires: product or time is lost.' },
      { id: 'little', text: 'Little: glycolysis capacity is not what limits this strain.' },
    ],
    labels: { ref: 'Strain as in the plant', test: 'Glycolysis × 2' },
    applies: () => true,
    reference: () => ({}),
    test: ({ scenario }) => leverPatch(LEVER_BY_ID.glycolysis, scenario, 2),
    lookAt: { chart: 'intermediates', text: 'Open the “Intermediates” chart: a pool that piles up shows the step that cannot keep pace.' },
    outcome(ref, test) {
      const p = mainProduct(ref);
      const dT = rel(titer(test, p), titer(ref, p)), dTau = rel(hours(test), hours(ref));
      const dY = rel(yieldOf(test, p), yieldOf(ref, p));
      if (dT < -0.1 || dY < -0.1) return 'worse';
      if (dT > 0.1) return 'titer';
      if (dTau < -0.15) return 'rate';
      return dTau > 0.1 ? 'worse' : 'little';
    },
    explain(ref, test) {
      const p = mainProduct(ref);
      const a = R(ref), b = R(test);
      const dT = rel(titer(test, p), titer(ref, p)), dTau = rel(hours(test), hours(ref));
      const dY = rel(yieldOf(test, p), yieldOf(ref, p));
      const out = [
        `Batch time ${fix(a.tau, 1)} → ${fix(b.tau, 1)} h; ${p} ${fix(titer(ref, p), 1)} → ${fix(titer(test, p), 1)} g/L; yield ${fix(yieldOf(ref, p), 3)} → ${fix(yieldOf(test, p), 3)} g/g; spikes used ${a.n_spikes} → ${b.n_spikes}.`,
      ];
      const pyr = peak(test, 'pyruvate').value, pyrRef = peak(ref, 'pyruvate').value;
      if (dT < -0.1 || dY < -0.1) {
        if (pyr > 5 && pyr > 2 * pyrRef) {
          out.push(`The faster glycolysis outran the steps behind it: pyruvate piled up to ${sig(pyr, 3)} g/L (before: ${sig(pyrRef, 3)} g/L), and at harvest, when glucose is gone, that carbon is not yet product. A capacity is only worth as much as the next step can take.`);
        } else {
          out.push(`No intermediate piled up, yet ${pct(Math.abs(dY), 0)} of the yield is gone. `
            + (b.n_spikes > a.n_spikes ? `The faster strain pulled in ${spikes(b.n_spikes)} instead of ${a.n_spikes}, and the extra sugar ` : 'The sugar ')
            + (b.glucose_residual > 5 ? `was partly left unused (${fix(b.glucose_residual, 0)} g/L at the time limit)` : 'was shared out differently')
            + `: ethanol ${fix(a.ethanol_titer, 1)} → ${fix(b.ethanol_titer, 1)} g/L, isobutanol ${fix(a.isobutanol_titer, 1)} → ${fix(b.isobutanol_titer, 1)} g/L, cells ${fix(a.cell_density, 1)} → ${fix(b.cell_density, 1)} g/L. Speeding up one step shifts every split behind it.`);
        }
      } else if (dTau < -0.15) {
        out.push(`Glycolysis sets the pace of the whole pathway, so the batch time responds strongly (${pct(Math.abs(dTau), 0)} shorter). The yield is fixed by where the carbon goes (stoichiometry and the split at pyruvate), and the titer by how much product the cells tolerate, so those two move ${Math.abs(dT) < 0.1 ? 'little' : `less (${p} ${moreLess(dT, 'up', 'down')} ${pct(Math.abs(dT), 0)})`}.`);
      } else {
        const loss = regulationAt(ref, harvestTime(ref)).r1.inhibition.total;
        out.push(`${dTau > 0.05 ? `The batch got ${pct(dTau, 0)} longer, not shorter` : `The batch time changed by only ${pct(Math.abs(dTau), 0)}`}: in this strain glycolysis capacity is not what holds the batch back. By harvest, product inhibition has switched off ${pct(loss, 0)} of that capacity anyway, so adding more of it changes little.`);
      }
      out.push('Titer, rate and yield are three different outcomes with three different causes. That is why the case study optimises them separately.');
      return out;
    },
  },
];

/** A scenario of the data whose strain has the isobutanol pathway (r13..r17) on: the donor of the "switch on" experiment. */
function donor(plantData) {
  const all = plantData?.scenarios ?? {};
  const on = (s) => s?.kinetics?.parameters?.k_13 > 0 && s.kinetics.parameters.k_14 > 0;
  return on(all.B) ? all.B : Object.values(all).find(on) ?? null;
}

export const EXPERIMENT_BY_ID = Object.fromEntries(EXPERIMENTS.map((e) => [e.id, e]));

/** Statuses an experiment's runs may end with (default: 'ok' only). */
export const allowedStatuses = (experiment) => experiment.statuses ?? ['ok'];
