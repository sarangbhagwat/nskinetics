// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Exercises on the plant data. Plain data and pure functions, no DOM.
//
// Schema (extends README section 3 "exercises"):
//
// EXERCISES = [{
//   id, title,
//   course: one of the COURSES keys in units.js,
//   level: 1 (first course) | 2 (core course) | 3 (design project),
//   type: 'numeric' (default) | 'choice',
//   scenario?: scenarioId          the exercise is always posed in this scenario
//                                  (the UI switches to it, or renders with it)
//   scenarios?: [scenarioId]       the exercise may be posed in any of these
//                                  (default: the active scenario if listed)
//   focus?: unitId                 the unit the 3D view should show
//   prompt: text with {{placeholders}} (see placeholders.js)
//   data: [{label, path, filters?, units}]
//                                  values to show the student; `path` is a
//                                  placeholder path, `filters` a filter chain
//                                  such as 't/h | sig4' (default 'sig4')
//   given?: [text]                 constants the student may use (not from the data)
//
//   numeric only:
//   answer: {compute(data, scenarioId) -> number, units, tolerance}
//                                  tolerance is relative: |x/answer - 1| <= tolerance
//   solve(data, scenarioId) -> {steps: [text], answer: number}
//                                  the worked solution; steps are plain text
//                                  with numbers already filled in;
//                                  solve(...).answer === answer.compute(...)
//   solution(data, scenarioId) -> text   the same steps joined into one
//                                  paragraph (README's `solution`, as a function)
//
//   choice only:
//   choices: [{id, text, feedback}], answer: {choice: id},
//   solution: text (may contain placeholders)
//
//   hints: [text]                  1-3 hints, shown one at a time
// }]
//
// `data` passed to compute/solve is the parsed data/plant_data.json; values
// are read through `getter` (placeholders.js), which throws when a path does
// not resolve, so a missing value can never produce a silent wrong answer.
// The answer is always what the student should get from the shown data and
// the stated constants; the worked solution then compares it with the full
// simulation result where that teaches something.

import { getter, fmt } from './placeholders.js';

const R = 8.314; // kJ/(kmol K)
const H_PER_Y = (data) => data.meta.operating_hours;

/** Build a numeric exercise from one `calc(v, data, sc) -> {value, steps}`. */
function numeric(def) {
  const { calc, units, tolerance = 0.02, ...rest } = def;
  return {
    type: 'numeric',
    ...rest,
    answer: {
      units,
      tolerance,
      compute: (data, sc) => calc(getter(data, sc), data, sc).value,
    },
    solve: (data, sc) => {
      const r = calc(getter(data, sc), data, sc);
      return { steps: r.steps, answer: r.value };
    },
    solution: (data, sc) => calc(getter(data, sc), data, sc).steps.join(' '),
  };
}

/** Fresh-water inlets, the inspector's rule (src/ui/metrics.js plantMetrics):
 * boundary inlets, liquid, >= 99 wt % water, not supplied by the process water center. */
function freshWaterInlets(data, sc) {
  const S = data.scenarios[sc];
  return data.streams.filter((s) => !s.source && s.sink && !s.supplied_by).map((s) => ({ id: s.id, x: S.streams[s.id] }))
    .filter(({ x }) => x && x.F_mass > 0 && x.phase === 'l' && (x.comp?.Water ?? 0) / x.F_mass >= 0.99)
    .map(({ id, x }) => ({ id, water: x.comp.Water }))
    .sort((a, b) => b.water - a.water);
}

/** BioSTEAM's tray rule: actual = ceil((f - 0.5)/E) + ceil((N - f + 0.5)/E), f from the top. */
function actualTrays(N, f, E) {
  return Math.ceil((f - 0.5) / E - 1e-9) + Math.ceil((N - f + 0.5) / E - 1e-9);
}

/** Middle of the interval of E that reproduces the actual tray count (as the distillation lab does). */
function effectiveEfficiency(N, f, Na) {
  const ok = [];
  for (let i = 1; i <= 2000; i++) if (actualTrays(N, f, i / 2000) === Na) ok.push(i / 2000);
  return ok.length ? 0.5 * (ok[0] + ok[ok.length - 1]) : N / Na;
}

const f3 = (x) => fmt(x, 'sig3');
const f4 = (x) => fmt(x, 'sig4');
const pct = (x, n = 1) => fmt(x, `%${n}`);

export const EXERCISES = [
  // ============================================================ balances
  numeric({
    id: 'ethanol-per-tonne',
    title: 'Ethanol per tonne of corn',
    course: 'balances', level: 1,
    scenarios: ['A', 'B', 'opt_PI_TRY_informed'],
    focus: 'V513',
    prompt: 'How many kilograms of ethanol (the ethanol contained in the fuel-ethanol product, excluding the denaturant) does the plant make per tonne of corn it receives? This is the basis of the inspector\'s ethanol yield.',
    data: [
      { label: 'Corn feed', path: 'stream.corn.F_mass', units: 'kg/h' },
      { label: 'Ethanol in the fuel-ethanol product', path: 'stream.ethanol.comp.Ethanol', units: 'kg/h' },
      { label: 'Fuel-ethanol product stream (denatured)', path: 'stream.ethanol.F_mass', units: 'kg/h' },
    ],
    hints: ['Both flows are per hour, so their ratio is per hour too.', 'Divide kg/h of ethanol contained by t/h of corn.'],
    units: 'kg/t', tolerance: 0.01,
    calc: (v) => {
      const corn = v('stream.corn.F_mass'), eth = v('stream.ethanol.comp.Ethanol'), denat = v('stream.ethanol.F_mass');
      const x = eth / (corn / 1000);
      return {
        value: x,
        steps: [
          `Corn: ${f4(corn)} kg/h = ${f4(corn / 1000)} t/h.`,
          `Ethanol per tonne = ${f4(eth)} / ${f4(corn / 1000)} = ${fmt(x, '1f')} kg/t (the inspector shows the same as ${fmt(x / 1000, '3f')} kg/kg of corn).`,
          `On the denatured product stream it would be ${f4(denat)} / ${f4(corn / 1000)} = ${fmt(denat / (corn / 1000), '1f')} kg/t: state the basis whenever you quote a yield.`,
          'A US dry mill makes about 2.8–2.9 gal of denatured ethanol per bushel (25.4 kg), i.e. roughly 330 kg/t on that basis; an engineered co-producer makes less ethanol because part of the sugar goes to isobutanol.',
        ],
      };
    },
  }),

  numeric({
    id: 'starch-to-ethanol',
    title: 'How close to theoretical is the plant?',
    course: 'balances', level: 2,
    scenario: 'A',
    focus: 'V406',
    prompt: 'Starch hydrolyses to glucose (C₆H₁₀O₅ + H₂O → C₆H₁₂O₆) and glucose ferments to ethanol (C₆H₁₂O₆ → 2 C₂H₅OH + 2 CO₂). What percentage of the theoretical ethanol from the starch in the corn does the plant recover as anhydrous ethanol?',
    data: [
      { label: 'Starch in the corn', path: 'stream.corn.comp.Starch', units: 'kg/h' },
      { label: 'Ethanol in the anhydrous product', path: 'stream.ethanol_product.comp.Ethanol', units: 'kg/h' },
    ],
    given: ['M(starch unit C₆H₁₀O₅) = 162.14 g/mol', 'M(glucose) = 180.16 g/mol', 'M(ethanol) = 46.07 g/mol'],
    hints: ['Convert starch to glucose with 180.16/162.14.', 'One glucose gives two ethanol: 2·46.07/180.16 = 0.511 g/g.'],
    units: '%', tolerance: 0.01,
    calc: (v) => {
      const st = v('stream.corn.comp.Starch'), et = v('stream.ethanol_product.comp.Ethanol');
      const glu = st * 180.16 / 162.14;
      const theo = glu * 2 * 46.07 / 180.16;
      const x = 100 * et / theo;
      return {
        value: x,
        steps: [
          `Glucose equivalent of the starch: ${f4(st)} × 180.16/162.14 = ${f4(glu)} kg/h.`,
          `Theoretical ethanol: ${f4(glu)} × 0.5114 = ${f4(theo)} kg/h.`,
          `Recovered: ${f4(et)} / ${f4(theo)} = ${fmt(x, '1f')} %.`,
          'The gap is sugar that went to yeast cells, glycerol-like by-products, CO₂ from respiration and acetate, sugar left unfermented, and ethanol lost in separation.',
        ],
      };
    },
  }),

  numeric({
    id: 'vent-ethanol-recovery',
    title: 'How much vent ethanol does the scrubber catch?',
    course: 'balances', level: 1,
    scenario: 'A',
    focus: 'V409',
    prompt: 'What percentage of the ethanol in the fermentor vent gas does the scrubber return to the beer?',
    data: [
      { label: 'Ethanol in the fermentor vent', path: 'stream.fermentation_vent.comp.Ethanol', units: 'kg/h' },
      { label: 'Ethanol in the scrubber bottoms', path: 'stream.s42.comp.Ethanol', units: 'kg/h' },
    ],
    hints: ['Recovery = ethanol in the liquid out / ethanol in the gas in.'],
    units: '%', tolerance: 0.005,
    calc: (v) => {
      const a = v('stream.fermentation_vent.comp.Ethanol'), b = v('stream.s42.comp.Ethanol');
      const x = 100 * b / a;
      return {
        value: x,
        steps: [
          `Recovery = ${f4(b)} / ${f4(a)} = ${fmt(x, '1f')} %.`,
          'The model sends all of the alcohol in the vent to the bottoms: the scrubber is an idealized splitter with complete capture. A real scrubber with a water-to-gas molar ratio of 2 and about six stages would recover about 99 % of the ethanol (Kremser equation).',
        ],
      };
    },
  }),

  numeric({
    id: 'dryer-water-balance',
    title: 'Water removed by the DDGS dryer',
    course: 'balances', level: 2,
    scenario: 'A',
    focus: 'D610',
    prompt: 'From the water entering with the wet DDGS blend and the water left in the dried solids, how much water (t/h) does the drum dryer evaporate?',
    data: [
      { label: 'Water in the dryer feed', path: 'stream.s73.comp.Water', units: 'kg/h' },
      { label: 'Water in the dried DDGS', path: 'stream.s74.comp.Water', units: 'kg/h' },
      { label: 'Dried DDGS flow', path: 'stream.s74.F_mass', units: 'kg/h' },
    ],
    hints: ['Water out with the gas = water in − water left in the solids.'],
    units: 't/h', tolerance: 0.01,
    calc: (v) => {
      const a = v('stream.s73.comp.Water'), b = v('stream.s74.comp.Water'), d = v('stream.s74.F_mass');
      const x = (a - b) / 1000;
      return {
        value: x,
        steps: [
          `Evaporated = ${f4(a)} − ${f4(b)} = ${f4(a - b)} kg/h = ${f3(x)} t/h.`,
          `Check the specification: ${f4(b)} / ${f4(d)} = ${pct(b / d)} moisture in the DDGS (target 10 %).`,
          `The dryer reports an evaporation of ${f4(v('unit.D610.design.Evaporation'))} kg/h. About 2.6 MJ of fuel heat per kg of water is a typical figure for a direct-fired dryer: that is why mechanical dewatering comes first.`,
        ],
      };
    },
  }),

  numeric({
    id: 'fresh-water-intensity',
    title: 'Fresh water per kilogram of alcohol',
    course: 'balances', level: 2,
    scenarios: ['A', 'B', 'opt_PI_TRY_informed'],
    focus: 'PWC901',
    prompt: 'Count as fresh water every liquid inlet to the plant that is at least 99 wt % water and is not supplied by the process water center (that water is recycled). How many kilograms of fresh water does the plant take in per kilogram of alcohol contained in the products, i.e. the ethanol and isobutanol in the product streams, excluding the denaturant and the little water they carry? This is the basis of the inspector\'s water-intake ratio. Then convert it to gallons of water per gallon of alcohol.',
    data: [
      { label: 'Cooling-tower make-up', path: 'stream.cooling_tower_makeup_water.F_mass', units: 'kg/h' },
      { label: 'Dilution water, initial-feed train', path: 'stream.dilution_water_1.F_mass', units: 'kg/h' },
      { label: 'Fire water', path: 'stream.fire_water.F_mass', units: 'kg/h' },
      { label: 'Process make-up water', path: 'stream.makeup_water.F_mass', units: 'kg/h' },
      { label: 'Boiler make-up', path: 'stream.boiler_makeup_water.F_mass', units: 'kg/h' },
      { label: 'Ethanol in the fuel-ethanol product', path: 'stream.ethanol.comp.Ethanol', units: 'kg/h' },
      { label: 'Fuel-ethanol product stream (denatured, for comparison)', path: 'stream.ethanol.F_mass', units: 'kg/h' },
      { label: 'Isobutanol in the isobutanol product', path: 'stream.isobutanol.comp.Isobutanol', units: 'kg/h' },
    ],
    given: ['Small water inlets (cleaning-in-place water, enzyme solutions, cooling-tower chemicals) add well under 1 %; the answer includes them.', 'Densities: water 0.998, ethanol 0.789, isobutanol 0.802 kg/L.'],
    hints: ['Add the water inlets, then divide by the ethanol plus isobutanol contained in the products (not the denatured product stream).', 'For gal/gal, convert each mass to a volume with its own density: the ratio is not the same as kg/kg.'],
    units: 'kg/kg', tolerance: 0.02,
    calc: (v, data, sc) => {
      const inlets = freshWaterInlets(data, sc);
      const w = inlets.reduce((a, x) => a + x.water, 0);
      const e = v('stream.ethanol.comp.Ethanol'), i = v('stream.isobutanol.comp.Isobutanol');
      const denat = v('stream.ethanol.F_mass');
      const x = w / (e + i);
      const galRatio = (w / 0.998) / (e / 0.789 + i / 0.802);
      const big = inlets.filter((s) => s.water >= 1000).map((s) => `${s.id} ${f4(s.water)}`).join(', ');
      const small = inlets.filter((s) => s.water < 1000).reduce((a, s) => a + s.water, 0);
      return {
        value: x,
        steps: [
          `Fresh water (kg/h): ${big}${small > 0 ? `, plus ${f3(small)} in small inlets` : ''}; total ${f4(w)} kg/h.`,
          `Alcohol contained in the products: ${f4(e)} kg/h ethanol + ${f4(i)} kg/h isobutanol = ${f4(e + i)} kg/h, so ${fmt(x, '2f')} kg of water per kg of alcohol.`,
          `Basis matters: dividing by the denatured fuel-ethanol stream (${f4(denat)} kg/h, which includes denaturant and some water) instead of the ethanol it contains would give ${fmt(w / (denat + i), '2f')} kg/kg. The inspector, like this answer, uses the alcohol contained.`,
          `By volume: (${f4(w)}/0.998 L/h) / (${f4(e)}/0.789 + ${f4(i)}/0.802 L/h) = ${fmt(galRatio, '2f')} gal of water per gal of alcohol; the kg/kg figure is ${fmt(x / galRatio, '2f')} times larger because water is denser than the alcohols.`,
          'Modern US dry mills report roughly 2.5–3 gal of water per gal of ethanol, most of it evaporated in the cooling tower. Two model features move this number: the cooling tower evaporates a fixed 1 % of the circulating water (likely an underestimate, see the cooling-tower exercise), and the dilution water of the fermentor feed is drawn fresh rather than from recycled process water.',
        ],
      };
    },
  }),

  // ============================================================ reaction
  numeric({
    id: 'yield-fraction-of-theoretical',
    title: 'Yield as a fraction of theoretical',
    course: 'reaction', level: 1,
    scenarios: ['A', 'B', 'opt_PI_TRY_informed'],
    focus: 'V406',
    prompt: 'The fermentation reports an ethanol yield of {{fermentation.results.ethanol_yield | 3f}} g per g of glucose added. What percentage of the stoichiometric maximum is that?',
    data: [{ label: 'Ethanol yield', path: 'fermentation.results.ethanol_yield', units: 'g/g', filters: '3f' }],
    given: ['C₆H₁₂O₆ → 2 C₂H₅OH + 2 CO₂', 'M(glucose) = 180.16, M(ethanol) = 46.07 g/mol'],
    hints: ['The maximum is 2·46.07/180.16 g/g.'],
    units: '%', tolerance: 0.01,
    calc: (v) => {
      const y = v('fermentation.results.ethanol_yield');
      const ymax = 2 * 46.07 / 180.16;
      const x = 100 * y / ymax;
      return {
        value: x,
        steps: [
          `Maximum: 2 × 46.07 / 180.16 = ${fmt(ymax, '4f')} g/g.`,
          `${fmt(y, '4f')} / ${fmt(ymax, '4f')} = ${fmt(x, '1f')} %.`,
          'Industrial corn-ethanol yeast reaches about 90–93 % of theoretical; the rest of the sugar builds cells, glycerol and CO₂ by respiration. In a co-producer, sugar sent to isobutanol also lowers the ethanol fraction.',
        ],
      };
    },
  }),

  numeric({
    id: 'volumetric-productivity',
    title: 'Volumetric productivity',
    course: 'reaction', level: 1,
    scenarios: ['A', 'B', 'opt_PI_TRY_informed'],
    focus: 'V406',
    prompt: 'The batch reaches an ethanol titer of {{fermentation.results.ethanol_titer | 1f}} g/L after {{fermentation.results.tau | 1f}} h. What is the average volumetric productivity?',
    data: [
      { label: 'Ethanol titer', path: 'fermentation.results.ethanol_titer', units: 'g/L', filters: '2f' },
      { label: 'Fermentation time τ', path: 'fermentation.results.tau', units: 'h', filters: '2f' },
    ],
    hints: ['Productivity = titer / time.'],
    units: 'g/L/h', tolerance: 0.01,
    calc: (v) => {
      const t = v('fermentation.results.ethanol_titer'), tau = v('fermentation.results.tau');
      const x = t / tau;
      return {
        value: x,
        steps: [
          `${fmt(t, '2f')} g/L / ${fmt(tau, '2f')} h = ${fmt(x, '3f')} g/L/h.`,
          'This is the package\'s definition (titer at τ divided by τ). It ignores the 3 h of turnaround per batch, which the fermentor sizing adds separately. Industrial corn-ethanol fermentations run at roughly 2 g/L/h (about 120–140 g/L in 50–70 h).',
        ],
      };
    },
  }),

  numeric({
    id: 'co2-to-ethanol-ratio',
    title: 'CO₂ per kilogram of ethanol',
    course: 'reaction', level: 2,
    scenario: 'A',
    focus: 'V406',
    prompt: 'Compute the mass ratio of CO₂ to ethanol leaving the fermentors (vent plus beer). Compare it with the ratio fixed by the fermentation stoichiometry.',
    data: [
      { label: 'CO₂ in the vent', path: 'stream.fermentation_vent.comp.CO2', units: 'kg/h' },
      { label: 'CO₂ dissolved in the beer', path: 'stream.fermentation_effluent.comp.CO2', units: 'kg/h' },
      { label: 'Ethanol in the vent', path: 'stream.fermentation_vent.comp.Ethanol', units: 'kg/h' },
      { label: 'Ethanol in the beer', path: 'stream.fermentation_effluent.comp.Ethanol', units: 'kg/h' },
    ],
    given: ['M(CO₂) = 44.01, M(ethanol) = 46.07 g/mol'],
    hints: ['Add the two outlets for each species.', 'Stoichiometry gives one CO₂ per ethanol, so 44.01/46.07 = 0.955 kg/kg.'],
    units: 'kg/kg', tolerance: 0.01,
    calc: (v) => {
      const c = v('stream.fermentation_vent.comp.CO2') + v('stream.fermentation_effluent.comp.CO2');
      const e = v('stream.fermentation_vent.comp.Ethanol') + v('stream.fermentation_effluent.comp.Ethanol');
      const x = c / e;
      return {
        value: x,
        steps: [
          `CO₂ out: ${f4(c)} kg/h; ethanol out: ${f4(e)} kg/h.`,
          `Ratio: ${f4(c)} / ${f4(e)} = ${fmt(x, '3f')} kg/kg, against 0.955 from stoichiometry.`,
          'In the model the CO₂ is not computed from a reaction: the fermentor sets it to close the carbon balance, CO₂ = carbon in − carbon in every other outlet chemical (nskinetics/units/fermentation.py, _finalize_effluent). So the ratio above 0.955 measures all carbon the kinetics release as CO₂ without ethanol: respiration in the aerobic stage, the CO₂ of acetate and biomass formation, and any carbon the kinetic model does not assign to an outlet chemical.',
        ],
      };
    },
  }),

  numeric({
    id: 'fermentation-heat',
    title: 'Heat released by fermentation',
    course: 'reaction', level: 2,
    scenario: 'A',
    focus: 'V406',
    prompt: 'The heat of reaction of C₆H₁₂O₆ → 2 C₂H₅OH + 2 CO₂ is about −69 kJ per mol of glucose (glucose solid, ethanol liquid, CO₂ gas, 25 °C). Estimate the heat the fermentors must reject, in MW, from the ethanol they make.',
    data: [
      { label: 'Ethanol in the vent', path: 'stream.fermentation_vent.comp.Ethanol', units: 'kg/h' },
      { label: 'Ethanol in the beer', path: 'stream.fermentation_effluent.comp.Ethanol', units: 'kg/h' },
    ],
    given: ['ΔH_r = −69.1 kJ/mol glucose = −34.6 kJ/mol ethanol', 'M(ethanol) = 46.07 g/mol'],
    hints: ['Convert ethanol to kmol/h, then multiply by 34.6 MJ/kmol.', '1 MW = 3.6 × 10⁶ kJ/h.'],
    units: 'MW', tolerance: 0.02,
    calc: (v) => {
      const e = v('stream.fermentation_vent.comp.Ethanol') + v('stream.fermentation_effluent.comp.Ethanol');
      const n = e / 46.07;
      const x = n * 34550 / 3.6e6;
      const duty = Math.abs(v('unit.V406.design.Reactor duty')) / 3.6e6;
      return {
        value: x,
        steps: [
          `Ethanol: ${f4(e)} kg/h = ${f4(n)} kmol/h.`,
          `Heat: ${f4(n)} × 34 550 kJ/kmol = ${f4(n * 34550)} kJ/h = ${f3(x)} MW.`,
          `The model reports a reactor duty of ${f3(duty)} MW. The model also accounts for heat of the growth and by-product reactions, heats of solution, and the part of the fed mass that the kinetic model does not map to any outlet chemical (its mass-balance residual), so a gap of some tens of percent is not surprising. Either way the heat must go to chilled water because the broth is held at 32 °C.`,
        ],
      };
    },
  }),

  numeric({
    id: 'spike-volume-growth',
    title: 'How much do the spikes grow the batch?',
    course: 'reaction', level: 3,
    scenario: 'A',
    focus: 'V406',
    prompt: 'Each glucose spike starts when glucose falls to S_th and adds feed at concentration S_f until the broth is back at S_t. Assume every spike starts exactly at the threshold. By what factor has the broth volume grown after all the spikes of this batch?',
    data: [
      { label: 'Threshold S_th', path: 'feeding.threshold_conc', units: 'g/L', filters: '2f' },
      { label: 'Target S_t', path: 'feeding.target_conc', units: 'g/L', filters: '2f' },
      { label: 'Spike-feed glucose S_f', path: 'kinetics.spike.feed_conc', units: 'g/L', filters: '1f' },
      { label: 'Spikes fired', path: 'fermentation.results.n_spikes', units: '', filters: '0f' },
    ],
    hints: [
      'A glucose balance over one spike: V·S_th + ΔV·S_f = (V + ΔV)·S_t.',
      'So ΔV/V = (S_t − S_th)/(S_f − S_t), and each spike multiplies the volume by 1 + ΔV/V.',
    ],
    units: '-', tolerance: 0.01,
    calc: (v) => {
      const th = v('feeding.threshold_conc'), tg = v('feeding.target_conc');
      const sf = v('kinetics.spike.feed_conc'), n = v('fermentation.results.n_spikes');
      const r1 = 1 + (tg - th) / (sf - tg);
      const x = r1 ** n;
      return {
        value: x,
        steps: [
          `One spike: 1 + (${fmt(tg, '2f')} − ${fmt(th, '2f')}) / (${fmt(sf, '1f')} − ${fmt(tg, '2f')}) = ${fmt(r1, '5f')}.`,
          `After ${fmt(n, '0f')} spikes: ${fmt(r1, '5f')}^${fmt(n, '0f')} = ${fmt(x, '4f')}.`,
          `The model reports a final volume ratio of ${fmt(v('fermentation.results.volume_ratio'), '4f')}. Any difference comes from the spikes being triggered on a time grid, slightly below the threshold. The concentrated spike feed keeps the volume growth small, which is what lets fed-batch reach high titers in a vessel of fixed size.`,
        ],
      };
    },
  }),

  numeric({
    id: 'carbon-to-products',
    title: 'Sugar to products in a co-producer',
    course: 'reaction', level: 3,
    scenario: 'opt_PI_TRY_informed',
    focus: 'V406',
    prompt: 'The maximum yields from glucose are 0.511 g/g for ethanol and 0.411 g/g for isobutanol (C₆H₁₂O₆ → C₄H₉OH + 2 CO₂ + H₂O). What percentage of the glucose added ends up in the two products, on a theoretical-yield basis?',
    data: [
      { label: 'Ethanol yield', path: 'fermentation.results.ethanol_yield', units: 'g/g', filters: '4f' },
      { label: 'Isobutanol yield', path: 'fermentation.results.isobutanol_yield', units: 'g/g', filters: '4f' },
    ],
    given: ['y_max(ethanol) = 0.5114 g/g', 'y_max(isobutanol) = 0.4114 g/g'],
    hints: ['Divide each yield by its maximum: that is the fraction of the glucose routed to that product.', 'Add the two fractions.'],
    units: '%', tolerance: 0.01,
    calc: (v) => {
      const ye = v('fermentation.results.ethanol_yield'), yi = v('fermentation.results.isobutanol_yield');
      const fe = ye / 0.5114, fi = yi / 0.4114;
      const x = 100 * (fe + fi);
      return {
        value: x,
        steps: [
          `Ethanol: ${fmt(ye, '4f')} / 0.5114 = ${pct(fe)} of the glucose.`,
          `Isobutanol: ${fmt(yi, '4f')} / 0.4114 = ${pct(fi)} of the glucose.`,
          `Together: ${fmt(x, '1f')} %. The rest built cells, by-products and CO₂ by respiration, or was not consumed.`,
          'Both pathways release two CO₂ per glucose and keep the other four carbons: ethanol as two C₂ molecules, isobutanol as one C₄ molecule plus one water. Carbon and electron yields are therefore the same (2/3 of the glucose carbon); only the mass yield differs, 0.411 against 0.511 g/g, because isobutanol (C₄H₁₀O, 74.12 g/mol) weighs less than two ethanols (92.14 g/mol): the water leaves the product.',
        ],
      };
    },
  }),

  // ============================================================ thermo
  numeric({
    id: 'jet-cooker-steam',
    title: 'Jet-cooker energy balance',
    course: 'thermo', level: 2,
    scenarios: ['A', 'B', 'opt_PI_TRY_informed'],
    focus: 'E313',
    prompt: 'The jet cooker heats the slurry by condensing live steam into it, adiabatically: ṁ_slurry·c_p·(T_out − T_in) = ṁ_steam·(h_steam − h_water(T_out)). Use a composition-weighted heat capacity for the slurry and the model\'s own steam enthalpy to compute the steam flow needed, in t/h.',
    data: [
      { label: 'Slurry flow', path: 'stream.s15.F_mass', units: 'kg/h' },
      { label: 'Water in the slurry', path: 'stream.s15.massfrac.Water', units: 'mass fraction', filters: '4f' },
      { label: 'Slurry inlet temperature', path: 'stream.s15.T', units: '°C', filters: 'C | 1f' },
      { label: 'Cooker outlet temperature', path: 'stream.s18.T', units: '°C', filters: 'C | 1f' },
      { label: 'Steam enthalpy (model, relative to liquid water at 25 °C)', path: 'stream.steam.H', units: 'kJ/h', filters: 'sig5' },
      { label: 'Steam flow (for h_steam = H/ṁ)', path: 'stream.steam.F_mass', units: 'kg/h' },
    ],
    given: [
      'Mean c_p of liquid water between 25 °C and the outlet: 4.286 kJ/(kg K) (steam tables: h_f(210 °C) − h_f(25 °C) = 897.7 − 104.8 = 792.9 kJ/kg over 185 K)',
      'c_p of the solids and oil (starch, fiber, protein, oil) ≈ 1.4 kJ/(kg K)',
      'h_water(T_out) relative to liquid at 25 °C = 4.286 × (T_out − 25 °C)',
    ],
    hints: ['c_p,slurry = w·4.286 + (1 − w)·1.4 with w the water mass fraction.', 'h_steam = H/ṁ of the steam stream; subtract the enthalpy the condensate keeps at the outlet temperature.'],
    units: 't/h', tolerance: 0.02,
    calc: (v) => {
      const m = v('stream.s15.F_mass'), w = v('stream.s15.massfrac.Water');
      const t1 = v('stream.s15.T'), t2 = v('stream.s18.T');
      const hs = v('stream.steam.H') / v('stream.steam.F_mass');
      const cp = w * 4.286 + (1 - w) * 1.4;
      const Q = m * cp * (t2 - t1);
      const hl = 4.286 * (t2 - 298.15);
      const x = Q / (hs - hl) / 1000;
      const sim = v('stream.steam.F_mass') / 1000;
      const xTables = Q / (2802.6 - 104.8 - hl) / 1000;
      return {
        value: x,
        steps: [
          `c_p = ${fmt(w, '4f')} × 4.286 + ${fmt(1 - w, '4f')} × 1.4 = ${fmt(cp, '3f')} kJ/(kg K).`,
          `Heat absorbed by the slurry: ${f4(m)} × ${fmt(cp, '3f')} × ${fmt(t2 - t1, '1f')} K = ${f4(Q)} kJ/h (${f3(Q / 3.6e6)} MW).`,
          `Steam gives up h_steam − h_water(T_out) = ${f4(hs)} − ${f4(hl)} = ${f4(hs - hl)} kJ/kg.`,
          `Steam needed: ${f4(Q)} / ${f4(hs - hl)} = ${fmt(x, '2f')} t/h; the simulation uses ${fmt(sim, '2f')} t/h.`,
          `Steam tables give a smaller h_steam for saturated steam at ${fmt(v('stream.steam.P') / 1e5, '1f')} bar: h_g = 2802.6 kJ/kg, i.e. ${f4(2802.6 - 104.8)} kJ/kg relative to liquid at 25 °C, ${pct(1 - (2802.6 - 104.8) / hs, 1)} below the model's value. With it the same balance needs ${fmt(xTables, '2f')} t/h. Property packages differ in latent heats and vapor enthalpies; check them against steam tables before trusting a utility balance.`,
          'Model artefact: the cooker outlet is kept liquid at half the steam pressure, below the saturation pressure of water at the outlet temperature (about 19 bar at 210 °C). A real cooker holds the mash under pressure in a hold tube and flashes it afterwards.',
        ],
      };
    },
  }),

  numeric({
    id: 'electricity-balance',
    title: 'How much natural gas is burned just for electricity?',
    course: 'thermo', level: 2,
    scenarios: ['A', 'B', 'opt_PI_TRY_informed'],
    focus: 'BT801',
    prompt: 'The boiler model computes electricity as W = η_TG·(η_B·Σ fuel LHV − Q_process steam) and adds natural gas until W equals the plant\'s electricity demand. Natural gas is the marginal fuel, so the gas burned only to make the electricity is the heat behind W divided by η_B·LHV. Compute it in t/h. Also check the turbine-condenser duty the rule implies.',
    data: [
      { label: 'Electricity produced W', path: 'unit.BT801.extra.electricity_produced', units: 'kW' },
      { label: 'Plant electricity consumption', path: 'tea.electricity.consumed', units: 'kW' },
      { label: 'Turbogenerator efficiency η_TG', path: 'unit.BT801.extra.turbogenerator_efficiency', units: '', filters: '2f' },
      { label: 'Boiler efficiency η_B', path: 'unit.BT801.extra.boiler_efficiency', units: '', filters: '2f' },
      { label: 'Natural gas to the boiler', path: 'unit.BT801.extra.natural_gas', units: 'kg/h' },
    ],
    given: ['LHV of methane = 50.0 MJ/kg', '1 kW = 3600 kJ/h'],
    hints: ['Heat to the turbine = W/η_TG.', 'Gas = (W/η_TG)/(η_B·LHV); the turbine condenser takes (1 − η_TG) of the heat to the turbine.'],
    units: 't/h', tolerance: 0.02,
    calc: (v) => {
      const W = v('unit.BT801.extra.electricity_produced'), etaT = v('unit.BT801.extra.turbogenerator_efficiency');
      const etaB = v('unit.BT801.extra.boiler_efficiency');
      const Qt = W * 3600 / etaT;
      const x = Qt / (etaB * 50000) / 1000;
      const cond = Qt * (1 - etaT);
      return {
        value: x,
        steps: [
          `Produced ${f4(W)} kW against ${f4(v('tea.electricity.consumed'))} kW consumed: net zero, as the rule forces.`,
          `Heat to the turbine: ${f4(W)} × 3600 / ${fmt(etaT, '2f')} = ${f4(Qt)} kJ/h; the turbine condenser takes ${fmt(1 - etaT, '2f')} of it, ${f4(cond)} kJ/h (the data report ${f4(Math.abs(v('unit.BT801.extra.turbine_condenser_duty')))} kJ/h).`,
          `Gas for power: ${f4(Qt)} / (${fmt(etaB, '2f')} × 50 000) = ${f4(x * 1000)} kg/h = ${fmt(x, '2f')} t/h of the ${fmt(v('unit.BT801.extra.natural_gas') / 1000, '2f')} t/h the boiler burns.`,
          `Model idealisation: the rule turns the extra gas into electricity at η_B·η_TG = ${pct(etaB * etaT, 0)}, and the remaining 15 % of the turbine heat goes to a condenser. In a real plant, power beyond what the back-pressure expansion to process-steam pressure gives, W = η_s·ṁ·(h_in − h_out,s), must come from condensing steam, at roughly 30–40 % efficiency, so making all of the plant's power on site would cost more gas than this. Zero net electricity is a modelling rule, not a design result.`,
        ],
      };
    },
  }),

  numeric({
    id: 'isothermal-compression',
    title: 'Compressing the fermentation air',
    course: 'thermo', level: 2,
    scenario: 'A',
    focus: 'K330',
    prompt: 'K330 compresses air isothermally. Compute the ideal isothermal work W = ṅ·R·T·ln(P₂/P₁) in kW.',
    data: [
      { label: 'Air flow', path: 'stream.atmospheric_air.F_mol', units: 'kmol/h' },
      { label: 'Air temperature', path: 'stream.atmospheric_air.T', units: 'K', filters: '2f' },
      { label: 'Inlet pressure', path: 'stream.atmospheric_air.P', units: 'bar', filters: 'bar | 4f' },
      { label: 'Outlet pressure', path: 'stream.pressurized_air.P', units: 'bar', filters: 'bar | sig4' },
    ],
    given: ['R = 8.314 kJ/(kmol K)', '1 kW = 3600 kJ/h'],
    hints: ['Keep ṅ in kmol/h, then divide by 3600.'],
    units: 'kW', tolerance: 0.02,
    calc: (v) => {
      const n = v('stream.atmospheric_air.F_mol'), T = v('stream.atmospheric_air.T');
      const p1 = v('stream.atmospheric_air.P'), p2 = v('stream.pressurized_air.P');
      const x = n * R * T * Math.log(p2 / p1) / 3600;
      const x3 = n * R * T * Math.log(3e5 / p1) / 3600;
      return {
        value: x,
        steps: [
          `ln(P₂/P₁) = ln(${f4(p2 / 1e5)} / ${f4(p1 / 1e5)}) = ${fmt(Math.log(p2 / p1), '3f')}.`,
          `W = ${f4(n)} × 8.314 × ${fmt(T, '1f')} × ${fmt(Math.log(p2 / p1), '3f')} / 3600 = ${f4(x)} kW.`,
          `The model\'s electricity, ${f4(v('unit.K330.power'))} kW, is larger: it divides the ideal work by the compressor and driver efficiencies.`,
          `Sparging a 10–20 m deep fermentor needs only about 2–3 bar. At 3 bar the same calculation gives ${f4(x3)} kW: the outlet pressure in this flowsheet is far above what aeration needs, and the electricity cost follows.`,
        ],
      };
    },
  }),

  numeric({
    id: 'mole-to-mass-fraction',
    title: 'Mole fraction to mass fraction',
    course: 'thermo', level: 1,
    scenario: 'A',
    focus: 'D202',
    prompt: 'The rectifier distillate is essentially ethanol and water, at an ethanol mole fraction of {{stream.D102_distillate.molfrac.Ethanol | 4f}}. Convert it to a mass fraction.',
    data: [{ label: 'Ethanol mole fraction', path: 'stream.D102_distillate.molfrac.Ethanol', units: '-', filters: '4f' }],
    given: ['M(ethanol) = 46.07, M(water) = 18.02 g/mol'],
    hints: ['Take 1 mol of mixture: mass of ethanol = x·46.07, mass of water = (1 − x)·18.02.'],
    units: '-', tolerance: 0.005,
    calc: (v) => {
      const x = v('stream.D102_distillate.molfrac.Ethanol');
      const w = x * 46.07 / (x * 46.07 + (1 - x) * 18.02);
      return {
        value: w,
        steps: [
          `w = ${fmt(x, '4f')}·46.07 / (${fmt(x, '4f')}·46.07 + ${fmt(1 - x, '4f')}·18.02) = ${fmt(w, '4f')}.`,
          `The stream's mass fraction in the data is ${fmt(v('stream.D102_distillate.massfrac.Ethanol'), '4f')} (it also carries traces of other compounds). Because water is light, a mole fraction well below the azeotrope (0.894) is already a high mass fraction.`,
        ],
      };
    },
  }),

  numeric({
    id: 'decanter-organic-wt',
    title: 'Composition of the decanter organic layer',
    course: 'thermo', level: 2,
    scenario: 'opt_PI_TRY_informed',
    focus: 'U202',
    prompt: 'The organic layer leaving the decanter has an isobutanol mole fraction of {{unit.U202.extra.organic_x_Isobutanol | 4f}}. Treating it as an isobutanol–water binary, what is its isobutanol mass fraction?',
    data: [{ label: 'Isobutanol mole fraction, organic layer', path: 'unit.U202.extra.organic_x_Isobutanol', units: '-', filters: '4f' }],
    given: ['M(isobutanol) = 74.12, M(water) = 18.02 g/mol'],
    hints: ['w = x·M₁ / (x·M₁ + (1 − x)·M₂).'],
    units: '-', tolerance: 0.01,
    calc: (v) => {
      const x = v('unit.U202.extra.organic_x_Isobutanol');
      const w = x * 74.12 / (x * 74.12 + (1 - x) * 18.02);
      return {
        value: w,
        steps: [
          `w = ${fmt(x, '4f')}·74.12 / (${fmt(x, '4f')}·74.12 + ${fmt(1 - x, '4f')}·18.02) = ${fmt(w, '4f')}.`,
          `The data gives ${fmt(v('unit.U202.extra.organic_w_Isobutanol'), '4f')}: the small difference is the ethanol that also dissolves in the organic layer.`,
          `The model's organic layer is ${pct(1 - x, 0)} water on a mole basis, yet mostly isobutanol by mass. Dortmund UNIFAC, which the model uses, gives an organic layer of about x_IBO ≈ 0.63–0.65 (≈ 87.5 wt % isobutanol). Measured data are about x_IBO ≈ 0.55 (16–17 wt % water at 20 °C), with about 8.5 wt % isobutanol in the aqueous layer: UNIFAC overpredicts the purity of the organic layer, so a real drying column has more water to remove.`,
        ],
      };
    },
  }),

  numeric({
    id: 'cooling-tower-evaporation',
    title: 'How much water should the cooling tower evaporate?',
    course: 'thermo', level: 2,
    scenario: 'A',
    focus: 'CT901',
    prompt: 'Nearly all of the heat a wet cooling tower rejects leaves as latent heat of evaporated water. Estimate the evaporation rate (t/h) from the tower duty.',
    data: [{ label: 'Cooling-tower duty', path: 'unit.CT901.extra.duty', units: 'MW', filters: 'abs | MW | sig4' }],
    given: ['Latent heat of water at about 30 °C: λ ≈ 2 430 kJ/kg', '1 MW = 3.6 × 10⁶ kJ/h'],
    hints: ['ṁ = Q/λ; convert MW to kJ/h first.'],
    units: 't/h', tolerance: 0.02,
    calc: (v) => {
      const Q = Math.abs(v('unit.CT901.extra.duty'));
      const x = Q / 2430 / 1000;
      const model = v('stream.cooling_tower_evaporation.F_mass') / 1000;
      return {
        value: x,
        steps: [
          `ṁ = ${f4(Q)} kJ/h / 2430 kJ/kg = ${f4(Q / 2430)} kg/h = ${f3(x)} t/h.`,
          `The model evaporates ${f3(model)} t/h: it sets evaporation to a fixed fraction (1 %) of the circulating water instead of an energy balance. Rules of thumb (about 0.15 % of circulation per °C of range) give a value close to Q/λ. Fresh-water use in the model is therefore likely understated.`,
        ],
      };
    },
  }),

  // ============================================================ transport
  numeric({
    id: 'pump-hydraulic-power',
    title: 'Hydraulic power of the slurry pump',
    course: 'transport', level: 1,
    scenario: 'A',
    focus: 'P311',
    prompt: 'Pump P311 raises the slurry to the jet-cooker pressure. Compute its hydraulic (ideal) power, P = Q·Δp, in kW.',
    data: [
      { label: 'Slurry volumetric flow Q', path: 'stream.s14.F_vol', units: 'm³/h' },
      { label: 'Suction pressure', path: 'unit.P311.extra.P_in', units: 'bar', filters: 'bar | 3f' },
      { label: 'Discharge pressure', path: 'unit.P311.extra.P_out', units: 'bar', filters: 'bar | 3f' },
    ],
    given: ['1 bar = 10⁵ Pa; 1 kW = 1000 W'],
    hints: ['Convert Q to m³/s and Δp to Pa: then Q·Δp is in W.'],
    units: 'kW', tolerance: 0.02,
    calc: (v) => {
      const Q = v('stream.s14.F_vol') / 3600;
      const dp = v('unit.P311.extra.P_out') - v('unit.P311.extra.P_in');
      const x = Q * dp / 1000;
      const eff = v('unit.P311.design.Efficiency');
      return {
        value: x,
        steps: [
          `Q = ${f4(v('stream.s14.F_vol'))} / 3600 = ${f4(Q)} m³/s; Δp = ${f4(dp / 1e5)} bar = ${f4(dp)} Pa.`,
          `P = ${f4(Q)} × ${f4(dp)} = ${f3(x * 1000)} W = ${f3(x)} kW.`,
          `BioSTEAM reports the same ideal power (${f3(v('unit.P311.design.Ideal power') * 0.7457)} kW) and divides it by a pump efficiency of ${fmt(eff, '2f')} (from a correlation in flow and power) to get ${f3(v('unit.P311.power'))} kW of electricity.`,
          'Careful with BioSTEAM\'s reported "Head": it is back-calculated from the shaft power, so ρ·g·Q·H with that head returns the shaft power, not the hydraulic power.',
        ],
      };
    },
  }),

  numeric({
    id: 'mash-cooler-area',
    title: 'Sizing the mash cooler',
    course: 'transport', level: 2,
    scenario: 'A',
    focus: 'E402',
    prompt: 'E402 cools the mash to fermentation temperature. From its duty, overall heat-transfer coefficient, log-mean temperature difference and LMTD correction factor, compute the heat-transfer area Q = U·A·F_t·ΔT_lm.',
    data: [
      { label: 'Duty', path: 'unit.E402.extra.duty', units: 'kJ/h', filters: 'abs | sig4' },
      { label: 'U', path: 'unit.E402.extra.U', units: 'kW/(m² K)', filters: 'sig3' },
      { label: 'ΔT_lm', path: 'unit.E402.extra.LMTD', units: 'K', filters: 'sig4' },
      { label: 'F_t', path: 'unit.E402.design.Fouling correction factor', units: '-', filters: 'sig3' },
    ],
    hints: ['Convert the duty to kW (divide by 3600).', 'A = Q/(U·F_t·ΔT_lm).'],
    units: 'm²', tolerance: 0.02,
    calc: (v) => {
      const Q = Math.abs(v('unit.E402.extra.duty')) / 3600;
      const U = v('unit.E402.extra.U'), dT = v('unit.E402.extra.LMTD');
      const ft = v('unit.E402.design.Fouling correction factor');
      const x = Q / (U * dT * ft);
      return {
        value: x,
        steps: [
          `Q = ${f4(Q)} kW.`,
          `A = ${f4(Q)} / (${f3(U)} × ${f3(ft)} × ${f4(dT)}) = ${f4(x)} m².`,
          `BioSTEAM's area is ${f4(v('unit.E402.extra.area'))} m². U and F_t are not computed: the corn flowsheet (biorefineries/corn/systems.py) sets U = 0.9937 kW/(m² K) and F_t = 0.95 for E402 explicitly. A detailed design would compute U from the film coefficients, the slurry's viscosity and its fouling.`,
        ],
      };
    },
  }),

  numeric({
    id: 'aeration-safety-factor',
    title: 'Air supply versus oxygen demand',
    course: 'transport', level: 1,
    scenario: 'A',
    focus: 'K330',
    prompt: 'Air is 21 mol % oxygen. Compare the oxygen supplied with the air to the stoichiometric oxygen the yeast consume during the aerobic stage. What is the ratio (safety factor)?',
    data: [
      { label: 'Air flow', path: 'kinetics.aeration.air_flow_kmol_per_h', units: 'kmol/h' },
      { label: 'Stoichiometric O₂ demand', path: 'kinetics.aeration.stoichiometric_O2_kmol_per_h', units: 'kmol/h' },
    ],
    hints: ['O₂ supplied = 0.21 × air.'],
    units: '-', tolerance: 0.01,
    calc: (v) => {
      const air = v('kinetics.aeration.air_flow_kmol_per_h'), o2 = v('kinetics.aeration.stoichiometric_O2_kmol_per_h');
      const x = 0.21 * air / o2;
      return {
        value: x,
        steps: [
          `O₂ supplied: 0.21 × ${f4(air)} = ${f4(0.21 * air)} kmol/h.`,
          `Ratio: ${f4(0.21 * air)} / ${f4(o2)} = ${fmt(x, '2f')}.`,
          'The design doubles the stoichiometric need because bubbles leave the broth before giving up all their oxygen (transfer efficiencies of 20–40 % are common in large fermentors). The kinetic model separately caps oxygen uptake with k_La·C*.',
        ],
      };
    },
  }),

  numeric({
    id: 'oxygen-transfer-capacity',
    title: 'Oxygen-transfer capacity',
    course: 'transport', level: 2,
    scenario: 'A',
    focus: 'V406',
    prompt: 'The kinetic model limits respiration by the vessel\'s maximum oxygen-transfer rate, OTR_max = k_La·C*, where C* is the dissolved-oxygen saturation concentration. Compute OTR_max in mmol O₂ per litre per hour.',
    data: [
      { label: 'k_La', path: 'kinetics.aeration.kLa', units: '1/h', filters: 'sig3' },
      { label: 'C* (O₂ saturation)', path: 'kinetics.aeration.C_O2_sat', units: 'mmol/L', filters: 'sig3' },
    ],
    hints: ['With the dissolved oxygen at zero, the driving force is the whole of C*.'],
    units: 'mmol/L/h', tolerance: 0.01,
    calc: (v) => {
      const k = v('kinetics.aeration.kLa'), c = v('kinetics.aeration.C_O2_sat');
      const x = k * c;
      return {
        value: x,
        steps: [
          `OTR_max = ${f3(k)} h⁻¹ × ${f3(c)} mmol/L = ${f3(x)} mmol/(L h).`,
          'Yeast respiring at about 8 mmol O₂ per g cells per hour would need this whole capacity at around 5 g/L of cells: oxygen transfer, not the yeast, then limits growth. Large bubble columns reach k_La of 100–300 h⁻¹. Air is sparged at the bottom mainly so that bubbles rise through the whole liquid: that maximises gas hold-up and bubble residence time (more interfacial area for longer). The higher hydrostatic pressure at the bottom raises C* only modestly and is a secondary effect.',
        ],
      };
    },
  }),

  // ============================================================ separations
  numeric({
    id: 'scrubber-liquid-to-gas',
    title: 'Scrubber liquid-to-gas ratio',
    course: 'separations', level: 1,
    scenario: 'A',
    focus: 'V409',
    prompt: 'Compute the molar liquid-to-gas ratio L/G of the vent scrubber.',
    data: [
      { label: 'Wash water', path: 'stream.scrubber_water.F_mol', units: 'kmol/h' },
      { label: 'Vent gas', path: 'stream.fermentation_vent.F_mol', units: 'kmol/h' },
    ],
    hints: ['L/G = wash water / vent gas, both in kmol/h.'],
    units: 'mol/mol', tolerance: 0.01,
    calc: (v) => {
      const L = v('stream.scrubber_water.F_mol'), G = v('stream.fermentation_vent.F_mol');
      const x = L / G;
      return {
        value: x,
        steps: [
          `L/G = ${f4(L)} / ${f4(G)} = ${fmt(x, '2f')}.`,
          'The absorption factor A = L/(m·G) with m = γ∞·P_sat/P. For ethanol at 30–35 °C, P_sat ≈ 0.105–0.138 bar and γ∞ ≈ 5–7, so m ≈ 0.5–1 and A ≈ 2–4. For isobutanol (P_sat ≈ 0.02 bar, γ∞ ≈ 50) m ≈ 1 and A ≈ 2, the design case. With A = 2 and six stages the Kremser equation gives about 99 % recovery; the model itself captures 100 % (an idealised splitter).',
        ],
      };
    },
  }),

  numeric({
    id: 'ethanol-recovery',
    title: 'Overall ethanol recovery',
    course: 'separations', level: 1,
    scenario: 'A',
    focus: 'U201',
    prompt: 'What fraction of the ethanol made in the fermentors leaves in the anhydrous ethanol product?',
    data: [
      { label: 'Ethanol in the beer', path: 'stream.fermentation_effluent.comp.Ethanol', units: 'kg/h' },
      { label: 'Ethanol in the vent', path: 'stream.fermentation_vent.comp.Ethanol', units: 'kg/h' },
      { label: 'Ethanol in the anhydrous product', path: 'stream.ethanol_product.comp.Ethanol', units: 'kg/h' },
    ],
    hints: ['Ethanol made = beer + vent.'],
    units: '%', tolerance: 0.005,
    calc: (v) => {
      const made = v('stream.fermentation_effluent.comp.Ethanol') + v('stream.fermentation_vent.comp.Ethanol');
      const p = v('stream.ethanol_product.comp.Ethanol');
      const x = 100 * p / made;
      return {
        value: x,
        steps: [
          `Made: ${f4(made)} kg/h. Product: ${f4(p)} kg/h.`,
          `Recovery: ${fmt(x, '2f')} %.`,
          'The losses are ethanol in the stillage, the stripper bottoms and the sieve losses. The column models are specified by key-component recoveries in distillate and bottoms, which is why the overall recovery is high.',
        ],
      };
    },
  }),

  numeric({
    id: 'beer-column-steam',
    title: 'Beer-column steam per kilogram of ethanol',
    course: 'separations', level: 2,
    scenario: 'A',
    focus: 'D201',
    prompt: 'How much reboiler heat does the beer column use per kilogram of ethanol it sends overhead? Give MJ/kg.',
    data: [
      { label: 'Reboiler duty', path: 'unit.D201.extra.reboiler_duty', units: 'kJ/h' },
      { label: 'Ethanol in the distillate', path: 'stream.D101_distillate.comp.Ethanol', units: 'kg/h' },
    ],
    hints: ['Divide kJ/h by kg/h, then by 1000.'],
    units: 'MJ/kg', tolerance: 0.01,
    calc: (v) => {
      const Q = v('unit.D201.extra.reboiler_duty'), e = v('stream.D101_distillate.comp.Ethanol');
      const x = Q / e / 1000;
      return {
        value: x,
        steps: [
          `${f4(Q)} kJ/h / ${f4(e)} kg/h = ${f3(x)} MJ/kg.`,
          'Basis: this is per kg of ethanol in the beer-column distillate, a column-level ratio; the inspector\'s plant-level heating ratio divides all process heating by the alcohol contained in the products instead.',
          'Compare with ethanol\'s lower heating value, 26.8 MJ/kg. The duty scales with the water boiled up, which scales with the broth flow per kg of ethanol: doubling the titer roughly halves it. That is the energy argument for high-titer fermentation.',
        ],
      };
    },
  }),

  numeric({
    id: 'rectifier-condenser',
    title: 'Rectifier condenser duty',
    course: 'separations', level: 2,
    scenario: 'A',
    focus: 'D202',
    prompt: 'The rectifier has a partial condenser: the distillate leaves as vapor and only the reflux is condensed. Estimate the condenser duty from the reflux ratio and the distillate flow.',
    data: [
      { label: 'Reflux ratio R', path: 'unit.D202.design.Reflux', units: '-', filters: 'sig4' },
      { label: 'Distillate', path: 'stream.D102_distillate.F_mol', units: 'kmol/h' },
    ],
    given: ['Heat of vaporization of the ethanol-rich top mixture ≈ 39 000 kJ/kmol'],
    hints: ['Reflux flow L = R·D.', 'Q = L·ΔH_vap; convert kJ/h to MW.'],
    units: 'MW', tolerance: 0.02,
    calc: (v) => {
      const Rr = v('unit.D202.design.Reflux'), D = v('stream.D102_distillate.F_mol');
      const x = Rr * D * 39000 / 3.6e6;
      return {
        value: x,
        steps: [
          `L = ${f4(Rr)} × ${f4(D)} = ${f4(Rr * D)} kmol/h.`,
          `Q = ${f4(Rr * D)} × 39 000 = ${f4(Rr * D * 39000)} kJ/h = ${f3(x)} MW.`,
          `The model reports ${f3(Math.abs(v('unit.D202.extra.condenser_duty')) / 3.6e6)} MW. A total condenser would also condense the distillate, (R + 1)·D instead of R·D.`,
        ],
      };
    },
  }),

  numeric({
    id: 'tray-efficiency',
    title: 'Theoretical stages, actual trays and tray efficiency',
    course: 'separations', level: 2,
    scenarios: ['A', 'B', 'opt_PI_TRY_informed'],
    focus: 'D201',
    prompt: 'What is the overall ratio of theoretical stages to actual trays, N/N_actual, of the beer column? Then explain why this ratio is not exactly the tray efficiency the design used.',
    data: [
      { label: 'Theoretical stages N', path: 'unit.D201.design.Theoretical stages', units: '', filters: '0f' },
      { label: 'Theoretical feed stage (from the top)', path: 'unit.D201.design.Theoretical feed stage', units: '', filters: '0f' },
      { label: 'Actual trays', path: 'unit.D201.design.Actual stages', units: '', filters: '0f' },
    ],
    hints: ['Divide N by the actual trays.', 'BioSTEAM converts each section separately and rounds each up: N_actual = ceil((f − 0.5)/E) + ceil((N − f + 0.5)/E).'],
    units: '%', tolerance: 0.01,
    calc: (v) => {
      const N = v('unit.D201.design.Theoretical stages'), f = v('unit.D201.design.Theoretical feed stage');
      const Na = v('unit.D201.design.Actual stages');
      const x = 100 * N / Na;
      const E = effectiveEfficiency(N, f, Na);
      return {
        value: x,
        steps: [
          `N/N_actual = ${fmt(N, '0f')} / ${fmt(Na, '0f')} = ${fmt(x, '1f')} %.`,
          'Two conventions make this ratio smaller than the efficiency BioSTEAM used. First, N counts the points of the McCabe–Thiele staircase, which is one more than the number of equilibrium steps (Fenske-type counts compare with N − 1). Second, BioSTEAM splits the column at the feed and rounds each section up separately: N_actual = ceil((f − 0.5)/E_rect) + ceil((N − f + 0.5)/E_strip), with E from the O\'Connell correlation for each section.',
          `A single efficiency that reproduces ${fmt(Na, '0f')} trays with that rule is E ≈ ${pct(E, 0)}; the distillation lab reports the same two numbers (efficiency ${pct(E, 0)}, N/actual ${pct(N / Na, 0)}).`,
          'Beer columns also need wide tray spacing and fouling-tolerant trays because of the solids, which the efficiency does not capture.',
        ],
      };
    },
  }),

  numeric({
    id: 'evaporator-economy',
    title: 'Steam economy of the stillage evaporator',
    course: 'separations', level: 1,
    scenario: 'A',
    focus: 'Ev607',
    prompt: 'The steam economy is kilograms of water evaporated per kilogram of steam. Compute it for the five-effect evaporator.',
    data: [
      { label: 'Water evaporated (condensate)', path: 'stream.s70.F_mass', units: 'kg/h' },
      { label: 'Steam to the first effect', path: 'unit.Ev607.hu.low_pressure_steam.flow', units: 'kmol/h' },
    ],
    given: ['M(water) = 18.02 kg/kmol'],
    hints: ['Convert the steam from kmol/h to kg/h.'],
    units: 'kg/kg', tolerance: 0.01,
    calc: (v) => {
      const w = v('stream.s70.F_mass'), s = v('unit.Ev607.hu.low_pressure_steam.flow') * 18.02;
      const x = w / s;
      return {
        value: x,
        steps: [
          `Steam: ${f4(v('unit.Ev607.hu.low_pressure_steam.flow'))} × 18.02 = ${f4(s)} kg/h.`,
          `Economy: ${f4(w)} / ${f4(s)} = ${fmt(x, '2f')} kg/kg.`,
          'An N-effect evaporator approaches an economy of about N, less the heat needed to bring the feed to boiling and the rise of boiling point in each effect.',
        ],
      };
    },
  }),

  numeric({
    id: 'decanter-lever-rule',
    title: 'Lever rule in the decanter',
    course: 'separations', level: 3,
    scenario: 'opt_PI_TRY_informed',
    focus: 'U202',
    prompt: 'Treat the decanter feed as an isobutanol–water binary. Using the lever rule with the feed and the two layer compositions, what fraction of the feed (mole basis) goes to the organic layer?',
    data: [
      { label: 'Feed isobutanol mole fraction z', path: 'stream.s91.molfrac.Isobutanol', units: '-', filters: '4f' },
      { label: 'Aqueous layer x_aq', path: 'unit.U202.extra.aqueous_x_Isobutanol', units: '-', filters: '4f' },
      { label: 'Organic layer x_org', path: 'unit.U202.extra.organic_x_Isobutanol', units: '-', filters: '4f' },
    ],
    hints: ['Isobutanol balance: z = φ·x_org + (1 − φ)·x_aq.', 'φ = (z − x_aq)/(x_org − x_aq).'],
    units: '-', tolerance: 0.03,
    calc: (v) => {
      const z = v('stream.s91.molfrac.Isobutanol');
      const xa = v('unit.U202.extra.aqueous_x_Isobutanol'), xo = v('unit.U202.extra.organic_x_Isobutanol');
      const x = (z - xa) / (xo - xa);
      const actual = v('stream.S301_organic.F_mol') / v('stream.s91.F_mol');
      return {
        value: x,
        steps: [
          `φ = (${fmt(z, '4f')} − ${fmt(xa, '4f')}) / (${fmt(xo, '4f')} − ${fmt(xa, '4f')}) = ${fmt(x, '4f')}.`,
          `The simulation sends ${fmt(actual, '4f')} of the feed moles to the organic layer. Any difference comes from the ethanol in the feed: the real system is ternary, and ethanol distributes between the layers.`,
        ],
      };
    },
  }),

  numeric({
    id: 'ro-water-recovery',
    title: 'Reverse-osmosis recovery',
    course: 'separations', level: 1,
    scenario: 'A',
    focus: 'S704',
    prompt: 'What percentage of the water fed to reverse osmosis leaves as permeate?',
    data: [
      { label: 'Permeate', path: 'stream.RO_treated_water.F_mass', units: 'kg/h' },
      { label: 'Brine', path: 'stream.brine.F_mass', units: 'kg/h' },
    ],
    hints: ['Feed = permeate + brine.'],
    units: '%', tolerance: 0.002,
    calc: (v) => {
      const p = v('stream.RO_treated_water.F_mass'), b = v('stream.brine.F_mass');
      const x = 100 * p / (p + b);
      return {
        value: x,
        steps: [
          `${f4(p)} / (${f4(p)} + ${f4(b)}) = ${fmt(x, '1f')} %.`,
          'The model fixes this recovery. Real RO on treated wastewater is usually limited to 75–90 % by scaling and osmotic pressure of the concentrate, so the model\'s brine flow is optimistic.',
        ],
      };
    },
  }),

  // ============================================================ design
  numeric({
    id: 'bare-module-factor',
    title: 'Bare-module factor of the beer column',
    course: 'design', level: 1,
    scenario: 'A',
    focus: 'D201',
    prompt: 'The installed (bare-module) cost includes the purchased equipment plus its installation: piping, instruments, foundations, labour. What is the ratio of installed to purchase cost for the beer column?',
    data: [
      { label: 'Installed cost', path: 'unit.D201.installed_cost', units: '$', filters: 'sig4' },
      { label: 'Purchase cost', path: 'unit.D201.purchase_cost', units: '$', filters: 'sig4' },
    ],
    hints: ['F_BM = installed / purchase.'],
    units: '-', tolerance: 0.01,
    calc: (v) => {
      const a = v('unit.D201.installed_cost'), b = v('unit.D201.purchase_cost');
      const x = a / b;
      return {
        value: x,
        steps: [
          `F_BM = ${f4(a)} / ${f4(b)} = ${fmt(x, '2f')}.`,
          'BioSTEAM applies a separate factor to each purchased item (column shell, trays, condenser, reboiler...), so the unit\'s overall factor is a weighted average. The plant total is the sum of bare-module costs; the model adds no Lang factor or separate indirect costs on top.',
        ],
      };
    },
  }),

  numeric({
    id: 'six-tenths-rule',
    title: 'Scaling the fermentors with the six-tenths rule',
    course: 'design', level: 2,
    scenario: 'B',
    focus: 'V406',
    prompt: 'Scenario B needs a different total fermentor volume from scenario A. Estimate B\'s fermentor installed cost from A\'s with C_B = C_A·(V_B/V_A)^0.6, using the total vessel volume N·V.',
    data: [
      { label: 'A: number of reactors', path: '@A:unit.V406.design.Number of reactors', units: '', filters: '0f' },
      { label: 'A: reactor volume', path: '@A:unit.V406.design.Reactor volume', units: 'm³' },
      { label: 'A: installed cost', path: '@A:unit.V406.installed_cost', units: 'M$', filters: 'M$ | sig4' },
      { label: 'B: number of reactors', path: 'unit.V406.design.Number of reactors', units: '', filters: '0f' },
      { label: 'B: reactor volume', path: 'unit.V406.design.Reactor volume', units: 'm³' },
    ],
    hints: ['Total volume = number × volume of each.', 'Raise the volume ratio to 0.6.'],
    units: 'M$', tolerance: 0.02,
    calc: (v) => {
      const VA = v('@A:unit.V406.design.Number of reactors') * v('@A:unit.V406.design.Reactor volume');
      const VB = v('unit.V406.design.Number of reactors') * v('unit.V406.design.Reactor volume');
      const CA = v('@A:unit.V406.installed_cost') / 1e6;
      const x = CA * (VB / VA) ** 0.6;
      const CB = v('unit.V406.installed_cost') / 1e6;
      return {
        value: x,
        steps: [
          `V_A = ${f4(VA)} m³, V_B = ${f4(VB)} m³, ratio ${fmt(VB / VA, '3f')}.`,
          `C_B ≈ ${f4(CA)} × ${fmt(VB / VA, '3f')}^0.6 = ${f3(x)} M$.`,
          `The model gives ${f3(CB)} M$. The six-tenths rule treats the section as one item; the model costs each vessel (and its agitator and recirculation exchanger) separately, so changing the number of vessels changes the cost differently from changing their size.`,
        ],
      };
    },
  }),

  numeric({
    id: 'cepci-escalation',
    title: 'Cost escalation with the CEPCI',
    course: 'design', level: 1,
    scenario: 'A',
    focus: 'MH101',
    prompt: 'The equipment costs are given at the plant\'s cost index (CEPCI {{meta.cepci | 1f}}). What would the grain-handling system\'s installed cost have been in 2007 dollars (CEPCI 525.4)?',
    data: [
      { label: 'Installed cost', path: 'unit.MH101.installed_cost', units: '$', filters: 'sig4' },
      { label: 'CEPCI used', path: 'meta.cepci', units: '', filters: '1f' },
    ],
    given: ['CEPCI 2007 = 525.4'],
    hints: ['C_2007 = C_now × CEPCI_2007 / CEPCI_now.'],
    units: '$', tolerance: 0.01,
    calc: (v) => {
      const c = v('unit.MH101.installed_cost'), ce = v('meta.cepci');
      const x = c * 525.4 / ce;
      return {
        value: x,
        steps: [
          `${f4(c)} × 525.4 / ${fmt(ce, '1f')} = ${f4(x)} $.`,
          'Cost indices only correct for inflation of equipment prices; they do not account for changes in technology or regional differences.',
        ],
      };
    },
  }),

  numeric({
    id: 'corn-share-of-materials',
    title: 'Corn\'s share of the material cost',
    course: 'design', level: 1,
    scenario: 'A',
    focus: 'MH101',
    prompt: 'What percentage of the annual material cost is corn?',
    data: [
      { label: 'Corn cost', path: 'stream.corn.cost', units: '$/h', filters: 'sig4' },
      { label: 'Operating hours', path: 'meta.operating_hours', units: 'h/y', filters: '0f' },
      { label: 'Material cost', path: 'tea.material_cost', units: 'M$/y', filters: 'M$ | sig4' },
    ],
    hints: ['Annual corn cost = $/h × h/y.'],
    units: '%', tolerance: 0.01,
    calc: (v, data) => {
      const c = v('stream.corn.cost') * H_PER_Y(data), m = v('tea.material_cost');
      const x = 100 * c / m;
      return {
        value: x,
        steps: [
          `Corn: ${f4(v('stream.corn.cost'))} $/h × ${fmt(H_PER_Y(data), '0f')} h = ${f4(c / 1e6)} M$/y.`,
          `Share: ${f4(c / 1e6)} / ${f4(m / 1e6)} = ${fmt(x, '1f')} %.`,
          'In corn ethanol the feedstock dominates: a few cents per bushel matter more than most equipment choices, and co-product credits (DDGS, oil) are the main hedge.',
        ],
      };
    },
  }),

  numeric({
    id: 'mesp-per-gge',
    title: 'From $/kg to $ per gallon of gasoline equivalent',
    course: 'design', level: 1,
    scenarios: ['A', 'B', 'opt_PI_TRY_informed'],
    focus: 'V513',
    prompt: 'Fuel prices are often compared per gallon of gasoline equivalent (GGE). The convention here is 1 GGE = 1.4925 gal of ethanol, and ethanol is 0.789 kg/L. Convert the ethanol MPSP of {{tea.MPSP.ethanol | 3f}} $/kg to $/GGE.',
    data: [{ label: 'Ethanol MPSP', path: 'tea.MPSP.ethanol', units: '$/kg', filters: '4f' }],
    given: ['1 gal = 3.78541 L', 'ρ(ethanol) = 0.789 kg/L', '1 GGE = 1.4925 gal ethanol (energy basis)'],
    hints: ['kg of ethanol per GGE = 0.789 × 3.78541 × 1.4925.'],
    units: '$/GGE', tolerance: 0.01,
    calc: (v) => {
      const m = v('tea.MPSP.ethanol');
      const k = 0.789 * 3.78541 * 1.4925;
      const x = m * k;
      return {
        value: x,
        steps: [
          `kg per GGE = 0.789 × 3.78541 × 1.4925 = ${fmt(k, '3f')} kg.`,
          `MESP = ${fmt(m, '4f')} × ${fmt(k, '3f')} = ${fmt(x, '2f')} $/GGE (the data reports ${fmt(v('tea.MESP_per_GGE'), '2f')}).`,
          'Ethanol has about two thirds of gasoline\'s energy per gallon, so per GGE it looks 1.5 times more expensive than per gallon.',
        ],
      };
    },
  }),

  numeric({
    id: 'mpsp-change',
    title: 'What is a better strain worth?',
    course: 'design', level: 2,
    scenario: 'opt_PI_TRY_informed',
    focus: 'V406',
    prompt: 'By what percentage does the ethanol MPSP change from scenario A to the optimized co-producer? (Negative means cheaper.)',
    data: [
      { label: 'MPSP, scenario A', path: '@A:tea.MPSP.ethanol', units: '$/kg', filters: '4f' },
      { label: 'MPSP, this scenario', path: 'tea.MPSP.ethanol', units: '$/kg', filters: '4f' },
    ],
    hints: ['Relative change = (new − old)/old.'],
    units: '%', tolerance: 0.02,
    calc: (v) => {
      const a = v('@A:tea.MPSP.ethanol'), b = v('tea.MPSP.ethanol');
      const x = 100 * (b - a) / a;
      return {
        value: x,
        steps: [
          `(${fmt(b, '4f')} − ${fmt(a, '4f')}) / ${fmt(a, '4f')} = ${fmt(x, '1f')} %.`,
          `The ethanol MPSP is solved with isobutanol, DDGS and corn oil sold at fixed prices (isobutanol ${fmt(v('tea.prices.isobutanol'), '2f')} $/kg), so isobutanol revenue lowers the price ethanol must fetch. Use this metric carefully when products change: it moves all of the economics onto one product.`,
        ],
      };
    },
  }),

  numeric({
    id: 'revenue-share',
    title: 'Where the revenue comes from',
    course: 'design', level: 2,
    scenario: 'A',
    focus: 'MH612',
    prompt: 'What percentage of annual sales comes from the co-products (DDGS and corn oil)?',
    data: [
      { label: 'DDGS sales', path: 'stream.DDGS.cost', units: '$/h', filters: 'sig4' },
      { label: 'Corn oil sales', path: 'stream.crude_oil.cost', units: '$/h', filters: 'sig4' },
      { label: 'Operating hours', path: 'meta.operating_hours', units: 'h/y', filters: '0f' },
      { label: 'Total sales', path: 'tea.sales', units: 'M$/y', filters: 'M$ | sig4' },
    ],
    hints: ['Annualize the stream values ($/h × h/y).'],
    units: '%', tolerance: 0.01,
    calc: (v, data) => {
      const h = H_PER_Y(data);
      const c = (v('stream.DDGS.cost') + v('stream.crude_oil.cost')) * h;
      const s = v('tea.sales');
      const x = 100 * c / s;
      return {
        value: x,
        steps: [
          `Co-products: (${f4(v('stream.DDGS.cost'))} + ${f4(v('stream.crude_oil.cost'))}) $/h × ${fmt(h, '0f')} h = ${f4(c / 1e6)} M$/y.`,
          `Share: ${f4(c / 1e6)} / ${f4(s / 1e6)} = ${fmt(x, '1f')} %.`,
          'Co-products typically bring 15–25 % of a dry mill\'s revenue, which is why DDGS price swings matter for ethanol economics.',
        ],
      };
    },
  }),

  {
    id: 'mpsp-meaning',
    title: 'What the MPSP means',
    type: 'choice',
    course: 'design', level: 1,
    scenarios: ['A', 'B', 'opt_PI_TRY_informed'],
    focus: 'V513',
    prompt: 'The ethanol MPSP is {{tea.MPSP.ethanol | 3f}} $/kg. Which statement is correct?',
    data: [
      { label: 'Ethanol MPSP', path: 'tea.MPSP.ethanol', units: '$/kg', filters: '3f' },
      { label: 'IRR at market prices', path: 'tea.IRR', units: '', filters: '%1' },
    ],
    choices: [
      { id: 'a', text: 'It is the production cost per kilogram: the price at which revenue just covers operating costs.', feedback: 'That would ignore the return on the capital invested. The MPSP also pays back the investment at the hurdle rate, with taxes.' },
      { id: 'b', text: 'It is the ethanol price at which the net present value is zero at the 15 % discount rate (IRR = 15 %), with the other products at their market prices.', feedback: 'Correct. The MPSP is a discounted-cash-flow break-even price.' },
      { id: 'c', text: 'It is the market price of fuel ethanol used in the model.', feedback: 'No: the market price is an input ({{tea.prices.ethanol | 3f}} $/kg); the MPSP is solved for.' },
      { id: 'd', text: 'It is the price at which the plant makes no profit before tax.', feedback: 'No: at the MPSP the plant earns a 15 % return on its investment after tax.' },
    ],
    answer: { choice: 'b' },
    solution: 'The MPSP is found by changing the ethanol price until the NPV at a 15 % discount rate is zero, so that the IRR equals the 15 % hurdle. Other products keep their market prices. Here the MPSP is {{tea.MPSP.ethanol | 3f}} $/kg against a market price of {{tea.prices.ethanol | 3f}} $/kg, and the IRR at market prices is {{tea.IRR | %1}}.',
    hints: ['Think about what a 15 % hurdle rate means for the investment.'],
  },

  {
    id: 'lang-factor',
    title: 'Bare-module sum versus Lang factor',
    type: 'choice',
    course: 'design', level: 2,
    scenario: 'A',
    prompt: 'This model sums the installed (bare-module) cost of every unit ({{tea.installed_equipment_cost | M$ | 0f}} M$) and uses no Lang factor. Which statement is correct?',
    data: [
      { label: 'Installed equipment cost', path: 'tea.installed_equipment_cost', units: 'M$', filters: 'M$ | 1f' },
      { label: 'Purchase cost', path: 'tea.purchase_cost', units: 'M$', filters: 'M$ | 1f' },
      { label: 'Total capital investment', path: 'tea.TCI', units: 'M$', filters: 'M$ | 1f' },
    ],
    choices: [
      { id: 'a', text: 'A Lang factor would be applied on top of the bare-module costs.', feedback: 'No. A Lang factor multiplies the purchase cost; it replaces the unit-by-unit installation factors, it is not applied on top of them.' },
      { id: 'b', text: 'The Lang method multiplies the total purchase cost by about 4–5 for a fluid-processing plant to cover installation, indirect costs and contingency; a bare-module sum is more detailed for installation but needs separate allowances for indirect costs.', feedback: 'Correct.' },
      { id: 'c', text: 'The two methods give identical results by construction.', feedback: 'No. They are different estimating methods and generally give different totals.' },
    ],
    answer: { choice: 'b' },
    solution: 'Here installed equipment is {{tea.installed_equipment_cost | M$ | 0f}} M$ from {{tea.purchase_cost | M$ | 0f}} M$ of purchased equipment: an average installation factor equal to their ratio (compute it). A Lang factor of 4–5 on the same purchase cost would also cover indirect costs and contingency, which this sum does not include. The model\'s TEA builds TCI ({{tea.TCI | M$ | 0f}} M$) from this sum with its own working-capital and other parameters.',
    hints: ['Look at what a Lang factor multiplies.'],
  },

  // ============================================================ control
  {
    id: 'spike-trigger',
    title: 'What triggers a glucose spike?',
    type: 'choice',
    course: 'control', level: 1,
    scenario: 'A',
    focus: 'V406',
    prompt: 'In this fed-batch, when is a glucose spike fed?',
    data: [
      { label: 'Threshold', path: 'feeding.threshold_conc', units: 'g/L', filters: '1f' },
      { label: 'Target', path: 'feeding.target_conc', units: 'g/L', filters: '1f' },
      { label: 'Maximum number of spikes', path: 'feeding.max_n_spikes', units: '', filters: '0f' },
    ],
    choices: [
      { id: 'a', text: 'At fixed times, every few hours.', feedback: 'No. The schedule is not time based.' },
      { id: 'b', text: 'When the glucose concentration falls to the threshold, as long as fewer than the maximum number of spikes have been fed.', feedback: 'Correct: an on-off rule with a dead band between threshold and target.' },
      { id: 'c', text: 'When the ethanol concentration reaches a set value.', feedback: 'No. Ethanol is not measured by the feeding rule.' },
      { id: 'd', text: 'Continuously, at a rate proportional to the CO₂ evolution.', feedback: 'That is a common industrial strategy, but not the one modelled here.' },
    ],
    answer: { choice: 'b' },
    solution: 'A spike fires when glucose ≤ {{feeding.threshold_conc | 1f}} g/L and the spike cap ({{feeding.max_n_spikes | 0f}} in this scenario) has not been reached. It adds just enough concentrated feed to bring glucose back to {{feeding.target_conc | 1f}} g/L.',
    hints: ['Look at the feeding parameters shown.'],
  },

  {
    id: 'aeration-end',
    title: 'When does aeration stop?',
    type: 'choice',
    course: 'control', level: 1,
    scenario: 'A',
    focus: 'K330',
    prompt: 'Which rule ends the aerobic stage?',
    data: [{ label: 'Aeration ended at', path: 'fermentation.events.aeration_end', units: 'h', filters: '1f' }],
    choices: [
      { id: 'a', text: 'When the dissolved oxygen reaches zero.', feedback: 'No. Dissolved oxygen is not used as the switch.' },
      { id: 'b', text: 'At the first of two events: the cell density reaches 5 g/L, or 25 h have passed.', feedback: 'Correct.' },
      { id: 'c', text: 'When all glucose of the initial charge is consumed.', feedback: 'No. Glucose is still plentiful when aeration ends.' },
      { id: 'd', text: 'After the first glucose spike.', feedback: 'No. Spikes and aeration are independent rules.' },
    ],
    answer: { choice: 'b' },
    solution: 'Stage 1 ends when the cell density reaches {{kinetics.aeration.stage_1_max_x | 0f}} g/L or after {{kinetics.aeration.stage_1_max_time | 0f}} h, whichever comes first. In this batch it ended at {{fermentation.events.aeration_end | 1f}} h.',
    hints: ['There are two conditions; the first one met wins.'],
  },

  {
    id: 'why-chilled-water',
    title: 'Why chilled water for the fermentors?',
    type: 'choice',
    course: 'control', level: 2,
    scenario: 'A',
    focus: 'CWP901',
    prompt: 'The fermentors run at 32 °C. Why are they cooled with chilled water rather than cooling water?',
    data: [
      { label: 'Reactor duty', path: 'unit.V406.design.Reactor duty', units: 'MW', filters: 'abs | MW | 1f' },
    ],
    choices: [
      { id: 'a', text: 'Cooling water is supplied at about 32 °C and returns warmer, so it has no driving force to hold the broth at 32 °C.', feedback: 'Correct. Heat only flows from hot to cold: the coolant must be colder than the broth by a useful approach.' },
      { id: 'b', text: 'Chilled water is cheaper than cooling water.', feedback: 'No. Chilled water costs refrigeration electricity, cooling water only pumping and evaporation.' },
      { id: 'c', text: 'Cooling water would contaminate the broth.', feedback: 'No. Neither coolant touches the broth.' },
    ],
    answer: { choice: 'a' },
    solution: 'In the model cooling water is supplied at about 32 °C (305.4 K) and returns near 52 °C. The fermentors reject {{unit.V406.design.Reactor duty | abs | MW | 1f}} MW at 32 °C, so they need a colder utility: chilled water at about 7 °C, made by the chilled-water package at an electricity cost.',
    hints: ['Compare the supply temperature of cooling water with 32 °C.'],
  },

  {
    id: 'ratio-control',
    title: 'Controlling feed concentration',
    type: 'choice',
    course: 'control', level: 2,
    scenario: 'A',
    focus: 'M301',
    prompt: 'The mash flow to the initial-feed train changes by 10 %. Which control structure keeps the glucose concentration of the initial feed constant with the least delay?',
    data: [{ label: 'Mash to the initial-feed train', path: 'stream.fermentation_initial_feed.F_mass', units: 't/h', filters: 't/h | 1f' }],
    choices: [
      { id: 'a', text: 'Feedback only: measure the outlet concentration and adjust dilution water with a proportional-integral controller.', feedback: 'It works, but only after the disturbance has reached the analyser.' },
      { id: 'b', text: 'Ratio (feed-forward) control of dilution water to the measured mash flow, trimmed by a concentration feedback loop.', feedback: 'Correct. The ratio reacts at once; the feedback trim removes the steady error.' },
      { id: 'c', text: 'Fixed dilution-water flow.', feedback: 'No. The concentration would drift with every change in mash flow.' },
    ],
    answer: { choice: 'b' },
    solution: 'A ratio controller sets the dilution water in proportion to the measured mash (sugar) flow, so the concentration is held as soon as the flow changes. A slower feedback loop on a density or refractive-index measurement then corrects the ratio for changes in mash sugar content. In the model the mixer M301 sets a fixed water-to-sugar ratio, which is exactly this ratio element.',
    hints: ['Which structure acts before the concentration changes?'],
  },

  {
    id: 'batch-end-rule',
    title: 'When is the batch harvested?',
    type: 'choice',
    course: 'control', level: 3,
    scenarios: ['A', 'B', 'opt_PI_TRY_informed'],
    focus: 'V406',
    prompt: 'The model chooses the fermentation time τ = {{fermentation.results.tau | 1f}} h. Which rule does it use?',
    data: [
      { label: 'τ', path: 'fermentation.results.tau', units: 'h', filters: '1f' },
      { label: 'Residual glucose at τ', path: 'fermentation.results.glucose_residual', units: 'g/L', filters: 'sig3' },
    ],
    choices: [
      { id: 'a', text: 'A fixed 72 h.', feedback: 'No. τ is an output of the kinetics.' },
      { id: 'b', text: 'At the first time, after the last spike, when glucose reaches its minimum.', feedback: 'Correct: the batch ends when the sugar is used up (or stops falling).' },
      { id: 'c', text: 'When the ethanol productivity is highest.', feedback: 'That would be an economic optimum, but it is not the rule used.' },
      { id: 'd', text: 'When the cells stop growing.', feedback: 'No. Ethanol production continues long after growth stops.' },
    ],
    answer: { choice: 'b' },
    solution: 'τ is the first time after the last spike at which glucose, rounded, equals its minimum: the sugar is used up or no longer falls. Here τ = {{fermentation.results.tau | 1f}} h with {{fermentation.results.glucose_residual | sig3}} g/L glucose left. A plant would instead stop on a falling CO₂ evolution rate or on a glucose assay.',
    hints: ['The rule is based on the glucose trajectory.'],
  },
];
