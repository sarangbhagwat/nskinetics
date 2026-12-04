// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Reading a finished batch: theoretical yields, the status in plain words,
// fluxes and how hard each step is being held back. Pure (no DOM); tested in
// tests/lab.test.mjs.
import { REACTIONS, SPECIES, harvestConditioning } from '../kinetics/index.js';
import { valueAt, harvestTime, locate } from './playback.js';

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);
const MW = Object.fromEntries(SPECIES.map((s) => [s.id, s.MW]));
const coeff = (rid, species) => REACTIONS.find((r) => r.id === rid)?.products?.[species] ?? NaN;
const chain = (steps) => steps.reduce((y, [rid, sp]) => y * coeff(rid, sp), 1);

/**
 * Theoretical (stoichiometric) yields on glucose, g/g.
 *   `value`  from molar masses: 2 ethanol or 1 isobutanol per glucose
 *            (C6H12O6 -> 2 C2H6O + 2 CO2;  C6H12O6 -> C4H10O + 2 CO2 + H2O);
 *   `model`  the product of the model's own mass coefficients along the
 *            pathway (r1, r3, r6 for ethanol; r1, r13 ... r17 for isobutanol),
 *            which is what a batch could reach if nothing went to cells,
 *            acetate or CO2 from respiration. The two agree to 0.1 %.
 * V406's mass-balance validator uses 0.511 and 0.410 (nskinetics/units/fermentation.py).
 */
export const THEORY = Object.freeze({
  ethanol: Object.freeze({
    value: 2 * MW.s_EtOH / MW.s_glu,
    model: chain([['r1', 's_pyr'], ['r3', 's_acetald'], ['r6', 's_EtOH']]),
    basis: '2 mol ethanol per mol glucose (glucose → 2 ethanol + 2 CO₂)',
  }),
  isobutanol: Object.freeze({
    value: MW.s_IBO / MW.s_glu,
    model: chain([['r1', 's_pyr'], ['r13', 's_AL'], ['r14', 's_DHI'], ['r15', 's_KIV'], ['r16', 's_isobutald'], ['r17', 's_IBO']]),
    basis: '1 mol isobutanol per mol glucose (glucose → isobutanol + 2 CO₂ + H₂O)',
  }),
});

// ------------------------------------------------------------------ harvest
/**
 * The results of a run as they would be if it were harvested at output row
 * `row`: the same quantities, from the same series, as `run.results` (which
 * is this at the model's own harvest row). null without a usable row.
 */
export function resultsAtRow(run, row) {
  const s = run?.series, t = run?.t;
  if (!s || !t || !Number.isInteger(row) || row < 0 || row >= t.length) return null;
  const tau = t[row];
  const at = (key) => (s[key] && isNum(s[key][row]) ? s[key][row] : null);
  const env = at('volume'), added = at('feed_volume_added') ?? 0;
  const yE = at('ethanol_yield'), yI = at('isobutanol_yield');
  return {
    tau, tau_index: row,
    ethanol_titer: at('ethanol'), isobutanol_titer: at('isobutanol'),
    ethanol_yield: yE, isobutanol_yield: yI,
    combined_yield: isNum(yE) && isNum(yI) ? yE + yI : null,
    ethanol_productivity: tau > 0 && isNum(at('ethanol')) ? at('ethanol') / tau : 0,
    isobutanol_productivity: tau > 0 && isNum(at('isobutanol')) ? at('isobutanol') / tau : 0,
    n_spikes: isNum(at('n_spikes')) ? Math.round(at('n_spikes')) : null,
    cell_density: at('cells'), glucose_residual: at('glucose'),
    glucose_fed: at('glucose_fed'),
    volume_ratio: isNum(env) && env - added > 0 ? env / (env - added) : null,
    feed_volume_added: added,
  };
}

// a candidate stretch in words: one time where it is sharp (this run's own harvest, else its earliest row), a span otherwise
const hours = (c) => (c.to - c.from < 0.5 ? `${(c.own.tau ?? c.from).toFixed(1)} h` : `${c.from.toFixed(0)}–${c.to.toFixed(0)} h`);

/**
 * Is the batch time of this run well defined, and if not, what could it be?
 *
 * The plant's fermentor is harvested where glucose, rounded to whole g/L,
 * stops falling. A batch whose glucose levels off right on a rounding
 * boundary (a stalled batch that leaves 89.50 g/L, a tail that creeps towards
 * 0.5 g/L) has no sharp harvest time: a change in the fifth digit of the
 * charge moves it by tens of hours, in the flowsheet as much as here
 * (harvestConditioning of the kinetics module does the test).
 *
 * @returns {null | {ill: boolean, tau: number, low: object, high: object, candidates: Array<{from, to, own}>,
 *            text: string, level: number, boundary: number, span: number,
 *            range: (key: string) => [number, number] | null}}
 *   null when the run has no harvest. `low` and `high` are resultsAtRow at
 *   the earliest and the latest harvest the rule can give; `text` names the
 *   candidates ("63.4 h or 101–118 h"); `range(key)` is the span of a result
 *   over the candidates.
 */
export function harvestReport(run) {
  if (run?.status !== 'ok') return null;
  const c = harvestConditioning(run);
  if (!c) return null;
  const low = resultsAtRow(run, c.rows[0]), high = resultsAtRow(run, c.rows[c.rows.length - 1]);
  if (!low || !high) return null;
  const candidates = c.candidates.map((x) => ({ from: x.from, to: x.to, own: x.own ? { tau: c.tau } : {} }));
  const ends = c.rows.map((row) => resultsAtRow(run, row));
  return {
    ill: c.ill, tau: c.tau, low, high, candidates, span: c.span, level: c.level, boundary: c.boundary,
    text: candidates.map(hours).join(' or '),
    range(key) {
      const v = ends.map((e) => e?.[key]).filter(isNum);
      return v.length ? [Math.min(...v), Math.max(...v)] : null;
    },
  };
}

/** The sentences the lab prints for a batch whose harvest time is not well defined. */
export function harvestExplanation(hv) {
  if (!hv?.ill) return '';
  const digits = hv.level >= 10 ? 2 : 3;
  return `The batch time is not well defined: ${hv.text}. The model harvests when glucose, rounded to whole g/L, stops falling. `
    + `This batch levels off at ${hv.level.toFixed(digits)} g/L, right on a rounding boundary (${hv.boundary} g/L), so a change in the fifth digit of the charge `
    + `moves the harvest by up to ${hv.span.toFixed(0)} h. This run gives ${hv.tau.toFixed(1)} h; a flowsheet simulation of the same strategy can land on another of these times. `
    + 'Batch time, productivity and the fermentor sizing are therefore given as ranges.';
}

// ------------------------------------------------------------------- status
/**
 * The outcome of a run in plain words, with what to change when it is not ok.
 *
 * @param {object} run       result of simulateBatch
 * @param {object} [values]  effective control values (resolveInputs), to make the advice specific
 * @returns {{tone: 'good'|'warn'|'bad', label: string, text: string, advice: string[], harvest: string}}
 *   `harvest`: the explanation of a batch time that is not well defined ('' or absent when it is).
 */
export function statusReport(run, values = {}) {
  const r = run?.results ?? {};
  const one = (v, d = 1) => (isNum(v) ? v.toFixed(d) : '?');
  switch (run?.status) {
    case 'ok': {
      const requested = values['feeding.max_n_spikes'];
      const notes = [];
      if (isNum(requested) && isNum(r.n_spikes) && r.n_spikes < requested) {
        notes.push(`The batch could use ${r.n_spikes} of the ${requested} spikes allowed; with more, sugar was left at the time limit, so the plant removed them.`);
      }
      const hv = harvestReport(run);
      const harvest = harvestExplanation(hv);
      const left = r.glucose_residual;
      const fed = isNum(r.glucose_fed) && r.volume_ratio > 0 ? r.glucose_fed / r.volume_ratio : null;
      if (isNum(left) && isNum(fed) && left > 0.02 * fed) {
        return { tone: 'warn', label: 'Sugar left at harvest', harvest,
          text: `The culture stopped with ${one(left)} g/L glucose unused (${one(100 * left / fed, 0)} % of the sugar added). The cells were inhibited or dead before the sugar ran out.`,
          advice: ['Lower the glucose target or allow fewer spikes.', 'Or make the strain more tolerant (product sensitivity below 1).', ...notes] };
      }
      if (harvest) {
        // glucose was used, but its tail creeps along a rounding boundary: no sharp end of batch
        return { tone: 'warn', label: 'Batch time not well defined', harvest,
          text: `Glucose was used down to ${one(left, 2)} g/L, but it levels off there instead of running out, so the end of the batch is not sharp.`,
          advice: notes };
      }
      return { tone: 'good', label: 'Batch complete', harvest,
        text: `Glucose was used up after ${one(r.tau)} h; that is the batch time τ.`, advice: notes };
    }
    case 'stalled':
      return { tone: 'warn', label: 'No clear end of batch',
        text: 'Glucose never settled at a minimum, so no harvest time could be read off; the end of the simulated time is reported instead. The culture hardly grew or was still fermenting.',
        advice: ['Raise the maximum batch time.', 'Or increase the inoculum, the glycolysis capacity or the aeration time so the batch finishes.'] };
    case 'volume_ratio_exceeded':
      return { tone: 'bad', label: 'Vessel overfilled',
        text: `The spikes grew the working volume ${isNum(r.volume_ratio) ? `${one(r.volume_ratio)}-fold` : 'more than 20-fold'}. The plant rejects a feeding strategy above 20-fold: the vessel would be almost empty at the start.`,
        advice: ['Use a more concentrated spike feed (well above the glucose target).', 'Or allow fewer spikes.'] };
    case 'mass_balance_error':
      return { tone: 'bad', label: 'Mass balance violated',
        text: run.message || 'A yield came out above the theoretical maximum, or a concentration went negative.',
        advice: ['Reset the stoichiometry-related inputs you changed.', 'A yield above theoretical means sugar entered that the yield does not count.'] };
    case 'invalid_input':
      return { tone: 'bad', label: 'Inputs cannot be simulated',
        text: run.message || 'One of the inputs is outside what the model accepts.',
        advice: ['The spike threshold must be below the target, and the spike feed more concentrated than the target.'] };
    case 'max_steps':
    case 'integration_failed':
      return { tone: 'bad', label: 'Simulation stopped early',
        text: run.message || 'The integrator could not finish this batch.',
        advice: ['Move the last input you changed back towards its baseline.'] };
    default:
      return { tone: 'warn', label: 'No result', text: 'The batch has not been simulated yet.', advice: [] };
  }
}

// ------------------------------------------------------------------- fluxes
/** Reactions of the network that carry mass (drawn as arrows). */
export const FLUX_REACTIONS = ['r1', 'r2', 'r3', 'r4', 'r5', 'r6', 'r7', 'r8', 'r13', 'r14', 'r15', 'r16', 'r17'];

/** Rates at a time, g of the step's substrate per litre per hour: {r1: .., ...}. */
export function fluxesAt(run, time) {
  const out = {};
  for (const rid of FLUX_REACTIONS) out[rid] = valueAt(run, rid, time) ?? 0;
  return out;
}

/**
 * Cumulative flux of every reaction from 0 to `tEnd` (default: harvest),
 * g of the step's substrate per litre of INITIAL charge (rates are per litre
 * of broth, so they are weighted with the working volume).
 */
export function cumulativeFluxes(run, tEnd = harvestTime(run)) {
  const out = Object.fromEntries(FLUX_REACTIONS.map((r) => [r, 0]));
  const t = run?.t;
  if (!t?.length) return out;
  const vol = run.series.volume;
  const { i: iEnd, f } = locate(t, tEnd);
  for (const rid of FLUX_REACTIONS) {
    const y = run.series[rid];
    if (!y) continue;
    let s = 0;
    const g = (k) => y[k] * (vol ? vol[k] : 1);
    for (let k = 0; k < iEnd; k += 1) s += 0.5 * (g(k) + g(k + 1)) * (t[k + 1] - t[k]);
    if (f > 0 && iEnd + 1 < t.length) {
      const a = g(iEnd), b = a + f * (g(iEnd + 1) - a);
      s += 0.5 * (a + b) * f * (t[iEnd + 1] - t[iEnd]);
    }
    out[rid] = s;
  }
  return out;
}

/** Largest rate of any reaction between 0 and harvest, g/L/h (scale of the playhead arrows). */
export function peakFlux(run) {
  const t = run?.t;
  if (!t?.length) return 0;
  const { i: iEnd } = locate(t, harvestTime(run));
  let m = 0;
  for (const rid of FLUX_REACTIONS) {
    const y = run.series[rid];
    if (!y) continue;
    for (let k = 0; k <= iEnd; k += 1) if (y[k] > m) m = y[k];
  }
  return m;
}

/**
 * How hard each step is held back at a time: the fraction of its capacity
 * lost to each effect, from the model's rate laws (src/kinetics/model.js):
 *   product inhibition   1 - exp(-(k_ie*EtOH + k_ia*acetate + k_ii*isobutanol))   r1, r4, r6, r7, r17
 *   glucose repression   1 - 1/(1 + K_i*glucose)                                  r2 (K_2i), r5 and r8 (K_5i)
 *   oxygen               1 - f_O2 (r2, r5, r8), (1 - anaerobic share)*(1 - f_O2) (r7)
 * and the death-rate multiplier of r10 above the lethality onsets.
 *
 * @returns {Object<string, {inhibition?: {total, ethanol, acetate, isobutanol}, repression?: number, oxygen?: number}>}
 *   plus `death` = multiplier of the active-biomass decay rate (1 = no acceleration).
 */
export function regulationAt(run, time, parameters) {
  const p = parameters ?? run?.inputs?.parameters ?? {};
  const c = (key) => Math.max(0, valueAt(run, key, time) ?? 0);
  const e = c('ethanol'), a = c('acetate'), ib = c('isobutanol'), g = c('glucose');
  const fO2 = valueAt(run, 'f_O2', time) ?? 0;
  const k = (id) => (isNum(p[id]) ? p[id] : 0);
  const inhib = (ke, ka, ki) => {
    const xe = k(ke) * e, xa = k(ka) * a, xi = k(ki) * ib;
    const total = 1 - Math.exp(-(xe + xa + xi));
    const sum = xe + xa + xi;
    // each effector's share of the loss, in proportion to its exponent
    const part = (x) => (sum > 0 ? total * x / sum : 0);
    return { total, ethanol: part(xe), acetate: part(xa), isobutanol: part(xi) };
  };
  const repress = (K) => 1 - 1 / (1 + k(K) * g);
  const agm = isNum(p.anaerobic_growth_mult) ? p.anaerobic_growth_mult : 0.75;
  let lethal = 0;
  if (e > k('P_10e')) lethal += k('k_10ie') * (e - k('P_10e'));
  if (a > k('P_10a')) lethal += k('k_10ia') * (a - k('P_10a'));
  if (ib > k('P_10i')) lethal += k('k_10ii') * (ib - k('P_10i'));
  return {
    r1: { inhibition: inhib('k_1ie', 'k_1ia', 'k_1ii') },
    r4: { inhibition: inhib('k_4ie', 'k_4ia', 'k_4ii') },
    r6: { inhibition: inhib(null, 'k_6ia', 'k_6ii') },
    r7: { inhibition: inhib('k_7ie', 'k_7ia', 'k_7ii'), oxygen: (1 - agm) * (1 - fO2) },
    r17: { inhibition: inhib('k_17ie', 'k_17ia', null) },
    r2: { repression: repress('K_2i'), oxygen: 1 - fO2 },
    r5: { repression: repress('K_5i'), oxygen: 1 - fO2 },
    r8: { repression: repress('K_5i'), oxygen: 1 - fO2 },
    death: Math.exp(lethal),
    f_O2: fO2,
  };
}

// ------------------------------------------------------------------ results
/** Rows of the results table: one per product, with baseline values for comparison. */
export function productRows(results = {}, base = {}) {
  const row = (id, label) => ({
    id, label,
    titer: results[`${id}_titer`] ?? null, titerBase: base[`${id}_titer`] ?? null,
    yield: results[`${id}_yield`] ?? null, yieldBase: base[`${id}_yield`] ?? null,
    productivity: results[`${id}_productivity`] ?? null, productivityBase: base[`${id}_productivity`] ?? null,
    theory: THEORY[id].value,
    ofTheory: isNum(results[`${id}_yield`]) ? results[`${id}_yield`] / THEORY[id].value : null,
  });
  return [row('ethanol', 'Ethanol'), row('isobutanol', 'Isobutanol')];
}

/** Peak of a series up to harvest: {value, t}. */
export function peak(run, key) {
  const y = run?.series?.[key];
  if (!y?.length) return { value: null, t: null };
  const { i: iEnd } = locate(run.t, harvestTime(run));
  let m = -Infinity, at = 0;
  for (let k = 0; k <= iEnd; k += 1) if (y[k] > m) { m = y[k]; at = k; }
  return { value: m, t: run.t[at] };
}

/** Smallest value of a series up to a time (default harvest): {value, t}. */
export function trough(run, key, tEnd = harvestTime(run)) {
  const y = run?.series?.[key];
  if (!y?.length) return { value: null, t: null };
  const { i: iEnd } = locate(run.t, tEnd);
  let m = Infinity, at = 0;
  for (let k = 0; k <= iEnd; k += 1) if (y[k] < m) { m = y[k]; at = k; }
  return { value: m, t: run.t[at] };
}
