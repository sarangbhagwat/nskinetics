// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Text exports of the fermentation lab (copied to the clipboard by the UI; the
// page never forces a download). Pure (no DOM); tested in tests/lab.test.mjs.
import { SERIES } from '../kinetics/index.js';
import { plain } from './fmt.js';
import { describeEdits } from './inputs.js';
import { harvestReport } from './analysis.js';

const HARVEST_REASON = 'the model harvests when glucose, rounded to whole g/L, stops falling; this batch levels off on a rounding boundary, so the fifth digit of the charge decides the harvest';

const csvCell = (s) => (/[",\n\r]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s);

/** Series written to the CSV: the trajectory a student would plot (no per-reaction diagnostics by default). */
export function csvColumns(run, { diagnostics = false } = {}) {
  const have = run?.series ?? {};
  return SERIES.filter((s) => have[s.key] && (diagnostics || !s.diagnostic));
}

/**
 * The trajectory as CSV: one header row `time (h),Glucose (g/L),...`, one row
 * per output time. With `toHarvest` only the rows up to tau are written.
 *
 * @param {object} run
 * @param {object} [o]
 * @param {boolean} [o.diagnostics=false]  include rates, gas exchange and balances
 * @param {boolean} [o.toHarvest=false]
 * @param {string[]} [o.comments]          lines written first, each prefixed with "# "
 * @returns {string}
 */
export function trajectoryCSV(run, { diagnostics = false, toHarvest = false, comments = [] } = {}) {
  const cols = csvColumns(run, { diagnostics });
  const lines = comments.map((c) => `# ${String(c).replace(/[\r\n]+/g, ' ')}`);
  lines.push(['time (h)', ...cols.map((c) => `${c.label} (${c.units})`)].map(csvCell).join(','));
  const t = run?.t ?? [];
  const tau = run?.events?.tau;
  for (let i = 0; i < t.length; i += 1) {
    if (toHarvest && typeof tau === 'number' && t[i] > tau + 1e-9) break;
    lines.push([plain(t[i]), ...cols.map((c) => plain(run.series[c.key][i]))].join(','));
  }
  return `${lines.join('\n')}\n`;
}

/**
 * The inputs of a run as JSON text: enough to repeat it with
 * `simulateBatch(JSON.parse(text).inputs)` and to see what was changed.
 */
export function inputsJSON({ scenario, edits = {}, inputs, run }) {
  const doc = {
    model: scenario?.kinetics?.model?.name ?? 'bhagwat2026',
    computed_by: 'JavaScript port of the fermentor kinetics, in the browser (tested against RoadRunner); not an export of the BioSTEAM flowsheet',
    scenario: scenario ? { id: scenario.id, label: scenario.label } : null,
    changed: describeEdits(scenario, edits).map((e) => ({ input: e.key, label: e.label, units: e.units || '-', baseline: e.from, value: e.to })),
    inputs,
    outcome: run ? { status: run.status, message: run.message || null, results: run.results } : null,
  };
  // a batch time that is not well defined: say so next to the number, with the candidates
  const hv = harvestReport(run);
  if (hv?.ill) {
    doc.outcome.batch_time = { well_defined: false, this_run_h: hv.tau, candidates_h: hv.candidates.map((c) => [c.from, c.to]), reason: HARVEST_REASON };
  }
  return `${JSON.stringify(doc, null, 2)}\n`;
}

/** Comment lines describing a run, for the head of the CSV. */
export function runComments({ scenario, edits = {}, run }) {
  const out = [`Fed-batch fermentation model, scenario ${scenario?.label ?? scenario?.id ?? '?'}`,
    'computed in the browser by the JavaScript port of the fermentor kinetics (tested against RoadRunner); not an export of the BioSTEAM flowsheet'];
  const changed = describeEdits(scenario, edits);
  out.push(changed.length
    ? `changed: ${changed.map((e) => `${e.key} = ${e.to === null ? 'none' : plain(e.to)}`).join('; ')}`
    : 'inputs: as the plant ran it');
  if (run) out.push(`status: ${run.status}; tau = ${plain(run.results?.tau ?? NaN) || '?'} h; concentrations per litre of water`);
  const hv = harvestReport(run);
  if (hv?.ill) out.push(`tau is not well defined (${hv.text.replace(/–/g, ' to ')}): ${HARVEST_REASON}`);
  return out;
}
