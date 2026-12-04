// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// About workspace: what this is, data provenance, notes and caveats, how to
// cite, keyboard shortcuts, licence.
import { h } from './dom.js';
import { section, kv, pill } from './widgets.js';

/** Exporter notes in plain words: no raw "null" for a missing value. */
export function plainNote(t) {
  return String(t).replace(/the IRR is null where the cash flow has no internal rate of return/g, 'no rate of return can be computed where the cash flows never break even').replace(/the IRR is null where/g, 'no rate of return can be computed where').replace(/\bis null\b/g, 'is missing');
}
import { num } from './format.js';

/** Keyboard help, by where the keys act: [group, [[keys, action]]]. Keys separated by two spaces render as separate <kbd>. */
export const SHORTCUT_GROUPS = [
  ['Anywhere (outside text fields)', [
    ['?', 'Show this list'],
    ['/', 'Search units and streams (Explore)'],
    ['1 – 9', 'Open a workspace by its position in the left rail'],
    ['[  ]', 'Collapse or open the workspace panel / the inspector'],
    ['Esc', 'Close a dialog or menu; otherwise clear the selection'],
    ['H', 'Home view: the whole plant'],
    ['O  Shift+O', 'Next / previous colour overlay'],
    ['L', 'Labels on or off'],
    ['F', 'Flow animation on or off'],
    ['X', 'Cutaway view on or off'],
    ['T', 'Theme: auto, light, dark'],
    [',  .', 'Previous / next scenario'],
    ['C', 'Compare all scenarios'],
    ['Tab', 'Move between controls; Enter or Space activates. The first Tab offers "Skip to the 3D view" and "Skip to the workspaces"'],
  ]],
  ['In the 3D view (click it or use "Skip to the 3D view" first)', [
    ['←  →  ↑  ↓', 'Orbit around the plant (Shift: finer steps)'],
    ['+  −', 'Zoom in / out'],
    ['F', 'Frame the selected unit or stream (the whole plant if nothing is selected)'],
    ['H', 'Home view'],
    ['Esc', 'Clear the selection'],
  ]],
  ['During a guided tour', [
    ['←  →', 'Previous / next stop of the tour'],
    ['Esc', 'Leave the tour'],
  ]],
  ['Charts, tables and lists', [
    ['←  →', 'In a chart: move the read-out cursor (Shift: bigger steps; Home, End: ends)'],
    ['↑  ↓', 'In a table with clickable rows: move between rows; Enter inspects the row'],
    ['←  →', 'In the indicator strip (top) and in tab rows: move between items'],
  ]],
];
/** Flat list, kept for callers that want one table. */
export const SHORTCUTS = SHORTCUT_GROUPS.flatMap(([, rows]) => rows);

export function shortcutList() {
  return h('div', { class: 'tw-shortcuts' }, ...SHORTCUT_GROUPS.map(([g, rows]) => h('table', { class: 'tw-table tw-table--dense' },
    h('caption', { class: 'tw-shortcuts__group', text: g }),
    h('thead', {}, h('tr', {}, h('th', { scope: 'col', text: 'Key' }), h('th', { scope: 'col', text: 'Action' }))),
    h('tbody', {}, ...rows.map(([k, v]) => h('tr', {}, h('td', {}, ...k.split(/\s{2,}/).map((x) => h('kbd', { text: x }))), h('td', { text: v })))))));
}

const DOCS = 'https://nskinetics.readthedocs.io/en/latest/';
const CASE = 'https://nskinetics.readthedocs.io/en/latest/case_studies/isobutanol/index.html';
const REPO = 'https://github.com/sarangbhagwat/nskinetics';

export function mountAbout(el, ctx) {
  const { data } = ctx;
  const m = data.meta;
  const raw = data.raw;
  const ext = (href, text) => h('a', { href, target: '_blank', rel: 'noopener', text });
  const has = (x) => (Array.isArray(x) ? x.length > 0 : x != null && !(typeof x === 'object' && !Object.keys(x).length));
  const sensCount = data.scenarioIds.filter((id) => has(data.scenario(id).tea?.sensitivity)).length;
  // "How the 3D model is drawn": scene.globalDrawingNotes() (optional), e.g. exaggerated pipe diameters
  const drawList = h('ul', { class: 'tw-list' });
  const drawSec = section('How the 3D model is drawn', h('div', {},
    h('p', { class: 'tw-note', text: 'The 3D plant is a teaching drawing built from the simulated sizes; where it departs from them, it says so here and in each unit\'s "How this is drawn" notes.' }), drawList), { id: 'drawing' });
  drawSec.hidden = true;
  const availability = [
    ['Scenarios', `${data.scenarioIds.length}: ${data.scenarioIds.map((id) => data.scenario(id).label).join(' · ')}`],
    ['TEA sensitivity', sensCount ? `exported for ${sensCount} of ${data.scenarioIds.length} scenarios` : 'not exported'],
    ['Phase-equilibrium curves', has(raw.thermo) ? `exported (${Object.keys(raw.thermo).join(', ')})` : 'not exported'],
    ['Feeding-strategy surface', has(raw.feeding_surface) ? 'exported' : 'not exported'],
  ];
  const body = h('div', { class: 'tw-ws__pad tw-about' },
    h('p', { class: 'tw-ws__lead', text: 'An interactive 3D model of a corn dry-grind biorefinery that makes fuel ethanol and isobutanol, built for chemical engineering courses. The plant numbers (flows, temperatures, sizes, duties, costs) are read from converged BioSTEAM simulations of nskinetics.biorefineries.isobutanol.' }),
    section('Where the numbers come from', h('ul', { class: 'tw-list' },
      h('li', { text: 'Plant, inspector, Explore, Streams, Economics, scenario comparison: read from a converged BioSTEAM simulation of each scenario; the twin only converts units and adds up.' }),
      h('li', { text: 'Fermentation lab, live runs: a JavaScript port of the NSKinetics kinetic model, run in your browser and tested against the RoadRunner solution of the same model.' }),
      h('li', { text: 'Fermentation lab, plant-wide results for a changed feeding: read from full flowsheet simulations on a grid of feeding strategies. At a simulated strategy the simulated plant is shown. Between two simulated strategies that fire the same number of spikes and differ in no other step (number of fermentors, units in use), a straight-line estimate is shown, labelled as an estimate, with the two plants\' values under it and no better/worse verdict; the true value usually, not always, lies between them. Across a step nothing is estimated. Not offered for strain changes.' }),
      h('li', { text: 'Batch time of a stalled batch: the model harvests the fermentor where glucose, rounded to whole g/L, stops falling. When a batch stalls with its leftover sugar on a rounding boundary, the fifth digit of the charge decides the harvest, in the flowsheet as much as in the lab: two almost equal feeding strategies can then differ by tens of hours of batch time, and with it in the number of fermentors and the capital cost. The fermentation lab marks such a batch time "not well defined" and gives a range.' }),
      h('li', { text: 'Distillation lab, "your design": sizes and duties are estimates from short-cut methods, labelled as such; the plant\'s own columns are the simulated ones.' }),
      h('li', { text: 'Some derived figures (counted-once duties, ratios per kg of alcohol, area totals) are computed here from the simulation results; their tooltips say how.' })), { id: 'provenance-sources' }),
    section('Data provenance', h('div', {},
      kv([
        ['Exported', m.generated ?? '—'],
        ['Schema version', m.schema_version != null ? String(m.schema_version) : '—'],
        ['Operating time', `${num(m.operating_hours, '0f')} h per year`],
        ['Cost basis', `CEPCI ${num(m.cepci, '1f')}, ${m.price_year ?? '—'} dollars`],
        m.python ? ['Python', m.python] : null,
      ]),
      h('h4', { class: 'tw-subhead', text: 'Package versions' }),
      kv(Object.entries(m.versions ?? {}).map(([k, v]) => [k, h('span', { class: 'tw-mono', text: String(v) })]), 'tw-kv--dense'),
      h('h4', { class: 'tw-subhead', text: 'What this build contains' }),
      kv(availability.map(([k, v]) => [k, /not exported/.test(v) ? pill(v, 'neutral') : v])),
      m.unit_conventions ? h('p', { class: 'tw-note', text: m.unit_conventions }) : null), { id: 'prov' }),
    section(`Notes and caveats (${(m.notes ?? []).length})`, h('ol', { class: 'tw-list tw-list--num' }, ...(m.notes ?? []).map((n) => h('li', { text: plainNote(n) }))), { id: 'notes' }),
    (m.warnings?.length || m.excluded?.length) ? section('Warnings from the export', h('ul', { class: 'tw-list' },
      ...(m.warnings ?? []).map((w) => h('li', { text: typeof w === 'string' ? w : JSON.stringify(w) })),
      ...(m.excluded ?? []).map((x) => h('li', { text: `Excluded: ${typeof x === 'string' ? x : `${x.scenario ?? x.id}: ${x.reason ?? ''}`}` }))), { id: 'warn' }) : null,
    section('How to cite and read more', h('div', {},
      h('p', { text: 'Cite the NSKinetics package and the BioSTEAM software it builds on. The case study, its scenarios and the documented minimum selling prices are described in the NSKinetics documentation.' }),
      h('ul', { class: 'tw-list' },
        h('li', {}, ext(CASE, 'Isobutanol biorefinery case study'), ' (scenarios, assumptions, documented MPSPs)'),
        h('li', {}, ext(DOCS, 'NSKinetics documentation')),
        h('li', {}, ext(REPO, 'NSKinetics source code on GitHub')),
        h('li', {}, ext('https://biosteam.readthedocs.io/en/latest/', 'BioSTEAM documentation')))), { id: 'cite' }),
    drawSec,
    section('Keyboard shortcuts', shortcutList(), { id: 'keys', open: false }),
    section('Licence', h('p', {}, 'NSKinetics and this digital twin are released under the MIT licence. ', ext(`${REPO}/blob/main/LICENSE`, 'Read the licence'), '. Three.js (MIT) renders the 3D view.'), { id: 'licence', open: false }));
  el.appendChild(body);
  fillDrawing();
  // the scene may be attached after this workspace mounts
  ctx.bus?.on?.('ui:layout', () => { if (!drawList.childElementCount) fillDrawing(); });

  function fillDrawing() {
    let notes = [];
    try { notes = ctx.scene?.globalDrawingNotes?.() ?? []; } catch (e) { console.error('[ui] scene.globalDrawingNotes failed', e); }
    if (!Array.isArray(notes)) notes = [];
    drawList.replaceChildren(...notes.map((t) => h('li', { text: String(t) })));
    drawSec.hidden = !notes.length;
  }
}
