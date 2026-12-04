// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Fermentation lab (README section 8): the fed-batch kinetic model of V406
// run live in the browser (src/kinetics, the JavaScript port of the package's
// model). The student starts from the active scenario's batch exactly as the
// plant ran it, changes inputs, and sees titer, rate and yield come out.
//
//   registerFermentationLab(ctx)   registers workspace 'fermentation-lab'
//   createLab(el, ctx)             the workspace itself (used by the dev harness)
//
// Consumes  state.scenario (state:scenario), state.reducedMotion, data.*
// Emits     fermentor:frame {t, tau, volumeFraction, glucose, ethanol,
//           isobutanol, cells, aerated, spike} while a batch plays or is
//           scrubbed, and null when playback stops or the workspace hides;
//           camera:focus {type: 'unit', id: 'V406'}; ui:toast (when the shell
//           gives no ui.toast). Sets state.selection and state.cutaway from
//           "Watch in 3D".
// The simulation never runs while the workspace is hidden.
import './lab.css';
import { simulateBatch } from '../kinetics/index.js';
import { h, clear, button, icon, uid, add } from './dom.js';
import { copyText } from '../ui/dom.js';
import { fix, delta, pct, DASH } from './fmt.js';
import { baselineInputs, resolveInputs, applyPatch, carryEdits, describeEdits, editKinds } from './inputs.js';
import { THEORY, statusReport, productRows, harvestReport } from './analysis.js';
import { frameAt, harvestTime, createClock } from './playback.js';
import { trajectoryCSV, inputsJSON, runComments } from './exporters.js';
import { createLineChart } from './chart.js';
import { createPathway } from './pathway.js';
import { createControls } from './controls.js';
import { createPlantView } from './plantview.js';
import { createExperiments } from './expview.js';

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);
const WIDE_AT = 700;          // px of lab width from which the controls get their own column
const PRESENT_WIDE_AT = 900;  // px of lab width from which "Present" puts the readout beside the plot
// "Present" (projector) mode: one key for both labs, so they stay alike
const PRESENT_KEY = 'tw.lab.present';
const readPresent = () => { try { const v = localStorage.getItem(PRESENT_KEY); return v === '1' || v === 'true'; } catch { return false; } };
const clamp = (v, lo, hi) => Math.min(hi, Math.max(lo, v));
// a range of values: "63–118", or the one value when both ends print alike
const rangeText = (a, b, decimals) => (fix(a, decimals) === fix(b, decimals) ? fix(a, decimals) : `${fix(Math.min(a, b), decimals)}–${fix(Math.max(a, b), decimals)}`);
const MAX_PINS = 3;
const FERMENTOR = 'V406';

// colour = identity of the species or step (theme tokens); a second cue is
// always present (end-of-line label, dash pattern of the run)
const SERIES = {
  glucose: ['Glucose', 'Glc', '--c-glucose'], ethanol: ['Ethanol', 'EtOH', '--c-ethanol'],
  isobutanol: ['Isobutanol', 'IBO', '--c-isobutanol'], cells: ['Cells', 'Cells', '--c-cells'],
  acetate: ['Acetate', 'Ac', '--c-acetate'], pyruvate: ['Pyruvate', 'Pyr', '--c-oxygen'],
  acetaldehyde: ['Acetaldehyde', 'AcAld', '--c-gas'], active_cells: ['Active cells', 'Active', '--c-solids'],
  acetolactate: ['Acetolactate', 'AL', '--c-glucose'], dihydroxyisovalerate: ['DHIV', 'DHIV', '--c-water'],
  ketoisovalerate: ['KIV', 'KIV', '--c-cells'], isobutyraldehyde: ['Isobutyraldehyde', 'IBAld', '--c-isobutanol'],
  r1: ['r1 glycolysis', 'r1', '--c-glucose'], r3: ['r3 Pdc (pyruvate → acetaldehyde)', 'r3', '--c-oxygen'], r6: ['r6 Adh1 (→ ethanol)', 'r6', '--c-ethanol'],
  r2: ['r2 pyruvate oxidation (TCA)', 'r2', '--c-oxygen'], r4: ['r4 acetate formation', 'r4', '--c-acetate'], r5: ['r5 acetate oxidation', 'r5', '--c-gas'],
  r7: ['r7 growth on glucose', 'r7', '--c-cells'], r8: ['r8 growth on acetate', 'r8', '--c-solids'],
  r13: ['r13 ALS', 'r13', '--c-glucose'], r14: ['r14 KARI', 'r14', '--c-water'], r15: ['r15 DHAD', 'r15', '--c-oxygen'],
  r16: ['r16 KDC', 'r16', '--c-cells'], r17: ['r17 Adh6 (→ isobutanol)', 'r17', '--c-isobutanol'],
  OUR_demand: ['Oxygen the cells ask for', 'demand', '--c-isobutanol'], OUR: ['Oxygen uptake (OUR)', 'OUR', '--c-oxygen'],
  OTR_max: ['Transfer limit kLa·C*', 'limit', '--c-gas', '6 3'], f_O2: ['Oxygen factor f_O2 (1 = enough)', 'f_O2', '--c-oxygen'],
  mu: ['Specific growth rate μ', 'μ', '--c-cells'], qs: ['Specific glucose uptake qs', 'qs', '--c-glucose'],
  volume: ['Working volume', 'V', '--c-water'], feed_volume_added: ['Feed added', 'feed', '--c-glucose'],
  n_spikes: ['Spikes fired', 'spikes', '--c-glucose'],
  ethanol_yield: ['Ethanol yield', 'EtOH', '--c-ethanol'], isobutanol_yield: ['Isobutanol yield', 'IBO', '--c-isobutanol'],
  carbon_recovery: ['Carbon recovered', 'C', '--c-solids'],
};
const DECIMALS = { n_spikes: 0, f_O2: 2, volume: 3, feed_volume_added: 3, carbon_recovery: 4 };
const serie = (key) => ({ key, label: SERIES[key][0], short: SERIES[key][1], color: `var(${SERIES[key][2]})`, dash: SERIES[key][3], decimals: DECIMALS[key] });
const MAIN_SERIES = ['glucose', 'ethanol', 'isobutanol', 'cells', 'acetate', 'pyruvate', 'acetaldehyde', 'active_cells'];
const MAIN_HIDDEN = ['pyruvate', 'acetaldehyde', 'active_cells'];

// the second chart: one y axis per panel, never two scales on one plot
const DETAILS = [
  { id: 'rates', label: 'Rates: glycolysis and ethanol branch', panels: [{ yLabel: 'Rate', units: 'g/L/h', keys: ['r1', 'r3', 'r6'] }],
    note: 'Each rate is in grams of the step’s own substrate per litre per hour.' },
  { id: 'rates_side', label: 'Rates: respiration, acetate, growth', panels: [{ yLabel: 'Rate', units: 'g/L/h', keys: ['r2', 'r4', 'r5', 'r7', 'r8'] }],
    note: 'Respiration (r2, r5) and growth on acetate (r8) run only while the air is on.' },
  { id: 'rates_ibo', label: 'Rates: isobutanol pathway', panels: [{ yLabel: 'Rate', units: 'g/L/h', keys: ['r13', 'r14', 'r15', 'r16', 'r17'] }],
    note: 'All zero in a strain without the pathway (ALS capacity k₁₃ = 0).' },
  { id: 'intermediates', label: 'Intermediates', panels: [{ yLabel: 'Concentration', units: 'g/L', keys: ['pyruvate', 'acetaldehyde', 'acetolactate', 'dihydroxyisovalerate', 'ketoisovalerate', 'isobutyraldehyde'] }],
    note: 'A pool that piles up marks the step behind it as too slow.' },
  { id: 'cells', label: 'Cells and growth', panels: [{ yLabel: 'Cell density', units: 'g/L', keys: ['cells', 'active_cells'] },
    { yLabel: 'Specific growth rate μ', units: '1/h', keys: ['mu'], small: true }, { yLabel: 'Specific glucose uptake qs', units: 'g/g cells/h', keys: ['qs'], small: true }],
    note: 'Only the active part of the cells ferments; product inhibition kills it over the batch.' },
  { id: 'oxygen', label: 'Oxygen', panels: [{ yLabel: 'Oxygen', units: 'mmol O₂/L/h', keys: ['OUR_demand', 'OUR', 'OTR_max'] }, { yLabel: 'Oxygen factor', units: '', keys: ['f_O2'], small: true }],
    note: 'When demand passes the transfer limit, uptake is capped and f_O2 drops below 1.' },
  { id: 'volume', label: 'Volume and feed', panels: [{ yLabel: 'Volume', units: '× initial', keys: ['volume', 'feed_volume_added'] }, { yLabel: 'Spikes fired', units: '', keys: ['n_spikes'], small: true }],
    note: 'Every spike adds feed volume and dilutes everything else.' },
  { id: 'yields', label: 'Yields over time', panels: [{ yLabel: 'Yield on glucose added', units: 'g/g', keys: ['ethanol_yield', 'isobutanol_yield'], theory: true }],
    note: 'The yield at harvest is the one the plant reports. Dotted: theoretical maxima.' },
  { id: 'carbon', label: 'Carbon recovery', panels: [{ yLabel: 'Carbon recovered', units: 'fraction', keys: ['carbon_recovery'], yFloor: 'auto', yMinSpan: 0.02 }],
    note: 'Carbon found in sugar, products, cells, by-products and CO₂ over carbon fed. It must stay at 1.' },
];
const LOOK = { main: null, cells: 'cells', intermediates: 'intermediates', oxygen: 'oxygen', volume: 'volume' };
// [id, label, shorter label for panels under 420 px]
const TABS = [['controls', 'Controls'], ['charts', 'More charts', 'Charts'], ['pathway', 'Pathway'], ['plant', 'Plant'], ['experiments', 'Experiments']];

/** Register the lab with the shell (`ctx.ui` from src/ui). */
export function registerFermentationLab(ctx) {
  let lab = null;
  return ctx.ui.registerWorkspace({
    id: 'fermentation-lab', title: 'Fermentation lab', short: 'Ferment', icon: 'flask', order: 30,
    mount(el) { lab = createLab(el, ctx); },
    onShow() { lab?.show(); },
    onHide() { lab?.hide(); },
  });
}

/** Build the lab into `el`. Returns {show(), hide(), state (read-only snapshot for tests)}. */
export function createLab(el, ctx) {
  const { bus, data } = ctx;
  const toast = (message, kind = 'info') => (ctx.ui?.toast ? ctx.ui.toast(message, kind) : bus.emit('ui:toast', { message, kind }));

  // ------------------------------------------------------------------ state
  const baseRuns = new Map();
  const S = {
    scenarioId: null, scenario: null, edits: {}, resolved: null, run: null, baseRun: null, harvest: null,
    pins: [], hidden: new Set(MAIN_HIDDEN), fullRun: false, showPlant: true,
    tab: 'controls', detail: 'rates', pathMode: 'total', pathModeSet: false,
    wide: false, beforeExperiment: null, simMs: 0,
    present: readPresent(),
  };
  let shown = false, dirty = true, raf = 0, playRaf = 0, frameLive = false, dialog = null, pinSeq = 0;
  const clock = createClock({ duration: 1 });

  function loadScenario() {
    const id = ctx.state.scenario ?? data.raw.defaultScenario;
    const scenario = data.scenario(id);
    if (!scenario) return;
    const changed = S.scenario && S.scenario !== scenario;
    S.scenarioId = scenario.id ?? id;
    S.scenario = scenario;
    S.edits = carryEdits(S.edits, scenario);
    if (!baseRuns.has(S.scenarioId)) baseRuns.set(S.scenarioId, simulateBatch(baselineInputs(scenario)));
    S.baseRun = baseRuns.get(S.scenarioId);
    if (changed) { S.beforeExperiment = null; S.pins = S.pins.filter((p) => !p.experiment); experiments.reset(); }
  }

  // ------------------------------------------------------------- skeleton
  const root = h('div', { class: 'lab' });
  const scenarioName = h('span', { class: 'lab-bar__scenario' });
  const changedText = h('span', { class: 'lab-bar__changed' });
  const resetAll = button('Reset all', { icon: 'reset', cls: 'lab-btn--small', title: 'Put every input back to the plant values', onclick: () => { S.edits = {}; S.beforeExperiment = null; invalidate(); } });
  const expandBtn = button('', { icon: 'expand', cls: 'lab-btn--icon lab-expand', 'aria-label': 'Open the lab in a large view', title: 'Large view', onclick: () => toggleExpand() });
  const presentBtn = button('Present', { cls: 'lab-btn--small lab-present-btn', pressed: S.present,
    title: 'Present: open the large view, hide the inputs and tiles, enlarge the chart and its text for a projector', onclick: () => setPresent(!S.present) });
  const kpis = h('div', { class: 'lab-kpis' });
  const statusPill = h('span', { class: 'lab-pill' });
  const bar = h('div', { class: 'lab-bar' },
    h('div', { class: 'lab-bar__row lab-bar__row--head' }, scenarioName, presentBtn, expandBtn),
    h('div', { class: 'lab-bar__row lab-bar__row--state' }, statusPill, changedText, resetAll),
    kpis);

  const resultsEl = h('section', { class: 'lab-results', 'aria-label': 'Results of this batch' });
  const statusEl = h('div', { class: 'lab-status' });

  // main chart
  const mainChart = createLineChart({ height: 250, label: 'Concentrations over the batch', onSeek: (t) => seek(t, true), onHover: (t) => syncCursor(t, mainChart),
    onToggle: (key) => { if (S.hidden.has(key)) S.hidden.delete(key); else S.hidden.add(key); renderCharts(); } });
  const rangeBtns = {
    tau: h('button', { type: 'button', class: 'lab-seg__btn', text: 'To harvest', onclick: () => { S.fullRun = false; renderCharts(); renderPlayback(); } }),
    full: h('button', { type: 'button', class: 'lab-seg__btn', text: 'Whole run', onclick: () => { S.fullRun = true; renderCharts(); renderPlayback(); } }),
  };
  const plantToggle = h('input', { type: 'checkbox', checked: true, onchange: (e) => { S.showPlant = e.target.checked; renderCharts(); } });
  const pinBtn = button('Pin this run', { icon: 'pin', cls: 'lab-btn--small', onclick: () => pinRun() });
  const pinsEl = h('div', { class: 'lab-pins' });
  const chartMsg = h('p', { class: 'lab-chart__msg', hidden: true });
  const chartTools = h('div', { class: 'lab-toolbar lab-main__tools' },
    h('div', { class: 'lab-seg', role: 'group', 'aria-label': 'Time range' }, rangeBtns.tau, rangeBtns.full),
    h('label', { class: 'lab-check' }, plantToggle, h('span', { text: 'Plant (dashed)' })),
    pinBtn);
  const chartSec = h('section', { class: 'lab-main', 'aria-label': 'Concentrations over time' }, chartTools, chartMsg, mainChart.el, pinsEl);

  // playback
  const playBtn = button('Play', { icon: 'play', cls: 'lab-btn--primary lab-play', onclick: () => (clock.playing ? pause() : play()) });
  const stopBtn = button('', { icon: 'stop', cls: 'lab-btn--icon', 'aria-label': 'Stop playback', title: 'Stop: back to harvest, release the 3D fermentor', onclick: () => stop() });
  const scrub = h('input', { type: 'range', class: 'lab-scrub', min: 0, max: 1000, step: 1, value: 1000, 'aria-label': 'Batch time' });
  scrub.addEventListener('input', () => seek(clock.duration * Number(scrub.value) / 1000, true));
  const timeText = h('output', { class: 'lab-play__time' });
  const speed = h('select', { class: 'lab-select lab-select--small', 'aria-label': 'Playback speed', onchange: (e) => clock.setSpeed(Number(e.target.value), performance.now()) },
    [0.5, 1, 2, 4].map((v) => h('option', { value: v, selected: v === 1, text: `${v}×` })));
  const WATCH_TITLE = 'Select fermentor V406 in the plant, cut it open and play this batch in it';
  const watchBtn = button('Watch in 3D', { icon: 'cube', cls: 'lab-btn--small', title: WATCH_TITLE, onclick: () => watch3D() });
  // Without WebGL the application runs with no 3D scene (`ctx.scene` is null; `ctx.ui.has3D` is
  // false). The lab never touches the scene itself: it only emits `fermentor:frame` and
  // `camera:focus`, which then have no listener. Its own playback, charts and readout are complete
  // without it; only "Watch in 3D" has nothing to show, and says so.
  const has3D = () => ctx.ui?.has3D !== false;
  const no3dNote = h('span', { class: 'lab-play__no3d', id: uid('lab-no3d'), hidden: true,
    text: 'Needs the 3D view, which is unavailable in this browser. Play and the time slider work without it.' });
  // the same words the 3D view shows above V406 (fermentor:frame label)
  const playReadout = h('p', { class: 'lab-play__readout' });
  const playEl = h('section', { class: 'lab-playback', 'aria-label': 'Playback of the batch' },
    h('div', { class: 'lab-playback__row' }, playBtn, stopBtn, scrub, timeText),
    playReadout,
    h('div', { class: 'lab-playback__row lab-playback__row--sub' }, h('label', { class: 'lab-check' }, h('span', { text: 'Speed' }), speed), watchBtn, no3dNote));

  // tabs
  const tabButtons = {}, tabPanels = {};
  const tablist = h('div', { class: 'lab-tabs', role: 'tablist', 'aria-label': 'Lab sections' });
  for (const [id, label, short] of TABS) {
    const pid = uid('lab-panel');
    const tab = h('button', { type: 'button', class: 'lab-tab', role: 'tab', id: `${pid}-tab`, 'aria-controls': pid, onclick: () => setTab(id, true) },
      short ? [h('span', { class: 'lab-tab__long', text: label }), h('span', { class: 'lab-tab__short', text: short })] : label);
    tab.addEventListener('keydown', (e) => {
      const ids = TABS.map((t) => t[0]).filter((t) => !tabButtons[t].hidden);
      const i = ids.indexOf(id);
      const j = e.key === 'ArrowRight' ? i + 1 : e.key === 'ArrowLeft' ? i - 1 : e.key === 'Home' ? 0 : e.key === 'End' ? ids.length - 1 : null;
      if (j === null) return;
      e.preventDefault();
      const next = ids[(j + ids.length) % ids.length];
      setTab(next, true);
      tabButtons[next].focus();
    });
    tabButtons[id] = tab;
    tabPanels[id] = h('div', { class: `lab-panel lab-panel--${id}`, role: 'tabpanel', id: pid, 'aria-labelledby': `${pid}-tab`, hidden: true });
    add(tablist, tab);
  }

  const controls = createControls({
    scenario: () => S.scenario, edits: () => S.edits, values: () => S.resolved?.values ?? {},
    edit: (patch) => { S.edits = applyPatch(S.scenario, S.edits, patch); invalidate(); },
  });
  const controlsHost = h('div', { class: 'lab-controls-host' }, controls.el);
  add(tabPanels.controls, controlsHost);

  // more charts
  const detailSelect = h('select', { class: 'lab-select', 'aria-label': 'Which chart', onchange: (e) => { S.detail = e.target.value; buildDetail(); renderCharts(); } },
    DETAILS.map((d) => h('option', { value: d.id, text: d.label })));
  const detailNote = h('p', { class: 'lab-note' });
  const detailHost = h('div', { class: 'lab-detail' });
  let detailCharts = [];
  add(tabPanels.charts, h('div', { class: 'lab-toolbar' }, detailSelect), detailNote, detailHost);

  const pathway = createPathway({ onMode: (m) => { S.pathMode = m; S.pathModeSet = true; renderPathway(); } });
  add(tabPanels.pathway, pathway.el);

  const plantView = createPlantView({
    plantData: () => data.raw, scenario: () => S.scenario, scenarioId: () => S.scenarioId,
    unitState: () => data.unitState(FERMENTOR, S.scenarioId), unit: () => data.unit(FERMENTOR),
    edits: () => S.edits, values: () => S.resolved?.values ?? {}, run: () => S.run, baseRun: () => S.baseRun,
    minFont: () => chartLayout().minFont, inoculum: () => S.resolved?.inoculum ?? 'held', harvest: () => S.harvest,
    resetNonFeeding: () => {
      S.edits = Object.fromEntries(Object.entries(S.edits).filter(([k]) => k === 'feeding.target_conc' || k === 'feeding.max_n_spikes'));
      invalidate();
    },
  });
  add(tabPanels.plant, plantView.el);

  const experiments = createExperiments({
    env: () => (S.scenario ? { scenario: S.scenario, base: baselineInputs(S.scenario), baseRun: S.baseRun, plantData: data.raw } : null),
    start: (e) => startExperiment(e),
    restore: () => {
      if (S.beforeExperiment) S.edits = carryEdits(S.beforeExperiment, S.scenario);
      S.beforeExperiment = null;
      S.pins = S.pins.filter((p) => !p.experiment);
      invalidate();
    },
    lookAt: (chart) => {
      if (chart === 'pathway') setTab('pathway', true);
      else if (LOOK[chart]) { S.detail = LOOK[chart]; detailSelect.value = S.detail; buildDetail(); setTab('charts', true); }
      const target = chart === 'main' ? chartSec : tabPanels[S.tab];
      target.scrollIntoView({ block: 'nearest', behavior: ctx.state.reducedMotion ? 'auto' : 'smooth' });
    },
  });
  add(tabPanels.experiments, experiments.el);

  // export
  const diagBox = h('input', { type: 'checkbox' });
  const footer = h('section', { class: 'lab-export', 'aria-label': 'Export' },
    h('div', { class: 'lab-export__row' },
      button('Copy trajectory (CSV)', { icon: 'copy', cls: 'lab-btn--small', onclick: () => copy('trajectory', trajectoryCSV(S.run, { diagnostics: diagBox.checked, comments: runComments({ scenario: S.scenario, edits: S.edits, run: S.run }) })) }),
      button('Copy inputs (JSON)', { icon: 'copy', cls: 'lab-btn--small', onclick: () => copy('inputs', inputsJSON({ scenario: S.scenario, edits: S.edits, inputs: S.resolved.inputs, run: S.run })) })),
    h('label', { class: 'lab-check' }, diagBox, h('span', { text: 'Include rates, gas exchange and balances in the CSV' })));
  const modelNote = h('p', { class: 'lab-note lab-modelnote' });

  const left = h('div', { class: 'lab-left' });
  // chart and playback together: side by side with the plot in "Present" mode
  const stage = h('div', { class: 'lab-stage' }, chartSec, playEl);
  const right = h('div', { class: 'lab-right' }, resultsEl, statusEl, stage, tablist, Object.values(tabPanels), footer, modelNote);
  const body = h('div', { class: 'lab-body' }, left, right);
  add(root, bar, body);
  const placeholder = h('div', { class: 'lab-away', hidden: true },
    h('p', { text: 'The lab is open in the large view.' }), button('Bring it back here', { icon: 'shrink', onclick: () => toggleExpand(false) }));
  el.classList.add('lab-host');
  add(el, root, placeholder);

  // ------------------------------------------------------------ simulation
  function invalidate() {
    dirty = true;
    if (shown && !raf) raf = requestAnimationFrame(() => { raf = 0; simulate(); });
  }
  function simulate() {
    if (!shown || !S.scenario) return;
    dirty = false;
    S.resolved = resolveInputs(S.scenario, S.edits);
    const t0 = performance.now();
    try { S.run = simulateBatch(S.resolved.inputs); } catch (e) {
      console.error('[lab] simulateBatch failed', e);
      S.run = { status: 'integration_failed', ok: false, message: String(e?.message ?? e), t: [], series: {}, events: {}, results: {}, inputs: S.resolved.inputs };
    }
    S.simMs = performance.now() - t0;
    S.harvest = harvestReport(S.run);         // is the batch time well defined? (analysis.js)
    const tau = hasTrajectory() ? harvestTime(S.run) : 0;
    clock.setDuration(tau);
    render();
    if (frameLive) emitFrame();
  }
  const hasTrajectory = () => (S.run?.t?.length ?? 0) > 1 && !!S.run.series?.glucose;

  // --------------------------------------------------------------- render
  function render() {
    // Keep the control in use where it is on screen: the blocks above it (status box, tiles,
    // table) change height with the result, and not every browser anchors the scroll position.
    const active = root.ownerDocument.activeElement;
    const held = active && active !== root && root.contains(active) ? active : null;
    const heldTop = held ? held.getBoundingClientRect().top : 0;
    renderBar();
    renderResults();
    controls.sync();
    renderCharts();
    renderPlayback();
    renderPathway();
    if (S.tab === 'plant') plantView.update();
    if (S.tab === 'experiments') experiments.update();
    const st = S.run?.stats ?? {};
    modelNote.textContent = `Model: ${S.scenario.kinetics?.model?.name ?? 'fed-batch yeast kinetics'}, integrated in your browser (${fix(S.simMs, 0)} ms${isNum(st.kinetic_runs) ? `, ${st.kinetic_runs} integration${st.kinetic_runs === 1 ? '' : 's'}` : ''}). Your batch is computed here by a JavaScript port of the fermentor’s kinetic model, tested against RoadRunner, the solver the flowsheet uses. “Plant” (dashed) is the batch exported from the BioSTEAM flowsheet for this scenario. The Plant tab marks each number as exported, computed here, or estimated. Concentrations are per litre of water. The batch time is read where glucose, rounded to whole g/L, stops falling (the flowsheet’s rule). For a batch that stalls with sugar left, or creeps to its end, that moment can hinge on the fifth digit of the charge, in the flowsheet as much as here: two almost equal feeding strategies can then differ by tens of hours of batch time, and with it in the number of fermentors and the capital cost. The lab says so where it finds it (“not well defined”) and gives a range.`;
    if (held?.isConnected) {
      const shift = held.getBoundingClientRect().top - heldTop;
      if (Math.abs(shift) >= 1) {
        const sp = scrollParent(root);
        if (sp) sp.scrollTop += shift; else root.ownerDocument.defaultView?.scrollBy(0, shift);
      }
    }
  }

  function renderBar() {
    scenarioName.textContent = S.scenario.label ?? S.scenarioId;
    scenarioName.title = S.scenario.description ?? '';
    const kinds = editKinds(S.scenario, S.edits);
    const parts = ['feeding', 'initial', 'aeration', 'strain'].filter((k) => kinds[k]).map((k) => `${kinds[k]} ${k === 'initial' ? 'charge' : k}`);
    changedText.textContent = kinds.total ? `${kinds.total} input${kinds.total === 1 ? '' : 's'} changed` : 'Inputs as the plant ran it';
    changedText.title = kinds.total ? `Changed: ${parts.join(', ')}` : '';
    changedText.classList.toggle('is-changed', kinds.total > 0);
    resetAll.disabled = kinds.total === 0;
    const rep = statusReport(S.run, S.resolved.values);
    statusPill.className = `lab-pill lab-pill--${rep.tone}`;
    add(clear(statusPill), icon(rep.tone === 'good' ? 'check' : 'warn'), h('span', { text: rep.label }));
    // key numbers, always in view
    const r = S.run.results ?? {}, b = S.baseRun.results ?? {};
    const cell = (label, v, base, decimals, unit) => {
      const d = isNum(v) && isNum(base) ? v - base : null;
      const moved = isNum(d) && Math.abs(d) >= 0.5 * 10 ** -decimals;
      return h('div', { class: 'lab-kpi' }, h('span', { class: 'lab-kpi__label', text: label }),
        h('span', { class: 'lab-kpi__value' }, fix(v, decimals), h('span', { class: 'lab-kpi__unit', text: ` ${unit}` })),
        h('span', { class: `lab-kpi__delta${moved ? ' is-moved' : ''}`, text: moved ? delta(d, decimals) : kinds.total ? 'no change' : 'plant' }));
    };
    // a batch time that is not well defined is shown as the range of its candidates, without a difference
    const hv = S.harvest;
    const tauCell = hv?.ill
      ? h('div', { class: 'lab-kpi lab-kpi--range' }, h('span', { class: 'lab-kpi__label', text: 'Batch time τ' }),
        h('span', { class: 'lab-kpi__value' }, rangeText(hv.low.tau, hv.high.tau, 0), h('span', { class: 'lab-kpi__unit', text: ' h' })),
        h('span', { class: 'lab-kpi__delta is-moved', text: 'not well defined' }))
      : cell('Batch time τ', r.tau, b.tau, 1, 'h');
    add(clear(kpis), cell('Ethanol', r.ethanol_titer, b.ethanol_titer, 1, 'g/L'), cell('Isobutanol', r.isobutanol_titer, b.isobutanol_titer, 1, 'g/L'),
      tauCell, cell('Yield, both', r.combined_yield, b.combined_yield, 3, 'g/g'));
  }

  function renderResults() {
    const r = S.run.results ?? {}, b = S.baseRun.results ?? {};
    const val = (v, base, decimals) => {
      const d = isNum(v) && isNum(base) ? v - base : null;
      const moved = isNum(d) && Math.abs(d) >= 0.5 * 10 ** -decimals;
      return [h('span', { class: 'lab-num', text: fix(v, decimals) }), h('span', { class: `lab-delta${moved ? ' is-moved' : ''}`, text: moved ? delta(d, decimals) : '' })];
    };
    const hv = S.harvest?.ill ? S.harvest : null;
    // productivity is titer ÷ batch time: a range when the batch time is one
    const prodRange = (id) => {
      const range = hv?.range(`${id}_productivity`);
      if (!range || !(range[1] > 0)) return null;
      return [h('span', { class: 'lab-num', text: rangeText(range[0], range[1], 2) }), h('span', { class: 'lab-delta is-moved', text: 'τ not well defined' })];
    };
    const rows = productRows(r, b).map((p) => h('tr',
      h('th', { scope: 'row' }, h('span', { class: 'lab-swatch', style: { background: `var(--c-${p.id})` } }), p.label),
      h('td', val(p.titer, p.titerBase, 1)),
      h('td', h('span', { class: 'lab-num', text: fix(p.yield, 3) }),
        h('span', { class: 'lab-theory', text: isNum(p.ofTheory) ? `${pct(p.ofTheory, 0)} of ${fix(p.theory, 3)}` : '' }), val(p.yield, p.yieldBase, 3)[1]),
      h('td', prodRange(p.id) ?? val(p.productivity, p.productivityBase, 2))));
    const cap = S.resolved.values['feeding.max_n_spikes'];
    const tile = (label, v, base, decimals, unit, extra) => h('div', { class: 'lab-tile' },
      h('span', { class: 'lab-tile__label', text: label }),
      h('span', { class: 'lab-tile__value' }, fix(v, decimals), unit ? h('span', { class: 'lab-tile__unit', text: ` ${unit}` }) : null),
      h('span', { class: 'lab-tile__delta', text: extra ?? (isNum(v) && isNum(base) && Math.abs(v - base) >= 0.5 * 10 ** -decimals ? `${delta(v - base, decimals)} vs plant` : '') }));
    add(clear(resultsEl), 
      h('div', { class: 'lab-scroll' }, h('table', { class: 'lab-table' },
        h('caption', { class: 'lab-sr', text: 'Titer, yield and productivity at harvest, with the change against the plant batch' }),
        h('thead', h('tr', h('th', { scope: 'col' }, h('span', { class: 'lab-sr', text: 'Product' })),
          h('th', { scope: 'col' }, 'Titer', h('span', { class: 'lab-th__unit', text: 'g/L' })),
          h('th', { scope: 'col' }, 'Yield', h('span', { class: 'lab-th__unit', text: 'g/g glucose' })),
          h('th', { scope: 'col' }, 'Productivity', h('span', { class: 'lab-th__unit', text: 'g/L/h' })))),
        h('tbody', rows))),
      h('details', { class: 'lab-basis' }, h('summary', { text: 'Theoretical yields' }),
        h('p', { class: 'lab-note', text: `Ethanol ${fix(THEORY.ethanol.value, 3)} g/g: ${THEORY.ethanol.basis}. Isobutanol ${fix(THEORY.isobutanol.value, 3)} g/g: ${THEORY.isobutanol.basis}. The model’s own stoichiometry along the pathway gives ${fix(THEORY.ethanol.model, 3)} and ${fix(THEORY.isobutanol.model, 3)} g/g; cells, acetate and respiration take the rest. Yields count all glucose added (charge and spikes); productivity is titer ÷ batch time.` })),
      h('div', { class: 'lab-tiles' },
        hv ? h('div', { class: 'lab-tile lab-tile--range' }, h('span', { class: 'lab-tile__label', text: 'Batch time τ' }),
          h('span', { class: 'lab-tile__value' }, rangeText(hv.low.tau, hv.high.tau, 0), h('span', { class: 'lab-tile__unit', text: ' h' })),
          h('span', { class: 'lab-tile__delta', text: 'not well defined' }))
          : tile('Batch time τ', r.tau, b.tau, 1, 'h'),
        tile('Spikes fired', r.n_spikes, b.n_spikes, 0, '', isNum(cap) ? `of ${fix(cap, 0)} allowed` : null),
        tile('Final volume', r.volume_ratio, b.volume_ratio, 2, '× initial'),
        tile('O₂ taken up', r.cumulative_O2, b.cumulative_O2, 0, 'mmol/L'),
        tile('Cells at harvest', r.cell_density, b.cell_density, 1, 'g/L'),
        tile('Glucose left', r.glucose_residual, b.glucose_residual, 1, 'g/L')));
    const rep = statusReport(S.run, S.resolved.values);
    const notes = S.resolved.notes ?? [];
    clear(statusEl);
    statusEl.className = `lab-status lab-status--${rep.tone}`;
    statusEl.hidden = rep.tone === 'good' && !rep.advice.length && !notes.length;
    add(statusEl, h('p', { class: 'lab-status__text' }, h('b', { text: `${rep.label}. ` }), rep.text),
      rep.harvest ? h('p', { class: 'lab-status__text lab-status__harvest', text: rep.harvest }) : null,
      rep.advice.length ? h('ul', { class: 'lab-status__advice' }, rep.advice.map((a) => h('li', { text: a }))) : null,
      notes.map((n) => h('p', { class: 'lab-note', text: n })));
  }

  const plantRun = () => {
    const f = S.scenario.fermentation;
    return f?.t?.length ? { t: f.t, series: f.series, events: f.events } : S.baseRun;
  };
  function chartRuns(keys) {
    const has = (run) => keys.some((k) => run.series?.[k]);
    const runs = [{ id: 'main', label: 'This batch', short: 'This', kind: 'main', run: S.run }];
    // the exported trajectory where it has every series of the chart, else the same inputs recomputed here
    const exported = plantRun();
    if (S.showPlant && keys.every((k) => exported.series?.[k])) runs.push({ id: 'plant', label: 'Plant: exported from the flowsheet', short: 'Plant', kind: 'plant', run: exported });
    else if (S.showPlant && has(S.baseRun)) runs.push({ id: 'plant', label: 'Plant inputs, recomputed here', short: 'Plant', kind: 'plant', run: S.baseRun });
    S.pins.forEach((p, i) => { if (has(p.run)) runs.push({ id: p.id, label: p.name, short: `Pin ${i + 1}`, kind: 'pin', slot: i, run: p.run }); });
    return runs;
  }
  function xMax() {
    if (!hasTrajectory()) return 1;
    const last = S.run.t[S.run.t.length - 1];
    return S.fullRun ? last : Math.max(harvestTime(S.run), last * 1e-6);
  }
  const markers = () => ({ spikes: S.run.events?.spike_times ?? S.run.events?.spikes ?? [], aerationEnd: S.run.events?.aeration_end, tau: S.run.events?.tau });

  function renderCharts() {
    const ok = hasTrajectory();
    chartMsg.hidden = ok;
    mainChart.el.hidden = !ok;
    if (!ok) { chartMsg.textContent = 'No trajectory for these inputs. See the status above for what to change.'; return; }
    rangeBtns.tau.classList.toggle('is-on', !S.fullRun); rangeBtns.tau.setAttribute('aria-pressed', String(!S.fullRun));
    rangeBtns.full.classList.toggle('is-on', S.fullRun); rangeBtns.full.setAttribute('aria-pressed', String(S.fullRun));
    const tau = S.run.events?.tau;
    mainChart.update({ xMax: xMax(), yLabel: 'Concentration', yUnits: 'g/L', series: MAIN_SERIES.map(serie), runs: chartRuns(MAIN_SERIES), hidden: S.hidden,
      markers: markers(), shadeFrom: S.fullRun ? tau : null });
    mainChart.setPlayhead(playheadShown() ? clock.t : null);
    if (S.tab === 'charts') {
      const def = DETAILS.find((d) => d.id === S.detail);
      if (detailCharts.length !== def.panels.length) buildDetail();
      def.panels.forEach((p, i) => {
        detailCharts[i].update({ xMax: xMax(), yLabel: p.yLabel, yUnits: p.units, yFloor: p.yFloor, yMinSpan: p.yMinSpan, series: p.keys.map(serie), runs: chartRuns(p.keys), hidden: new Set(),
          markers: markers(), shadeFrom: S.fullRun ? tau : null,
          lines: p.theory ? [{ value: THEORY.ethanol.value, label: 'ethanol max' }, ...(S.run.results?.isobutanol_titer > 0.05 ? [{ value: THEORY.isobutanol.value, label: 'isobutanol max' }] : [])] : [] });
        detailCharts[i].setPlayhead(playheadShown() ? clock.t : null);
      });
    }
    renderPins();
  }
  function buildDetail() {
    detailCharts.forEach((c) => c.destroy());
    const def = DETAILS.find((d) => d.id === S.detail);
    detailNote.textContent = def.note;
    detailCharts = def.panels.map((p) => createLineChart({ height: p.small ? 170 : 240, label: `${p.yLabel} over the batch`,
      onSeek: (t) => seek(t, true), onHover: (t) => syncCursor(t, null) }));
    add(clear(detailHost), detailCharts.map((c) => c.el));
    layoutCharts();
  }
  function syncCursor(t, from) {
    for (const c of [mainChart, ...detailCharts]) if (c !== from) c.setCursor(t);
  }

  function renderPins() {
    pinBtn.disabled = S.pins.filter((p) => !p.experiment).length >= MAX_PINS || !hasTrajectory();
    pinBtn.title = pinBtn.disabled ? `Up to ${MAX_PINS} pinned runs: remove one first` : 'Keep this run on the charts to compare with what you try next';
    const have = [...pinsEl.querySelectorAll('.lab-pin')].map((n) => n.dataset.id).join();
    if (have === S.pins.map((p) => p.id).join()) return;      // do not rebuild while a name is being typed
    clear(pinsEl);
    S.pins.forEach((p, i) => {
      const name = h('input', { type: 'text', class: 'lab-pin__name', value: p.name, maxlength: 40, 'aria-label': `Name of pinned run ${i + 1}`,
        onchange: (e) => { p.name = e.target.value.trim() || `Pin ${i + 1}`; e.target.value = p.name; renderCharts(); } });
      add(pinsEl, h('div', { class: 'lab-pin', dataset: { id: p.id } }, h('span', { class: 'lab-pin__tag', text: `Pin ${i + 1}` }), name,
        h('button', { type: 'button', class: 'lab-btn lab-btn--icon lab-btn--ghost', 'aria-label': `Remove pinned run ${p.name}`, title: 'Remove',
          onclick: () => { S.pins = S.pins.filter((x) => x !== p); renderCharts(); } }, icon('close'))));
    });
  }
  function pinName() {
    const changes = describeEdits(S.scenario, S.edits);
    if (!changes.length) return `${S.scenarioId}: plant inputs`;
    const first = `${changes[0].label} ${changes[0].to === null ? 'none' : fix(changes[0].to, Math.abs(changes[0].to) >= 10 ? 0 : 2)}`;
    return changes.length === 1 ? first : `${first} +${changes.length - 1} more`;
  }
  function pinRun(name, experiment = false) {
    if (!hasTrajectory()) return;
    if (!experiment && S.pins.filter((p) => !p.experiment).length >= MAX_PINS) return;
    S.pins.push({ id: `pin${(pinSeq += 1)}`, name: (name ?? pinName()).slice(0, 40), run: S.run, experiment });
    renderCharts();
    if (!experiment) toast('Run pinned. It stays on the charts while you change inputs.', 'good');
  }

  function renderPathway() {
    if (S.tab !== 'pathway' || !hasTrajectory()) return;
    pathway.update({ run: S.run, time: clock.t, mode: S.pathMode });
  }

  // --------------------------------------------------------------- playback
  const playheadShown = () => frameLive || clock.playing || clock.t < clock.duration - 1e-9;
  function renderPlayback() {
    const ok = hasTrajectory();
    playBtn.disabled = stopBtn.disabled = scrub.disabled = !ok;
    const no3D = !has3D();
    watchBtn.disabled = !ok || no3D;
    no3dNote.hidden = !no3D;
    if (no3D) watchBtn.setAttribute('aria-describedby', no3dNote.id); else watchBtn.removeAttribute('aria-describedby');
    watchBtn.title = no3D ? 'Needs the 3D view' : WATCH_TITLE;
    const t = clock.t, tau = clock.duration;
    if (document.activeElement !== scrub || clock.playing) scrub.value = tau > 0 ? Math.round(1000 * t / tau) : 1000;
    scrub.setAttribute('aria-valuetext', `${fix(t, 1)} of ${fix(tau, 1)} hours`);
    timeText.textContent = ok ? `${fix(t, 1)} / ${fix(tau, 1)} h` : DASH;
    playReadout.textContent = ok ? frameAt(S.run, t)?.label ?? '' : '';
    add(clear(playBtn), icon(clock.playing ? 'pause' : 'play'), h('span', { text: clock.playing ? 'Pause' : 'Play' }));
    const ph = ok && playheadShown() ? Math.min(t, xMax()) : null;
    mainChart.setPlayhead(ph);
    detailCharts.forEach((c) => c.setPlayhead(ph));
  }
  function emitFrame() {
    if (!hasTrajectory()) { release(); return; }
    frameLive = true;
    bus.emit('fermentor:frame', frameAt(S.run, clock.t));
  }
  function release() {
    if (frameLive) bus.emit('fermentor:frame', null);
    frameLive = false;
  }
  let lastPath = 0;
  function tick(now) {
    playRaf = 0;
    if (!shown || !clock.playing) return;
    clock.tick(now);
    emitFrame();
    renderPlayback();
    if (now - lastPath > 120) { lastPath = now; renderPathway(); }
    if (clock.playing) playRaf = requestAnimationFrame(tick);
    else { renderPathway(); }       // reached harvest: the last frame stays until Stop
  }
  function autoPathMode() { if (!S.pathModeSet && S.pathMode !== 'now') S.pathMode = 'now'; }
  function play() {
    if (!hasTrajectory()) return;
    autoPathMode();
    clock.play(performance.now());
    emitFrame();
    renderPlayback();
    if (!playRaf) playRaf = requestAnimationFrame(tick);
  }
  function pause() { clock.pause(); renderPlayback(); }
  function stop() {
    clock.pause();
    clock.seek(clock.duration);
    release();
    if (!S.pathModeSet) S.pathMode = 'total';
    renderPlayback();
    renderPathway();
  }
  function seek(t, user) {
    if (!hasTrajectory()) return;
    clock.seek(t);
    if (user) autoPathMode();
    emitFrame();
    renderPlayback();
    renderPathway();
  }
  function watch3D() {
    // no 3D view: nothing to select or cut open (the shell says why)
    if (!has3D()) { if (!ctx.ui?.refuse3D?.()) toast('The 3D view is unavailable in this browser.', 'warn'); return; }
    if (dialog) toggleExpand(false);
    ctx.setState({ selection: { type: 'unit', id: FERMENTOR }, cutaway: true });
    bus.emit('camera:focus', { type: 'unit', id: FERMENTOR });
    if (ctx.state.reducedMotion) {
      // no autoplay: show the current moment and leave the controls to the student
      emitFrame();
      renderPlayback();
      toast('V406 shows this batch at the playhead. Press Play or drag the time slider.', 'info');
    } else { clock.seek(0); play(); }
  }

  // ------------------------------------------------------------ experiments
  function startExperiment(e) {
    const env = { scenario: S.scenario, base: baselineInputs(S.scenario), baseRun: S.baseRun, plantData: data.raw };
    try {
      const refEdits = applyPatch(S.scenario, {}, e.reference(env));
      const ref = Object.keys(refEdits).length ? simulateBatch(resolveInputs(S.scenario, refEdits).inputs) : S.baseRun;
      const testEdits = applyPatch(S.scenario, {}, e.test({ ...env, refRun: ref }));
      const test = simulateBatch(resolveInputs(S.scenario, testEdits).inputs);
      // some experiments add a third batch that puts the comparison in context
      const also = e.also ? simulateBatch(resolveInputs(S.scenario, applyPatch(S.scenario, {}, e.also({ ...env, refRun: ref }))).inputs) : null;
      if (!S.beforeExperiment) S.beforeExperiment = { ...S.edits };
      S.edits = testEdits;
      S.pins = S.pins.filter((p) => !p.experiment);
      S.pins.push({ id: `pin${(pinSeq += 1)}`, name: e.labels.ref.slice(0, 40), run: ref, experiment: true });
      if (also) S.pins.push({ id: `pin${(pinSeq += 1)}`, name: e.labels.also.slice(0, 40), run: also, experiment: true });
      invalidate();
      return { ref, test, also };
    } catch (err) {
      console.error('[lab] experiment failed', err);
      return { error: String(err?.message ?? err) };
    }
  }

  // ------------------------------------------------------------------ tabs
  function setTab(id, user) {
    if (S.wide && id === 'controls') id = 'charts';
    S.tab = id;
    for (const [tid] of TABS) {
      const on = tid === id;
      tabButtons[tid].setAttribute('aria-selected', String(on));
      tabButtons[tid].tabIndex = on ? 0 : -1;
      tabButtons[tid].classList.toggle('is-on', on);
      tabPanels[tid].hidden = !on;
    }
    if (!S.run) return;
    if (id === 'charts') { if (!detailCharts.length) buildDetail(); renderCharts(); }
    if (id === 'pathway') renderPathway();
    if (id === 'plant') plantView.update();
    if (id === 'experiments' && user) experiments.update();
  }

  // ------------------------------------------------------- layout and size
  function scrollParent(node) {
    for (let p = node.parentElement; p; p = p.parentElement) {
      const o = getComputedStyle(p).overflowY;
      if (o === 'auto' || o === 'scroll') return p;
    }
    return null;
  }
  let labWidth = 0;
  function applyWidth(w) {
    labWidth = w;
    // "Present" hides the control column: the inputs stay reachable in their tab
    const wide = w >= WIDE_AT && !S.present;
    root.classList.toggle('lab--wide', wide);
    root.classList.toggle('lab--roomy', w >= 520);
    root.classList.toggle('lab--tight', w < 420);
    root.classList.toggle('lab--present', S.present);
    root.classList.toggle('lab--pwide', S.present && w >= PRESENT_WIDE_AT);
    root.classList.toggle('lab--large', !!dialog);
    expandBtn.hidden = !dialog && !canExpand();
    if (wide !== S.wide) {
      S.wide = wide;
      tabButtons.controls.hidden = wide;
      if (wide) { add(left, controlsHost); if (S.tab === 'controls') setTab('charts'); } else { add(tabPanels.controls, controlsHost); }
      setTab(S.tab);
    }
    const sp = scrollParent(root);
    root.style.setProperty('--lab-view-h', `${sp ? sp.clientHeight : window.innerHeight}px`);
    root.style.setProperty('--lab-bar-h', `${bar.offsetHeight}px`);
    layoutCharts();
  }
  /**
   * Text size, line width and height of every chart for the place the lab is
   * in: at least 12 px text in the side panel, 14 px in the large view, 16 px
   * and more in "Present" mode, where the main chart also takes all the height
   * the view has left under the bar.
   */
  function chartLayout() {
    const sp = scrollParent(root);
    const viewH = sp ? sp.clientHeight : window.innerHeight;
    const minFont = S.present ? (labWidth >= 1500 ? 18 : 16) : dialog ? 14 : 12;
    const lineWidth = S.present ? 2.5 : 2;
    const grow = S.present ? 1.6 : dialog ? 1.25 : 1;
    let height = dialog ? clamp(Math.round(viewH * 0.5), 300, 440) : S.wide ? 300 : 250;
    if (S.present) {
      const top0 = sp ? root.getBoundingClientRect().top - sp.getBoundingClientRect().top + sp.scrollTop : 0;
      const beside = labWidth >= PRESENT_WIDE_AT;      // toolbar and readout sit beside the plot
      height = Math.max(300, Math.floor(viewH - top0 - bar.offsetHeight - (beside ? 0 : chartTools.offsetHeight + 6) - 18));
    }
    return { minFont, lineWidth, grow, height };
  }
  function layoutCharts() {
    const L = chartLayout();
    mainChart.setLayout({ height: L.height, minFont: L.minFont, lineWidth: L.lineWidth });
    const def = DETAILS.find((d) => d.id === S.detail);
    detailCharts.forEach((c, i) => c.setLayout({ height: Math.round((def?.panels[i]?.small ? 170 : 240) * L.grow), minFont: L.minFont, lineWidth: L.lineWidth }));
    if (S.tab === 'plant' && S.run) plantView.update();
  }
  /** The shell can show the lab in its large view (a wide dialog) and the window has room for one. */
  const canExpand = () => !!ctx.ui?.openDialog && window.innerWidth >= 760;
  /**
   * Present is a projector mode, so it takes the large view: a 360 px side panel has no room
   * for an enlarged chart. Switching it on opens the large view, switching it off returns the
   * lab to its panel, and leaving the large view ends Present (as in the distillation lab).
   * Where there is no large view (no dialog in the shell, or a narrow window, where the panel
   * already has the full width) Present stays in the panel.
   */
  function setPresent(on, { store = true, fromClose = false } = {}) {
    S.present = !!on;
    if (store) { try { localStorage.setItem(PRESENT_KEY, S.present ? '1' : '0'); } catch { /* storage unavailable: the choice lasts for this visit */ } }
    presentBtn.setAttribute('aria-pressed', String(S.present));
    if (S.present && !dialog && shown && canExpand()) toggleExpand(true);
    else if (!S.present && dialog && !fromClose) toggleExpand(false);
    applyWidth(root.getBoundingClientRect().width);
    if (S.present && dialog && typeof requestAnimationFrame === 'function') requestAnimationFrame(() => presentBtn.focus());
  }
  const ro = typeof ResizeObserver === 'function' ? new ResizeObserver((entries) => applyWidth(entries[0].contentRect.width)) : null;
  ro?.observe(root);

  function toggleExpand(open = !dialog) {
    if (open && !dialog && ctx.ui?.openDialog) {
      const holder = h('div', { class: 'lab-dialog' });
      placeholder.hidden = false;
      add(holder, root);
      let closed = false;
      const back = () => {
        if (closed) return;
        closed = true;
        dialog = null;
        el.insertBefore(root, placeholder);
        placeholder.hidden = true;
        add(clear(expandBtn), icon('expand'));
        expandBtn.setAttribute('aria-label', 'Open the lab in a large view');
        mo?.disconnect();
        // the large view was closed (its close button, Esc, the backdrop): Present ends with it
        if (S.present) setPresent(false, { fromClose: true });
        else applyWidth(root.getBoundingClientRect().width);
      };
      dialog = ctx.ui.openDialog({ title: 'Fermentation lab', body: holder, wide: true, onClose: back }) ?? { close() {} };
      applyWidth(root.getBoundingClientRect().width);
      // shells that do not call onClose: notice when the holder leaves the page
      const mo = typeof MutationObserver === 'function' ? new MutationObserver(() => { if (!holder.isConnected) back(); }) : null;
      mo?.observe(document.body, { childList: true, subtree: true });
      add(clear(expandBtn), icon('shrink'));
      expandBtn.setAttribute('aria-label', 'Back to the side panel');
    } else if (!open && dialog) {
      const d = dialog;
      d.close();
      if (dialog === d) {       // a shell that does not call onClose
        dialog = null; el.insertBefore(root, placeholder); placeholder.hidden = true;
        if (S.present) setPresent(false, { fromClose: true });
        else applyWidth(root.getBoundingClientRect().width);
      }
    }
  }

  // ----------------------------------------------------------------- export
  // one way to the clipboard for the whole application: the shell's copyText (Clipboard API where
  // the page may use it, then execCommand, then its copy-by-hand dialog)
  function copy(what, text) {
    copyText(text, { title: `Copy the ${what}` }).then((ok) => {
      if (ok) toast(`Copied the ${what} to the clipboard (${text.length.toLocaleString('en-US')} characters).`, 'good');
    });
  }

  // -------------------------------------------------------------- lifecycle
  bus.on('state:scenario', () => {
    if (!shown) { dirty = true; return; }
    stop();
    loadScenario();
    simulate();
  });
  setTab(S.tab);

  return {
    show() {
      shown = true;
      // the other lab may have switched "Present" since this one was last shown
      const p = readPresent();
      if (p !== S.present) { S.present = p; presentBtn.setAttribute('aria-pressed', String(p)); }
      const id = ctx.state.scenario ?? data.raw.defaultScenario;
      if (!S.scenario || (data.scenario(id) && data.scenario(id) !== S.scenario)) { loadScenario(); dirty = true; }
      // Present left on (in an earlier visit, or by the other lab): it goes with the large view
      if (S.present && !dialog && canExpand()) toggleExpand(true);
      applyWidth(root.getBoundingClientRect().width);
      if (dirty || !S.run) simulate();
    },
    hide() {
      shown = false;
      if (raf) { cancelAnimationFrame(raf); raf = 0; }
      if (playRaf) { cancelAnimationFrame(playRaf); playRaf = 0; }
      clock.pause();
      release();
    },
    /** Read-only view of the lab state for the dev harness and tests. */
    get state() { return { ...S, shown, playing: clock.playing, t: clock.t, frameLive }; },
  };
}
