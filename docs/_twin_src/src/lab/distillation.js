// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Distillation lab (README section 8): the McCabe-Thiele designs BioSTEAM
// solved for the plant's columns, redrawn from plant_data.json and re-solved
// live in JavaScript when the student changes a specification.
//
//   registerDistillationLab(ctx)        registers workspace 'distillation-lab' (wide)
//   createDistillationLab(el, ctx)      builds the lab into el -> {show(), hide(), S}
//
// Tabs: McCabe-Thiele (plant construction, design it yourself, trade-off,
// stage table + CSV) | Azeotrope (why the ethanol train needs molecular
// sieves) | T-x-y (phase diagrams with the stage temperatures) | Decanter
// (heteroazeotropic two-column scheme, lever rule, decanter temperature) |
// Questions (predict, then check against live numbers).
//
// Numerical core (DOM-free, tested in tests/dl.test.mjs): dl_eq.js
// (equilibrium from thermo), dl_mt.js (BioSTEAM's McCabe-Thiele), dl_plant.js
// (data, estimates, decanter, sieve), dl_analysis.js (trade-off, azeotrope
// study, CSV). Views: dl_view_*.js, dl_questions.js; SVG: dl_svg.js.
//
// Bus and state:
//   consumes  state:scenario, state:selection (a distillation column selects
//             it here), state.reducedMotion, data.raw
//   emits     camera:focus {type: 'unit'|'stream', id}; scene:highlight
//             {units, streams} (decanter loop); learn:glossary {id};
//             ui:toast when the shell has no ui.toast
//   sets      state.selection (Show in 3D, schematic clicks), state.cutaway
//             (Show in 3D with "cut open"), state.scenario (only on the
//             explicit "switch to an isobutanol scenario" button; the lab
//             says what changed and offers the way back)
// Nothing is recomputed while the workspace is hidden: changes mark it dirty
// and it refreshes on show.

import './distillation.css';
import { h, button, note, comp, copyText } from './dl_ui.js';
import { listColumns, plantColumn, isobutanolScenarios } from './dl_plant.js';
import { createMTView } from './dl_view_mt.js';
import { createAzeotropeView } from './dl_view_az.js';
import { createPhaseView } from './dl_view_phase.js';
import { createDecanterView } from './dl_view_decanter.js';
import { createQuestionsView } from './dl_questions.js';
import { UNIT_INFO } from '../content/units.js';
import { renderText } from '../content/placeholders.js';

const TABS = [
  ['mt', 'McCabe–Thiele', 'Diagram'],
  ['azeo', 'Azeotrope'],
  ['phase', 'T–x–y'],
  ['decanter', 'Decanter'],
  ['questions', 'Questions'],
];

/** Register the lab with the shell. */
export function registerDistillationLab(ctx) {
  let lab = null;
  return ctx.ui.registerWorkspace({
    id: 'distillation-lab', title: 'Distillation lab', short: 'Distil', icon: 'column', order: 35, wide: true,
    mount(el) { lab = createDistillationLab(el, ctx); },
    onShow() { lab?.show(); },
    onHide() { lab?.hide(); },
  });
}

export function createDistillationLab(el, ctx) {
  const { bus, data } = ctx;
  const raw = data.raw;
  const toast = (message, kind = 'info') => (ctx.ui?.toast ? ctx.ui.toast(message, kind) : bus.emit('ui:toast', { message, kind }));
  const S = { sid: null, colId: null, pc: null, cols: [], edits: {}, view: 'full', stepLimit: null, tab: 'mt', cur: null, decT: null, switchedFrom: null };
  let shown = false, dirty = true;

  // ---------------------------------------------------------------- header
  const colSelect = h('select', { class: 'dl-select', id: 'dl-colsel', 'aria-describedby': 'dl-colnote' });
  const cutBox = h('input', { type: 'checkbox', id: 'dl-cut', checked: true });
  const show3d = button('Show in 3D', { icon: 'focus', cls: 'dl-btn--small', title: 'Select this column in the plant, fly the camera to it and cut it open', onclick: () => select3D(S.colId, { cutaway: cutBox.checked }) });
  // Present: a projector mode shared with the fermentation lab (same label, same localStorage key)
  const PRESENT_KEY = 'tw.lab.present';
  let present = false;
  try { const v = localStorage.getItem(PRESENT_KEY); present = v === '1' || v === 'true'; } catch { /* storage unavailable */ }
  const presentBtn = button('Present', { cls: 'dl-btn--small dl-present-btn', pressed: present,
    title: 'Present: hide the controls and tables and enlarge the diagram and its text for a projector', onclick: () => setPresent(!present) });
  const colNote = h('div', { id: 'dl-colnote', class: 'dl-colnote' });
  const scenLine = h('p', { class: 'dl-scen' });
  const switchNote = h('div');
  const head = h('div', { class: 'dl-head' },
    h('div', { class: 'dl-head__row' },
      h('label', { for: 'dl-colsel', class: 'dl-head__label', text: 'Column' }), colSelect,
      h('span', { class: 'dl-head__3d' }, show3d, h('label', { class: 'dl-check', for: 'dl-cut' }, cutBox, h('span', { text: 'cut open' })), presentBtn)),
    scenLine, colNote, switchNote);
  colSelect.addEventListener('change', () => setColumn(colSelect.value, { fromUser: true }));

  const tabBar = h('div', { class: 'dl-tabs', role: 'tablist', 'aria-label': 'Distillation lab views' });
  const panels = {}, tabs = {};
  for (const [id, label, short] of TABS) {
    const t = h('button', { type: 'button', role: 'tab', class: 'dl-tab', id: `dl-tab-${id}`, 'aria-controls': `dl-panel-${id}`, 'aria-selected': 'false', tabindex: '-1' },
      h('span', { class: 'dl-tab__long', text: label }), h('span', { class: 'dl-tab__short', text: short ?? label }));
    t.addEventListener('click', () => setTab(id));
    t.addEventListener('keydown', (e) => {
      const ids = TABS.map((x) => x[0]);
      const i = ids.indexOf(id);
      const d = e.key === 'ArrowRight' ? 1 : e.key === 'ArrowLeft' ? -1 : 0;
      if (e.key === 'Home' || e.key === 'End') { e.preventDefault(); const n = e.key === 'Home' ? ids[0] : ids[ids.length - 1]; setTab(n); tabs[n].focus(); return; }
      if (!d) return;
      e.preventDefault();
      const n = ids[(i + d + ids.length) % ids.length];
      setTab(n); tabs[n].focus();
    });
    tabs[id] = t;
    tabBar.appendChild(t);
    panels[id] = h('div', { class: 'dl-panel', role: 'tabpanel', id: `dl-panel-${id}`, 'aria-labelledby': t.id, hidden: true });
  }
  // a bypassed or idle column: its own empty state instead of another column's views
  const emptyState = h('section', { class: 'dl-card dl-empty', 'aria-labelledby': 'dl-empty-h', hidden: true });
  const root = h('div', { class: `dl-root${present ? ' dl-root--present' : ''}` }, head, emptyState, tabBar, ...Object.values(panels));
  el.appendChild(root);
  // Present opens the lab in the shell's large view (a wide dialog, as the
  // fermentation lab's large view), so the diagram gets the whole width and
  // height; closing that view ends Present. Without a dialog (or on a narrow
  // screen) Present stays in the panel. The diagrams fit the visible height.
  const placeholder = h('div', { hidden: true });
  el.appendChild(placeholder);
  let large = null;   // {dialog, mo} of the open large view
  function openLarge() {
    if (large || !ctx.ui?.openDialog || window.innerWidth < 760) return;
    const holder = h('div', { class: 'dl-large' }, root);
    const me = { dialog: null, mo: null };
    // the view closed (close button, Esc, backdrop): put the lab back in its panel and end Present
    const back = () => {
      if (large !== me) return;
      large = null;
      me.mo?.disconnect();
      el.insertBefore(root, placeholder);
      if (present) setPresent(false, { fromClose: true });
    };
    large = me;
    me.dialog = ctx.ui.openDialog({ title: 'Distillation lab', body: holder, wide: true, onClose: back }) ?? { close() {} };
    // shells that do not call onClose: notice when the holder leaves the page
    me.mo = typeof MutationObserver === 'function' ? new MutationObserver(() => { if (!holder.isConnected) back(); }) : null;
    me.mo?.observe(document.body, { childList: true, subtree: true });
  }
  function closeLarge() {
    if (!large) return;
    const me = large;
    large = null;
    me.mo?.disconnect();
    el.insertBefore(root, placeholder);
    me.dialog.close?.();
  }
  function setPresent(on, { fromClose = false } = {}) {
    present = !!on;
    try { localStorage.setItem(PRESENT_KEY, present ? '1' : '0'); } catch { /* storage unavailable */ }
    presentBtn.setAttribute('aria-pressed', String(present));
    root.classList.toggle('dl-root--present', present);
    if (present && shown) openLarge();
    else if (!present && !fromClose) closeLarge();
    // chart sizes depend on the mode and the place: redraw the visible view once laid out (others redraw when opened)
    fresh.clear();
    if (shown) requestAnimationFrame(() => { if (S.pc) renderView(S.tab); });
    if (present && large) requestAnimationFrame(() => presentBtn.focus());
  }

  /** False when the shell has no 3D view (no WebGL). */
  const has3D = () => (typeof ctx.ui?.has3D === 'boolean' ? ctx.ui.has3D : !!ctx.scene);

  // ------------------------------------------------------------ lab api
  const lab = {
    ctx, S, raw, toast,
    copy, select3D, setTab, setColumn, switchScenario,
    /** False when the 3D scene could not be created (no WebGL): 3D buttons are disabled. */
    has3D,
    NO3D: 'needs the 3D view, which this browser could not start',
    plantColumn: (id, sid = S.sid) => plantColumn(raw, sid, id),
    refreshAll: () => refresh(),
  };
  const views = {
    mt: createMTView(panels.mt, lab),
    azeo: createAzeotropeView(panels.azeo, lab),
    phase: createPhaseView(panels.phase, lab),
    decanter: createDecanterView(panels.decanter, lab),
    questions: createQuestionsView(panels.questions, lab),
  };
  const fresh = new Set();   // views rendered for the current state

  function setTab(id) {
    S.tab = id;
    for (const [k, t] of Object.entries(tabs)) {
      const on = k === id;
      t.setAttribute('aria-selected', String(on));
      t.tabIndex = on ? 0 : -1;
      panels[k].hidden = !on || tabBar.hidden;
    }
    if (id !== 'mt') views.mt.stop?.();
    if (shown && S.pc && !fresh.has(id)) { renderView(id); }
  }
  function renderView(id) {
    try { views[id].render(); } catch (e) { console.error(`[distillation lab] view ${id} failed`, e); panels[id].replaceChildren(note('bad', `This view could not be drawn: ${e.message}`)); }
    fresh.add(id);
  }

  function inactiveText(id) {
    const info = UNIT_INFO[id];
    const t = info?.inactive ?? null;
    return t ? renderText(t, raw, S.sid).text : null;
  }

  function loadScenario() {
    const sid = ctx.state.scenario ?? raw.defaultScenario;
    const changed = S.sid && S.sid !== sid;
    S.sid = sid;
    S.cols = listColumns(raw, sid, { inactiveText });
    const sel = ctx.state.selection;
    const want = S.colId ?? (sel?.type === 'unit' && S.cols.some((c) => c.id === sel.id) ? sel.id : null);
    S.colId = want && S.cols.some((c) => c.id === want) ? want : (S.cols.find((c) => c.designed)?.id ?? S.cols[0]?.id);
    if (changed) { S.edits = {}; S.stepLimit = null; }
    if (changed && S.switchedFrom && S.switchedFrom.to !== sid) S.switchedFrom = null;
    S.pc = plantColumn(raw, sid, S.colId);
  }
  function fillSelect() {
    colSelect.replaceChildren();
    const groups = [['Designed in this scenario', S.cols.filter((c) => c.designed)], ['Bypassed or idle', S.cols.filter((c) => !c.designed)]];
    for (const [lab2, cs] of groups) {
      if (!cs.length) continue;
      const g = h('optgroup', { label: lab2 });
      for (const c of cs) g.appendChild(h('option', { value: c.id, text: `${c.label} · ${c.name}${c.designed ? '' : c.active ? ' (bypassed)' : ' (idle)'}` }));
      colSelect.appendChild(g);
    }
    colSelect.value = S.colId;
  }
  function headerText() {
    const sc = raw.scenarios[S.sid];
    scenLine.replaceChildren(h('span', { class: 'dl-muted', text: 'Scenario ' }), h('strong', { text: sc?.label ?? S.sid }));
    const c = S.cols.find((x) => x.id === S.colId);
    colNote.replaceChildren();
    showEmptyState(c && !c.designed ? c : null);
    switchNote.replaceChildren();
    if (S.switchedFrom && S.switchedFrom.to === S.sid) {
      const from = S.switchedFrom.from;
      switchNote.appendChild(note('info', `The lab switched the whole plant from scenario “${raw.scenarios[from]?.label ?? from}” to “${raw.scenarios[S.sid]?.label ?? S.sid}” ${S.switchedFrom.why}. Every view of the twin now shows this scenario. `,
        button(`Switch back to ${raw.scenarios[from]?.label ?? from}`, { cls: 'dl-btn--primary dl-btn--small', onclick: () => { const f = from; S.switchedFrom = null; ctx.setState({ scenario: f }); toast(`Scenario switched back to ${raw.scenarios[f]?.label ?? f}.`); } })));
    }
    show3d.disabled = !c?.active || !has3D();
    show3d.title = !has3D() ? 'Show in 3D needs the 3D view, which this browser could not start'
      : !c?.active ? `${c?.label ?? 'This column'} carries no flow in this scenario: nothing to show in 3D`
        : 'Select this column in the plant, fly the camera to it and cut it open';
    cutBox.disabled = show3d.disabled;
  }

  /** Scenarios (in the data's order) in which column id has a McCabe-Thiele design. */
  function scenariosWith(id) {
    return (raw.meta?.scenario_order ?? Object.keys(raw.scenarios)).filter((sid) => raw.scenarios[sid]?.units?.[id]?.active && raw.scenarios[sid].units[id].extra?.mccabe_thiele && raw.scenarios[sid].units[id].extra?.stages);
  }
  /**
   * Empty state for a column without a design in this scenario: what it does,
   * why it has no design here, where it runs, and the way there. The tabs
   * below are hidden so no other column's numbers appear under its name.
   */
  function showEmptyState(c) {
    const idle = !!c;
    emptyState.hidden = !idle;
    tabBar.hidden = idle;
    for (const [k, p] of Object.entries(panels)) p.hidden = idle || k !== S.tab;
    if (!idle) { emptyState.replaceChildren(); return; }
    const role = UNIT_INFO[c.id]?.role;
    const elsewhere = scenariosWith(c.id);
    const firstDesigned = S.cols.find((x) => x.designed);
    const scName = (sid) => raw.scenarios[sid]?.label ?? sid;
    const kids = [
      h('h3', { id: 'dl-empty-h', class: 'dl-h3', text: `${c.label} · ${c.name}: no column design in this scenario` }),
      role ? h('p', {}, h('strong', { text: 'What it does. ' }), renderText(role, raw, S.sid).text) : null,
      h('p', {}, h('strong', { text: c.active ? 'Why there is no design here. ' : 'Why it is idle here. ' }), c.why ?? ''),
    ];
    if (elsewhere.length) {
      kids.push(h('p', {}, h('strong', { text: 'Where it runs. ' }), `${c.label} has a McCabe–Thiele design in ${elsewhere.map(scName).join(', ')}.`));
      kids.push(h('p', { id: 'dl-empty-switch-help', class: 'dl-small dl-muted', text: `Switching changes the scenario of the whole twin (3D plant, flows, every view), not just this lab; the lab then offers the way back to ${scName(S.sid)}.` }));
      kids.push(h('div', { class: 'dl-actions' },
        button('Switch to a scenario where it runs', { cls: 'dl-btn--primary', title: `Switch the whole twin to ${scName(elsewhere[0])}`, 'aria-describedby': 'dl-empty-switch-help', onclick: () => switchScenario(elsewhere[0], `to see ${c.label} designed`) }),
        ...elsewhere.slice(1, 4).map((sid) => button(scName(sid), { cls: 'dl-btn--link', title: `Switch the whole twin to ${scName(sid)}`, onclick: () => switchScenario(sid, `to see ${c.label} designed`) })),
        firstDesigned ? button(`Open ${firstDesigned.label} instead`, { cls: 'dl-btn--small', onclick: () => { setColumn(firstDesigned.id, { fromUser: true }); colSelect.focus(); } }) : null));
    } else {
      kids.push(h('p', {}, h('strong', { text: 'Where it runs. ' }), `${c.label} has no column design in any scenario of the data.`));
      if (firstDesigned) kids.push(h('div', { class: 'dl-actions' }, button(`Open ${firstDesigned.label} instead`, { cls: 'dl-btn--primary', onclick: () => { setColumn(firstDesigned.id, { fromUser: true }); colSelect.focus(); } })));
    }
    emptyState.replaceChildren(...kids);
  }

  function setColumn(id, { fromUser = false } = {}) {
    if (!id || id === S.colId && S.pc?.id === id) return;
    S.colId = id;
    S.edits = {}; S.stepLimit = null;
    S.pc = plantColumn(raw, S.sid, id);
    if (fromUser && ctx.state.selection?.id !== id) {
      // follow the lab's choice in the 3D selection, without moving the camera
      const c = S.cols.find((x) => x.id === id);
      if (c?.active) { lastOwnSelect = id; ctx.setState({ selection: { type: 'unit', id } }); }
    }
    refresh();
  }
  let lastOwnSelect = null;

  function refresh() {
    if (!shown) { dirty = true; return; }
    dirty = false;
    fillSelect();
    headerText();
    fresh.clear();
    if (S.pc) renderView(S.tab);
  }

  function select3D(id, { cutaway = false, focus = true, type = 'unit' } = {}) {
    if (!id) return;
    lastOwnSelect = id;
    const patch = { selection: { type, id } };
    if (type === 'unit' && cutaway) patch.cutaway = true;
    ctx.setState(patch);
    if (focus && has3D()) bus.emit('camera:focus', { type, id });
  }

  function switchScenario(sid, why = '') {
    if (!raw.scenarios[sid] || sid === S.sid) return;
    const from = S.sid;
    S.switchedFrom = { from, to: sid, why };
    ctx.setState({ scenario: sid });
    toast(`Scenario switched from ${raw.scenarios[from]?.label ?? from} to ${raw.scenarios[sid]?.label ?? sid}.`, 'info');
  }

  /** The lab's only copy path: the shell's copyText; on failure it has already offered the text to copy by hand. */
  function copy(what, text) {
    copyText(text, { title: `Copy the ${what}` }).then((ok) => {
      if (ok) toast(`Copied the ${what} to the clipboard (${text.length.toLocaleString('en-US')} characters).`, 'good');
    });
  }

  // ------------------------------------------------------------ bus
  let needLoad = false;
  bus.on('state:scenario', () => {
    if (!shown) { needLoad = true; dirty = true; return; }
    loadScenario(); refresh();
  });
  bus.on('state:selection', ({ value }) => {
    if (value?.type !== 'unit') return;
    const u = data.unit(value.id);
    if (u?.kind !== 'distillation_column' || value.id === S.colId) return;
    if (lastOwnSelect === value.id) { lastOwnSelect = null; return; }
    S.colId = value.id; S.edits = {}; S.stepLimit = null;
    if (!shown) { needLoad = true; dirty = true; return; }
    S.pc = plantColumn(raw, S.sid, value.id);
    refresh();
  });

  needLoad = true;
  setTab(S.tab);

  return {
    S,
    show() {
      shown = true;
      if (needLoad || (ctx.state.scenario ?? raw.defaultScenario) !== S.sid) { needLoad = false; loadScenario(); dirty = true; }
      if (dirty || !fresh.has(S.tab)) refresh();
    },
    hide() { shown = false; views.mt.stop?.(); closeLarge(); },
    isobutanolScenarios: () => isobutanolScenarios(raw),
    comp,
  };
}
