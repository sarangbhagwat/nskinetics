// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Dev harness of the learning UI (src/ui/learn.js): a minimal stand-in for
// the shell and the 3D scene, so the Learn card and the Tours, Exercises and
// Glossary workspaces can be developed and screenshot on their own.
//
//   node build.mjs --entry src/dev/learn_dev.js --out /tmp/learn.html
//
// It provides: a tab strip and panel implementing ctx.ui.registerWorkspace /
// openWorkspace, a fake inspector hosting the Learn card of a selectable
// unit, a fake viewport that prints the state the scene would show and logs
// every bus event the learning UI emits, toasts, a dialog, and switches for
// scenario, theme, panel width and reduced motion.
//
// URL hash parameters (joined by "&"; plain #tour-…, #exercise-…, #glossary-…
// hashes are left to the learning UI): none. Query string:
//   ?theme=dark|light  ?panel=360|460  ?unit=V406  ?ws=tours|exercises|glossary
//   ?view=panel|inspector|log (phone layout)  ?motion=reduce
//
// Automation: window.__learnDev = {ctx, learn, events, toasts}.
import '../ui/tokens.css';
import ctx from '../core/app.js';
import { createLearnCard, registerLearningWorkspaces, learn } from '../ui/learn.js';

const { bus, state, setState, data } = ctx;
const params = new URLSearchParams(window.location.search);

const css = `
html, body, #app { height: 100%; margin: 0; }
body { background: var(--bg); color: var(--text); font: 14px/1.45 var(--font-ui); }
.dev { display: grid; grid-template-rows: auto minmax(0, 1fr); height: 100%; }
.dev-top { display: flex; flex-wrap: wrap; gap: 8px 14px; align-items: center; padding: 6px 12px; background: var(--surface); border-bottom: 1px solid var(--border); font-size: 12px; }
.dev-top label { display: inline-flex; gap: 5px; align-items: center; color: var(--muted); }
.dev-top select, .dev-top button { font: inherit; color: var(--text); background: var(--surface-2); border: 1px solid var(--border); border-radius: 4px; padding: 3px 6px; }
.dev-main { display: grid; grid-template-columns: auto minmax(0, 1fr) auto; min-height: 0; }
.dev-side { display: grid; grid-template-rows: auto minmax(0, 1fr); width: var(--panel-w, 360px); background: var(--surface); border-right: 1px solid var(--border); min-height: 0; }
.dev-tabs { display: flex; border-bottom: 1px solid var(--border); }
.dev-tabs button { flex: 1; display: inline-flex; gap: 6px; justify-content: center; align-items: center; padding: 9px 4px; border: 0; border-bottom: 2px solid transparent; background: none; color: var(--muted); font: inherit; font-weight: 600; cursor: pointer; }
.dev-tabs button[aria-selected="true"] { color: var(--accent); border-bottom-color: var(--accent); }
.dev-panel { overflow-y: auto; min-height: 0; }
.dev-view { position: relative; overflow: auto; padding: 14px; min-width: 0; }
.dev-view h2 { margin: 0 0 6px; font-size: 12px; text-transform: uppercase; letter-spacing: .05em; color: var(--muted); }
.dev-state { display: grid; grid-template-columns: max-content minmax(0, 1fr); gap: 2px 12px; margin: 0 0 14px; font: 12px/1.5 var(--font-mono); }
.dev-state dt { color: var(--muted); } .dev-state dd { margin: 0; overflow-wrap: anywhere; }
.dev-log { margin: 0; padding: 0; list-style: none; font: 11.5px/1.5 var(--font-mono); }
.dev-log li { padding: 2px 0; border-top: 1px solid var(--border); overflow-wrap: anywhere; }
.dev-log b { color: var(--accent); font-weight: 600; }
.dev-insp { width: 380px; overflow-y: auto; background: var(--surface); border-left: 1px solid var(--border); padding: 12px 14px 28px; min-height: 0; }
.dev-insp h2 { margin: 0 0 2px; font-size: 16px; } .dev-insp .dev-sub { margin: 0 0 10px; color: var(--muted); font-size: 12px; }
.dev-toasts { position: fixed; right: 12px; top: 48px; z-index: 950; display: grid; gap: 6px; width: min(340px, calc(100vw - 24px)); pointer-events: none; }
.dev-toast { padding: 8px 12px; border-radius: 6px; background: var(--text); color: var(--surface); font-size: 13px; box-shadow: var(--shadow); }
.dev-dialog { position: fixed; inset: 0; z-index: 980; display: grid; place-items: center; background: rgba(0,0,0,.45); }
.dev-dialog > div { width: min(960px, calc(100vw - 24px)); max-height: calc(100vh - 24px); overflow: auto; padding: 14px; background: var(--surface); border-radius: 8px; }
.dev-dialog header { display: flex; justify-content: space-between; align-items: center; gap: 12px; margin-bottom: 8px; font-weight: 700; }
.dev-phone-nav { display: none; }
@media (max-width: 700px) {
  .dev-main { grid-template-columns: minmax(0, 1fr); }
  .dev-side { width: auto; border: 0; }
  .dev-insp { width: auto; border: 0; }
  .dev[data-view="panel"] .dev-view, .dev[data-view="panel"] .dev-insp,
  .dev[data-view="inspector"] .dev-view, .dev[data-view="inspector"] .dev-side,
  .dev[data-view="log"] .dev-side, .dev[data-view="log"] .dev-insp { display: none; }
  .dev-phone-nav { display: inline-flex; gap: 4px; }
  .dev-only-wide { display: none !important; }
}
`;

function el(tag, attrs = {}, ...kids) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (v == null || v === false) continue;
    if (k === 'text') e.textContent = v;
    else if (k.startsWith('on')) e.addEventListener(k.slice(2), v);
    else e.setAttribute(k, v === true ? '' : v);
  }
  for (const k of kids.flat()) if (k != null) e.append(k.nodeType ? k : document.createTextNode(k));
  return e;
}

function boot() {
  document.getElementById('twin-boot')?.remove();
  document.head.append(el('style', { text: css }));
  const root = document.getElementById('app') || document.body.appendChild(el('div', { id: 'app' }));

  // ------------------------------------------------------------- top bar
  const scenarioSel = el('select', { 'aria-label': 'Scenario', id: 'dev-scenario', onchange: (e) => setState({ scenario: e.target.value }) },
    data.scenarioIds.map((id) => el('option', { value: id, text: data.scenario(id).label })));
  const themeSel = el('select', { 'aria-label': 'Theme', id: 'dev-theme', onchange: (e) => setState({ theme: e.target.value }) },
    ['auto', 'light', 'dark'].map((t) => el('option', { value: t, text: t })));
  const widthSel = el('select', { 'aria-label': 'Panel width', id: 'dev-width', class: 'dev-only-wide', onchange: (e) => applyWidth(e.target.value) },
    ['360', '460', '320', '560'].map((w) => el('option', { value: w, text: `${w} px` })));
  const unitSel = el('select', { 'aria-label': 'Selected unit', id: 'dev-unit', onchange: (e) => setState({ selection: e.target.value ? { type: 'unit', id: e.target.value } : null }) },
    el('option', { value: '', text: '(none)' }),
    data.units.map((u) => el('option', { value: u.id, text: `${u.label} · ${u.kind}` })));
  const motionBtn = el('button', { type: 'button', id: 'dev-motion', onclick: () => setState({ reducedMotion: !state.reducedMotion }) });
  const phoneNav = el('span', { class: 'dev-phone-nav' }, ['panel', 'inspector', 'log'].map((v) => el('button', { type: 'button', 'data-view': v, text: v, onclick: () => { shell.dataset.view = v; } })));
  const top = el('div', { class: 'dev-top' },
    el('strong', { text: 'learn_dev' }),
    el('label', {}, 'Scenario', scenarioSel), el('label', {}, 'Theme', themeSel),
    el('label', { class: 'dev-only-wide' }, 'Panel', widthSel), el('label', {}, 'Unit', unitSel), motionBtn, phoneNav);

  // ----------------------------------------------- workspace stub shell
  const tabs = el('div', { class: 'dev-tabs', role: 'tablist' });
  const panel = el('div', { class: 'dev-panel' });
  const side = el('section', { class: 'dev-side' }, tabs, panel);
  const workspaces = new Map();
  let shown = null;
  function showWorkspace() {
    const ws = workspaces.get(state.workspace);
    for (const [id, w] of workspaces) {
      w.tab.setAttribute('aria-selected', String(id === state.workspace));
      if (w !== ws && !w.el.hidden) { w.el.hidden = true; if (shown === w) w.def.onHide?.(); }
    }
    if (!ws) { shown = null; return; }
    if (!ws.mounted) { ws.mounted = true; ws.def.mount(ws.el, ctx); }
    ws.el.hidden = false;
    shown = ws;
    ws.def.onShow?.();
  }
  bus.on('state:workspace', showWorkspace);

  // ------------------------------------------------------ fake viewport
  const stateList = el('dl', { class: 'dev-state' });
  const logList = el('ol', { class: 'dev-log', id: 'dev-log' });
  const viewport = el('div', { class: 'dev-view', id: 'dev-viewport' },
    el('h2', { text: 'What the 3D scene would show' }), stateList,
    el('h2', { text: 'Bus events from the learning UI (newest first)' }), logList);
  const events = [];
  const toasts = [];
  let highlight = { units: [], streams: [] };
  let camera = null;
  function log(type, payload) {
    events.push({ type, payload });
    logList.prepend(el('li', {}, el('b', { text: type }), ` ${JSON.stringify(payload)}`));
    while (logList.children.length > 60) logList.lastChild.remove();
  }
  for (const type of ['camera:focus', 'scene:highlight', 'ui:toast', 'learn:glossary', 'learn:exercise', 'learn:tour',
    'learn:tour-stop', 'learn:tour-end', 'learn:progress']) {
    bus.on(type, (p) => {
      if (type === 'scene:highlight') highlight = p;
      if (type === 'camera:focus') camera = p;
      log(type, p);
      renderState();
    });
  }
  function renderState() {
    const rows = {
      scenario: state.scenario, selection: JSON.stringify(state.selection), overlay: state.overlay,
      cutaway: String(state.cutaway), workspace: state.workspace, reducedMotion: String(state.reducedMotion),
      camera: JSON.stringify(camera), 'highlight.units': (highlight.units || []).join(' ') || '—',
      'highlight.streams': (highlight.streams || []).join(' ') || '—',
    };
    stateList.replaceChildren(...Object.entries(rows).flatMap(([k, v]) => [el('dt', { text: k }), el('dd', { text: v })]));
    scenarioSel.value = state.scenario;
    themeSel.value = state.theme;
    unitSel.value = state.selection?.type === 'unit' ? state.selection.id : '';
    motionBtn.textContent = `Reduced motion: ${state.reducedMotion ? 'on' : 'off'}`;
  }
  bus.on('state', (ev) => { log('state', Object.fromEntries(ev.changed.map((k) => [k, state[k]]))); renderState(); });

  // ------------------------------------------------------ fake inspector
  const insp = el('aside', { class: 'dev-insp', 'aria-label': 'Inspector' });
  function renderInspector() {
    const sel = state.selection;
    if (sel?.type !== 'unit' || !data.unit(sel.id)) {
      insp.replaceChildren(el('p', { class: 'dev-sub', text: sel ? `Selected ${sel.type} ${sel.id}. Pick a unit to see its Learn card.` : 'Nothing selected. Pick a unit in the top bar.' }));
      return;
    }
    const u = data.unit(sel.id);
    insp.replaceChildren(el('h2', { text: `${u.label} · ${u.name}` }), el('p', { class: 'dev-sub', text: `${u.cls} · ${u.kind} · area ${u.area}` }),
      createLearnCard(u.id, ctx));
  }
  bus.on('state:selection', renderInspector);
  bus.on('state:scenario', renderInspector);   // the contract: re-create on selection or scenario change

  // ------------------------------------------------------ toasts, dialog
  const toastRegion = el('div', { class: 'dev-toasts', 'aria-live': 'polite' });
  function toast(message, kind = 'info') {
    toasts.push({ message, kind });
    log('toast', { message, kind });
    const t = el('div', { class: 'dev-toast', text: message });
    toastRegion.append(t);
    setTimeout(() => t.remove(), 4500);
  }
  function openDialog({ title, body }) {
    const close = () => layer.remove();
    const layer = el('div', { class: 'dev-dialog', role: 'dialog', 'aria-modal': 'true', 'aria-label': title },
      el('div', {}, el('header', {}, el('span', { text: title }), el('button', { type: 'button', text: 'Close', onclick: close })), body));
    document.body.append(layer);
    return { close };
  }

  // ------------------------------------------------------------ theme
  const loaded = document.documentElement.getAttribute('data-theme');
  function applyTheme() {
    if (state.theme === 'auto') {
      if (loaded) document.documentElement.setAttribute('data-theme', loaded); else document.documentElement.removeAttribute('data-theme');
    } else document.documentElement.setAttribute('data-theme', state.theme);
  }
  bus.on('state:theme', applyTheme);
  function applyWidth(w) { side.style.setProperty('--panel-w', `${w}px`); widthSel.value = String(w); }

  const shell = el('div', { class: 'dev', 'data-view': params.get('view') || 'panel' }, top, el('div', { class: 'dev-main' }, side, viewport, insp));
  root.replaceChildren(shell);
  document.body.append(toastRegion);

  ctx.ui = {
    viewport,
    registerWorkspace(def) {
      const wsEl = el('div', { class: 'dev-ws', role: 'tabpanel', hidden: true });
      const tab = el('button', { type: 'button', role: 'tab', 'aria-selected': 'false', 'data-ws': def.id, onclick: () => ctx.ui.openWorkspace(def.id) },
        def.title);
      workspaces.set(def.id, { def, el: wsEl, tab, mounted: false });
      const order = [...workspaces.values()].sort((a, b) => (a.def.order ?? 50) - (b.def.order ?? 50));
      tabs.replaceChildren(...order.map((w) => w.tab));
      panel.append(wsEl);
    },
    openWorkspace(id) {
      if (!workspaces.has(id)) return false;
      if (state.workspace !== id) setState({ workspace: id }); else showWorkspace();
      if (shell.dataset.view !== 'panel') shell.dataset.view = 'panel';
      return true;
    },
    toast,
    openDialog,
  };
  bus.on('ui:toast', (p) => p?.message && toast(p.message, p.kind));

  if (params.get('theme')) setState({ theme: params.get('theme') });
  if (params.get('motion') === 'reduce') setState({ reducedMotion: true });
  applyTheme();
  applyWidth(params.get('panel') || '360');
  registerLearningWorkspaces(ctx);
  setState({ workspace: params.get('ws') || 'tours' });
  showWorkspace();
  if (params.get('unit')) setState({ selection: { type: 'unit', id: params.get('unit') } });
  renderInspector();
  renderState();
  window.__learnDev = { ctx, learn, events, toasts };
}

if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', boot);
else boot();
