// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Application shell of the digital twin (README section 5).
//
//   const ui = createUI(root, ctx);
//   ui.viewport                      element the scene renders into (fills the window below the top bar)
//   ui.attachScene(scene)            after createScene; uses scene.setInsets / scene.pipeLegend when present
//   ui.attachScene(null, {reason, webgl})  the scene could not start: the viewport shows a
//                                    "3D view unavailable" panel (reason under "Technical detail"),
//                                    3D-only controls are hidden or inert, every workspace keeps
//                                    working; ui.has3D -> false, ui.no3dWhy -> short cause for
//                                    tooltips. webgl: true only when WebGL itself is missing (the
//                                    wording then names WebGL); otherwise "could not start".
//                                    Emits ui:scene {has3D} on every call.
//   ui.registerWorkspace({id, title, icon?, order?, mount(el, ctx), onShow?(), onHide?(), short?, wide?})
//        icon: a name of the shell icon set (dom.js ICON_NAMES), an SVG string, or a Node
//        short: label under the rail icon (default title); wide: widen the panel while shown
//        mount's container fills the panel body (class tw-ws); it scrolls with the body
//   ui.openWorkspace(id)
//   ui.toast(message, kind?)         kind: 'info' | 'good' | 'warn' | 'bad'
//   ui.openDialog({title, body: Node, wide?, onClose?}) -> {close()}
//        onClose(): called once, with no arguments, however the dialog closes (close
//        button, Esc, backdrop click, close(), closeAll); after the dialog has left the
//        DOM and focus has returned to the element focused before it opened, so it may
//        move focus itself; return value ignored, exceptions logged.
//   ui.ready()                       call once everything is registered: shows the active
//                                    workspace and the first-run welcome
//   extras: ui.select(sel, {focus}), ui.openCompare(), ui.openHelp(), ui.layout() -> current insets
//
// Insets (scene.setInsets(insets), ui.layout(), event ui:layout {...insets, mode}):
//   {left, right, top, bottom,              CSS px of the viewport covered by panels
//    legend: {x, y, width, height, collapsed} | null}
//   legend: the floating legend card, CSS px relative to the viewport's top-left corner;
//   re-published whenever a panel or the legend opens, closes or resizes.
//
// Bus: listens to state:* (scenario, compareScenario, selection, overlay, theme,
// workspace, labels, flowAnimation, cutaway), ui:toast; emits camera:focus,
// scene:highlight, ui:layout {left, right, top, bottom, legend, mode}.
import './styles.css';
import { h, icon, iconButton, workspaceIcon, store, nextId, setManualCopy } from './dom.js';
import { createDialogs, createToasts, createTooltips, focusables } from './widgets.js';
import { createTopbar, THEME_ORDER } from './topbar.js';
import { createLegend } from './legend.js';
import { createInspector } from './inspector.js';
import { mountExplore } from './explore.js';
import { mountEconomics } from './economics.js';
import { mountStreams } from './streams.js';
import { mountAbout, shortcutList } from './about.js';
import { openCompareDialog } from './compare.js';
import { OVERLAYS } from '../core/overlays.js';
import { unitTag } from './metrics.js';
import { parseLearnHash } from './learn/model.js';
import { TOURS } from '../content/tours.js';
import { EXERCISES } from '../content/exercises.js';
import { GLOSSARY } from '../content/glossary.js';

const LS = { theme: 'tw.theme', welcome: 'tw.welcome.dismissed', side: 'tw.panel.side', insp: 'tw.panel.inspector', inspUser: 'tw.panel.inspector.user' };
const BREAK = { phone: 600, compact: 1000 };

export function createUI(root, ctx) {
  const { bus, state, setState } = ctx;
  root.classList.add('tw-root');
  root.replaceChildren();

  // ------------------------------------------------------------ skeleton
  const viewport = h('div', { class: 'tw-viewport', id: 'tw-viewport', role: 'application',
    'aria-label': '3D view of the plant. Drag to orbit, scroll to zoom, click equipment to inspect it.' });
  const vpUI = h('div', { class: 'tw-vpui' });
  const topbarEl = h('header', { class: 'tw-topbar' });
  const rail = h('div', { class: 'tw-rail', role: 'tablist', 'aria-orientation': 'vertical', 'aria-label': 'Workspaces' });
  const sideTitle = h('h2', { class: 'tw-panel__title', id: nextId('tw-side-title') });
  const sideBody = h('div', { class: 'tw-panel__body' });
  const sideExpand = iconButton('expand', 'Widen panel', { class: 'tw-only-wide' });
  const sideClose = iconButton('chevronLeft', 'Collapse panel ([)');
  const side = h('section', { class: 'tw-side', 'aria-labelledby': sideTitle.id },
    h('div', { class: 'tw-panel__head' }, h('div', { class: 'tw-sheet-grip', 'aria-hidden': 'true' }), sideTitle, h('div', { class: 'tw-panel__actions' }, sideExpand, sideClose)),
    sideBody);
  const sideResize = h('div', { class: 'tw-resize tw-resize--side', role: 'separator', tabindex: '0', 'aria-orientation': 'vertical',
    'aria-label': 'Resize workspace panel', 'aria-controls': '' });
  side.appendChild(sideResize);
  const inspEl = h('aside', { class: 'tw-insp', 'aria-label': 'Inspector' });
  const inspResize = h('div', { class: 'tw-resize tw-resize--insp', role: 'separator', tabindex: '0', 'aria-orientation': 'vertical', 'aria-label': 'Resize inspector' });
  inspEl.appendChild(inspResize);
  const inspToggle = h('button', { type: 'button', class: 'tw-insp-tab', 'aria-label': 'Open inspector (])', 'data-tip': 'Open the inspector (])' }, icon('panelRight'), h('span', { text: 'Inspector' }));
  const bottomNav = h('nav', { class: 'tw-bottomnav', 'aria-label': 'Panels' });
  const main = h('main', { class: 'tw-main' }, viewport, vpUI, rail, side, inspEl, inspToggle, bottomNav);
  const skip = h('a', { class: 'tw-skip', href: '#tw-viewport', text: 'Skip to the 3D view',
    on: { click: (e) => { e.preventDefault(); viewport.tabIndex = -1; viewport.focus(); } } });
  const skipWs = h('a', { class: 'tw-skip', href: '#tw-workspaces', text: 'Skip to the workspaces',
    on: { click: (e) => { e.preventDefault(); (rail.querySelector('[role="tab"][tabindex="0"]') ?? rail.querySelector('[role="tab"]'))?.focus(); } } });
  const shell = h('div', { class: 'tw-shell' }, skip, skipWs, topbarEl, main);
  const toastRegion = h('div', { class: 'tw-toasts', 'aria-live': 'polite', 'aria-relevant': 'additions' });
  const dialogLayer = h('div', { class: 'tw-dialogs' });
  const tipEl = h('div', { class: 'tw-tooltip', role: 'tooltip', hidden: true });
  root.append(shell, toastRegion, dialogLayer, tipEl);

  const dialogs = createDialogs(dialogLayer, shell);
  // copyText()'s last resort: the text, selected, for Ctrl+C / Cmd+C
  setManualCopy((text, title) => {
    const ta = h('textarea', { class: 'tw-copyarea', readonly: true, rows: '12', 'aria-label': 'Text to copy' });
    ta.value = text;
    dialogs.open({ title, body: h('div', {}, h('p', { text: 'This window does not allow clipboard access. The text below is selected: copy it with Ctrl+C (Cmd+C on a Mac).' }), ta) });
    requestAnimationFrame(() => { ta.focus(); ta.select(); });
  });
  const toast = createToasts(toastRegion);
  createTooltips(root, tipEl);
  bus.on('ui:toast', (p) => p?.message && toast(p.message, p.kind));

  // --------------------------------------------------------------- theme
  const loadedTheme = document.documentElement.getAttribute('data-theme');
  function applyTheme() {
    const t = state.theme;
    if (t === 'light' || t === 'dark') document.documentElement.setAttribute('data-theme', t);
    else if (loadedTheme) document.documentElement.setAttribute('data-theme', loadedTheme);
    else document.documentElement.removeAttribute('data-theme');
  }
  const savedTheme = store.get(LS.theme);
  if (THEME_ORDER.includes(savedTheme) && savedTheme !== state.theme) setState({ theme: savedTheme });
  applyTheme();
  bus.on('state:theme', ({ value }) => { applyTheme(); store.set(LS.theme, value); });

  // reduced motion follows the OS setting live
  try {
    const mq = matchMedia('(prefers-reduced-motion: reduce)');
    mq.addEventListener?.('change', (e) => setState({ reducedMotion: e.matches }));
  } catch { /* old browsers */ }

  // -------------------------------------------------------------- layout
  const panels = {
    side: { open: true, width: 360, wide: false, ...store.get(LS.side, {}) },
    insp: { open: false, width: 380, ...store.get(LS.insp, {}) },
  };
  // The inspector starts collapsed (more room for the 3D view) and opens on
  // the first selection, unless the user has explicitly opened or closed it:
  // that choice (tw.panel.inspector.user) is kept across visits.
  const inspUser = store.get(LS.inspUser, null);
  panels.insp.open = inspUser ?? !!state.selection;
  let mode = 'wide';
  let scene = null;
  let detailsChip = null; // phone: "View details" after a tap in 3D
  let noWebgl = false; // the cause is missing WebGL (attachScene's webgl flag)
  let no3d = null; // reason the 3D view is unavailable (attachScene(null, {reason})), or null
  let isReady = false;
  let lastInsets = null;
  let legend = null; // createLegend() below; read by reportInsets

  function computeMode() {
    const w = window.innerWidth;
    return w < BREAK.phone ? 'phone' : w < BREAK.compact ? 'compact' : 'wide';
  }
  function clampWidths() {
    const w = main.clientWidth || window.innerWidth;
    const railW = mode === 'phone' ? 0 : 68;
    const minView = mode === 'wide' ? 380 : 0;
    panels.side.width = Math.round(Math.min(Math.max(panels.side.width, 280), Math.max(280, w * 0.6)));
    panels.insp.width = Math.round(Math.min(Math.max(panels.insp.width, 300), Math.max(300, w * 0.5)));
    if (mode === 'wide' && panels.side.open && panels.insp.open) {
      const over = railW + panels.side.width + panels.insp.width + minView - w;
      if (over > 0) {
        const s = Math.max(280, panels.side.width - over / 2);
        const i = Math.max(300, panels.insp.width - (over - (panels.side.width - s)));
        return { side: s, insp: i };
      }
    }
    return { side: panels.side.width, insp: panels.insp.width };
  }
  function layout() {
    const newMode = computeMode();
    if (newMode !== mode) {
      mode = newMode;
      if (mode !== 'wide' && panels.side.open && panels.insp.open) panels.side.open = false;
    }
    root.dataset.layout = mode;
    const w = main.clientWidth || window.innerWidth;
    const widths = clampWidths();
    let sideW = widths.side;
    if (panels.side.wide && mode === 'wide') {
      const room = w - 68 - (panels.insp.open ? widths.insp : 0) - 260; // keep 260 px of 3D visible
      sideW = Math.round(Math.max(widths.side, Math.min(w * 0.62, 760, room)));
    }
    main.style.setProperty('--side-w', `${mode === 'compact' ? Math.min(sideW, w - 68) : sideW}px`);
    main.style.setProperty('--insp-w', `${mode === 'compact' ? Math.min(widths.insp, w - 68) : widths.insp}px`);
    // a closed inspector is parked (display: none) once its slide-out ends, so it
    // adds no scroll width to .tw-main and nothing can scroll or focus into it;
    // un-parked (and reflowed) before it slides back in
    clearTimeout(inspEl._parkT);
    if (panels.insp.open && inspEl.classList.contains('is-parked')) { inspEl.classList.remove('is-parked'); void inspEl.offsetWidth; }
    else if (!panels.insp.open) inspEl._parkT = setTimeout(() => { if (!panels.insp.open) inspEl.classList.add('is-parked'); }, 400);
    root.classList.toggle('is-side-open', panels.side.open);
    root.classList.toggle('is-insp-open', panels.insp.open);
    side.hidden = false;
    side.inert = !panels.side.open;
    inspEl.inert = !panels.insp.open;
    side.setAttribute('aria-hidden', String(!panels.side.open));
    inspEl.setAttribute('aria-hidden', String(!panels.insp.open));
    sideExpand.replaceChildren(icon(panels.side.wide ? 'shrink' : 'expand'));
    sideExpand.setAttribute('aria-label', panels.side.wide ? 'Narrow panel' : 'Widen panel');
    sideExpand.dataset.tip = panels.side.wide ? 'Narrow the panel' : 'Widen the panel (tables, charts)';
    sideExpand.setAttribute('aria-pressed', String(!!panels.side.wide));
    sideClose.replaceChildren(icon(mode === 'phone' ? 'chevronDown' : 'chevronLeft'));
    updateRailState();
    renderBottomNav();
    syncDetailsChip();
    requestAnimationFrame(reportInsets);
  }
  function reportInsets() {
    // From layout sizes (offset*), not from rects: panels slide with a
    // transform, and the scene needs the final insets, not a mid-animation one.
    let left = 0; let right = 0; let bottom = 0;
    if (mode === 'phone') {
      bottom = bottomNav.offsetHeight;
      if (panels.side.open) bottom += side.offsetHeight + rail.offsetHeight;
      else if (panels.insp.open) bottom += inspEl.offsetHeight;
    } else {
      left = rail.offsetWidth + (panels.side.open ? side.offsetWidth : 0);
      right = panels.insp.open ? inspEl.offsetWidth : 0;
    }
    const insets = { left: Math.round(left), right: Math.round(right), top: 0, bottom: Math.round(bottom), legend: null };
    main.style.setProperty('--inset-left', `${insets.left}px`);
    main.style.setProperty('--inset-right', `${insets.right}px`);
    main.style.setProperty('--inset-bottom', `${insets.bottom}px`);
    // The legend card floats over the 3D view at bottom-left (12 px from the
    // panel edges): publish its final rectangle, in CSS px relative to the
    // viewport's top-left corner, so the scene can keep the plant clear of it.
    const lg = legend?.el;
    if (lg && lg.isConnected && lg.offsetWidth && !lg.classList.contains('is-inpop')) {
      const vh = viewport.clientHeight || main.clientHeight;
      insets.legend = { x: insets.left + 12, y: Math.round(vh - insets.bottom - 12 - lg.offsetHeight),
        width: lg.offsetWidth, height: lg.offsetHeight, collapsed: !!legend.collapsed };
    }
    const key = JSON.stringify(insets);
    if (key === lastInsets) return;
    lastInsets = key;
    try { scene?.setInsets?.(insets); } catch (e) { console.error('[ui] scene.setInsets failed', e); }
    try { scene?.resize?.(); } catch { /* scene handles its own resize */ }
    bus.emit('ui:layout', { ...insets, mode });
  }
  const persist = () => {
    store.set(LS.side, { width: panels.side.width, wide: panels.side.wide });
    store.set(LS.insp, { width: panels.insp.width });
  };
  let inspUserChoice = inspUser;
  /** A panel change the user asked for (button, shortcut): remembered for the inspector. */
  function userPanel(which, open) {
    if (which === 'insp') { inspUserChoice = open; store.set(LS.inspUser, open); }
    setPanel(which, open);
  }
  function setPanel(which, open) {
    const p = panels[which];
    if (p.open === open) { layout(); return; }
    p.open = open;
    if (open && mode !== 'wide') panels[which === 'side' ? 'insp' : 'side'].open = false;
    layout();
  }
  sideClose.addEventListener('click', () => { setPanel('side', false); railTabs.get(state.workspace)?.focus(); });
  sideExpand.addEventListener('click', () => { panels.side.wide = !panels.side.wide; panels.side.autoWide = false; persist(); layout(); });
  inspToggle.addEventListener('click', () => { userPanel('insp', true); inspEl.querySelector('.tw-insp__body')?.focus({ preventScroll: true }); });

  function resizer(handle, which, sign) {
    let startX = 0; let startW = 0;
    const move = (e) => {
      panels[which].width = startW + sign * (e.clientX - startX);
      if (which === 'side') { panels.side.wide = false; panels.side.autoWide = false; }
      layout();
    };
    const up = () => { window.removeEventListener('pointermove', move); window.removeEventListener('pointerup', up); root.classList.remove('is-resizing'); persist(); };
    handle.addEventListener('pointerdown', (e) => {
      if (mode === 'phone') return;
      e.preventDefault();
      startX = e.clientX; startW = which === 'side' ? side.getBoundingClientRect().width : inspEl.getBoundingClientRect().width;
      root.classList.add('is-resizing');
      window.addEventListener('pointermove', move);
      window.addEventListener('pointerup', up);
    });
    handle.addEventListener('keydown', (e) => {
      const step = e.shiftKey ? 64 : 16;
      if (e.key === 'ArrowLeft' || e.key === 'ArrowRight') {
        e.preventDefault();
        panels[which].width += (e.key === 'ArrowRight' ? step : -step) * sign;
        layout(); persist();
      }
    });
  }
  resizer(sideResize, 'side', 1);
  resizer(inspResize, 'insp', -1);
  window.addEventListener('resize', () => layout());
  if (typeof ResizeObserver === 'function') new ResizeObserver(() => requestAnimationFrame(reportInsets)).observe(main);

  // ---------------------------------------------------------- workspaces
  const workspaces = new Map();
  const railTabs = new Map();
  let shownWs = null;

  function registerWorkspace(def) {
    if (!def?.id || typeof def.mount !== 'function') throw new Error('registerWorkspace needs {id, title, mount}');
    if (workspaces.has(def.id)) console.warn(`[ui] workspace "${def.id}" registered twice; the last one wins`);
    const el = h('div', { class: 'tw-ws', role: 'tabpanel', id: `tw-ws-${def.id}`, hidden: true, tabindex: '-1' });
    workspaces.set(def.id, { order: 50, ...def, el, mounted: false, seq: workspaces.size });
    renderRail();
    if (isReady && state.workspace === def.id) showWorkspace();
    return () => { workspaces.get(def.id)?.el.remove(); workspaces.delete(def.id); renderRail(); };
  }
  const ordered = () => [...workspaces.values()].sort((a, b) => (a.order ?? 50) - (b.order ?? 50) || a.seq - b.seq);

  function renderRail() {
    rail.replaceChildren();
    railTabs.clear();
    for (const ws of ordered()) {
      const tab = h('button', { type: 'button', class: 'tw-rail__tab', role: 'tab', id: `tw-tab-${ws.id}`,
        'aria-controls': ws.el.id, 'aria-selected': 'false', tabindex: '-1', 'data-tip': ws.title },
      workspaceIcon(ws.icon, ws.title), h('span', { class: 'tw-rail__label', text: ws.short ?? ws.title }));
      ws.el.setAttribute('aria-labelledby', tab.id);
      tab.addEventListener('click', () => {
        if (state.workspace === ws.id && panels.side.open && mode !== 'phone') setPanel('side', false);
        else openWorkspace(ws.id);
      });
      tab.addEventListener('keydown', (e) => {
        const tabs = [...railTabs.values()];
        const i = tabs.indexOf(tab);
        const vertical = mode !== 'phone';
        const next = (vertical ? ['ArrowDown'] : ['ArrowRight']).includes(e.key) ? 1
          : (vertical ? ['ArrowUp'] : ['ArrowLeft']).includes(e.key) ? -1 : 0;
        if (next) { e.preventDefault(); tabs[(i + next + tabs.length) % tabs.length].focus(); }
        else if (e.key === 'Home') { e.preventDefault(); tabs[0].focus(); }
        else if (e.key === 'End') { e.preventDefault(); tabs[tabs.length - 1].focus(); }
      });
      railTabs.set(ws.id, tab);
      rail.appendChild(tab);
      if (!ws.el.isConnected) sideBody.appendChild(ws.el);
    }
    rail.setAttribute('aria-orientation', mode === 'phone' ? 'horizontal' : 'vertical');
    updateRailState();
  }
  function updateRailState() {
    let any = false;
    for (const [id, tab] of railTabs) {
      const on = id === state.workspace && workspaces.has(id);
      any ||= on;
      tab.setAttribute('aria-selected', String(on));
      tab.classList.toggle('is-open', on && panels.side.open);
      tab.tabIndex = on ? 0 : -1;
    }
    if (!any && railTabs.size) railTabs.values().next().value.tabIndex = 0;
    rail.setAttribute('aria-orientation', mode === 'phone' ? 'horizontal' : 'vertical');
  }
  function showWorkspace() {
    let ws = workspaces.get(state.workspace);
    if (!ws) ws = ordered()[0];
    if (!ws) return;
    if (shownWs && shownWs !== ws) {
      shownWs.el.hidden = true;
      try { shownWs.onHide?.(); } catch (e) { console.error(e); }
    }
    if (!ws.mounted) {
      ws.mounted = true;
      try { ws.mount(ws.el, ctx); } catch (e) {
        console.error(`[ui] workspace "${ws.id}" failed to mount`, e);
        ws.el.replaceChildren(h('p', { class: 'tw-empty', text: `This workspace could not start: ${e.message}` }));
      }
    }
    ws.el.hidden = false;
    // workspaces that hold wide tables (wide: true) widen the panel while shown,
    // unless the user has set the width by hand since
    if (ws.wide && !panels.side.wide && mode === 'wide') { panels.side.wide = true; panels.side.autoWide = true; layout(); }
    else if (!ws.wide && panels.side.autoWide) { panels.side.wide = false; panels.side.autoWide = false; layout(); }
    sideTitle.textContent = ws.title;
    shownWs = ws;
    try { ws.onShow?.(); } catch (e) { console.error(e); }
    updateRailState();
  }
  function openWorkspace(id) {
    if (!workspaces.has(id)) { console.warn(`[ui] no workspace "${id}"`); return false; }
    if (state.workspace !== id) setState({ workspace: id });
    else showWorkspace();
    setPanel('side', true);
    return true;
  }
  bus.on('state:workspace', () => { if (isReady) showWorkspace(); });

  function renderBottomNav() {
    if (mode !== 'phone') { bottomNav.replaceChildren(); bottomNav.hidden = true; return; }
    bottomNav.hidden = false;
    const btn = (label, ic, active, fn) => h('button', { type: 'button', class: `tw-bottomnav__btn${active ? ' is-active' : ''}`, 'aria-pressed': String(active), on: { click: fn } }, icon(ic), h('span', { text: label }));
    const ws = workspaces.get(state.workspace);
    bottomNav.replaceChildren(
      btn(ws?.title ?? 'Workspaces', 'menu', panels.side.open, () => setPanel('side', !panels.side.open)),
      (() => {
        const b = btn('3D view', 'plant', !panels.side.open && !panels.insp.open, () => { panels.side.open = false; panels.insp.open = false; layout(); });
        if (no3d) {
          b.classList.add('is-off');
          b.setAttribute('aria-label', `3D view: unavailable (${no3dWhy()}). Shows why.`);
          b.dataset.tip = `3D view unavailable: ${no3dWhy()}`;
          b.querySelector('span:last-child').textContent = '3D: off';
        }
        return b;
      })(),
      btn('Inspector', 'panelRight', panels.insp.open, () => userPanel('insp', !panels.insp.open)),
    );
  }

  // ------------------------------------------------------------ selection
  function select(sel, { focus = true, open = true } = {}) {
    setState({ selection: sel });
    if (sel && focus) bus.emit('camera:focus', { type: sel.type, id: sel.id, duration: state.reducedMotion ? 0 : undefined });
    if (open && sel && !panels.insp.open) setPanel('insp', true);
  }
  bus.on('state:selection', ({ value }) => {
    // selections from the 3D view: open the inspector unless the user closed it
    if (value && !panels.insp.open && mode === 'wide' && inspUserChoice !== false) setPanel('insp', true);
    syncDetailsChip();
  });

  // phone: a tap in 3D selects without opening the inspector sheet (it would
  // cover the plant); a chip over the 3D view offers the numbers
  detailsChip = h('button', { type: 'button', class: 'tw-detailschip', hidden: true,
    on: { click: () => { userPanel('insp', true); inspEl.querySelector('.tw-insp__body')?.focus({ preventScroll: true }); } } });
  vpUI.appendChild(detailsChip);
  function syncDetailsChip() {
    if (!detailsChip) return;
    const sel = state.selection;
    const show = mode === 'phone' && !!sel && !panels.insp.open;
    detailsChip.hidden = !show;
    bottomNav.querySelector('.tw-bottomnav__btn:last-child')?.classList.toggle('is-attn', show);
    if (!show) return;
    let what = sel.id;
    if (sel.type === 'unit' && ctx.data.unit(sel.id)) what = unitTag(ctx.data.raw, sel.id);
    else if (sel.type === 'stream') what = ctx.data.stream(sel.id)?.name || ctx.data.stream(sel.id)?.label || sel.id;
    else if (sel.type === 'area') what = ctx.data.area(sel.id)?.name ?? sel.id;
    detailsChip.replaceChildren(icon('panelRight'), h('span', { text: 'View details' }), h('span', { class: 'tw-detailschip__what', text: what }));
    detailsChip.setAttribute('aria-label', `View details of ${what} in the inspector`);
  }

  // ------------------------------------------------------------- the rest
  const ui = {
    viewport,
    attachScene,
    ready,
    registerWorkspace,
    openWorkspace,
    toast,
    openDialog: (o) => dialogs.open(o),
    select,
    openCompare: () => openCompareDialog(ctx, ui),
    openHelp,
    layout: () => (lastInsets ? JSON.parse(lastInsets) : null),
    setPanel,
    get mode() { return mode; },
    get has3D() { return !no3d; },
    get no3dWhy() { return no3d ? no3dWhy() : null; },
    refuse3D: () => refuse3D(),
    /** Move the legend into a popover's slot; returns the function that puts it back. */
    legendInto: (slot) => legend.moveTo(slot),
  };

  const topbar = createTopbar(topbarEl, ctx, ui);
  legend = createLegend(vpUI, ctx, ui);
  // re-publish the insets when the legend opens, closes or resizes
  try { new ResizeObserver(() => { if (isReady) reportInsets(); }).observe(legend.el); } catch { /* old browsers */ }
  const inspector = createInspector(inspEl, ctx, ui, { close: () => userPanel('insp', false) });

  registerWorkspace({ id: 'explore', title: 'Explore', icon: 'explore', order: 0, mount: (el) => mountExplore(el, ctx, ui) });
  let econ = null;
  registerWorkspace({ id: 'economics', title: 'Economics', icon: 'economics', order: 60,
    mount: (el) => { econ = mountEconomics(el, ctx, ui); }, onHide: () => econ?.onHide?.() });
  registerWorkspace({ id: 'streams', title: 'Streams', icon: 'table', order: 70, wide: true, mount: (el) => mountStreams(el, ctx, ui) });
  registerWorkspace({ id: 'about', title: 'About', icon: 'about', order: 100, mount: (el) => mountAbout(el, ctx, ui) });

  function attachScene(s, { reason, webgl = false } = {}) {
    scene = s ?? null;
    no3d = scene ? null : String(reason ?? 'the 3D scene did not start');
    noWebgl = !scene && !!webgl;
    root.classList.toggle('tw-no3d', !!no3d);
    root.dataset.scene = scene ? 'ready' : 'unavailable';
    viewport.querySelector('.tw-no3d-panel')?.remove();
    if (no3d) {
      viewport.removeAttribute('role');
      viewport.setAttribute('aria-label', '3D view unavailable');
      const open = (re) => { const w = findWs(re); if (w) openWorkspace(w.id); };
      viewport.appendChild(h('div', { class: 'tw-no3d-panel', role: 'note' },
        // phone with a panel open: the strip above the sheet is one line; it opens the full note
        h('button', { type: 'button', class: 'tw-no3d-panel__line', on: { click: () => { panels.side.open = false; panels.insp.open = false; layout(); } } },
          icon('warning'), h('span', { text: noWebgl ? '3D view unavailable (WebGL is off)' : 'The 3D view could not start' }), h('span', { class: 'tw-no3d-panel__more', text: 'Why?' })),
        icon('warning', 'tw-no3d-panel__icon'),
        h('h2', { class: 'tw-no3d-panel__title', text: '3D view unavailable' }),
        h('p', { text: `${noWebgl ? 'WebGL is disabled or not supported in this browser, so the 3D plant cannot be drawn.' : 'The 3D view could not start, so the plant cannot be drawn.'} Everything else works: the tours, labs, exercises, glossary, economics and stream tables, and the inspector for every unit, stream and area.` }),
        h('div', { class: 'tw-no3d-panel__actions' },
          h('button', { type: 'button', class: 'tw-btn tw-btn--primary tw-btn--sm', on: { click: () => open(/^explore$/) } }, icon('explore'), h('span', { text: 'Browse units and areas' })),
          h('button', { type: 'button', class: 'tw-btn tw-btn--sm', on: { click: () => open(/^economics$/) } }, icon('economics'), h('span', { text: 'Economics' }))),
        h('details', { class: 'tw-no3d-panel__why' }, h('summary', { text: 'Technical detail' }), h('p', { class: 'tw-units', text: no3d }),
          h('p', { class: 'tw-units', text: noWebgl
            ? 'To see the 3D view, enable hardware acceleration (WebGL) in the browser settings or open the page in another browser.'
            : 'Reloading the page may help; if the problem persists, the message above says what failed.' }))));
    } else {
      viewport.setAttribute('role', 'application');
      viewport.setAttribute('aria-label', '3D view of the plant. Drag to orbit, scroll to zoom, click equipment to inspect it.');
    }
    lastInsets = null;
    legend.render();
    layout();
    bus.emit('ui:scene', { has3D: !no3d });
  }
  /** Short cause of a missing 3D view, for tooltips and toasts. */
  const no3dWhy = () => (noWebgl ? 'WebGL is disabled or not supported' : 'the 3D view could not start');
  /** Tell the user a 3D-only action cannot run; true when it was refused. */
  function refuse3D() {
    if (!no3d) return false;
    toast(noWebgl ? 'The 3D view is unavailable in this browser (WebGL is disabled or not supported).' : 'The 3D view could not start; see the note in the 3D area.', 'warn');
    return true;
  }

  // ------------------------------------------------------------- keyboard
  function openHelp() {
    const body = h('div', { class: 'tw-help' },
      h('p', { text: 'Drag in the 3D view to orbit, right-drag or two-finger drag to pan, scroll or pinch to zoom. Click a piece of equipment or a pipe to inspect it.' }),
      shortcutList());
    dialogs.open({ title: 'Keyboard shortcuts and controls', body });
  }
  const typing = (el) => el && (el.isContentEditable || /^(INPUT|TEXTAREA|SELECT)$/.test(el.tagName));
  window.addEventListener('keydown', (e) => {
    if (e.defaultPrevented || e.ctrlKey || e.metaKey || e.altKey) return;
    if (e.key === 'Escape') {
      if (dialogs.count || document.querySelector('.tw-popover')) return;
      if (typing(e.target)) return;
      if (state.selection) { setState({ selection: null }); e.preventDefault(); }
      return;
    }
    if (dialogs.count || typing(e.target)) return;
    const k = e.key;
    const toggles = { l: 'labels', f: 'flowAnimation', x: 'cutaway' };
    if ((toggles[k] || k === 'h' || k === 'o' || k === 'O') && refuse3D()) { e.preventDefault(); return; }
    if (toggles[k]) { setState({ [toggles[k]]: !state[toggles[k]] }); toast(`${{ labels: 'Labels', flowAnimation: 'Flow animation', cutaway: 'Cutaway view' }[toggles[k]]} ${state[toggles[k]] ? 'on' : 'off'}`); }
    else if (k === '?') openHelp();
    else if (k === 'h') bus.emit('camera:focus', { type: 'home', duration: state.reducedMotion ? 0 : undefined });
    else if (k === 't') setState({ theme: THEME_ORDER[(THEME_ORDER.indexOf(state.theme) + 1) % THEME_ORDER.length] });
    else if (k === 'o' || k === 'O') {
      const ids = OVERLAYS.map((o) => o.id);
      const i = ids.indexOf(state.overlay);
      setState({ overlay: ids[(i + (k === 'O' ? -1 : 1) + ids.length) % ids.length] });
    } else if (k === 'c') ui.openCompare();
    else if (k === '[') setPanel('side', !panels.side.open);
    else if (k === ']') userPanel('insp', !panels.insp.open);
    else if (k === '/') { if (openWorkspace('explore')) requestAnimationFrame(() => workspaces.get('explore')?.el.querySelector('input[type="search"]')?.focus()); }
    else if (k === ',' || k === '.') {
      const ids = ctx.data.scenarioIds;
      const i = ids.indexOf(state.scenario);
      setState({ scenario: ids[(i + (k === '.' ? 1 : -1) + ids.length) % ids.length] });
    } else if (/^[1-9]$/.test(k)) {
      const ws = ordered()[Number(k) - 1];
      if (ws) openWorkspace(ws.id);
    } else return;
    e.preventDefault();
  });

  // -------------------------------------------------------------- ready
  function ready() {
    if (isReady) return;
    isReady = true;
    renderRail();
    if (!workspaces.has(state.workspace)) setState({ workspace: ordered()[0]?.id ?? 'explore' });
    showWorkspace();
    inspector.render();
    topbar.render();
    legend.render();
    layout();
    root.dataset.ready = 'true';
    // A deep link (#tour-…, #exercise-…, #glossary-…) opens its target
    // directly; the welcome would only cover it.
    // An unknown target (#tour-nope) is not a deep link: the welcome shows as
    // usual and a toast says the link is broken.
    const kind = /^#(tour|exercise|glossary)-/.exec(location.hash)?.[1];
    const deepLinked = !!kind && !!parseLearnHash(location.hash, {
      tours: TOURS.map((t) => t.id), exercises: EXERCISES.map((e) => e.id), glossary: GLOSSARY.map((g) => g.id) });
    const broken = kind && !deepLinked
      ? `That link points to ${kind === 'exercise' ? 'an exercise' : kind === 'tour' ? 'a tour' : 'a glossary entry'} that does not exist.` : null;
    if (!deepLinked && !store.get(LS.welcome, false)) showWelcome({ notice: broken }); // the notice shows inside the welcome
    else if (broken) toast(broken, 'warn');
  }

  function findWs(re) { return ordered().find((w) => re.test(w.id) || re.test(w.title)); }
  function showWelcome({ notice = null } = {}) {
    const tours = findWs(/tour/i);
    const lab = findWs(/ferment/i);
    const dont = h('input', { type: 'checkbox', id: nextId('tw-cb'), checked: true });
    let dlg;
    const go = (fn) => () => { if (dont.checked) store.set(LS.welcome, true); dlg.close(); fn?.(); };
    const card = (ic, title, text, fn, enabled = true, note) => h('button', { type: 'button', class: 'tw-welcome__card', disabled: !enabled, on: { click: go(fn) } },
      icon(ic, 'tw-welcome__icon'), h('span', { class: 'tw-welcome__cardtitle', text: title }), h('span', { class: 'tw-welcome__cardtext', text: enabled ? text : note }));
    const sc = ctx.data.scenario();
    const body = h('div', { class: 'tw-welcome' },
      notice ? h('p', { class: 'tw-note tw-note--warn tw-note--icon', role: 'status' }, icon('warning'), h('span', { text: notice })) : null,
      h('p', { class: 'tw-welcome__lead', text: 'A walk-through model of a corn dry-grind biorefinery that turns corn into fuel ethanol, isobutanol, distillers grains (DDGS) and corn oil. The plant\'s flows, temperatures, sizes and costs are read from converged BioSTEAM simulations; the labs say when a number is a live model run or an estimate.' }),
      h('p', { text: `You are looking at scenario ${sc.label}. Switch scenarios in the top bar to see how the strain and the feeding strategy change the whole plant.` }),
      h('div', { class: 'tw-welcome__cards' },
        card('tours', 'Take a guided tour', 'Follow the corn from the silo to the product tanks, stop by stop.', () => openWorkspace(tours.id), !!tours, 'Tours are not part of this build.'),
        card('explore', 'Explore freely', 'Browse areas and units, click equipment in 3D, read its balances and costs.', () => openWorkspace('explore')),
        card('flask', 'Try the fermentation lab', 'Run the fed-batch model yourself and watch titer, yield and time change.', () => openWorkspace(lab.id), !!lab, 'The fermentation lab is not part of this build.')),
      h('p', { class: 'tw-welcome__hint' }, 'Press ', h('kbd', { text: '?' }), ' at any time for keyboard shortcuts.'),
      h('label', { class: 'tw-check', for: dont.id }, dont, h('span', { text: 'Do not show this again' })));
    dlg = dialogs.open({ title: 'Isobutanol plant digital twin', body, className: 'tw-dialog--welcome', onClose: () => {
      if (dont.checked) store.set(LS.welcome, true);
      // opened at load, the welcome had no opener to give focus back to
      const a = document.activeElement;
      if (!a || a === document.body || !root.contains(a)) {
        const tab = railTabs.get(state.workspace) ?? [...railTabs.values()][0];
        for (const el of [tab, bottomNav.querySelector('button'), topbarEl.querySelector('button, select')]) {
          el?.focus?.({ preventScroll: true });
          if (el && document.activeElement === el) break;
        }
      }
    } });
  }
  ui.showWelcome = showWelcome;

  layout();
  return ui;
}

export { focusables };
