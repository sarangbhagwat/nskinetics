// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Shared runtime of the learning UI: one object per page that holds the
// application context, the progress store, the glossary matcher, the tour
// session and the navigation between the three workspaces and the Learn card.
//
// Bus events (all payloads are plain objects):
//   listens  learn:glossary {id?}        open the Glossary workspace (at a term)
//            learn:exercise {id?}        open the Exercises workspace (at an exercise)
//            learn:tour {id, stop?}      start a tour (stop is a 0-based index)
//            state:scenario | state:overlay | state:selection | scene:highlight
//            state:workspace | state:cutaway | state:compareScenario | state:reducedMotion
//            ui:layout {left, right, top}   places the floating tour bar
//   emits    learn:tour-stop {id, index, count, title, scenario}
//            learn:tour-end {id}
//            learn:progress {kind, id}
//            camera:focus, scene:highlight, ui:toast (README section 2);
//            a tour stop on a low unit sends camera:focus {type: 'unit', id,
//            closeUp: true, isolate: true} (scene options, see model.stopCamera)
// Scene API used directly, through ./scene.js only (every call is optional and
// null-safe; `ctx.scene === null` means the application runs without its 3D
// view): listUnits() for the drawn size of a unit, getPose() for the camera
// pose a tour gives back when it ends, isolate(null) to end an isolation.
import { GLOSSARY } from '../../content/glossary.js';
import { TOURS } from '../../content/tours.js';
import { EXERCISES } from '../../content/exercises.js';
import { KIND_INFO, UNIT_INFO } from '../../content/units.js';
import { renderLive, createGlossaryMatcher, buildWhereIndex } from './text.js';
import { createProgressStore, createTourSession, parseLearnHash } from './model.js';
import { h, button, symbolNodes } from './dom.js';
import { sceneAccess } from './scene.js';

export const WORKSPACES = { tours: 'tours', exercises: 'exercises', glossary: 'glossary' };
/** Tooltip of a control that is switched off because the application runs without its 3D view. */
export const NEEDS_3D = 'Needs the 3D view, which is not available here';

let runtime = null;

function safeStorage() {
  try {
    const s = window.localStorage;
    const probe = '__lrn_probe__';
    s.setItem(probe, '1');
    s.removeItem(probe);
    return s;
  } catch (err) {
    return null;
  }
}

/** The runtime of this page (created on first use). */
export function getRuntime(ctx) {
  if (runtime) {
    if (ctx && !runtime.ctx.ui && ctx.ui) runtime.ctx = ctx;
    return runtime;
  }
  if (!ctx) throw new Error('learning UI: a context is needed');
  runtime = createRuntime(ctx);
  return runtime;
}

function createRuntime(ctx) {
  const { bus } = ctx;
  const raw = ctx.data.raw;
  const matcher = createGlossaryMatcher(GLOSSARY);
  const progress = createProgressStore(safeStorage());
  let where = null;
  let shortNames = null;   // scenario id → short label, built on first use
  // read at every call: main.js sets ctx.scene (a scene, or null) after the shell exists
  const scene = sceneAccess(() => rt.ctx.scene, () => rt.ctx.ui);

  const rt = {
    ctx,
    bus,
    raw,
    matcher,
    progress,
    glossary: GLOSSARY,
    tours: TOURS,
    exercises: EXERCISES,
    views: {},                        // mounted workspace views: {tours, exercises, glossary}
    pending: { glossary: undefined, exercise: undefined },
    instructor: false,

    get state() { return rt.ctx.state; },
    get scenarioIds() { return rt.ctx.data.scenarioIds; },
    setState(patch) { rt.ctx.setState(patch); },

    get where() {
      if (!where) {
        where = buildWhereIndex({
          glossary: GLOSSARY, kindInfo: KIND_INFO, unitInfo: UNIT_INFO, tours: TOURS,
          exercises: EXERCISES, units: rt.ctx.data.units, matcher,
        });
      }
      return where;
    },

    scenarioLabel(id) { return raw.scenarios?.[id]?.label || String(id); },
    /**
     * Short name of a scenario for a chip: the part of its label before " · ",
     * or, when two scenarios share that part, the label without its trailing
     * parenthesis.
     */
    scenarioShort(id) {
      if (!shortNames) {
        shortNames = new Map();
        const head = (sid) => rt.scenarioLabel(sid).split(/\s+[·:|]\s+/)[0];
        const ids = Object.keys(raw.scenarios || {});
        const seen = new Map();
        for (const sid of ids) seen.set(head(sid), (seen.get(head(sid)) || 0) + 1);
        for (const sid of ids) {
          shortNames.set(sid, seen.get(head(sid)) > 1 ? rt.scenarioLabel(sid).replace(/\s*\([^)]*\)\s*$/, '') : head(sid));
        }
      }
      return shortNames.get(id) ?? rt.scenarioLabel(id);
    },
    unit(id) { return rt.ctx.data.unit(id); },
    unitTitle(id) {
      const u = rt.ctx.data.unit(id);
      if (!u) return String(id);
      return u.name && u.name !== u.label ? `${u.label} · ${u.name}` : u.label || u.id;
    },
    streamTitle(id) {
      const s = rt.ctx.data.stream(id);
      return s?.name || s?.label || String(id);
    },
    refTitle(ref) {
      if (ref.type === 'unit') return rt.unitTitle(ref.id);
      if (ref.type === 'stream') return `Stream ${rt.streamTitle(ref.id)}`;
      return rt.ctx.data.area(ref.id)?.name || ref.id;
    },
    refExists(ref) {
      if (!ref) return false;
      if (ref.type === 'unit') return !!rt.ctx.data.unit(ref.id);
      if (ref.type === 'stream') return !!rt.ctx.data.stream(ref.id);
      return !!rt.ctx.data.area(ref.id);
    },

    /** Placeholders -> text for a scenario (default: the active one). */
    live(text, scenario = rt.state.scenario) { return renderLive(text, raw, scenario).text; },

    /**
     * Text -> nodes with glossary terms linked. One call is one paragraph:
     * each term is linked at its first occurrence. `skip`: a term id not to link.
     */
    rich(text, { seen = new Set(), skip = null, link = true } = {}) {
      const frag = document.createDocumentFragment();
      const clean = String(text ?? '').replace(/(\d) (?=[^\s\d(])/g, '$1 ');
      if (!link) { frag.append(...symbolNodes(clean)); return frag; }
      for (const seg of matcher.segment(clean, seen, skip)) {
        if (!seg.term) { frag.append(...symbolNodes(seg.text)); continue; }
        frag.append(h('a', { class: 'lrn-term', href: `#glossary-${seg.term}`, dataset: { term: seg.term } }, symbolNodes(seg.text)));
      }
      return frag;
    },
    /** A paragraph of live, linked text; null when nothing can be shown. */
    para(text, { cls = '', scenario, link = true, skip = null, tag = 'p' } = {}) {
      const t = rt.live(text, scenario ?? rt.state.scenario);
      if (!t) return null;
      return h(tag, { class: cls || null }, rt.rich(t, { link, skip }));
    },

    toast(message, kind = 'info') {
      const ui = rt.ctx.ui;
      if (ui && typeof ui.toast === 'function') ui.toast(message, kind);
      else bus.emit('ui:toast', { message, kind });
    },

    /**
     * Select a unit, stream or area and bring it into view. Without the 3D
     * view it is only selected (the shell's inspector then shows it).
     */
    show(ref, { select = true } = {}) {
      if (!rt.refExists(ref)) return false;
      if (select) rt.setState({ selection: { type: ref.type, id: ref.id } });
      if (!rt.has3D()) return true;
      const cam = { type: ref.type, id: ref.id };
      if (rt.state.reducedMotion) cam.duration = 0;
      bus.emit('camera:focus', cam);
      return true;
    },

    /** False when the application runs without its 3D view (ctx.scene === null, or the shell's ui.has3D === false). */
    has3D: () => scene.available(),
    /** A 3D-only control was used without a 3D view: the shell says why (ui.refuse3D), else a toast of our own. */
    refuse3D() { if (!scene.refuse()) rt.toast(`${NEEDS_3D}.`, 'warn'); },
    /** Tooltip of "show X" controls: in the 3D view, or in the inspector when there is none. */
    showTitle: (what) => (scene.available() ? `Show ${what} in the 3D view` : `Show ${what} in the inspector (the 3D view is not available)`),
    /**
     * Mark a control that only does something in the 3D view. Without the 3D
     * view it is switched off (still focusable, so that its tooltip and
     * accessible name say why); using it anyway shows the shell's "3D view
     * unavailable" message. Its own handler must return early on
     * `!rt.has3D()`.
     */
    needs3D(el) {
      if (scene.available()) return el;
      el.setAttribute('aria-disabled', 'true');
      el.classList.add('is-off');
      el.title = NEEDS_3D;
      el.addEventListener('click', () => { if (!scene.available()) rt.refuse3D(); });
      return el;
    },

    openWorkspace(id) {
      const ui = rt.ctx.ui;
      if (ui && typeof ui.openWorkspace === 'function') ui.openWorkspace(id);
      else if (rt.state.workspace !== id) rt.setState({ workspace: id });
    },

    // ------------------------------------------------------- navigation
    openGlossary(id) { bus.emit('learn:glossary', { id: id ?? null }); return !id || !!matcher.entry(id); },
    openExercise(id) { bus.emit('learn:exercise', { id: id ?? null }); return !id || EXERCISES.some((e) => e.id === id); },
    startTour(id, stop = 0) {
      const tour = TOURS.find((t) => t.id === id);
      if (!tour) return false;
      bus.emit('learn:tour', { id, stop });
      return true;
    },

    /** Handle a location hash; true when it was one of ours. */
    route(hash) {
      const link = parseLearnHash(hash, {
        tours: TOURS.map((t) => t.id), exercises: EXERCISES.map((e) => e.id), glossary: GLOSSARY.map((g) => g.id),
      });
      if (!link) return false;
      if (link.kind === 'glossary') return rt.openGlossary(link.id);
      if (link.kind === 'exercise') return rt.openExercise(link.id);
      return rt.startTour(link.id, link.stop);
    },
    /** Address of this page with a hash, for "copy link". */
    linkTo(hash) {
      try { return `${window.location.href.split('#')[0]}#${hash}`; } catch (err) { return `#${hash}`; }
    },
  };

  // ------------------------------------------------------- tour session
  rt.session = createTourSession({
    getState: () => rt.state,
    setState: (patch) => rt.setState(patch),
    emit: (type, payload) => bus.emit(type, payload),
    // The tour player states a scenario switch in the stop itself; a toast on
    // top of that could cover the tour navigation, so it is only used when
    // the player is not on screen (the tour then runs from the tour bar).
    toast: (m, k, why) => { if (why === 'stop-scenario' && (rt.playerOpening || (rt.playerShown && rt.playerShown()))) return; rt.toast(m, k); },
    scenarioIds: rt.scenarioIds,
    scenarioLabel: (id) => rt.scenarioLabel(id),
    onProgress: (id, index, count) => progress.recordStop(id, index, count),
    outletsOf: (unitId) => rt.ctx.data.unit(unitId)?.outs || [],
    unitSize: (unitId) => scene.unitSize(unitId),
    isolate: (unitId) => scene.isolate(unitId),
    getPose: () => scene.getPose(),
  });
  for (const key of ['scenario', 'overlay', 'selection', 'cutaway', 'compareScenario']) {
    bus.on(`state:${key}`, (ev) => rt.session.noteUserChange(key, ev?.value));
  }
  bus.on('scene:highlight', (payload) => rt.session.noteUserChange('highlight', payload));
  progress.on((what) => bus.emit('learn:progress', what));

  // --------------------------------------------------- command events
  bus.on('learn:glossary', (p) => {
    const id = p?.id ?? null;
    rt.pending.glossary = id;
    rt.openWorkspace(WORKSPACES.glossary);
    if (rt.views.glossary) { rt.pending.glossary = undefined; rt.views.glossary.open(id); }
  });
  bus.on('learn:exercise', (p) => {
    const id = p?.id ?? null;
    rt.pending.exercise = id;
    rt.openWorkspace(WORKSPACES.exercises);
    if (rt.views.exercises) { rt.pending.exercise = undefined; rt.views.exercises.open(id); }
  });

  initPopover(rt);
  return rt;
}

// ------------------------------------------------- glossary popover
// One popover for the whole page. Hover or focus on a linked term shows its
// definition; a click opens the glossary at the term. On a touch screen the
// first tap shows the definition with an "Open in glossary" button.
function initPopover(rt) {
  if (typeof document === 'undefined') return;
  const pop = h('div', { class: 'lrn-pop', role: 'tooltip', id: 'lrn-pop', hidden: true });
  let anchor = null;
  let pinned = false;
  let timer = 0;
  let lastPointer = 'mouse';
  const mountPop = () => { if (!pop.isConnected) document.body.append(pop); };

  function place() {
    if (!anchor) return;
    const r = anchor.getBoundingClientRect();
    const vw = document.documentElement.clientWidth;
    const vh = document.documentElement.clientHeight;
    const w = Math.min(320, vw - 16);
    pop.style.width = `${w}px`;
    const ph = pop.offsetHeight;
    let left = Math.min(Math.max(8, r.left + r.width / 2 - w / 2), vw - w - 8);
    let top = r.bottom + 6;
    if (top + ph > vh - 8 && r.top - ph - 6 >= 8) top = r.top - ph - 6;
    top = Math.max(8, Math.min(top, vh - ph - 8));
    if (!Number.isFinite(left)) left = 8;
    pop.style.left = `${Math.round(left)}px`;
    pop.style.top = `${Math.round(top)}px`;
  }

  function show(a, pin = false) {
    const entry = rt.matcher.entry(a.dataset.term);
    if (!entry) return;
    clearTimeout(timer);
    mountPop();
    anchor = a;
    pinned = pin;
    pop.replaceChildren(
      h('div', { class: 'lrn-pop__term' }, symbolNodes(entry.term)),
      h('div', { class: 'lrn-pop__def', text: entry.definition }),
      pin
        ? button({ label: 'Open in glossary', icon: 'book', small: true, class: 'lrn-pop__open' }, () => { const id = entry.id; hide(); rt.openGlossary(id); })
        : h('div', { class: 'lrn-pop__more', text: 'Click the term to open the glossary.' }),
    );
    pop.hidden = false;
    pop.classList.toggle('is-pinned', pin);
    a.setAttribute('aria-describedby', 'lrn-pop');
    place();
    gone.observe(document.body, { childList: true, subtree: true });
  }
  function hide() {
    clearTimeout(timer);
    gone.disconnect();
    if (anchor) anchor.removeAttribute('aria-describedby');
    anchor = null;
    pinned = false;
    pop.hidden = true;
  }
  // A popover whose term has left the page (the tour moved on, a list was
  // redrawn) goes with it; it would otherwise stay up and take the next Esc.
  const gone = new MutationObserver(() => { if (anchor && !anchor.isConnected) hide(); });
  const later = () => { clearTimeout(timer); timer = setTimeout(() => { if (!pinned) hide(); }, 140); };
  const termOf = (ev) => (ev.target instanceof Element ? ev.target.closest('.lrn-term') : null);

  document.addEventListener('pointerdown', (ev) => {
    lastPointer = ev.pointerType || 'mouse';
    if (!pop.hidden && pinned && !pop.contains(ev.target) && !termOf(ev)) hide();
  }, true);
  document.addEventListener('pointerover', (ev) => {
    if (ev.pointerType === 'touch') return;
    const a = termOf(ev);
    if (a) { if (!(pinned && anchor === a)) show(a); } else if (pop.contains(ev.target)) clearTimeout(timer);
  });
  document.addEventListener('pointerout', (ev) => {
    if (ev.pointerType === 'touch') return;
    if (termOf(ev) || pop.contains(ev.target)) later();
  });
  document.addEventListener('focusin', (ev) => {
    const a = termOf(ev);
    if (a && lastPointer !== 'touch') show(a);
    else if (!pop.hidden && !pinned && !pop.contains(ev.target)) hide();
  });
  document.addEventListener('focusout', (ev) => {
    if (termOf(ev) && !pinned) later();
  });
  document.addEventListener('click', (ev) => {
    const a = termOf(ev);
    if (!a) return;
    ev.preventDefault();
    if (lastPointer === 'touch' && !(pinned && anchor === a)) { show(a, true); return; }
    const id = a.dataset.term;
    hide();
    rt.openGlossary(id);
  });
  document.addEventListener('keydown', (ev) => {
    if (ev.key === 'Escape' && !pop.hidden) { hide(); ev.stopPropagation(); ev.preventDefault(); }
  }, true);
  document.addEventListener('scroll', () => { if (!pop.hidden) hide(); }, true);
  window.addEventListener('resize', () => { if (!pop.hidden) hide(); });
}
