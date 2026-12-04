// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Guided tours: the controller (auto-play, keyboard, floating tour bar) that
// lives for the whole page, and the Tours workspace (catalogue and player).
import { COURSES } from '../../content/units.js';
import { stopView, stopDwellMs, tourPlan } from './model.js';
import { h, icon, button, clear, section, roving, focusHeading, levelBadge, scrollWithin } from './dom.js';
import { WORKSPACES } from './runtime.js';

const TOUR_LEVELS = { 1: 'Introductory', 2: 'Intermediate', 3: 'Advanced' };

/**
 * Create the page-level tour controller (once). It owns auto-play, the
 * keyboard shortcuts and the floating tour bar, so a tour keeps running when
 * the Tours workspace is hidden, collapsed or not mounted yet.
 */
export function initTours(rt) {
  if (rt.tourCtl) return rt.tourCtl;
  const session = rt.session;
  const listeners = new Set();
  const auto = { on: false, paused: false, timer: 0, started: 0, dwell: 0 };
  let playerEl = null;       // the mounted player element, when the workspace shows it
  let playerVisible = false;
  let observer = null;
  let opener = null;         // element to give the focus back to on exit

  const view = () => (session.active
    ? stopView(session.tour, session.index, rt.raw, rt.scenarioIds, rt.state.scenario) : null);
  const notify = (what) => { for (const fn of [...listeners]) fn(what); };

  // ---------------------------------------------------------- auto-play
  function clearTimer() { clearTimeout(auto.timer); auto.timer = 0; }
  function schedule() {
    clearTimer();
    if (!auto.on || auto.paused || !session.active) return;
    if (session.index >= session.count - 1) { auto.on = false; notify({ type: 'auto' }); return; }
    auto.dwell = stopDwellMs(view());
    auto.started = Date.now();
    auto.timer = setTimeout(() => { auto.timer = 0; if (auto.on && !auto.paused) session.next(); }, auto.dwell);
  }
  function setAuto(on) {
    auto.on = !!on && !rt.state.reducedMotion && session.active;
    auto.paused = false;
    schedule();
    notify({ type: 'auto' });
  }
  function pauseAuto() {
    if (!auto.on || auto.paused) return;
    auto.paused = true;
    clearTimer();
    notify({ type: 'auto' });
  }
  rt.bus.on('state:reducedMotion', (ev) => { if (ev?.value) setAuto(false); else notify({ type: 'auto' }); });
  document.addEventListener('visibilitychange', () => { if (document.hidden) pauseAuto(); });

  // --------------------------------------------------------- tour bar
  const barTitle = h('span', { class: 'lrn-tourbar__title' });
  const barCount = h('span', { class: 'lrn-tourbar__count' });
  const barBack = button({ icon: 'arrowLeft', 'aria-label': 'Previous stop', title: 'Previous stop (left arrow)', class: 'lrn-tourbar__btn' }, () => { pauseAuto(); session.back(); });
  const barNext = button({ icon: 'arrowRight', 'aria-label': 'Next stop', title: 'Next stop (right arrow)', class: 'lrn-tourbar__btn', kind: 'primary' }, () => { pauseAuto(); session.next(); });
  const barOpen = h('button', {
    type: 'button', class: 'lrn-tourbar__open', title: 'Open the tour text',
    onclick: () => { pauseAuto(); rt.openWorkspace(WORKSPACES.tours); },
  }, barCount, barTitle);
  const barExit = button({ icon: 'close', 'aria-label': 'Leave the tour', title: 'Leave the tour (Esc)', class: 'lrn-tourbar__btn' }, () => api.exit());
  const bar = h('div', { class: 'lrn lrn-tourbar', role: 'region', 'aria-label': 'Guided tour', hidden: true },
    barBack, barOpen, barNext, barExit);
  const live = h('div', { class: 'lrn-visually-hidden', 'aria-live': 'polite' });

  function attachBar() {
    if (bar.isConnected) return;
    // The tour bar mounts itself on <body> and floats over the 3D viewport; it
    // asks the shell for nothing but `ui:layout` (see placeBar).
    document.body.append(bar, live);
  }
  /** Insets of the shell's panels over the 3D view (`ui:layout`), in px. */
  let insets = { left: 0, right: 0, top: 0 };
  let gotLayout = false;
  function placeBar() {
    // The bar sits at the top of the free part of the 3D viewport, centred:
    // below the shell's top bar, clear of the legend and the toasts at the
    // bottom. The shell's panels overlay the viewport and report how much
    // they cover with `ui:layout`. Without a viewport it stays at the bottom
    // of the window (style sheet default).
    if (bar.hidden) return;
    const vp = rt.ctx.ui?.viewport;
    const vw = document.documentElement.clientWidth;
    let left = 0; let right = vw; let top = null;
    if (vp && typeof vp.getBoundingClientRect === 'function') {
      const r = vp.getBoundingClientRect();
      if (r.width > 200 && r.height > 80) { left = Math.max(0, r.left); right = Math.min(vw, r.right); top = Math.max(0, r.top); }
      if (!gotLayout && vp.nodeType === 1) {
        // the shell also publishes the insets as custom properties around the viewport
        const cs = getComputedStyle(vp);
        const px = (name) => { const v = parseFloat(cs.getPropertyValue(name)); return Number.isFinite(v) && v > 0 ? v : 0; };
        insets = { left: px('--inset-left'), right: px('--inset-right'), top: px('--inset-top') };
      }
    }
    const freeLeft = left + insets.left; const freeRight = right - insets.right;
    if (freeRight - freeLeft >= 260) { left = freeLeft; right = freeRight; }
    bar.style.maxWidth = `${Math.round(Math.max(220, Math.min(460, right - left - 16)))}px`;
    if (top == null) { bar.style.top = ''; bar.style.bottom = ''; } else {
      bar.style.top = `${Math.round(top + insets.top + 10)}px`;
      bar.style.bottom = 'auto';
    }
    const half = bar.offsetWidth / 2;
    const centre = Math.min(Math.max((left + right) / 2, half + 8), vw - half - 8);
    bar.style.left = `${Math.round(centre)}px`;
  }
  rt.bus.on('ui:layout', (ev) => {
    const px = (v) => (Number.isFinite(v) && v > 0 ? v : 0);
    insets = { left: px(ev?.left), right: px(ev?.right), top: px(ev?.top) };
    gotLayout = true;
    placeBar();
  });
  function updateBar() {
    if (!session.active) { bar.hidden = true; return; }
    attachBar();
    const stop = session.tour.stops[session.index];
    barCount.textContent = `${session.index + 1}/${session.count}`;
    barTitle.textContent = stop.title;
    barOpen.setAttribute('aria-label', `Stop ${session.index + 1} of ${session.count}: ${stop.title}. Open the tour text.`);
    barBack.disabled = session.index === 0;
    barNext.disabled = session.index >= session.count - 1;
    bar.hidden = playerVisible;
    placeBar();
  }
  window.addEventListener('resize', placeBar);
  rt.bus.on('state:workspace', () => setTimeout(() => { refreshVisibility(); placeBar(); }, 0));

  function refreshVisibility() {
    const was = playerVisible;
    if (!playerEl || !playerEl.isConnected) playerVisible = false;
    else if (!observer) {
      const r = playerEl.getBoundingClientRect();
      playerVisible = r.width > 0 && r.height > 0 && r.bottom > 0 && r.top < window.innerHeight;
    }
    if (was !== playerVisible) updateBar();
  }
  function watchPlayer(el) {
    playerEl = el;
    observer?.disconnect();
    observer = null;
    if (el && typeof IntersectionObserver === 'function') {
      // the observer reports a frame or more later: measure once now, so the
      // floating bar does not flash while the player is already on screen
      const r = el.getBoundingClientRect();
      playerVisible = r.width > 0 && r.height > 24 && r.bottom > 0 && r.top < window.innerHeight;
      updateBar();
      observer = new IntersectionObserver((entries) => {
        const e = entries[entries.length - 1];
        playerVisible = e.isIntersecting && e.intersectionRect.height > 24;
        updateBar();
      }, { threshold: [0, 0.05] });
      observer.observe(el);
    } else {
      refreshVisibility();
    }
    if (!el) { playerVisible = false; updateBar(); }
  }

  // --------------------------------------------------------- keyboard
  document.addEventListener('keydown', (ev) => {
    if (!session.active || ev.defaultPrevented || ev.altKey || ev.ctrlKey || ev.metaKey || ev.shiftKey) return;
    if (!['ArrowLeft', 'ArrowRight', 'Escape'].includes(ev.key)) return;
    const t = ev.target instanceof Element ? ev.target : null;
    const inTour = !!t?.closest('.lrn-tour-player, .lrn-tourbar');
    const free = !t || t === document.body || t === document.documentElement;
    if (!inTour && !free) return;
    if (t?.closest('input, textarea, select, [contenteditable], [role="dialog"]')) return;
    if (ev.key !== 'Escape' && t?.closest('[data-lrn-roving]')) return;
    ev.preventDefault();
    pauseAuto();
    if (ev.key === 'ArrowLeft') api.step(-1, { focus: inTour && !t.closest('.lrn-tourbar') });
    else if (ev.key === 'ArrowRight') api.step(1, { focus: inTour && !t.closest('.lrn-tourbar') });
    else api.exit();
  });

  // ---------------------------------------------------- session events
  session.on((ev) => {
    if (ev.type === 'start') { auto.on = false; auto.paused = false; }
    if (ev.type === 'stop') {
      schedule();
      live.textContent = `Stop ${session.index + 1} of ${session.count}: ${session.tour.stops[session.index].title}`;
    }
    if (ev.type === 'exit') { clearTimer(); auto.on = false; auto.paused = false; live.textContent = 'Tour closed.'; }
    updateBar();
    notify(ev);
  });

  const api = {
    session,
    auto,
    on(fn) { listeners.add(fn); return () => listeners.delete(fn); },
    view,
    /** Start a tour by id at a 0-based stop; false when the id is unknown. */
    start(id, stop = 0, { open = true } = {}) {
      const tour = rt.tours.find((t) => t.id === id);
      if (!tour) return false;
      opener = document.activeElement instanceof HTMLElement ? document.activeElement : null;
      api.focusNext = true;
      // the player is about to be on screen: it states a scenario switch itself
      rt.playerOpening = open;
      let ok = false;
      try { ok = session.start(tour, stop); } finally { rt.playerOpening = false; }
      if (ok && open) rt.openWorkspace(WORKSPACES.tours);
      return ok;
    },
    step(delta, { focus = true } = {}) {
      api.focusNext = focus;
      return delta < 0 ? session.back() : session.next();
    },
    goTo(i, { focus = true } = {}) { api.focusNext = focus; return session.goTo(i); },
    restart() { api.focusNext = true; return session.restart(); },
    exit() {
      const ok = session.exit();
      if (ok && opener && opener.isConnected && !playerVisible) { try { opener.focus(); } catch (err) { /* gone */ } }
      opener = null;
      return ok;
    },
    setAuto,
    pauseAuto,
    resumeAuto() { if (auto.on && auto.paused) { auto.paused = false; schedule(); notify({ type: 'auto' }); } },
    watchPlayer,
    focusNext: false,
  };
  rt.tourCtl = api;
  rt.bus.on('learn:tour', (p) => { if (p?.id) api.start(p.id, p.stop ?? 0); });
  return api;
}

// ------------------------------------------------------------ workspace
/** Mount the Tours workspace into `el`. */
export function mountTours(el, rt) {
  const ctl = initTours(rt);
  const session = rt.session;
  const root = h('div', { class: 'lrn lrn-ws lrn-tours' });
  el.append(root);
  let lastTourId = null;

  // ------------------------------------------------------- catalogue
  function catalogue() {
    ctl.watchPlayer(null);
    const cards = rt.tours.map((tour) => {
      const rec = rt.progress.tour(tour.id);
      const seen = rec.seen.filter((i) => i < tour.stops.length).length;
      const n = tour.stops.length;
      const resumeAt = rec.done ? 0 : Math.min(rec.last, n - 1);
      const started = seen > 0;
      const scenarios = [...new Set(tourPlan(tour, rt.scenarioIds).map((p) => p.scenario).filter(Boolean))];
      const titleId = `lrn-tour-${tour.id}`;
      return h('li', { class: `lrn-tourcard${rec.done ? ' is-done' : ''}`, dataset: { tour: tour.id } },
        h('h3', { class: 'lrn-tourcard__title', id: titleId, text: tour.title }),
        h('p', { class: 'lrn-tourcard__sum', text: tour.summary }),
        h('div', { class: 'lrn-meta' },
          levelBadge(tour.level, TOUR_LEVELS[tour.level]),
          h('span', { class: 'lrn-meta__item' }, icon('clock'), `${tour.minutes} min`),
          h('span', { class: 'lrn-meta__item' }, icon('route'), `${n} stops`),
          h('span', { class: 'lrn-meta__item', title: scenarios.map((s) => rt.scenarioLabel(s)).join('\n') }, icon('swap'),
            `Scenario${scenarios.length > 1 ? 's' : ''} ${scenarios.map((s) => rt.scenarioShort(s)).join(', ')}`)),
        h('ul', { class: 'lrn-tags' }, (tour.courses || []).map((c) => h('li', { class: 'lrn-tag', text: COURSES[c] || c }))),
        h('div', { class: 'lrn-progress', role: 'img', 'aria-label': `${seen} of ${n} stops seen` },
          h('span', { class: 'lrn-progress__bar' }, h('span', { class: 'lrn-progress__fill', style: `width:${(100 * seen) / n}%` })),
          h('span', { class: 'lrn-progress__text', text: rec.done ? 'Completed' : started ? `${seen} of ${n} stops seen` : 'Not started' })),
        h('div', { class: 'lrn-actions' },
          button({
            icon: 'play', kind: 'primary', 'aria-describedby': titleId,
            label: rec.done ? 'Take it again' : started && resumeAt > 0 ? `Resume at stop ${resumeAt + 1}` : 'Start tour',
          }, () => ctl.start(tour.id, resumeAt)),
          started && resumeAt > 0 ? button({ icon: 'restart', label: 'From the start', 'aria-describedby': titleId }, () => ctl.start(tour.id, 0)) : null));
    });
    const done = rt.tours.filter((t) => rt.progress.tour(t.id).done).length;
    clear(root).append(
      h('header', { class: 'lrn-ws__head' },
        h('h2', { class: 'lrn-ws__title', text: 'Guided tours' }),
        h('p', { class: 'lrn-ws__lead', text: `${rt.tours.length} walks through the plant. Each stop moves the 3D view, highlights the equipment and explains it with the numbers of the simulation. ${done ? `${done} completed.` : ''}`.trim() })),
      h('ul', { class: 'lrn-tourlist' }, cards),
      h('p', { class: 'lrn-foot' }, 'In a tour: ', h('kbd', { text: '←' }), ' ', h('kbd', { text: '→' }), ' change stop, ', h('kbd', { text: 'Esc' }), ' leaves.'));
    if (lastTourId) {
      const card = root.querySelector(`[data-tour="${lastTourId}"] .lrn-btn--primary`);
      lastTourId = null;
      if (card && root.offsetParent !== null) { try { card.focus({ preventScroll: false }); } catch (err) { card.focus(); } }
    }
  }

  // ---------------------------------------------------------- player
  let els = null;
  // The player is as tall as the visible part of the panel it sits in
  // (--lrn-port): the stop scrolls inside the player and the navigation
  // stays at the bottom edge.
  let portObserver = null;
  let fitPort = null;
  function trackPort() {
    if (portObserver) { fitPort(); return; }
    if (typeof ResizeObserver !== 'function') return;
    let scroller = null;
    for (let p = root.parentElement; p; p = p.parentElement) {
      const oy = getComputedStyle(p).overflowY;
      if (oy === 'auto' || oy === 'scroll') { scroller = p; break; }
    }
    if (!scroller) return;
    const fit = () => {
      if (root.offsetParent === null) return;
      const above = root.getBoundingClientRect().top - scroller.getBoundingClientRect().top - scroller.clientTop + scroller.scrollTop;
      const port = Math.floor(scroller.clientHeight - above);
      root.classList.toggle('has-port', port > 0);
      if (port > 0) root.style.setProperty('--lrn-port', `${port}px`);
    };
    fitPort = fit;
    portObserver = new ResizeObserver(fit);
    portObserver.observe(scroller);
    fit();
  }
  function player() {
    const tour = session.tour;
    const n = tour.stops.length;
    const dots = h('ol', { class: 'lrn-steps', 'aria-label': 'Stops of this tour', dataset: { lrnRoving: '' } },
      tour.stops.map((s, i) => h('li', null, h('button', {
        type: 'button', class: 'lrn-step', dataset: { stop: String(i) },
        'aria-label': `Stop ${i + 1}: ${s.title}`, title: `${i + 1}. ${s.title}`,
        onclick: () => { ctl.pauseAuto(); ctl.goTo(i); },
      }))));
    roving(dots, '.lrn-step', { orientation: 'horizontal' });
    const autoBtn = button({ icon: 'play', label: 'Auto-play', small: true, class: 'lrn-auto', 'aria-pressed': 'false' }, () => {
      if (ctl.auto.on && !ctl.auto.paused) ctl.setAuto(false);
      else if (ctl.auto.on && ctl.auto.paused) ctl.resumeAuto();
      else ctl.setAuto(true);
    });
    const autoNote = h('span', { class: 'lrn-auto__note' });
    const autoBar = h('span', { class: 'lrn-auto__bar', 'aria-hidden': 'true' }, h('span', { class: 'lrn-auto__fill' }));
    const heading = h('h3', { class: 'lrn-stop__title' });
    const count = h('div', { class: 'lrn-stop__count' });
    const chips = h('div', { class: 'lrn-meta lrn-stop__chips' });
    const notice = h('div', { class: 'lrn-stop__notice' });
    const body = h('div', { class: 'lrn-stop__body' });
    const question = h('div', { class: 'lrn-stop__q' });
    const back = button({ icon: 'arrowLeft', label: 'Back' }, () => { ctl.pauseAuto(); ctl.step(-1); });
    const next = button({ iconAfter: 'arrowRight', label: 'Next', kind: 'primary' }, () => {
      ctl.pauseAuto();
      if (session.index >= session.count - 1) ctl.exit(); else ctl.step(1);
    });
    const stopsList = h('ol', { class: 'lrn-stoplist' }, tour.stops.map((s, i) => h('li', null, h('button', {
      type: 'button', class: 'lrn-stoplist__btn', dataset: { stop: String(i) },
      onclick: () => { ctl.pauseAuto(); ctl.goTo(i); },
    }, h('span', { class: 'lrn-stoplist__n', text: String(i + 1) }), h('span', { class: 'lrn-stoplist__t', text: s.title }),
    h('span', { class: 'lrn-stoplist__seen' })))));
    // The stop scrolls in `main`; the navigation below it is the last child of
    // the player: Back, the position and Next stay in view however long the stop is.
    const el2 = h('article', { class: 'lrn-tour-player', 'aria-label': `Tour: ${tour.title}` },
      h('div', { class: 'lrn-player__main' },
        h('div', { class: 'lrn-player__bar' },
          button({ icon: 'chevronLeft', label: 'All tours', small: true, kind: 'ghost' }, () => ctl.exit()),
          h('span', { class: 'lrn-auto__wrap' }, autoNote, autoBtn)),
        h('div', { class: 'lrn-eyebrow' }, icon('route'), h('span', { text: tour.title })),
        rt.has3D() ? null : h('p', { class: 'lrn-muted lrn-player__no3d', text: 'The 3D view is not available here, so this tour runs as a narrated walkthrough: the text, the numbers and the questions are all here.' }),
        dots,
        autoBar,
        h('div', { class: 'lrn-stop' }, heading, chips, notice, body, question),
        h('div', { class: 'lrn-actions lrn-actions--quiet' },
          button({ icon: 'restart', label: 'Restart', small: true, kind: 'ghost' }, () => { ctl.pauseAuto(); ctl.restart(); }),
          button({ icon: 'close', label: 'Leave the tour', small: true, kind: 'ghost' }, () => ctl.exit())),
        section(rt.progress, 'tour.stops', `All ${n} stops`, stopsList, { open: false })),
      h('footer', { class: 'lrn-tourfoot' },
        h('div', { class: 'lrn-nav', role: 'group', 'aria-label': 'Tour navigation' }, back, count, next),
        h('p', { class: 'lrn-tourfoot__keys' }, h('kbd', { text: '←' }), ' ', h('kbd', { text: '→' }), ' keys step through stops · ', h('kbd', { text: 'Esc' }), ' leaves')));
    // any interaction with the player other than the auto-play button pauses auto-play
    for (const type of ['pointerdown', 'wheel', 'touchstart']) {
      el2.addEventListener(type, (ev) => { if (!ev.target.closest?.('.lrn-auto')) ctl.pauseAuto(); }, { passive: true });
    }
    els = { el: el2, main: el2.firstChild, shown: -1, dots, autoBtn, autoNote, autoBar, heading, count, chips, notice, body, question, back, next, stopsList };
    clear(root).append(el2);
    root.classList.add('is-playing');
    trackPort();
    ctl.watchPlayer(el2);
  }

  function renderAuto() {
    if (!els) return;
    const { autoBtn, autoNote, autoBar } = els;
    const reduced = !!rt.state.reducedMotion;
    const a = ctl.auto;
    autoBtn.disabled = reduced || session.index >= session.count - 1;
    autoBtn.setAttribute('aria-pressed', String(a.on && !a.paused));
    const label = autoBtn.querySelector('.lrn-btn__label');
    const ico = autoBtn.querySelector('.lrn-ico');
    label.textContent = a.on && !a.paused ? 'Pause' : a.on ? 'Resume' : 'Auto-play';
    ico.replaceWith(icon(a.on && !a.paused ? 'pause' : 'play'));
    autoBtn.title = reduced ? 'Auto-play is off because your system asks for reduced motion.'
      : 'Move to the next stop automatically after a reading pause';
    autoNote.textContent = reduced ? 'Auto-play off (reduced motion)' : a.on && a.paused ? 'Paused' : '';
    autoBar.classList.toggle('is-running', a.on && !a.paused);
    const fill = autoBar.firstChild;
    fill.style.animation = 'none';
    if (a.on && !a.paused) {
      // restart the countdown stripe for this stop
      void fill.offsetWidth;
      fill.style.animation = `lrn-dwell ${a.dwell}ms linear forwards`;
    }
  }

  function renderStop({ focus = false, switched = null } = {}) {
    if (!els || !session.active) return;
    const tour = session.tour;
    const i = session.index;
    const n = session.count;
    const v = ctl.view();
    const stop = tour.stops[i];
    const rec = rt.progress.tour(tour.id);
    els.dots.querySelectorAll('.lrn-step').forEach((b, k) => {
      b.classList.toggle('is-current', k === i);
      b.classList.toggle('is-seen', rec.seen.includes(k));
      if (k === i) b.setAttribute('aria-current', 'step'); else b.removeAttribute('aria-current');
      b.setAttribute('tabindex', k === i ? '0' : '-1');
    });
    els.stopsList.querySelectorAll('.lrn-stoplist__btn').forEach((b, k) => {
      b.classList.toggle('is-current', k === i);
      if (k === i) b.setAttribute('aria-current', 'step'); else b.removeAttribute('aria-current');
      const mark = b.querySelector('.lrn-stoplist__seen');
      mark.replaceChildren(rec.seen.includes(k) && k !== i ? icon('check') : '');
    });
    // a new stop starts at its top, wherever the last one was scrolled to
    if (els.shown !== i) { els.shown = i; els.main.scrollTop = 0; }
    els.count.textContent = `Stop ${i + 1} of ${n}`;
    els.heading.replaceChildren(h('span', { class: 'lrn-visually-hidden', text: `Stop ${i + 1} of ${n}: ` }), stop.title);

    // what this stop set in the plant
    clear(els.chips);
    if (v.scenario) {
      els.chips.append(h('span', { class: 'lrn-meta__item', title: rt.scenarioLabel(v.scenario) }, icon('swap'), `Scenario ${rt.scenarioShort(v.scenario)}`));
    }
    if (stop.focus && rt.refExists(stop.focus)) {
      els.chips.append(rt.needs3D(h('button', {
        type: 'button', class: 'lrn-meta__item lrn-meta__btn', title: 'Show it in the 3D view again',
        onclick: () => { if (!rt.has3D()) return; ctl.pauseAuto(); if (!session.lookAgain()) rt.show(stop.focus); },
      }, icon('locate'), rt.refTitle(stop.focus))));
    }
    if (v.overlay && v.overlay !== 'none' && rt.has3D()) {
      els.chips.append(h('span', { class: 'lrn-meta__item' }, icon('eye'), `Overlay: ${v.overlay.replace(/_/g, ' ')}`));
    }

    // scenario notices: a switch made by the tour, or a mismatch made by the student
    clear(els.notice);
    const plantScenario = rt.state.scenario;
    if (v.scenario && plantScenario !== v.scenario) {
      els.notice.append(h('div', { class: 'lrn-note lrn-note--warn', role: 'note' }, icon('warn'),
        h('div', null, `The plant now shows scenario ${rt.scenarioShort(plantScenario)}, but this stop describes scenario ${rt.scenarioShort(v.scenario)}. `,
          button({ label: `Show scenario ${rt.scenarioShort(v.scenario)}`, small: true }, () => { session.reapply(); }))));
    } else if (switched) {
      const back = session.saved?.scenario;
      els.notice.append(h('div', { class: 'lrn-note', role: 'status' }, icon('swap'),
        h('div', null, h('strong', { text: `Scenario changed to ${rt.scenarioLabel(switched)}. ` }),
          back && back !== switched ? `The plant returns to scenario ${rt.scenarioShort(back)} when you leave the tour.` : '')));
    }

    clear(els.body);
    if (v.text) els.body.append(h('p', null, rt.rich(v.text)));
    else els.body.append(h('p', { class: 'lrn-muted', text: 'The numbers of this stop are not available in this scenario.' }));

    clear(els.question);
    if (v.question) {
      const answerId = `lrn-q-${tour.id}-${i}`;
      const answer = h('div', { class: 'lrn-q__answer', id: answerId, hidden: true }, h('p', null, rt.rich(v.question.answer)));
      const reveal = button({ icon: 'eye', label: 'Reveal the answer', small: true, 'aria-expanded': 'false', 'aria-controls': answerId }, () => {
        const open = answer.hidden;
        answer.hidden = !open;
        reveal.setAttribute('aria-expanded', String(open));
        reveal.querySelector('.lrn-btn__label').textContent = open ? 'Hide the answer' : 'Reveal the answer';
        // the answer opens below the button: bring it into the stop's scroll area
        if (open) scrollWithin(answer, { block: 'nearest' });
      });
      els.question.append(h('div', { class: 'lrn-q' },
        h('div', { class: 'lrn-q__label', text: 'Check yourself' }),
        h('p', { class: 'lrn-q__prompt' }, rt.rich(v.question.prompt)),
        h('p', { class: 'lrn-q__think', text: 'Decide on your answer first, then reveal.' }),
        reveal, answer));
    }

    els.back.disabled = i === 0;
    const last = i >= n - 1;
    els.next.querySelector('.lrn-btn__label').textContent = last ? 'Finish tour' : 'Next';
    const afterIco = els.next.querySelector('.lrn-ico');
    afterIco.replaceWith(icon(last ? 'check' : 'arrowRight'));
    renderAuto();
    // A tour started from elsewhere (a link, the Learn card, another
    // workspace) renders before its workspace is on screen: the heading then
    // takes focus when it is shown, so that the arrow keys work at once.
    if (focus) { focusWhenShown = true; takeFocus(); }
  }
  let focusWhenShown = false;
  /** Focus the stop heading once it can take focus (shown, and not in a collapsed, inert panel). */
  function takeFocus() {
    if (!focusWhenShown || !session.active || !els || root.offsetParent === null) return;
    focusHeading(els.heading, root);
    if (document.activeElement === els.heading) focusWhenShown = false;
  }
  // the shell opens its side panel just after showing the workspace
  rt.bus.on('ui:layout', () => { if (focusWhenShown) setTimeout(takeFocus, 0); });

  // --------------------------------------------------------- wiring
  ctl.on((ev) => {
    if (ev.type === 'start') { player(); return; }
    if (ev.type === 'stop') {
      if (!els || !els.el.isConnected) player();
      renderStop({ focus: ctl.focusNext, switched: ev.switched });
      ctl.focusNext = false;
      return;
    }
    if (ev.type === 'exit') { focusWhenShown = false; els = null; lastTourId = ev.id; root.classList.remove('is-playing'); catalogue(); return; }
    if (ev.type === 'auto') { renderAuto(); return; }
    if (ev.type === 'user-scenario') renderStop();
  });
  rt.bus.on('state:scenario', () => { if (session.active && !session.isApplying && els) renderStop(); });
  rt.progress.on((what) => { if (!session.active && (what.kind === 'reset' || what.kind === 'tour')) catalogue(); });

  rt.playerShown = () => root.offsetParent !== null;
  // mounted while a tour is running: it was started from elsewhere (a link, the
  // Learn card) and this workspace is shown for the first time
  if (session.active) { player(); renderStop({ focus: ctl.focusNext }); ctl.focusNext = false; } else catalogue();

  return {
    show() {
      if (!session.active) return;
      trackPort();
      ctl.watchPlayer(els?.el || null);
      takeFocus();
    },
    hide() {},
    open(id, stop) { return ctl.start(id, stop); },
  };
}
