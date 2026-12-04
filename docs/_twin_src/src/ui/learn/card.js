// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// The Learn card: what a unit is, how it works and what to look for,
// embedded by the inspector for the selected unit.
import { COURSES, getUnitInfo, noteApplies, unitNoteTexts } from '../../content/units.js';
import { relatedForUnit } from './text.js';
import { getRuntime } from './runtime.js';
import { h, icon, button, section, mathBlock, mathInline, symbolNodes } from './dom.js';

// Kinds whose 3D model has internals to reveal (trays, impeller, tube bundle,
// liquid level, ...). Mirrors the `b.internals(...)` calls of src/equipment.
const CUTAWAY_KINDS = new Set([
  'distillation_column', 'scrubber', 'fermentor', 'heat_exchanger', 'evaporator', 'jet_cooker',
  'cooling_tower', 'compressor', 'centrifuge', 'mixer', 'conveyor', 'drum_dryer', 'grain_handling',
  'hammer_mill', 'thermal_oxidizer', 'hopper', 'mix_tank', 'silo', 'storage_tank', 'tank',
  'fire_water_tank', 'process_water_center',
]);

/** True when the cutaway view shows something for this kind of equipment. */
export function kindHasInternals(kind) {
  return CUTAWAY_KINDS.has(kind);
}

function list(items, cls = 'lrn-list') {
  return h('ul', { class: cls }, items);
}

function equationBlock(eq) {
  const symbols = Object.entries(eq.symbols || {});
  return h('figure', { class: 'lrn-eq' },
    h('figcaption', { class: 'lrn-eq__label', text: eq.label }),
    mathBlock(eq.plain),
    symbols.length ? h('dl', { class: 'lrn-eq__legend' },
      symbols.map(([sym, meaning]) => h('div', { class: 'lrn-eq__sym' },
        h('dt', null, mathInline(sym)), h('dd', { text: meaning })))) : null,
    // symbols with a subscript (Q_c) inside the note are typeset like the equation
    eq.note ? h('p', { class: 'lrn-eq__note' }, symbolNodes(eq.note)) : null);
}

/** The authored idle text without a leading "Idle:", which the note's own heading already says. */
function idleText(text) {
  const rest = String(text).replace(/^\s*idle\s*[:.]\s*/i, '');
  return rest === text ? text : rest.charAt(0).toUpperCase() + rest.slice(1);
}

/**
 * Build the Learn card of one unit for the active scenario.
 * The card re-renders itself when the scenario changes while it is attached
 * to the page; a detached card stops listening.
 * @param {string} unitId   id of a record of `data.units`
 * @param {object} ctx      the shared context (src/core/app.js)
 * @param {{role?: boolean}} [opts]  `role: false` leaves out the "in this
 *   plant" box, for a host that already prints the unit's role above the card
 * @returns {HTMLElement}
 */
export function createLearnCard(unitId, ctx, opts = {}) {
  const rt = getRuntime(ctx);
  const root = h('section', { class: 'lrn lrn-card', 'aria-label': 'How it works' });
  const unit = rt.unit(unitId);
  if (!unit) {
    root.append(h('p', { class: 'lrn-muted', text: 'Select a piece of equipment to see how it works.' }));
    return root;
  }
  const { kind, info } = getUnitInfo(unit);
  const hasInternals = kindHasInternals(unit.kind);
  let cutBtn = null;

  function render() {
    const sc = rt.state.scenario;
    const raw = rt.raw;
    const active = !!rt.ctx.data.unitState(unit.id, sc)?.active;
    const p = (text, opts) => rt.para(text, { scenario: sc, ...opts });
    const frag = document.createDocumentFragment();

    // ---- essence: what it is here, and what it is in general
    frag.append(h('header', { class: 'lrn-card__head' },
      h('h3', { class: 'lrn-card__title', text: kind?.title || unit.name || unit.label })));
    if (info?.role && opts.role !== false) {
      frag.append(h('div', { class: 'lrn-role' },
        h('div', { class: 'lrn-role__label', text: `${unit.label} in this plant` }),
        h('p', null, rt.rich(info.role))));
    }
    if (!active) {
      frag.append(h('div', { class: 'lrn-note lrn-note--idle', role: 'note' },
        icon('info'),
        h('div', null,
          h('strong', { text: `Idle in scenario ${rt.scenarioShort(sc)}. ` }),
          rt.rich(idleText(rt.live(info?.inactive || 'No flow passes through this unit in this scenario, so it has no duty and no cost.', sc))))));
    }
    if (kind?.what) frag.append(h('p', { class: 'lrn-essence' }, rt.rich(kind.what)));

    // ---- unit notes with live numbers
    const notes = active
      ? unitNoteTexts(info).filter((n) => noteApplies(n, raw, sc)).map((n) => p(n.text, { tag: 'li' })).filter(Boolean)
      : [];
    if (notes.length) {
      frag.append(section(rt.progress, 'card.notes', `In scenario ${rt.scenarioShort(sc)}`, list(notes, 'lrn-list lrn-list--notes'), { open: true, count: notes.length }));
    }

    if (kind?.how) frag.append(section(rt.progress, 'card.how', 'How it operates', h('p', null, rt.rich(kind.how)), { open: true }));

    if (kind?.principles?.length) {
      frag.append(section(rt.progress, 'card.principles', 'Key principles',
        list(kind.principles.map((t) => h('li', null, rt.rich(t)))), { count: kind.principles.length }));
    }

    if (kind?.equations?.length) {
      frag.append(section(rt.progress, 'card.equations', 'Equations',
        kind.equations.map(equationBlock), { count: kind.equations.length }));
    }

    if (kind?.lookFor?.length || hasInternals) {
      cutBtn = hasInternals ? button({
        icon: 'cutaway', label: rt.state.cutaway ? 'Close the cutaway' : 'Open the cutaway', small: true,
        'aria-pressed': String(!!rt.state.cutaway), class: 'lrn-cut',
        title: 'Show or hide the internals of the selected unit in the 3D view',
      }, () => {
        if (rt.state.selection?.type !== 'unit' || rt.state.selection.id !== unit.id) {
          rt.setState({ selection: { type: 'unit', id: unit.id } });
        }
        rt.setState({ cutaway: !rt.state.cutaway });
      }) : null;
      frag.append(section(rt.progress, 'card.lookFor', 'Look for',
        [list((kind?.lookFor || []).map((t) => h('li', null, rt.rich(t))), 'lrn-list lrn-list--look'),
          cutBtn && h('div', { class: 'lrn-actions' }, cutBtn)],
        { open: true, count: kind?.lookFor?.length || null }));
    }

    if (kind?.model) {
      frag.append(section(rt.progress, 'card.model', 'What the model simplifies', h('p', null, rt.rich(kind.model))));
    }

    if (kind?.misconceptions?.length) {
      frag.append(section(rt.progress, 'card.misconceptions', 'Common misconceptions',
        list(kind.misconceptions.map((t) => h('li', null, rt.rich(t))), 'lrn-list lrn-list--warn'),
        { count: kind.misconceptions.length }));
    }

    // ---- practice: exercises and tours that involve this unit
    const related = relatedForUnit(unit, { tours: rt.tours, exercises: rt.exercises });
    const exItems = related.exercises.slice(0, 6).map(({ id, direct }) => {
      const ex = rt.exercises.find((e) => e.id === id);
      const status = rt.progress.status(id);
      return h('li', null, h('button', {
        type: 'button', class: 'lrn-link-row', onclick: () => rt.openExercise(id),
        title: direct ? 'Open this exercise' : 'Open this exercise (it uses a stream of this unit)',
      },
      icon(status === 'solved' ? 'check' : 'pencil', status === 'solved' ? 'lrn-ico--good' : ''),
      h('span', { class: 'lrn-link-row__text', text: ex.title }),
      status === 'solved' ? h('span', { class: 'lrn-visually-hidden', text: ' (solved)' }) : null,
      icon('chevronRight', 'lrn-link-row__go')));
    });
    const tourItems = related.tours.slice(0, 5).map(({ tour: tid, stop }) => {
      const tour = rt.tours.find((t) => t.id === tid);
      return h('li', null, h('button', {
        type: 'button', class: 'lrn-link-row', onclick: () => rt.startTour(tid, stop),
        title: `Start the tour at stop ${stop + 1}`,
      },
      icon('route'),
      h('span', { class: 'lrn-link-row__text' }, tour.title,
        h('span', { class: 'lrn-link-row__sub', text: `Stop ${stop + 1}: ${tour.stops[stop].title}` })),
      icon('chevronRight', 'lrn-link-row__go')));
    });
    if (exItems.length || tourItems.length) {
      frag.append(section(rt.progress, 'card.practice', 'Practice and tours', [
        exItems.length ? h('div', { class: 'lrn-subhead', text: 'Exercises' }) : null,
        exItems.length ? h('ul', { class: 'lrn-rows' }, exItems) : null,
        tourItems.length ? h('div', { class: 'lrn-subhead', text: 'Guided tours' }) : null,
        tourItems.length ? h('ul', { class: 'lrn-rows' }, tourItems) : null,
      ], { count: exItems.length + tourItems.length }));
    }

    // ---- glossary terms of this unit and its kind
    const termIds = new Set([...(rt.where.termsOfUnit.get(unit.id) || []), ...(rt.where.termsOfKind.get(unit.kind) || [])]);
    const terms = [...termIds].map((id) => rt.matcher.entry(id)).filter(Boolean)
      .sort((a, b) => a.term.localeCompare(b.term, 'en', { sensitivity: 'base' })).slice(0, 14);
    if (terms.length) {
      frag.append(section(rt.progress, 'card.terms', 'Glossary terms',
        h('ul', { class: 'lrn-chips' }, terms.map((g) => h('li', null,
          h('a', { class: 'lrn-chip lrn-term lrn-term--chip', href: `#glossary-${g.id}`, dataset: { term: g.id } }, symbolNodes(g.term))))),
        { count: terms.length }));
    }

    if (kind?.courses?.length) {
      frag.append(h('div', { class: 'lrn-courses' },
        h('span', { class: 'lrn-courses__label', text: 'Taught in' }),
        h('ul', { class: 'lrn-tags' }, kind.courses.map((c) => h('li', { class: 'lrn-tag', text: COURSES[c] || c })))));
    }
    root.replaceChildren(frag);
  }

  render();
  const offScenario = rt.bus.on('state:scenario', () => { if (root.isConnected) render(); else stop(); });
  const offCut = rt.bus.on('state:cutaway', (ev) => {
    if (!root.isConnected) { stop(); return; }
    if (cutBtn) {
      cutBtn.setAttribute('aria-pressed', String(!!ev.value));
      const label = cutBtn.querySelector('.lrn-btn__label');
      if (label) label.textContent = ev.value ? 'Close the cutaway' : 'Open the cutaway';
    }
  });
  function stop() { offScenario(); offCut(); }
  return root;
}
