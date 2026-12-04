// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Learning UI of the digital twin (README section 9, "Learning UI"):
//
//   createLearnCard(unitId, ctx, opts?) -> HTMLElement
//       The "how it works" card of one unit, for the inspector.
//   registerLearningWorkspaces(ctx)
//       Registers the Tours, Exercises and Glossary workspaces through
//       ctx.ui.registerWorkspace, starts hash routing (#tour-<id>,
//       #exercise-<id>, #glossary-<id>) and the floating tour bar.
//   learn
//       {startTour(id, stopIndex?), exitTour(), openExercise(id?),
//        openGlossary(id?), route(hash), progress, session}
//
// Bus events are listed at the top of ./learn/runtime.js. Pure logic (text
// rendering, glossary linking, answer checking, tour state machine, progress)
// lives in ./learn/text.js, ./learn/answers.js and ./learn/model.js and is
// tested in tests/learn.test.mjs.
import './learn.css';
import { getRuntime, WORKSPACES } from './learn/runtime.js';
import { createLearnCard as buildCard } from './learn/card.js';
import { initTours, mountTours } from './learn/tours.js';
import { mountExercises } from './learn/exercises.js';
import { mountGlossary } from './learn/glossary.js';

let registered = false;
let ctxRef = null;

/**
 * The Learn card of one unit, rendered for the active scenario.
 * @param {string} unitId  id of a record of `data.units`
 * @param {object} ctx     shared context of src/core/app.js
 * @param {{role?: boolean}} [opts]  `role: false` leaves out the "in this
 *   plant" box when the host already shows the unit's role
 * @returns {HTMLElement}
 */
export function createLearnCard(unitId, ctx, opts = {}) {
  ctxRef = ctxRef || ctx;
  const rt = getRuntime(ctx);
  initTours(rt);   // "start the tour at this stop" works before the Tours workspace is opened
  return buildCard(unitId, ctx, opts);
}

/**
 * Register the Tours, Exercises and Glossary workspaces. Call once, after
 * `ctx.ui` is attached.
 */
export function registerLearningWorkspaces(ctx) {
  ctxRef = ctx;
  const rt = getRuntime(ctx);
  if (registered) return learn;
  registered = true;
  const ui = ctx.ui;
  if (!ui || typeof ui.registerWorkspace !== 'function') throw new Error('registerLearningWorkspaces: ctx.ui.registerWorkspace is missing');
  initTours(rt);

  const mounts = { tours: mountTours, exercises: mountExercises, glossary: mountGlossary };
  const workspace = (key, title, order) => ui.registerWorkspace({
    id: WORKSPACES[key], title, icon: key, order,
    mount(el) { rt.views[key] = mounts[key](el, rt); },
    onShow() { rt.views[key]?.show?.(); },
    onHide() { rt.views[key]?.hide?.(); },
  });
  workspace('tours', 'Tours', 10);
  workspace('exercises', 'Exercises', 40);
  workspace('glossary', 'Glossary', 80);

  // deep links: #tour-<id>, #exercise-<id>, #glossary-<id> (other hashes are left alone)
  if (typeof window !== 'undefined') {
    window.addEventListener('hashchange', () => { rt.route(window.location.hash); });
    setTimeout(() => { try { rt.route(window.location.hash); } catch (err) { console.error('[learn] deep link failed', err); } }, 0);
  }
  return learn;
}

const rtOrNull = () => { try { return getRuntime(ctxRef); } catch (err) { return null; } };

/** Programmatic access to the learning UI (valid after one of the two functions above ran). */
export const learn = {
  /** Start a tour at a 0-based stop index; false when the id is unknown. */
  startTour(id, stopIndex = 0) { const rt = rtOrNull(); return rt ? rt.startTour(id, stopIndex) : false; },
  /** Leave the running tour and restore scenario, overlay, selection and highlight. */
  exitTour() { const rt = rtOrNull(); return rt?.tourCtl ? rt.tourCtl.exit() : false; },
  /** Open the Exercises workspace, at one exercise when `id` is given. */
  openExercise(id) { const rt = rtOrNull(); return rt ? rt.openExercise(id) : false; },
  /** Open the Glossary workspace, at one term when `id` is given. */
  openGlossary(id) { const rt = rtOrNull(); return rt ? rt.openGlossary(id) : false; },
  /** Handle a hash such as "#tour-corn-to-ethanol"; true when it was a learning link. */
  route(hash) { const rt = rtOrNull(); return rt ? rt.route(hash) : false; },
  get progress() { return rtOrNull()?.progress ?? null; },
  get session() { return rtOrNull()?.session ?? null; },
};

export default learn;
