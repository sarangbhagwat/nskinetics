// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// State logic of the learning UI. Pure: no DOM. The tour session talks to
// the application through a small `host` object, so it runs unchanged in
// node tests with a fake host.
//
//   createProgressStore(storage?)     attempts, hints, solved, tour progress
//   exerciseScenarios / pickScenario  which scenario an exercise is posed in
//   exerciseView(ex, data, sc)        everything the player shows, evaluated
//   tourPlan(tour, scenarioIds)       effective scenario and overlay per stop
//   createTourSession(host)           the tour state machine
//   stopDwellMs(stop)                 auto-play time of a stop
import { resolvePath, formatValue, fmt } from '../../content/placeholders.js';
import { renderLive, pathRef, exerciseRefs } from './text.js';

// ------------------------------------------------------------- progress
const STORAGE_KEY = 'nskinetics.twin.learn.v1';
const blank = () => ({ exercises: {}, tours: {}, sections: {} });

/**
 * Progress of the student. Kept in `storage` (localStorage) when it works,
 * in memory otherwise; every access is guarded.
 *   exercise record: {attempts, hints, solved, solvedIn: [scenario], last, lastScenario, revealed}
 *   tour record:     {seen: [stopIndex], done, last}
 */
export function createProgressStore(storage = null, key = STORAGE_KEY) {
  let mem = blank();
  let persistent = false;
  const listeners = new Set();
  try {
    if (storage) {
      const raw = storage.getItem(key);
      if (raw) {
        const parsed = JSON.parse(raw);
        if (parsed && typeof parsed === 'object') mem = { ...blank(), ...parsed };
      }
      storage.setItem(key, JSON.stringify(mem));
      persistent = true;
    }
  } catch (err) {
    persistent = false;
  }
  for (const k of Object.keys(blank())) if (!mem[k] || typeof mem[k] !== 'object') mem[k] = {};

  function save(what) {
    if (persistent) {
      try { storage.setItem(key, JSON.stringify(mem)); } catch (err) { persistent = false; }
    }
    for (const fn of [...listeners]) { try { fn(what); } catch (err) { /* a view failed; keep going */ } }
  }
  const exRec = (id) => ({ attempts: 0, hints: 0, solved: false, solvedIn: [], last: '', lastScenario: null, revealed: false, ...(mem.exercises[id] || {}) });
  const tourRec = (id) => ({ seen: [], done: false, last: 0, ...(mem.tours[id] || {}) });

  return {
    get persistent() { return persistent; },
    on(fn) { listeners.add(fn); return () => listeners.delete(fn); },
    exercise: exRec,
    /** 'new' | 'attempted' | 'solved' */
    status(id) {
      const r = exRec(id);
      if (r.solved) return 'solved';
      return r.attempts > 0 || r.hints > 0 || r.revealed ? 'attempted' : 'new';
    },
    recordAttempt(id, { correct, answer, scenario }) {
      const r = exRec(id);
      r.attempts += 1;
      r.last = String(answer ?? '');
      r.lastScenario = scenario ?? null;
      if (correct) {
        r.solved = true;
        if (scenario && !r.solvedIn.includes(scenario)) r.solvedIn = [...r.solvedIn, scenario];
      }
      mem.exercises[id] = r;
      save({ kind: 'exercise', id });
      return r;
    },
    recordHint(id, count) {
      const r = exRec(id);
      r.hints = Math.max(r.hints, count);
      mem.exercises[id] = r;
      save({ kind: 'exercise', id });
      return r;
    },
    recordReveal(id) {
      const r = exRec(id);
      r.revealed = true;
      mem.exercises[id] = r;
      save({ kind: 'exercise', id });
      return r;
    },
    tour: tourRec,
    recordStop(id, index, count) {
      const r = tourRec(id);
      if (!r.seen.includes(index)) r.seen = [...r.seen, index].sort((a, b) => a - b);
      r.last = index;
      if (count && r.seen.length >= count) r.done = true;
      mem.tours[id] = r;
      save({ kind: 'tour', id });
      return r;
    },
    /** Remembered open/closed state of a collapsible section. */
    section(name, fallback) {
      return typeof mem.sections[name] === 'boolean' ? mem.sections[name] : fallback;
    },
    setSection(name, open) {
      mem.sections[name] = !!open;
      save({ kind: 'section', id: name });
    },
    reset(what = 'all') {
      if (what === 'all' || what === 'exercises') mem.exercises = {};
      if (what === 'all' || what === 'tours') mem.tours = {};
      save({ kind: 'reset', id: what });
    },
    snapshot: () => JSON.parse(JSON.stringify(mem)),
  };
}

// ------------------------------------------------------------ exercises
/** Scenarios an exercise may be posed in, limited to those present in the data. */
export function exerciseScenarios(ex, scenarioIds) {
  const wanted = ex.scenario ? [ex.scenario] : (ex.scenarios || scenarioIds);
  return wanted.filter((s) => scenarioIds.includes(s));
}

/**
 * The scenario to pose an exercise in, given the active one:
 * {scenario, switched, forced}. `switched` is true when the plant has to
 * change scenario; `forced` when the exercise allows exactly one.
 * `scenario` is null when none of the exercise's scenarios is in the data.
 */
export function pickScenario(ex, scenarioIds, active) {
  const allowed = exerciseScenarios(ex, scenarioIds);
  if (!allowed.length) return { scenario: null, switched: false, forced: false, allowed };
  const scenario = allowed.includes(active) ? active : allowed[0];
  return { scenario, switched: scenario !== active, forced: allowed.length === 1, allowed };
}

const filtersOf = (spec) => String(spec || 'sig4').split('|').map((f) => f.trim()).filter(Boolean);

/** Display text of an answer value: four significant figures, true minus sign. */
export function answerText(value) {
  return Number.isFinite(value) ? fmt(value, 'sig4') : '';
}

/**
 * Everything the player shows for one exercise in one scenario, already
 * evaluated. Never throws: a failure is reported in `error` and the player
 * shows the exercise as unavailable for that scenario.
 */
export function exerciseView(ex, data, scenarioId) {
  const view = {
    id: ex.id, type: ex.type === 'choice' ? 'choice' : 'numeric', scenario: scenarioId,
    prompt: '', rows: [], given: [...(ex.given || [])], hints: [], error: null,
    refs: exerciseRefs(ex),
  };
  try {
    const live = (t) => renderLive(t, data, scenarioId).text;
    view.prompt = live(ex.prompt);
    if (!view.prompt) throw new Error('the prompt has values that are missing in this scenario');
    for (const d of ex.data || []) {
      const v = resolvePath(data, scenarioId, d.path);
      if (v === undefined) continue;   // a value that does not exist here is not shown
      view.rows.push({
        label: d.label, value: formatValue(v, filtersOf(d.filters), data), units: d.units || '',
        raw: v, ref: pathRef(d.path),
      });
    }
    view.hints = (ex.hints || []).map(live).filter(Boolean);
    if (view.type === 'choice') {
      view.choices = (ex.choices || []).map((c) => ({ id: c.id, text: live(c.text), feedback: live(c.feedback) }));
      view.correct = ex.answer?.choice;
      view.steps = [live(typeof ex.solution === 'string' ? ex.solution : '')].filter(Boolean);
    } else {
      const answer = ex.answer.compute(data, scenarioId);
      if (!Number.isFinite(answer)) throw new Error('the answer is not a finite number');
      const solved = ex.solve(data, scenarioId);
      view.answer = answer;
      view.units = ex.answer.units ?? '';
      view.tolerance = ex.answer.tolerance;
      view.steps = (solved.steps || []).filter((s) => typeof s === 'string' && s && !/NaN|undefined|Infinity/.test(s));
    }
  } catch (err) {
    view.error = err.message || String(err);
  }
  return view;
}

/** One line of the instructor's answer key. */
export function answerKeyRow(ex, data, scenarioIds, active) {
  const pick = pickScenario(ex, scenarioIds, active);
  const row = { id: ex.id, title: ex.title, course: ex.course, level: ex.level, type: ex.type === 'choice' ? 'choice' : 'numeric', scenario: pick.scenario, answer: '', units: '', tolerance: '', solution: '', error: null };
  if (!pick.scenario) { row.error = 'no scenario of this exercise is in the data'; return row; }
  const view = exerciseView(ex, data, pick.scenario);
  if (view.error) { row.error = view.error; return row; }
  if (view.type === 'choice') {
    const c = view.choices.find((x) => x.id === view.correct);
    row.answer = `(${view.correct}) ${c ? c.text : ''}`.trim();
  } else {
    row.answer = answerText(view.answer);
    row.units = view.units === '-' ? '' : view.units;
    row.tolerance = `±${Number((view.tolerance * 100).toPrecision(2))} %`;
  }
  row.solution = view.steps.join(' ');
  return row;
}

const cell = (s) => String(s ?? '').replace(/[\t\r\n]+/g, ' ').trim();

/** The answer key as tab-separated values (pastes into a spreadsheet). */
export function answerKeyTSV(rows, courseNames = {}) {
  const head = ['Exercise', 'Course', 'Level', 'Scenario', 'Answer', 'Units', 'Tolerance', 'Worked solution'];
  const lines = rows.map((r) => [r.title, courseNames[r.course] || r.course, r.level, r.scenario || '', r.error ? `(${r.error})` : r.answer, r.units, r.tolerance, r.solution].map(cell).join('\t'));
  return [head.join('\t'), ...lines].join('\n');
}

/** The answer key as a Markdown table. */
export function answerKeyMarkdown(rows, courseNames = {}) {
  const esc = (s) => cell(s).replace(/\|/g, '\\|');
  const head = ['Exercise', 'Course', 'Level', 'Scenario', 'Answer', 'Tolerance', 'Worked solution'];
  const lines = rows.map((r) => `| ${[r.title, courseNames[r.course] || r.course, r.level, r.scenario || '', r.error ? `(${r.error})` : `${r.answer}${r.units ? ` ${r.units}` : ''}`, r.tolerance, r.solution].map(esc).join(' | ')} |`);
  return [`| ${head.join(' | ')} |`, `| ${head.map(() => '---').join(' | ')} |`, ...lines].join('\n');
}

// ---------------------------------------------------------------- tours
/**
 * Effective scenario and overlay of every stop.
 * Scenario: the last `scenario` set by this or an earlier stop, else the
 * tour's (content rule: a switch stays for the following stops). Overlay:
 * the last `overlay` set by this or an earlier stop, else `null` (= the
 * overlay the student had). Scenarios missing from the data are reported
 * as `null` (the tour then stays in the current one).
 */
export function tourPlan(tour, scenarioIds = null) {
  const known = (s) => (!scenarioIds || scenarioIds.includes(s) ? s : null);
  let scenario = known(tour.scenario);
  let overlay = null;
  return tour.stops.map((stop) => {
    if (stop.scenario) scenario = known(stop.scenario);
    if (stop.overlay) overlay = stop.overlay;
    return { scenario, overlay };
  });
}

/** Narration, question and answer of one stop, rendered for its scenario. */
export function stopView(tour, index, data, scenarioIds = null, fallbackScenario = null) {
  const stop = tour.stops[index];
  const plan = tourPlan(tour, scenarioIds)[index];
  const scenario = plan.scenario ?? fallbackScenario;
  const text = renderLive(stop.text, data, scenario);
  const q = stop.question;
  const prompt = q ? renderLive(q.prompt, data, scenario).text : '';
  const answer = q ? renderLive(q.answer, data, scenario).text : '';
  return {
    title: stop.title, text: text.text, hidden: text.hidden, scenario, overlay: plan.overlay,
    question: prompt && answer ? { prompt, answer } : null,
  };
}

/** Auto-play dwell of a stop: reading time at about 200 words a minute, 8 to 45 s. */
export function stopDwellMs(view) {
  const words = `${view.text || ''} ${view.question?.prompt || ''}`.trim().split(/\s+/).filter(Boolean).length;
  const ms = 4000 + words * 300 + (view.question ? 4000 : 0);
  return Math.min(45000, Math.max(8000, ms));
}

/**
 * The tour state machine.
 *
 * host = {
 *   getState() -> {scenario, overlay, selection, reducedMotion},
 *   setState(patch), emit(type, payload), toast(message, kind?),
 *   scenarioIds: [id], scenarioLabel(id) -> text,
 *   onProgress?(tourId, index, count)
 * }
 *
 * start() remembers the student's scenario, overlay, selection and scene
 * highlight; every stop applies its actions (scenario, overlay, highlight,
 * selection, camera); exit() puts back what the tour changed. A change the
 * student makes during the tour (noted through `noteUserChange`) replaces
 * the remembered value, so exit never undoes the student's own choice.
 */
export function createTourSession(host) {
  let tour = null;
  let plan = [];
  let index = -1;
  let saved = null;
  let applying = false;
  let lastHighlight = { units: [], streams: [] };
  const listeners = new Set();
  const notify = (what) => { for (const fn of [...listeners]) { try { fn(what); } catch (err) { /* keep going */ } } };

  function apply(fn) {
    applying = true;
    try { fn(); } finally { applying = false; }
  }

  function enter(i, { announce = true } = {}) {
    const from = index;
    index = i;
    const stop = tour.stops[i];
    const step = plan[i];
    const st = host.getState();
    const actions = [];
    apply(() => {
      const patch = {};
      if (step.scenario && step.scenario !== st.scenario) {
        patch.scenario = step.scenario;
        actions.push({ type: 'scenario', value: step.scenario, previous: st.scenario });
      }
      // The overlay is set when the tour changes it (and at the first stop
      // shown), so an overlay the student picks meanwhile stays until then.
      if (from < 0 || plan[from].overlay !== step.overlay) {
        const overlay = step.overlay ?? saved.overlay;
        if (overlay !== undefined && overlay !== st.overlay) patch.overlay = overlay;
      }
      const focus = stop.focus;
      if (focus?.type && focus.id) patch.selection = { type: focus.type, id: focus.id };
      if (Object.keys(patch).length) host.setState(patch);
      host.emit('scene:highlight', {
        units: [...(stop.highlight?.units || [])],
        streams: [...(stop.highlight?.streams || [])],
      });
      const cam = stop.pose ? { type: 'pose', pose: stop.pose } : (focus ? { type: focus.type, id: focus.id } : null);
      if (cam) {
        if (st.reducedMotion) cam.duration = 0;
        host.emit('camera:focus', cam);
      }
    });
    const switched = actions.find((a) => a.type === 'scenario');
    if (switched && announce) {
      host.toast(`This stop shows scenario ${host.scenarioLabel(switched.value)}. Your scenario comes back when you leave the tour.`, 'info');
    }
    host.onProgress?.(tour.id, i, tour.stops.length);
    host.emit('learn:tour-stop', { id: tour.id, index: i, count: tour.stops.length, title: stop.title, scenario: step.scenario });
    notify({ type: 'stop', index: i, switched: switched ? switched.value : null });
  }

  const api = {
    get active() { return !!tour; },
    get tour() { return tour; },
    get index() { return index; },
    get count() { return tour ? tour.stops.length : 0; },
    get scenario() { return tour ? plan[index]?.scenario ?? null : null; },
    get saved() { return saved; },
    get isApplying() { return applying; },
    on(fn) { listeners.add(fn); return () => listeners.delete(fn); },

    start(nextTour, at = 0) {
      if (!nextTour || !nextTour.stops?.length) return false;
      if (tour) api.exit({ silent: true });
      const st = host.getState();
      saved = {
        scenario: st.scenario, overlay: st.overlay, selection: st.selection ?? null,
        highlight: { units: [...lastHighlight.units], streams: [...lastHighlight.streams] },
      };
      tour = nextTour;
      plan = tourPlan(tour, host.scenarioIds);
      const i = Math.min(Math.max(0, Number.isFinite(at) ? Math.trunc(at) : 0), tour.stops.length - 1);
      notify({ type: 'start' });
      enter(i);
      return true;
    },
    goTo(i) {
      if (!tour) return false;
      const j = Math.min(Math.max(0, i), tour.stops.length - 1);
      if (j === index) return false;
      enter(j);
      return true;
    },
    next() { return tour ? api.goTo(index + 1) : false; },
    back() { return tour ? api.goTo(index - 1) : false; },
    restart() {
      if (!tour) return false;
      enter(0);
      return true;
    },
    /** Re-apply the current stop (after the student changed the scenario away from it). */
    reapply() { if (tour) enter(index, { announce: false }); },

    exit({ silent = false } = {}) {
      if (!tour) return false;
      const ended = tour;
      const st = host.getState();
      const restoreScenario = saved.scenario !== st.scenario;
      apply(() => {
        host.setState({ scenario: saved.scenario, overlay: saved.overlay, selection: saved.selection });
        host.emit('scene:highlight', saved.highlight);
      });
      lastHighlight = saved.highlight;
      tour = null; plan = []; index = -1;
      const back = saved.scenario;
      saved = null;
      if (restoreScenario && !silent) host.toast(`Tour closed. The plant is back in scenario ${host.scenarioLabel(back)}.`, 'info');
      host.emit('learn:tour-end', { id: ended.id });
      notify({ type: 'exit', id: ended.id });
      return true;
    },

    /**
     * Tell the session about a state change or highlight it did not make.
     * During a tour it becomes the value restored on exit; outside a tour a
     * highlight is remembered as the student's.
     */
    noteUserChange(key, value) {
      if (applying) return;
      if (key === 'highlight') {
        const h = { units: [...(value?.units || [])], streams: [...(value?.streams || [])] };
        if (tour) saved.highlight = h; else lastHighlight = h;
        return;
      }
      if (!tour || !saved || !(key in saved)) return;
      saved[key] = value;
      if (key === 'scenario') notify({ type: 'user-scenario', value });
    },
  };
  return api;
}

// ------------------------------------------------------------ deep links
/**
 * Read a location hash of the learning UI:
 *   #tour-<id>          -> {kind: 'tour', id, stop: 0}
 *   #tour-<id>-<n>      -> {kind: 'tour', id, stop: n - 1}   (n-th stop, 1-based)
 *   #exercise-<id>      -> {kind: 'exercise', id}
 *   #glossary-<id>      -> {kind: 'glossary', id}
 * Returns null for any other hash, and for ids that do not exist.
 * `known` = {tours: [id], exercises: [id], glossary: [id]}.
 */
export function parseLearnHash(hash, known) {
  let name = String(hash || '').replace(/^#/, '');
  try { name = decodeURIComponent(name); } catch (err) { /* keep as typed */ }
  const m = /^(tour|exercise|glossary)-([A-Za-z0-9][A-Za-z0-9_-]*)$/.exec(name);
  if (!m) return null;
  const [, kind, id] = m;
  if (kind === 'glossary') return known.glossary.includes(id) ? { kind, id } : null;
  if (kind === 'exercise') return known.exercises.includes(id) ? { kind, id } : null;
  if (known.tours.includes(id)) return { kind, id, stop: 0 };
  const s = /^(.*)-(\d+)$/.exec(id);
  if (s && known.tours.includes(s[1]) && Number(s[2]) >= 1) return { kind, id: s[1], stop: Number(s[2]) - 1 };
  return null;
}
