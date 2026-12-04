// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// The Exercises workspace: catalogue with filters and progress, the player
// for numeric and multiple-choice exercises, and the instructor's answer key.
import { COURSES } from '../../content/units.js';
import { parseAnswer, checkAnswer, toleranceText } from './answers.js';
import {
  exerciseView, pickScenario, answerText, answerKeyRow, answerKeyTSV, answerKeyMarkdown,
} from './model.js';
import { h, append, icon, button, clear, roving, focusHeading, scrollWithin, copyText, levelBadge, LEVELS } from './dom.js';

const STATUS = {
  new: { label: 'Not started', icon: 'ring' },
  attempted: { label: 'Attempted', icon: 'half' },
  solved: { label: 'Solved', icon: 'check' },
};
const TYPES = { numeric: 'Calculation', choice: 'Multiple choice' };
const typeOf = (ex) => (ex.type === 'choice' ? 'choice' : 'numeric');
const unitsText = (u) => (u && u !== '-' ? u : '');

/** Mount the Exercises workspace into `el`. */
export function mountExercises(el, rt) {
  const root = h('div', { class: 'lrn lrn-ws lrn-exercises' });
  el.append(root);
  const filters = { course: '', level: '', type: '', status: '' };
  let current = null;      // the open exercise session, or null
  let applying = false;    // true while this module changes the scenario itself
  let confirmReset = false;
  let returnFocus = null;  // exercise id whose row gets the focus back in the catalogue
  let stale = false;       // the catalogue needs a re-render when it is shown again
  let shown = true;        // the workspace is the visible one
  let printSheet = null;   // builds the printable answer key, when it is on screen
  let printEl = null;      // its container under <body>

  const byId = (id) => rt.exercises.find((e) => e.id === id);
  const filtered = () => rt.exercises.filter((ex) => (!filters.course || ex.course === filters.course)
    && (!filters.level || String(ex.level) === filters.level)
    && (!filters.type || typeOf(ex) === filters.type)
    && (!filters.status || rt.progress.status(ex.id) === filters.status));
  const setScenario = (id) => { applying = true; try { rt.setState({ scenario: id }); } finally { applying = false; } };

  // ====================================================== catalogue
  function statusIcon(status) {
    return icon(STATUS[status].icon, `lrn-status lrn-status--${status}`);
  }

  function courseSummary() {
    const rows = Object.entries(COURSES).map(([id, name]) => {
      const all = rt.exercises.filter((e) => e.course === id);
      if (!all.length) return null;
      const solved = all.filter((e) => rt.progress.status(e.id) === 'solved').length;
      const on = filters.course === id;
      return h('li', null, h('button', {
        type: 'button', class: `lrn-course${on ? ' is-on' : ''}`, 'aria-pressed': String(on),
        title: on ? 'Show all courses' : `Show only ${name}`,
        onclick: () => { filters.course = on ? '' : id; catalogue({ focus: `.lrn-course[data-course="${id}"]` }); },
        dataset: { course: id },
      },
      h('span', { class: 'lrn-course__name', text: name }),
      h('span', { class: 'lrn-progress__bar', 'aria-hidden': 'true' }, h('span', { class: 'lrn-progress__fill', style: `width:${(100 * solved) / all.length}%` })),
      h('span', { class: 'lrn-course__n' }, `${solved}/${all.length}`, h('span', { class: 'lrn-visually-hidden', text: ' solved' }))));
    });
    return h('div', { class: 'lrn-courses-box' },
      h('div', { class: 'lrn-subhead', id: 'lrn-courses-h', text: 'Solved by course · select one to filter' }),
      h('ul', { class: 'lrn-courses-sum', 'aria-labelledby': 'lrn-courses-h' }, rows));
  }

  function select(label, key, options) {
    const id = `lrn-f-${key}`;
    return h('label', { class: 'lrn-field', for: id },
      h('span', { class: 'lrn-field__label', text: label }),
      h('select', {
        id, class: 'lrn-select',
        onchange: (ev) => { filters[key] = ev.target.value; catalogue({ focus: `#${id}` }); },
      }, options.map(([value, text]) => {
        const o = h('option', { value, text });
        if (filters[key] === value) o.selected = true;
        return o;
      })));
  }

  function catalogue({ focus = null } = {}) {
    current = null;
    printSheet = null;
    const list = filtered();
    const total = rt.exercises.length;
    const solved = rt.exercises.filter((e) => rt.progress.status(e.id) === 'solved').length;
    const attempted = rt.exercises.filter((e) => rt.progress.status(e.id) === 'attempted').length;
    const anyFilter = Object.values(filters).some(Boolean);

    const items = list.map((ex) => {
      const status = rt.progress.status(ex.id);
      return h('li', null, h('button', {
        type: 'button', class: 'lrn-exrow', dataset: { exercise: ex.id },
        onclick: () => openExercise(ex.id),
      },
      statusIcon(status),
      h('span', { class: 'lrn-exrow__main' },
        h('span', { class: 'lrn-exrow__title', text: ex.title }),
        h('span', { class: 'lrn-exrow__sub', text: `Level ${ex.level} · ${TYPES[typeOf(ex)]} · ${COURSES[ex.course] || ex.course}` }),
        h('span', { class: 'lrn-visually-hidden', text: ` ${STATUS[status].label}` })),
      icon('chevronRight', 'lrn-exrow__go')));
    });
    const listEl = h('ul', { class: 'lrn-exlist', 'aria-label': 'Exercises' }, items);
    roving(listEl, '.lrn-exrow');

    const instructor = h('label', { class: 'lrn-switch' },
      h('input', {
        type: 'checkbox', class: 'lrn-switch__input', role: 'switch', checked: rt.instructor || null,
        onchange: (ev) => { rt.instructor = ev.target.checked; catalogue({ focus: '.lrn-switch__input' }); },
      }),
      h('span', { class: 'lrn-switch__track', 'aria-hidden': 'true' }),
      h('span', { class: 'lrn-switch__text' }, h('strong', { text: 'Instructor view' }), ' shows every answer and solution'));

    clear(root).append(
      h('header', { class: 'lrn-ws__head' },
        h('h2', { class: 'lrn-ws__title', text: 'Exercises' }),
        h('p', { class: 'lrn-ws__lead', text: `${total} problems on the data of this plant. ${solved} solved${attempted ? `, ${attempted} in progress` : ''}.` })),
      courseSummary(),
      h('div', { class: 'lrn-filters', role: 'group', 'aria-label': 'Filter the exercises' },
        select('Level', 'level', [['', 'All'], ...Object.keys(LEVELS).map((k) => [k, `Level ${k}`])]),
        select('Type', 'type', [['', 'All'], ['numeric', 'Calculation'], ['choice', 'Choice']]),
        select('Status', 'status', [['', 'Any'], ...Object.entries(STATUS).map(([k, v]) => [k, v.label])])),
      h('div', { class: 'lrn-listhead' },
        h('span', { class: 'lrn-listhead__n', role: 'status', text: anyFilter ? `${list.length} of ${total} exercises` : `${total} exercises` }),
        anyFilter ? button({ label: 'Clear filters', small: true, kind: 'ghost', icon: 'close' }, () => {
          for (const k of Object.keys(filters)) filters[k] = '';
          catalogue({ focus: '#lrn-f-level' });
        }) : null),
      rt.instructor ? answerKey(list) : (list.length ? listEl : h('p', { class: 'lrn-empty', text: 'No exercise matches these filters.' })),
      h('footer', { class: 'lrn-ws__foot' },
        instructor,
        confirmReset
          ? h('div', { class: 'lrn-confirm', role: 'group', 'aria-label': 'Reset progress' },
            h('p', { text: `Erase your attempts, hints and solved marks for all ${total} exercises? This cannot be undone.` }),
            h('div', { class: 'lrn-actions' },
              button({ label: 'Erase progress', kind: 'danger', small: true, class: 'lrn-reset-yes' }, () => {
                confirmReset = false;
                rt.progress.reset('exercises');
                rt.toast('Exercise progress erased.', 'info');
                catalogue({ focus: '.lrn-reset' });
              }),
              button({ label: 'Keep it', small: true }, () => { confirmReset = false; catalogue({ focus: '.lrn-reset' }); })))
          : button({ label: 'Reset progress', icon: 'restart', small: true, kind: 'ghost', class: 'lrn-reset', disabled: solved + attempted === 0 || null }, () => {
            confirmReset = true;
            catalogue({ focus: '.lrn-reset-yes' });
          }),
        h('p', { class: 'lrn-foot', text: rt.progress.persistent ? 'Progress is kept in this browser only.' : 'Progress lasts until you close this page (browser storage is not available).' })));

    const target = focus ? root.querySelector(focus)
      : returnFocus ? root.querySelector(`.lrn-exrow[data-exercise="${returnFocus}"]`) : null;
    returnFocus = null;
    if (target && root.offsetParent !== null) { try { target.focus(); } catch (err) { /* not focusable */ } }
    syncPrint();
  }

  // ==================================================== answer key
  function answerKey(list) {
    const active = rt.state.scenario;
    const rows = list.map((ex) => answerKeyRow(ex, rt.raw, rt.scenarioIds, active));
    const status = h('span', { class: 'lrn-key__status', role: 'status' });
    const manual = h('textarea', { class: 'lrn-key__manual', readonly: true, hidden: true, rows: '6', 'aria-label': 'Answer key text. Select all and copy.' });
    const copy = async (text, what) => {
      // manual: false, because the key has its own text box to copy from, in place
      const ok = await copyText(text, { manual: false });
      if (ok) { status.textContent = `${what} copied.`; manual.hidden = true; } else {
        status.textContent = 'Copying is blocked here. Select the text below and copy it.';
        manual.hidden = false; manual.value = text; manual.focus(); manual.select();
      }
    };
    const table = (wide) => h('table', { class: `lrn-key__table${wide ? ' lrn-key__table--wide' : ''}` },
      h('thead', null, h('tr', null,
        h('th', { scope: 'col', text: 'Exercise' }),
        wide ? h('th', { scope: 'col', text: 'Course · level' }) : null,
        h('th', { scope: 'col', text: 'Answer' }),
        wide ? h('th', { scope: 'col', text: 'Worked solution' }) : null)),
      h('tbody', null, rows.map((r) => h('tr', null,
        h('th', { scope: 'row' },
          h('span', { class: 'lrn-key__title', text: r.title }),
          wide ? null : h('span', { class: 'lrn-key__sub', text: `${COURSES[r.course] || r.course} · level ${r.level}` }),
          wide ? null : h('details', { class: 'lrn-key__sol' }, h('summary', { text: 'Worked solution' }), h('p', { text: r.error ? `Not available: ${r.error}.` : r.solution })),
          wide ? null : h('span', { class: 'lrn-key__links' },
            button({ label: 'Open', small: true, kind: 'ghost', icon: 'open' }, () => openExercise(r.id)),
            button({ label: 'Copy link', small: true, kind: 'ghost', icon: 'link' }, () => copy(rt.linkTo(`exercise-${r.id}`), 'Link')))),
        wide ? h('td', { text: `${COURSES[r.course] || r.course} · ${r.level}` }) : null,
        h('td', { class: 'lrn-key__ans' },
          r.error ? h('span', { class: 'lrn-muted', text: 'not available' })
            : [h('span', { class: `lrn-key__val${r.type === 'choice' ? ' lrn-key__val--text' : ''}`, text: `${r.answer}${r.units ? ` ${r.units}` : ''}` }),
              r.tolerance ? h('span', { class: 'lrn-key__tol', text: r.tolerance }) : null],
          r.scenario && r.scenario !== active ? h('span', { class: 'lrn-key__sc', text: `in scenario ${rt.scenarioShort(r.scenario)}` }) : null),
        wide ? h('td', { class: 'lrn-key__soltext', text: r.error ? '' : r.solution }) : null))));
    printSheet = rows.length ? () => [
      h('h1', { class: 'lrn-print__title', text: `Answer key · scenario ${rt.scenarioLabel(active)}` }),
      table(true),
    ] : null;
    const openWide = rt.ctx.ui && typeof rt.ctx.ui.openDialog === 'function'
      ? button({ label: 'Open as full table', small: true, icon: 'open' }, () => {
        rt.ctx.ui.openDialog({
          title: `Answer key · scenario ${rt.scenarioLabel(active)}`,
          body: h('div', { class: 'lrn lrn-key lrn-key--dialog' }, table(true)), wide: true,
        });
      }) : null;
    return h('section', { class: 'lrn-key', 'aria-label': 'Answer key' },
      h('div', { class: 'lrn-note lrn-note--instructor', role: 'note' }, icon('eye'),
        h('div', null, h('strong', { text: 'Instructor view. ' }),
          `Answers for scenario ${rt.scenarioLabel(active)}. An exercise that is tied to another scenario is answered in its own. Printing the page while this view is open prints the full table.`)),
      h('div', { class: 'lrn-actions' },
        button({ label: 'Copy as TSV', small: true, icon: 'copy' }, () => copy(answerKeyTSV(rows, COURSES), 'Table (TSV)')),
        button({ label: 'Copy as Markdown', small: true, icon: 'copy' }, () => copy(answerKeyMarkdown(rows, COURSES), 'Table (Markdown)')),
        openWide),
      status, manual,
      rows.length ? table(false) : h('p', { class: 'lrn-empty', text: 'No exercise matches these filters.' }));
  }

  // ========================================================= player
  function openExercise(id) {
    const ex = byId(id);
    if (!ex) return false;
    if (current) closeExercise({ render: false });
    const pick = pickScenario(ex, rt.scenarioIds, rt.state.scenario);
    current = {
      ex, scenario: pick.scenario, allowed: pick.allowed, forced: pick.forced,
      restoreTo: null, notice: null, highlighted: false,
      hints: 0, feedback: null, solution: false, confirm: false, input: '', chosen: null, wrong: new Set(),
    };
    if (pick.scenario && pick.switched) {
      current.restoreTo = rt.state.scenario;
      current.notice = { kind: 'switched', from: rt.state.scenario };
      setScenario(pick.scenario);
      rt.toast(`This exercise uses scenario ${rt.scenarioLabel(pick.scenario)}. Your scenario comes back when you close it.`, 'info');
    }
    const rec = rt.progress.exercise(id);
    current.hints = 0;
    current.input = rec.lastScenario === current.scenario ? rec.last : '';
    renderExercise({ focus: true });
    return true;
  }

  function closeExercise({ render = true } = {}) {
    if (!current) return;
    const c = current;
    current = null;
    if (c.highlighted) rt.bus.emit('scene:highlight', { units: [], streams: [] });
    if (c.restoreTo && rt.state.scenario === c.scenario && c.restoreTo !== c.scenario) {
      setScenario(c.restoreTo);
      rt.toast(`The plant is back in scenario ${rt.scenarioLabel(c.restoreTo)}.`, 'info');
    }
    returnFocus = c.ex.id;
    if (render) catalogue();
  }

  function resetAttemptState() {
    Object.assign(current, { feedback: null, solution: false, confirm: false, input: '', chosen: null, wrong: new Set(), hints: 0 });
  }

  function chooseScenario(id) {
    if (!current || id === current.scenario) return;
    current.scenario = id;
    current.restoreTo = null;
    current.notice = { kind: 'chosen' };
    resetAttemptState();
    setScenario(id);
    renderExercise({ focus: false, focusSel: `.lrn-scn[data-scenario="${id}"]` });
  }

  function showWhere() {
    if (!rt.has3D()) return;
    const c = current;
    const refs = c.view.refs.filter((r) => rt.refExists(r));
    const first = c.ex.focus && rt.unit(c.ex.focus) ? { type: 'unit', id: c.ex.focus } : refs[0];
    rt.bus.emit('scene:highlight', {
      units: refs.filter((r) => r.type === 'unit').map((r) => r.id),
      streams: refs.filter((r) => r.type === 'stream').map((r) => r.id),
    });
    c.highlighted = true;
    if (first) rt.show(first);
  }

  function feedbackBox(fb) {
    if (!fb) return null;
    const kind = fb.verdict === 'correct' ? 'good' : ['close', 'units', 'sign', 'offset'].includes(fb.verdict) ? 'warn' : fb.verdict === 'invalid' ? 'info' : 'bad';
    const ico = kind === 'good' ? 'check' : kind === 'warn' ? 'warn' : kind === 'info' ? 'info' : 'cross';
    return h('div', { class: `lrn-fb lrn-fb--${kind}` }, icon(ico), h('div', null, fb.title ? h('strong', { text: `${fb.title} ` }) : null, fb.message));
  }

  function renderExercise({ focus = false, focusSel = null, announce = false } = {}) {
    const c = current;
    const { ex } = c;
    const type = typeOf(ex);
    syncPrint();
    const list = filtered();
    const pos = list.findIndex((e) => e.id === ex.id);
    const rec = rt.progress.exercise(ex.id);
    const status = rt.progress.status(ex.id);
    const view = c.scenario ? exerciseView(ex, rt.raw, c.scenario) : { error: 'none of its scenarios is in the data', rows: [], given: [], hints: [], refs: [] };
    c.view = view;
    const sc = c.scenario;
    const frag = [];

    frag.push(h('div', { class: 'lrn-player__bar' },
      button({ icon: 'chevronLeft', label: 'All exercises', small: true, kind: 'ghost', class: 'lrn-back' }, () => closeExercise()),
      h('span', { class: `lrn-statuschip lrn-statuschip--${status}` }, statusIcon(status), STATUS[status].label)));
    frag.push(h('div', { class: 'lrn-eyebrow' }, icon('pencil'),
      h('span', { text: `${COURSES[ex.course] || ex.course} · ${TYPES[type]}` })));
    const heading = h('h3', { class: 'lrn-ex__title', text: ex.title });
    frag.push(heading);
    frag.push(h('div', { class: 'lrn-meta' }, levelBadge(ex.level)));

    // ---- scenario: fixed, or a choice
    if (sc) {
      if (c.allowed.length > 1) {
        frag.push(h('div', { class: 'lrn-scns', role: 'group', 'aria-label': 'Scenario of this exercise' },
          h('span', { class: 'lrn-scns__label', text: 'Scenario' }),
          c.allowed.map((id) => h('button', {
            type: 'button', class: `lrn-scn${id === sc ? ' is-on' : ''}`, 'aria-pressed': String(id === sc),
            title: rt.scenarioLabel(id), dataset: { scenario: id }, onclick: () => chooseScenario(id),
          }, rt.scenarioShort(id), rec.solvedIn.includes(id) ? icon('check', 'lrn-ico--good') : null,
          rec.solvedIn.includes(id) ? h('span', { class: 'lrn-visually-hidden', text: ' (solved)' }) : null))));
      } else {
        frag.push(h('div', { class: 'lrn-meta' }, h('span', { class: 'lrn-meta__item', title: rt.scenarioLabel(sc) }, icon('swap'), `Uses scenario ${rt.scenarioLabel(sc)}`)));
      }
    }
    if (sc && rt.state.scenario !== sc) {
      frag.push(h('div', { class: 'lrn-note lrn-note--warn', role: 'note' }, icon('warn'),
        h('div', null, `The plant now shows scenario ${rt.scenarioShort(rt.state.scenario)}; the numbers below are for scenario ${rt.scenarioShort(sc)}. `,
          button({ label: `Show scenario ${rt.scenarioShort(sc)}`, small: true }, () => { setScenario(sc); renderExercise(); }))));
    } else if (c.notice?.kind === 'switched') {
      frag.push(h('div', { class: 'lrn-note', role: 'note' }, icon('swap'),
        h('div', null, h('strong', { text: `Scenario changed to ${rt.scenarioLabel(sc)}. ` }),
          `The plant returns to scenario ${rt.scenarioShort(c.notice.from)} when you close this exercise.`)));
    } else if (c.notice?.kind === 'chosen' || c.notice?.kind === 'followed') {
      frag.push(h('div', { class: 'lrn-note', role: 'note' }, icon('swap'),
        h('div', null, `Numbers updated for scenario ${rt.scenarioLabel(sc)}. The answer changes with the scenario.`)));
    }

    if (view.error) {
      frag.push(h('div', { class: 'lrn-note lrn-note--warn', role: 'note' }, icon('warn'),
        h('div', null, `This exercise cannot be posed here: ${view.error}.`)));
      finish();
      return;
    }

    // ---- prompt, data, constants
    frag.push(h('p', { class: 'lrn-ex__prompt' }, rt.rich(view.prompt)));
    if (view.rows.length) {
      frag.push(h('table', { class: 'lrn-data' },
        h('caption', { text: `Data from the simulation (scenario ${rt.scenarioShort(sc)})` }),
        h('tbody', null, view.rows.map((row) => {
          const ok = rt.refExists(row.ref);
          return h('tr', null,
            h('th', { scope: 'row' }, ok
              ? h('button', {
                type: 'button', class: 'lrn-data__ref', title: rt.showTitle(rt.refTitle(row.ref)),
                onclick: () => rt.show(row.ref),
              }, icon('locate'), h('span', { text: row.label }))
              : h('span', { text: row.label })),
            h('td', null, h('span', { class: 'lrn-num', text: row.value }), row.units ? h('span', { class: 'lrn-unit', text: ` ${row.units}` }) : null));
        }))));
    }
    if (view.given.length) {
      frag.push(h('div', { class: 'lrn-given' },
        h('div', { class: 'lrn-subhead', text: 'Constants you may use' }),
        h('ul', { class: 'lrn-list' }, view.given.map((g) => h('li', null, rt.rich(g, { link: false }))))));
    }
    if (view.refs.some((r) => rt.refExists(r))) {
      frag.push(h('div', { class: 'lrn-actions' },
        rt.needs3D(button({ icon: 'locate', label: 'Show me where', small: true, class: 'lrn-where', title: 'Highlight the equipment and streams of this exercise in the 3D view' }, showWhere))));
    }

    // ---- answer
    const live = h('div', { class: 'lrn-fbwrap', role: 'status', 'aria-live': 'polite', 'aria-atomic': 'true' }, feedbackBox(c.feedback));
    if (type === 'numeric') {
      const units = unitsText(view.units);
      const input = h('input', {
        id: 'lrn-answer', class: 'lrn-input', type: 'text', inputmode: 'decimal', autocomplete: 'off', spellcheck: 'false',
        'aria-describedby': 'lrn-answer-help', value: c.input || null, placeholder: 'Your answer',
        oninput: (ev) => { c.input = ev.target.value; },
      });
      frag.push(h('form', {
        class: 'lrn-answer', novalidate: true,
        onsubmit: (ev) => { ev.preventDefault(); c.input = input.value; checkNumeric(); },
      },
      h('label', { class: 'lrn-answer__label', for: 'lrn-answer', text: units ? `Your answer, in ${units}` : 'Your answer (a number without units)' }),
      h('div', { class: 'lrn-answer__row' },
        h('div', { class: 'lrn-inputwrap' }, input, units ? h('span', { class: 'lrn-inputwrap__unit', 'aria-hidden': 'true', text: units }) : null),
        button({ label: 'Check', kind: 'primary', type: 'submit', class: 'lrn-check' })),
      h('p', { class: 'lrn-help', id: 'lrn-answer-help', text: `Accepted within ${toleranceText(view.tolerance, view.answer, view.units)}. Decimal point or comma; 1.2e3 and 1.2×10^3 both work.` })));
    } else {
      const name = `lrn-choice-${ex.id}`;
      frag.push(h('form', {
        class: 'lrn-answer', novalidate: true,
        onsubmit: (ev) => { ev.preventDefault(); checkChoice(); },
      },
      h('fieldset', { class: 'lrn-choices' },
        h('legend', { class: 'lrn-answer__label', text: 'Choose one answer' }),
        view.choices.map((ch) => {
          const id = `${name}-${ch.id}`;
          const state = c.wrong.has(ch.id) ? 'wrong' : (rec.solvedIn.includes(sc) || c.feedback?.verdict === 'correct') && ch.id === view.correct && c.chosen === ch.id ? 'right' : '';
          return h('div', { class: `lrn-choice${state ? ` is-${state}` : ''}` },
            h('input', {
              type: 'radio', name, id, value: ch.id, checked: c.chosen === ch.id || null, class: 'lrn-choice__input',
              onchange: () => { c.chosen = ch.id; },
            }),
            h('label', { for: id, class: 'lrn-choice__label' },
              h('span', { class: 'lrn-choice__key', text: `${ch.id})` }), h('span', null, rt.rich(ch.text))),
            state ? h('div', { class: `lrn-choice__fb lrn-choice__fb--${state}` }, icon(state === 'right' ? 'check' : 'cross'), h('span', null, rt.rich(ch.feedback))) : null);
        })),
      h('div', { class: 'lrn-answer__row' }, button({ label: 'Check', kind: 'primary', type: 'submit', class: 'lrn-check' }))));
    }
    frag.push(live);

    // ---- hints
    const shown = Math.min(c.hints, view.hints.length);
    if (view.hints.length) {
      frag.push(h('div', { class: 'lrn-hints' },
        shown ? h('ol', { class: 'lrn-hintlist', 'aria-label': 'Hints', 'aria-live': 'polite' }, view.hints.slice(0, shown).map((t) => h('li', null, icon('hint'), h('span', null, rt.rich(t))))) : null,
        shown < view.hints.length
          ? button({ icon: 'hint', label: shown ? `Next hint (${shown + 1} of ${view.hints.length})` : `Show a hint (${view.hints.length} available)`, small: true, class: 'lrn-hintbtn' }, () => {
            c.hints = shown + 1;
            rt.progress.recordHint(ex.id, c.hints);
            renderExercise({ focusSel: '.lrn-hintbtn, .lrn-solbtn' });
          })
          : h('p', { class: 'lrn-help', text: 'No more hints.' })));
    }

    // ---- worked solution (after an attempt, or after giving up on purpose)
    const tried = rec.attempts > 0 || rec.solved || rec.revealed;
    if (c.solution || rt.instructor) {
      frag.push(solutionBox(view, sc, rt.instructor && !c.solution));
    } else if (c.confirm) {
      frag.push(h('div', { class: 'lrn-confirm', role: 'group', 'aria-label': 'Show the solution' },
        h('p', { text: 'You have not tried an answer yet. Working it out first is what makes it stick. See the solution anyway?' }),
        h('div', { class: 'lrn-actions' },
          button({ label: 'Show the solution', small: true, class: 'lrn-giveup' }, () => revealSolution()),
          button({ label: 'Keep trying', small: true, kind: 'primary', class: 'lrn-keep' }, () => { c.confirm = false; renderExercise({ focusSel: '#lrn-answer, .lrn-choice__input' }); }))));
    } else {
      frag.push(h('div', { class: 'lrn-actions' },
        button({ icon: 'eye', label: 'Show worked solution', small: true, class: 'lrn-solbtn' }, () => {
          if (tried) revealSolution(); else { c.confirm = true; renderExercise({ focusSel: '.lrn-keep' }); }
        })));
    }

    // ---- other scenarios to try
    if (rec.solvedIn.includes(sc) && c.allowed.length > 1) {
      const others = c.allowed.filter((id) => id !== sc);
      frag.push(h('div', { class: 'lrn-tryother' },
        h('span', { text: 'The answer changes with the scenario. Try it for ' }),
        others.map((id, k) => [k ? ', ' : '', h('button', { type: 'button', class: 'lrn-inline-btn', onclick: () => chooseScenario(id), text: `scenario ${rt.scenarioShort(id)}` })]), '.'));
    }
    finish();

    function finish() {
      frag.push(h('nav', { class: 'lrn-nav', 'aria-label': 'Other exercises' },
        button({ icon: 'arrowLeft', label: 'Previous', disabled: pos <= 0 || null }, () => openExercise(list[pos - 1].id)),
        h('span', { class: 'lrn-nav__pos', text: pos >= 0 ? `${pos + 1} of ${list.length}` : '' }),
        button({ iconAfter: 'arrowRight', label: 'Next', disabled: pos < 0 || pos >= list.length - 1 || null }, () => openExercise(list[pos + 1].id))));
      clear(root).append(h('article', { class: 'lrn-ex', dataset: { exercise: ex.id }, 'aria-labelledby': 'lrn-ex-h' }, frag));
      heading.id = 'lrn-ex-h';
      if (root.offsetParent === null) return;
      if (focus) focusHeading(heading, root);
      else if (focusSel) { const t = root.querySelector(focusSel); if (t) { try { t.focus({ preventScroll: false }); } catch (err) { t.focus(); } } }
      if (announce) {
        // re-insert so a screen reader announces the new feedback
        const box = live.firstChild;
        if (box) { live.textContent = ''; setTimeout(() => { if (live.isConnected) live.append(box); }, 30); }
      }
    }
  }

  function solutionBox(view, sc, instructorOnly) {
    const type = view.type;
    const units = unitsText(view.units);
    return h('section', { class: `lrn-sol${instructorOnly ? ' lrn-sol--instructor' : ''}`, 'aria-label': 'Worked solution' },
      h('div', { class: 'lrn-sol__head' }, icon(instructorOnly ? 'eye' : 'book'),
        h('span', { text: instructorOnly ? 'Instructor view: answer and solution' : `Worked solution, scenario ${rt.scenarioShort(sc)}` })),
      type === 'numeric'
        ? h('ol', { class: 'lrn-sol__steps' }, view.steps.map((s) => h('li', null, rt.rich(s))))
        : view.steps.map((s) => h('p', null, rt.rich(s))),
      type === 'numeric'
        ? h('p', { class: 'lrn-sol__answer' }, 'Answer: ', h('strong', { class: 'lrn-num', text: `${answerText(view.answer)}${units ? ` ${units}` : ''}` }),
          h('span', { class: 'lrn-muted', text: ` (accepted within ${toleranceText(view.tolerance, view.answer, view.units)})` }))
        : h('p', { class: 'lrn-sol__answer' }, 'Answer: ', h('strong', { text: `${view.correct})` }), ' ', view.choices.find((x) => x.id === view.correct)?.text || ''));
  }

  function revealSolution() {
    const c = current;
    c.solution = true;
    c.confirm = false;
    rt.progress.recordReveal(c.ex.id);
    renderExercise({ focusSel: '.lrn-sol' });
    const box = root.querySelector('.lrn-sol');
    if (box) { box.setAttribute('tabindex', '-1'); try { box.focus({ preventScroll: true }); } catch (err) { box.focus(); } scrollWithin(box, { block: 'nearest' }); }
  }

  function checkNumeric() {
    const c = current;
    const { view } = c;
    const parsed = parseAnswer(c.input);
    if (!parsed.ok) {
      const message = parsed.error === 'empty' ? 'Type your answer first.'
        : parsed.error === 'expression' ? 'Type one number, not a calculation: for example 1250 or 1.25e3.'
          : 'That does not read as a number. Use digits with a decimal point or comma: for example 1250, 12,5 or 1.25e3.';
      c.feedback = { verdict: 'invalid', message };
      renderExercise({ focusSel: '#lrn-answer', announce: true });
      return;
    }
    const units = unitsText(view.units);
    const res = checkAnswer(parsed.values, view.answer, view.tolerance, { units: view.units, hours: rt.raw.meta?.operating_hours });
    rt.progress.recordAttempt(c.ex.id, { correct: res.verdict === 'correct', answer: c.input.trim(), scenario: c.scenario });
    if (res.verdict === 'correct') {
      c.feedback = {
        verdict: 'correct', title: 'Correct.',
        message: `The data give ${answerText(view.answer)}${units ? ` ${units}` : ''}; your ${answerText(res.value)} is within ${toleranceText(view.tolerance, view.answer, view.units)}. Open the worked solution to compare your method.`,
      };
    } else {
      c.feedback = { verdict: res.verdict, message: res.message };
    }
    renderExercise({ focusSel: res.verdict === 'correct' ? '.lrn-solbtn' : '#lrn-answer', announce: true });
  }

  function checkChoice() {
    const c = current;
    const { view } = c;
    const picked = root.querySelector('.lrn-choice__input:checked');
    c.chosen = picked ? picked.value : c.chosen;
    if (!c.chosen) {
      c.feedback = { verdict: 'invalid', message: 'Choose an answer first.' };
      renderExercise({ focusSel: '.lrn-choice__input', announce: true });
      return;
    }
    const choice = view.choices.find((x) => x.id === c.chosen);
    const correct = c.chosen === view.correct;
    rt.progress.recordAttempt(c.ex.id, { correct, answer: c.chosen, scenario: c.scenario });
    if (correct) c.feedback = { verdict: 'correct', title: 'Correct.', message: choice.feedback.replace(/^Correct[.:]?\s*/i, '') };
    else { c.wrong.add(c.chosen); c.feedback = { verdict: 'low', title: 'Not this one.', message: choice.feedback }; }
    renderExercise({ focusSel: correct ? '.lrn-solbtn' : `.lrn-choice__input[value="${c.chosen}"]`, announce: true });
  }

  // ========================================================= wiring
  rt.bus.on('state:scenario', (ev) => {
    if (applying) return;
    if (!current) {
      // the answer key is written for the active scenario
      if (rt.instructor && root.offsetParent !== null) catalogue(); else if (rt.instructor) stale = true;
      return;
    }
    const next = ev?.value;
    if (next === current.scenario) { renderExercise(); return; }
    if (current.allowed.includes(next)) {
      // the student switched the plant to another scenario this exercise allows: follow it
      current.scenario = next;
      current.restoreTo = null;
      current.notice = { kind: 'followed' };
      resetAttemptState();
    }
    renderExercise();
  });
  rt.progress.on((what) => { if (!current && what.kind === 'reset') catalogue(); });

  // While the answer key is on screen, a hidden sheet directly under <body>
  // holds the full table; the print style sheet shows only that sheet, so
  // the browser's own Print command prints the key whatever the shell layout.
  function syncPrint() {
    const want = shown && rt.instructor && !current && printSheet;
    if (!want) { if (printEl) { printEl.remove(); printEl = null; } return; }
    if (!printEl) printEl = document.body.appendChild(h('div', { class: 'lrn lrn-print', 'aria-hidden': 'true' }));
    clear(printEl);
    append(printEl, printSheet());
  }

  const pending = rt.pending.exercise;
  rt.pending.exercise = undefined;
  if (pending && byId(pending)) openExercise(pending); else catalogue();

  return {
    show() { shown = true; if (!current && stale) { stale = false; catalogue(); } else syncPrint(); },
    hide() { shown = false; syncPrint(); },
    /** Open one exercise by id, or the catalogue when `id` is null. */
    open(id) {
      if (!id) { if (current) closeExercise(); return true; }
      return openExercise(id);
    },
  };
}
