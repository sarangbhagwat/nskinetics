// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Guided experiments: question first, a prediction, then the two runs and an
// explanation written from them (experiments.js holds the definitions).
import { h, clear, button, uid } from './dom.js';
import { fix } from './fmt.js';
import { EXPERIMENTS, EXPERIMENT_BY_ID, comparison } from './experiments.js';

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);

/**
 * @param {object} api
 *   env() -> {scenario, base, baseRun, plantData}
 *   start(experiment) -> {ref, test} | {error}     runs both batches, loads the test inputs, pins the reference
 *   restore()                                      puts the inputs back as they were before the experiment
 *   lookAt(chart)                                  opens the chart the experiment points at
 * @returns {{el, update(), reset()}}
 */
export function createExperiments(api) {
  const el = h('div', { class: 'lab-exp' });
  let active = null;   // {id, stage: 'predict'|'result', choice, ref, test, error}

  function list() {
    const env = api.env();
    if (!env?.scenario) return;
    const usable = EXPERIMENTS.filter((e) => e.applies(env));
    const other = EXPERIMENTS.length - usable.length;
    el.append(h('p', { class: 'lab-sec__intro', text: 'Each experiment asks a question, lets you predict, then runs two batches of this scenario and explains the difference from their numbers.' }),
      h('ol', { class: 'lab-exp__list' }, usable.map((e) => h('li', { class: 'lab-exp__item' },
        h('button', { type: 'button', class: 'lab-exp__open', onclick: () => { active = { id: e.id, stage: 'predict', choice: null }; render(); el.querySelector('input,button')?.focus(); } },
          h('span', { class: 'lab-exp__title', text: e.title }), h('span', { class: 'lab-exp__summary', text: e.summary }))))),
      other ? h('p', { class: 'lab-note', text: `${other} more experiment${other > 1 ? 's' : ''} need${other > 1 ? '' : 's'} a different kind of scenario (for example a strain with, or without, the isobutanol pathway).` }) : null);
  }

  function predict(e) {
    const name = uid('lab-pred');
    const run = button('Run the experiment', { cls: 'lab-btn--primary', disabled: active.choice ? null : true, onclick: () => {
      const out = api.start(e);
      active = { ...active, stage: 'result', ...out };
      render();
      el.querySelector('.lab-exp__verdict')?.focus();
    } });
    el.append(h('div', { class: 'lab-exp__card' },
      h('h3', { class: 'lab-exp__h', text: e.title }),
      h('p', { class: 'lab-exp__q', text: e.question }),
      h('fieldset', { class: 'lab-exp__choices' }, h('legend', { text: 'Your prediction' }),
        e.choices.map((c) => h('label', { class: 'lab-exp__choice' },
          h('input', { type: 'radio', name, value: c.id, checked: active.choice === c.id ? true : null,
            onchange: () => { active.choice = c.id; run.disabled = false; } }), h('span', { text: c.text })))),
      h('p', { class: 'lab-note', text: 'Running it replaces your current inputs with the experiment’s (you can restore them afterwards) and pins the reference batch to the charts.' }),
      h('div', { class: 'lab-exp__actions' }, run, button('Back', { onclick: () => { active = null; render(); } }))));
  }

  function result(e) {
    const card = h('div', { class: 'lab-exp__card' }, h('h3', { class: 'lab-exp__h', text: e.title }), h('p', { class: 'lab-exp__q', text: e.question }));
    if (active.error) {
      card.append(h('p', { class: 'lab-exp__verdict is-miss', tabindex: -1, text: `The experiment could not be run: ${active.error}` }));
    } else {
      const { ref, test } = active;
      const outcome = e.outcome(ref, test);
      const predicted = e.choices.find((c) => c.id === active.choice);
      const happened = e.choices.find((c) => c.id === outcome);
      const hit = outcome === active.choice;
      card.append(
        h('p', { class: `lab-exp__verdict ${hit ? 'is-hit' : 'is-miss'}`, tabindex: -1 },
          h('b', { text: hit ? 'As you predicted. ' : 'Not what you predicted. ' }),
          hit ? predicted.text
            : happened ? `The model says: ${happened.text.charAt(0).toLowerCase()}${happened.text.slice(1)}`
              : 'In this scenario the model does something none of the three answers describes. Read on.'),
        h('div', { class: 'lab-scroll' }, h('table', { class: 'lab-calc lab-calc--cmp' },
          h('thead', h('tr', h('th', { scope: 'col' }, h('span', { class: 'lab-sr', text: 'Quantity' })), h('th', { scope: 'col', text: e.labels.ref }), h('th', { scope: 'col', text: e.labels.test }))),
          h('tbody', comparison(ref, test).filter((r) => isNum(r.ref) || isNum(r.test)).filter((r) => !(r.ref === 0 && r.test === 0)).map((r) => h('tr',
            h('th', { scope: 'row', text: r.units ? `${r.label} (${r.units})` : r.label }),
            h('td', { text: fix(r.ref, r.decimals) }),
            h('td', { class: isNum(r.ref) && isNum(r.test) && Math.abs(r.test - r.ref) > 0.5 * 10 ** -r.decimals ? 'is-diff' : '', text: fix(r.test, r.decimals) })))))),
        h('div', { class: 'lab-exp__why' }, h('h4', { text: 'Why' }), e.explain(ref, test).map((p) => h('p', { text: p }))),
        h('p', { class: 'lab-exp__look' }, h('b', { text: 'Look: ' }), e.lookAt.text, ' ',
          button(e.lookAt.chart === 'main' ? 'Show the chart' : 'Open it', { cls: 'lab-btn--small', onclick: () => api.lookAt(e.lookAt.chart) })));
    }
    card.append(h('div', { class: 'lab-exp__actions' },
      button('Restore my inputs', { icon: 'reset', onclick: () => { api.restore(); active = null; render(); } }),
      button('Keep these and explore', { onclick: () => { active = null; render(); } })));
    el.append(card);
  }

  function render() {
    clear(el);
    const e = active ? EXPERIMENT_BY_ID[active.id] : null;
    if (!e) list();
    else if (active.stage === 'predict') predict(e);
    else result(e);
  }
  render();
  return {
    el,
    /** The scenario changed: an open question no longer refers to it. */
    reset() { active = null; render(); },
    update() { if (!active) render(); },
    get active() { return active; },
  };
}
