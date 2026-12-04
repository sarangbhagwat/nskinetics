// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// The lab's input panel: every control is a slider plus a number field, with
// its units, a one-line physical meaning, a "changed" marker and its own
// Reset. The descriptors come from inputs.js (ranges and meanings from the
// model metadata); nothing here knows a parameter by name.
import { h, clear, icon, uid, add } from './dom.js';
import { fix } from './fmt.js';
import {
  SECTIONS, buildControls, rangeFor, decimalsOf, toSlider, fromSlider, isModified,
  LEVERS, leverControl, leverState, leverPatch, leverReset, strainGroups,
} from './inputs.js';

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);
const numText = (control, v) => (isNum(v) ? String(Number(v.toFixed(decimalsOf(control, v)))) : '');
const shown = (control, v) => (isNum(v) ? fix(v, decimalsOf(control, v)) : '—');

/**
 * One input row.
 * @param {object} c   control descriptor (inputs.js) or lever control
 * @param {object} io  {read() -> {value, base, modified, note?, disabled?}, write(value), reset()}
 */
function createRow(c, io) {
  const id = uid('lab-in');
  const number = h('input', { type: 'number', class: 'lab-ctl__num', id, step: 'any', inputmode: 'decimal', autocomplete: 'off' });
  const slider = h('input', { type: 'range', class: 'lab-ctl__range', min: 0, max: 1000, 'aria-label': c.label, tabindex: 0 });
  const reset = h('button', { type: 'button', class: 'lab-ctl__reset', 'aria-label': `Reset ${c.label} to the plant value`, title: 'Reset to the plant value' }, icon('reset'));
  const changed = h('span', { class: 'lab-ctl__changed', text: 'changed' });
  const baseNote = h('span', { class: 'lab-ctl__base' });
  const note = h('span', { class: 'lab-ctl__note' });
  const el = h('div', { class: 'lab-ctl', dataset: { key: c.key } },
    h('div', { class: 'lab-ctl__head' }, h('label', { class: 'lab-ctl__label', for: id, text: c.label }), changed, reset),
    c.readOnly
      ? h('div', { class: 'lab-ctl__row' }, h('output', { class: 'lab-ctl__fixed', id }), h('span', { class: 'lab-ctl__units', text: c.units }))
      : h('div', { class: 'lab-ctl__row' }, slider, number, h('span', { class: 'lab-ctl__units', text: c.units })),
    h('p', { class: 'lab-ctl__meaning' }, c.meaning, ' ', note, baseNote));
  let range = { min: c.min, max: c.max };
  let last = null;

  function stepAttr() {
    if (c.scale === 'log' || !c.step || !(range.max > range.min)) return 5;
    return Math.max(1, Math.round(1000 * c.step / (range.max - range.min)));
  }
  function sync() {
    const st = io.read();
    last = st;
    el.classList.toggle('is-changed', !!st.modified);
    el.classList.toggle('is-disabled', !!st.disabled);
    reset.disabled = !st.modified;
    note.textContent = st.note ?? '';
    baseNote.textContent = st.modified && isNum(st.base) ? `Plant: ${shown(c, st.base)}${c.units ? ` ${c.units}` : ''}.` : '';
    if (c.readOnly) { el.querySelector('.lab-ctl__fixed').textContent = shown(c, st.value); return; }
    slider.disabled = number.disabled = !!st.disabled;
    const active = document.activeElement;
    if (active !== slider) {
      range = rangeFor(c, st.value);
      if (isNum(st.base)) range = { min: Math.min(range.min, st.base), max: Math.max(range.max, st.base) };
      slider.step = stepAttr();
      slider.value = toSlider(c, st.value, range);
    }
    slider.setAttribute('aria-valuetext', `${shown(c, st.value)} ${c.units}`.trim());
    if (active !== number) number.value = numText(c, st.value);
    number.min = range.min; number.max = range.max;
  }
  slider.addEventListener('input', () => {
    const v = fromSlider(c, Number(slider.value), range);
    number.value = numText(c, v);
    io.write(c.integer ? Math.round(v) : v);
  });
  const commit = () => {
    let v = Number(number.value);
    if (number.value.trim() === '' || !Number.isFinite(v)) { number.value = numText(c, last?.value); return; }
    // A typed value is held to the slider's range: both ends of every range are batches checked
    // against RoadRunner (data/kinetics_range_audit.json); beyond them nothing is.
    const typed = v;
    v = Math.min(c.max, Math.max(c.min, v));
    if (c.integer) v = Math.round(v);
    if (v !== typed) number.value = numText(c, v);        // show what will run, also while the box has the focus
    io.write(v);
  };
  number.addEventListener('change', commit);
  number.addEventListener('keydown', (e) => { if (e.key === 'Enter') { e.preventDefault(); commit(); number.select(); } });
  reset.addEventListener('click', () => { io.reset(); (c.readOnly ? reset : slider).focus(); });
  return { el, sync, key: c.key, text: `${c.label} ${c.id ?? ''} ${c.meaning} ${(c.reactions ?? []).join(' ')}`.toLowerCase() };
}

/**
 * @param {object} api
 * @param {() => object} api.scenario
 * @param {() => object} api.edits
 * @param {() => object} api.values     effective values (resolveInputs)
 * @param {(patch: object) => void} api.edit    apply {key: value | undefined}
 * @returns {{el, sync(), rebuild(), focusKey(key)}}
 */
export function createControls(api) {
  const el = h('div', { class: 'lab-controls' });
  let rows = [], allRows = null, built = null, allBody = null, allDetails = null, search = null, empty = null;

  const controlIO = (c) => ({
    read() {
      const edits = api.edits();
      const value = api.values()[c.key];
      let note = '';
      if (c.follows && !isModified(edits, c.key)) {
        note = c.followsNote ?? (c.readOnly ? 'Follows the glucose target, as the plant conditions the charge to it.'
          : 'Follows the glucose target at the plant’s distance until you set it.');
      }
      return { value, base: c.base, modified: isModified(edits, c.key), note };
    },
    write: (v) => api.edit({ [c.key]: v }),
    reset: () => api.edit({ [c.key]: undefined }),
  });
  const leverIO = (lever) => ({
    read() {
      const st = leverState(lever, api.scenario(), api.edits());
      return { ...st, note: st.disabled ? 'Zero in this strain: nothing to scale.' : st.mixed ? 'Its parameters were changed one by one; moving this sets them together.' : '' };
    },
    write: (v) => api.edit(leverPatch(lever, api.scenario(), v)),
    reset: () => api.edit(leverReset(lever)),
  });

  function buildAll() {
    if (allRows) return;
    allRows = [];
    const scenario = api.scenario();
    const controls = buildControls(scenario);
    const group = (title, list) => {
      if (!list.length) return null;
      const made = list.map((c) => createRow(c, controlIO(c)));
      allRows.push(...made);
      return h('section', { class: 'lab-ctl-group' }, h('h4', { class: 'lab-ctl-group__title', text: title }), made.map((r) => r.el));
    };
    const extra = controls.filter((c) => c.kind !== 'strain' && !c.featured);
    add(allBody, 
      strainGroups(scenario).map((g) => group(`${g.label}${g.reactions.length ? ` (${g.reactions.join(', ')})` : ''}`, g.controls)),
      group('Inoculum and oxygen details', extra));
    allRows.forEach((r) => r.sync());
  }
  function filter() {
    if (!allRows) return;
    const q = search.value.trim().toLowerCase();
    let n = 0;
    for (const r of allRows) { const hit = !q || q.split(/\s+/).every((w) => r.text.includes(w)); r.el.hidden = !hit; if (hit) n += 1; }
    for (const g of allBody.querySelectorAll('.lab-ctl-group')) g.hidden = !g.querySelector('.lab-ctl:not([hidden])');
    empty.hidden = n > 0;
    empty.textContent = n ? '' : `No parameter matches “${search.value.trim()}”.`;
  }

  function rebuild() {
    const scenario = api.scenario();
    built = scenario;
    rows = []; allRows = null;
    clear(el);
    const controls = buildControls(scenario);
    for (const sec of SECTIONS) {
      const body = [];
      if (sec.id === 'strain') {
        for (const lever of LEVERS) { const r = createRow(leverControl(lever, scenario), leverIO(lever)); rows.push(r); body.push(r.el); }
      } else {
        for (const c of controls.filter((x) => x.section === sec.id && x.featured)) { const r = createRow(c, controlIO(c)); rows.push(r); body.push(r.el); }
      }
      const count = h('span', { class: 'lab-sec__count' });
      add(el, h('section', { class: 'lab-sec', dataset: { section: sec.id } },
        h('h3', { class: 'lab-sec__title' }, sec.title, count), h('p', { class: 'lab-sec__intro', text: sec.intro }), body));
    }
    const total = controls.filter((c) => c.kind === 'strain' || !c.featured).length;
    search = h('input', { type: 'search', class: 'lab-search__input', placeholder: 'Search, e.g. “Pdc”, “r13”, “acetate”', 'aria-label': 'Search all parameters', oninput: filter });
    empty = h('p', { class: 'lab-note', hidden: true });
    allBody = h('div', { class: 'lab-all__body' });
    allDetails = h('details', { class: 'lab-all' },
      h('summary', { class: 'lab-all__summary' }, icon('chevron'), h('span', { text: `All parameters (${total})` }), h('span', { class: 'lab-all__count' })),
      h('div', { class: 'lab-search' }, icon('search'), search), empty, allBody);
    allDetails.addEventListener('toggle', () => { if (allDetails.open) { buildAll(); filter(); } });
    add(el, allDetails);
    sync();
  }

  function sync() {
    if (built !== api.scenario()) { rebuild(); return; }
    rows.forEach((r) => r.sync());
    allRows?.forEach((r) => r.sync());
    // changed counts per section
    const edits = api.edits();
    const controls = buildControls(api.scenario());
    const bySection = {};
    let hiddenCount = 0;
    for (const key of Object.keys(edits)) {
      const c = controls.find((x) => x.key === key);
      if (!c) continue;
      bySection[c.section] = (bySection[c.section] ?? 0) + 1;
      if (c.kind === 'strain' || !c.featured) hiddenCount += 1;
    }
    for (const sec of el.querySelectorAll('.lab-sec')) {
      const n = bySection[sec.dataset.section] ?? 0;
      sec.querySelector('.lab-sec__count').textContent = n ? `${n} changed` : '';
    }
    allDetails.querySelector('.lab-all__count').textContent = hiddenCount ? `${hiddenCount} changed` : '';
  }

  return {
    el, sync, rebuild,
    /** Scroll a control into view and focus it (used by "what to change" hints). */
    focusKey(key) {
      let row = rows.find((r) => r.key === key);
      if (!row) { allDetails.open = true; buildAll(); row = allRows.find((r) => r.key === key); }
      row?.el.querySelector('input')?.focus();
    },
  };
}
