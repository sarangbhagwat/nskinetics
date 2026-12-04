// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Distillation lab: small DOM helpers (formatting, slider rows, tables,
// notes, glossary links). Styles: src/lab/distillation.css (prefix dl-).

import { h, icon, nextId } from '../ui/dom.js';
import { num } from '../ui/format.js';
import { sci, parseNum, DASH } from './dl_fmt.js';

export { h, icon };

const NB = ' ';

/** Composition (mole or mass fraction): 3 significant figures; near 1 keeps the digits that matter; tiny in x10^ form. */
export function comp(v) {
  if (v == null || !Number.isFinite(v)) return DASH;
  const a = Math.abs(v);
  if (a === 0) return '0';
  if (a < 1e-3) return sci(v, 2);
  if (a >= 0.99995 && a < 1) return v.toFixed(6).replace(/0+$/, '');
  if (a >= 0.9995 && a < 1) return v.toFixed(5).replace(/0+$/, '');
  if (a >= 0.995 && a < 1) return v.toFixed(4);
  return Number(v.toPrecision(3)).toString();
}
/** Mass-fraction percent with sensible digits (99.98 wt %). */
export function wt(v) {
  if (v == null || !Number.isFinite(v)) return DASH;
  const p = v * 100;
  if (p >= 99.5 && p < 100) return `${p.toFixed(p >= 99.95 ? 3 : 2)}${NB}wt${NB}%`;
  if (p < 0.01) return `${sci(p, 2)}${NB}wt${NB}%`;
  return `${Number(p.toPrecision(3))}${NB}wt${NB}%`;
}
/** MW from kJ/h. */
export const MW = (kJh, digits = 3) => (kJh == null || !Number.isFinite(kJh) ? DASH : `${sig(kJh / 3.6e6, digits)}${NB}MW`);
/** Significant figures, no exponent above 1e-3. */
export function sig(v, d = 3) {
  if (v == null || !Number.isFinite(v)) return DASH;
  const a = Math.abs(v);
  if (a === 0) return '0';
  if (a < 1e-3) return sci(v, Math.max(1, d - 1));
  if (a >= 10 ** d) return Math.round(v).toLocaleString('en-US');
  return Number(v.toPrecision(d)).toString();
}
export const degC = (K, d = 1) => (K == null || !Number.isFinite(K) ? DASH : `${(K - 273.15).toFixed(d)}${NB}°C`);
export const units = (v, u, d = 3) => (v == null || !Number.isFinite(v) ? DASH : `${sig(v, d)}${NB}${u}`);
export const kgh = (v) => (v == null || !Number.isFinite(v) ? DASH : `${num(v, v >= 100 ? '0f' : 'sig3')}${NB}kg/h`);
export const kmolh = (v) => (v == null || !Number.isFinite(v) ? DASH : `${sig(v, 4)}${NB}kmol/h`);
export { DASH, sci, parseNum };

/** Button. */
export function button(text, { icon: ic, cls = '', title, onclick, pressed, label, disabled, 'aria-describedby': describedBy } = {}) {
  return h('button', { type: 'button', class: `dl-btn ${cls}`.trim(), title, 'aria-label': label, 'aria-describedby': describedBy, 'aria-pressed': pressed == null ? null : String(!!pressed), disabled: !!disabled, on: { click: onclick } },
    ic ? icon(ic) : null, text ? h('span', { text }) : null);
}

/** A segmented control (radio-like buttons). opts: [[value, label, title?]] */
export function segmented(name, opts, value, onChange, { small = false } = {}) {
  const box = h('div', { class: `dl-seg${small ? ' dl-seg--small' : ''}`, role: 'radiogroup', 'aria-label': name });
  const btns = opts.map(([v, lab, title]) => {
    const b = h('button', { type: 'button', class: 'dl-seg__btn', role: 'radio', 'aria-checked': String(v === value), title, tabindex: v === value ? '0' : '-1', text: lab });
    b.addEventListener('click', () => { set(v); onChange(v); });
    b.addEventListener('keydown', (e) => {
      const i = btns.indexOf(b);
      const d = e.key === 'ArrowRight' || e.key === 'ArrowDown' ? 1 : e.key === 'ArrowLeft' || e.key === 'ArrowUp' ? -1 : 0;
      if (!d) return;
      e.preventDefault();
      const n = btns[(i + d + btns.length) % btns.length];
      n.focus(); n.click();
    });
    box.appendChild(b);
    return b;
  });
  function set(v) {
    opts.forEach(([ov], i) => { btns[i].setAttribute('aria-checked', String(ov === v)); btns[i].tabIndex = ov === v ? 0 : -1; });
  }
  box.set = set;
  return box;
}

/**
 * A labelled slider with a number box.
 * opts: {label, min, max, step, log, value, fmt(v), parse?, unit, help, onInput(v), plant (marker value)}
 */
export function sliderRow(opts) {
  const id = nextId('dl-sl');
  const toPos = (v) => (opts.log ? Math.log10(Math.max(v, 1e-300)) : v);
  const fromPos = (p) => (opts.log ? 10 ** p : p);
  const lo = toPos(opts.min), hi = toPos(opts.max);
  const range = h('input', { type: 'range', id, class: 'dl-range', min: lo, max: hi, step: opts.log ? (hi - lo) / 400 : opts.step ?? (hi - lo) / 400 });
  const box = h('input', { type: 'text', inputmode: 'decimal', class: 'dl-num', 'aria-label': `${opts.label} value`, spellcheck: 'false', autocomplete: 'off' });
  const mark = h('span', { class: 'dl-range__plant', 'aria-hidden': 'true', title: 'plant value' });
  const wrap = h('div', { class: 'dl-range__wrap' }, range, mark);
  const help = opts.help ? h('span', { class: 'dl-slider__help', text: opts.help }) : null;
  const msgId = `${id}-msg`;
  const msg = h('span', { class: 'dl-slider__msg', id: msgId, role: 'status', 'aria-live': 'polite' });
  box.setAttribute('aria-describedby', msgId);
  const row = h('div', { class: 'dl-slider' },
    h('label', { for: id, class: 'dl-slider__label' }, h('span', { text: opts.label }), opts.unit ? h('small', { text: opts.unit }) : null),
    wrap, box, help, msg);
  let value = opts.value;
  function show(v, fromBox = false) {
    if (!Number.isFinite(v)) return;   // never show a non-number (keeps the last value)
    value = v;
    const p = toPos(v);
    range.value = String(Math.min(hi, Math.max(lo, p)));
    range.setAttribute('aria-valuetext', `${opts.fmt(v)}${opts.unit ? ` ${opts.unit}` : ''}`);
    if (!fromBox) box.value = opts.fmt(v);
  }
  function setPlant(v) {
    if (v == null || !Number.isFinite(v)) { mark.hidden = true; return; }
    const t = (Math.min(hi, Math.max(lo, toPos(v))) - lo) / (hi - lo);
    mark.hidden = false;
    mark.style.left = `calc(${(t * 100).toFixed(2)}% + ${(8 - 16 * t).toFixed(1)}px)`;
  }
  const say = (text, bad = false) => {
    msg.textContent = text;
    box.classList.toggle('is-bad', bad);
    box.setAttribute('aria-invalid', String(bad));
  };
  range.addEventListener('input', () => { const v = fromPos(Number(range.value)); say(''); show(v); opts.onInput(v); });
  // Typed values: a decimal comma counts as a point; text that is not a number
  // is reported and, on leaving the box, replaced by the last valid value;
  // numbers outside the slider's range are held to it, with a message.
  const commit = () => {
    const typed = parseNum(box.value);
    if (typed == null) {
      say(`“${box.value.trim().slice(0, 24)}” is not a number: type e.g. ${opts.fmt(value)}. The value stays at ${opts.fmt(value)}.`, true);
      return false;
    }
    const v = Math.min(opts.max, Math.max(opts.min, typed));
    say(v !== typed ? `Held to the range ${opts.fmt(opts.min)} to ${opts.fmt(opts.max)}: ${opts.fmt(v)}.` : '');
    show(v);
    opts.onInput(v);
    return true;
  };
  box.addEventListener('change', commit);
  box.addEventListener('blur', () => { if (parseNum(box.value) == null) { box.value = opts.fmt(value); box.classList.remove('is-bad'); box.setAttribute('aria-invalid', 'false'); } });
  box.addEventListener('keydown', (e) => { if (e.key === 'Enter') { e.preventDefault(); commit(); box.select(); } });
  show(opts.value);
  setPlant(opts.plant);
  row.set = (v) => { say(''); show(v); };
  row.setPlant = setPlant;
  row.get = () => value;
  row.setDisabled = (d) => { range.disabled = d; box.disabled = d; row.classList.toggle('is-disabled', d); };
  return row;
}

/**
 * Write text to the clipboard; resolves true on success, false otherwise, never
 * throws. The lab copies only through this function (and lab.copy, which adds
 * the toast and the copy-by-hand dialog). To use the twin's shared helper,
 * replace the body with: return copyText(text);
 */
export async function clipboardWrite(text) {
  try {
    if (!navigator.clipboard?.writeText) return false;
    await navigator.clipboard.writeText(text);
    return true;
  } catch { return false; }
}

/** Key-value rows: [[label, value, note?]] -> <dl>. */
export function kvList(rows, cls = '') {
  return h('dl', { class: `dl-kv ${cls}`.trim() }, rows.filter(Boolean).flatMap(([k, v, note]) => [
    h('dt', {}, k), h('dd', {}, v, note ? h('small', { text: ` ${note}` }) : null)]));
}

/** A note box. tone: info | warn | bad | good */
export function note(tone, ...kids) {
  return h('div', { class: `dl-note dl-note--${tone}`, role: tone === 'bad' || tone === 'warn' ? 'status' : null }, ...kids);
}

/** A glossary link: emits learn:glossary {id}. */
export function term(bus, id, text) {
  return h('button', { type: 'button', class: 'dl-term', title: 'Open in the glossary', on: { click: () => bus.emit('learn:glossary', { id }) }, text });
}

/** A collapsible section. */
export function details(title, body, { open = false, cls = '' } = {}) {
  return h('details', { class: `dl-details ${cls}`.trim(), open }, h('summary', {}, h('span', { text: title })), body);
}
