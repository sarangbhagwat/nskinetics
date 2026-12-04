// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// DOM helpers of the learning UI: element builder, icons, equation
// typesetting, collapsible sections, roving tabindex, clipboard.
import { mathTokens, equationLines } from './text.js';

/**
 * Create an element. `attrs`: `class`, `text`, `html` (trusted markup only),
 * `on<event>` handlers, `dataset`, boolean and string attributes. Children may
 * be nodes, strings, arrays or null/false (skipped).
 */
export function h(tag, attrs = null, ...children) {
  const el = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (v == null || v === false) continue;
    if (k === 'class') el.className = v;
    else if (k === 'text') el.textContent = v;
    else if (k === 'html') el.innerHTML = v;
    else if (k === 'dataset') Object.assign(el.dataset, v);
    else if (k.startsWith('on') && typeof v === 'function') el.addEventListener(k.slice(2), v);
    else if (v === true) el.setAttribute(k, '');
    else el.setAttribute(k, String(v));
  }
  append(el, children);
  return el;
}

export function append(el, children) {
  for (const c of [].concat(children)) {
    if (c == null || c === false) continue;
    if (Array.isArray(c)) append(el, c);
    else el.append(c.nodeType ? c : document.createTextNode(String(c)));
  }
  return el;
}

export function clear(el) {
  while (el.firstChild) el.removeChild(el.firstChild);
  return el;
}

// ---------------------------------------------------------------- icons
// 16 px line icons on a 16 x 16 grid, drawn with the text colour.
const PATHS = {
  chevronRight: '<path d="M6 3.5 10.5 8 6 12.5"/>',
  chevronLeft: '<path d="M10 3.5 5.5 8 10 12.5"/>',
  arrowRight: '<path d="M2.5 8h11M9.5 4l4 4-4 4"/>',
  arrowLeft: '<path d="M13.5 8h-11M6.5 4l-4 4 4 4"/>',
  play: '<path d="M5 3.2v9.6L12.5 8z"/>',
  pause: '<path d="M5.5 3.5v9M10.5 3.5v9"/>',
  restart: '<path d="M3 8a5 5 0 1 0 1.6-3.7"/><path d="M3 2.8V5.3h2.5"/>',
  close: '<path d="M4 4l8 8M12 4l-8 8"/>',
  check: '<path d="M3 8.5 6.5 12 13 4.5"/>',
  cross: '<path d="M4 4l8 8M12 4l-8 8"/>',
  dot: '<circle cx="8" cy="8" r="2.2"/>',
  ring: '<circle cx="8" cy="8" r="5"/>',
  half: '<circle cx="8" cy="8" r="5"/><path d="M8 3v10a5 5 0 0 0 0-10z" fill="currentColor"/>',
  hint: '<path d="M5.5 10.5a4 4 0 1 1 5 0c-.5.4-.7.9-.7 1.5H6.2c0-.6-.2-1.1-.7-1.5z"/><path d="M6.5 14h3"/>',
  locate: '<circle cx="8" cy="8" r="3.5"/><path d="M8 1.5v3M8 11.5v3M1.5 8h3M11.5 8h3"/>',
  cutaway: '<path d="M2.5 5 8 2.5 13.5 5v6L8 13.5 2.5 11z"/><path d="M8 7.5v6M2.5 5 8 7.5 13.5 5"/>',
  book: '<path d="M3 3.5h4a1.5 1.5 0 0 1 1.5 1.5v8A1.5 1.5 0 0 0 7 11.5H3zM13 3.5H9.5A1.5 1.5 0 0 0 8 5"/><path d="M13 3.5v8H9.5A1.5 1.5 0 0 0 8 13"/>',
  route: '<circle cx="4" cy="12" r="1.6"/><circle cx="12" cy="4" r="1.6"/><path d="M5.6 12H10a2 2 0 0 0 0-4H6a2 2 0 0 1 0-4h4.4"/>',
  pencil: '<path d="M3 13l.6-2.8L10.8 3l2.2 2.2-7.2 7.2z"/><path d="M9.5 4.3l2.2 2.2"/>',
  link: '<path d="M6.8 9.2a2.5 2.5 0 0 0 3.5 0l2-2a2.5 2.5 0 0 0-3.5-3.5l-.8.8"/><path d="M9.2 6.8a2.5 2.5 0 0 0-3.5 0l-2 2a2.5 2.5 0 0 0 3.5 3.5l.8-.8"/>',
  copy: '<rect x="5.5" y="5.5" width="8" height="8" rx="1.2"/><path d="M10.5 5.5v-2a1 1 0 0 0-1-1h-6a1 1 0 0 0-1 1v6a1 1 0 0 0 1 1h2"/>',
  eye: '<path d="M1.5 8s2.4-4.5 6.5-4.5S14.5 8 14.5 8s-2.4 4.5-6.5 4.500S1.5 8 1.5 8z"/><circle cx="8" cy="8" r="2"/>',
  search: '<circle cx="7" cy="7" r="4.2"/><path d="M10.2 10.2 13.5 13.5"/>',
  info: '<circle cx="8" cy="8" r="6"/><path d="M8 7.200v4M8 4.800v.4"/>',
  warn: '<path d="M8 2.5 14 13H2z"/><path d="M8 6.500v3M8 11v.4"/>',
  clock: '<circle cx="8" cy="8" r="6"/><path d="M8 4.500V8l2.5 1.5"/>',
  list: '<path d="M5.5 4h8M5.5 8h8M5.5 12h8M2.5 4h.5M2.5 8h.5M2.5 12h.5"/>',
  open: '<path d="M9 3h4v4M13 3 7.5 8.5"/><path d="M11.5 9.500V13h-8.500V4.500H6.5"/>',
  swap: '<path d="M3 5.500h9.500M10 3l2.5 2.500L10 8M13 10.500H3.500M6 8l-2.5 2.500L6 13"/>',
  cap: '<path d="M1.5 6.5 8 3.500l6.5 3L8 9.500z"/><path d="M4 8v3c1 1 2.5 1.5 4 1.500s3-.5 4-1.500V8"/>',
};

/** An inline SVG icon element (decorative: hidden from assistive technology). */
export function icon(name, cls = '') {
  const span = document.createElement('span');
  span.className = `lrn-ico${cls ? ` ${cls}` : ''}`;
  span.setAttribute('aria-hidden', 'true');
  span.innerHTML = `<svg viewBox="0 0 16 16" width="16" height="16" fill="none" stroke="currentColor" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round" focusable="false">${PATHS[name] || ''}</svg>`;
  return span;
}

/** A button with an optional leading icon. `opts`: {icon, label, title, kind, small, ...attrs}. */
export function button(opts, onClick) {
  const { icon: ico, iconAfter, label, kind = '', small = false, ...attrs } = opts;
  const cls = ['lrn-btn', kind && `lrn-btn--${kind}`, small && 'lrn-btn--sm', !label && 'lrn-btn--icon', attrs.class].filter(Boolean).join(' ');
  const b = h('button', { type: 'button', ...attrs, class: cls, onclick: onClick },
    ico && icon(ico), label && h('span', { class: 'lrn-btn__label', text: label }), iconAfter && icon(iconAfter));
  return b;
}

// ------------------------------------------------------------ equations
function renderTokens(tokens) {
  const frag = document.createDocumentFragment();
  for (const tok of tokens) {
    if (tok.t === 'var') frag.append(h('i', { class: 'lrn-var', text: tok.text }));
    else if (tok.t === 'sub') frag.append(h('sub', null, renderTokens(tok.tokens)));
    else if (tok.t === 'sup') frag.append(h('sup', null, renderTokens(tok.tokens)));
    else frag.append(document.createTextNode(tok.text.replace(/ ([·×=≈→+−/]) /g, ' $1 ').replace(/ ([·×=≈→+−/]) /g, ' $1 ')));
  }
  return frag;
}

/** A short piece of math set inline (a symbol of the legend). */
export function mathInline(plain) {
  return h('span', { class: 'lrn-math' }, renderTokens(mathTokens(plain)));
}

const SYMBOL_RE = /\u0394?[A-Za-z\u0391-\u03C9]{1,2}_[A-Za-z0-9]{1,8}/g;
/**
 * Prose with its subscripted symbols typeset: "the k_La of ..." gives the
 * text nodes and an inline math span for k_La. Identifiers that merely
 * contain an underscore (heat_duty, stream ids) are left alone.
 * @param {string} text
 * @returns {Array<string|HTMLElement>}
 */
export function symbolNodes(text) {
  const str = String(text ?? '');
  if (!str.includes('_')) return [str];
  const out = [];
  let from = 0;
  SYMBOL_RE.lastIndex = 0;
  for (let m = SYMBOL_RE.exec(str); m; m = SYMBOL_RE.exec(str)) {
    const before = str[m.index - 1] || ' ';
    const after = str[m.index + m[0].length] || ' ';
    if (/[\w{.\u0391-\u03C9]/.test(before) || /[\w}]/.test(after)) { SYMBOL_RE.lastIndex = m.index + 1; continue; }
    if (m.index > from) out.push(str.slice(from, m.index));
    out.push(mathInline(m[0]));
    from = m.index + m[0].length;
  }
  if (from < str.length) out.push(str.slice(from));
  return out;
}

/** A display equation from the `plain` Unicode form; "a ; b" gives two lines. */
export function mathBlock(plain) {
  const box = h('div', { class: 'lrn-eq__math', role: 'math', 'aria-label': plain });
  for (const line of equationLines(plain)) {
    // break lines at relation signs and top-level operators, never inside a term
    const row = h('div', { class: 'lrn-eq__line' });
    const pieces = line.split(/( [=≈→] )/);
    let current = '';
    const flush = () => { if (current) { row.append(h('span', { class: 'lrn-eq__piece' }, renderTokens(mathTokens(current)))); current = ''; } };
    for (const p of pieces) {
      if (/^ [=≈→] $/.test(p)) { flush(); current = p.trimStart(); } else current += p;
    }
    flush();
    box.append(row);
  }
  return box;
}

// ---------------------------------------------------------- collapsible
/**
 * A collapsible section (<details>) whose open state is remembered under
 * `key` in the progress store.
 */
export function section(store, key, title, body, { open = false, count = null, ico = null } = {}) {
  const isOpen = store ? store.section(key, open) : open;
  const el = h('details', { class: 'lrn-sec', dataset: { section: key } },
    h('summary', { class: 'lrn-sec__sum' },
      icon('chevronRight', 'lrn-sec__chev'),
      ico && icon(ico),
      h('span', { class: 'lrn-sec__title', text: title }),
      count != null && h('span', { class: 'lrn-sec__count', text: String(count) })),
    h('div', { class: 'lrn-sec__body' }, body));
  if (isOpen) el.open = true;
  // `toggle` also fires for the initial state: store only what the reader changed
  el.addEventListener('toggle', () => { if (store && store.section(key, open) !== el.open) store.setSection(key, el.open); });
  return el;
}

// -------------------------------------------------------------- roving
/**
 * Roving tabindex over the elements of `container` matching `selector`:
 * one tab stop; arrow keys, Home and End move the focus.
 */
export function roving(container, selector, { orientation = 'vertical' } = {}) {
  const items = () => [...container.querySelectorAll(selector)].filter((el) => !el.disabled && el.offsetParent !== null);
  const sync = (current) => {
    const all = [...container.querySelectorAll(selector)];
    const keep = current && all.includes(current) ? current
      : all.find((el) => el.getAttribute('tabindex') === '0' && !el.disabled) || all.find((el) => !el.disabled);
    for (const el of all) el.setAttribute('tabindex', el === keep ? '0' : '-1');
  };
  container.addEventListener('keydown', (ev) => {
    const target = ev.target.closest?.(selector);
    if (!target || !container.contains(target) || ev.altKey || ev.ctrlKey || ev.metaKey) return;
    const list = items();
    const i = list.indexOf(target);
    if (i < 0) return;
    const prev = orientation === 'horizontal' ? ['ArrowLeft'] : orientation === 'both' ? ['ArrowLeft', 'ArrowUp'] : ['ArrowUp'];
    const next = orientation === 'horizontal' ? ['ArrowRight'] : orientation === 'both' ? ['ArrowRight', 'ArrowDown'] : ['ArrowDown'];
    let j = -1;
    if (prev.includes(ev.key)) j = Math.max(0, i - 1);
    else if (next.includes(ev.key)) j = Math.min(list.length - 1, i + 1);
    else if (ev.key === 'Home') j = 0;
    else if (ev.key === 'End') j = list.length - 1;
    if (j < 0) return;
    ev.preventDefault();
    ev.stopPropagation();
    sync(list[j]);
    list[j].focus();
  });
  container.addEventListener('focusin', (ev) => {
    const target = ev.target.closest?.(selector);
    if (target && container.contains(target)) sync(target);
  });
  sync(null);
  return { sync };
}

/**
 * Move keyboard focus to a heading (made focusable) and show the top of the
 * view it belongs to: the scrolling panel is rewound, or, when the page
 * itself scrolls, `view` (default: the heading) is brought into sight.
 */
export function focusHeading(el, view = null) {
  if (!el) return;
  el.setAttribute('tabindex', '-1');
  try { el.focus({ preventScroll: true }); } catch (err) { el.focus(); }
  const scroller = scrollParent(el);
  if (scroller) { scroller.scrollTop = 0; return; }
  scrollWithin(view || el, { block: 'start' });
}

/** Nearest ancestor that scrolls vertically and has something to scroll. */
export function scrollParent(el) {
  for (let p = el?.parentElement; p; p = p.parentElement) {
    const oy = getComputedStyle(p).overflowY;
    if ((oy === 'auto' || oy === 'scroll') && p.scrollHeight > p.clientHeight + 1) return p;
  }
  return null;
}

/**
 * Bring `target` into view by scrolling only its scroll container (or the
 * page when there is none). Unlike scrollIntoView this never shifts
 * ancestors with `overflow: hidden`, such as an application shell.
 * @param {Element} target
 * @param {{block?: 'start'|'nearest', smooth?: boolean, margin?: number}} [opts]
 *   `margin` keeps that many px free above the target (sticky headers).
 */
export function scrollWithin(target, { block = 'start', smooth = false, margin = 0 } = {}) {
  if (!target || typeof target.getBoundingClientRect !== 'function') return;
  let scroller = null;
  for (let p = target.parentElement; p; p = p.parentElement) {
    const oy = getComputedStyle(p).overflowY;
    if (oy === 'auto' || oy === 'scroll') { scroller = p; break; }
  }
  const r = target.getBoundingClientRect();
  let top = 0; let bottom = window.innerHeight;
  if (scroller) { top = scroller.getBoundingClientRect().top + scroller.clientTop; bottom = top + scroller.clientHeight; }
  let delta = 0;
  if (block === 'start' || r.top < top + margin) delta = r.top - top - margin;
  else if (r.bottom > bottom) delta = Math.min(r.bottom - bottom + 8, r.top - top - margin);
  if (Math.abs(delta) < 1) return;
  const where = scroller || window;
  try { where.scrollBy({ top: delta, behavior: smooth ? 'smooth' : 'auto' }); } catch (err) {
    if (scroller) scroller.scrollTop += delta; else window.scrollBy(0, delta);
  }
}

// ----------------------------------------------------------- clipboard
/**
 * Copy text from a click handler. Resolves to true when the text is on the
 * clipboard. Falls back to a hidden textarea and execCommand; never throws.
 */
export async function copyText(text) {
  try {
    if (navigator.clipboard?.writeText) {
      await navigator.clipboard.writeText(text);
      return true;
    }
  } catch (err) { /* blocked (frame permissions): try the fallback */ }
  try {
    const ta = h('textarea', { class: 'lrn-offscreen', 'aria-hidden': 'true', tabindex: '-1' });
    ta.value = text;
    document.body.append(ta);
    ta.select();
    const ok = document.execCommand('copy');
    ta.remove();
    return !!ok;
  } catch (err) {
    return false;
  }
}

/** Level 1-3 as a word. */
export const LEVELS = { 1: 'Introductory', 2: 'Core', 3: 'Advanced' };

/** A three-pip level indicator with its text label. */
export function levelBadge(level, label = LEVELS[level]) {
  return h('span', { class: 'lrn-level', title: `Level ${level} of 3` },
    h('span', { class: 'lrn-level__pips', 'aria-hidden': 'true' },
      [1, 2, 3].map((i) => h('span', { class: `lrn-level__pip${i <= level ? ' is-on' : ''}` }))),
    h('span', { text: label }));
}
