// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Small DOM helpers of the fermentation lab (no framework, no innerHTML with data).
const SVG_NS = 'http://www.w3.org/2000/svg';

function apply(el, attrs) {
  for (const [k, v] of Object.entries(attrs ?? {})) {
    if (v === null || v === undefined || v === false) continue;
    if (k === 'text') el.textContent = v;
    else if (k === 'class') el.setAttribute('class', v);
    else if (k === 'style' && typeof v === 'object') Object.assign(el.style, v);
    else if (k === 'dataset') Object.assign(el.dataset, v);
    else if (k.startsWith('on') && typeof v === 'function') el.addEventListener(k.slice(2), v);
    else if (v === true) el.setAttribute(k, '');
    else el.setAttribute(k, String(v));
  }
}
function append(el, kids) {
  for (const kid of kids.flat(Infinity)) {
    if (kid === null || kid === undefined || kid === false) continue;
    el.appendChild(typeof kid === 'string' || typeof kid === 'number' ? document.createTextNode(String(kid)) : kid);
  }
  return el;
}
const isAttrs = (a) => a && typeof a === 'object' && !(a instanceof Node) && !Array.isArray(a);

/** HTML element: h('div', {class: 'x', onclick}, child, 'text', [more]). */
export function h(tag, attrs, ...kids) {
  const el = document.createElement(tag);
  if (isAttrs(attrs)) apply(el, attrs); else kids.unshift(attrs);
  return append(el, kids);
}
/** SVG element. */
export function s(tag, attrs, ...kids) {
  const el = document.createElementNS(SVG_NS, tag);
  if (isAttrs(attrs)) apply(el, attrs); else kids.unshift(attrs);
  return append(el, kids);
}
export const clear = (el) => { el.replaceChildren(); return el; };
/** Append children like h() does: arrays are flattened, null / undefined / false skipped. */
export const add = (el, ...kids) => append(el, kids);

let seq = 0;
export const uid = (prefix = 'lab') => `${prefix}-${(seq += 1)}`;

// 16 px line icons (stroke = currentColor)
const ICONS = {
  play: '<path d="M5 3.5v9l7.5-4.5z" fill="currentColor"/>',
  pause: '<path d="M4.5 3.5v9M11.5 3.5v9" stroke-width="2.4"/>',
  stop: '<rect x="4" y="4" width="8" height="8" rx="1" fill="currentColor"/>',
  reset: '<path d="M3 8a5 5 0 1 0 1.6-3.7"/><path d="M3 2.5v3h3"/>',
  pin: '<path d="M6 2.5h4l-.6 4 2.1 2.2H4.5l2.1-2.2z"/><path d="M8 8.7V14"/>',
  copy: '<rect x="5.5" y="5.5" width="8" height="8" rx="1.2"/><path d="M10.5 5.5v-2a1 1 0 0 0-1-1h-6a1 1 0 0 0-1 1v6a1 1 0 0 0 1 1h2"/>',
  expand: '<path d="M9.5 2.5h4v4M6.5 13.5h-4v-4M13.5 2.5 9 7M2.5 13.5 7 9"/>',
  shrink: '<path d="M13.5 6.5h-4v-4M2.5 9.5h4v4M9.5 6.5 14 2M6.5 9.5 2 14"/>',
  close: '<path d="m4 4 8 8M12 4l-8 8"/>',
  cube: '<path d="m8 1.8 5.5 3v6.4L8 14.2l-5.5-3V4.8z"/><path d="M2.5 4.8 8 7.8l5.5-3M8 7.8v6.4"/>',
  chevron: '<path d="m5 6.5 3 3 3-3"/>',
  search: '<circle cx="7" cy="7" r="4"/><path d="m10 10 3.5 3.5"/>',
  check: '<path d="m3 8.5 3.2 3L13 4.5"/>',
  warn: '<path d="M8 2 1.8 13h12.4z"/><path d="M8 6.5v3.2M8 11.4v.2"/>',
  info: '<circle cx="8" cy="8" r="6"/><path d="M8 7.2v4M8 4.8v.2"/>',
  flask: '<path d="M6 2h4M6.7 2v4L3 12.4A1.1 1.1 0 0 0 4 14h8a1.1 1.1 0 0 0 1-1.6L9.3 6V2"/><path d="M5 10h6"/>',
};
/** Inline icon (decorative). */
export function icon(name, cls = '') {
  const el = s('svg', { class: `lab-icon ${cls}`.trim(), viewBox: '0 0 16 16', width: 16, height: 16, fill: 'none',
    stroke: 'currentColor', 'stroke-width': 1.5, 'stroke-linecap': 'round', 'stroke-linejoin': 'round', 'aria-hidden': 'true', focusable: 'false' });
  // static markup from the table above (no data)
  el.innerHTML = ICONS[name] ?? '';
  return el;
}
/** A real button with an optional icon. */
export function button(label, { icon: ic, cls = '', title, onclick, pressed, ...attrs } = {}) {
  return h('button', { type: 'button', class: `lab-btn ${cls}`.trim(), title, 'aria-pressed': pressed === undefined ? null : String(!!pressed), onclick, ...attrs },
    ic ? icon(ic) : null, label ? h('span', { text: label }) : null);
}
/** Resolve a CSS custom property on an element (for canvas-free colour maths). */
export const cssVar = (el, name) => getComputedStyle(el).getPropertyValue(name).trim();
