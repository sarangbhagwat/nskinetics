// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// DOM helpers and the shell's icon set (24 x 24, 1.75 px stroke, currentColor).

/**
 * Create an element. `attrs`: class, text, html (trusted markup only), on: {event: fn},
 * dataset: {}, style: {} or string, any other attribute (false/null skip it).
 */
export function h(tag, attrs = {}, ...children) {
  const el = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs ?? {})) {
    if (v == null || v === false) continue;
    if (k === 'class') el.className = v;
    else if (k === 'text') el.textContent = v;
    else if (k === 'html') el.innerHTML = v;
    else if (k === 'on') for (const [e, fn] of Object.entries(v)) el.addEventListener(e, fn);
    else if (k === 'dataset') Object.assign(el.dataset, v);
    else if (k === 'style' && typeof v === 'object') {
      for (const [p, x] of Object.entries(v)) {
        if (p.startsWith('--')) el.style.setProperty(p, x); else el.style[p] = x;
      }
    }
    else if (k in el && typeof v !== 'string' && k !== 'list') el[k] = v;
    else el.setAttribute(k, v === true ? '' : v);
  }
  append(el, children);
  return el;
}

function append(el, children) {
  for (const c of children.flat(Infinity)) {
    if (c == null || c === false) continue;
    el.appendChild(c instanceof Node ? c : document.createTextNode(String(c)));
  }
}

/** Remove all children and append new ones. */
export function fill(el, ...children) {
  el.replaceChildren();
  append(el, children);
  return el;
}

let uid = 0;
/** Unique id with a prefix, for aria-* references. */
export const nextId = (p = 'tw') => `${p}-${++uid}`;

const P = {
  explore: '<circle cx="11" cy="11" r="6.5"/><path d="m20 20-4.4-4.4"/><path d="M8.5 11h5M11 8.5v5"/>',
  economics: '<path d="M4 20V10M10 20V4M16 20v-7M22 20H2"/><path d="M19 4.5c-1.3-.8-3.5-.5-3.5 1 0 1.8 4 1.2 4 3 0 1.5-2.3 1.8-3.8 1M17.6 3v1.3M17.6 10.5v1.2"/>',
  streams: '<path d="M3 6h11a3 3 0 0 1 3 3v0a3 3 0 0 0 3 3h1"/><path d="M3 12h7M3 18h11a3 3 0 0 0 3-3"/><circle cx="20.5" cy="12" r="1.2"/>',
  table: '<rect x="3" y="4" width="18" height="16" rx="1.5"/><path d="M3 9h18M3 14.5h18M9 9v11"/>',
  about: '<circle cx="12" cy="12" r="9"/><path d="M12 11v6M12 7.5v.5"/>',
  info: '<circle cx="12" cy="12" r="9"/><path d="M12 11v6M12 7.5v.5"/>',
  tours: '<circle cx="6" cy="18" r="2"/><circle cx="18" cy="6" r="2"/><path d="M8 18h7.5a3.5 3.5 0 0 0 0-7h-7a3.5 3.5 0 0 1 0-7H16"/>',
  exercises: '<path d="M4 20h4L19.5 8.5a2.1 2.1 0 0 0-3-3L5 17v3Z"/><path d="m14.5 7.5 3 3"/>',
  glossary: '<path d="M5 4.5A1.5 1.5 0 0 1 6.5 3H19v15H6.5A1.5 1.5 0 0 0 5 19.5v-15Z"/><path d="M5 19.5A1.5 1.5 0 0 0 6.5 21H19M9 7.5h6"/>',
  flask: '<path d="M9 3h6M10 3v6l-5.5 9.5A1.7 1.7 0 0 0 6 21h12a1.7 1.7 0 0 0 1.5-2.5L14 9V3"/><path d="M7.5 15h9"/>',
  column: '<rect x="8" y="2.5" width="8" height="19" rx="4"/><path d="M8 8h8M8 12h8M8 16h8M16 5h4M16 19h4M4 12h4"/>',
  home: '<path d="M3.5 11 12 4l8.5 7"/><path d="M6 9.5V20h12V9.5M10 20v-5h4v5"/>',
  labels: '<path d="M3 12V4.5A1.5 1.5 0 0 1 4.5 3H12l9 9-9 9-9-9Z"/><circle cx="7.5" cy="7.5" r="1.3"/>',
  flow: '<path d="M3 8h13l-3-3M21 16H8l3 3"/>',
  cutaway: '<path d="M12 3 4 7.5v9L12 21l8-4.5v-9L12 3Z"/><path d="M12 12 4 7.5M12 12l8-4.5M12 12v9" stroke-dasharray="2 2"/>',
  sun: '<circle cx="12" cy="12" r="4"/><path d="M12 2.5v2M12 19.5v2M2.5 12h2M19.5 12h2M5.3 5.3l1.4 1.4M17.3 17.3l1.4 1.4M5.3 18.7l1.4-1.4M17.3 6.7l1.4-1.4"/>',
  moon: '<path d="M20 14.5A8 8 0 0 1 9.5 4a8 8 0 1 0 10.5 10.5Z"/>',
  auto: '<circle cx="12" cy="12" r="8.5"/><path d="M12 3.5v17a8.5 8.5 0 0 0 0-17Z" fill="currentColor" stroke="none"/>',
  fullscreen: '<path d="M4 9V4h5M15 4h5v5M20 15v5h-5M9 20H4v-5"/>',
  fullscreenExit: '<path d="M9 4v5H4M20 9h-5V4M15 20v-5h5M4 15h5v5"/>',
  help: '<circle cx="12" cy="12" r="9"/><path d="M9.5 9.5a2.5 2.5 0 1 1 3.5 2.3c-.6.3-1 .9-1 1.6v.6M12 17v.5"/>',
  keyboard: '<rect x="2.5" y="6" width="19" height="12" rx="1.5"/><path d="M6 10h1M9.5 10h1M13 10h1M16.5 10h1M6 14h1M8.5 14h7M17 14h1"/>',
  close: '<path d="M6 6l12 12M18 6 6 18"/>',
  chevronLeft: '<path d="m15 5-7 7 7 7"/>',
  chevronRight: '<path d="m9 5 7 7-7 7"/>',
  chevronDown: '<path d="m5 9 7 7 7-7"/>',
  chevronUp: '<path d="m5 15 7-7 7 7"/>',
  search: '<circle cx="11" cy="11" r="6.5"/><path d="m20 20-4.4-4.4"/>',
  compare: '<rect x="3" y="4" width="7" height="16" rx="1"/><rect x="14" y="4" width="7" height="16" rx="1"/><path d="M6.5 9v6M17.5 12v3"/>',
  copy: '<rect x="8" y="8" width="12" height="12" rx="1.5"/><path d="M16 8V5.5A1.5 1.5 0 0 0 14.5 4h-9A1.5 1.5 0 0 0 4 5.5v9A1.5 1.5 0 0 0 5.5 16H8"/>',
  download: '<path d="M12 4v11M7 10.5l5 5 5-5M4 20h16"/>',
  sortAsc: '<path d="M12 5v14M7 10l5-5 5 5"/>',
  sortDesc: '<path d="M12 5v14M7 14l5 5 5-5"/>',
  sort: '<path d="M8 4v16M4.5 7.5 8 4l3.5 3.5M16 20V4M12.5 16.5 16 20l3.5-3.5"/>',
  panelLeft: '<rect x="3" y="4" width="18" height="16" rx="1.5"/><path d="M9 4v16"/>',
  panelRight: '<rect x="3" y="4" width="18" height="16" rx="1.5"/><path d="M15 4v16"/>',
  expand: '<path d="M14 4h6v6M20 4l-7 7M10 20H4v-6M4 20l7-7"/>',
  shrink: '<path d="M20 10h-6V4M14 10l7-7M4 14h6v6M10 14l-7 7"/>',
  layers: '<path d="m12 3 9 5-9 5-9-5 9-5Z"/><path d="m3 13 9 5 9-5"/>',
  filter: '<path d="M3.5 5h17l-6.5 8v6l-4 2v-8L3.5 5Z"/>',
  warning: '<path d="M12 3.5 2.5 20h19L12 3.5Z"/><path d="M12 10v4.5M12 17.2v.3"/>',
  check: '<path d="m4.5 12.5 5 5 10-11"/>',
  star: '<path d="m12 3.5 2.6 5.4 5.9.8-4.3 4.1 1 5.9L12 17l-5.2 2.7 1-5.9-4.3-4.1 5.9-.8L12 3.5Z" fill="currentColor"/>',
  menu: '<path d="M4 6.5h16M4 12h16M4 17.5h16"/>',
  more: '<circle cx="5.5" cy="12" r="1.3"/><circle cx="12" cy="12" r="1.3"/><circle cx="18.5" cy="12" r="1.3"/>',
  external: '<path d="M14 4h6v6M20 4l-9 9M18 14v5a1 1 0 0 1-1 1H5a1 1 0 0 1-1-1V7a1 1 0 0 1 1-1h5"/>',
  focus: '<circle cx="12" cy="12" r="3"/><path d="M12 2.5v4M12 17.5v4M2.5 12h4M17.5 12h4"/>',
  plant: '<path d="M3 21V11l5 3V11l5 3V6h3v-3h3v18H3Z"/><path d="M7 17h2M12 17h2"/>',
  arrowRight: '<path d="M4 12h15M13 6l6 6-6 6"/>',
  arrowLeft: '<path d="M20 12H5M11 6l-6 6 6 6"/>',
  swap: '<path d="M4 8h14l-3-3M20 16H6l3 3"/>',
  bolt: '<path d="M13 2.5 4.5 13.5H11l-1 8 8.5-11H12l1-8Z"/>',
  flame: '<path d="M12 21a6 6 0 0 0 6-6c0-4-3-6-4-10-2 2-3 4-3 6-1-1-1.5-2-1.5-3C7 10 6 12.5 6 15a6 6 0 0 0 6 6Z"/>',
  snow: '<path d="M12 2.5v19M3.8 7.2l16.4 9.6M3.8 16.8l16.4-9.6M9.5 4l2.5 2.5L14.5 4M9.5 20l2.5-2.5 2.5 2.5"/>',
  scale: '<path d="M12 4v16M5 20h14M5 8h14M7 8l-3 7h6L7 8ZM17 8l-3 7h6l-3-7Z"/>',
  dollar: '<path d="M16.5 7c-1.3-1.3-6.5-1.8-6.5 1.2 0 3.6 7 2 7 5.6 0 3-5.2 3-7 1.2M12 4v2.5M12 17.5V20"/>',
  grip: '<circle cx="9" cy="7" r="1"/><circle cx="15" cy="7" r="1"/><circle cx="9" cy="12" r="1"/><circle cx="15" cy="12" r="1"/><circle cx="9" cy="17" r="1"/><circle cx="15" cy="17" r="1"/>',
};

/** Inline SVG icon (aria-hidden). Unknown names fall back to a dot. */
export function icon(name, cls = '') {
  const span = document.createElement('span');
  span.className = `tw-icon ${cls}`.trim();
  span.setAttribute('aria-hidden', 'true');
  span.innerHTML = `<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="1.75" stroke-linecap="round" stroke-linejoin="round">${P[name] ?? '<circle cx="12" cy="12" r="3"/>'}</svg>`;
  return span;
}
export const ICON_NAMES = Object.keys(P);

/**
 * Icon from a workspace's `icon` option: a name of this set, an SVG string, or a Node.
 * Falls back to a monogram of the title.
 */
export function workspaceIcon(iconOpt, title) {
  if (iconOpt instanceof Node) return iconOpt.cloneNode(true);
  if (typeof iconOpt === 'string' && P[iconOpt]) return icon(iconOpt);
  if (typeof iconOpt === 'string' && /^\s*<svg[\s>]/i.test(iconOpt)) {
    const span = document.createElement('span');
    span.className = 'tw-icon';
    span.setAttribute('aria-hidden', 'true');
    span.innerHTML = iconOpt;
    const s = span.querySelector('svg');
    if (s) { s.setAttribute('width', '18'); s.setAttribute('height', '18'); }
    return span;
  }
  const guess = /tour/i.test(title) ? 'tours' : /exerc/i.test(title) ? 'exercises' : /gloss/i.test(title) ? 'glossary'
    : /distil/i.test(title) ? 'column' : /ferm|lab/i.test(title) ? 'flask' : null;
  if (guess) return icon(guess);
  const span = document.createElement('span');
  span.className = 'tw-icon tw-icon--mono';
  span.setAttribute('aria-hidden', 'true');
  span.textContent = (title || '?').trim().charAt(0).toUpperCase();
  return span;
}

/** Icon-only button with an accessible name and tooltip. */
export function iconButton(name, label, attrs = {}) {
  return h('button', { type: 'button', class: `tw-iconbtn ${attrs.class ?? ''}`.trim(), 'aria-label': label,
    'data-tip': attrs.tip ?? label, ...Object.fromEntries(Object.entries(attrs).filter(([k]) => !['class', 'tip'].includes(k))) }, icon(name));
}

/** localStorage access that never throws. */
export const store = {
  get(key, fallback = null) {
    try { const v = localStorage.getItem(key); return v == null ? fallback : JSON.parse(v); } catch { return fallback; }
  },
  set(key, value) {
    try { localStorage.setItem(key, JSON.stringify(value)); return true; } catch { return false; }
  },
};

// ----------------------------------------------------------- clipboard
// The one clipboard helper of the twin (labs and learning UI import it too).
let manualCopy = null;
/** Registered by the shell (index.js): opens the "copy it yourself" dialog. */
export function setManualCopy(fn) { manualCopy = typeof fn === 'function' ? fn : null; }

/** Whether the page's permissions policy lets it write to the clipboard (true when unknown). */
export function clipboardAllowed() {
  try {
    const p = document.permissionsPolicy ?? document.featurePolicy;
    return typeof p?.allowsFeature === 'function' ? !!p.allowsFeature('clipboard-write') : true;
  } catch { return true; }
}

function execCopy(text) {
  let ta = null;
  try {
    ta = document.createElement('textarea');
    ta.value = text;
    ta.setAttribute('readonly', '');
    ta.setAttribute('aria-hidden', 'true');
    ta.tabIndex = -1;
    ta.style.cssText = 'position:fixed;left:-9999px;top:0;opacity:0;';
    const prev = document.activeElement;
    document.body.appendChild(ta);
    ta.select();
    const ok = document.execCommand('copy');
    prev?.focus?.({ preventScroll: true });
    return !!ok;
  } catch { return false; } finally { ta?.remove(); }
}

/**
 * Copy text to the clipboard from a user gesture.
 *   copyText(text, { manual = true, title = 'Copy the text' }) -> Promise<boolean>
 * Resolves true when the text is on the clipboard. Tries the Clipboard API
 * only when the permissions policy allows it (no console violation inside
 * sandboxed frames), then execCommand('copy'); when both fail and `manual` is
 * true, opens a dialog with the text selected for Ctrl+C / Cmd+C and resolves
 * false. Never throws.
 */
export async function copyText(text, { manual = true, title = 'Copy the text' } = {}) {
  const s = String(text ?? '');
  if (clipboardAllowed() && navigator.clipboard?.writeText) {
    try { await navigator.clipboard.writeText(s); return true; } catch { /* fall through */ }
  }
  if (execCopy(s)) return true;
  if (manual && manualCopy) { try { manualCopy(s, title); } catch (e) { console.error('[ui] manual copy dialog failed', e); } }
  return false;
}

/**
 * Whether a download link (<a download href="blob:...">) can work here: not in
 * a page with an opaque origin (a sandboxed frame without allow-same-origin;
 * file:// pages are fine) nor in a sandboxed frame without allow-downloads.
 */
export function canDownload() {
  try {
    // opaque origin: a sandboxed frame (a file:// page opened directly is fine)
    if (self.origin === 'null' && (location.protocol !== 'file:' || window.top !== window)) return false;
    const fe = window.frameElement; // null at top level or across origins
    if (fe?.hasAttribute?.('sandbox') && !fe.sandbox.contains('allow-downloads')) return false;
    return typeof URL.createObjectURL === 'function';
  } catch { return false; }
}
