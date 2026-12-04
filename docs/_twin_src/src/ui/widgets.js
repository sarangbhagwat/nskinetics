// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Shell widgets: modal dialogs (focus-trapped, Esc closes, focus returns),
// toasts, tooltips (any element with data-tip="..."), popovers, sortable
// tables and collapsible sections.
import { h, icon, nextId } from './dom.js';
import { compareValues } from './format.js';

const FOCUSABLE = 'a[href], button:not([disabled]), input:not([disabled]):not([type="hidden"]), select:not([disabled]), textarea:not([disabled]), [tabindex]:not([tabindex="-1"])';
const visible = (el) => !!(el.offsetWidth || el.offsetHeight || el.getClientRects().length);
export const focusables = (root) => [...root.querySelectorAll(FOCUSABLE)].filter((el) => visible(el) && !el.closest('[inert]'));

// ------------------------------------------------------------------ dialogs
export function createDialogs(layer, shell) {
  const stack = [];
  function open({ title, body, wide = false, onClose, label, className = '' }) {
    const previous = document.activeElement;
    const titleId = nextId('tw-dlg');
    const closeBtn = h('button', { type: 'button', class: 'tw-iconbtn tw-dialog__close', 'aria-label': 'Close dialog', 'data-tip': 'Close (Esc)' }, icon('close'));
    const dlg = h('div', { class: `tw-dialog${wide ? ' tw-dialog--wide' : ''} ${className}`.trim(), role: 'dialog', 'aria-modal': 'true',
      'aria-labelledby': title ? titleId : null, 'aria-label': title ? null : (label ?? 'Dialog'), tabindex: '-1' },
    h('header', { class: 'tw-dialog__head' }, h('h2', { id: titleId, class: 'tw-dialog__title', text: title ?? '' }), closeBtn),
    h('div', { class: 'tw-dialog__body' }, body));
    const backdrop = h('div', { class: 'tw-dialog-backdrop' }, dlg);
    let closed = false;
    const api = {
      el: dlg,
      close() {
        if (closed) return;
        closed = true;
        const i = stack.indexOf(api);
        if (i >= 0) stack.splice(i, 1);
        backdrop.remove();
        if (!stack.length) { shell.inert = false; shell.removeAttribute('aria-hidden'); }
        if (previous && previous.isConnected && typeof previous.focus === 'function') previous.focus();
        try { onClose?.(); } catch (e) { console.error(e); }
      },
    };
    closeBtn.addEventListener('click', () => api.close());
    backdrop.addEventListener('mousedown', (e) => { if (e.target === backdrop) api.close(); });
    dlg.addEventListener('keydown', (e) => {
      if (e.key === 'Escape') { e.stopPropagation(); e.preventDefault(); api.close(); return; }
      if (e.key !== 'Tab') return;
      const f = focusables(dlg);
      if (!f.length) { e.preventDefault(); dlg.focus(); return; }
      const first = f[0]; const last = f[f.length - 1];
      if (e.shiftKey && (document.activeElement === first || document.activeElement === dlg)) { e.preventDefault(); last.focus(); }
      else if (!e.shiftKey && document.activeElement === last) { e.preventDefault(); first.focus(); }
    });
    layer.appendChild(backdrop);
    shell.inert = true;
    shell.setAttribute('aria-hidden', 'true');
    stack.push(api);
    requestAnimationFrame(() => {
      const target = dlg.querySelector('[autofocus]') ?? focusables(dlg.querySelector('.tw-dialog__body'))[0] ?? closeBtn;
      target.focus({ preventScroll: true });
    });
    return api;
  }
  return { open, get count() { return stack.length; }, closeAll() { [...stack].reverse().forEach((d) => d.close()); } };
}

// ------------------------------------------------------------------- toasts
export function createToasts(region) {
  return function toast(message, kind = 'info') {
    // the same message already on screen: keep that one and restart its timer
    const same = [...region.children].find((x) => x.dataset.msg === `${kind}|${message}`);
    if (same) { same._restart?.(); return same._remove; }
    const ic = { good: 'check', warn: 'warning', bad: 'warning', info: 'info' }[kind] ?? 'info';
    const close = h('button', { type: 'button', class: 'tw-iconbtn tw-toast__close', 'aria-label': 'Dismiss' }, icon('close'));
    const el = h('div', { class: `tw-toast tw-toast--${kind}`, role: kind === 'bad' ? 'alert' : 'status', dataset: { msg: `${kind}|${message}` } },
      icon(ic, 'tw-toast__icon'), h('span', { class: 'tw-toast__msg', text: String(message) }), close);
    let t;
    const remove = () => { clearTimeout(t); el.remove(); };
    close.addEventListener('click', remove);
    el.addEventListener('mouseenter', () => clearTimeout(t));
    el.addEventListener('mouseleave', () => { t = setTimeout(remove, 2500); });
    region.appendChild(el);
    while (region.children.length > 4) region.firstElementChild.remove();
    el._restart = () => { clearTimeout(t); t = setTimeout(remove, kind === 'bad' ? 8000 : 4500); };
    el._remove = remove;
    el._restart();
    return remove;
  };
}

// ----------------------------------------------------------------- tooltips
export function createTooltips(root, tipEl) {
  let current = null; let timer = 0;
  const id = tipEl.id || (tipEl.id = nextId('tw-tip'));
  function place(target) {
    const r = target.getBoundingClientRect();
    tipEl.style.left = '0px'; tipEl.style.top = '0px';
    const tw = tipEl.offsetWidth; const th = tipEl.offsetHeight;
    const vw = window.innerWidth; const vh = window.innerHeight;
    let top = r.bottom + 8;
    if (top + th > vh - 4) top = Math.max(4, r.top - th - 8);
    let left = r.left + r.width / 2 - tw / 2;
    left = Math.max(6, Math.min(left, vw - tw - 6));
    tipEl.style.left = `${Math.round(left)}px`; tipEl.style.top = `${Math.round(top)}px`;
  }
  function show(target) {
    const text = target.getAttribute('data-tip');
    if (!text) return;
    current = target;
    tipEl.replaceChildren();
    const title = target.getAttribute('data-tip-title');
    if (title) tipEl.appendChild(h('strong', { class: 'tw-tooltip__title', text: title }));
    tipEl.appendChild(h('span', { text }));
    tipEl.hidden = false;
    place(target);
    if (target.getAttribute('aria-label') !== text && !target.hasAttribute('aria-describedby')) {
      target.setAttribute('aria-describedby', id);
      target.dataset.twDescribed = '1';
    }
  }
  function hide() {
    clearTimeout(timer);
    if (current?.dataset.twDescribed) { current.removeAttribute('aria-describedby'); delete current.dataset.twDescribed; }
    current = null;
    tipEl.hidden = true;
  }
  root.addEventListener('pointerover', (e) => {
    const t = e.target.closest?.('[data-tip]');
    if (!t || t === current) return;
    clearTimeout(timer);
    if (e.pointerType === 'touch') return;
    timer = setTimeout(() => show(t), current ? 60 : 400);
  });
  root.addEventListener('pointerout', (e) => {
    const t = e.target.closest?.('[data-tip]');
    if (t && !t.contains(e.relatedTarget)) hide();
  });
  root.addEventListener('focusin', (e) => {
    const t = e.target.closest?.('[data-tip]');
    if (t && t.matches(':focus-visible')) { clearTimeout(timer); timer = setTimeout(() => show(t), 150); }
  });
  root.addEventListener('focusout', hide);
  root.addEventListener('pointerdown', hide);
  window.addEventListener('scroll', hide, true);
  window.addEventListener('keydown', (e) => { if (e.key === 'Escape' && current) hide(); }, true);
  return { hide };
}

// ----------------------------------------------------------------- popovers
/** Anchor-positioned popover; closes on outside click / Esc; returns {close()}. */
export function openPopover(anchor, content, { onClose, align = 'end', label } = {}) {
  const pop = h('div', { class: 'tw-popover', role: 'dialog', 'aria-label': label ?? 'Menu', tabindex: '-1' }, content);
  document.body.appendChild(pop);
  const app = anchor.closest('.tw-root');
  if (app) app.appendChild(pop);
  const r = anchor.getBoundingClientRect();
  const pw = pop.offsetWidth;
  let left = align === 'end' ? r.right - pw : r.left;
  left = Math.max(6, Math.min(left, window.innerWidth - pw - 6));
  pop.style.left = `${left}px`;
  pop.style.top = `${Math.min(r.bottom + 6, window.innerHeight - 40)}px`;
  pop.style.maxHeight = `${window.innerHeight - r.bottom - 16}px`;
  anchor.setAttribute('aria-expanded', 'true');
  let closed = false;
  const close = (refocus = true) => {
    if (closed) return;
    closed = true;
    pop.remove();
    anchor.setAttribute('aria-expanded', 'false');
    document.removeEventListener('pointerdown', outside, true);
    if (refocus) anchor.focus();
    onClose?.();
  };
  const outside = (e) => { if (!pop.contains(e.target) && !anchor.contains(e.target)) close(false); };
  document.addEventListener('pointerdown', outside, true);
  pop.addEventListener('keydown', (e) => {
    if (e.key === 'Escape') { e.preventDefault(); e.stopPropagation(); close(); }
    if (e.key === 'Tab') {
      const f = focusables(pop);
      if (!f.length) return;
      if (e.shiftKey && document.activeElement === f[0]) { e.preventDefault(); close(); }
      else if (!e.shiftKey && document.activeElement === f[f.length - 1]) { e.preventDefault(); close(); }
    }
  });
  requestAnimationFrame(() => (focusables(pop)[0] ?? pop).focus());
  return { close, el: pop };
}

// ---------------------------------------------------------- sortable tables
/**
 * Build a sortable table.
 * columns: [{key, label, units?, get(row), render?(row) -> Node|string, num?: bool,
 *            sortable?: true, className?, title?}]
 * opts: {rows, sortKey, sortDir (1 | -1), onRowClick(row), rowKey(row), caption,
 *        selectedKey, rowLabel(row) (accessible name of a clickable row), dense}
 * Returns {el, update(rows), setSort(key, dir)}.
 */
export function sortableTable(columns, opts) {
  let rows = opts.rows ?? [];
  let sortKey = opts.sortKey ?? null;
  let sortDir = opts.sortDir ?? -1;
  const table = h('table', { class: `tw-table${opts.dense ? ' tw-table--dense' : ''}` });
  if (opts.caption) table.appendChild(h('caption', { class: 'tw-sr', text: opts.caption }));
  const thead = h('thead');
  const tbody = h('tbody');
  table.append(thead, tbody);
  function head() {
    const tr = h('tr');
    for (const c of columns) {
      const th = h('th', { scope: 'col', class: `${c.num ? 'is-num ' : ''}${c.className ?? ''}`.trim(), title: c.title ?? null });
      const label = [h('span', { class: 'tw-th__label', text: c.label }), c.units ? h('span', { class: 'tw-th__units', text: c.units }) : null];
      if (c.sortable === false) th.append(...label.filter(Boolean));
      else {
        const active = sortKey === c.key;
        th.setAttribute('aria-sort', active ? (sortDir > 0 ? 'ascending' : 'descending') : 'none');
        const btn = h('button', { type: 'button', class: `tw-th__btn${active ? ' is-active' : ''}`,
          on: { click: () => { if (sortKey === c.key) sortDir = -sortDir; else { sortKey = c.key; sortDir = c.num ? -1 : 1; } render(); } } },
        ...label.filter(Boolean), icon(active ? (sortDir > 0 ? 'sortAsc' : 'sortDesc') : 'sort', 'tw-th__icon'));
        th.appendChild(btn);
      }
      tr.appendChild(th);
    }
    thead.replaceChildren(tr);
  }
  function render() {
    head();
    const col = columns.find((c) => c.key === sortKey);
    const sorted = col ? [...rows].sort((a, b) => compareValues(col.get(a), col.get(b), sortDir)) : rows;
    const frag = document.createDocumentFragment();
    for (const r of sorted) {
      const key = opts.rowKey?.(r);
      const tr = h('tr', { class: key != null && key === opts.selectedKey ? 'is-selected' : null });
      if (opts.onRowClick) {
        tr.classList.add('is-clickable');
        tr.tabIndex = 0;
        tr.setAttribute('aria-label', opts.rowLabel?.(r) ?? null);
        tr.addEventListener('click', (e) => { if (!e.target.closest('button, a, input, select')) opts.onRowClick(r, e); });
        tr.addEventListener('keydown', (e) => {
          if (e.target !== tr) return;
          if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); opts.onRowClick(r, e); }
          else if (e.key === 'ArrowDown') { e.preventDefault(); tr.nextElementSibling?.focus(); }
          else if (e.key === 'ArrowUp') { e.preventDefault(); tr.previousElementSibling?.focus(); }
        });
      }
      for (const c of columns) {
        const v = c.render ? c.render(r) : c.get(r);
        const td = h(c.header ? 'th' : 'td', { class: `${c.num ? 'is-num ' : ''}${c.className ?? ''}`.trim(), scope: c.header ? 'row' : null });
        if (v instanceof Node) td.appendChild(v); else td.textContent = v ?? '';
        tr.appendChild(td);
      }
      frag.appendChild(tr);
    }
    tbody.replaceChildren(frag);
    opts.onSort?.(sortKey, sortDir, sorted);
  }
  render();
  const wrap = h('div', { class: 'tw-tablewrap' }, table);
  return {
    el: wrap,
    table,
    update(newRows, newOpts = {}) { rows = newRows; Object.assign(opts, newOpts); render(); },
    setSort(key, dir) { sortKey = key; sortDir = dir; render(); },
    get sorted() { const col = columns.find((c) => c.key === sortKey); return col ? [...rows].sort((a, b) => compareValues(col.get(a), col.get(b), sortDir)) : rows; },
  };
}

// ----------------------------------------------------- collapsible section
/** Section with a heading button that expands/collapses its body. */
export function section(title, body, { open = true, id, extra, level = 3, onToggle } = {}) {
  const bodyId = nextId('tw-sec');
  const btn = h('button', { type: 'button', class: 'tw-sec__toggle', 'aria-expanded': String(open), 'aria-controls': bodyId },
    icon('chevronDown', 'tw-sec__chev'), h('span', { text: title }));
  const head = h(`h${level}`, { class: 'tw-sec__head' }, btn);
  const wrap = h('section', { class: `tw-sec${open ? '' : ' is-collapsed'}`, dataset: id ? { sec: id } : {} },
    h('div', { class: 'tw-sec__bar' }, head, extra ?? null),
    h('div', { class: 'tw-sec__body', id: bodyId, hidden: !open }, body));
  btn.addEventListener('click', () => {
    const now = btn.getAttribute('aria-expanded') !== 'true';
    btn.setAttribute('aria-expanded', String(now));
    wrap.classList.toggle('is-collapsed', !now);
    wrap.querySelector('.tw-sec__body').hidden = !now;
    onToggle?.(now);
  });
  return wrap;
}

/** Key/value grid (<dl>) of [label, value(Node|string), tip?] rows. */
export function kv(rows, cls = '') {
  const dl = h('dl', { class: `tw-kv ${cls}`.trim() });
  for (const r of rows) {
    if (!r) continue;
    const [k, v, tip] = r;
    dl.append(h('dt', { 'data-tip': tip ?? null, tabindex: tip ? '0' : null, class: tip ? 'has-tip' : null, text: k }),
      h('dd', {}, v instanceof Node ? v : String(v ?? '—')));
  }
  return dl;
}

/** Status pill: tone good | warn | bad | neutral | accent. */
export const pill = (text, tone = 'neutral', tip) => h('span', { class: `tw-pill tw-pill--${tone}`, 'data-tip': tip ?? null, tabindex: tip ? '0' : null, text });

/** Mono tag label like an instrument tag. */
export const tag = (text) => h('span', { class: 'tw-tag', text });

// ------------------------------------------------------------------ deltas
const ARROW = {
  1: '<svg viewBox="0 0 10 10" width="9" height="9" aria-hidden="true"><path d="M5 1.5 9 8H1z" fill="currentColor"/></svg>',
  '-1': '<svg viewBox="0 0 10 10" width="9" height="9" aria-hidden="true"><path d="M5 8.5 1 2h8z" fill="currentColor"/></svg>',
  0: '<svg viewBox="0 0 10 10" width="9" height="9" aria-hidden="true"><path d="M1.5 5h7" stroke="currentColor" stroke-width="1.6"/></svg>',
};
/**
 * Delta badge of `d` (format.delta result): arrow shape (up/down/flat) +
 * signed value + tone class; `fmt(abs)` formats the absolute difference.
 */
export function deltaEl(d, fmt, { units = '', vs = '', relative = true } = {}) {
  if (!d) return h('span', { class: 'tw-delta tw-delta--none', text: '—' });
  const absTxt = d.sign === 0 ? '±0' : `${d.abs > 0 ? '+' : '−'}${fmt(Math.abs(d.abs))}`;
  const rel = relative && d.rel != null && d.sign !== 0 && Number.isFinite(d.rel) ? ` (${d.rel > 0 ? '+' : '−'}${Math.abs(d.rel * 100) >= 10 ? Math.abs(d.rel * 100).toFixed(0) : Math.abs(d.rel * 100).toFixed(1)} %)` : '';
  const word = d.tone === 'good' ? 'better' : d.tone === 'bad' ? 'worse' : 'change';
  const el = h('span', { class: `tw-delta tw-delta--${d.tone}`, 'aria-label': `${absTxt}${units ? ` ${units}` : ''}${rel} ${vs ? `vs ${vs}` : ''}, ${word}`.trim() });
  el.append(h('span', { class: 'tw-delta__arrow', html: ARROW[d.sign] }), h('span', { text: `${absTxt}${units ? ` ${units}` : ''}${rel}` }));
  // shape cue besides colour: a tick for better, a warning triangle for worse
  if (d.sign !== 0 && (d.tone === 'good' || d.tone === 'bad')) el.append(icon(d.tone === 'good' ? 'check' : 'warning', 'tw-delta__cue'));
  return el;
}
