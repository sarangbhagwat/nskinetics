// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Streams workspace: the full stream table of the active scenario with
// filters, column choice, sorting, and copy/download as CSV or TSV.
import { h, icon, nextId, store } from './dom.js';
import { sortableTable, openPopover } from './widgets.js';
import { num, toDelimited, PHASE_LABEL, ROLE_LABEL } from './format.js';
import { streamTableRows, streamColumns } from './metrics.js';

/** Copy text to the clipboard; resolves true on success. Never throws. */
export async function copyText(text) {
  try {
    if (navigator.clipboard?.writeText) { await navigator.clipboard.writeText(text); return true; }
  } catch { /* fall through to execCommand */ }
  try {
    const ta = document.createElement('textarea');
    ta.value = text;
    ta.setAttribute('readonly', '');
    ta.style.position = 'fixed'; ta.style.opacity = '0';
    document.body.appendChild(ta);
    ta.select();
    const ok = document.execCommand('copy');
    ta.remove();
    return ok;
  } catch { return false; }
}

export function mountStreams(el, ctx, ui) {
  const { bus, state, data } = ctx;
  const { base, comps } = streamColumns(data.raw);
  const DEFAULT_COLS = ['id', 'source', 'sink', 'phase', 'F_mass', 'T_C', 'P_bar'];
  let visible = new Set(store.get('tw.streams.cols', DEFAULT_COLS));
  let sort = store.get('tw.streams.sort', { key: 'F_mass', dir: -1 });

  const q = h('input', { type: 'search', class: 'tw-input', placeholder: 'Filter: id, name, unit tag…', id: nextId('tw-sq'), autocomplete: 'off', spellcheck: false });
  const roleSel = h('select', { class: 'tw-select', id: nextId('tw-rs') }, h('option', { value: '', text: 'All roles' }),
    ...Object.entries(ROLE_LABEL).map(([k, v]) => h('option', { value: k, text: v })));
  const phaseSel = h('select', { class: 'tw-select', id: nextId('tw-ps') }, h('option', { value: '', text: 'All phases' }),
    ...Object.entries(PHASE_LABEL).map(([k, v]) => h('option', { value: k, text: v })));
  const areaSel = h('select', { class: 'tw-select', id: nextId('tw-as') }, h('option', { value: '', text: 'All areas' }),
    ...data.areas.map((a) => h('option', { value: a.id, text: `${a.code} ${a.name}` })));
  const flowing = h('input', { type: 'checkbox', id: nextId('tw-fl'), checked: true });
  const colsBtn = h('button', { type: 'button', class: 'tw-btn tw-btn--sm', 'aria-haspopup': 'dialog', 'aria-expanded': 'false' }, icon('table'), h('span', { text: 'Columns' }));
  const copyCsv = h('button', { type: 'button', class: 'tw-btn tw-btn--primary tw-btn--sm', 'data-tip': 'Copy the filtered table as comma-separated values' }, icon('copy'), h('span', { text: 'Copy CSV' }));
  const copyTsv = h('button', { type: 'button', class: 'tw-btn tw-btn--sm', 'data-tip': 'Copy as tab-separated values: pastes straight into a spreadsheet' }, icon('copy'), h('span', { text: 'Copy TSV' }));
  const dl = h('a', { class: 'tw-btn tw-btn--ghost tw-btn--sm', href: '#', 'data-tip': 'Download as a .csv file (may be blocked inside some viewers; Copy always works)' }, icon('download'), h('span', { text: 'Download' }));
  const count = h('p', { class: 'tw-count', 'aria-live': 'polite' });
  const tableHost = h('div', { class: 'tw-streamtable' });

  el.classList.add('tw-ws--fill');
  el.append(h('div', { class: 'tw-ws__pad' },
    h('div', { class: 'tw-filters', role: 'search' },
      h('label', { class: 'tw-sr', for: q.id, text: 'Filter streams' }),
      h('div', { class: 'tw-inputwrap' }, icon('search'), q),
      h('div', { class: 'tw-filters__row' },
        h('label', { class: 'tw-sr', for: roleSel.id, text: 'Role' }), roleSel,
        h('label', { class: 'tw-sr', for: phaseSel.id, text: 'Phase' }), phaseSel,
        h('label', { class: 'tw-sr', for: areaSel.id, text: 'Area' }), areaSel),
      h('div', { class: 'tw-filters__row' },
        h('label', { class: 'tw-check', for: flowing.id }, flowing, h('span', { text: 'With flow only' })),
        h('span', { class: 'tw-grow' }), colsBtn)),
    h('div', { class: 'tw-actions' }, copyCsv, copyTsv, dl),
    count), tableHost);

  let rows = [];
  let shown = [];
  let table = null;
  let lastUrl = null;

  const columns = () => [...base, ...comps].filter((c) => visible.has(c.key) || c.key === 'id');
  function tableColumns() {
    return columns().map((c) => {
      if (c.key === 'id') {
        return { key: 'id', label: 'Stream', header: true, get: (r) => r.name || r.label || r.id,
          render: (r) => h('span', { class: 'tw-streamname' }, h('span', { class: 'tw-tag tw-tag--stream', text: r.label || '—' }), r.name ? h('span', { text: r.name }) : null) };
      }
      if (c.key === 'phase') return { ...c, render: (r) => (r.phase ? h('span', { class: `tw-phase tw-phase--${r.phase}`, text: PHASE_LABEL[r.phase] }) : h('span', { class: 'tw-muted', text: '—' })) };
      if (c.key === 'role') return { ...c, render: (r) => h('span', { class: `tw-role tw-role--${r.role}`, text: ROLE_LABEL[r.role] }) };
      if (c.key === 'source' || c.key === 'sink') return { ...c, render: (r) => (c.get(r) ? h('span', { class: 'tw-mono', text: c.get(r) }) : h('span', { class: 'tw-muted', text: 'boundary' })) };
      if (c.text) return c;
      return { ...c, num: true, render: (r) => { const v = c.get(r); return v == null ? '—' : num(v, c.spec); } };
    });
  }

  function filter() {
    const text = q.value.trim().toLowerCase();
    shown = rows.filter((r) => (!roleSel.value || r.role === roleSel.value)
      && (!phaseSel.value || r.phase === phaseSel.value)
      && (!areaSel.value || r.areas.includes(areaSel.value))
      && (!flowing.checked || r.F_mass > 0)
      && (!text || [r.id, r.label, r.name, r.sourceLabel, r.sinkLabel].some((x) => String(x).toLowerCase().includes(text))));
    return shown;
  }

  function render() {
    rows = streamTableRows(data.raw, state.scenario);
    filter();
    const cols = tableColumns();
    if (!cols.find((c) => c.key === sort.key)) sort = { key: 'F_mass', dir: -1 };
    const sel = state.selection?.type === 'stream' ? state.selection.id : null;
    table = sortableTable(cols, { rows: shown, sortKey: sort.key, sortDir: sort.dir, dense: true,
      rowKey: (r) => r.id, selectedKey: sel,
      onRowClick: (r) => ui.select({ type: 'stream', id: r.id }),
      rowLabel: (r) => `Inspect stream ${r.name || r.label || r.id}`,
      onSort: (key, dir) => { sort = { key, dir }; store.set('tw.streams.sort', sort); },
      caption: `Streams of scenario ${data.scenario().label}` });
    tableHost.replaceChildren(table.el);
    count.textContent = `${shown.length} of ${rows.length} streams · ${data.scenario().label}`;
    refreshDownload();
  }

  function exportText(sep) {
    const cols = columns();
    const exportCols = cols.map((c) => ({ label: c.units ? `${c.label} (${c.units})` : c.label, get: c.key === 'id' ? (r) => r.id : c.get }));
    if (cols.find((c) => c.key === 'id')) exportCols.splice(1, 0, { label: 'Name', get: (r) => r.name });
    const seen = new Set();
    const uniq = exportCols.filter((c) => (seen.has(c.label) ? false : seen.add(c.label)));
    return toDelimited(table ? table.sorted : shown, uniq, sep);
  }
  function refreshDownload() {
    try {
      if (lastUrl) URL.revokeObjectURL(lastUrl);
      const blob = new Blob([exportText(',')], { type: 'text/csv' });
      lastUrl = URL.createObjectURL(blob);
      dl.href = lastUrl;
      dl.download = `streams_${state.scenario}.csv`;
      dl.hidden = false;
    } catch {
      dl.hidden = true;
    }
  }
  async function doCopy(sep) {
    const text = exportText(sep);
    const ok = await copyText(text);
    if (ok) ui.toast(`Copied ${shown.length} streams as ${sep === ',' ? 'CSV' : 'TSV'}.`, 'good');
    else {
      const ta = h('textarea', { class: 'tw-copyarea', readonly: true, rows: '12', 'aria-label': 'Table text' });
      ta.value = text;
      ui.openDialog({ title: 'Copy the table', body: h('div', {}, h('p', { text: 'This window does not allow clipboard access. Select the text below and copy it with Ctrl+C (Cmd+C on a Mac).' }), ta) });
      requestAnimationFrame(() => ta.select());
    }
  }
  copyCsv.addEventListener('click', () => doCopy(','));
  copyTsv.addEventListener('click', () => doCopy('\t'));

  colsBtn.addEventListener('click', () => {
    const mk = (c) => {
      const id = nextId('tw-col');
      const cb = h('input', { type: 'checkbox', id, checked: visible.has(c.key) || c.key === 'id', disabled: c.key === 'id' });
      cb.addEventListener('change', () => { if (cb.checked) visible.add(c.key); else visible.delete(c.key); store.set('tw.streams.cols', [...visible]); render(); });
      return h('label', { class: 'tw-check', for: id }, cb, h('span', { text: c.units ? `${c.label} (${c.units})` : c.label }));
    };
    const present = new Set(rows.flatMap((r) => Object.keys(r.comp)));
    const body = h('div', { class: 'tw-colpick' },
      h('fieldset', {}, h('legend', { text: 'Stream data' }), ...base.map(mk)),
      h('fieldset', {}, h('legend', { text: 'Component flows' }), ...comps.filter((c) => present.has(c.chem)).map(mk)),
      h('button', { type: 'button', class: 'tw-btn tw-btn--sm', on: { click: () => { visible = new Set(DEFAULT_COLS); store.set('tw.streams.cols', [...visible]); render(); pop.close(); } } }, 'Reset columns'));
    const pop = openPopover(colsBtn, body, { label: 'Choose columns', align: 'end' });
  });

  let t = 0;
  q.addEventListener('input', () => { clearTimeout(t); t = setTimeout(render, 100); });
  for (const s of [roleSel, phaseSel, areaSel, flowing]) s.addEventListener('change', render);
  bus.on('state:scenario', render);
  bus.on('state:selection', ({ value }) => {
    if (!table) return;
    for (const tr of table.table.tBodies[0].rows) tr.classList.remove('is-selected');
    if (value?.type === 'stream') {
      const i = table.sorted.findIndex((r) => r.id === value.id);
      if (i >= 0) table.table.tBodies[0].rows[i]?.classList.add('is-selected');
    }
  });
  render();
}
