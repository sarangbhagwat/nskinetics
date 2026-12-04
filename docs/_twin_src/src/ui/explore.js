// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Explore workspace: a first-time intro and a searchable index of areas,
// units and named streams. Clicking selects and asks the camera to focus.
import { h, icon, store, nextId } from './dom.js';
import { pill } from './widgets.js';
import { num, streamName, ROLE_LABEL, lowerName } from './format.js';
import { KIND_INFO } from '../content/units.js';
import { areaCosts, unitTag } from './metrics.js';

const norm = (s) => String(s ?? '').toLowerCase().normalize('NFKD').replace(/[̀-ͯ]/g, '');

/**
 * "N units · X M$", or, when the area has no installed cost in this scenario
 * because none of its units is sized (idle, bypassed or passing flow through
 * at zero cost), "idle in this scenario (not built)".
 */
export function areaMeta(a, cost, sc) {
  const n = `${a.units.length} unit${a.units.length === 1 ? '' : 's'}`;
  if (cost > 0) return `${n} · ${num(cost / 1e6, 'sig2')} M$`;
  const working = a.units.filter((id) => sc.units?.[id]?.active && !sc.units[id].extra?.bypassed && sc.units[id].installed_cost > 0).length;
  if (working === 0) return `${n} · idle in this scenario (not built)`;
  return `${n} · no equipment cost`;
}

export function mountExplore(el, ctx, ui) {
  const { bus, state, setState, data } = ctx;
  const hours = data.meta.operating_hours;
  const open = new Set(store.get('tw.explore.open', []));
  let introOpen = !store.get('tw.explore.introClosed', false);

  // ------------------------------------------------------------------ intro
  const intro = h('section', { class: 'tw-intro' });
  function renderIntro() {
    const sc = data.scenario();
    const corn = data.streams.find((s) => s.role === 'feed' && sc.streams[s.id]?.phase === 's');
    const cornFlow = corn ? sc.streams[corn.id].F_mass : null;
    const prods = data.streams.filter((s) => s.role === 'product' && sc.streams[s.id]?.F_mass > 0);
    const toggle = h('button', { type: 'button', class: 'tw-intro__toggle', 'aria-expanded': String(introOpen) },
      icon(introOpen ? 'chevronDown' : 'chevronRight'), h('span', { text: 'What am I looking at?' }));
    toggle.addEventListener('click', () => { introOpen = !introOpen; store.set('tw.explore.introClosed', !introOpen); renderIntro(); });
    intro.replaceChildren(toggle);
    if (!introOpen) return;
    const feedText = cornFlow ? `It takes in ${num(cornFlow / 1e3, 'sig3')} t/h of ${lowerName(corn.name ?? 'corn')} (${num((cornFlow * hours) / 1e6, '0f')} kt per year)` : 'It takes in corn';
    const makes = `makes ${prods.map((p) => lowerName(p.name ?? p.id)).join(', ')}`;
    if (ui.has3D === false) {
      // no 3D view: say what works instead of describing a view that is not there
      intro.appendChild(h('div', { class: 'tw-intro__body' },
        h('p', { text: `A corn dry-grind biorefinery. ${feedText} and ${makes}. The 3D view is not available here, so browse the plant from this list.` }),
        h('ul', { class: 'tw-intro__list' },
          h('li', {}, h('strong', { text: 'Areas and units' }), ' are listed below in process order: grain handling, cooking, fermentation, distillation, drying, utilities. Search by tag, name or stream.'),
          h('li', {}, h('strong', { text: 'Click' }), ' a unit or an area to read its balances, sizes and costs in the inspector; from there, follow its streams.'),
          h('li', {}, h('strong', { text: 'Tours' }), ' run as narrated walkthroughs: the text, the numbers and the questions are all there.'),
          h('li', {}, h('strong', { text: 'Streams' }), ' and ', h('strong', { text: 'Economics' }), ' have the full tables and charts.'))));
      return;
    }
    intro.appendChild(h('div', { class: 'tw-intro__body' },
      h('p', { text: `A corn dry-grind biorefinery laid out in 3D. ${feedText} and ${makes}.` }),
      h('ul', { class: 'tw-intro__list' },
        h('li', {}, h('strong', { text: 'Equipment' }), ' sits on its process area\'s pad, in process order: grain handling, cooking, fermentation, distillation, drying, utilities.'),
        h('li', {}, h('strong', { text: 'Pipes' }), ' are the simulated streams. Turn on flow animation to see which way they run.'),
        h('li', {}, h('strong', { text: 'Colour by' }), ' paints temperature, flow, composition or cost onto the plant.'),
        h('li', {}, h('strong', { text: 'Click' }), ' anything to read its balances, sizes and costs in the inspector.')),
      h('p', { class: 'tw-muted', text: 'Drag to orbit, scroll to zoom, right-drag to pan. Press H for the home view.' })));
  }
  bus.on('ui:scene', renderIntro); // the scene state is known only after attachScene

  // ---------------------------------------------------------------- filters
  const searchId = nextId('tw-q');
  const search = h('input', { type: 'search', id: searchId, class: 'tw-input', placeholder: 'Search tag, name, stream…', autocomplete: 'off', spellcheck: false });
  const activeOnly = h('input', { type: 'checkbox', id: nextId('tw-cb') });
  const kinds = [...new Set(data.units.map((u) => u.kind))].sort((a, b) => (KIND_INFO[a]?.title ?? a).localeCompare(KIND_INFO[b]?.title ?? b));
  const kindSel = h('select', { class: 'tw-select', id: nextId('tw-k') }, h('option', { value: '', text: 'All kinds' }),
    ...kinds.map((k) => h('option', { value: k, text: KIND_INFO[k]?.title ?? k })));
  const count = h('p', { class: 'tw-count', 'aria-live': 'polite' });
  const filters = h('div', { class: 'tw-filters', role: 'search' },
    h('label', { class: 'tw-sr', for: searchId, text: 'Search units and streams' }),
    h('div', { class: 'tw-inputwrap' }, icon('search'), search),
    h('div', { class: 'tw-filters__row' },
      h('label', { class: 'tw-sr', for: kindSel.id, text: 'Equipment kind' }), kindSel,
      h('label', { class: 'tw-check', for: activeOnly.id }, activeOnly, h('span', { text: 'Active only' }))),
    count);

  const list = h('div', { class: 'tw-index' });
  el.append(h('div', { class: 'tw-ws__pad' }, intro, filters), list);

  // ------------------------------------------------------------------ list
  const unitMatches = (u, q) => !q || [u.id, u.label, u.name, u.cls, KIND_INFO[u.kind]?.title, u.kind].some((x) => norm(x).includes(q));
  function render() {
    const q = norm(search.value.trim());
    const sc = data.scenario();
    const costs = areaCosts(data.raw, state.scenario);
    const sel = state.selection;
    list.replaceChildren();
    let nUnits = 0; let nStreams = 0;
    const areasBox = h('div', { class: 'tw-index__group' }, h('h3', { class: 'tw-index__head', text: 'Areas and units' }));
    for (const a of data.areas) {
      const areaHit = q && [a.name, a.code, a.id].some((x) => norm(x).includes(q));
      const units = a.units.map((id) => data.unit(id)).filter((u) => u
        && (!kindSel.value || u.kind === kindSel.value)
        && (!activeOnly.checked || sc.units[u.id]?.active !== false)
        && (areaHit || unitMatches(u, q)));
      if (!units.length && !(areaHit && !kindSel.value)) continue;
      nUnits += units.length;
      const expanded = !!q || !!kindSel.value || open.has(a.id);
      const cost = costs.areas.find((r) => r.area === a.id)?.installed;
      const listId = nextId('tw-ar');
      const toggle = h('button', { type: 'button', class: 'tw-index__toggle', 'aria-expanded': String(expanded), 'aria-controls': listId,
        'aria-label': `${expanded ? 'Collapse' : 'Expand'} ${a.name}` }, icon(expanded ? 'chevronDown' : 'chevronRight'));
      toggle.addEventListener('click', () => { if (open.has(a.id)) open.delete(a.id); else open.add(a.id); store.set('tw.explore.open', [...open]); render(); });
      const areaBtn = h('button', { type: 'button', class: `tw-index__area${sel?.type === 'area' && sel.id === a.id ? ' is-current' : ''}`,
        'aria-current': sel?.type === 'area' && sel.id === a.id ? 'true' : null, dataset: { sel: `area:${a.id}` },
        on: { click: () => ui.select({ type: 'area', id: a.id }), pointerenter: () => setState({ hover: { type: 'area', id: a.id } }), pointerleave: () => setState({ hover: null }) } },
      h('span', { class: 'tw-index__code', text: a.code }),
      h('span', { class: 'tw-index__name', text: a.name }),
      h('span', { class: 'tw-index__meta', text: areaMeta(a, cost, sc) }));
      const row = h('div', { class: 'tw-index__arearow' }, toggle, areaBtn);
      const ul = h('ul', { class: 'tw-index__units', id: listId, hidden: !expanded });
      for (const u of units) {
        const st = sc.units[u.id];
        const idle = st?.active === false;
        const cur = sel?.type === 'unit' && sel.id === u.id;
        ul.appendChild(h('li', {}, h('button', { type: 'button', class: `tw-index__unit${cur ? ' is-current' : ''}${idle ? ' is-idle' : ''}`, 'aria-current': cur ? 'true' : null, dataset: { sel: `unit:${u.id}` },
          on: { click: () => ui.select({ type: 'unit', id: u.id }), pointerenter: () => setState({ hover: { type: 'unit', id: u.id } }), pointerleave: () => setState({ hover: null }), focus: () => setState({ hover: { type: 'unit', id: u.id } }), blur: () => setState({ hover: null }) } },
        h('span', { class: 'tw-tag', text: unitTag(data.raw, u.id) }),
        h('span', { class: 'tw-index__uname' }, h('span', { text: u.name ?? u.label }), h('span', { class: 'tw-index__kind', text: KIND_INFO[u.kind]?.title ?? u.kind })),
        idle ? pill('Idle', 'neutral') : null)));
      }
      areasBox.append(row, ul);
    }
    list.appendChild(areasBox);

    // named streams by role
    const roles = ['feed', 'product', 'waste', 'utility', 'internal'];
    const streamsBox = h('div', { class: 'tw-index__group' }, h('h3', { class: 'tw-index__head', text: 'Named streams' }));
    for (const role of roles) {
      const items = data.streams.filter((s) => s.role === role && (s.name || role !== 'internal')
        && (!activeOnly.checked || sc.streams[s.id]?.F_mass > 0)
        && (!kindSel.value)
        && (!q || [s.id, s.label, s.name].some((x) => norm(x).includes(q))));
      if (!items.length) continue;
      nStreams += items.length;
      const key = `streams:${role}`;
      const expanded = !!q || open.has(key);
      const listId = nextId('tw-sr');
      const t = h('button', { type: 'button', class: 'tw-index__toggle tw-index__toggle--wide', 'aria-expanded': String(expanded), 'aria-controls': listId },
        icon(expanded ? 'chevronDown' : 'chevronRight'), h('span', { class: `tw-role tw-role--${role}`, text: ROLE_LABEL[role] }), h('span', { class: 'tw-index__meta', text: `${items.length}` }));
      t.addEventListener('click', () => { if (open.has(key)) open.delete(key); else open.add(key); store.set('tw.explore.open', [...open]); render(); });
      const ul = h('ul', { class: 'tw-index__units', id: listId, hidden: !expanded });
      for (const s of items.sort((a, b) => (sc.streams[b.id]?.F_mass ?? 0) - (sc.streams[a.id]?.F_mass ?? 0))) {
        const f = sc.streams[s.id]?.F_mass ?? 0;
        const cur = sel?.type === 'stream' && sel.id === s.id;
        ul.appendChild(h('li', {}, h('button', { type: 'button', class: `tw-index__unit${cur ? ' is-current' : ''}${f > 0 ? '' : ' is-idle'}`, 'aria-current': cur ? 'true' : null, dataset: { sel: `stream:${s.id}` },
          on: { click: () => ui.select({ type: 'stream', id: s.id }), pointerenter: () => setState({ hover: { type: 'stream', id: s.id } }), pointerleave: () => setState({ hover: null }) } },
        h('span', { class: 'tw-tag tw-tag--stream', text: s.label || '—' }),
        h('span', { class: 'tw-index__uname' }, h('span', { text: streamName(s) }), h('span', { class: 'tw-index__kind', text: f > 0 ? `${num(f / 1e3, 'sig3')} t/h` : 'no flow' })))));
      }
      streamsBox.append(h('div', { class: 'tw-index__arearow' }, t), ul);
    }
    list.appendChild(streamsBox);
    const filtered = q || kindSel.value || activeOnly.checked;
    count.textContent = filtered ? `${nUnits} units and ${nStreams} streams match.` : `${data.units.length} units in ${data.areas.length} areas, ${data.streams.length} streams.`;
    if (filtered && !nUnits && !nStreams) list.appendChild(h('p', { class: 'tw-empty', text: 'Nothing matches. Try a tag such as D201, a name such as "beer column", or clear the filters.' }));
  }
  let t = 0;
  search.addEventListener('input', () => { clearTimeout(t); t = setTimeout(render, 80); });
  search.addEventListener('keydown', (e) => {
    if (e.key === 'Enter') { const first = list.querySelector('.tw-index__unit'); first?.click(); }
    if (e.key === 'Escape' && search.value) { e.stopPropagation(); search.value = ''; render(); }
  });
  kindSel.addEventListener('change', render);
  activeOnly.addEventListener('change', render);
  bus.on('state:scenario', () => { renderIntro(); render(); });
  function markCurrent() {
    const sel = state.selection;
    const key = sel ? `${sel.type}:${sel.id}` : '';
    for (const b of list.querySelectorAll('[data-sel]')) {
      const on = b.dataset.sel === key;
      b.classList.toggle('is-current', on);
      if (on) b.setAttribute('aria-current', 'true'); else b.removeAttribute('aria-current');
    }
  }
  bus.on('state:selection', markCurrent);
  renderIntro();
  render();
}
