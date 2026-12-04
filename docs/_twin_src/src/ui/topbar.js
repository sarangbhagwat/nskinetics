// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Top bar: title, scenario and comparison selectors, KPI strip, view controls.
import { h, icon, iconButton, nextId } from './dom.js';
import { openPopover, deltaEl } from './widgets.js';
import { jargonLine, num, delta } from './format.js';
import { KPIS, kpiValue, priceNA, NO_IRR } from './metrics.js';
import { OVERLAYS } from '../core/overlays.js';

export const THEME_ORDER = ['auto', 'light', 'dark'];
const THEME_LABEL = { auto: 'Theme: follow the system', light: 'Theme: light', dark: 'Theme: dark' };
const THEME_ICON = { auto: 'auto', light: 'sun', dark: 'moon' };

/** First sentence of a description (keeps "S. cerevisiae" intact). */
export function firstSentence(text) {
  if (!text) return '';
  const m = /^(.+?[a-z0-9)%])\.(\s+[A-Z(]|$)/s.exec(text);
  return m ? `${m[1]}.` : text;
}

export function createTopbar(el, ctx, ui) {
  const { bus, state, setState, data } = ctx;
  const hours = data.meta.operating_hours;

  // ---------------------------------------------------------------- brand
  const brand = h('div', { class: 'tw-brand' },
    h('span', { class: 'tw-brand__mark', 'aria-hidden': 'true', html: '<svg viewBox="0 0 32 32" width="26" height="26"><rect x="1" y="1" width="30" height="30" rx="5" fill="none" stroke="currentColor" stroke-width="1.6"/><path d="M8 25V12h4v13M14 25V7h4v18M20 25v-9h4v9M6 25h20" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linejoin="round"/></svg>' }),
    h('h1', { class: 'tw-brand__title' }, h('span', { class: 'tw-brand__long', text: 'Isobutanol Plant Digital Twin' }), h('span', { class: 'tw-brand__short', text: 'Isobutanol Twin' })));

  // -------------------------------------------------------------- scenario
  const scId = nextId('tw-sc');
  const scSelect = h('select', { id: scId, class: 'tw-select tw-select--scenario' });
  const cmpId = nextId('tw-cmp');
  const cmpSelect = h('select', { id: cmpId, class: 'tw-select tw-select--compare' });
  const desc = h('p', { class: 'tw-scenario__desc', 'aria-hidden': 'true' }); // full text: descFull, read with the select
  const descFull = h('span', { class: 'tw-sr', id: nextId('tw-scd') });
  const browse = h('button', { type: 'button', class: 'tw-btn tw-btn--ghost tw-btn--sm', 'data-tip': 'Every scenario side by side: titers, yields, prices, costs (C)', on: { click: () => ui.openCompare() } },
    icon('compare'), h('span', { text: 'All scenarios' }));
  const scenarioBox = h('div', { class: 'tw-scenario' },
    h('div', { class: 'tw-scenario__row' },
      h('label', { class: 'tw-fieldlabel', for: scId, text: 'Scenario' }), scSelect,
      h('label', { class: 'tw-fieldlabel tw-fieldlabel--cmp', for: cmpId, text: 'vs' }), cmpSelect, browse),
    desc, descFull);
  scSelect.addEventListener('change', () => setState({ scenario: scSelect.value }));
  cmpSelect.addEventListener('change', () => setState({ compareScenario: cmpSelect.value || null }));

  function fillScenarioSelects() {
    const ids = data.scenarioIds;
    scSelect.replaceChildren(...ids.map((id) => h('option', { value: id, text: data.scenario(id).label ?? id })));
    scSelect.value = state.scenario;
    cmpSelect.replaceChildren(h('option', { value: '', text: 'no comparison' }),
      ...ids.filter((id) => id !== state.scenario).map((id) => h('option', { value: id, text: data.scenario(id).label ?? id })));
    cmpSelect.value = state.compareScenario && state.compareScenario !== state.scenario ? state.compareScenario : '';
    for (const o of [...scSelect.options, ...cmpSelect.options]) { const j = jargonLine(o.textContent); if (j) o.title = j; }
    const sc = data.scenario();
    const j = jargonLine(sc.label);
    desc.replaceChildren(j ? h('span', { class: 'tw-scenario__jargon', text: `${j}. ` }) : '', firstSentence(sc.description));
    desc.dataset.tip = `${j ? `${j}. ` : ''}${sc.description ?? ''}`;
    descFull.textContent = `${j ? `${j}. ` : ''}${sc.description ?? ''}`;
    scSelect.setAttribute('aria-describedby', descFull.id);
    cmpSelect.setAttribute('aria-label', 'Compare with scenario');
    cmpSelect.dataset.tip = 'Compare with a second scenario: deltas appear in the KPI strip and the inspector';
  }

  // ------------------------------------------------------------------ KPIs
  // One tab stop: the strip uses a roving tabindex (arrow keys, Home, End);
  // the focused tile shows its definition tooltip.
  const strip = h('ul', { class: 'tw-kpis', 'aria-label': 'Key performance indicators of the active scenario. Arrow keys move between them.' });
  let kpiFocus = 0;
  strip.addEventListener('keydown', (e) => {
    const tiles = [...strip.children];
    const i = tiles.indexOf(document.activeElement);
    if (i < 0) return;
    const n = { ArrowRight: i + 1, ArrowDown: i + 1, ArrowLeft: i - 1, ArrowUp: i - 1, Home: 0, End: tiles.length - 1 }[e.key];
    if (n == null) return;
    e.preventDefault();
    kpiFocus = Math.max(0, Math.min(tiles.length - 1, n));
    tiles.forEach((t, k) => { t.tabIndex = k === kpiFocus ? 0 : -1; });
    tiles[kpiFocus].focus();
    tiles[kpiFocus].scrollIntoView({ block: 'nearest', inline: 'nearest' });
  });
  strip.addEventListener('focusin', (e) => { const i = [...strip.children].indexOf(e.target); if (i >= 0) kpiFocus = i; });
  function renderKPIs() {
    const sc = data.scenario();
    const cmpId2 = state.compareScenario && state.compareScenario !== state.scenario ? state.compareScenario : null;
    const ref = cmpId2 ? data.scenario(cmpId2) : null;
    strip.replaceChildren();
    strip.classList.toggle('has-compare', !!ref);
    for (const k of KPIS) {
      const v = kpiValue(k, sc, hours);
      const raw = k.get(sc);
      const noIrr = k.id === 'irr' && v == null;
      const note = k.product && v == null ? priceNA(sc, k.product) ?? '' : noIrr ? `None: ${NO_IRR}.` : '';
      const valTxt = v == null ? (k.product ? 'n/a' : noIrr ? 'none' : '—') : num(v, k.spec);
      let tipExtra = '';
      if (k.filters?.includes('kt/y') && Number.isFinite(raw)) tipExtra = ` ${num(raw, '0f')} kg/h at ${num(hours, '0f')} h/y.`;
      const li = h('li', { class: `tw-kpi${v == null ? ' is-empty' : ''}`, tabindex: strip.children.length === kpiFocus ? '0' : '-1', 'data-i': String(strip.children.length),
        'data-tip': `${k.def}${tipExtra}${note ? ` ${note}` : ''}`, 'data-tip-title': `${k.label} (${k.units})` },
      h('span', { class: 'tw-kpi__label', text: k.label }),
      h('span', { class: 'tw-kpi__value' }, h('span', { class: 'tw-kpi__num', text: valTxt }), v == null ? null : h('span', { class: 'tw-kpi__units', text: k.units })));
      if (ref) {
        const rv = kpiValue(k, ref, hours);
        const d = delta(v, rv, k.better);
        li.appendChild(deltaEl(d, (x) => num(x, k.spec), { relative: false, vs: ref.label }));
        if (d) li.setAttribute('aria-label', `${k.label}: ${valTxt} ${k.units}; ${ref.label}: ${rv == null ? 'n/a' : num(rv, k.spec)} ${k.units}`);
      }
      strip.appendChild(li);
    }
  }

  // ------------------------------------------------------------- controls
  function overlaySelect(cls) {
    const id = nextId('tw-ov');
    const sel = h('select', { id, class: 'tw-select tw-select--overlay' },
      ...OVERLAYS.map((o) => h('option', { value: o.id, text: o.id === 'none' ? 'Plain (no overlay)' : `${o.label}${o.units ? ` (${o.units})` : ''}` })));
    sel.value = state.overlay;
    sel.addEventListener('change', () => setState({ overlay: sel.value }));
    bus.on('state:overlay', ({ value }) => { sel.value = value; });
    return h('div', { class: `tw-overlaypick ${cls ?? ''}`.trim(), 'data-only3d': '' }, h('label', { class: 'tw-fieldlabel', for: id }, icon('layers'), h('span', { text: 'Colour by' })), sel);
  }
  const toggles = [];
  function toggle(key, ic, label, shortcut) {
    const b = iconButton(ic, label, { tip: `${label} (${shortcut})`, 'aria-pressed': String(!!state[key]) });
    b.classList.add('tw-toggle');
    b.dataset.only3d = '';
    b.addEventListener('click', () => setState({ [key]: !state[key] }));
    toggles.push([b, key]);
    return b;
  }
  function themeButton() {
    const b = iconButton(THEME_ICON[state.theme], THEME_LABEL[state.theme], { tip: `${THEME_LABEL[state.theme]}. Click to change (T)` });
    b.addEventListener('click', () => setState({ theme: THEME_ORDER[(THEME_ORDER.indexOf(state.theme) + 1) % THEME_ORDER.length] }));
    bus.on('state:theme', ({ value }) => {
      b.replaceChildren(icon(THEME_ICON[value]));
      b.setAttribute('aria-label', THEME_LABEL[value]);
      b.dataset.tip = `${THEME_LABEL[value]}. Click to change (T)`;
    });
    return b;
  }
  const fsOK = !!(document.fullscreenEnabled && document.documentElement.requestFullscreen);
  function fullscreenButton() {
    if (!fsOK) return null;
    const b = iconButton('fullscreen', 'Full screen');
    b.addEventListener('click', async () => {
      try {
        if (document.fullscreenElement) await document.exitFullscreen();
        else await document.documentElement.requestFullscreen();
      } catch { ui.toast('Full screen is not allowed in this window.', 'warn'); }
    });
    document.addEventListener('fullscreenchange', () => {
      const on = !!document.fullscreenElement;
      b.replaceChildren(icon(on ? 'fullscreenExit' : 'fullscreen'));
      b.setAttribute('aria-label', on ? 'Leave full screen' : 'Full screen');
      b.dataset.tip = on ? 'Leave full screen' : 'Full screen';
    });
    return b;
  }
  const home = () => { const b = iconButton('home', 'Home view', { tip: 'Home view: the whole plant (H)', on: { click: () => bus.emit('camera:focus', { type: 'home', duration: state.reducedMotion ? 0 : undefined }) } }); b.dataset.only3d = ''; return b; };
  const help = () => iconButton('help', 'Help and keyboard shortcuts', { tip: 'Help and keyboard shortcuts (?)', on: { click: () => ui.openHelp() } });

  const controls = h('div', { class: 'tw-controls', role: 'toolbar', 'aria-label': 'View controls' },
    overlaySelect(),
    h('span', { class: 'tw-sep', 'aria-hidden': 'true' }),
    toggle('labels', 'labels', 'Labels', 'L'),
    toggle('flowAnimation', 'flow', 'Flow animation', 'F'),
    toggle('cutaway', 'cutaway', 'Cutaway view', 'X'),
    home(),
    h('span', { class: 'tw-sep', 'aria-hidden': 'true' }),
    themeButton(),
    fullscreenButton(),
    help());

  // narrow screens: one "View" button opening the same controls
  const viewBtn = h('button', { type: 'button', class: 'tw-btn tw-btn--ghost tw-viewmenu', 'aria-haspopup': 'dialog', 'aria-expanded': 'false' }, icon('layers'), h('span', { text: 'View' }));
  viewBtn.addEventListener('click', () => {
    const has3D = ui.has3D !== false;
    // phone: the legend lives here, not over the 3D strip
    const legendSlot = has3D && ui.mode === 'phone' ? h('div', { class: 'tw-viewpop__legend' }) : null;
    const body = h('div', { class: 'tw-viewpop' },
      has3D ? null : h('p', { class: 'tw-note', text: `3D view unavailable (${ui.no3dWhy ?? 'the 3D view could not start'}): only the theme and help apply.` }),
      has3D ? overlaySelect('tw-overlaypick--stack') : null,
      legendSlot,
      !has3D ? null : h('div', { class: 'tw-viewpop__grid' },
        ...[['labels', 'labels', 'Labels'], ['flowAnimation', 'flow', 'Flow animation'], ['cutaway', 'cutaway', 'Cutaway']].map(([k, ic, label]) => {
          const b = h('button', { type: 'button', class: 'tw-btn tw-btn--toggle', 'aria-pressed': String(!!state[k]) }, icon(ic), h('span', { text: label }));
          b.addEventListener('click', () => { setState({ [k]: !state[k] }); b.setAttribute('aria-pressed', String(!!state[k])); });
          return b;
        }),
        h('button', { type: 'button', class: 'tw-btn', on: { click: () => bus.emit('camera:focus', { type: 'home', duration: state.reducedMotion ? 0 : undefined }) } }, icon('home'), h('span', { text: 'Home view' }))),
      h('fieldset', { class: 'tw-seg' }, h('legend', { text: 'Theme' }),
        ...THEME_ORDER.map((t) => {
          const id = nextId('tw-th');
          const r = h('input', { type: 'radio', name: 'tw-theme-pop', id, value: t, checked: state.theme === t });
          r.addEventListener('change', () => setState({ theme: t }));
          return h('label', { for: id, class: 'tw-seg__opt' }, r, h('span', { text: { auto: 'Auto', light: 'Light', dark: 'Dark' }[t] }));
        })),
      h('div', { class: 'tw-viewpop__grid' },
        fsOK ? h('button', { type: 'button', class: 'tw-btn', on: { click: async () => { try { if (document.fullscreenElement) await document.exitFullscreen(); else await document.documentElement.requestFullscreen(); } catch { ui.toast('Full screen is not allowed in this window.', 'warn'); } } } }, icon('fullscreen'), h('span', { text: 'Full screen' })) : null,
        h('button', { type: 'button', class: 'tw-btn', on: { click: () => { pop.close(false); ui.openHelp(); } } }, icon('help'), h('span', { text: 'Help' }))));
    const restoreLegend = legendSlot && ui.legendInto ? ui.legendInto(legendSlot) : null;
    const pop = openPopover(viewBtn, body, { label: 'View controls', onClose: () => restoreLegend?.() });
  });

  el.append(brand, scenarioBox, controls, viewBtn, strip);

  function syncToggles() { for (const [b, key] of toggles) b.setAttribute('aria-pressed', String(!!state[key])); }
  function render() { fillScenarioSelects(); renderKPIs(); syncToggles(); }
  bus.on('state:scenario', ({ value }) => {
    if (state.compareScenario === value) setState({ compareScenario: null });
    render();
  });
  bus.on('state:compareScenario', render);
  for (const k of ['labels', 'flowAnimation', 'cutaway']) bus.on(`state:${k}`, syncToggles);
  // The scene pauses the flow animation on a slow renderer (and with reduced
  // motion) and shows static direction cues instead: the control says so.
  bus.on('scene:flow-status', (st = {}) => {
    const paused = !!(st.on && !st.animated && st.message);
    for (const [b, key] of toggles) {
      if (key !== 'flowAnimation') continue;
      const label = paused ? st.message : 'Flow animation';
      b.setAttribute('aria-label', label);
      b.dataset.tip = paused ? `${st.message} (F)` : 'Flow animation (F)';
      b.classList.toggle('is-paused', paused);
    }
  });
  render();
  return { render };
}
