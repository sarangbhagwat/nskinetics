// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Inspector (right panel) bound to state.selection: unit, stream, area, or
// the plant overview when nothing is selected.
import { h, icon, iconButton } from './dom.js';
import { section, kv, pill, tag, sortableTable, deltaEl } from './widgets.js';
import { num, qty, pct, delta, toSI, conv, money, agentName, streamName, PHASE_LABEL, ROLE_LABEL, DASH, lowerName } from './format.js';
import { unitBalance, unitEnergy, energySummaryRows, plantMetrics, areaSummary, extraRows, closureTone, priceBasis, compositionRows, unitTag, phaseOddity, mainProduct, streamModelNotes } from './metrics.js';
import { lineChart, barChart, compositionBar, chemColor } from './charts.js';
import { getUnitInfo, unitNoteTexts, noteApplies } from '../content/units.js';
import { renderText } from '../content/placeholders.js';
import { createLearnCard } from './learn.js';

// The learning card (src/ui/learn.js, owned by the learning UI) is imported
// statically, so it is part of the inspector's first render.

const KEY_EXTRAS = {
  fermentor: ['tau', 'number_of_reactors', 'reactor_volume', 'ethanol_titer', 'isobutanol_titer', 'n_spikes', 'tau_stop_aeration'],
  distillation_column: ['theoretical_stages', 'actual_stages', 'reflux', 'minimum_reflux', 'diameter', 'height', 'T_distillate', 'T_bottoms'],
  pump: ['head', 'flow', 'power', 'efficiency'],
  heat_exchanger: ['duty', 'T_in', 'T_out', 'area', 'LMTD'],
  compressor: ['P_in', 'P_out', 'power', 'eta'],
  evaporator: ['number_of_effects', 'water_evaporated', 'steam_duty', 'V'],
  boiler_turbogenerator: ['electricity_produced', 'steam_produced_kmol_per_h', 'natural_gas', 'biogas', 'CO2_emitted', 'boiler_efficiency'],
  molecular_sieve: ['ethanol_recovery', 'product_w_Ethanol'],
  decanter: ['T', 'organic_w_Isobutanol', 'aqueous_w_Isobutanol'],
  scrubber: ['wash_water', 'ethanol_recovered', 'isobutanol_recovered', 'L_over_G_molar'],
  heat_exchanger_network: ['new_process_exchangers', 'new_utility_exchangers'], // saved duties: energySummaryRows
  cooling_tower: ['makeup_water', 'evaporation', 'blowdown'],
  anaerobic_reactor: ['HRT', 'biogas', 'methane', 'liquid_volume'],
};

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);

export function createInspector(el, ctx, ui, { close }) {
  const { bus, state, setState, data } = ctx;
  const raw = data.raw;
  const hours = data.meta.operating_hours;
  const history = [];
  let navigatingBack = false;

  const backBtn = iconButton('arrowLeft', 'Back to the previous selection');
  const typeEl = h('span', { class: 'tw-insp__type' });
  const focusBtn = iconButton('focus', 'Point the camera at it');
  const clearBtn = iconButton('close', 'Clear selection (Esc)');
  const collapseBtn = iconButton('chevronRight', 'Collapse inspector (])');
  const head = h('header', { class: 'tw-insp__head' }, h('div', { class: 'tw-sheet-grip', 'aria-hidden': 'true' }), backBtn, typeEl, h('span', { class: 'tw-grow' }), focusBtn, clearBtn, collapseBtn);
  const body = h('div', { class: 'tw-insp__body', tabindex: '-1', role: 'region', 'aria-live': 'off' });
  el.prepend(head, body);

  backBtn.addEventListener('click', () => {
    const prev = history.pop();
    navigatingBack = true;
    setState({ selection: prev ?? null });
    navigatingBack = false;
  });
  focusBtn.addEventListener('click', () => {
    if (ui.has3D === false) { ui.refuse3D?.(); return; }
    const s = state.selection; if (s) bus.emit('camera:focus', { type: s.type, id: s.id });
  });
  clearBtn.addEventListener('click', () => setState({ selection: null }));
  collapseBtn.addEventListener('click', () => close());
  bus.on('ui:layout', ({ mode }) => collapseBtn.replaceChildren(icon(mode === 'phone' ? 'chevronDown' : 'chevronRight')));

  const select = (sel) => ui.select(sel, { focus: true });
  const unitBtn = (id, { withName = false } = {}) => {
    const u = data.unit(id);
    if (!u) return h('span', { class: 'tw-muted', text: id ?? DASH });
    return h('button', { type: 'button', class: 'tw-link tw-link--unit', 'data-tip': `${u.name} — inspect it`, on: { click: () => select({ type: 'unit', id }) } },
      tag(unitTag(raw, u.id)), withName ? h('span', { class: 'tw-link__name', text: u.name }) : null);
  };
  const streamBtn = (id) => {
    const s = data.stream(id);
    if (!s) return h('span', { class: 'tw-muted', text: id ?? DASH });
    return h('button', { type: 'button', class: 'tw-link', on: { click: () => select({ type: 'stream', id }) } }, streamName(s));
  };
  const areaBtn = (id) => {
    const a = data.area(id);
    if (!a) return h('span', { text: id ?? DASH });
    return h('button', { type: 'button', class: 'tw-chip tw-chip--btn', 'data-tip': `Area ${a.code}: ${a.description ?? ''}`, on: { click: () => select({ type: 'area', id }) } },
      h('span', { class: 'tw-chip__code', text: a.code }), a.name);
  };
  const compareId = () => (state.compareScenario && state.compareScenario !== state.scenario && data.scenario(state.compareScenario) ? state.compareScenario : null);
  const scLabel = (id) => data.scenario(id)?.label ?? id;

  // ------------------------------------------------------------ dispatch
  let lastKey = null;
  function render() {
    const sel = state.selection;
    const key = JSON.stringify(sel);
    const scroll = key === lastKey ? body.scrollTop : 0; // same item, other scenario: stay put
    lastKey = key;
    backBtn.hidden = !history.length;
    focusBtn.hidden = !sel;
    if (ui.has3D === false) {
      focusBtn.setAttribute('aria-disabled', 'true');
      focusBtn.dataset.tip = `The 3D view is unavailable (${ui.no3dWhy ?? 'the 3D view could not start'})`;
    }
    clearBtn.hidden = !sel;
    let content;
    try {
      if (!sel) content = renderOverview();
      else if (sel.type === 'unit' && data.unit(sel.id)) content = renderUnit(sel.id);
      else if (sel.type === 'stream' && data.stream(sel.id)) content = renderStream(sel.id);
      else if (sel.type === 'area' && data.area(sel.id)) content = renderArea(sel.id);
      else content = h('p', { class: 'tw-empty', text: `Nothing called "${sel.id}" exists in the plant data.` });
    } catch (e) {
      console.error('[ui] inspector failed', e);
      content = h('p', { class: 'tw-empty', text: `This item could not be shown: ${e.message}` });
    }
    typeEl.replaceChildren(icon({ unit: 'plant', stream: 'streams', area: 'layers' }[sel?.type] ?? 'info'),
      h('span', { text: sel ? { unit: 'Unit', stream: 'Stream', area: 'Area' }[sel.type] ?? 'Selection' : 'Plant overview' }));
    body.replaceChildren(content);
    body.scrollTop = scroll;
  }

  bus.on('state:selection', ({ previous }) => {
    if (!navigatingBack && previous) { history.push(previous); if (history.length > 30) history.shift(); }
    render();
  });
  bus.on('state:scenario', render);
  bus.on('state:compareScenario', render);

  // --------------------------------------------------------- shared bits
  const scenarioLine = () => {
    const c = compareId();
    return h('p', { class: 'tw-insp__scenario' }, h('span', { class: 'tw-muted', text: 'Scenario ' }), h('strong', { text: scLabel(state.scenario) }),
      c ? h('span', { class: 'tw-muted', text: ` · compared with ${scLabel(c)}` }) : null);
  };

  function compareTable(rows) {
    // rows: [{label, a, b, fmt, units, better}]
    const c = compareId();
    if (!c) return null;
    const table = h('table', { class: 'tw-table tw-table--dense tw-table--compare' },
      h('caption', { class: 'tw-sr', text: `Comparison of ${scLabel(state.scenario)} and ${scLabel(c)}` }),
      h('thead', {}, h('tr', {},
        h('th', { scope: 'col', text: 'Quantity' }),
        h('th', { scope: 'col', class: 'is-num', text: data.scenario().id }),
        h('th', { scope: 'col', class: 'is-num', text: data.scenario(c).id }),
        h('th', { scope: 'col', class: 'is-num', text: 'Δ' }))),
      h('tbody', {}, ...rows.filter((r) => isNum(r.a) || isNum(r.b)).map((r) => h('tr', {},
        h('th', { scope: 'row' }, r.label, r.units ? h('span', { class: 'tw-units', text: ` ${r.units}` }) : null),
        h('td', { class: 'is-num', text: num(r.a, r.spec ?? 'auto') }),
        h('td', { class: 'is-num', text: num(r.b, r.spec ?? 'auto') }),
        h('td', { class: 'is-num' }, deltaEl(delta(r.a, r.b, r.better), (x) => num(x, r.spec ?? 'auto'), { relative: true }))))));
    return section(`Compared with ${scLabel(c)}`, h('div', {},
      h('p', { class: 'tw-note', text: `Δ = ${data.scenario().id} − ${data.scenario(c).id}. Green: better for the plant, red: worse, grey: no preferred direction.` }),
      h('div', { class: 'tw-tablewrap' }, table)), { id: 'compare' });
  }

  function notesFor(unit, active) {
    const { kind, info } = getUnitInfo(unit);
    const out = [];
    if (!active && info?.inactive) return { kind, info, notes: [] };
    for (const n of unitNoteTexts(info)) {
      if (!noteApplies(n, raw, state.scenario)) continue;
      const r = renderText(n.text, raw, state.scenario);
      if (!r.missing.length) out.push(r.text);
    }
    return { kind, info, notes: out };
  }

  // ---------------------------------------------------------------- unit
  /** State chip, consistent with the scene's ghosting: Operating / Idle / Bypassed in this scenario. */
  function unitStateChip(active, bypassed) {
    if (bypassed) return pill('Bypassed in this scenario', 'warn', 'The feed passes straight through: no design, duty or cost. The 3D view draws it ghosted.');
    if (!active) return pill('Idle in this scenario', 'neutral', 'Carries no flow in this scenario: a zero-cost placeholder. The 3D view draws it ghosted.');
    return pill('Operating', 'good', 'Carries flow and is sized and costed in this scenario.');
  }

  /** "How this is drawn": the scene's honesty notes for one unit (scene.drawingNotes, optional). */
  function drawingNotesSection(id) {
    let notes = [];
    try { notes = ctx.scene?.drawingNotes?.(id) ?? []; } catch (e) { console.error('[ui] scene.drawingNotes failed', e); }
    if (!Array.isArray(notes) || !notes.length) return null;
    return section('How this is drawn', h('ul', { class: 'tw-notes' }, ...notes.map((t) => h('li', { text: String(t) }))), { id: 'drawing', open: false });
  }

  function renderUnit(id) {
    const u = data.unit(id);
    const st = data.unitState(id);
    const active = st?.active !== false;
    const bypassed = !!st?.extra?.bypassed;
    const { kind, info, notes } = notesFor(u, active);
    const wrap = h('div', { class: 'tw-insp__content' });

    // identity
    wrap.appendChild(h('div', { class: 'tw-ident' },
      h('div', { class: 'tw-ident__row' }, h('span', { class: 'tw-tag tw-tag--lg', text: unitTag(raw, u.id) }),
        h('h2', { class: 'tw-ident__name', text: u.name ?? u.label })),
      h('div', { class: 'tw-ident__chips' },
        unitStateChip(active, bypassed),
        u.facility ? pill('Facility', 'accent', 'Utility or facility unit without process piping.') : null,
        areaBtn(u.area),
        h('span', { class: 'tw-chip', 'data-tip': `BioSTEAM class ${u.cls}`, tabindex: '0' }, h('span', { class: 'tw-mono', text: u.cls }))),
      h('p', { class: 'tw-ident__kind' }, h('span', { class: 'tw-muted', text: 'Kind ' }), kind?.title ?? u.kind),
      info?.role ? h('p', { class: 'tw-ident__role', text: info.role }) : null,
      scenarioLine()));
    if (!active || bypassed) {
      wrap.appendChild(h('div', { class: 'tw-callout tw-callout--idle' }, icon('info'),
        h('p', { text: info?.inactive ?? (bypassed ? 'Bypassed in this scenario: the feed passes straight through, with no design or cost.' : 'Idle in this scenario: no stream of this unit carries flow, so it has no size, duty or cost.') })));
    }

    // operating summary
    const en = unitEnergy(raw, id, state.scenario);
    const bal = unitBalance(raw, id, state.scenario);
    const xrows = extraRows(st?.extra);
    const keyKeys = KEY_EXTRAS[u.kind] ?? xrows.slice(0, 4).map((r) => r.key);
    const keyRows = keyKeys.map((k) => xrows.find((r) => r.key === k)).filter(Boolean);
    if (active) {
      wrap.appendChild(section('Operating summary', h('div', {},
        kv([
          Math.max(bal?.in ?? 0, st?.F_mass_in ?? 0) > 0 ? ['Throughput', qty(Math.max(bal?.in ?? 0, st?.F_mass_in ?? 0), 'kg/h'), 'Total mass flow of the inlet streams.'] : null,
          en && en.power ? ['Electricity', qty(en.power, 'kW'), en.power < 0 ? 'Negative: the unit produces electricity.' : 'Electric power drawn.'] : null,
          ...heatSummaryRows(id),
          st?.installed_cost ? ['Installed cost', money(st.installed_cost), 'Purchase cost times the bare-module factor.'] : null,
          ...keyRows.map(extraKv),
        ]),
        notes.length ? h('ul', { class: 'tw-notes', 'data-fallback-notes': '' }, ...notes.map((t) => h('li', { text: t }))) : null), { id: 'summary' }));
    }

    // how it works
    const learnHost = h('div', { class: 'tw-learnhost' });
    try {
      learnHost.appendChild(createLearnCard(id, ctx, { role: false })); // the inspector header already states the role
      wrap.querySelector('[data-fallback-notes]')?.remove(); // the card shows the scenario notes itself
    } catch (e) {
      console.error('[ui] createLearnCard failed', e);
      learnHost.replaceChildren(fallbackLearn(kind));
    }
    wrap.appendChild(section('How it works', learnHost, { id: 'learn', open: true }));

    // fermentor: the batch behind the unit
    if (u.kind === 'fermentor' && active && data.scenario().fermentation?.t?.length) {
      wrap.appendChild(section('Batch trajectory', batchChart(data.scenario().fermentation), { id: 'batch' }));
    }

    // streams in/out
    wrap.appendChild(section('Streams in and out', streamTable(u), { id: 'streams' }));

    // mass balance
    if (bal && (bal.in > 0 || bal.out > 0)) wrap.appendChild(section('Mass balance', balanceView(id, bal), { id: 'balance' }));

    // energy
    if (en && (en.agents.length || en.power)) wrap.appendChild(section('Energy', energyView(en, u.kind), { id: 'energy' }));

    // design
    const designRows = Object.entries(st?.design ?? {});
    if (designRows.length || xrows.length) wrap.appendChild(section('Design', designView(designRows, xrows, st?.extra, u), { id: 'design', open: active }));
    const drawn = drawingNotesSection(id);
    if (drawn) wrap.appendChild(drawn);

    // cost
    if (st && (st.installed_cost || st.utility_cost)) wrap.appendChild(section('Cost', costView(id, st), { id: 'cost' }));

    // compare
    const c = compareId();
    if (c) {
      const st2 = data.unitState(id, c);
      const en2 = unitEnergy(raw, id, c);
      const bal2 = unitBalance(raw, id, c);
      const x2 = extraRows(st2?.extra);
      wrap.appendChild(compareTable([
        { label: 'Throughput', units: 'kg/h', a: bal?.in, b: bal2?.in, better: null },
        { label: 'Electricity', units: 'kW', a: en?.power, b: en2?.power, better: 'down' },
        { label: 'Heating duty', units: 'MW', a: conv(en?.heating, 'MW'), b: conv(en2?.heating, 'MW'), better: 'down' },
        { label: 'Cooling duty', units: 'MW', a: conv(en?.cooling, 'MW'), b: conv(en2?.cooling, 'MW'), better: null },
        { label: 'Installed cost', units: 'M$', a: conv(st?.installed_cost, 'M$'), b: conv(st2?.installed_cost, 'M$'), better: 'down', spec: 'sig3' },
        { label: 'Utility cost', units: '$/h', a: st?.utility_cost, b: st2?.utility_cost, better: 'down' },
        ...keyRows.filter((r) => typeof r.value === 'number').map((r) => ({ label: r.label, units: r.pct ? '%' : r.units,
          a: r.pct ? r.value * 100 : r.value, b: (() => { const o = x2.find((q) => q.key === r.key); return typeof o?.value === 'number' ? (r.pct ? o.value * 100 : o.value) : null; })(), better: null })),
      ]));
    }
    return wrap;
  }

  function extraKv(r) {
    let v;
    if (Array.isArray(r.value)) v = r.value.map((x) => (typeof x === 'number' ? num(x) : String(x))).join(', ') + (r.units ? ` ${r.units}` : '');
    else if (typeof r.value === 'boolean') v = r.value ? 'yes' : 'no';
    else if (typeof r.value === 'number') v = r.pct ? pct(r.value) : qty(r.value, r.units);
    else v = String(r.value);
    return [r.label, v, null];
  }

  function batchChart(f) {
    const host = h('div');
    const meta = f.seriesMeta ?? {};
    const keys = ['glucose', 'ethanol', 'isobutanol', 'cells'].filter((k) => Array.isArray(f.series?.[k]) && f.series[k].some((v) => v > 1e-6));
    const colors = { glucose: 'glucose', ethanol: 'ethanol', isobutanol: 'isobutanol', cells: 'cells' };
    const ev = f.events ?? {};
    const markers = [
      ...(ev.spikes ?? []).map((t, i) => ({ x: t, label: i === 0 ? 'spikes' : '' })),
      Number.isFinite(ev.aeration_end) ? { x: ev.aeration_end, label: 'air off' } : null,
      Number.isFinite(ev.tau) ? { x: ev.tau, label: 'τ', color: 'accent' } : null,
    ].filter(Boolean);
    lineChart(host, {
      series: keys.map((k) => ({ id: k, label: meta[k]?.label ?? k, color: colors[k], x: f.t, y: f.series[k] })),
      xLabel: 'Time', xUnits: 'h', yLabel: 'Concentration', yUnits: meta.glucose?.units ?? 'g/L', height: 210, markers,
      format: { x: (v) => num(v, '0f'), y: (v) => num(v, 'sig3') },
    });
    return h('div', {}, host, h('p', { class: 'tw-note', text: `Concentrations per litre of water, from the kinetic model of this scenario. ${(ev.spikes ?? []).length} glucose spikes${Number.isFinite(ev.aeration_end) ? `, aeration ends at ${num(ev.aeration_end, '1f')} h` : ''}, batch ends at τ = ${num(ev.tau, '1f')} h. Run your own batch in the fermentation lab.` }));
  }

  function fallbackLearn(kind) {
    if (!kind) return h('p', { class: 'tw-muted', text: 'No explanation for this kind of equipment yet.' });
    return h('div', { class: 'tw-learnfallback' },
      h('p', { class: 'tw-learnfallback__title', text: kind.title }),
      kind.what ? h('p', { text: kind.what }) : null,
      kind.how ? h('p', { text: kind.how }) : null);
  }

  function streamTable(u) {
    const sc = data.scenario();
    const rows = [];
    u.ins.forEach((sid, i) => rows.push({ dir: 'in', sid, port: i }));
    u.outs.forEach((sid, i) => rows.push({ dir: 'out', sid, port: i }));
    const chem = new Map(data.chemicals.map((c) => [c.id, c]));
    const table = h('table', { class: 'tw-table tw-table--dense tw-table--streams' },
      h('caption', { class: 'tw-sr', text: `Streams of ${unitTag(raw, u.id)}` }),
      h('thead', {}, h('tr', {},
        h('th', { scope: 'col', text: 'Stream' }),
        h('th', { scope: 'col', class: 'is-num' }, 'Flow', h('span', { class: 'tw-th__units', text: 'kg/h' })),
        h('th', { scope: 'col', class: 'is-num' }, 'T', h('span', { class: 'tw-th__units', text: '°C' })),
        h('th', { scope: 'col', class: 'is-num' }, 'P', h('span', { class: 'tw-th__units', text: 'bar' })),
        h('th', { scope: 'col', text: 'Phase' }))));
    const tbody = h('tbody');
    let lastDir = null;
    for (const r of rows) {
      if (r.dir !== lastDir) {
        tbody.appendChild(h('tr', { class: 'tw-table__group' }, h('th', { colspan: '5', scope: 'colgroup' }, icon(r.dir === 'in' ? 'arrowRight' : 'arrowLeft'), r.dir === 'in' ? 'In' : 'Out')));
        lastDir = r.dir;
      }
      if (!r.sid) {
        tbody.appendChild(h('tr', { class: 'is-empty' }, h('td', { colspan: '5', class: 'tw-muted', text: `Port ${r.port}: not connected` })));
        continue;
      }
      const s = data.stream(r.sid);
      const ss = sc.streams[r.sid];
      const other = r.dir === 'in' ? s?.source : s?.sink;
      const compHost = h('div', { class: 'tw-rowcomp' });
      const parts = Object.entries(ss?.comp ?? {}).map(([id, v]) => ({ id, label: chem.get(id)?.name ?? id, value: v, color: chemColor(id, chem.get(id)?.group) }));
      compositionBar(compHost, { parts, legend: 0, height: 6 });
      const flowing = ss && ss.F_mass > 0;
      const tr = h('tr', { class: `is-clickable${flowing ? '' : ' is-noflow'}` },
        h('td', { class: 'tw-streamcell' },
          h('div', { class: 'tw-streamcell__top' },
            h('button', { type: 'button', class: 'tw-link', on: { click: () => select({ type: 'stream', id: r.sid }) } }, streamName(s)),
            s?.role && s.role !== 'internal' ? h('span', { class: `tw-role tw-role--${s.role}`, text: ROLE_LABEL[s.role] }) : null),
          h('div', { class: 'tw-streamcell__sub' }, h('span', { class: 'tw-muted', text: r.dir === 'in' ? 'from ' : 'to ' }),
            other ? h('span', { class: 'tw-mono', text: data.unit(other) ? unitTag(raw, other) : other }) : h('span', { class: 'tw-muted', text: 'plant boundary' })),
          compHost),
        h('td', { class: 'is-num', text: flowing ? num(ss.F_mass) : '0' }),
        h('td', { class: 'is-num', text: flowing ? num(ss.T - 273.15, '1f') : DASH }),
        h('td', { class: 'is-num', text: flowing ? num(ss.P / 1e5, 'sig3') : DASH }),
        h('td', {}, flowing ? h('span', { class: `tw-phase tw-phase--${ss.phase}`, text: PHASE_LABEL[ss.phase] ?? ss.phase }) : h('span', { class: 'tw-muted', text: 'no flow' })));
      tr.addEventListener('click', (e) => { if (!e.target.closest('button')) select({ type: 'stream', id: r.sid }); });
      tbody.appendChild(tr);
    }
    table.appendChild(tbody);
    return h('div', { class: 'tw-tablewrap' }, table);
  }

  function balanceView(id, bal) {
    const tone = closureTone(bal.closure);
    const residuals = data.scenario().mass_balance?.unit_residuals ?? {};
    const known = id in residuals;
    const chem = new Map(data.chemicals.map((c) => [c.id, c]));
    const out = h('div', { class: 'tw-balance' },
      h('div', { class: 'tw-balance__row' },
        h('div', { class: 'tw-balance__cell' }, h('span', { class: 'tw-balance__label', text: 'Σ in' }), h('span', { class: 'tw-balance__num', text: qty(bal.in, 'kg/h') })),
        h('div', { class: 'tw-balance__cell' }, h('span', { class: 'tw-balance__label', text: 'Σ out' }), h('span', { class: 'tw-balance__num', text: qty(bal.out, 'kg/h') })),
        h('div', { class: 'tw-balance__cell' }, h('span', { class: 'tw-balance__label', text: 'In − out' }), h('span', { class: 'tw-balance__num', text: qty(bal.diff, 'kg/h') })),
        h('div', { class: 'tw-balance__cell' }, h('span', { class: 'tw-balance__label', text: 'Closure out/in' }),
          bal.closure == null ? h('span', { class: 'tw-balance__num', text: DASH }) : pill(pct(bal.closure, Math.abs(1 - bal.closure) < 1e-3 ? 3 : 2), tone,
            tone === 'good' ? 'Closes within 0.1 %.' : tone === 'warn' ? 'Closes within 1 %.' : 'Off by more than 1 %.'))));
    if (known && tone !== 'good') {
      out.appendChild(h('p', { class: 'tw-note', text: 'This unit does not conserve mass by construction in the model (for example combustion air that is not an inlet, or the kinetic model\'s carbon closure). The exporter lists it under the scenario\'s unit residuals.' }));
    }
    const rows = bal.byComp.filter((c) => c.in > 1e-6 || c.out > 1e-6);
    const t = sortableTable([
      { key: 'chem', label: 'Component', get: (r) => chem.get(r.id)?.name ?? r.id, header: true },
      { key: 'in', label: 'In', units: 'kg/h', num: true, get: (r) => r.in, render: (r) => num(r.in) },
      { key: 'out', label: 'Out', units: 'kg/h', num: true, get: (r) => r.out, render: (r) => num(r.out) },
      { key: 'diff', label: 'In − out', units: 'kg/h', num: true, get: (r) => r.diff, render: (r) => h('span', { class: Math.abs(r.diff) > 1e-3 * Math.max(r.in, r.out, 1) ? 'tw-strong' : 'tw-muted', text: num(r.diff) }) },
    ], { rows, sortKey: 'in', sortDir: -1, dense: true, caption: 'Mass balance by component' });
    out.appendChild(section(`By component (${rows.length})`, h('div', {},
      h('p', { class: 'tw-note', text: 'Reactions convert one component into another, so components need not balance on a reactor; the total must.' }), t.el), { open: false, level: 4 }));
    return out;
  }

  /** Operating-summary heat lines (metrics.energySummaryRows): right sense for producers, counted once. */
  function heatSummaryRows(id) {
    return energySummaryRows(raw, id, state.scenario).map((r) => [r.label, qty(conv(r.duty, 'MW'), 'MW', 'sig3'), r.tip]);
  }

  /** Tooltip for the plant's process-heating ratio: basis and components. */
  function heatingTip(m) {
    const H = m.heat;
    const MW = (x) => `${num(conv(x, 'MW'), 'sig3')} MW`;
    const parts = [`Gross, before heat integration: ${MW(H.gross)} in total = ${MW(H.utility)} of heating utilities on the process units (facilities excluded)`];
    for (const l of H.liveSteam) parts.push(` + ${MW(l.duty)} of purchased live steam (${data.stream(l.id)?.name ?? l.id}) injected into ${l.unit}, counted as the heat it gives the mash (its enthalpy minus that of its condensate at ${num(l.Tout - 273.15, '0f')} °C)`);
    let t = `${parts.join('')}, per kg of alcohol contained in the products.`;
    for (const d of H.doubleBooked) {
      const u = data.unit(d.unit);
      t += ` ${d.unit} (${u?.name ?? ''}) books ${MW(d.booked)} of heating twice; it is counted once here (${MW(d.counted)}).`;
      if (u?.kind === 'fermentor') t += ' A fermentor is normally cooled: treat this heating as an artifact of the model, not a real steam demand.';
    }
    return `${t} ${heatContext(m)}`;
  }
  // context, not a simulated number: published surveys of US dry-grind plants
  // (23–26 thousand Btu/gal ≈ 8–9 MJ/kg of ethanol; 8.5 MJ/kg as the midpoint)
  function heatContext(m) {
    const ref = 'For context (published plant surveys, not this model): modern US dry-grind ethanol plants report about 23–26 thousand Btu of thermal energy per gallon, roughly 8–9 MJ/kg of ethanol.';
    const why = 'its heat integration is idealised and not optimised for energy, it buys live steam for the jet cooker, and its live-steam enthalpy is about 5 % above steam tables (the jet-cooker exercise works this out)';
    const r = isFinite(m.heatingNetPerAlcohol) ? m.heatingNetPerAlcohol / 8.5 : null;
    if (mainProduct(data.scenario()) !== 'ethanol') return `${ref} That benchmark is for ethanol plants; this scenario makes mostly isobutanol, so its figure is not comparable. The model is also higher in general because ${why}.`;
    return `${ref} After heat integration this scenario needs ${r ? `about ${r.toFixed(1)} times` : 'more than'} that because ${why}.`;
  }

  function energyView(en, kind) {
    const hxn = kind === 'heat_exchanger_network';
    const supplyWord = (a) => (hxn ? 'saved' : /steam/.test(a.agent) ? 'produced' : 'supplied');
    const wrap = h('div', { class: 'tw-energy' });
    if (en.countedTwice) {
      wrap.appendChild(h('p', { class: 'tw-note tw-note--warn tw-note--icon' }, icon('warning'),
        h('span', { text: `Counted twice: BioSTEAM books this unit's heat utility twice (two identical entries below). The duties in this section are as booked; counted once, the net duty is ${num(conv(en.once.net, 'MW'), 'sig3')} MW${en.headline?.source === 'design' ? `, and the reactor's design duty is ${num(conv(en.headline.duty, 'MW'), 'sig3')} MW` : ''}. Plant totals in this twin count it once.` })));
    }
    if (en.agents.length) {
      const maxDuty = Math.max(...en.agents.map((a) => Math.abs(a.duty)), 1);
      const t = h('table', { class: 'tw-table tw-table--dense' },
        h('caption', { class: 'tw-sr', text: 'Heat utilities by agent' }),
        h('thead', {}, h('tr', {},
          h('th', { scope: 'col', text: 'Utility' }),
          h('th', { scope: 'col', class: 'is-num' }, 'Duty', h('span', { class: 'tw-th__units', text: 'MW' })),
          h('th', { scope: 'col', class: 'is-num' }, 'Flow', h('span', { class: 'tw-th__units', text: 'kmol/h' })))),
        h('tbody', {}, ...en.agents.map((a) => h('tr', {},
          h('th', { scope: 'row' },
            h('span', { class: `tw-agent tw-agent--${a.kind ?? 'other'}` }, icon(a.kind === 'heating' ? 'flame' : a.kind === 'cooling' ? 'snow' : 'bolt')),
            h('span', { text: agentName(a.agent) }),
            a.T ? h('span', { class: 'tw-units', text: ` at ${num(a.T - 273.15, '0f')} °C` }) : null,
            a.n > 1 ? h('span', { class: 'tw-units', text: ` (${a.n} entries)` }) : null,
            a.role === 'supply' ? h('span', { class: 'tw-pill tw-pill--accent tw-pill--xs', text: supplyWord(a) }) : null),
          h('td', { class: 'is-num' }, h('span', { class: 'tw-inlinebar' }, h('span', { class: `tw-inlinebar__fill ${a.duty < 0 ? 'is-neg' : 'is-pos'}`, style: { width: `${(Math.abs(a.duty) / maxDuty) * 100}%` } })), num(conv(a.duty, 'MW'), 'sig3')),
          h('td', { class: 'is-num', text: num(a.flow) })))));
      wrap.appendChild(h('div', { class: 'tw-tablewrap' }, t));
    }
    const hasHeat = en.agents.length > 0;
    wrap.appendChild(kv([
      hasHeat && (en.heating || !en.supplied.length) ? ['Heating utilities used', qty(conv(en.heating, 'MW'), 'MW', 'sig3'), 'Steam or fired heat this unit consumes (as booked).'] : null,
      hasHeat && (en.cooling || !en.supplied.length) ? ['Cooling utilities used', qty(conv(Math.abs(en.cooling), 'MW'), 'MW', 'sig3'), 'Cooling or chilled water this unit consumes (as booked).'] : null,
      ...en.supplied.map((a) => [`${agentName(a.agent)} ${supplyWord(a)}`, qty(conv(Math.abs(a.duty), 'MW'), 'MW', 'sig3'),
        hxn ? 'Utility the process units no longer need because the network recovers this heat; BioSTEAM books it here as a negative-flow credit.'
          : 'Utility this unit makes available to the plant: BioSTEAM books it as a negative-flow entry.']),
      hasHeat && !en.supplied.length ? [en.countedTwice ? 'Net duty, as booked' : 'Net duty', qty(conv(en.net, 'MW'), 'MW', 'sig3'), 'Booked net duty: + heating, − cooling. Not shown for units that supply utilities, where heat made and heat used do not add.'] : null,
      hasHeat && en.countedTwice ? ['Net duty, counted once', qty(conv(en.once.net, 'MW'), 'MW', 'sig3'), 'Half the booked value: the physically meaningful duty.'] : null,
      ['Electricity', qty(en.power, 'kW'), en.power < 0 ? 'Negative: produced.' : 'Consumed.'],
      ['Utility cost', h('span', {}, qty(en.utilityCost, '$/h'), h('span', { class: 'tw-units', text: ` · ${num(conv(en.utilityCost, 'M$/y', hours), 'sig3')} M$/y` })), 'Cost of purchased utilities booked to this unit.'],
    ]));
    if (en.supplied.length) {
      wrap.appendChild(h('p', { class: 'tw-note', text: hxn
        ? 'Rows marked "saved" are utility the process units no longer buy because this network recovers the heat (negative-flow credits in BioSTEAM\'s booking; the duty sign is BioSTEAM\'s).'
        : 'Rows marked "produced" or "supplied" are utilities this unit provides to the rest of the plant (negative flow in BioSTEAM\'s booking; the duty sign is BioSTEAM\'s).' }));
    }
    return wrap;
  }

  function designView(designRows, xrows, extra, u) {
    const wrap = h('div', { class: 'tw-design' });
    if (designRows.length) {
      const t = h('table', { class: 'tw-table tw-table--dense' },
        h('caption', { class: 'tw-sr', text: 'Design results' }),
        h('thead', {}, h('tr', {}, h('th', { scope: 'col', text: 'Design result' }), h('th', { scope: 'col', class: 'is-num', text: 'Value' }), h('th', { scope: 'col', text: 'Units' }))),
        h('tbody', {}, ...designRows.map(([k, pair]) => {
          const [v, units] = Array.isArray(pair) ? pair : [pair, ''];
          const si = toSI(v, units);
          const val = typeof si.value === 'number' ? num(si.value) : String(si.value);
          return h('tr', {},
            h('th', { scope: 'row', text: k }),
            h('td', { class: 'is-num' }, si.converted
              ? h('span', { class: 'has-tip', tabindex: '0', 'data-tip': `BioSTEAM reports ${si.original}`, text: val }) : val),
            h('td', { class: 'tw-units', text: si.units }));
        })));
      wrap.appendChild(h('div', { class: 'tw-tablewrap' }, t));
      if (designRows.some(([, p]) => Array.isArray(p) && toSI(p[0], p[1]).converted)) {
        wrap.appendChild(h('p', { class: 'tw-note', text: 'Converted to SI; hover or focus a value to see the units BioSTEAM reports.' }));
      }
    }
    if (extra?.stages) wrap.appendChild(stageProfile(extra));
    if (extra?.mccabe_thiele_valid === false) {
      wrap.appendChild(h('p', { class: 'tw-note tw-note--warn tw-note--icon' }, icon('warning'),
        h('span', { text: `McCabe–Thiele construction only partly valid${extra.mccabe_thiele_reason ? `: ${extra.mccabe_thiele_reason}` : ''}.` })));
    }
    const xs = xrows.filter((r) => !(Array.isArray(r.value) && r.value.length > 12));
    if (xs.length) {
      wrap.appendChild(section(`Simulation results (${xs.length})`, kv(xs.map(extraKv), 'tw-kv--dense'), { open: u.kind === 'distillation_column' || !designRows.length, level: 4 }));
    }
    return wrap;
  }

  function stageProfile(extra) {
    const st = extra.stages;
    const lk = Array.isArray(extra.LHK) ? extra.LHK[0] : 'light key';
    const box = h('div', { class: 'tw-stageprof' },
      h('h4', { class: 'tw-subhead', text: `Stage profile: ${lk} mole fraction and temperature` }));
    const idx = (a) => a.map((_, i) => i + 1);
    const series = [];
    if (Array.isArray(st.x)) series.push({ id: 'x', label: `Liquid x (${lk})`, color: 'ethanol', x: idx(st.x), y: st.x });
    if (Array.isArray(st.y)) series.push({ id: 'y', label: `Vapour y (${lk})`, color: 'isobutanol', x: idx(st.y), y: st.y, dashed: true });
    const c1 = h('div');
    box.appendChild(c1);
    if (series.length) {
      lineChart(c1, { series, xLabel: 'Stage, from the bottom', yLabel: `${lk} mole fraction`, height: 190,
        format: { x: (v) => num(v, '0f'), y: (v) => num(v, 'sig2') } });
    }
    if (Array.isArray(st.T) && st.T.length) {
      const c2 = h('div');
      box.appendChild(c2);
      lineChart(c2, { series: [{ id: 'T', label: 'Temperature', color: 'warn', x: idx(st.T), y: st.T.map((t) => t - 273.15) }],
        xLabel: 'Stage, from the bottom', yLabel: 'T', yUnits: '°C', height: 160, legend: false, yDomain: undefined,
        format: { x: (v) => num(v, '0f'), y: (v) => num(v, '1f') } });
    }
    box.appendChild(h('p', { class: 'tw-note', text: 'McCabe–Thiele stage-by-stage solution from the export; stage 1 is the bottom (reboiler side). Try the distillation lab to build it yourself.' }));
    return box;
  }

  function costView(id, st) {
    const tea = data.scenario().tea ?? {};
    const wrap = h('div', { class: 'tw-cost' });
    const items = Object.entries(st.purchase_costs ?? {}).filter(([, v]) => v > 0).sort((a, b) => b[1] - a[1]);
    if (items.length) {
      const host = h('div');
      wrap.appendChild(h('h4', { class: 'tw-subhead', text: 'Purchase cost by item' }));
      wrap.appendChild(host);
      barChart(host, { bars: items.map(([k, v]) => ({ id: k, label: k, value: v / 1e3 })), units: 'k$', format: (v) => num(v, v >= 100 ? '0f' : 'sig3') });
    }
    const bmf = st.purchase_cost > 0 ? st.installed_cost / st.purchase_cost : null;
    wrap.appendChild(kv([
      ['Purchase cost', money(st.purchase_cost), 'Free-on-board equipment price.'],
      ['Installed cost', money(st.installed_cost), 'Equipment set in place with piping, instruments, foundations and labour.'],
      bmf ? ['Installed / purchase', num(bmf, '0.2f'), 'Effective bare-module factor of this unit.'] : null,
      tea.installed_equipment_cost ? ['Share of plant', pct(st.installed_cost / tea.installed_equipment_cost, 2), 'Of the installed equipment cost of the whole plant.'] : null,
      ['Utility cost', h('span', {}, qty(st.utility_cost, '$/h'), h('span', { class: 'tw-units', text: ` · ${num(conv(st.utility_cost, 'M$/y', hours), 'sig3')} M$/y` })), 'Purchased utilities (mostly electricity) at the plant\'s prices.'],
    ]));
    return wrap;
  }

  // -------------------------------------------------------------- stream
  function renderStream(id) {
    const s = data.stream(id);
    const ss = data.streamState(id);
    const wrap = h('div', { class: 'tw-insp__content' });
    const flowing = ss && ss.F_mass > 0;
    wrap.appendChild(h('div', { class: 'tw-ident' },
      h('div', { class: 'tw-ident__row' }, h('span', { class: 'tw-tag tw-tag--lg tw-tag--stream', text: s.label || s.id }),
        h('h2', { class: 'tw-ident__name', text: s.name ?? (s.label ? `Stream ${s.label}` : 'Unnamed stream') })),
      h('div', { class: 'tw-ident__chips' },
        h('span', { class: `tw-role tw-role--${s.role}`, text: ROLE_LABEL[s.role] ?? s.role }),
        flowing ? h('span', { class: `tw-phase tw-phase--${ss.phase}`, text: PHASE_LABEL[ss.phase] ?? ss.phase }) : pill('No flow', 'neutral'),
        s.supplied_by ? pill(`Supplied by ${data.unit(s.supplied_by) ? unitTag(raw, s.supplied_by) : s.supplied_by}`, 'accent', 'The process water center balances this water stream.') : null,
        !s.label ? pill('Anonymous', 'neutral', 'BioSTEAM gave this stream no ID; the twin names it after its unit and port.') : null),
      h('div', { class: 'tw-fromto' },
        h('div', { class: 'tw-fromto__end' }, h('span', { class: 'tw-fromto__label', text: 'From' }), s.source ? unitBtn(s.source, { withName: true }) : h('span', { class: 'tw-muted', text: 'outside the plant' })),
        icon('arrowRight', 'tw-fromto__arrow'),
        h('div', { class: 'tw-fromto__end' }, h('span', { class: 'tw-fromto__label', text: 'To' }), s.sink ? unitBtn(s.sink, { withName: true }) : h('span', { class: 'tw-muted', text: 'outside the plant' }))),
      scenarioLine()));
    if (!ss) { wrap.appendChild(h('p', { class: 'tw-empty', text: 'This stream has no results in this scenario.' })); return wrap; }
    if (!flowing) wrap.appendChild(h('div', { class: 'tw-callout tw-callout--idle' }, icon('info'), h('p', { text: 'No flow in this scenario.' })));

    // a unit's note on a model idealisation explains this stream's state: show it here too
    const modelNotes = flowing ? streamModelNotes(raw, id, state.scenario) : [];
    for (const n of modelNotes) {
      wrap.appendChild(h('div', { class: 'tw-note tw-note--warn tw-note--icon tw-modelnote' }, icon('info'),
        h('span', {}, h('strong', { text: 'Model note from ' }), unitBtn(n.unit), h('span', { text: `: ${n.text}` }))));
    }
    const odd = modelNotes.length ? null : phaseOddity(ss);
    if (odd) wrap.appendChild(h('p', { class: 'tw-note tw-note--warn tw-note--icon' }, icon('info'), h('span', { text: odd })));
    wrap.appendChild(section('Conditions and flows', kv([
      ['Temperature', h('span', {}, qty(ss.T - 273.15, '°C', '1f'), h('span', { class: 'tw-units', text: ` · ${num(ss.T, '1f')} K` }))],
      ['Pressure', h('span', {}, qty(ss.P / 1e5, 'bar', 'sig3'), h('span', { class: 'tw-units', text: ` · ${num(ss.P / 1e3, 'sig3')} kPa` }))],
      ['Mass flow', h('span', {}, qty(ss.F_mass, 'kg/h'), h('span', { class: 'tw-units', text: ` · ${num(ss.F_mass / 1e3, 'sig3')} t/h` }))],
      ['Molar flow', qty(ss.F_mol, 'kmol/h')],
      ['Volumetric flow', qty(ss.F_vol, 'm³/h'), 'At the stream\'s temperature and pressure.'],
      ['Enthalpy flow', h('span', {}, qty(conv(ss.H, 'MW'), 'MW', 'sig3'), h('span', { class: 'tw-units', text: ` · ${num(ss.H)} kJ/h` })), 'Relative to the thermosteam reference state (25 °C, 1 atm); only differences are meaningful.'],
      isNum(ss.x_solids) && ss.x_solids > 0 ? ['Solids', pct(ss.x_solids), 'Mass fraction of solid-state chemicals.'] : null,
      ss.price ? (() => {
        const b = priceBasis(raw, state.scenario, id);
        return ['Price', b && !b.sameBasis ? h('span', {}, qty(ss.price, '$/kg of product', '0.3f'), h('span', { class: 'tw-units', text: ` · = ${num(b.market, '0.3f')} $/kg of ${b.chem ? b.chem.toLowerCase() : 'main chemical'} contained` }))
          : qty(ss.price, '$/kg', 'sig3'), 'Per kg of this stream: price × mass flow = value of flow.'];
      })() : null,
      ss.cost ? ['Value of flow', h('span', {}, qty(ss.cost, '$/h'), h('span', { class: 'tw-units', text: ` · ${num(conv(ss.cost, 'M$/y', hours), 'sig3')} M$/y` })), 'Price × mass flow: a purchase for a feed, revenue for a product.'] : null,
    ]), { id: 'conditions' }));

    // composition
    const { rows, pseudo } = compositionRows(data.chemicals, ss);
    if (rows.length) {
      const barHost = h('div');
      compositionBar(barHost, { parts: rows.map((r) => ({ id: r.id, label: r.name, value: r.kg, color: chemColor(r.id, r.group) })), legend: 5, height: 14 });
      const t = sortableTable([
        { key: 'name', label: 'Component', header: true, get: (r) => r.name, render: (r) => h('span', { class: 'tw-chemcell', title: r.formula ? `${r.name}, ${r.formula}` : r.name }, h('span', { class: 'tw-chemcell__dot', style: { '--sw': chemColor(r.id, r.group) } }), h('span', { text: r.name })) },
        { key: 'kg', label: 'Flow', units: 'kg/h', num: true, get: (r) => r.kg, render: (r) => num(r.kg) },
        { key: 'wt', label: 'Mass', units: 'wt %', num: true, get: (r) => r.wt, render: (r) => (r.wt == null ? DASH : num(r.wt * 100, r.wt < 0.001 ? 'sig2' : '2f')) },
        { key: 'mol', label: 'Mole', units: 'mol %', num: true, get: (r) => r.mol,
          render: (r) => (r.pseudo ? h('span', { class: 'tw-muted', title: 'Pseudo-component without a true molecular weight: no mole fraction', text: 'n/a †' }) : r.mol == null ? DASH : num(r.mol * 100, r.mol < 0.001 ? 'sig2' : '2f')) },
      ], { rows, sortKey: 'kg', sortDir: -1, dense: true, caption: 'Composition' });
      wrap.appendChild(section(`Composition (${rows.length} components)`, h('div', {}, barHost, t.el,
        pseudo.length ? h('p', { class: 'tw-note', text: `† ${pseudo.join(', ')}: pseudo-component${pseudo.length > 1 ? 's' : ''} with no true molecular weight (BioSTEAM gives ${pseudo.length > 1 ? 'them' : 'it'} MW = 1), left out of the mole fractions; mol % is over the true molecules only.` }) : null,
        h('p', { class: 'tw-note', text: 'Flows below 10⁻⁶ kg/h are not exported. Click a column heading to sort.' })), { id: 'composition' }));
    }

    const c = compareId();
    if (c) {
      const s2 = data.streamState(id, c) ?? {};
      const keyChems = rows.sort((a, b) => b.kg - a.kg).slice(0, 4);
      wrap.appendChild(compareTable([
        { label: 'Mass flow', units: 'kg/h', a: ss.F_mass, b: s2.F_mass },
        { label: 'Temperature', units: '°C', a: ss.T - 273.15, b: isNum(s2.T) ? s2.T - 273.15 : null, spec: '1f' },
        { label: 'Pressure', units: 'bar', a: ss.P / 1e5, b: isNum(s2.P) ? s2.P / 1e5 : null, spec: 'sig3' },
        { label: 'Value of flow', units: '$/h', a: ss.cost, b: s2.cost, better: s.role === 'product' ? 'up' : s.role === 'feed' ? 'down' : null },
        ...keyChems.map((r) => ({ label: r.name, units: 'kg/h', a: r.kg, b: s2.comp?.[r.id] ?? 0 })),
      ]));
    }
    return wrap;
  }

  // ---------------------------------------------------------------- area
  function renderArea(id) {
    const s = areaSummary(raw, id, state.scenario);
    const a = s.area;
    const wrap = h('div', { class: 'tw-insp__content' });
    wrap.appendChild(h('div', { class: 'tw-ident' },
      h('div', { class: 'tw-ident__row' }, h('span', { class: 'tw-tag tw-tag--lg tw-tag--area', text: a.code }), h('h2', { class: 'tw-ident__name', text: a.name })),
      h('div', { class: 'tw-ident__chips' }, (() => {
        const states = s.units.map((x) => (x.state?.extra?.bypassed ? 'bypassed' : x.state?.active === false ? 'idle' : 'operating'));
        const op = states.filter((x) => x === 'operating').length;
        const by = states.filter((x) => x === 'bypassed').length;
        if (!op) return pill('Idle in this scenario (not built)', 'neutral', `None of its ${s.units.length} units operates in this scenario${by ? ` (${by} bypassed)` : ''}.`);
        return pill(`${op} of ${s.units.length} units operating`, 'good', by ? `${by} bypassed in this scenario.` : null);
      })()),
      a.description ? h('p', { class: 'tw-ident__role', text: a.description }) : null,
      scenarioLine()));
    const r = s.rec;
    wrap.appendChild(section('Cost and utilities of the area', kv([
      ['Installed cost', qty(conv(s.installed, 'M$'), 'M$', 'sig3'), s.groups.length ? 'All of the area\'s equipment, including the cost groups listed below.' : 'Installed equipment cost of the area\'s units.'],
      ...s.groups.map((g) => [`of which ${g.group}`, qty(conv(g.installed, 'M$'), 'M$', 'sig3'), `BioSTEAM books this share of the area's equipment in a separate "${g.group}" cost group; it belongs to this area's units and is included above.`]),
      s.share != null ? ['Share of plant', pct(s.share, 1), 'Of the installed equipment cost of the plant.'] : null,
      s.util ? [s.util.heating < 0 ? 'Heating utility saved' : 'Heating utilities used', qty(conv(Math.abs(s.util.heating), 'MW'), 'MW', 'sig3'),
        `Heating utility duty of the area's process units${s.util.corrected.length ? `, with the duties BioSTEAM books twice (${s.util.corrected.join(', ')}) counted once` : ''}. Utility facilities supply heat and show 0 here.`] : null,
      s.util ? [s.util.cooling < 0 ? 'Cooling utility saved' : 'Cooling utilities used', qty(conv(Math.abs(s.util.cooling), 'MW'), 'MW', 'sig3'),
        `Cooling utility duty of the area's process units${s.util.corrected.length ? ', double-booked duties counted once' : ''}.`] : null,
      r ? ['Electricity', qty(r.power, 'kW')] : null,
      r ? ['Operating cost', qty(conv(r.material_cost, 'M$'), 'M$/y', 'sig3'), 'Priced feeds and stream utilities of the area, per year.'] : null,
    ]), { id: 'area-cost' }));
    const t = sortableTable([
      { key: 'tag', label: 'Unit', header: true, get: (x) => unitTag(raw, x.unit.id), render: (x) => unitBtn(x.unit.id) },
      { key: 'name', label: 'Name', get: (x) => x.unit.name },
      { key: 'cost', label: 'Installed', units: 'M$', num: true, get: (x) => x.state?.installed_cost ?? 0, render: (x) => (x.state?.installed_cost ? num(x.state.installed_cost / 1e6, 'sig3') : DASH) },
      { key: 'active', label: 'State', get: (x) => (x.state?.extra?.bypassed ? 2 : x.state?.active === false ? 1 : 0),
        render: (x) => (x.state?.extra?.bypassed ? pill('Bypassed', 'warn') : x.state?.active === false ? pill('Idle', 'neutral') : pill('Operating', 'good')) },
    ], { rows: s.units, sortKey: 'cost', sortDir: -1, dense: true, onRowClick: (x) => select({ type: 'unit', id: x.unit.id }), rowLabel: (x) => `Inspect ${x.unit.label} ${x.unit.name}`, caption: `Units of ${a.name}` });
    wrap.appendChild(section(`Units (${s.units.length})`, t.el, { id: 'area-units' }));
    const c = compareId();
    if (c) {
      const s2 = areaSummary(raw, id, c);
      wrap.appendChild(compareTable([
        { label: 'Installed cost', units: 'M$', a: conv(s.installed, 'M$'), b: conv(s2.installed, 'M$'), better: 'down', spec: 'sig3' },
        { label: 'Heating duty', units: 'MW', a: conv(s.rec?.heating_duty, 'MW'), b: conv(s2.rec?.heating_duty, 'MW'), better: 'down' },
        { label: 'Cooling duty', units: 'MW', a: conv(s.rec?.cooling_duty, 'MW'), b: conv(s2.rec?.cooling_duty, 'MW') },
        { label: 'Electricity', units: 'kW', a: s.rec?.power, b: s2.rec?.power, better: 'down' },
        { label: 'Operating cost', units: 'M$/y', a: conv(s.rec?.material_cost, 'M$'), b: conv(s2.rec?.material_cost, 'M$'), better: 'down' },
      ]));
    }
    return wrap;
  }

  // ------------------------------------------------------------ overview
  function renderOverview() {
    const m = plantMetrics(raw, state.scenario);
    const sc = data.scenario();
    const wrap = h('div', { class: 'tw-insp__content' });
    wrap.appendChild(h('div', { class: 'tw-ident' },
      h('h2', { class: 'tw-ident__name', text: 'Whole plant' }),
      h('p', { class: 'tw-ident__role', text: sc.description ?? '' }),
      h('p', { class: 'tw-hint' }, icon('info'), h('span', { text: ui.has3D === false ? 'Pick a unit, stream or area in Explore to inspect it here.' : 'Click equipment or a pipe in the 3D view, or pick one in Explore, to inspect it here.' }))));

    const flowTable = (items, kind) => sortableTable([
      { key: 'name', label: kind === 'feed' ? 'Feed' : 'Product', header: true, get: (r) => r.name, render: (r) => streamBtn(r.id) },
      { key: 'F', label: 'Flow', units: 't/h', num: true, get: (r) => r.F_mass, render: (r) => num(r.F_mass / 1e3, 'sig3') },
      { key: 'cost', label: kind === 'feed' ? 'Cost' : 'Revenue', units: 'M$/y', num: true, get: (r) => r.cost, render: (r) => (r.cost ? num(conv(r.cost, 'M$/y', hours), 'sig3') : DASH) },
    ], { rows: items, sortKey: 'F', sortDir: -1, dense: true, onRowClick: (r) => select({ type: 'stream', id: r.id }), rowLabel: (r) => `Inspect stream ${r.name}`, caption: kind === 'feed' ? 'Feeds' : 'Products' }).el;

    wrap.appendChild(section(`Products (${m.products.filter((p) => p.F_mass > 0).length})`, flowTable(m.products.filter((p) => p.F_mass > 0), 'product'), { id: 'products' }));
    wrap.appendChild(section(`Priced feeds (${m.feeds.length})`, flowTable(m.feeds, 'feed'), { id: 'feeds', open: true }));

    const fs = m.feedstock;
    const fsName = fs?.name ? lowerName(fs.name) : 'feedstock';
    wrap.appendChild(section('Key ratios', h('div', {},
      kv([
        m.ethanolPerFeed ? ['Ethanol yield', qty(m.ethanolPerFeed, `kg/kg ${fsName}`, '0.3f'), `kg of pure ethanol in the product per kg of ${fsName} fed.`] : null,
        m.isobutanolPerFeed ? ['Isobutanol yield', qty(m.isobutanolPerFeed, `kg/kg ${fsName}`, '0.3f'), `kg of pure isobutanol in the product per kg of ${fsName} fed.`] : null,
        m.alcoholPerFeed ? ['Alcohols, total', qty(m.alcoholPerFeed, `kg/kg ${fsName}`, '0.3f')] : null,
        m.waterPerAlcohol != null ? ['Water intake', qty(m.waterPerAlcohol, 'kg/kg alcohol', 'sig3'), `Pure-water inlets crossing the plant boundary (recycle the process water center supplies excluded), per kg of alcohol contained in the products (${num(m.alcohol)} kg/h of ethanol + isobutanol; the denatured product stream is ${num(m.alcoholProduct)} kg/h).`] : null,
        m.heatingPerAlcohol != null ? ['Process heating, gross', qty(m.heatingPerAlcohol, 'MJ/kg alcohol', 'sig3'), heatingTip(m)] : null,
        m.heatingNetPerAlcohol != null && m.heat.hxnSaved > 0 ? ['Process heating, after heat integration', qty(m.heatingNetPerAlcohol, 'MJ/kg alcohol', 'sig3'),
          `Gross process heating minus the ${num(conv(m.heat.hxnSaved, 'MW'), 'sig3')} MW the heat exchanger network recovers from hot streams. ${heatContext(m)}`] : null,
        m.electricityPerAlcohol != null ? ['Electricity use', qty(m.electricityPerAlcohol, 'kWh/kg alcohol', 'sig3'), `Electricity consumed (${num(m.electricityConsumed)} kW) per kg of alcohol contained in the products.`] : null,
        m.methanePerAlcohol != null ? ['Natural gas', qty(m.methanePerAlcohol, 'kg/kg alcohol', 'sig3'), 'Methane bought (boiler, dryer, oxidizer) per kg of alcohol contained in the products.'] : null,
        m.feedstockCostShare != null ? ['Feedstock share of AOC', pct(m.feedstockCostShare, 1), `${fs.name} purchases as a share of the annual operating cost.`] : null,
      ]),
      h('p', { class: 'tw-note', text: `Basis: every "per kg alcohol" ratio divides by the ethanol + isobutanol contained in the products (${num(m.alcohol)} kg/h), the same basis as the yields; the denatured ethanol product stream is heavier (${num(m.alcoholProduct)} kg/h with its gasoline denaturant).` }),
      m.waterIn.length ? section('What counts as water intake', h('ul', { class: 'tw-list' }, ...m.waterIn.map((w) => h('li', {}, streamBtn(w.id), h('span', { class: 'tw-units', text: ` ${num(w.water)} kg/h` })))), { open: false, level: 4 }) : null), { id: 'ratios' }));

    const mb = m.massBalance;
    if (mb) {
      const unitRes = Object.entries(mb.unit_residuals ?? {}).sort((a, b) => Math.abs(b[1]) - Math.abs(a[1]));
      const closure = mb.in ? mb.out / mb.in : null;
      wrap.appendChild(section('Overall mass balance', h('div', {},
        h('div', { class: 'tw-balance__row' },
          h('div', { class: 'tw-balance__cell' }, h('span', { class: 'tw-balance__label', text: 'Σ in' }), h('span', { class: 'tw-balance__num', text: qty(mb.in / 1e3, 't/h', 'sig4') })),
          h('div', { class: 'tw-balance__cell' }, h('span', { class: 'tw-balance__label', text: 'Σ out' }), h('span', { class: 'tw-balance__num', text: qty(mb.out / 1e3, 't/h', 'sig4') })),
          h('div', { class: 'tw-balance__cell' }, h('span', { class: 'tw-balance__label', text: 'Residual' }), h('span', { class: 'tw-balance__num', text: qty(mb.residual, 'kg/h') })),
          h('div', { class: 'tw-balance__cell' }, h('span', { class: 'tw-balance__label', text: 'Relative' }), pill(pct(mb.relative_residual, 2), closureTone(closure)))),
        h('p', { class: 'tw-note', text: 'Over every stream that crosses the plant boundary. The residual comes from model units that do not conserve mass by construction:' }),
        h('ul', { class: 'tw-list tw-list--cols' }, ...unitRes.map(([uid, v]) => h('li', {}, unitBtn(uid), h('span', { class: 'tw-units', text: ` ${num(v)} kg/h` }))))), { id: 'plant-balance' }));
    }
    const v = sc.validation;
    if (v) {
      wrap.appendChild(section('Simulation checks', h('div', {},
        h('p', {}, v.ok ? pill('Converged and validated', 'good') : pill('Check the issues', 'warn')),
        v.issues?.length ? h('ul', { class: 'tw-list' }, ...v.issues.map((t) => h('li', { text: String(t) }))) : null,
        kv([
          v.n_simulations ? ['Simulations run', num(v.n_simulations, '0f')] : null,
          v.pin_deviation ? ['MPSP vs documented pin', Object.entries(v.pin_deviation).map(([k, x]) => `${k} ${num(x * 100, 'sig2')} %`).join(', '), 'Relative deviation of the exported MPSP from the value in the documentation.'] : null,
        ])), { id: 'validation', open: false }));
    }
    return wrap;
  }

  return { render };
}
