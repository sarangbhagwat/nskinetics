// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Scenario comparison dialog: every scenario side by side, sortable, with
// small inline bars; pick the active and the comparison scenario from it.
import { h, icon, nextId, store } from './dom.js';
import { sortableTable, pill } from './widgets.js';
import { num, jargonLine, JARGON } from './format.js';
import { compareGroups, priceNA, NO_IRR } from './metrics.js';
import { firstSentence } from './topbar.js';

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);

export function openCompareDialog(ctx, ui) {
  const { state, setState, data } = ctx;
  const groups = compareGroups(data.raw);
  let groupId = store.get('tw.compare.group', groups[0].id);
  if (!groups.find((g) => g.id === groupId)) groupId = groups[0].id;
  const rows = data.scenarioIds.map((id) => data.scenario(id));

  const tabs = h('div', { class: 'tw-segtabs', role: 'tablist', 'aria-label': 'Column group' });
  const panel = h('div', { class: 'tw-compare__panel', role: 'tabpanel', id: nextId('tw-cp') });
  const legend = h('p', { class: 'tw-note' });

  function scenarioCell(sc) {
    const isActive = sc.id === state.scenario;
    const isCmp = sc.id === state.compareScenario;
    return h('div', { class: 'tw-sccell' },
      h('div', { class: 'tw-sccell__top' }, h('strong', { text: sc.label ?? sc.id, title: jargonLine(sc.label) || null }),
        isActive ? pill('Showing', 'accent') : null, isCmp ? pill('Compared', 'neutral') : null),
      h('span', { class: 'tw-sccell__desc', text: `${jargonLine(sc.label) ? `${jargonLine(sc.label)}. ` : ''}${firstSentence(sc.description)}` }),
      h('div', { class: 'tw-sccell__actions' },
        h('button', { type: 'button', class: 'tw-btn tw-btn--sm', disabled: isActive, 'aria-label': `Show scenario ${sc.label}`,
          on: { click: () => { setState({ scenario: sc.id }); render(); ui.toast(`Showing ${sc.label}.`, 'good'); } } }, isActive ? 'Showing' : 'Show'),
        h('button', { type: 'button', class: 'tw-btn tw-btn--sm tw-btn--ghost', disabled: isActive, 'aria-pressed': String(isCmp),
          'aria-label': isCmp ? `Stop comparing with ${sc.label}` : `Compare ${data.scenario().label} with ${sc.label}`,
          on: { click: () => { setState({ compareScenario: isCmp ? null : sc.id }); render(); } } }, isCmp ? 'Stop comparing' : 'Compare')));
  }

  function render() {
    tabs.replaceChildren(...groups.map((g) => {
      const on = g.id === groupId;
      return h('button', { type: 'button', role: 'tab', class: 'tw-segtabs__tab', 'aria-selected': String(on), tabindex: on ? '0' : '-1', 'aria-controls': panel.id,
        on: {
          click: () => { groupId = g.id; store.set('tw.compare.group', groupId); render(); tabs.querySelector('[aria-selected="true"]')?.focus(); },
          keydown: (e) => {
            const i = groups.indexOf(g);
            const d = e.key === 'ArrowRight' ? 1 : e.key === 'ArrowLeft' ? -1 : 0;
            if (d) { e.preventDefault(); groupId = groups[(i + d + groups.length) % groups.length].id; store.set('tw.compare.group', groupId); render(); tabs.querySelector('[aria-selected="true"]')?.focus(); }
          },
        } }, g.label);
    }));
    const g = groups.find((x) => x.id === groupId);
    const cols = g.cols.filter((c) => rows.some((sc) => isNum(c.get(sc))));
    const stats = new Map(cols.map((c) => {
      const vals = rows.map((sc) => c.get(sc)).filter(isNum);
      const best = c.better === 'up' ? Math.max(...vals) : c.better === 'down' ? Math.min(...vals) : null;
      return [c.id, { max: Math.max(...vals.map(Math.abs), 1e-12), best }];
    }));
    const tcols = [
      { key: 'scenario', label: 'Scenario', title: `In the scenario names, ${JARGON.map(([a, m]) => `${a} = ${m}`).join('; ')}.`, header: true, get: (sc) => data.scenarioIds.indexOf(sc.id), render: scenarioCell, className: 'tw-compare__sc' },
      ...cols.map((c) => ({ key: c.id, label: c.code ? `${c.code} ${c.label}` : c.label, units: c.units, num: true, get: c.get,
        title: [/^(titer|yield|prod)_/.test(c.id) ? 'One of the TRY metrics (titer, rate = productivity, yield) of the fermentation.' : '',
          c.better ? `${c.better === 'up' ? 'Higher' : 'Lower'} is better.` : ''].filter(Boolean).join(' ') || undefined,
        render: (sc) => {
          const v = c.get(sc);
          if (!isNum(v)) {
            const why = c.product ? priceNA(sc, c.product) : c.id === 'irr' ? `None: ${NO_IRR}.` : null;
            return h('span', { class: `tw-muted${why ? ' has-tip' : ''}`, tabindex: why ? '0' : null, 'data-tip': why, text: 'n/a' });
          }
          const s = stats.get(c.id);
          const isBest = s.best != null && v === s.best && rows.filter((r) => isNum(c.get(r))).length > 1;
          return h('span', { class: `tw-cellbar${isBest ? ' is-best' : ''}` },
            h('span', { class: 'tw-cellbar__num' }, isBest ? icon('star', 'tw-cellbar__star') : null, num(v, c.spec)),
            h('span', { class: 'tw-cellbar__track', 'aria-hidden': 'true' }, h('span', { class: `tw-cellbar__fill${v < 0 ? ' is-neg' : ''}`, style: { width: `${(Math.abs(v) / s.max) * 100}%` } })),
            isBest ? h('span', { class: 'tw-sr', text: ' (best)' }) : null);
        } })),
    ];
    const t = sortableTable(tcols, { rows, sortKey: 'scenario', sortDir: 1, caption: `Scenario comparison: ${g.label}`,
      rowKey: (sc) => sc.id, selectedKey: state.scenario });
    panel.replaceChildren(t.el);
    legend.textContent = `${rows.length} scenarios. Bars are scaled to the largest value in each column; the best value of a column with a preferred direction is marked with a star, in bold green. Click a heading to sort.`;
  }

  render();
  const body = h('div', { class: 'tw-compare' }, tabs, panel, legend);
  return ui.openDialog({ title: 'Compare scenarios', body, wide: true });
}
