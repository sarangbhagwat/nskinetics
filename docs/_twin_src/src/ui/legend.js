// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Overlay legend (bottom-left of the viewport), drawn from overlayScale()
// only: the shell defines no colour mapping of its own.
import { h, icon } from './dom.js';
import { overlayScale } from '../core/overlays.js';
import { store } from './dom.js';

const TRANSFORM_NOTE = { log: 'log scale', 'signed-sqrt': 'signed √ scale', linear: 'linear scale' };

export function createLegend(host, ctx, ui) {
  const { bus, state, data } = ctx;
  // Until the user folds or unfolds it, the legend starts folded whenever the
  // free 3D area is narrow (phones, or both panels open on a small screen).
  const pref = store.get('tw.legend.collapsed', null);
  let userSet = pref != null;
  let collapsed = userSet ? pref : window.innerWidth < 600;
  const box = h('section', { class: 'tw-legend', 'aria-label': 'Overlay legend' });
  host.appendChild(box);

  function pipeLegend() {
    const s = ctx.scene ?? null;
    if (!s || typeof s.pipeLegend !== 'function') return null;
    try { return s.pipeLegend(); } catch (e) { console.error('[ui] scene.pipeLegend failed', e); return null; }
  }

  function render() {
    const scale = overlayScale(state.overlay, state.scenario);
    box.replaceChildren();
    const toggle = h('button', { type: 'button', class: 'tw-iconbtn tw-iconbtn--sm tw-legend__toggle', 'aria-expanded': String(!collapsed),
      'aria-label': collapsed ? 'Show legend' : 'Hide legend', 'data-tip': collapsed ? 'Show legend' : 'Hide legend' }, icon(collapsed ? 'chevronUp' : 'chevronDown'));
    toggle.addEventListener('click', () => { collapsed = !collapsed; userSet = true; store.set('tw.legend.collapsed', collapsed); render(); });
    const title = scale ? `${scale.label}${scale.units ? ` (${scale.units})` : ''}` : 'Pipes and equipment';
    box.appendChild(h('header', { class: 'tw-legend__head' },
      h('h2', { class: 'tw-legend__title' }, icon('layers'), h('span', { text: title })),
      scale && scale.transform && scale.transform !== 'linear' ? h('span', { class: 'tw-legend__badge', text: TRANSFORM_NOTE[scale.transform] }) : null,
      toggle));
    box.classList.toggle('is-collapsed', collapsed);
    if (collapsed) return;

    if (!scale) {
      const pl = pipeLegend();
      if (pl instanceof Node) box.appendChild(pl);
      else if (Array.isArray(pl) && pl.length) {
        box.appendChild(h('ul', { class: 'tw-legend__cats tw-legend__cats--pipes' }, ...pl.map((p) => h('li', {},
          h('span', { class: `tw-legend__swatch tw-legend__swatch--line${p.dashed ? ' is-dashed' : ''}`, style: { '--sw': p.color } }),
          h('span', { class: 'tw-legend__item' }, h('span', { class: 'tw-legend__lbl', text: p.label }),
            p.description ? h('span', { class: 'tw-legend__sub', text: p.description }) : null)))));
      } else {
        box.appendChild(h('p', { class: 'tw-legend__desc', text: 'Equipment in its own colours. Pick a quantity under "Colour by" to colour pipes and equipment with simulation results.' }));
      }
      return;
    }

    if (scale.type === 'categorical') {
      box.appendChild(h('ul', { class: 'tw-legend__cats' }, ...scale.ticks.map((t) => h('li', {},
        h('span', { class: 'tw-legend__swatch', style: { '--sw': t.color } }), h('span', { text: t.label })))));
    } else {
      const stops = scale.ticks.map((t, i) => `${t.color} ${(i / (scale.ticks.length - 1)) * 100}%`).join(', ');
      const ramp = h('div', { class: 'tw-legend__ramp', style: { background: `linear-gradient(90deg, ${stops})` }, role: 'img',
        'aria-label': `Colour scale from ${scale.ticks[0].label} to ${scale.ticks[scale.ticks.length - 1].label}` });
      // Units are in the title; drop them from the tick labels so the labels fit.
      // With many ticks, label every other one (ends always labelled).
      const nT = scale.ticks.length;
      const step = nT > 6 ? 2 : 1;
      const short = (lbl) => (scale.units && String(lbl).endsWith(scale.units) ? String(lbl).slice(0, -scale.units.length).trim() : String(lbl));
      const ticks = h('div', { class: 'tw-legend__ticks', 'aria-hidden': 'true' },
        ...scale.ticks.map((t, i) => ((i % step && i !== nT - 1) ? null
          : h('span', { class: 'tw-legend__tick', style: { left: `${(i / (nT - 1)) * 100}%` }, text: short(t.label) }))));
      box.append(ramp, ticks);
      if (scale.type === 'diverging') box.appendChild(h('div', { class: 'tw-legend__ends' }, h('span', { text: 'cooled' }), h('span', { text: 'heated' })));
    }
    const sc = data.scenario();
    let n = 0; let total = 0;
    if (scale.target === 'streams') { for (const id of Object.keys(sc.streams)) { total++; if (scale.streamValue(id) != null) n++; } }
    else { for (const id of Object.keys(sc.units)) { total++; if (scale.unitValue(id) != null) n++; } }
    box.appendChild(h('p', { class: 'tw-legend__desc', text: scale.description }));
    box.appendChild(h('p', { class: 'tw-legend__meta' },
      h('span', { class: 'tw-legend__swatch tw-legend__swatch--none' }),
      h('span', { text: `Uncoloured: no value (no flow or idle). ${n} of ${total} ${scale.target === 'streams' ? 'streams' : 'units'} carry a value.` })));
  }
  for (const k of ['overlay', 'scenario', 'theme']) bus.on(`state:${k}`, render);
  bus.on('ui:layout', ({ left = 0, right = 0 } = {}) => {
    if (userSet) return;
    const want = window.innerWidth - left - right < 560;
    if (want !== collapsed) { collapsed = want; render(); }
  });
  render();
  return { render };
}
