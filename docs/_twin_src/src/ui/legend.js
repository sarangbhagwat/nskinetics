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

const TRANSFORM_NOTE = { log: 'log scale', sqrt: 'square-root scale', 'signed-sqrt': 'signed √ scale', linear: 'linear scale' };

export function createLegend(host, ctx, ui) {
  const { bus, state, data } = ctx;
  // Until the user folds or unfolds it, the legend starts as a small chip on
  // narrow windows (phones, embeds under ~900 px) and whenever the free 3D
  // area is narrow; otherwise as a compact card.
  const pref = store.get('tw.legend.collapsed', null);
  let userSet = pref != null;
  let collapsed = userSet ? pref : window.innerWidth < 900;
  let details = false; // pipe legend: show the one-line descriptions
  const box = h('section', { class: 'tw-legend', 'aria-label': 'Overlay legend' });
  host.appendChild(box);

  function pipeLegend() {
    const s = ctx.scene ?? null;
    if (!s || typeof s.pipeLegend !== 'function') return null;
    try { return s.pipeLegend(); } catch (e) { console.error('[ui] scene.pipeLegend failed', e); return null; }
  }

  /** Line swatch; non-colour cue from the entry: dashed | dotted | double | thick (pattern), or dashed: true. */
  function lineSwatch(p) {
    const pattern = p.cue ?? p.pattern ?? (p.dashed ? 'dashed' : 'solid');
    return h('span', { class: `tw-legend__swatch tw-legend__swatch--line is-${pattern}`, style: { '--sw': p.color }, 'aria-hidden': 'true' });
  }

  function render() {
    const scale = overlayScale(state.overlay, state.scenario);
    box.replaceChildren();
    const title = scale ? `${scale.label}${scale.units ? ` (${scale.units})` : ''}` : 'Pipes and equipment';
    const head = h('button', { type: 'button', class: 'tw-legend__head', 'aria-expanded': String(!collapsed),
      'data-tip': collapsed ? 'Show the legend' : 'Fold the legend' },
    icon('layers'),
    h('span', { class: 'tw-legend__title' }, h('span', { class: 'tw-sr', text: 'Legend: ' }), title),
    icon(collapsed ? 'chevronUp' : 'chevronDown', 'tw-legend__chev'));
    head.addEventListener('click', () => { collapsed = !collapsed; userSet = true; store.set('tw.legend.collapsed', collapsed); render(); box.querySelector('.tw-legend__head')?.focus(); });
    box.appendChild(head);
    box.classList.toggle('is-collapsed', collapsed && !inPop);
    if (inPop) head.hidden = true; // the popover is the container: nothing to fold
    if (collapsed && !inPop) return;
    if (scale?.transform && scale.transform !== 'linear') box.appendChild(h('span', { class: 'tw-legend__badge', text: TRANSFORM_NOTE[scale.transform] ?? `${scale.transform} scale` }));

    if (!scale) {
      const pl = pipeLegend();
      if (pl instanceof Node) box.appendChild(pl);
      else if (Array.isArray(pl) && pl.length) {
        const hasDesc = pl.some((p) => p.description);
        box.appendChild(h('ul', { class: `tw-legend__cats tw-legend__cats--pipes${details ? ' has-details' : ''}` }, ...pl.map((p) => h('li', { title: p.description ?? '' },
          lineSwatch(p),
          h('span', { class: 'tw-legend__item' }, h('span', { class: 'tw-legend__lbl', text: p.label }),
            details && p.description ? h('span', { class: 'tw-legend__sub', text: p.description }) : null)))));
        if (hasDesc) {
          box.appendChild(h('button', { type: 'button', class: 'tw-link tw-legend__more', 'aria-pressed': String(details),
            on: { click: () => { details = !details; render(); box.querySelector('.tw-legend__more')?.focus(); } } }, details ? 'Hide descriptions' : 'What do these mean?'));
        }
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
    const what = scale.target === 'streams' ? 'streams' : 'units';
    if (scale.clippedBelow > 0) {
      box.appendChild(h('p', { class: 'tw-legend__meta' }, h('span', { class: 'tw-legend__swatch', style: { '--sw': scale.ticks[0]?.color }, 'aria-hidden': 'true' }),
        h('span', { text: `${scale.clippedBelow} smaller value${scale.clippedBelow === 1 ? ' is' : 's are'} shown in the minimum colour (the scale spans four decades; "≤" on the first tick).` })));
    }
    if (n < total) {
      box.appendChild(h('p', { class: 'tw-legend__meta' },
        h('span', { class: 'tw-legend__swatch tw-legend__swatch--none', 'aria-hidden': 'true' }),
        h('span', {}, h('strong', { text: 'No value / not applicable' }),
          h('span', { text: ` (drawn uncoloured): ${total - n} of ${total} ${what}${scale.target === 'streams' ? ', for example no flow' : ', for example idle units or utility facilities'}.` }))));
    }
  }
  for (const k of ['overlay', 'scenario']) bus.on(`state:${k}`, render);
  // the pipe swatches read the scene's theme colours, which the scene applies a
  // microtask after state:theme: redraw on its signal (and, without a scene,
  // on the next frame after the change)
  bus.on('scene:theme-applied', render);
  // the cue text of the pipe legend changes when the scene pauses the animation
  bus.on('scene:flow-status', render);
  bus.on('state:theme', () => { if (!ctx.scene) requestAnimationFrame(render); });
  bus.on('ui:layout', ({ left = 0, right = 0 } = {}) => {
    if (userSet) return;
    const want = window.innerWidth < 900 || window.innerWidth - left - right < 560;
    if (want !== collapsed) { collapsed = want; render(); }
  });
  // phone layout: the floating chip would cover the 3D strip, so the legend is
  // hidden there while a panel is open and is shown inside the View popover
  let inPop = null; // {parent, next} while the legend lives in a popover
  function moveTo(slot) {
    if (inPop) return () => {};
    inPop = { parent: box.parentNode, next: box.nextSibling };
    box.classList.add('is-inpop');
    slot.appendChild(box);
    render();
    return () => {
      if (!inPop) return;
      box.classList.remove('is-inpop');
      inPop.parent?.insertBefore(box, inPop.next);
      inPop = null;
      render();
    };
  }
  render();
  return { render, moveTo, el: box, get collapsed() { return collapsed; } };
}
