// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// The lab's flux map: the network of pathway_data.js drawn in SVG. Arrow
// width is proportional to the carbon the step carries (a) summed over the
// batch up to harvest, as a share of the glucose carbon taken up, or (b) at
// the playhead, as a rate. Markers show what holds a step back at that
// moment: product inhibition, glucose repression, missing oxygen.
import { h, s, clear, add } from './dom.js';
import { fix, sig, pct } from './fmt.js';
import { PATHWAY, pathwayGeometry, carbonFluxes } from './pathway_data.js';
import { fluxesAt, cumulativeFluxes, peakFlux, regulationAt } from './analysis.js';
import { harvestTime, valueAt } from './playback.js';

const MAX_W = 15, MIN_W = 1.2;
const isNum = (x) => typeof x === 'number' && Number.isFinite(x);
// pitch of the three label lines of an arrow (drawing units; the text is 12.5 units, see lab.css)
const LINE = 15.5;

function arrowPath(e, w) {
  const dx = (e.x2 - e.x1) / e.len, dy = (e.y2 - e.y1) / e.len;
  const nx = -dy, ny = dx;
  const head = Math.min(e.len * 0.45, Math.max(8, w * 0.9 + 4));
  const hw = Math.max(4.5, w / 2 + 3.5), half = w / 2;
  const bx = e.x2 - dx * head, by = e.y2 - dy * head;
  const p = (x, y) => `${x.toFixed(1)} ${y.toFixed(1)}`;
  return `M${p(e.x1 + nx * half, e.y1 + ny * half)}L${p(bx + nx * half, by + ny * half)}L${p(bx + nx * hw, by + ny * hw)}L${p(e.x2, e.y2)}`
    + `L${p(bx - nx * hw, by - ny * hw)}L${p(bx - nx * half, by - ny * half)}L${p(e.x1 - nx * half, e.y1 - ny * half)}Z`;
}

/**
 * @param {object} [o]
 * @param {(mode: 'total'|'now') => void} [o.onMode]
 * @returns {{el, update({run, time, mode})}}
 */
export function createPathway({ onMode } = {}) {
  const geo = pathwayGeometry();
  const svg = s('svg', { class: 'lab-path__svg', viewBox: `0 0 ${geo.width} ${geo.height}`, role: 'group',
    'aria-label': 'Flux map of the yeast model: glucose to pyruvate, then to ethanol, acetate, carbon dioxide, cells and, in engineered strains, isobutanol' });
  const info = h('div', { class: 'lab-path__info', 'aria-live': 'polite' });
  const modeBtns = {
    total: h('button', { type: 'button', class: 'lab-seg__btn', onclick: () => onMode?.('total'), text: 'Whole batch' }),
    now: h('button', { type: 'button', class: 'lab-seg__btn', onclick: () => onMode?.('now'), text: 'At the playhead' }),
  };
  const caption = h('p', { class: 'lab-note' });
  const el = h('div', { class: 'lab-path' },
    h('div', { class: 'lab-path__bar' }, h('div', { class: 'lab-seg', role: 'group', 'aria-label': 'What the arrows show' }, modeBtns.total, modeBtns.now)),
    caption, svg, info,
    h('ul', { class: 'lab-path__key' },
      h('li', h('span', { class: 'lab-badge lab-badge--inh', text: '⊣ 88 %' }), ' capacity lost to product inhibition (ethanol, acetate, isobutanol)'),
      h('li', h('span', { class: 'lab-badge lab-badge--rep', text: 'G 40 %' }), ' capacity lost to glucose repression'),
      h('li', h('span', { class: 'lab-badge lab-badge--o2', text: 'O₂' }), ' needs oxygen (growth r7 only in part); “no O₂” when the air is off'),
      h('li', h('span', { class: 'lab-path__keyline' }), ' arrow width = carbon carried; a dashed line carries none'),
      h('li', { text: 'Isobutanol pathway: ALS, KARI and DHAD (r13–r15) are valine-biosynthesis enzymes; only KDC and ADH (r16, r17) are the Ehrlich steps.' })));

  const edgeEls = {}, nodeEls = {};
  let state = null, selected = null, sticky = null;

  for (const e of geo.edges) {
    const shape = s('path', { class: 'lab-path__arrow' });
    const off = s('line', { x1: e.x1, y1: e.y1, x2: e.x2, y2: e.y2, class: 'lab-path__idle' });
    const name = s('text', { x: e.label.x, y: e.label.y, 'text-anchor': e.label.anchor, class: 'lab-path__rid' },
      s('tspan', { class: 'lab-path__ridn', text: e.id }), ` ${e.short}`);
    const value = s('text', { x: e.label.x, y: e.label.y + LINE, 'text-anchor': e.label.anchor, class: 'lab-path__val' });
    const marks = s('text', { x: e.label.x, y: e.label.y + 2 * LINE, 'text-anchor': e.label.anchor, class: 'lab-path__marks' });
    const hitbox = s('line', { x1: e.x1, y1: e.y1, x2: e.x2, y2: e.y2, class: 'lab-path__hit' });
    const g = s('g', { class: 'lab-path__edge', 'data-rid': e.id, tabindex: 0, role: 'button', 'aria-label': `${e.id}: ${e.name}` }, off, shape, name, value, marks, hitbox);
    edgeEls[e.id] = { g, shape, off, value, marks, e };
    wire(g, { type: 'edge', id: e.id });
    add(svg, g);
  }
  for (const n of geo.nodes) {
    const rect = s('rect', { x: n.x - n.w / 2, y: n.y - n.h / 2, width: n.w, height: n.h, rx: 6, class: `lab-path__node lab-path__node--${n.kind}` });
    const label = s('text', { x: n.x, y: n.key || n.kind === 'sink' ? n.y - 4.5 : n.y + 4.5, 'text-anchor': 'middle', class: 'lab-path__nlabel', text: n.label });
    const conc = s('text', { x: n.x, y: n.y + 13, 'text-anchor': 'middle', class: 'lab-path__nconc' });
    const g = s('g', { class: 'lab-path__pool', tabindex: 0, role: 'button', 'aria-label': n.name }, rect, label, conc);
    nodeEls[n.id] = { g, rect, conc, n };
    wire(g, { type: 'node', id: n.id });
    add(svg, g);
  }

  function wire(g, sel) {
    const show = () => { selected = sel; describe(); mark(); };
    const hide = () => { selected = sticky; describe(); mark(); };
    g.addEventListener('pointerenter', show);
    g.addEventListener('pointerleave', hide);
    g.addEventListener('focus', show);
    g.addEventListener('blur', hide);
    g.addEventListener('click', () => { sticky = sticky && sticky.id === sel.id ? null : sel; selected = sticky ?? sel; describe(); mark(); });
    g.addEventListener('keydown', (ev) => { if (ev.key === 'Enter' || ev.key === ' ') { ev.preventDefault(); g.dispatchEvent(new MouseEvent('click')); } });
  }
  function mark() {
    for (const [id, x] of Object.entries(edgeEls)) x.g.classList.toggle('is-selected', selected?.type === 'edge' && selected.id === id);
    for (const [id, x] of Object.entries(nodeEls)) x.g.classList.toggle('is-selected', selected?.type === 'node' && selected.id === id);
  }

  function describe() {
    clear(info);
    if (!state) return;
    const { run, time, mode, flux, carbon, reference, reg } = state;
    if (!selected) {
      add(info, h('p', { class: 'lab-note', text: 'Point at an arrow or a pool (or Tab to it) to read its numbers.' }));
      return;
    }
    if (selected.type === 'node') {
      const n = nodeEls[selected.id].n;
      const c = n.key ? valueAt(run, n.key, time) : null;
      add(info, h('p', { class: 'lab-path__title', text: n.name }),
        h('p', { class: 'lab-path__line', text: n.description }),
        n.key ? h('p', { class: 'lab-path__line' }, h('b', { text: `${sig(c, 3)} g/L` }), ` at ${fix(time, 1)} h`) : null);
      return;
    }
    const e = edgeEls[selected.id].e;
    const r = reg[e.id] ?? {};
    const lines = [];
    const share = reference > 0 ? carbon[e.id] / reference : null;
    if (mode === 'total') {
      lines.push(h('p', { class: 'lab-path__line' }, h('b', { text: `${sig(flux[e.id], 3)} g ${e.substrateLabel}` }),
        ` per litre of initial charge went through this step up to harvest`,
        isNum(share) ? `: ${pct(share, share < 0.1 ? 1 : 0)} of the glucose carbon taken up.` : '.'));
    } else {
      lines.push(h('p', { class: 'lab-path__line' }, h('b', { text: `${sig(flux[e.id], 3)} g ${e.substrateLabel}/L/h` }), ` at ${fix(time, 1)} h`,
        isNum(share) ? ` (${pct(share, share < 0.1 ? 1 : 0)} of the glucose carbon being taken up).` : '.'));
    }
    if (r.inhibition) {
      const i = r.inhibition;
      lines.push(h('p', { class: 'lab-path__line' }, h('span', { class: 'lab-badge lab-badge--inh', text: `⊣ ${pct(i.total, 0)}` }),
        ` of its capacity is lost to product inhibition at ${fix(time, 1)} h (alone: ethanol ${pct(i.ethanol, 0)}, acetate ${pct(i.acetate, 0)}, isobutanol ${pct(i.isobutanol, 0)}).`));
    }
    if (isNum(r.repression)) {
      lines.push(h('p', { class: 'lab-path__line' }, h('span', { class: 'lab-badge lab-badge--rep', text: `G ${pct(r.repression, 0)}` }),
        ' of its capacity is switched off by glucose repression: the cell does not respire or eat acetate while sugar is plentiful.'));
    }
    if (isNum(r.oxygen)) {
      lines.push(h('p', { class: 'lab-path__line' }, h('span', { class: 'lab-badge lab-badge--o2', text: 'O₂' }),
        e.markers.oxygen === 'partial'
          ? ` Part of growth needs oxygen: ${pct(r.oxygen, 0)} of the rate is lost for lack of it right now.`
          : r.oxygen > 0.99 ? ' Needs oxygen, and the air is off: this step is stopped.' : ` Needs oxygen: ${pct(r.oxygen, 0)} of the rate is lost for lack of it right now.`));
    }
    add(info, h('p', { class: 'lab-path__title', text: `${e.id} · ${e.name}` }),
      h('p', { class: 'lab-path__sub', text: e.enzyme }), lines,
      e.description ? h('p', { class: 'lab-path__line lab-path__line--muted', text: e.description }) : null);
  }

  return {
    el,
    update({ run, time, mode }) {
      if (!run?.t?.length) return;
      const tau = harvestTime(run);
      const t = mode === 'now' ? Math.min(Math.max(0, time ?? tau), tau) : tau;
      const flux = mode === 'now' ? fluxesAt(run, t) : cumulativeFluxes(run, tau);
      const { carbon, reference } = carbonFluxes(flux);
      // scale: whole batch -> the glucose carbon taken up; playhead -> the largest carbon rate of the batch
      const scale = mode === 'now' ? peakFlux(run) * 0.4 : reference;
      const reg = regulationAt(run, t);
      state = { run, time: t, mode, flux, carbon, reference, reg };
      for (const [id, x] of Object.entries(edgeEls)) {
        const c = carbon[id];
        const on = c > 1e-9 * Math.max(1, scale) && scale > 0;
        const w = on ? Math.max(MIN_W, Math.min(MAX_W, MAX_W * c / scale)) : 0;
        x.g.classList.toggle('is-off', !on);
        x.shape.setAttribute('d', on ? arrowPath(x.e, w) : '');
        const share = reference > 0 ? c / reference : null;
        x.value.textContent = !on ? 'no flux'
          : mode === 'total' ? (isNum(share) ? pct(share, share < 0.095 ? 1 : 0) : '')
            : `${sig(flux[id], 2)} g/L/h`;
        const r = reg[id] ?? {};
        const parts = [];
        if (r.inhibition && r.inhibition.total >= 0.005) parts.push(`⊣ ${pct(r.inhibition.total, 0)}`);
        if (isNum(r.repression)) parts.push(`G ${pct(r.repression, 0)}`);
        if (isNum(r.oxygen)) parts.push(r.oxygen > 0.99 ? 'no O₂' : 'O₂');
        x.marks.textContent = parts.join('  ');
      }
      for (const x of Object.values(nodeEls)) {
        const c = x.n.key ? valueAt(run, x.n.key, t) : null;
        x.conc.textContent = x.n.key ? `${isNum(c) ? (c >= 100 ? fix(c, 0) : c >= 1 ? fix(c, 1) : c >= 0.01 ? fix(c, 2) : '0') : '?'} g/L` : 'gas';
        x.g.classList.toggle('is-piled', x.n.kind === 'intermediate' && isNum(c) && c > 5);
      }
      for (const [k, b] of Object.entries(modeBtns)) { b.classList.toggle('is-on', k === mode); b.setAttribute('aria-pressed', String(k === mode)); }
      caption.textContent = mode === 'total'
        ? `Where the carbon went over the batch (0 to ${fix(tau, 1)} h): each arrow as a share of the glucose carbon taken up. Pools and markers show the state at harvest.`
        : `Rates, pools and markers at ${fix(t, 1)} h. Play the batch or drag the playhead to watch them change.`;
      describe();
    },
  };
}
