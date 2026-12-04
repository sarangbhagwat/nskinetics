// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// DEV ONLY stand-in for src/scene (README section 4) used by ui_dev.js when
// the real scene does not exist yet: a flat schematic of areas and unit tags
// that honours selection, hover, overlays, labels, highlight, camera:focus,
// setInsets and pipeLegend, so the shell can be exercised end to end.
import { overlayScale } from '../core/overlays.js';

export function createStubScene(container, ctx) {
  const { bus, state, setState, data } = ctx;
  const style = document.createElement('style');
  style.textContent = `
  .stub { position:absolute; inset:0; overflow:auto; font:12px/1.3 var(--font-ui);
    background: radial-gradient(circle at 1px 1px, color-mix(in srgb, var(--muted) 25%, transparent) 1px, transparent 0) 0 0/22px 22px, var(--bg); }
  .stub__inner { min-height:100%; display:flex; flex-wrap:wrap; align-content:flex-start; gap:14px; padding:18px; box-sizing:border-box; }
  .stub__banner { width:100%; font:600 11px var(--font-mono); color:var(--muted); letter-spacing:.06em; text-transform:uppercase; }
  .stub__area { border:1px dashed var(--border); border-radius:4px; padding:8px; width:220px; background:color-mix(in srgb, var(--surface) 70%, transparent); }
  .stub__area.is-sel { border:2px solid var(--accent); }
  .stub__area h3 { margin:0 0 6px; font-size:11px; color:var(--muted); font-weight:700; text-transform:uppercase; letter-spacing:.05em; }
  .stub__units { display:flex; flex-wrap:wrap; gap:4px; }
  .stub__u { border:1px solid var(--text); background:var(--surface); color:var(--text); font:600 11px var(--font-mono); padding:2px 5px; cursor:pointer; border-radius:2px; }
  .stub__u.is-idle { opacity:.45; border-style:dashed; }
  .stub__u.is-sel { outline:3px solid var(--accent); outline-offset:1px; }
  .stub__u.is-hl { box-shadow:0 0 0 3px var(--warn); }
  .stub__u.is-hover { outline:2px dashed var(--accent); }
  .stub__u.flash { animation: stubflash .8s 2; }
  .stub__u small { font-weight:400; margin-left:4px; font-family: var(--font-ui); }
  .stub--nolabels .stub__u small { display:none; }
  .stub__inset { position:absolute; pointer-events:none; border:1px dashed color-mix(in srgb, var(--accent) 60%, transparent); }
  @keyframes stubflash { 50% { background: var(--accent); color: var(--accent-contrast);} }`;
  document.head.appendChild(style);
  const el = document.createElement('div');
  el.className = 'stub';
  const inner = document.createElement('div');
  inner.className = 'stub__inner';
  const inset = document.createElement('div');
  inset.className = 'stub__inset';
  el.append(inner, inset);
  container.appendChild(el);
  let highlight = new Set();
  let insets = { left: 0, right: 0, top: 0, bottom: 0 };
  const log = [];

  function render() {
    const sc = data.scenario();
    const scale = overlayScale(state.overlay, state.scenario);
    inner.replaceChildren();
    const banner = document.createElement('div');
    banner.className = 'stub__banner';
    banner.textContent = 'Scene stub (dev harness): the 3D plant is drawn here by src/scene';
    inner.appendChild(banner);
    for (const a of data.areas) {
      const box = document.createElement('section');
      box.className = `stub__area${state.selection?.type === 'area' && state.selection.id === a.id ? ' is-sel' : ''}`;
      box.dataset.area = a.id;
      const h3 = document.createElement('h3');
      h3.textContent = `${a.code} ${a.name}`;
      const list = document.createElement('div');
      list.className = 'stub__units';
      for (const id of a.units) {
        const u = data.unit(id);
        const b = document.createElement('button');
        b.type = 'button';
        b.className = 'stub__u';
        b.dataset.unit = id;
        b.tabIndex = -1;
        if (sc.units[id]?.active === false) b.classList.add('is-idle');
        if (state.selection?.type === 'unit' && state.selection.id === id) b.classList.add('is-sel');
        if (state.hover?.type === 'unit' && state.hover.id === id) b.classList.add('is-hover');
        if (highlight.has(id)) b.classList.add('is-hl');
        if (scale) {
          const c = scale.colorOf(scale.unitValue(id));
          if (c) { b.style.background = c; b.style.color = '#fff'; b.style.textShadow = '0 0 2px #000'; }
        }
        b.innerHTML = `${u.label}<small>${u.name ?? ''}</small>`;
        b.addEventListener('click', (e) => { e.stopPropagation(); setState({ selection: { type: 'unit', id } }); });
        b.addEventListener('pointerenter', () => setState({ hover: { type: 'unit', id } }));
        b.addEventListener('pointerleave', () => setState({ hover: null }));
        list.appendChild(b);
      }
      box.append(h3, list);
      inner.appendChild(box);
    }
    el.classList.toggle('stub--nolabels', !state.labels);
    placeInset();
  }
  function placeInset() {
    Object.assign(inset.style, { left: `${insets.left + 4}px`, right: `${insets.right + 4}px`, top: `${insets.top + 4}px`, bottom: `${insets.bottom + 4}px` });
  }
  el.addEventListener('click', () => setState({ selection: null }));
  for (const k of ['scenario', 'selection', 'hover', 'overlay', 'labels']) bus.on(`state:${k}`, render);
  bus.on('scene:highlight', (p) => { highlight = new Set(p?.units ?? []); render(); });
  bus.on('camera:focus', (p) => {
    log.push(p);
    if (!p || p.type === 'home') { el.scrollTo({ top: 0 }); return; }
    const target = p.type === 'unit' ? el.querySelector(`[data-unit="${CSS.escape(p.id)}"]`)
      : p.type === 'area' ? el.querySelector(`[data-area="${CSS.escape(p.id)}"]`)
        : p.type === 'stream' ? el.querySelector(`[data-unit="${CSS.escape(data.stream(p.id)?.source ?? data.stream(p.id)?.sink ?? '')}"]`) : null;
    if (target) { target.scrollIntoView({ block: 'center', inline: 'center' }); target.classList.add('flash'); setTimeout(() => target.classList.remove('flash'), 1700); }
  });
  render();
  const api = {
    focus: (sel) => bus.emit('camera:focus', sel),
    home: () => bus.emit('camera:focus', { type: 'home' }),
    getPose: () => ({ position: [0, 0, 0], target: [0, 0, 0] }),
    setPose: () => {},
    unitPosition: () => null,
    screenToUnit: () => null,
    resize: () => {},
    dispose: () => el.remove(),
    renderOnce: () => {},
    stats: () => ({ drawCalls: 0, triangles: 0, fps: 0 }),
    setInsets: (i) => { insets = { ...insets, ...i }; placeInset(); },
    pipeLegend: () => [
      { label: 'Process liquid', color: '#2f8fc4' },
      { label: 'Vapour / gas', color: '#e0a13a' },
      { label: 'Solids (conveyed)', color: '#7d6238' },
      { label: 'Utility water and steam', color: '#6f7b85', dashed: true },
    ],
    get insets() { return insets; },
    get focusLog() { return log; },
  };
  window.__twinScene = api;
  return api;
}
