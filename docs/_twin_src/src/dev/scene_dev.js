// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Dev harness of the 3D scene: the scene alone in the full window, driven
// through the same context (state, bus) the UI shell uses, with a small
// debug bar instead of the shell.
//
//   node build.mjs --entry src/dev/scene_dev.js --out /tmp/scene.html
//
// URL hash (parameters joined by "&"), all optional:
//   #scenario=B&overlay=temperature&theme=dark&labels=0&flow=0&select=V406&cutaway=1&focus=V406&bar=0
//   zero=1 starts the scene in a 0 x 0 container and gives it its size one second after it is ready (robustness check)
// Automation: window.__twinScene (the scene API) and window.__twinCtx (the context).
import ctx from '../core/app.js';
import { OVERLAYS } from '../core/overlays.js';
import { createScene } from '../scene/index.js';

const { state, setState, data, bus } = ctx;
const params = Object.fromEntries(decodeURIComponent(location.hash.replace(/^#/, '')).split('&').filter(Boolean).map((p) => p.split('=')));

document.getElementById('twin-boot')?.remove();
const root = document.getElementById('app');
root.style.cssText = 'position:fixed;inset:0;font:13px/1.4 system-ui,sans-serif';
const view = document.createElement('div');
view.style.cssText = params.zero === '1' ? 'position:absolute;left:0;top:0;width:0;height:0;overflow:hidden' : 'position:absolute;inset:0';
root.appendChild(view);
const bar = document.createElement('div');
bar.style.cssText = 'position:absolute;z-index:10;left:8px;top:8px;right:8px;display:flex;gap:6px;flex-wrap:wrap;align-items:center;'
  + 'padding:6px 8px;border-radius:8px;background:rgba(20,26,32,.82);color:#e8eef3;pointer-events:auto';
if (params.bar === '0') bar.style.display = 'none';
root.appendChild(bar);
const readout = document.createElement('span');
readout.style.cssText = 'font:11px ui-monospace,monospace;margin-left:auto;white-space:nowrap';

function select(label, options, value, onChange) {
  const wrap = document.createElement('label');
  wrap.textContent = `${label} `;
  const el = document.createElement('select');
  for (const [v, text] of options) { const o = document.createElement('option'); o.value = v; o.textContent = text; el.appendChild(o); }
  el.value = value;
  el.addEventListener('change', () => onChange(el.value));
  wrap.appendChild(el);
  bar.appendChild(wrap);
  return el;
}
function button(label, onClick) {
  const el = document.createElement('button');
  el.type = 'button';
  el.textContent = label;
  el.addEventListener('click', onClick);
  bar.appendChild(el);
  return el;
}

if (params.scenario && data.scenarioIds.includes(params.scenario)) setState({ scenario: params.scenario });
if (params.overlay) setState({ overlay: params.overlay });
if (params.theme) setState({ theme: params.theme });
if (params.labels === '0') setState({ labels: false });
if (params.flow === '0') setState({ flowAnimation: false });
if (params.select) setState({ selection: { type: data.stream(params.select) && !data.unit(params.select) ? 'stream' : 'unit', id: params.select } });
if (params.cutaway === '1') setState({ cutaway: true });

window.__twinCtx = ctx;
(async () => {
try {
  const scene = await createScene(view, ctx);
  ctx.scene = scene;
  const selScenario = select('Scenario', data.scenarioIds.map((id) => [id, id]), state.scenario, (v) => setState({ scenario: v }));
  const selOverlay = select('Overlay', OVERLAYS.map((o) => [o.id, o.label]), state.overlay, (v) => setState({ overlay: v }));
  select('Theme', [['auto', 'auto'], ['light', 'light'], ['dark', 'dark']], state.theme, (v) => setState({ theme: v }));
  button('Labels', () => setState({ labels: !state.labels }));
  button('Flow', () => setState({ flowAnimation: !state.flowAnimation }));
  button('Cutaway', () => setState({ cutaway: !state.cutaway }));
  button('Home', () => scene.home());
  button('Focus sel.', () => state.selection && scene.focus(state.selection));
  let tour = 0;
  const stops = [{ type: 'area', id: data.areas[0].id }, { type: 'unit', id: 'V406' }, { type: 'unit', id: 'D202' }, { type: 'stream', id: 'fermentation_effluent' }, { type: 'home' }];
  button('Tour', () => {
    const stop = stops[tour++ % stops.length];
    bus.emit('camera:focus', stop);
    if (stop.type === 'unit') bus.emit('scene:highlight', { units: [stop.id], streams: [...data.unit(stop.id).ins, ...data.unit(stop.id).outs].filter(Boolean) });
    else bus.emit('scene:highlight', { units: [], streams: [] });
  });
  let inset = false;
  button('Insets', () => { inset = !inset; scene.setInsets(inset ? { left: 380, right: 320, top: 48 } : {}); });
  bar.appendChild(readout);
  bus.on('state:scenario', () => { selScenario.value = state.scenario; });
  bus.on('state:overlay', () => { selOverlay.value = state.overlay; });
  setInterval(() => {
    const s = scene.stats();
    const sel = state.selection ? `${state.selection.type}:${state.selection.id}` : '-';
    readout.textContent = `${s.fps} fps · ${s.drawCalls} calls · ${(s.triangles / 1000).toFixed(0)}k tris · geo ${s.geometries} tex ${s.textures} · sel ${sel}`;
  }, 500);
  if (params.focus) scene.focus({ type: data.unit(params.focus) ? 'unit' : data.area(params.focus) ? 'area' : 'stream', id: params.focus }, { duration: 0 });
  if (params.zero === '1') setTimeout(() => { view.style.cssText = 'position:absolute;inset:0'; }, 1000);
  window.__twinReady = true;
} catch (err) {
  console.error(err);
  view.textContent = `Scene failed: ${err.message}`;
  window.__twinReady = 'error';
}
})();
