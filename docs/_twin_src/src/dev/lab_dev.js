// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Dev harness of the fermentation lab: a stub shell (registerWorkspace, toast,
// openDialog), a stand-in for the 3D fermentor that draws the last
// `fermentor:frame`, a log of every bus event, and scenario / theme / panel
// width switches.
//
//   node build.mjs --entry src/dev/lab_dev.js --out /tmp/lab.html
//
// URL hash (joined by "&"): scenario=B  theme=dark|light  width=420|360|760
//   tab=controls|charts|pathway|plant|experiments   rm (reduced motion)
//   surface  DEV ONLY: inject a SYNTHETIC feeding_surface (lab_fake_surface.js)
//   nodialog  stub shell without openDialog (the Expand button must disappear)
//   no3d      the application without WebGL: ctx.scene = null, ui.has3D false, ui.refuse3D()
// Automation: window.__labDev = {ctx, ui, lab, log, frames, toasts}.
import '../ui/tokens.css';
import './lab_dev.css';
import ctx from '../core/app.js';
import { createLab } from '../lab/index.js';
import { setManualCopy } from '../ui/dom.js';
import { syntheticFeedingSurface } from './lab_fake_surface.js';

const hash = new URLSearchParams(location.hash.replace(/^#/, ''));
const el = (tag, attrs = {}, ...kids) => {
  const n = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) { if (k === 'text') n.textContent = v; else if (k.startsWith('on')) n.addEventListener(k.slice(2), v); else if (v !== null && v !== false) n.setAttribute(k, v === true ? '' : v); }
  n.append(...kids.filter((k) => k !== null && k !== undefined));
  return n;
};

const { bus, data } = ctx;
if (hash.has('surface')) data.raw.feeding_surface = syntheticFeedingSurface(data.raw);
const st = {};
if (hash.get('scenario') && data.scenarioIds.includes(hash.get('scenario'))) st.scenario = hash.get('scenario');
if (hash.has('rm')) st.reducedMotion = true;
ctx.setState(st);
const setTheme = (t) => { if (t === 'system') delete document.documentElement.dataset.theme; else document.documentElement.dataset.theme = t; ctx.setState({ theme: t }); };
setTheme(hash.get('theme') ?? 'light');

// ---- event log: every emit, frames coalesced
const log = [], frames = [], toasts = [];
const logEl = el('pre', { class: 'ld-log', 'aria-label': 'Bus events' });
const tank = { vessel: el('div', { class: 'ld-tank__vessel' }), fill: el('div', { class: 'ld-tank__fill' }), text: el('pre', { text: 'no frame (fermentor:frame null)' }) };
tank.vessel.append(tank.fill);
let frameRun = 0;
const emit = bus.emit.bind(bus);
bus.emit = (name, payload) => {
  if (name === 'fermentor:frame') {
    frames.push(payload);
    if (payload) frameRun += 1; else { log.push(`fermentor:frame × ${frameRun} then null`); frameRun = 0; }
    drawTank(payload);
  } else log.push(`${name} ${JSON.stringify(payload)?.slice(0, 160) ?? ''}`);
  logEl.textContent = [...log.slice(-40), frameRun ? `fermentor:frame × ${frameRun} (live)` : ''].join('\n');
  return emit(name, payload);
};
function drawTank(f) {
  tank.vessel.classList.toggle('is-spike', !!f?.spike);
  tank.fill.style.height = f ? `${Math.round(100 * f.volumeFraction)}%` : '0';
  tank.text.textContent = f ? Object.entries(f).map(([k, v]) => `${k}: ${typeof v === 'number' ? v.toFixed(3) : v}`).join('\n') : 'no frame (fermentor:frame null)';
}

// ---- stub shell
const toastRegion = el('div', { class: 'ld-toasts', 'aria-live': 'polite' });
const dialogLayer = el('div');
const ui = {
  registerWorkspace(def) { ui.workspace = def; return () => {}; },
  toast(message, kind = 'info') {
    toasts.push({ message, kind });
    const t = el('div', { class: `ld-toast ld-toast--${kind}`, role: 'status', text: message });
    toastRegion.append(t);
    setTimeout(() => t.remove(), 4000);
  },
  openDialog({ title, body, wide, onClose }) {
    const previous = document.activeElement;
    const close = el('button', { type: 'button', 'aria-label': 'Close dialog', text: '×' });
    const dlg = el('div', { class: `ld-dialog${wide ? ' ld-dialog--wide' : ''}`, role: 'dialog', 'aria-modal': 'true', 'aria-label': title, tabindex: '-1' },
      el('div', { class: 'ld-dialog__head' }, el('h2', { text: title }), close), el('div', { class: 'ld-dialog__body tw-dialog__body' }, body));
    const backdrop = el('div', { class: 'ld-backdrop' }, dlg);
    let closed = false;
    const api = { close() { if (closed) return; closed = true; backdrop.remove(); onClose?.(); previous?.focus?.(); } };
    close.addEventListener('click', api.close);
    dlg.addEventListener('keydown', (e) => { if (e.key === 'Escape') { e.stopPropagation(); api.close(); } });
    backdrop.addEventListener('mousedown', (e) => { if (e.target === backdrop) api.close(); });
    dialogLayer.append(backdrop);
    requestAnimationFrame(() => (dlg.querySelector('button, input, select, textarea, [tabindex="0"]') ?? dlg).focus());
    return api;
  },
};
if (hash.has('nodialog')) delete ui.openDialog;
// the shell's copy-by-hand dialog (src/ui registers its own; this is the stub's)
setManualCopy((text, title) => {
  const area = el('textarea', { class: 'ld-copyarea', readonly: true, rows: '12', 'aria-label': `${title}: select and copy` });
  area.value = text;
  if (ui.openDialog) ui.openDialog({ title, body: el('div', {}, el('p', { text: 'The browser did not allow writing to the clipboard. Select the text (Ctrl or ⌘ + A) and copy it.' }), area) });
  else ui.toast('The browser did not allow writing to the clipboard.', 'warn');
});
// no3d: the application without WebGL, as src/main.js leaves it (no scene; the shell refuses 3D-only actions)
const no3d = hash.has('no3d');
Object.defineProperty(ui, 'has3D', { get: () => !no3d, enumerable: true });
ui.refuse3D = () => {
  if (!no3d) return false;
  ui.toast('The 3D view is unavailable in this browser (WebGL is disabled or not supported).', 'warn');
  return true;
};
if (no3d) ctx.scene = null;
ctx.ui = ui;

const wsEl = el('div', { class: 'tw-ws', id: 'tw-ws-fermentation-lab' });
const panel = el('aside', { class: 'ld-panel' }, el('div', { class: 'ld-panel__head', text: 'Fermentation lab' }), el('div', { class: 'tw-panel__body' }, wsEl));
const select = (label, options, value, onchange) => el('label', {}, label, el('select', { onchange: (e) => onchange(e.target.value) },
  ...options.map(([v, t]) => el('option', { value: v, text: t, selected: v === value ? true : null }))));
let visible = true;
const hideBtn = el('button', { type: 'button', text: 'Hide workspace', onclick: () => {
  visible = !visible;
  wsEl.hidden = !visible;
  if (visible) lab.show(); else lab.hide();
  hideBtn.textContent = visible ? 'Hide workspace' : 'Show workspace';
} });
const setWidth = (w) => { panel.style.width = `${w}px`; };
setWidth(Number(hash.get('width')) || 420);
const top = el('div', { class: 'ld-top' },
  el('strong', { text: 'lab_dev' }),
  select('Scenario', data.scenarioIds.map((id) => [id, id]), ctx.state.scenario, (v) => ctx.setState({ scenario: v })),
  select('Theme', [['light', 'light'], ['dark', 'dark'], ['system', 'system']], hash.get('theme') ?? 'light', setTheme),
  el('span', { class: 'ld-wide-only' }, select('Panel', [['360', '360 px'], ['420', '420 px'], ['760', 'wide 760 px'], ['1100', '1100 px']], String(Number(hash.get('width')) || 420), (v) => setWidth(Number(v)))),
  hideBtn,
  el('label', {}, el('input', { type: 'checkbox', checked: hash.has('rm') ? true : null, onchange: (e) => ctx.setState({ reducedMotion: e.target.checked }) }), 'reduced motion'),
  hash.has('surface') ? el('b', { text: 'SYNTHETIC feeding_surface injected (dev only)' }) : el('span', { text: `feeding_surface: ${data.raw.feeding_surface ? 'present' : 'null'}` }));
const stage = el('section', { class: 'ld-stage' },
  no3d ? el('div', { class: 'ld-card' }, el('h2', { text: '3D view unavailable (no3d: ctx.scene is null, ui.has3D is false)' }))
    : el('div', { class: 'ld-card' }, el('h2', { text: 'Stand-in for the 3D fermentor (last fermentor:frame)' }), el('div', { class: 'ld-tank' }, tank.vessel, tank.text)),
  el('div', { class: 'ld-card' }, el('h2', { text: 'Bus events and state' }), logEl));
document.getElementById('app').append(el('div', { class: 'ld-root' }, top, el('div', { class: 'ld-main' }, panel, stage)), toastRegion, dialogLayer);
for (const key of ['selection', 'cutaway', 'scenario']) bus.on(`state:${key}`, () => {});

document.getElementById('twin-boot')?.remove();
const lab = createLab(wsEl, ctx);
lab.show();
if (hash.get('tab')) [...wsEl.querySelectorAll('[role="tab"]')].find((t) => t.textContent.toLowerCase().includes(hash.get('tab')))?.click();
window.__labDev = { ctx, ui, lab, log, frames, toasts };
