// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Dev harness of the distillation lab: a stub shell (registerWorkspace,
// toast, openDialog), a log of every bus event, scenario / theme / panel
// width switches.
//
//   node build.mjs --entry src/dev/dl_dev.js --out <scratch>/dl.html
//
// URL hash (joined by "&"): scenario=B  theme=dark|light  width=420|360|900
//   phone (full-width panel, no side log)  noscene (as without WebGL: ctx.scene = null)  tab=mt|azeo|phase|decanter|questions
//   col=D202  view=full|bottoms|top|log  rm (reduced motion)  hidden (mount hidden)
// Automation: window.__dlDev = {ctx, ui, log, toasts}.
import '../ui/styles.css';
import './dl_dev.css';
import ctx from '../core/app.js';
import { registerDistillationLab } from '../lab/distillation.js';
import { setManualCopy } from '../ui/dom.js';

const hash = new URLSearchParams(location.hash.replace(/^#/, ''));
const el = (tag, attrs = {}, ...kids) => {
  const n = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) { if (k === 'text') n.textContent = v; else if (k.startsWith('on')) n.addEventListener(k.slice(2), v); else if (v !== null && v !== false) n.setAttribute(k, v === true ? '' : v); }
  n.append(...kids.filter((k) => k !== null && k !== undefined));
  return n;
};
const { bus, data } = ctx;
const st = {};
if (hash.get('scenario') && data.scenarioIds.includes(hash.get('scenario'))) st.scenario = hash.get('scenario');
else st.scenario = data.raw.defaultScenario;
if (hash.has('rm')) st.reducedMotion = true;
if (hash.get('col')) st.selection = { type: 'unit', id: hash.get('col') };
ctx.setState(st);
const setTheme = (t) => { document.documentElement.dataset.theme = t; ctx.setState({ theme: t }); };
setTheme(hash.get('theme') ?? 'light');

const log = [], toasts = [];
const logEl = el('pre', { class: 'dd-log', 'aria-label': 'Bus events' });
const emit = bus.emit.bind(bus);
bus.emit = (name, payload) => {
  log.push(`${name} ${JSON.stringify(payload)?.slice(0, 160) ?? ''}`);
  logEl.textContent = log.slice(-40).join('\n');
  return emit(name, payload);
};
const toastBox = el('div', { class: 'dd-toasts', role: 'status' });
const ui = {
  workspaces: [],
  registerWorkspace(def) { this.workspaces.push(def); return () => {}; },
  toast(message, kind = 'info') { toasts.push({ message, kind }); const t = el('div', { class: `dd-toast dd-toast--${kind}`, text: message }); toastBox.append(t); setTimeout(() => t.remove(), 4000); },
  openDialog({ title, body }) {
    const close = () => bd.remove();
    const bd = el('div', { class: 'dd-backdrop' }, el('div', { class: 'dd-dialog', role: 'dialog', 'aria-label': title }, el('h2', { text: title }), body, el('button', { type: 'button', text: 'Close', onclick: close })));
    document.body.append(bd);
    return { close };
  },
};
ctx.ui = ui;
// a stand-in for the 3D scene (the lab only checks that one exists); #noscene = no WebGL
ctx.scene = hash.has('noscene') ? null : { stub: true };
ui.has3D = !!ctx.scene;
// the shell's copy-by-hand dialog, which copyText opens when the clipboard is blocked
setManualCopy((text, title) => { const area = el('textarea', { readonly: true, rows: 12, 'aria-label': title }); area.value = text; ui.openDialog({ title, body: area }); requestAnimationFrame(() => { area.focus(); area.select(); }); });
registerDistillationLab(ctx);
const ws = ui.workspaces.find((w) => w.id === 'distillation-lab');

const width = hash.has('phone') ? null : Number(hash.get('width') ?? 420);
if (hash.has('phone')) document.body.classList.add('dd-phone');
const wsEl = el('div', { class: 'tw-ws', role: 'tabpanel' });
const panel = el('section', { class: 'dd-panel', style: width ? `width:${width}px` : '' }, el('div', { class: 'dd-panel__head', text: ws.title }), wsEl);

const scenSel = el('select', { 'aria-label': 'Scenario', onchange: () => ctx.setState({ scenario: scenSel.value }) },
  ...data.scenarioIds.map((id) => el('option', { value: id, text: id })));
scenSel.value = ctx.state.scenario;
bus.on('state:scenario', ({ value }) => { scenSel.value = value; });
const themeSel = el('select', { 'aria-label': 'Theme', onchange: () => setTheme(themeSel.value) }, el('option', { value: 'light', text: 'light' }), el('option', { value: 'dark', text: 'dark' }));
themeSel.value = hash.get('theme') ?? 'light';
const widthSel = el('select', { 'aria-label': 'Panel width', onchange: () => { panel.style.width = `${widthSel.value}px`; } },
  ...['360', '420', '600', '760', '900', '1100'].map((w) => el('option', { value: w, text: `${w} px` })));
widthSel.value = String(width ?? 420);
let visible = !hash.has('hidden');
const visBtn = el('button', { type: 'button', text: visible ? 'Hide workspace' : 'Show workspace', onclick: () => { visible = !visible; toggle(); } });
const selSel = el('select', { 'aria-label': 'Select unit in "3D"', onchange: () => ctx.setState({ selection: selSel.value ? { type: 'unit', id: selSel.value } : null }) },
  el('option', { value: '', text: '(no selection)' }), ...data.units.filter((u) => ['distillation_column', 'decanter', 'molecular_sieve'].includes(u.kind)).map((u) => el('option', { value: u.id, text: u.id })));
const top = el('div', { class: 'dd-top' }, el('strong', { text: 'Distillation lab dev' }),
  el('label', {}, 'scenario ', scenSel), el('label', {}, 'theme ', themeSel), el('label', {}, 'panel ', widthSel), el('label', {}, '3D selection ', selSel), visBtn);
const side = el('div', { class: 'dd-side' }, el('div', { class: 'dd-card' }, el('h2', { text: 'Bus events' }), logEl));
document.body.append(top, el('div', { class: 'dd-main' }, panel, side), toastBox);

let mounted = false;
function toggle() {
  visBtn.textContent = visible ? 'Hide workspace' : 'Show workspace';
  wsEl.hidden = !visible;
  if (visible) { if (!mounted) { mounted = true; ws.mount(wsEl, ctx); } ws.onShow?.(); } else ws.onHide?.();
}
toggle();
// optional deep links for screenshots
requestAnimationFrame(() => {
  const tab = hash.get('tab');
  if (tab) document.getElementById(`dl-tab-${tab}`)?.click();
  const view = hash.get('view');
  if (view) [...document.querySelectorAll('.dl-seg__btn')].find((b) => b.textContent.toLowerCase().startsWith(view === 'bottoms' ? 'feed' : view === 'log' ? 'log' : view))?.click();
});
window.__dlDev = { ctx, ui, log, toasts };
