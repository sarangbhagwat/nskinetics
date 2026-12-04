// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Dev harness of the equipment library: every real unit of the plant on a
// grid, with labels, orbit controls, theme / cutaway / detail toggles.
//
//   node build.mjs --entry src/dev/equipment_gallery.js --out /tmp/gallery.html
//
// URL hash (parameters joined by "&"):
//   #V406                 isolate one unit            #unit=V406 is the same
//   #unit=D202,V513,P311  a few units
//   #kind=pump            only units of one kind
//   #kinds=1              one representative unit per kind
//   #theme=dark  #cutaway=1  #detail=low  #scenario=B  #ports=1  #labels=0
//   #notes=1              list the drawing notes (userData.notes) of the units
//   #ghost=1              draw every unit as an idle (ghosted) one
//   #best=0               size inactive units from the selected scenario only
//                         (default: from the first scenario where they are active)
//   #animate=0  #shadows=0  #az=35&el=22&dist=1   (automation / screenshots)
//
// Automation: `window.__gallery` (see the bottom of this file). Contract
// checks: `__gallery.report()` (ports, bounds, cutaway, notes) and
// `__gallery.themeCheck()` (a unit repainted by setEquipmentTheme is drawn
// exactly like one built fresh in that theme; also the "Theme check" button).
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import plantData from '../../data/plant_data.json';
import {
  KINDS, CUTAWAY_KINDS, supportsCutaway, buildEquipment, measureEquipment, kindOf, tintEquipment, setGhost,
  setEquipmentTheme, disposeEquipment, bestUnitState,
} from '../equipment/index.js';

// ---------------------------------------------------------------- data
// plant_data.json (README section 1). A bare list of unit records
// [{id, cls, line, ins, outs, design}] is accepted too, for quick experiments.
function normalise(raw) {
  if (Array.isArray(raw)) {
    const seen = new Map();
    const units = raw.map((u) => {
      let id = u.id;
      if (seen.has(id)) { const n = seen.get(id) + 1; seen.set(id, n); id = `${id}_${n}`; } else seen.set(id, 1);
      return { ...u, id, label: u.id };
    });
    const states = {};
    for (const u of units) {
      states[u.id] = { active: Object.keys(u.design ?? {}).length > 0 || !/Distillation|MolecularSieve|Settler/.test(u.cls), design: u.design ?? {} };
    }
    return { units, scenarios: { probe: { id: 'probe', units: states } }, defaultScenario: 'probe' };
  }
  return raw;
}
const data = normalise(plantData);

function parseHash() {
  const out = {};
  const h = decodeURIComponent(location.hash.replace(/^#/, ''));
  for (const part of h.split('&').filter(Boolean)) {
    const [k, v] = part.split('=');
    if (v === undefined) out.unit = k; else out[k] = v;
  }
  return out;
}
const params = parseHash();

const state = {
  theme: params.theme === 'dark' ? 'dark' : 'light',
  detail: params.detail === 'low' ? 'low' : 'high',
  cutaway: params.cutaway === '1',
  scenario: params.scenario && data.scenarios[params.scenario] ? params.scenario : (data.defaultScenario ?? Object.keys(data.scenarios)[0]),
  ports: params.ports === '1',
  labels: params.labels !== '0',
  animate: params.animate !== '0',
  best: params.best !== '0',          // size bypassed units from a scenario where they run
  notes: params.notes === '1',        // list the drawing notes (userData.notes) of the units shown
  ghost: params.ghost === '1',        // draw every unit as the scene draws an idle one
};

// ---------------------------------------------------------------- page
document.getElementById('twin-boot')?.remove();
const root = document.getElementById('app');
root.style.cssText = 'position:fixed;inset:0;font:13px/1.4 system-ui,sans-serif';
const bar = document.createElement('div');
bar.style.cssText = 'position:absolute;z-index:2;left:8px;top:8px;display:flex;gap:6px;flex-wrap:wrap;align-items:center;'
  + 'padding:6px 8px;border-radius:8px;background:rgba(20,26,32,.82);color:#e8eef3';
const readout = document.createElement('span');
readout.style.cssText = 'font:12px ui-monospace,monospace;margin-left:6px';
root.appendChild(bar);

const notesPanel = document.createElement('div');
notesPanel.style.cssText = 'position:absolute;z-index:2;left:8px;bottom:8px;max-width:min(720px,70vw);max-height:45vh;overflow:auto;'
  + 'padding:8px 10px;border-radius:8px;background:rgba(20,26,32,.86);color:#e8eef3;font:12px/1.45 system-ui,sans-serif;display:none';
root.appendChild(notesPanel);

function button(label, onClick) {
  const el = document.createElement('button');
  el.textContent = label;
  el.style.cssText = 'font:inherit;padding:4px 10px;border-radius:6px;border:1px solid #5b6b78;background:#22303b;color:inherit;cursor:pointer';
  el.addEventListener('click', onClick);
  bar.appendChild(el);
  return el;
}

const renderer = new THREE.WebGLRenderer({ antialias: true, preserveDrawingBuffer: true });
renderer.setPixelRatio(Math.min(2, window.devicePixelRatio || 1));
renderer.shadowMap.enabled = params.shadows !== '0';
renderer.shadowMap.type = THREE.PCFShadowMap;
root.appendChild(renderer.domElement);
renderer.domElement.style.cssText = 'display:block;width:100%;height:100%';

const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(40, 1, 0.1, 5000);
const controls = new OrbitControls(camera, renderer.domElement);
controls.enableDamping = false;

const hemi = new THREE.HemisphereLight(0xffffff, 0x8a8f94, 1.15);
const sun = new THREE.DirectionalLight(0xffffff, 2.2);
sun.castShadow = true;
sun.shadow.mapSize.set(2048, 2048);
scene.add(hemi, sun, sun.target);
const ground = new THREE.Mesh(new THREE.PlaneGeometry(4000, 4000).rotateX(-Math.PI / 2),
  new THREE.MeshStandardMaterial({ roughness: 1 }));
ground.receiveShadow = true;
ground.position.y = -0.01;
scene.add(ground);
const grid = new THREE.GridHelper(600, 60, 0x888888, 0x888888);
grid.material.transparent = true; grid.material.opacity = 0.18;
grid.position.y = 0.002;
scene.add(grid);

function applyTheme() {
  const dark = state.theme === 'dark';
  scene.background = new THREE.Color(dark ? 0x12181e : 0xdfe6ec);
  ground.material.color.set(dark ? 0x232b33 : 0xc9cfd3);
  hemi.intensity = dark ? 0.85 : 1.15;
  hemi.groundColor.set(dark ? 0x3a424a : 0x8a8f94);
  sun.intensity = dark ? 1.7 : 2.2;
}

// ---------------------------------------------------------------- labels
function labelSprite(text, sub) {
  const c = document.createElement('canvas');
  const ctx = c.getContext('2d');
  const font = '600 44px system-ui, sans-serif';
  ctx.font = font;
  const w = Math.ceil(Math.max(ctx.measureText(text).width, sub ? ctx.measureText(sub).width * 0.6 : 0)) + 36;
  c.width = w; c.height = sub ? 104 : 68;
  ctx.font = font;
  ctx.fillStyle = 'rgba(18,24,30,.85)';
  ctx.beginPath(); ctx.roundRect(0, 0, c.width, c.height, 14); ctx.fill();
  ctx.fillStyle = '#fff'; ctx.textBaseline = 'top';
  ctx.fillText(text, 18, 10);
  if (sub) { ctx.font = '400 26px system-ui, sans-serif'; ctx.fillStyle = '#b9c7d2'; ctx.fillText(sub, 18, 64); }
  const tex = new THREE.CanvasTexture(c);
  tex.colorSpace = THREE.SRGBColorSpace;
  const sprite = new THREE.Sprite(new THREE.SpriteMaterial({ map: tex, depthTest: false, transparent: true }));
  sprite.userData.aspect = c.width / c.height;
  sprite.renderOrder = 10;
  return sprite;
}

// ---------------------------------------------------------------- content
const items = new Map();          // id -> {unit, group, label, portsGroup}
const holder = new THREE.Group();
scene.add(holder);

function unitStateOf(unit) {
  if (state.best && data.scenarios && !Array.isArray(plantData)) return bestUnitState(data, unit.id, state.scenario);
  return data.scenarios[state.scenario]?.units?.[unit.id];
}

function selectedUnits() {
  let units = data.units;
  if (params.unit) { const want = new Set(params.unit.split(',')); units = units.filter((u) => want.has(u.id) || want.has(u.label)); }
  if (params.kind) units = units.filter((u) => kindOf(u) === params.kind);
  if (params.kinds === '1') {
    const seen = new Set();
    units = units.filter((u) => { const k = kindOf(u); if (seen.has(k)) return false; seen.add(k); return true; });
  }
  return units;
}

function portMarkers(group) {
  const g = new THREE.Group();
  // ports by medium: a ball for a pipe connection, a cube for a solids chute, a ring for a gas opening
  const mk = (p, color) => {
    const len = 1.2;
    const arrow = new THREE.ArrowHelper(p.direction, p.position, len, color, 0.35, 0.2);
    g.add(arrow);
    const geo = p.medium === 'solids' ? new THREE.BoxGeometry(0.22, 0.22, 0.22)
      : p.medium === 'gas' ? new THREE.TorusGeometry(0.13, 0.035, 6, 14) : new THREE.SphereGeometry(0.09, 10, 8);
    const dot = new THREE.Mesh(geo, new THREE.MeshBasicMaterial({ color }));
    dot.position.copy(p.position);
    if (p.medium === 'gas') dot.quaternion.setFromUnitVectors(new THREE.Vector3(0, 0, 1), p.direction);
    g.add(dot);
  };
  for (const p of group.userData.ports.ins) mk(p, 0x1f8fff);
  for (const p of group.userData.ports.outs) mk(p, 0xff3b6b);
  return g;
}

const errors = [];
function rebuild() {
  for (const it of items.values()) { disposeEquipment(it.group); }
  holder.clear();
  items.clear();
  errors.length = 0;
  const units = selectedUnits();
  const built = [];
  for (const unit of units) {
    try {
      const group = buildEquipment(unit, unitStateOf(unit), { theme: state.theme, detail: state.detail });
      built.push({ unit, group });
    } catch (err) {
      errors.push({ id: unit.id, message: String(err?.stack ?? err) });
      console.error(unit.id, err);
    }
  }
  // shelf packing: sorted by kind, rows up to ~170 m wide
  built.sort((a, b) => KINDS.indexOf(a.group.userData.kind) - KINDS.indexOf(b.group.userData.kind));
  const rowWidth = built.length > 30 ? 170 : 90;
  let x = 0, z = 0, rowDepth = 0;
  const gap = 5;
  for (const it of built) {
    const { w, d } = it.group.userData.footprint;
    if (x > 0 && x + w > rowWidth) { x = 0; z += rowDepth + gap + 3; rowDepth = 0; }
    it.group.position.set(x + w / 2, 0, z + d / 2);
    x += w + gap; rowDepth = Math.max(rowDepth, d);
    holder.add(it.group);
    const st = unitStateOf(it.unit);
    const label = labelSprite(it.unit.label ?? it.unit.id, `${it.group.userData.kind}${st && st.active === false ? ' (inactive)' : ''}`);
    label.position.copy(it.group.userData.labelAnchor).add(it.group.position);
    label.visible = state.labels;
    holder.add(label);
    const pg = portMarkers(it.group);
    pg.position.copy(it.group.position);
    pg.visible = state.ports;
    holder.add(pg);
    if (state.cutaway) it.group.userData.setCutaway(true);
    if (state.ghost) setGhost(it.group, true);
    // named anchors (e.g. the fermentor's lab-batch tank): a small tag at the published point
    const tags = [];
    for (const [name, p] of Object.entries(it.group.userData.anchors ?? {})) {
      const tag = labelSprite(name === 'labBatch' ? 'lab batch' : name);
      tag.position.copy(p).add(it.group.position);
      tag.visible = state.labels;
      tag.userData.small = true;
      holder.add(tag);
      tags.push(tag);
    }
    items.set(it.unit.id, { unit: it.unit, group: it.group, label, portsGroup: pg, tags });
  }
  showNotes();
  frame();
}

function showNotes() {
  notesPanel.style.display = state.notes ? 'block' : 'none';
  if (!state.notes) return;
  notesPanel.textContent = '';
  const list = [...items.values()].slice(0, 12);
  for (const it of list) {
    const h = document.createElement('div');
    h.style.cssText = 'font-weight:600;margin-top:4px';
    h.textContent = `${it.unit.label ?? it.unit.id} (${it.group.userData.kind}) - drawing notes`;
    notesPanel.appendChild(h);
    const ul = document.createElement('ul');
    ul.style.cssText = 'margin:2px 0 2px 16px;padding:0';
    for (const n of it.group.userData.notes) { const li = document.createElement('li'); li.textContent = n; ul.appendChild(li); }
    notesPanel.appendChild(ul);
  }
  if (items.size > list.length) { const more = document.createElement('div'); more.textContent = `... and ${items.size - list.length} more units (select fewer with #unit= or #kind=)`; notesPanel.appendChild(more); }
}

function boundsOf(ids) {
  const box = new THREE.Box3();
  for (const [id, it] of items) {
    if (ids && !ids.includes(id)) continue;
    const { w, d } = it.group.userData.footprint;
    const p = it.group.position;
    box.expandByPoint(new THREE.Vector3(p.x - w / 2, 0, p.z - d / 2));
    box.expandByPoint(new THREE.Vector3(p.x + w / 2, it.group.userData.height, p.z + d / 2));
  }
  return box;
}

/** Frame units from azimuth/elevation (degrees); dist multiplies the fitted distance. */
function frame(ids, az = 35, el = 22, dist = 1) {
  const box = boundsOf(ids);
  if (box.isEmpty()) return;
  const c = box.getCenter(new THREE.Vector3());
  const size = box.getSize(new THREE.Vector3());
  const radius = 0.5 * Math.hypot(size.x, size.y, size.z);
  const fov = camera.fov * Math.PI / 180;
  const fit = radius / Math.sin(Math.min(fov, 2 * Math.atan(Math.tan(fov / 2) * camera.aspect)) / 2);
  const a = az * Math.PI / 180, e = el * Math.PI / 180;
  camera.position.set(c.x + fit * dist * Math.sin(a) * Math.cos(e), c.y + fit * dist * Math.sin(e), c.z + fit * dist * Math.cos(a) * Math.cos(e));
  camera.near = Math.max(0.05, fit * 0.01); camera.far = fit * 30 + 500;
  camera.updateProjectionMatrix();
  controls.target.copy(c);
  controls.update();
  // sun follows the framed content so shadows stay sharp
  const s = Math.max(20, radius * 1.4);
  sun.position.set(c.x + s * 0.7, c.y + s * 1.6, c.z + s * 0.9);
  sun.target.position.copy(c);
  const sc = sun.shadow.camera;
  sc.left = -s; sc.right = s; sc.top = s; sc.bottom = -s; sc.near = 0.5; sc.far = s * 5;
  sc.updateProjectionMatrix();
  sun.shadow.bias = -0.0005; sun.shadow.normalBias = 0.05;
}

function resize() {
  const w = root.clientWidth, h = root.clientHeight;
  renderer.setSize(w, h, false);
  camera.aspect = w / h;
  camera.updateProjectionMatrix();
}
window.addEventListener('resize', resize);

let last = performance.now(), simTime = 0, flowing = true;
function step(dt) {
  simTime += dt;
  for (const it of items.values()) it.group.userData.update?.(dt, simTime, flowing);
}
function render() {
  for (const it of items.values()) {
    // constant on-screen label size; in the full grid the labels are capped
    // in world size so the overview is not buried under them
    const d = camera.position.distanceTo(it.label.position);
    const s = Math.min(d * 0.028, items.size > 12 ? 2.4 : Infinity);
    it.label.scale.set(s * it.label.userData.aspect, s, 1);
    for (const tag of it.tags) {
      const st = Math.min(camera.position.distanceTo(tag.position) * 0.02, items.size > 12 ? 1.8 : Infinity);
      tag.scale.set(st * tag.userData.aspect, st, 1);
    }
  }
  renderer.render(scene, camera);
}
function loop(now) {
  const dt = Math.min(0.1, (now - last) / 1000);
  last = now;
  if (state.animate) step(dt);
  controls.update();
  render();
  const info = renderer.info.render;
  readout.textContent = `${items.size} units · ${info.calls} calls · ${(info.triangles / 1000).toFixed(0)}k tris`;
  requestAnimationFrame(loop);
}

// ---------------------------------------------------------------- toolbar
button('Theme', () => { api.setTheme(state.theme === 'dark' ? 'light' : 'dark'); });
button('Cutaway', () => { api.setCutaway(!state.cutaway); });
button('Detail', () => { state.detail = state.detail === 'high' ? 'low' : 'high'; rebuild(); });
button('Ports', () => { state.ports = !state.ports; for (const it of items.values()) it.portsGroup.visible = state.ports; });
button('Labels', () => { api.setLabels(!state.labels); });
button('Notes', () => { state.notes = !state.notes; showNotes(); });
button('Ghost', () => { api.ghostAll(!state.ghost); });
button('Animate', () => { state.animate = !state.animate; });
button('Theme check', () => {
  const r = api.themeCheck();
  console.log('theme check', r);
  readout.title = [...r.pixelMismatches, ...r.bufferMismatches].join('\n');
  window.alert(`Theme switch against a fresh build, ${r.units} units, ${r.comparisons} comparisons: ${r.ok ? 'identical' : `${r.pixelMismatches.length} pixel and ${r.bufferMismatches.length} buffer mismatches (see the console)`}`);
});
if (!Array.isArray(plantData) && Object.keys(data.scenarios).length > 1) {
  const sel = document.createElement('select');
  sel.style.cssText = 'font:inherit;padding:3px;border-radius:6px';
  for (const id of Object.keys(data.scenarios)) { const o = document.createElement('option'); o.value = id; o.textContent = `Scenario ${id}`; sel.appendChild(o); }
  sel.value = state.scenario;
  sel.addEventListener('change', () => { state.scenario = sel.value; rebuild(); });
  bar.appendChild(sel);
}
bar.appendChild(readout);

// ---------------------------------------------------------------- automation
const api = {
  ready: false,
  THREE, scene, camera, renderer, controls, state, data, items, errors, KINDS,
  ids: () => [...items.keys()],
  kindOf: (id) => items.get(id)?.group.userData.kind,
  rebuild,
  frame: (ids, az, el, dist) => { frame(typeof ids === 'string' ? [ids] : ids, az, el, dist); render(); },
  setTheme(theme) {
    state.theme = theme;
    applyTheme();
    for (const it of items.values()) setEquipmentTheme(it.group, theme);
    render();
  },
  setCutaway(on) {
    state.cutaway = !!on;
    for (const it of items.values()) it.group.userData.setCutaway(state.cutaway);
    render();
  },
  setLabels(on) { state.labels = !!on; for (const it of items.values()) { it.label.visible = state.labels; for (const t of it.tags) t.visible = state.labels; } render(); },
  setNotes(on) { state.notes = !!on; showNotes(); },
  ghostAll(on) { state.ghost = !!on; for (const it of items.values()) setGhost(it.group, state.ghost); render(); },
  CUTAWAY_KINDS, supportsCutaway, measureEquipment,
  setPorts(on) { state.ports = !!on; for (const it of items.values()) it.portsGroup.visible = state.ports; render(); },
  setAnimate(on) { state.animate = !!on; },
  setFlowing(on) { flowing = !!on; },
  tint: (id, color) => { tintEquipment(items.get(id).group, color); render(); },
  ghost: (id, on) => { setGhost(items.get(id).group, on); render(); },
  fermentorFrame: (frameData) => { for (const it of items.values()) it.group.userData.setFermentorFrame?.(frameData); render(); },
  step: (dt, n = 1) => { for (let i = 0; i < n; i++) step(dt); render(); },
  render,
  stats() {
    render();
    const i = renderer.info;
    return { drawCalls: i.render.calls, triangles: i.render.triangles, geometries: i.memory.geometries, programs: i.programs?.length ?? 0 };
  },
  /**
   * Theme contract: a unit repainted with `setEquipmentTheme` must be drawn
   * exactly like the same unit built fresh in that theme, so that a theme
   * change never needs a rebuild. For every unit of the current scenario, in
   * both directions (light -> dark, dark -> light) and with the cutaway
   * closed, opened before the switch and opened after it, this compares
   *   - the pixels of both, rendered alone to an off-screen target, and
   *   - their colour buffers, instance colours and material colours.
   * Returns {units, comparisons, pixelMismatches, bufferMismatches, switchMs}.
   */
  themeCheck({ ids, size = 256, cutaway = ['closed', 'before', 'after'], directions = [['light', 'dark'], ['dark', 'light']] } = {}) {
    const units = ids ? data.units.filter((u) => ids.includes(u.id)) : selectedUnits();
    const target = new THREE.WebGLRenderTarget(size, size, { depthBuffer: true });
    const probe = new THREE.Scene();
    probe.background = new THREE.Color(0x808890);
    const key = new THREE.DirectionalLight(0xffffff, 2.0);
    key.position.set(-0.5, 1, 0.7);
    probe.add(new THREE.HemisphereLight(0xffffff, 0x8a8f94, 1.0), key);
    const cam = new THREE.PerspectiveCamera(35, 1, 0.1, 4000);
    const shoot = (group) => {
      const { w, d } = group.userData.footprint, h = group.userData.height;
      const r = 0.5 * Math.hypot(w, d, h), dist = r / Math.sin((35 * Math.PI) / 360) * 1.02;
      const az = (35 * Math.PI) / 180, el = (22 * Math.PI) / 180;
      cam.position.set(Math.sin(az) * Math.cos(el) * dist, h / 2 + Math.sin(el) * dist, Math.cos(az) * Math.cos(el) * dist);
      cam.near = Math.max(0.05, dist - r * 1.2); cam.far = dist + r * 1.2;
      cam.lookAt(0, h / 2, 0); cam.updateProjectionMatrix();
      probe.add(group);
      renderer.setRenderTarget(target);
      renderer.render(probe, cam);
      const px = new Uint8Array(size * size * 4);
      renderer.readRenderTargetPixels(target, 0, 0, size, size, px);
      renderer.setRenderTarget(null);
      probe.remove(group);
      return px;
    };
    const buffers = (group) => {
      const out = [];
      group.traverse((o) => {
        if (!o.isMesh) return;
        const m = o.material;
        out.push([o.name || o.type, o.geometry.getAttribute('color')?.array, o.instanceColor?.array, `${m.color?.getHex()}/${m.opacity}/${m.transparent}/${o.visible}`]);
      });
      return out;
    };
    const sameBuffers = (a, b) => {
      if (a.length !== b.length) return `mesh count ${a.length} vs ${b.length}`;
      for (let i = 0; i < a.length; i++) {
        for (const k of [1, 2]) {
          const x = a[i][k], y = b[i][k];
          if (!x !== !y || (x && x.length !== y.length)) return `${a[i][0]}: ${k === 1 ? 'colour' : 'instance colour'} buffer shape`;
          if (x) for (let j = 0; j < x.length; j++) if (x[j] !== y[j]) return `${a[i][0]}: ${k === 1 ? 'colour' : 'instance colour'} differs by ${Math.abs(x[j] - y[j]).toExponential(1)}`;
        }
        if (a[i][3] !== b[i][3]) return `${a[i][0]}: material ${a[i][3]} vs ${b[i][3]}`;
      }
      return null;
    };
    const result = { scenario: state.scenario, detail: state.detail, units: units.length, comparisons: 0, themed: 0, pixelMismatches: [], bufferMismatches: [], switchMs: 0 };
    const t0 = performance.now();
    for (const unit of units) {
      const st = unitStateOf(unit);
      for (const [from, to] of directions) {
        for (const mode of cutaway) {
          const fresh = buildEquipment(unit, st, { theme: to, detail: state.detail });
          const sw = buildEquipment(unit, st, { theme: from, detail: state.detail });
          if (mode === 'closed' && from === directions[0][0]) {
            // the check only means something if the two themes do differ
            const a = shoot(sw), b = shoot(fresh);
            if (a.some((v, i) => v !== b[i])) result.themed++;
          }
          if (mode !== 'closed') fresh.userData.setCutaway(true);
          if (mode === 'before') sw.userData.setCutaway(true);
          const t = performance.now();
          setEquipmentTheme(sw, to);
          result.switchMs += performance.now() - t;
          if (mode === 'after') sw.userData.setCutaway(true);
          const bad = sameBuffers(buffers(sw), buffers(fresh));
          if (bad) result.bufferMismatches.push(`${unit.id} ${from}->${to} cutaway ${mode}: ${bad}`);
          const a = shoot(sw), b = shoot(fresh);
          let n = 0;
          for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) n++;
          if (n) result.pixelMismatches.push(`${unit.id} ${from}->${to} cutaway ${mode}: ${n} of ${a.length} bytes differ`);
          result.comparisons++;
          disposeEquipment(fresh); disposeEquipment(sw);
        }
      }
    }
    target.dispose();
    result.ms = Math.round(performance.now() - t0);
    result.switchMs = Math.round(result.switchMs * 10) / 10;
    result.ok = !result.pixelMismatches.length && !result.bufferMismatches.length;
    render();
    return result;
  },
  /** Time one live theme change of everything on show (ms), then switch back. */
  themeSwitchTime() {
    const other = state.theme === 'dark' ? 'light' : 'dark', here = state.theme;
    const t0 = performance.now();
    for (const it of items.values()) setEquipmentTheme(it.group, other);
    const t1 = performance.now();
    for (const it of items.values()) setEquipmentTheme(it.group, here);
    return { units: items.size, there: Math.round((t1 - t0) * 10) / 10, back: Math.round((performance.now() - t1) * 10) / 10 };
  },
  /**
   * Contract check of every built unit: ports (count, unit directions, on
   * the equipment, medium and shape), bounds and footprint, cutaway support
   * against CUTAWAY_KINDS, at least one drawing note.
   */
  report() {
    const rows = [];
    for (const [id, it] of items) {
      const ud = it.group.userData;
      const box = new THREE.Box3().setFromObject(it.group.getObjectByName('content'), true);   // precise: sectioned shells are rotated
      box.translate(it.group.position.clone().multiplyScalar(-1));
      const size = box.getSize(new THREE.Vector3());
      const finite = [box.min, box.max].every((v) => Number.isFinite(v.x + v.y + v.z));
      const portsOK = ud.ports.ins.length === it.unit.ins.length && ud.ports.outs.length === it.unit.outs.length;
      const all = [...ud.ports.ins, ...ud.ports.outs];
      const fallbackPorts = all.filter((p) => p.fallback).length;
      const badDir = all.filter((p) => Math.abs(p.direction.length() - 1) > 1e-3).length;
      // a port should sit on (or just outside) the equipment, never far away
      const grown = box.clone().expandByScalar(0.5);
      const strayPorts = all.filter((p) => !grown.containsPoint(p.position)).length;
      const portMeta = all.every((p) => ['fluid', 'solids', 'gas'].includes(p.medium) && ['nozzle', 'chute', 'opening'].includes(p.shape));
      // the envelope is that of the high-detail model: a low-detail one may sit a little inside it
      const tol = state.detail === 'low' ? 0.5 : 0.02;
      let tris = 0, calls = 0;
      it.group.traverse((o) => {
        if (!o.isMesh || !o.visible) return;
        let v = o.visible; for (let p = o.parent; p && v; p = p.parent) v = p.visible;
        if (!v) return;
        calls++;
        const g = o.geometry;
        const n = Math.min(g.drawRange.count, g.index ? g.index.count : g.getAttribute('position').count) / 3;
        tris += n * (o.isInstancedMesh ? o.count : 1);
      });
      rows.push({
        id, kind: ud.kind, w: ud.footprint.w, d: ud.footprint.d, h: ud.height,
        bw: size.x, bd: size.z, bh: box.max.y, minY: box.min.y,
        centred: Math.abs(box.min.x + box.max.x) < tol && Math.abs(box.min.z + box.max.z) < tol,
        sizeOK: Math.abs(size.x - ud.footprint.w) < tol && Math.abs(size.z - ud.footprint.d) < tol && Math.abs(box.max.y - ud.height) < tol,
        finite, portsOK, fallbackPorts, badDir, strayPorts, portMeta, tris: Math.round(tris), calls,
        cutawayListed: supportsCutaway(ud.kind) === ud.hasCutaway, notesOK: ud.notes.length > 0,
        solidsPorts: all.filter((p) => p.medium === 'solids').length, gasPorts: all.filter((p) => p.medium === 'gas').length,
        anchors: Object.keys(ud.anchors ?? {}), designActive: ud.designActive,
        nIn: it.unit.ins.length, nOut: it.unit.outs.length, hasCutaway: ud.hasCutaway, hasUpdate: typeof ud.update === 'function',
        info: ud.info, notes: ud.notes,
      });
    }
    return rows;
  },
};
window.__gallery = api;

applyTheme();
resize();
rebuild();
if (params.az || params.el || params.dist) frame(undefined, +(params.az ?? 35), +(params.el ?? 22), +(params.dist ?? 1));
requestAnimationFrame(loop);
api.ready = true;
