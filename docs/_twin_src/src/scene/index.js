// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// The 3D scene of the digital twin (README section 4).
//
//   const scene = await createScene(container, ctx);
//
// Modules:
//   plotplan.js     hand-tuned part of the plot plan (blocks, rows)
//   layout.js       plot plan generator (pure)
//   routing.js      orthogonal pipe router (pure)
//   plant.js        equipment instances (equipment library), scenario updates
//   pipes.js        pipe meshes, flow shader, pipe picking
//   appearance.js   data -> pipe radius / colour / speed, unit tints (overlays)
//   environment.js  ground, pads, roads, rack steel, sky, lights, trucks
//   labels.js       DOM labels with decluttering, tooltip
//   camera.js       orbit controls, fly-to, insets
//   picking.js      ray picking and pointer gestures
//   theme.js        light / dark palettes, pipe legend
//
// The scene reacts to `state:*` and bus events by itself and writes only
// `selection` and `hover`. It renders on demand: a frame is drawn when the
// camera moves, something changes, or the flow animation is running (then at
// ~30 fps while the camera rests).
import * as THREE from 'three';
import { THEMES, pipeLegendFor } from './theme.js';
import { computeLayout, findOverlaps } from './layout.js';
import { routePipes, findPipeClashes } from './routing.js';
import { Plant } from './plant.js';
import { PipeSystem } from './pipes.js';
import { Environment } from './environment.js';
import { LabelLayer } from './labels.js';
import { CameraRig } from './camera.js';
import { Picker } from './picking.js';
import { makeAppearance } from './appearance.js';
import { OVERLAYS } from '../core/overlays.js';

/** Yield to the event loop without the 4 ms clamp of nested timeouts. */
const yieldNow = () => new Promise((resolve) => {
  const ch = new MessageChannel();
  ch.port1.onmessage = () => { ch.port1.close(); resolve(); };
  ch.port2.postMessage(0);
});

/**
 * @param {HTMLElement} container  element the scene fills (may be 0 x 0 for now)
 * @param {object} ctx             shared context of core/app.js
 * @returns {Promise<object>} the scene API (see the bottom of this function)
 */
export async function createScene(container, ctx) {
  const { bus, state, setState, data } = ctx;
  const resolvedTheme = ctx.resolvedTheme ?? (() => 'light');
  const t0 = performance.now();

  // ------------------------------------------------------------ renderer
  const canvas = document.createElement('canvas');
  canvas.className = 'tws-canvas';
  canvas.tabIndex = 0;
  canvas.setAttribute('role', 'application');
  canvas.setAttribute('aria-label', '3D view of the plant. Drag to orbit, scroll to zoom, arrow keys orbit, plus and minus zoom, F frames the selection, H shows the whole plant, Escape clears the selection.');
  let renderer;
  try {
    renderer = new THREE.WebGLRenderer({ canvas, antialias: true, powerPreference: 'high-performance', stencil: false });
    if (!renderer.getContext()) throw new Error('no context');
  } catch (err) {
    throw new Error('WebGL is not available in this browser or is disabled', { cause: err });
  }
  if (getComputedStyle(container).position === 'static') container.style.position = 'relative';
  container.appendChild(canvas);
  renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));       // crisp, but never more than 2x
  renderer.outputColorSpace = THREE.SRGBColorSpace;
  renderer.toneMapping = THREE.NeutralToneMapping;                         // keeps the overlay colours true to the legend
  renderer.shadowMap.enabled = true;
  renderer.shadowMap.type = THREE.PCFShadowMap;
  renderer.shadowMap.autoUpdate = false;                                   // static site: refresh on demand only
  renderer.info.autoReset = false;

  const scene = new THREE.Scene();
  let themeName = resolvedTheme() === 'dark' ? 'dark' : 'light';
  let palette = THEMES[themeName];
  let disposed = false, contextLost = false;
  let dirty = true, labelsDirty = true;
  const invalidate = () => { dirty = true; };
  const invalidateAll = () => { dirty = true; labelsDirty = true; };

  const rig = new CameraRig(canvas, { onChange: invalidateAll, reducedMotion: () => !!state.reducedMotion });
  const env = new Environment(renderer, scene);
  const labels = new LabelLayer(container);
  labels.setTheme(themeName);
  const pipes = new PipeSystem();
  const plant = new Plant(data, { theme: themeName, detail: 'high' });
  scene.add(plant.group, pipes.group);

  const message = document.createElement('div');
  message.className = 'tws-msg';
  message.setAttribute('role', 'status');
  container.appendChild(message);

  // ------------------------------------------------------------- build
  // The build is time-sliced (the browser stays responsive); until the first
  // frame the viewport shows the sky colour of the theme and a status line.
  const busy = (on) => {
    message.classList.toggle('tws-busy', on);
    message.style.display = on ? 'grid' : 'none';
    message.style.background = on ? `#${palette.fog.toString(16).padStart(6, '0')}` : '';
    message.style.color = on ? (themeName === 'dark' ? '#c9d4de' : '#33424f') : '';
    if (on) message.textContent = 'Building the plant…';
  };
  busy(true);
  // let the status line paint before the work starts (the timeout covers a hidden tab, where no frame comes)
  await new Promise((resolve) => { requestAnimationFrame(() => resolve()); setTimeout(resolve, 80); });
  if (disposed) return null;
  const buildStats = {};
  let t = performance.now();
  const sizes = await plant.measureEnvelopes(yieldNow);
  buildStats.measureMs = performance.now() - t;
  if (disposed) return null;
  const layout = computeLayout(data, sizes);
  plant.setLayout(layout);
  plant.palette = palette;
  env.palette = palette;
  env.build(layout);
  env.setTheme(palette);
  pipes.setTheme(palette);
  rig.setSite(layout.site, layout.bounds);
  t = performance.now();
  await plant.build(state.scenario, yieldNow);
  buildStats.equipmentMs = performance.now() - t;
  if (disposed) return null;

  // Streams that are a gas wherever they flow: their boundary ends are vents
  // or air intakes rather than rack tie-ins (must not depend on the scenario).
  const gas = new Set();
  const solids = new Set();
  for (const s of data.streams) {
    let flows = 0, g = 0, sol = 0;
    for (const sc of data.scenarioIds) {
      const st = data.streamState(s.id, sc);
      if (!(st?.F_mass > 0)) continue;
      flows += 1; if (st.phase === 'g') g += 1; if (st.phase === 's') sol += 1;
    }
    if (flows && g === flows) gas.add(s.id);
    if (flows && sol === flows) solids.add(s.id);
  }

  const highlight = { active: false, units: new Set(), streams: new Set() };
  let appearance = null;
  let routes = new Map();

  function reroute() {
    const channelUse = new Map();
    routes = routePipes({ units: data.units, streams: data.streams, layout, geo: plant.geo(), gas, channelUse });
    pipes.setRoutes(routes);
    env.setSteel(channelUse);
    const trucks = [];
    for (const r of routes.values()) if (r.terminal?.truck) trucks.push({ ...r.terminal.truck, solid: solids.has(r.id) });
    env.setTrucks(trucks);
  }

  function restyle() {
    appearance = makeAppearance({ data, scenario: state.scenario, overlay: state.overlay, palette, highlight });
    plant.setTints(appearance.scale ? appearance.tintOf : null);
    pipes.rebuild(appearance.styleOf);
    invalidate();
  }

  function refreshLabels() {
    labels.set('unit', [...plant.entries.values()].map((e) => ({
      id: e.id, text: e.unit.label ?? e.id, sub: e.unit.name ?? '', pos: e.anchor,
      size: Math.max(e.geo.w, e.geo.d, e.geo.h * 0.7),
    })));
    labels.set('area', data.areas.filter((a) => layout.areaRects.has(a.id)).map((a) => {
      const r = layout.areaRects.get(a.id);
      let h = 0;
      for (const id of a.units) { const e = plant.entries.get(id); if (e) h = Math.max(h, e.geo.h); }
      return { id: a.id, text: a.code ?? '', sub: a.name, size: Math.hypot(r.x1 - r.x0, r.z1 - r.z0),
        pos: new THREE.Vector3((r.x0 + r.x1) / 2, Math.min(h, 22) + 3, (r.z0 + r.z1) / 2) };
    }));
    const flags = [];
    for (const r of routes.values()) {
      if (!r.terminal) continue;
      const s = data.stream(r.id);
      const at = r.terminal.at;
      flags.push({ id: r.id, text: s?.label || s?.name || r.id, sub: '', size: 3,
        pos: new THREE.Vector3(at[0], at[1] + (r.terminal.type === 'truck' ? 2.6 : 0.9), at[2]) });
    }
    labels.set('stream', flags);
    refreshPins();
  }

  function refreshPins() {
    const pins = new Set();
    const tags = [];
    for (const target of [state.selection, state.hover]) {
      if (!target) continue;
      if (target.type === 'stream' && routes.has(target.id)) {
        if (routes.get(target.id).terminal) pins.add(`stream:${target.id}`);
        else if (!tags.some((x) => x.id === target.id)) {
          const s = data.stream(target.id);
          const pos = pipes.midpoint(target.id);
          if (pos) tags.push({ id: target.id, text: s?.label || target.id, sub: s?.name && s.name !== s.label ? s.name : '', size: 3, pos });
        }
      } else pins.add(`${target.type}:${target.id}`);
    }
    labels.set('tag', tags);
    for (const x of tags) pins.add(`tag:${x.id}`);
    if (highlight.active) for (const id of highlight.units) pins.add(`unit:${id}`);
    labels.setPinned(pins);
    labelsDirty = true; dirty = true;
  }

  // ------------------------------------------------- selection and hover
  function applySelection() {
    const sel = state.selection;
    plant.setFlag('selected', sel?.type === 'unit' ? sel.id : null);
    pipes.setHalo('select', sel?.type === 'stream' ? sel.id : null);
    applyCutaway();
    refreshPins();
  }

  function applyHover() {
    const h = state.hover;
    plant.setFlag('hover', h?.type === 'unit' ? h.id : null);
    pipes.setHalo('hover', h?.type === 'stream' && !(state.selection?.type === 'stream' && state.selection.id === h.id) ? h.id : null);
    refreshPins();
  }

  function applyCutaway() {
    const id = state.cutaway && state.selection?.type === 'unit' ? state.selection.id : null;
    if (plant.setCutaway(id)) { env.shadowDirty = true; invalidate(); }
  }

  function applyHighlight(payload) {
    highlight.units = new Set((payload?.units ?? []).filter((id) => plant.entries.has(id)));
    highlight.streams = new Set((payload?.streams ?? []).filter((id) => routes.has(id)));
    highlight.active = highlight.units.size + highlight.streams.size > 0;
    plant.setHighlight(highlight.active ? highlight.units : null, highlight.active);
    restyle();
    refreshPins();
  }

  function tipFor(target) {
    if (!target) return null;
    if (target.type === 'unit') {
      const u = data.unit(target.id);
      return u ? { key: `u:${u.id}`, tag: u.label ?? u.id, name: u.name ?? '' } : null;
    }
    const s = data.stream(target.id);
    if (!s) return null;
    const from = s.source ? data.unit(s.source)?.label ?? s.source : 'battery limit';
    const to = s.sink ? data.unit(s.sink)?.label ?? s.sink : 'battery limit';
    return { key: `s:${s.id}`, tag: s.label || s.id, name: `${s.name && s.name !== s.label ? `${s.name} · ` : ''}${from} → ${to}` };
  }

  const picker = new Picker({
    canvas, camera: rig.camera, plant, pipes,
    onHover(target, x, y) {
      canvas.style.cursor = target ? 'pointer' : '';
      labels.showTip(tipFor(target), x, y);
      setState({ hover: target });
    },
    onSelect(target) { setState({ selection: target }); },
  });

  // ------------------------------------------------------------- camera
  let atHome = true;
  const userMoved = () => { atHome = false; };
  rig.controls.addEventListener('start', userMoved);

  function boxOf(target) {
    if (!target) return null;
    if (target.type === 'unit') {
      const e = plant.entries.get(target.id);
      if (!e) return null;
      const pad = 1 + 0.06 * Math.max(e.geo.w, e.geo.d, e.geo.h);
      return e.box.clone().expandByVector(new THREE.Vector3(pad, pad * 0.3, pad));
    }
    if (target.type === 'stream') {
      const b = pipes.bounds(target.id);
      return b ? b.expandByScalar(4) : null;
    }
    if (target.type === 'area') {
      // what stands there in this scenario (the slots of the plot plan are sized for the largest scenario)
      const area = data.areas.find((a) => a.id === target.id);
      const box = new THREE.Box3();
      for (const id of area?.units ?? []) { const e = plant.entries.get(id); if (e) box.union(e.box); }
      if (box.isEmpty()) return null;
      box.min.y = 0;
      return box.expandByVector(new THREE.Vector3(3, 0, 3));
    }
    return null;
  }

  function focus(target, { duration } = {}) {
    if (target?.type === 'home') return home({ duration });
    if (target?.type === 'pose') return setPose(target.pose, { duration });
    const box = boxOf(target);
    if (!box) return false;
    atHome = false;
    const opts = { duration };
    // Low equipment (pumps, tees, exchangers on the pump strip) stands next to
    // a pipe way: look down steeply, so the pipes overhead do not hide it.
    // (from 13 m at 18 degrees off the vertical the sight line clears the top of the rack next to it)
    if (target.type === 'unit' && plant.entries.get(target.id).geo.h < 4.5) { opts.polar = 0.32; opts.minDistance = 13; }
    rig.frameBox(box, opts);
    return true;
  }
  function home({ duration } = {}) { rig.home({ duration }); atHome = true; return true; }
  function setPose(pose, opts) { atHome = false; rig.setPose(pose, opts); return true; }

  // ---------------------------------------------------------- rendering
  let width = 0, height = 0, sized = false;
  function resize() {
    const w = container.clientWidth, h = container.clientHeight;
    if (w === width && h === height) return;
    width = w; height = h;
    if (w < 2 || h < 2) return;
    renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    renderer.setSize(w, h, false);
    rig.resize(w, h);
    if (!sized || atHome) rig.home({ duration: 0 });         // first real size, or nobody moved the camera yet
    sized = true;
    invalidateAll();
  }

  let time = 0, last = performance.now(), lastRender = 0, fps = 0, frameMs = 0, raf = 0;
  const lastInfo = { drawCalls: 0, triangles: 0 };
  const flowRunning = () => !!state.flowAnimation && !state.reducedMotion && !document.hidden && (pipes.hasFlow || plant.animated.length > 0);

  function render(now) {
    env.update(rig.camera, rig.controls.target);
    pipes.update(time, rig.camera, height);
    if (env.shadowDirty) { renderer.shadowMap.needsUpdate = true; env.shadowDirty = false; }
    renderer.info.reset();
    const r0 = performance.now();
    renderer.render(scene, rig.camera);
    frameMs += (performance.now() - r0 - frameMs) * 0.2;
    lastInfo.drawCalls = renderer.info.render.calls;
    lastInfo.triangles = renderer.info.render.triangles;
    if (labelsDirty) { labels.update(rig.camera, width, height); labelsDirty = false; }
    if (lastRender) { const f = 1000 / Math.max(1, now - lastRender); fps += (f - fps) * (fps ? 0.1 : 1); }
    lastRender = now;
    dirty = false;
  }

  function frame(now) {
    raf = requestAnimationFrame(frame);
    const real = Math.max(0, (now - last) / 1000);
    const dt = Math.min(0.1, real);
    last = now;
    // the camera eases in real time, so a fly-to takes as long on a slow machine as on a fast one
    const moving = rig.update(Math.min(0.4, real));
    const animating = flowRunning();
    if (animating) { time += dt; plant.update(dt, time, true); }
    if (moving) labelsDirty = true;
    if (!sized || contextLost) return;
    if (!(dirty || moving || animating)) { lastRender = 0; return; }
    // only the flow animation is running: half rate is plenty and halves the GPU load
    if (animating && !moving && !dirty && now - lastRender < 30) return;
    render(now);
  }

  function renderOnce() {
    resize();
    if (!sized || contextLost) return;
    rig.update(0);
    labelsDirty = true;
    render(performance.now());
  }

  // ------------------------------------------------------- state wiring
  const off = [];
  const on = (type, fn) => off.push(bus.on(type, fn));

  let switching = Promise.resolve();
  on('state:scenario', () => {
    // serialise switches; each one rebuilds only the units whose design changed
    switching = switching.then(async () => {
      if (disposed || plant.scenario === state.scenario) return;
      await plant.build(state.scenario);
      if (disposed) return;
      reroute();
      restyle();
      refreshLabels();
      applySelection();
      env.shadowDirty = true;
      invalidateAll();
    }).catch((err) => console.error('[scene] scenario switch failed', err));
  });
  on('state:overlay', () => restyle());
  on('state:selection', () => applySelection());
  on('state:hover', () => applyHover());
  on('state:cutaway', () => applyCutaway());
  on('state:labels', () => { labels.setEnabled(state.labels); labelsDirty = true; invalidate(); });
  on('state:flowAnimation', invalidate);
  on('state:reducedMotion', invalidate);
  on('scene:highlight', (payload) => applyHighlight(payload));
  on('camera:focus', (p) => { if (p) focus(p, { duration: p.duration }); });
  on('fermentor:frame', (frame) => { if (plant.setFermentorFrame(frame ?? null)) invalidate(); });

  function applyTheme() {
    const name = resolvedTheme() === 'dark' ? 'dark' : 'light';
    if (name === themeName || disposed) return;
    themeName = name;
    palette = THEMES[name];
    env.setTheme(palette);
    plant.setTheme(name, palette);
    pipes.setTheme(palette);
    labels.setTheme(name);
    restyle();
    invalidateAll();
  }
  // the UI may set <html data-theme> in its own handler of the same event: look after all handlers ran
  on('state:theme', () => queueMicrotask(applyTheme));
  const themeObserver = new MutationObserver(applyTheme);
  themeObserver.observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });
  const media = typeof matchMedia === 'function' ? matchMedia('(prefers-color-scheme: dark)') : null;
  media?.addEventListener?.('change', applyTheme);

  // ----------------------------------------------------------- keyboard
  function onKey(e) {
    if (e.altKey || e.ctrlKey || e.metaKey) return;
    const step = e.shiftKey ? 0.04 : 0.14;
    let handled = true;
    switch (e.key) {
      case 'ArrowLeft': rig.orbit(-step, 0); userMoved(); break;
      case 'ArrowRight': rig.orbit(step, 0); userMoved(); break;
      case 'ArrowUp': rig.orbit(0, -step * 0.6); userMoved(); break;
      case 'ArrowDown': rig.orbit(0, step * 0.6); userMoved(); break;
      case '+': case '=': rig.dolly(0.85); userMoved(); break;
      case '-': case '_': rig.dolly(1 / 0.85); userMoved(); break;
      case 'f': case 'F': if (state.selection) focus(state.selection); else home(); break;
      case 'h': case 'H': home(); break;
      case 'Escape': if (state.selection) setState({ selection: null }); else handled = false; break;
      default: handled = false;
    }
    if (handled) { e.preventDefault(); e.stopPropagation(); }
  }
  canvas.addEventListener('keydown', onKey);

  // --------------------------------------------------------- robustness
  const onLost = (e) => {
    e.preventDefault();
    contextLost = true;
    message.textContent = 'The 3D view lost its graphics context. It will come back by itself; if it does not, reload the page.';
    message.style.display = 'grid';
  };
  const onRestored = () => {
    contextLost = false;
    message.style.display = 'none';
    env.shadowDirty = true;
    env.buildEnvMap();
    invalidateAll();
  };
  canvas.addEventListener('webglcontextlost', onLost);
  canvas.addEventListener('webglcontextrestored', onRestored);
  const resizeObserver = new ResizeObserver(() => { resize(); if (sized && !contextLost) { rig.update(0); labelsDirty = true; render(performance.now()); } });
  resizeObserver.observe(container);
  const onVisibility = () => invalidate();
  document.addEventListener('visibilitychange', onVisibility);

  // ---------------------------------------------------------- first frame
  reroute();
  labels.setEnabled(state.labels);
  restyle();
  refreshLabels();
  applySelection();
  applyHover();
  resize();
  buildStats.totalMs = performance.now() - t0;
  busy(false);
  raf = requestAnimationFrame(frame);

  // ------------------------------------------------------------ test hooks
  const _v = new THREE.Vector3();
  function toClient(world) {
    rig.camera.updateMatrixWorld();
    _v.copy(world).project(rig.camera);
    const rect = canvas.getBoundingClientRect();
    return { x: rect.left + (_v.x * 0.5 + 0.5) * rect.width, y: rect.top + (-_v.y * 0.5 + 0.5) * rect.height,
      inView: _v.z > -1 && _v.z < 1 && Math.abs(_v.x) <= 1 && Math.abs(_v.y) <= 1 };
  }
  /** First of the sample points at which a pick really returns the target. */
  function screenPosition(type, id, samples) {
    let first = null;
    for (const p of samples) {
      const c = toClient(p);
      first ??= c;
      if (!c.inView) continue;
      // the same tolerance as a mouse click, and one pixel around it for the rounding of a real pointer
      const ok = [[0, 0], [1, 0], [-1, 0], [0, 1], [0, -1]].every(([dx, dy]) => {
        const hit = picker.pick(c.x + dx, c.y + dy, 5);
        return hit && hit.type === type && hit.id === id;
      });
      if (ok) return { x: Math.round(c.x), y: Math.round(c.y), visible: true };
    }
    return first ? { x: first.x, y: first.y, visible: false } : null;
  }

  const api = {
    // ---- README section 4
    focus, home,
    getPose: () => rig.getPose(),
    setPose,
    /** World position of a unit's label anchor (a clone), or null. */
    unitPosition: (id) => plant.entries.get(id)?.anchor.clone() ?? null,
    /** Unit id under a client coordinate, or null. */
    screenToUnit(x, y) { const hit = picker.pick(x, y); return hit?.type === 'unit' ? hit.id : null; },
    resize, renderOnce,
    /** {drawCalls, triangles, fps} of the last frame, plus GPU memory counters and build timings. */
    stats: () => ({
      drawCalls: lastInfo.drawCalls, triangles: lastInfo.triangles, fps: Math.round(fps * 10) / 10, frameMs: Math.round(frameMs * 100) / 100,
      geometries: renderer.info.memory.geometries, textures: renderer.info.memory.textures, programs: renderer.info.programs?.length ?? 0,
      units: plant.entries.size, pipes: routes.size, build: { ...buildStats }, issues: plant.issues.length,
    }),
    dispose,
    // ---- additions
    /**
     * Pixels of the container covered by UI panels on each side. Focused
     * objects and the orbit centre are then centred in the uncovered part.
     */
    setInsets(insets) {
      rig.setInsets(insets);
      if (atHome && sized) rig.home({ duration: 0 });
      invalidateAll();
    },
    /** Legend of the default pipe colours (overlay "none"): [{key, label, color, description}]. */
    pipeLegend: () => pipeLegendFor(themeName),
    /** {type: 'unit'|'stream', id} under a client coordinate, or null. */
    pick(x, y) { const hit = picker.pick(x, y); return hit ? { type: hit.type, id: hit.id } : null; },
    /** Client coordinates at which a click selects the unit: {x, y, visible}. */
    unitScreenPosition(id) {
      const e = plant.entries.get(id);
      if (!e) return null;
      const c = e.box.getCenter(new THREE.Vector3()), s = e.box.getSize(new THREE.Vector3());
      const samples = [c];
      for (const fy of [0.5, 0.25, 0.75, 0.1, 0.92]) {
        for (const [fx, fz] of [[0, 0], [0.3, 0], [-0.3, 0], [0, 0.3], [0, -0.3], [0.42, 0.42], [-0.42, 0.42], [0.42, -0.42], [-0.42, -0.42]]) {
          samples.push(new THREE.Vector3(c.x + fx * s.x, e.box.min.y + fy * s.y, c.z + fz * s.z));
        }
      }
      return screenPosition('unit', id, samples);
    },
    /** Client coordinates at which a click selects the stream: {x, y, visible}. */
    streamScreenPosition(id) {
      const r = routes.get(id);
      if (!r) return null;
      const samples = [pipes.midpoint(id)];
      for (let i = 0; i + 1 < r.points.length; i++) {
        const a = r.points[i], b = r.points[i + 1];
        for (const f of [0.5, 0.25, 0.75]) samples.push(new THREE.Vector3(a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f, a[2] + (b[2] - a[2]) * f));
      }
      return screenPosition('stream', id, samples);
    },
    /** Every unit with its place on the plot plan (world metres). */
    listUnits: () => [...plant.entries.values()].map((e) => ({
      id: e.id, kind: e.unit.kind, area: e.unit.area, active: e.active, block: e.lu.block, row: e.lu.row, aux: e.lu.aux,
      x: e.lu.x, z: e.lu.z, yaw: e.lu.yaw, w: e.geo.w, d: e.geo.d, h: e.geo.h, slot: { w: e.lu.w, d: e.lu.d },
      fallback: !!e.group.userData.fallback,
    })),
    /** Every pipe: {id, mode, terminal, length, start, end, sourcePort, sinkPort} (world metres). */
    listStreams: () => [...routes.values()].map((r) => {
      const s = data.stream(r.id);
      const src = s.source && plant.entries.get(s.source), dst = s.sink && plant.entries.get(s.sink);
      return {
        id: r.id, mode: r.mode, terminal: r.terminal?.type ?? null, length: r.length, bends: r.points.length - 2,
        start: r.points[0], end: r.points[r.points.length - 1],
        sourcePort: src ? src.geo.ports.outs[src.unit.outs.indexOf(r.id)]?.p ?? null : null,
        sinkPort: dst ? dst.geo.ports.ins[dst.unit.ins.indexOf(r.id)]?.p ?? null : null,
        flowing: pipes.styles.get(r.id)?.flowing ?? false, radius: pipes.styles.get(r.id)?.radius ?? 0,
      };
    }),
    /** Layout and routing self-checks (tests, development). */
    debug: {
      layout, plant, pipes, rig, renderer, scene, labels,
      overlaps: () => findOverlaps(layout),
      clashes: () => findPipeClashes(routes, plant.geo(), data.streams),
      issues: () => plant.issues.map((i) => ({ ...i })),
      whenIdle: () => switching,
      theme: () => themeName,
      ctx,                                           // lets a test drive the state on any build
      overlayIds: OVERLAYS.map((o) => o.id),
    },
  };

  function dispose() {
    if (disposed) return;
    disposed = true;
    cancelAnimationFrame(raf);
    for (const fn of off) fn();
    themeObserver.disconnect();
    media?.removeEventListener?.('change', applyTheme);
    resizeObserver.disconnect();
    document.removeEventListener('visibilitychange', onVisibility);
    canvas.removeEventListener('keydown', onKey);
    canvas.removeEventListener('webglcontextlost', onLost);
    canvas.removeEventListener('webglcontextrestored', onRestored);
    rig.controls.removeEventListener('start', userMoved);
    picker.dispose();
    rig.dispose();
    labels.dispose();
    pipes.dispose();
    plant.dispose();
    env.dispose();
    renderer.dispose();
    try { renderer.forceContextLoss(); } catch { /* already gone */ }
    message.remove();
    canvas.remove();
    if (typeof window !== 'undefined' && window.__twinScene === api) delete window.__twinScene;
  }

  if (typeof window !== 'undefined') window.__twinScene = api;
  return api;
}

export { pipeLegendFor } from './theme.js';
