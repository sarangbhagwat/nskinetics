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
//   camera.js       orbit controls, fly-to, framing inside the free viewport
//   picking.js      ray picking and pointer gestures
//   outline.js      screen-space outline of selected / hovered / highlighted units
//   theme.js        light / dark palettes, pipe legend
//
// The scene reacts to `state:*` and bus events by itself and writes only
// `selection` and `hover`. It renders on demand: a frame is drawn when the
// camera moves, something changes, or the flow animation is running (then at
// ~30 fps while the camera rests).
import * as THREE from 'three';
import { THEMES, pipeLegendFor } from './theme.js';
import { computeLayout, findOverlaps, siteIssues, bundCapacity } from './layout.js';
import { routePipes, findPipeClashes } from './routing.js';
import envelopeTable from './generated/envelopes.json';
import { Plant, preloadEnvelopes, envelopeStats } from './plant.js';
import { PipeSystem } from './pipes.js';
import { Environment } from './environment.js';
import { LabelLayer } from './labels.js';
import { CameraRig } from './camera.js';
import { Picker } from './picking.js';
import { Outliner } from './outline.js';
import { makeAppearance, fluidClass, routeRadius } from './appearance.js';
import { OVERLAYS } from '../core/overlays.js';
import { PIPE_EXAGGERATION, PIPE_VELOCITY, PIPE_R_MIN, PIPE_R_MAX, RACK_HALF } from './constants.js';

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
  // Display tag of a unit: its label, or its id when another unit has the same label (two mixers are both
  // labelled "MX6"). The same rule as the shell's unitTag, so labels, hover tags and the inspector agree.
  const labelCount = new Map();
  for (const u of data.units) labelCount.set(u.label, (labelCount.get(u.label) ?? 0) + 1);
  const unitTag = (id) => { const u = data.unit(id); return !u ? id ?? '' : (labelCount.get(u.label) ?? 0) > 1 ? u.id : u.label ?? u.id; };
  const resolvedTheme = ctx.resolvedTheme ?? (() => 'light');
  const t0 = performance.now();

  // ------------------------------------------------------------ renderer
  const canvas = document.createElement('canvas');
  canvas.className = 'tws-canvas';
  canvas.tabIndex = 0;
  canvas.setAttribute('role', 'application');
  canvas.setAttribute('aria-label', '3D view of the plant. Drag to orbit, scroll to zoom. Keyboard: arrow keys orbit, plus and minus zoom, F frames the selection, H or Home shows the whole plant, Escape clears the selection.');
  // No WebGL (switched off, blocked, or no graphics driver): one clear error
  // before anything is put into the container. The shell keeps the other
  // workspaces and says that the 3D view is unavailable.
  const noWebGL = (cause) => Object.assign(new Error('WebGL is not available', { cause }), { code: 'NO_WEBGL' });
  let renderer;
  try {
    // three.js needs WebGL 2; ask on a throwaway canvas so that a refusal is not logged as an error
    const probe = document.createElement('canvas').getContext('webgl2');
    if (!probe) throw new Error('this browser gave no WebGL 2 context');
    probe.getExtension('WEBGL_lose_context')?.loseContext();
    renderer = new THREE.WebGLRenderer({ canvas, antialias: true, powerPreference: 'high-performance', stencil: false });
    if (!renderer.getContext()) throw new Error('no context');
  } catch (err) {
    try { renderer?.dispose(); } catch { /* nothing to free */ }
    throw noWebGL(err);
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
  // The frame loop sleeps while nothing moves and nothing is dirty; whatever
  // changes the picture goes through invalidate(), which wakes it. There is
  // never more than one frame request pending: a wake() from inside frame()
  // is answered by frame() itself when it ends.
  let raf = 0, napTimer = 0, looping = false, inFrame = false, last = 0;
  const wake = () => {
    if (raf || inFrame || !looping || disposed) return;
    if (napTimer) { clearTimeout(napTimer); napTimer = 0; } else last = performance.now();     // out of a real sleep: no time has passed for the camera
    raf = requestAnimationFrame(frame);
  };
  const invalidate = () => { dirty = true; wake(); };
  const invalidateAll = () => { dirty = true; labelsDirty = true; wake(); };

  const rig = new CameraRig(canvas, { onChange: invalidateAll, reducedMotion: () => !!state.reducedMotion });
  const env = new Environment(renderer, scene);
  const labels = new LabelLayer(container);
  labels.setTheme(themeName);
  const pipes = new PipeSystem();
  const outliner = new Outliner(renderer);
  outliner.setTheme(palette);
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
  const buildStats = {};
  let t = performance.now();
  // outlines computed at build time (tools/gen_envelopes.mjs); what the table lacks is measured now
  preloadEnvelopes(envelopeTable?.entries);
  const sizes = await plant.measureEnvelopes(yieldNow);
  buildStats.measureMs = performance.now() - t;
  buildStats.envelopes = envelopeStats();
  const layout = computeLayout(data, sizes);
  plant.setLayout(layout);
  plant.palette = palette;
  env.palette = palette;
  env.build(layout);
  env.setTheme(palette);
  pipes.setTheme(palette);
  rig.setSite(layout.site, layout.bounds);
  t = performance.now();
  // the one long step left at start-up: say how far it is
  await plant.build(state.scenario, (done, total) => {
    if (total) message.textContent = `Building the plant… ${Math.min(99, Math.round((100 * done) / total))} %`;
    return yieldNow();
  });
  buildStats.equipmentMs = performance.now() - t;

  // What kind of thing each stream is wherever it flows (must not depend on
  // the scenario, or the plot plan would change with it): a gas (vents go up
  // at the unit), atmospheric air (intakes), conveyed solids (bulk trucks),
  // or a feed small enough to come from a tote next to its unit.
  const gas = new Set(), solids = new Set(), intakes = new Set(), small = new Set();
  for (const s of data.streams) {
    let flows = 0, g = 0, sol = 0, air = 0, peak = 0;
    for (const sc of data.scenarioIds) {
      const st = data.streamState(s.id, sc);
      if (!(st?.F_mass > 0)) continue;
      flows += 1; peak = Math.max(peak, st.F_mass);
      if (fluidClass(st) === 'gas') g += 1;
      if (st.phase === 's' || st.x_solids > 0.5) sol += 1;
      const c = st.comp ?? {};
      if (((c.N2 ?? 0) + (c.O2 ?? 0)) / st.F_mass > 0.9) air += 1;
    }
    if (flows && g === flows) gas.add(s.id);
    if (sol > 0) solids.add(s.id);
    if (flows && air === flows && g === flows) intakes.add(s.id);
    if ((!s.source || !s.sink) && peak < 100 && !(flows && g === flows)) small.add(s.id);
  }

  const highlight = { active: false, units: new Set(), streams: new Set() };
  let appearance = null;
  let routes = new Map();
  let siteProblems = [];

  /** The home view frames the equipment of the present scenario and the main rack, with a little ground around. */
  function setHomeBox() {
    const content = [...plant.entries.values()].map((e) => e.box).filter((b) => !b.isEmpty());
    const rack = layout.channels.find((c) => c.kind === 'rack');
    if (rack) content.push(new THREE.Box3(new THREE.Vector3(rack.lo, 0, -RACK_HALF), new THREE.Vector3(rack.hi, 8, RACK_HALF)));
    if (!content.length) return;
    const box = new THREE.Box3();
    for (const b of content) box.union(b);
    // very tall items (a stack, a column top) may reach out of the frame; the plan must not
    box.max.y = Math.min(box.max.y, 30);
    box.min.y = 0;
    box.expandByVector(new THREE.Vector3(6, 0, 6));
    rig.setHome(box, content);
  }

  // streams that leave or enter the equipment through a solids port (chute, conveyor head): drawn as ducts
  const ducts = new Set();
  function reroute() {
    setHomeBox();
    ducts.clear();
    for (const e of plant.entries.values()) {
      e.unit.ins.forEach((sid, i) => { if (sid && e.geo.ports.ins[i]?.medium === 'solids') ducts.add(sid); });
      e.unit.outs.forEach((sid, i) => { if (sid && e.geo.ports.outs[i]?.medium === 'solids') ducts.add(sid); });
    }
    for (const id of ducts) solids.add(id);
    const channelUse = new Map();
    const radiusOf = routeRadius(data, state.scenario);
    routes = routePipes({ units: data.units, streams: data.streams, layout, geo: plant.geo(), radiusOf, gas, intakes, small, solids, channelUse });
    pipes.setRoutes(routes);
    const trucks = [], extras = [];
    for (const r of routes.values()) {
      if (r.terminal?.truck) trucks.push({ ...r.terminal.truck });
      if (r.terminal?.tote) extras.push({ kind: 'tote', ...r.terminal.tote });
    }
    env.setSteel(channelUse, extras);
    env.setTrucks(trucks);
    siteProblems = siteIssues(layout, plant.geo(), trucks);
  }

  function restyle() {
    appearance = makeAppearance({ data, scenario: state.scenario, overlay: state.overlay, palette, highlight, only: isolation?.streams ?? null, ducts });
    plant.setTints(appearance.scale ? appearance.tintOf : null);
    pipes.rebuild(appearance.styleOf);
    invalidate();
  }

  // Equipment a visitor looks for first: named from any distance while it runs.
  const LANDMARK = /column|fermen|dryer|drier|boiler|decanter|sieve|evaporator|digest|cooling_tower|silo/i;
  const isLandmark = (e) => LANDMARK.test(e.unit.kind ?? '') || LANDMARK.test(e.unit.cls ?? '');

  function refreshLabels() {
    const entries = [...plant.entries.values()];
    labels.setOccluders(entries.map((e) => ({ id: e.id, box: e.box })));
    labels.set('unit', entries.map((e) => ({
      id: e.id, text: unitTag(e.id), sub: e.unit.name ?? '', pos: e.anchor, box: e.box,
      size: Math.max(e.geo.w, e.geo.d, e.geo.h * 0.7),
      rank: !e.active ? -1 : isLandmark(e) ? 1 : 0,
    })));
    // Area names lie on the ground at the outer corner of their pad (the side
    // away from the rack), where no equipment stands. A pad shared by several
    // areas shows one name from afar and the areas' own names from close up.
    const areaById = new Map(data.areas.map((a) => [a.id, a]));
    const areaLabels = [], blockLabels = [];
    for (const pad of layout.pads) {
      const outerZ = pad.side < 0 ? pad.z0 - 1.5 : pad.z1 + 1.5;
      const padSize = Math.hypot(pad.x1 - pad.x0, pad.z1 - pad.z0);
      const here = pad.areas.filter((id) => layout.areaRects.has(id) && areaById.has(id));
      const shared = here.length > 1;
      if (shared) {
        blockLabels.push({ id: pad.id, text: pad.title, sub: '', size: padSize, pos: new THREE.Vector3(pad.x0 + Math.min(12, (pad.x1 - pad.x0) / 2), 0.3, outerZ) });
      }
      // a pad without process equipment (control room, truck loading) shows its own name
      if (!here.length && pad.title) areaLabels.push({ id: `pad:${pad.id}`, text: '', sub: pad.title, size: padSize, pos: new THREE.Vector3(pad.x0 + Math.min(12, (pad.x1 - pad.x0) / 2), 0.3, outerZ) });
      for (const id of here) {
        const a = areaById.get(id), r = layout.areaRects.get(id);
        const size = Math.hypot(r.x1 - r.x0, r.z1 - r.z0);
        const pos = shared
          ? new THREE.Vector3((r.x0 + r.x1) / 2, 0.3, pad.side < 0 ? r.z0 - 1.2 : r.z1 + 1.2)
          : new THREE.Vector3(pad.x0 + Math.min(12, (pad.x1 - pad.x0) / 2), 0.3, outerZ);
        areaLabels.push({ id, text: a.code ?? '', sub: a.name, size: shared ? size : padSize, parentSize: shared ? padSize : 0, pos });
      }
    }
    labels.set('area', areaLabels);
    labels.set('block', blockLabels);
    const flags = [];
    for (const r of routes.values()) {
      if (!r.terminal) continue;
      const s = data.stream(r.id);
      const at = r.terminal.labelAt ?? r.terminal.at;
      const name = s?.label || s?.name || r.id;
      const text = r.terminal.type === 'truck' ? name : r.terminal.end === 'source' ? `${name} →` : `→ ${name}`;
      const out = r.terminal.end === 'source';
      const sub = { truck: '', tote: out ? 'to a tote' : 'from a tote', vent: 'vent to atmosphere', intake: 'air intake' }[r.terminal.type]
        ?? (out ? 'to battery limit' : 'from battery limit');
      flags.push({ id: r.id, text, sub, size: 3,
        pos: new THREE.Vector3(at[0], at[1] + (r.terminal.type === 'truck' ? 2.6 : 0.9), at[2]) });
    }
    if (env.ventStack) flags.push({ id: 'site:vent-stack', text: 'Vent stack', sub: 'loading and tank vapours', size: 6, pos: new THREE.Vector3(env.ventStack.x, env.ventStack.y + 0.8, env.ventStack.z) });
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
    invalidateAll();
  }

  /** Outline the selected, hovered and highlighted units (after anything that may have rebuilt them). */
  function syncOutline() {
    const groupOf = (t) => (t?.type === 'unit' ? plant.entries.get(t.id)?.group : null);
    outliner.set('select', [groupOf(state.selection)]);
    outliner.set('hover', state.hover?.id === state.selection?.id && state.hover?.type === state.selection?.type ? [] : [groupOf(state.hover)]);
    outliner.set('highlight', highlight.active ? [...highlight.units].map((id) => plant.entries.get(id)?.group) : []);
    invalidate();
  }

  // ------------------------------------------------- selection and hover
  function applySelection() {
    const sel = state.selection;
    plant.setFlag('selected', sel?.type === 'unit' ? sel.id : null);
    pipes.setHalo('select', sel?.type === 'stream' ? sel.id : null);
    applyCutaway();
    refreshPins();
    syncOutline();
  }

  function applyHover() {
    const h = state.hover;
    plant.setFlag('hover', h?.type === 'unit' ? h.id : null);
    pipes.setHalo('hover', h?.type === 'stream' && !(state.selection?.type === 'stream' && state.selection.id === h.id) ? h.id : null);
    refreshPins();
    syncOutline();
  }

  let playback = null;            // {unit} while the fermentation lab plays a batch in the fermentor
  function applyCutaway() {
    // a batch that plays in the fermentor is watched through the cut shell, whatever the cutaway switch says
    const id = playback ? playback.unit : state.cutaway && state.selection?.type === 'unit' ? state.selection.id : null;
    if (plant.setCutaway(id)) { env.shadowDirty = true; picker.forget(); syncOutline(); invalidate(); }
  }

  function applyHighlight(payload) {
    highlight.units = new Set((payload?.units ?? []).filter((id) => plant.entries.has(id)));
    highlight.streams = new Set((payload?.streams ?? []).filter((id) => routes.has(id)));
    highlight.active = highlight.units.size + highlight.streams.size > 0;
    plant.setHighlight(highlight.active ? highlight.units : null, highlight.active);
    restyle();
    refreshPins();
    syncOutline();
  }

  function tipFor(target) {
    if (!target) return null;
    if (target.type === 'unit') {
      const u = data.unit(target.id);
      return u ? { key: `u:${u.id}`, tag: unitTag(u.id), name: u.name ?? '' } : null;
    }
    const s = data.stream(target.id);
    if (!s) return null;
    const from = s.source ? unitTag(s.source) : 'battery limit';
    const to = s.sink ? unitTag(s.sink) : 'battery limit';
    return { key: `s:${s.id}`, tag: s.label || s.id, name: `${s.name && s.name !== s.label ? `${s.name} · ` : ''}${from} → ${to}` };
  }

  const picker = new Picker({
    canvas, camera: rig.camera, plant, pipes,
    onHover(target, x, y) {
      canvas.style.cursor = target ? 'pointer' : '';
      // the hovered object gets its label pinned: the tooltip only stands in while that label is off screen
      labels.showTip(tipFor(target), x, y, target ? [`${target.type}:${target.id}`, `tag:${target.id}`] : []);
      setState({ hover: target });
    },
    onSelect(target) { setState({ selection: target }); },
    preferred: () => (state.selection?.type === 'unit' ? state.selection.id : null),
    rimAt: (x, y) => outliner.rimAt(x, y),
  });

  // ------------------------------------------------------------- camera
  // `refit` re-applies the last home / focus framing. It is kept while the
  // user has not moved the camera since, so the view follows the free
  // viewport when panels open or close and when the container is resized.
  let refit = (duration) => rig.home({ duration });
  // The shell reports its panels and its legend one after the other when a workspace opens: frame once, afterwards.
  let refitTimer = 0, refitDuration = 0;
  const flushRefit = () => {
    if (!refitTimer) return;
    clearTimeout(refitTimer);
    refitTimer = 0;
    // a slow renderer gets the new framing in one frame instead of an eased move
    if (sized) refit?.(state.reducedMotion || slowRenderer() ? 0 : refitDuration);
    invalidateAll();
  };
  const refitSoon = (duration = 350) => {
    refitDuration = duration;
    clearTimeout(refitTimer);
    refitTimer = setTimeout(flushRefit, 60);
  };
  const userMoved = () => { refit = null; };
  rig.controls.addEventListener('start', userMoved);

  function boxOf(target, tight = false) {
    if (!target) return null;
    if (target.type === 'unit') {
      const e = plant.entries.get(target.id);
      if (!e) return null;
      const pad = tight ? 0.25 : 1 + 0.06 * Math.max(e.geo.w, e.geo.d, e.geo.h);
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
      return box.expandByVector(new THREE.Vector3(2, 0, 2));
    }
    return null;
  }

  /**
   * The view with the clearest line of sight to a set of units: candidates
   * around the compass at a few elevations, scored by the share of sample
   * points hidden behind other equipment or pipes, with a small preference
   * for turning little and for a 3/4 elevation.
   * @returns {{azimuth, polar, blockers: Set<string>}}
   */
  function clearestView(box, { own, ownStreams, margin, minDistance, prefer, polars, points = null }) {
    const samples = points ? [...points] : [];
    for (const id of own) {
      const e = plant.entries.get(id);
      if (!e) continue;
      const c = e.box.getCenter(new THREE.Vector3()), sz = e.box.getSize(new THREE.Vector3());
      const pts = own.size > 3 ? [[0, 0.6, 0], [0, 0.95, 0]]
        : [[0, 0.5, 0], [0, 0.97, 0], [0, 0.2, 0], [0.35, 0.5, 0], [-0.35, 0.5, 0], [0, 0.5, 0.35], [0, 0.5, -0.35], [0.3, 0.85, 0.3], [-0.3, 0.85, 0.3], [0.3, 0.85, -0.3], [-0.3, 0.85, -0.3]];
      for (const [fx, fy, fz] of pts) samples.push(new THREE.Vector3(c.x + fx * sz.x, e.box.min.y + fy * sz.y, c.z + fz * sz.z));
    }
    const here = rig.view();
    const ray = new THREE.Ray(), hit = new THREE.Vector3();
    // structural steel near the object (posts and beams of the racks)
    const reach = box.clone().expandByScalar(45);
    const steel = (env.steelBoxes ?? []).filter((b) => reach.intersectsBox(b));
    let best = null;
    const azimuths = prefer != null ? [0, 0.5, -0.5, 1.0, -1.0, Math.PI].map((d) => prefer + d) : [0, 1, -1, 2, -2, 3, -3, 4].map((k) => here.azimuth + k * Math.PI / 4);
    for (const [polar, steep] of polars) {
      azimuths.forEach((azimuth, k) => {
        const dir = new THREE.Vector3().setFromSphericalCoords(1, polar, azimuth);
        const f = rig.fit(box, dir, margin);
        const eye = f.target.clone().addScaledVector(dir, Math.max(minDistance, f.distance));
        let blocked = 0;
        const blockers = new Map();
        for (const p of samples) {
          ray.origin.copy(eye); ray.direction.copy(p).sub(eye);
          const len = ray.direction.length();
          ray.direction.divideScalar(len);
          let b = 0;
          for (const e of plant.entries.values()) {
            if (own.has(e.id)) continue;
            if (ray.intersectBox(e.box, hit) && hit.distanceTo(eye) < len - 0.3) {
              b = Math.max(b, e.active ? 1 : 0.35);                       // idle equipment is drawn see-through
              if (e.active) blockers.set(e.id, (blockers.get(e.id) ?? 0) + 1);
            }
          }
          if (b < 1 && pipes.obstructs(eye, p, ownStreams)) b = Math.max(b, 0.4);
          if (b < 0.6) for (const sb of steel) { if (ray.intersectBox(sb, hit) && hit.distanceTo(eye) < len - 0.3) { b = 0.6; break; } }
          blocked += b;
        }
        const turn = Math.abs(Math.atan2(Math.sin(azimuth - (prefer ?? here.azimuth)), Math.cos(azimuth - (prefer ?? here.azimuth))));
        const score = blocked / Math.max(1, samples.length) + steep + 0.06 * turn / Math.PI + k * 1e-4;
        if (!best || score < best.score) best = { azimuth, polar, score, blockers: new Set(blockers.keys()), hidden: blocked / Math.max(1, samples.length) };
      });
    }
    return best;
  }

  // ---- isolation: the surroundings of one unit stand back (see focus)
  let isolation = null;           // {unit, streams: Set, veiled: Set}
  function setIsolation(id, blockers) {
    if (!id && !isolation) return;
    const unit = id ? data.unit(id) : null;
    isolation = unit ? { unit: id, streams: new Set([...(unit.ins ?? []), ...(unit.outs ?? [])]), veiled: new Set(blockers ?? []) } : null;
    plant.setVeil(isolation?.veiled ?? null);
    env.setVeil(!!isolation);
    restyle();
    syncOutline();
  }

  /**
   * Fly to a unit, stream or area ({type, id}), to the home view ({type:
   * 'home'}) or to a pose ({type: 'pose', pose}).
   *
   * Options: `duration` (ms; 0 cuts). For a unit also
   *   closeUp  frame the unit alone, filling about half of the free view,
   *            from the oblique direction with the clearest line of sight;
   *   isolate  let its surroundings stand back while it is in focus: pipes
   *            that are not its own become thin and translucent, the rack
   *            steel turns to glass, equipment in the line of sight is
   *            ghosted. Ends with the next focus()/home()/setPose() that
   *            does not ask for it, or with Escape.
   * @returns {boolean} false when the target does not exist
   */
  function focus(target, { duration, closeUp = false, isolate = false } = {}) {
    if (target?.type === 'home') return home({ duration });
    if (target?.type === 'pose') return setPose(target.pose, { duration });
    const tight = closeUp && target?.type === 'unit';
    const box = boxOf(target, tight);
    if (!box) return false;
    let opts = { margin: 0.08, minDistance: 9 };
    let view = null;
    if (target.type === 'unit') {
      const e = plant.entries.get(target.id);
      const small = Math.max(e.geo.w, e.geo.d, e.geo.h) < 5;
      opts = tight
        ? { margin: 0.22, minDistance: 4.5 }             // fills about half of the free view
        : { margin: 0.1, minDistance: small ? 7 : 9 };
      view = clearestView(box, { own: new Set([target.id]), ownStreams: new Set([...e.unit.ins, ...e.unit.outs]), ...opts,
        polars: [[1.0, 0], [0.75, 0.05], [0.5, 0.14], [0.3, 0.3]] });
    } else if (target.type === 'area') {
      // from the side of the main rack, so that the other side of the plant does not stand in front
      const area = data.areas.find((a) => a.id === target.id);
      const own = new Set((area?.units ?? []).filter((id) => plant.entries.has(id)));
      const north = (box.min.z + box.max.z) / 2 < 0;
      view = clearestView(box, { own, ownStreams: null, ...opts, prefer: north ? -0.3 : Math.PI + 0.3, polars: [[0.9, 0], [0.7, 0.04]] });
    }
    else if (target.type === 'stream' && routes.has(target.id)) {
      // a pipe is looked at from where the least of it hides behind equipment, steel or other pipes
      const pts = routes.get(target.id).points, points = [];
      const stride = Math.max(1, Math.ceil((pts.length - 1) / 12));
      for (let i = 0; i + 1 < pts.length; i += stride) points.push(new THREE.Vector3((pts[i][0] + pts[i + 1][0]) / 2, (pts[i][1] + pts[i + 1][1]) / 2, (pts[i][2] + pts[i + 1][2]) / 2));
      view = clearestView(box, { own: new Set(), ownStreams: new Set([target.id]), ...opts, points, polars: [[0.95, 0], [0.7, 0.04], [0.45, 0.1]] });
    }
    if (view) { opts.azimuth = view.azimuth; opts.polar = view.polar; }
    setIsolation(isolate && target.type === 'unit' ? target.id : null, view?.blockers);
    const done = rig.frameBox(box, { ...opts, duration });
    refit = (d) => { const b = boxOf(target, tight); if (b) rig.frameBox(b, { ...opts, azimuth: done.azimuth, polar: done.polar, duration: d }); };
    return true;
  }
  function home({ duration } = {}) {
    setIsolation(null);
    rig.home({ duration });
    refit = (d) => rig.home({ duration: d });
    return true;
  }
  function setPose(pose, opts) { setIsolation(null); refit = null; rig.setPose(pose, opts); return true; }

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
    labels.setInsets(rig.insets);
    outliner.setSize(w, h);
    sized = true;
    refit?.(0);                                              // nobody moved the camera since the last home / focus: keep the framing
    invalidateAll();
  }

  let time = 0, lastRender = 0, fps = 0, frameMs = 0;
  const lastInfo = { drawCalls: 0, triangles: 0 };
  // `tooSlow`: the renderer is too slow for the flow animation to tell anything (see judgePace)
  let tooSlow = false;
  const flowRunning = () => !!state.flowAnimation && !state.reducedMotion && !tooSlow && !document.hidden && (pipes.hasFlow || plant.animated.length > 0);

  /**
   * The sizing rule of the tank bund in a sentence: for a tank inside it
   * (`id`), or for the whole view (`id` null).
   * @returns {string[]}
   */
  function bundNotes(id) {
    const m3 = (v) => `${Math.round(v).toLocaleString('en-US')} m³`;
    return (layout.bunds ?? []).filter((b) => b.largest && (id == null || b.units.includes(id))).map((b) => {
      const size = `${Math.round(b.x1 - b.x0)} m by ${Math.round(b.z1 - b.z0)} m with a wall ${b.h} m high`;
      const rule = `${Math.round(b.share * 100)} % of its largest tank in any scenario (${b.largest.id}, ${m3(b.largest.volume)} in "${data.raw?.scenarios?.[b.largest.scenario]?.label ?? b.largest.scenario}")`;
      const holds = `it holds ${m3(bundCapacity(b, layout.units))} net of the ground the tanks stand on`;
      return id == null
        ? `The bund (dike wall) around the product tanks is sized by rule: ${size}, ${holds}, at least ${rule}. It is the same in every scenario.`
        : `Stands in the tank bund, ${size}: ${holds}, at least ${rule}. The bund is deep rather than high: a higher wall would hinder escape and fire fighting.`;
    });
  }

  // A new environment map is filtered on the GPU: a few milliseconds on a graphics card, about a second in a
  // software renderer, and a frame drawn meanwhile would wait for it with the page frozen. So the first
  // frame waits for its reflections; later (a theme the scene has not shown yet) the frame with the new
  // colours comes first, the map is made in a task of its own, and the frame that shows it is drawn
  // when a fence says the GPU is done with it.
  let envTimer = 0;
  function buildEnvMapSoon() {
    envTimer = setTimeout(() => {
      envTimer = 0;
      if (disposed || contextLost || !env.envMapDue) return;
      env.buildEnvMap();
      const gl = renderer.getContext();
      const fence = gl.fenceSync?.(gl.SYNC_GPU_COMMANDS_COMPLETE, 0);
      if (!fence) { invalidate(); return; }
      gl.flush();
      const giveUp = performance.now() + 5000;
      const poll = () => {
        envTimer = 0;
        if (disposed) return;
        const waiting = !contextLost && gl.clientWaitSync(fence, 0, 0) === gl.TIMEOUT_EXPIRED;
        if (waiting && performance.now() < giveUp) { envTimer = setTimeout(poll, 50); return; }
        gl.deleteSync(fence);
        invalidate();
      };
      envTimer = setTimeout(poll, 50);
    }, 0);
  }

  function render(now) {
    if (env.envMapDue) {
      if (!lastRender && !lastInfo.drawCalls) env.buildEnvMap();
      else if (!envTimer) buildEnvMapSoon();
    }
    env.update(rig.camera, rig.controls.target);
    pipes.update(time, rig.camera, height, !!state.flowAnimation);
    if (env.shadowDirty) { renderer.shadowMap.needsUpdate = true; env.shadowDirty = false; }
    renderer.info.reset();
    const r0 = performance.now();
    renderer.render(scene, rig.camera);
    lastInfo.drawCalls = renderer.info.render.calls;
    lastInfo.triangles = renderer.info.render.triangles;
    outliner.render(scene, rig.camera);
    frameMs += (performance.now() - r0 - frameMs) * 0.2;
    if (labelsDirty) {
      labels.update(rig.camera, width, height);
      labels.updateHud(rig.camera, rig.controls.target, width, height);
      labelsDirty = false;
    }
    if (lastRender) { const f = 1000 / Math.max(1, now - lastRender); fps += (f - fps) * (fps ? 0.1 : 1); }
    lastRender = now;
    dirty = false;
  }

  // What a frame costs the page: the time from a frame that drew to the next
  // animation frame the browser grants (the main thread waits for the
  // graphics process). The least of the last three, so that one slow frame
  // (new shadows, a shader being compiled) does not count.
  const costs = [];
  let drewAt = 0, animatedAt = 0;
  let costForced = null;             // debug: pretend that a frame costs this much
  const frameCost = () => costForced ?? (costs.length ? Math.min(...costs) : 0);
  /**
   * Least time between two frames drawn for the flow animation alone, for a
   * frame of the given cost. A fast machine draws every second display
   * frame; one that needs longer than a display frame draws less often, so
   * that the page stays usable.
   */
  const intervalFor = (cost) => { const over = Math.max(0, cost - 17); return Math.max(30, 2 * over, (over * over) / 25); };
  // until three frames have been timed the animation draws at once: the verdict below should not take long
  const animationInterval = () => (costForced == null && costs.length < 3 ? 30 : intervalFor(frameCost()));
  const slowRenderer = () => frameCost() > 80;

  // ---- flow animation, or arrowheads that stand still
  // Dashes that jump once every second or two say nothing about the flow. So
  // when the animation could draw less often than every STILL_ABOVE ms
  // (software rendering), it is not run at all: the dashes stand still,
  // arrowheads on the pipes show the direction, and a line in the corner of
  // the view says why. The same picture serves reduced motion. Nothing is
  // drawn while nothing changes, as with the animation switched off.
  const STILL_ABOVE = 500, MOVING_BELOW = 250;
  /** After a frame has been timed: too slow when the best of three frames is, fast again when one frame is. */
  function judgePace() {
    const slow = costForced != null ? intervalFor(costForced) > STILL_ABOVE
      : tooSlow ? intervalFor(costs[costs.length - 1]) >= MOVING_BELOW
        : costs.length === 3 && intervalFor(Math.min(...costs)) > STILL_ABOVE;
    if (slow === tooSlow) return;
    tooSlow = slow;
    syncFlow();
  }
  /** What the flow display does: {on, animated, reason: null|'slow-renderer'|'reduced-motion', message}. */
  function flowStatus() {
    const on = !!state.flowAnimation;
    const reason = !on ? null : state.reducedMotion ? 'reduced-motion' : tooSlow ? 'slow-renderer' : null;
    const message = reason === 'slow-renderer' ? 'Flow animation paused: rendering is slow on this device. Arrowheads on the pipes show the flow direction.'
      : reason === 'reduced-motion' ? 'Flow animation off (reduced motion). Arrowheads on the pipes show the flow direction.' : '';
    return { on, animated: on && !reason, reason, message };
  }
  let flowKey = '';
  function syncFlow() {
    const status = flowStatus();
    pipes.setStill(!!status.reason);
    labels.setNote(status.reason === 'slow-renderer' ? 'Flow animation paused: rendering is slow here. Arrowheads show the flow direction.' : '');
    const key = `${status.on}|${status.reason}`;
    if (key !== flowKey) { flowKey = key; bus.emit('scene:flow-status', status); }
    invalidate();
  }

  function frame(now) {
    raf = 0;
    inFrame = true;
    let again = false, nap = 0;
    try {
      if (drewAt) { costs.push(now - drewAt); if (costs.length > 3) costs.shift(); drewAt = 0; judgePace(); }
      const real = Math.max(0, (now - last) / 1000);
      last = now;
      // the camera eases in real time, so a fly-to takes as long on a slow machine as on a fast one
      const moving = rig.update(Math.min(0.4, real));
      const animating = flowRunning();
      if (moving) labelsDirty = true;
      if (!animating) animatedAt = 0;
      if (sized && !contextLost) {                                             // else: resize() / the restored context wake the loop
        const since = now - lastRender;
        const due = animating && (!lastRender || since >= animationInterval());
        if (dirty || moving || due) {
          if (animating) {
            const dt = animatedAt ? Math.min(slowRenderer() ? 1 : 0.1, (now - animatedAt) / 1000) : 0;
            animatedAt = now;
            time += dt;
            plant.update(dt, time, true);
          }
          render(now);
          drewAt = now;
          again = true;                    // one more tick: to go on, or only to learn what this frame cost
        } else if (animating) nap = animationInterval() - since;
        else lastRender = 0;               // asleep until the next invalidate()
      }
    } finally { inFrame = false; }
    if (disposed) return;
    if (again || (dirty && sized && !contextLost) || (nap > 0 && nap < 34)) raf = requestAnimationFrame(frame);
    else if (nap > 0) napTimer = setTimeout(() => { napTimer = 0; if (!raf && !disposed) raf = requestAnimationFrame(frame); }, nap - 8);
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
      picker.forget();
      reroute();
      restyle();
      refreshLabels();
      applySelection();
      env.shadowDirty = true;
      refit?.(0);
      invalidateAll();
    }).catch((err) => console.error('[scene] scenario switch failed', err));
  });
  on('state:overlay', () => { restyle(); requestAnimationFrame(watchKeepClear); });
  on('state:selection', () => applySelection());
  on('state:hover', () => applyHover());
  on('state:cutaway', () => applyCutaway());
  on('state:labels', () => { labels.setEnabled(state.labels); labelsDirty = true; invalidate(); });
  // switching the animation on is also "try again" after it was found too slow
  on('state:flowAnimation', () => { if (state.flowAnimation && costForced == null) { tooSlow = false; costs.length = 0; } syncFlow(); });
  on('state:reducedMotion', syncFlow);
  on('scene:highlight', (payload) => applyHighlight(payload));
  on('camera:focus', (p) => { if (p) focus(p, { duration: p.duration, closeUp: !!p.closeUp, isolate: !!p.isolate }); });

  // ---- a batch of the fermentation lab played in the fermentor
  // While frames arrive the fermentor is cut open (and closed again
  // afterwards, unless the user had it open), and what the batch is doing is
  // written above it. `label`, `progress` are optional fields of the frame.
  const num = (v, digits) => (Number.isFinite(v) ? v.toFixed(digits) : null);
  function playbackText(frame) {
    if (typeof frame.label === 'string' && frame.label) return frame.label;
    const parts = [];
    if (num(frame.t, 1)) parts.push(`t ${num(frame.t, 1)} h`);
    for (const [key, name] of [['glucose', 'glucose'], ['ethanol', 'ethanol'], ['isobutanol', 'isobutanol']]) {
      if (frame[key] > 0.05) parts.push(`${name} ${num(frame[key], frame[key] < 10 ? 1 : 0)} g/L`);
    }
    return parts.join(' · ') || 'Batch playback';
  }
  on('fermentor:frame', (frame) => {
    const shown = plant.setFermentorFrame(frame ?? null);
    const id = plant.fermentorId();
    if (frame && id) {
      if (!playback) { playback = { unit: id }; applyCutaway(); }
      const e = plant.entries.get(id);
      const progress = Number.isFinite(frame.progress) ? frame.progress : frame.tau > 0 && Number.isFinite(frame.t) ? frame.t / frame.tau : null;
      // the readout stands over the one tank that follows the lab run (the library marks it), else over the unit
      const mark = e.group.getObjectByName('anchor:labBatch');
      let pos = e.anchor, box = e.box;
      if (mark) {
        e.group.updateWorldMatrix(true, true);
        pos = mark.getWorldPosition(new THREE.Vector3());
        box = new THREE.Box3(pos.clone().add(new THREE.Vector3(-2, -0.5, -2)), pos.clone().add(new THREE.Vector3(2, 0.5, 2)));
      }
      labels.set('play', [{ id, text: playbackText(frame), sub: '', pos, box, size: 10, progress }]);
      invalidateAll();
    } else if (playback) {
      playback = null;
      applyCutaway();
      labels.set('play', []);
      invalidateAll();
    }
    if (shown || id) invalidate();
  });

  function applyTheme() {
    const name = resolvedTheme() === 'dark' ? 'dark' : 'light';
    if (name === themeName || disposed) return;
    themeName = name;
    palette = THEMES[name];
    env.setTheme(palette);
    plant.setTheme(name, palette);
    pipes.setTheme(palette);
    outliner.setTheme(palette);
    labels.setTheme(name);
    restyle();
    invalidateAll();
    // the pipe colours of pipeLegend() are those of the new theme from here on
    bus.emit('scene:theme-applied', { theme: name });
  }
  // the UI may set <html data-theme> in its own handler of the same event: look after all handlers ran
  on('state:theme', () => queueMicrotask(applyTheme));
  const themeObserver = new MutationObserver(applyTheme);
  themeObserver.observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });
  const media = typeof matchMedia === 'function' ? matchMedia('(prefers-color-scheme: dark)') : null;
  media?.addEventListener?.('change', applyTheme);

  // ----------------------------------------------------------- keyboard
  // Keys work while the canvas has the focus, or the element the scene lives
  // in (the shell's skip link lands there); never when the focus is elsewhere.
  // A click or tap in the view gives the canvas the focus.
  function onKey(e) {
    if (e.altKey || e.ctrlKey || e.metaKey) return;
    if (e.target !== canvas && e.target !== container) return;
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
      case 'h': case 'H': case 'Home': home(); break;
      case 'Escape':
        if (isolation) setIsolation(null);
        else if (state.selection) setState({ selection: null });
        else handled = false;
        break;
      default: handled = false;
    }
    if (handled) { e.preventDefault(); e.stopPropagation(); }
  }
  container.addEventListener('keydown', onKey);
  const onPointerFocus = () => { if (document.activeElement !== canvas) canvas.focus({ preventScroll: true }); };
  canvas.addEventListener('pointerdown', onPointerFocus);
  // the focus ring is drawn around the uncovered part of the view, where it can be seen
  let keyboardFocus = false;
  const onKeyNav = () => { keyboardFocus = true; };
  const onPointerNav = () => { keyboardFocus = false; };
  document.addEventListener('keydown', onKeyNav, true);
  document.addEventListener('pointerdown', onPointerNav, true);
  const onFocus = () => labels.setFocused(keyboardFocus || canvas.matches(':focus-visible'));
  const onBlur = () => labels.setFocused(false);
  canvas.addEventListener('focus', onFocus);
  canvas.addEventListener('blur', onBlur);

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
    env.envMaps.clear();
    env.buildEnvMap();
    invalidateAll();
  };
  canvas.addEventListener('webglcontextlost', onLost);
  canvas.addEventListener('webglcontextrestored', onRestored);
  const resizeObserver = new ResizeObserver(() => { resize(); if (sized && !contextLost) { rig.update(0); labelsDirty = true; render(performance.now()); } });
  resizeObserver.observe(container);
  const onVisibility = () => invalidate();
  document.addEventListener('visibilitychange', onVisibility);

  // Cards that float in a corner of the view (the shell's legend) are kept
  // clear by home / focus. The shell can say where they are with
  // setKeepClear(); until it does, the legend is looked up by its class.
  let keepClearGiven = false, keepClearObserver = null, keepClearEl = null, keepClearKey = '';
  function watchKeepClear() {
    if (keepClearGiven || disposed) return;
    const el = container.parentElement?.querySelector?.('.tw-legend') ?? document.querySelector('.tw-legend');
    if (el !== keepClearEl) {
      keepClearObserver?.disconnect();
      keepClearEl = el;
      if (el) { keepClearObserver = new ResizeObserver(() => requestAnimationFrame(watchKeepClear)); keepClearObserver.observe(el); }
    }
    let rects = [];
    if (el) {
      const r = el.getBoundingClientRect(), c = container.getBoundingClientRect();
      // a folded legend is a small chip: nothing to step aside for
      if (r.width > 4 && r.height > 60) rects = [{ left: r.left - c.left, top: r.top - c.top, width: r.width, height: r.height }];
    }
    const key = JSON.stringify(rects.map((r) => [Math.round(r.left), Math.round(r.top), Math.round(r.width), Math.round(r.height)]));
    if (key === keepClearKey) return;
    keepClearKey = key;
    rig.setKeepClear(rects);
    refitSoon();
    invalidateAll();
  }
  const keepClearTimer = setTimeout(watchKeepClear, 0);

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
  syncFlow();
  looping = true;
  wake();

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
    // A pointer reports whole pixels: test whole pixels, and return the one that was tested.
    const picks = (x, y) => { const hit = picker.pick(x, y, 5); return !!hit && hit.type === type && hit.id === id; };
    const pts = samples.map(toClient);
    for (const c of pts) {
      if (!c.inView) continue;
      const x = Math.round(c.x), y = Math.round(c.y);
      // robust: the pixel and its four neighbours all pick the target
      if ([[0, 0], [1, 0], [-1, 0], [0, 1], [0, -1]].every(([dx, dy]) => picks(x + dx, y + dy))) return { x, y, visible: true };
    }
    // A thin pipe among others on a rack, seen from afar, is a pixel or two wide: the
    // pixel on it still picks it, its neighbours may belong to the next pipe.
    for (const c of pts) {
      if (!c.inView) continue;
      const x = Math.round(c.x), y = Math.round(c.y);
      for (const [dx, dy] of [[0, 0], [1, 0], [-1, 0], [0, 1], [0, -1], [1, 1], [-1, 1], [1, -1], [-1, -1]]) {
        if (picks(x + dx, y + dy)) return { x: x + dx, y: y + dy, visible: true, fine: true };
      }
    }
    const first = pts[0];
    return first ? { x: Math.round(first.x), y: Math.round(first.y), visible: false } : null;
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
      units: plant.entries.size, pipes: routes.size, build: { ...buildStats }, issues: plant.issues.length + siteProblems.length,
    }),
    dispose,
    // ---- additions
    /**
     * Pixels of the container covered by UI panels on each side. Focused
     * objects and the orbit centre are then centred in the uncovered part.
     */
    setInsets(insets) {
      rig.setInsets(insets);
      labels.setInsets(rig.insets);
      if (insets && 'legend' in insets) {
        // the shell says where its legend card is: {x, y, width, height, collapsed} | null (container pixels)
        keepClearGiven = true;
        const l = insets.legend;
        rig.setKeepClear(l && !l.collapsed ? [{ left: l.x, top: l.y, width: l.width, height: l.height }] : []);
      } else requestAnimationFrame(watchKeepClear);          // an older shell: look the legend card up
      refitSoon();
      invalidateAll();
    },
    /**
     * Rectangles of the view that framing keeps clear, in container pixels:
     * [{left, top, width, height}] (an open legend card, a floating bar).
     * Until this is called the scene looks for the shell's legend itself.
     */
    setKeepClear(rects) {
      keepClearGiven = true;
      rig.setKeepClear(rects);
      refitSoon();
      invalidateAll();
    },
    /** Oblique close-up of one unit (see focus): closeUp(id, {duration, isolate}). */
    closeUp: (id, opts = {}) => focus({ type: 'unit', id }, { ...opts, closeUp: true }),
    /** Let the surroundings of a unit stand back (null: back to normal) without moving the camera. */
    isolate: (id) => { setIsolation(id && plant.entries.has(id) ? id : null); return !!isolation; },
    /**
     * What the flow display does now: {on, animated, reason, message}. `reason` is null (animated, or switched
     * off), 'slow-renderer' (the animation would only jump, so arrowheads stand on the pipes instead) or
     * 'reduced-motion'; `message` is a sentence for the control. The bus event scene:flow-status carries the
     * same object whenever it changes.
     */
    flowStatus,
    /** Legend of the default pipe colours (overlay "none"): [{key, label, color, cue, cueText, dashed, description}]. */
    pipeLegend: () => pipeLegendFor(themeName, pipes.still),
    /** How one unit is drawn, in sentences for the inspector: library notes plus "ghosted because ...". */
    drawingNotes: (id) => [...plant.drawingNotes(id), ...bundNotes(id)],
    /** What is not to scale in the whole view, in sentences for the legend. */
    globalDrawingNotes: () => [
      `Pipes are drawn ${PIPE_EXAGGERATION} times their nominal bore, the bore that carries the stream at a typical line velocity (liquids ${PIPE_VELOCITY.liquid} m/s, vapours and gases ${PIPE_VELOCITY.gas} m/s, two-phase ${PIPE_VELOCITY.mixed} m/s, conveyed solids ${PIPE_VELOCITY.solid} m/s), but never thinner than ${Math.round(PIPE_R_MIN * 2000)} mm and never wider than ${Math.round(PIPE_R_MAX * 2000)} mm: dosing lines look thicker and the largest gas ducts thinner than they are. From far away a pipe is never drawn thinner than about two pixels.`,
      'Under the mass-flow overlay the pipe width shows the mass flow instead.',
      'The flow dashes show direction; their speed grows with the logarithm of the volume flow and is not the fluid velocity.',
      'Equipment is sized from the simulation results of the scenario. Where a unit is drawn larger than life or simplified (small pumps, parallel trains, tray counts), its own notes say so.',
      'Ghosted equipment and thin broken pipes do not run in this scenario.',
      'The plot plan, pipe routes, racks, roads and buildings are a plausible arrangement made for this view; the simulation does not prescribe them.',
      ...bundNotes(null),
    ],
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
      id: e.id, kind: e.unit.kind, area: e.unit.area, active: e.active, bypassed: e.bypassed, ghost: !e.active, block: e.lu.block, row: e.lu.row, aux: e.lu.aux,
      x: e.lu.x, z: e.lu.z, cx: e.geo.x, cz: e.geo.z, yaw: e.lu.yaw, w: e.geo.w, d: e.geo.d, h: e.geo.h, slot: { w: e.lu.w, d: e.lu.d },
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
      /** Pipes through pipes, equipment or steel in the present scenario (true 3D; should be empty). */
      clashes: () => findPipeClashes(routes, plant.geo(), data.streams, (id) => pipes.styles.get(id)?.radius ?? 0.05, layout),
      /** Build problems of equipment plus violations of the plot-plan rules (separation distances, bund, loading). */
      issues: () => [...plant.issues.map((i) => ({ ...i })), ...siteProblems.map((i) => ({ ...i }))],
      unresolved: () => routes.unresolved ?? [],
      /** The router's inputs as plain JSON (to run routing.js under node). */
      routeArgs: () => {
        const radiusOf = routeRadius(data, state.scenario);
        return {
          units: data.units.map((u) => ({ id: u.id, ins: u.ins, outs: u.outs })),
          streams: data.streams.map((s) => ({ id: s.id, source: s.source, sink: s.sink, role: s.role })),
          layout: { ...layout, units: [...layout.units] }, geo: [...plant.geo()],
          radii: Object.fromEntries(data.streams.map((s) => [s.id, radiusOf(s.id)])),
          gas: [...gas], intakes: [...intakes], small: [...small], solids: [...solids],
        };
      },
      channelUse: () => [...(routes.use ?? [])].map(([id, u]) => ({ id, tiers: u.tiers, spans: u.spans.length })),
      routes: () => [...routes.values()].map((r) => ({ id: r.id, mode: r.mode, points: r.points, terminal: r.terminal })),
      env,
      whenIdle: () => switching.then(flushRefit),
      /** What the hover would pick at a client position (no GPU readback, as while the pointer moves). */
      hoverPick(x, y) { const hit = picker.pick(x, y, 5, false); return hit ? { type: hit.type, id: hit.id } : null; },
      /** {cost: ms a frame costs the page, interval: ms between frames of the flow animation alone}. */
      pace: () => ({ cost: Math.round(frameCost()), interval: Math.round(animationInterval()), paused: tooSlow }),
      /** Pretend that a frame costs `ms` (null: measure again), to see the fast and the slow flow display on any machine. */
      forcePace(ms) { costForced = Number.isFinite(ms) ? ms : null; if (costForced == null) { costs.length = 0; tooSlow = false; syncFlow(); } else judgePace(); wake(); },
      tipFor,
      theme: () => themeName,
      ctx,                                           // lets a test drive the state on any build
      overlayIds: OVERLAYS.map((o) => o.id),
    },
  };

  function dispose() {
    if (disposed) return;
    disposed = true;
    cancelAnimationFrame(raf);
    clearTimeout(napTimer);
    clearTimeout(envTimer);
    clearTimeout(refitTimer);
    clearTimeout(keepClearTimer);
    for (const fn of off) fn();
    themeObserver.disconnect();
    media?.removeEventListener?.('change', applyTheme);
    resizeObserver.disconnect();
    document.removeEventListener('visibilitychange', onVisibility);
    container.removeEventListener('keydown', onKey);
    canvas.removeEventListener('pointerdown', onPointerFocus);
    canvas.removeEventListener('focus', onFocus);
    canvas.removeEventListener('blur', onBlur);
    document.removeEventListener('keydown', onKeyNav, true);
    document.removeEventListener('pointerdown', onPointerNav, true);
    keepClearObserver?.disconnect();
    outliner.dispose();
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
