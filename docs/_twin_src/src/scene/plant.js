// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// The equipment of the plant: builds every unit with the equipment library,
// places it on its slot of the plot plan, and keeps it in step with the
// scenario (rebuild only what changed), the overlay (tint), the selection
// (emissive lift, cutaway) and the theme.
//
// One bad unit never blanks the plant: a builder that throws is replaced by
// a plain box that honours the same contract (footprint, ports, label
// anchor) and is listed in `plant.issues`.
import * as THREE from 'three';
import {
  buildEquipment, tintEquipment, setGhost, setEquipmentTheme, disposeEquipment, bestUnitState,
} from '../equipment/index.js';

// What the library sizes a unit from (design.js and the kind builders):
// design results, class-specific extras, power, duty and the feed rate.
// Rounded so numerically irrelevant differences do not force a rebuild.
const sigCache = new WeakMap();
const round = (k, v) => (typeof v === 'number' ? Number(v.toPrecision(4)) : v);
function signature(st) {
  if (!st) return 'none';
  let s = sigCache.get(st);
  if (s === undefined) {
    s = JSON.stringify([st.design, st.extra, st.power, st.duty, st.F_mass_in], round);
    sigCache.set(st, s);
  }
  return s;
}

// Short stable hash of a signature (cyrb53), so the table of measured outlines stays small.
function hash(str) {
  let h1 = 0xdeadbeef, h2 = 0x41c6ce57;
  for (let i = 0; i < str.length; i++) {
    const c = str.charCodeAt(i);
    h1 = Math.imul(h1 ^ c, 2654435761); h2 = Math.imul(h2 ^ c, 1597334677);
  }
  h1 = Math.imul(h1 ^ (h1 >>> 16), 2246822507) ^ Math.imul(h2 ^ (h2 >>> 13), 3266489909);
  h2 = Math.imul(h2 ^ (h2 >>> 16), 2246822507) ^ Math.imul(h1 ^ (h1 >>> 13), 3266489909);
  return (4294967296 * (2097151 & h2) + (h1 >>> 0)).toString(36);
}
const keyOf = (unitId, state) => `${unitId}|${hash(signature(state))}`;

const SLOT_ALLOWANCE = 0.04;         // m added to every envelope: rounding of the design signature
// Outline of a unit built from one design: `${unitId}|${hash of the signature}` -> {w, d, h}, and
// `${unitId}|extra|${detail}` -> what the full detail adds. Measuring means building every unit
// in every distinct design, which took most of the start-up time; so the table is computed at
// build time (tools/gen_envelopes.mjs) and loaded with `preloadEnvelopes`. Whatever is not in
// the table (the data or the library changed since) is measured here as before.
const measured = new Map();
const stats = { preloaded: 0, hits: 0, built: 0 };

/** Load outlines computed at build time: {key: [w, d, h]}. */
export function preloadEnvelopes(entries) {
  for (const [key, v] of Object.entries(entries ?? {})) {
    if (Array.isArray(v) && v.length === 3 && v.every((x) => Number.isFinite(x)) && !measured.has(key)) { measured.set(key, { w: v[0], d: v[1], h: v[2] }); stats.preloaded += 1; }
  }
}

/** Everything measured so far, as {key: [w, d, h]} (what the generator writes). */
export function envelopeEntries() {
  const round = (x) => Math.round(x * 1e4) / 1e4;
  return Object.fromEntries([...measured].sort((a, b) => (a[0] < b[0] ? -1 : 1)).map(([k, m]) => [k, [round(m.w), round(m.d), round(m.h)]]));
}

/** {preloaded, hits, built}: outlines taken from the table and built at run time. */
export const envelopeStats = () => ({ ...stats });

function fallbackEquipment(unit, error) {
  const group = new THREE.Group();
  const material = new THREE.MeshStandardMaterial({ color: 0x9aa7b1, roughness: 0.7, metalness: 0.1 });
  const mesh = new THREE.Mesh(new THREE.BoxGeometry(2.4, 2.4, 2.4), material);
  mesh.position.y = 1.2;
  mesh.castShadow = true; mesh.receiveShadow = true;
  group.add(mesh);
  const port = (sign, i) => ({ position: new THREE.Vector3(sign * 1.2, 0.8 + 0.4 * (i % 3), ((i % 3) - 1) * 0.6), direction: new THREE.Vector3(sign, 0, 0) });
  Object.assign(group.userData, {
    unitId: unit.id, kind: 'generic', footprint: { w: 2.4, d: 2.4 }, height: 2.4,
    ports: { ins: unit.ins.map((_, i) => port(-1, i)), outs: unit.outs.map((_, i) => port(1, i)) },
    labelAnchor: new THREE.Vector3(0, 3.2, 0), setCutaway() {}, fallback: true, fallbackMaterial: material, error,
  });
  return group;
}

export class Plant {
  /**
   * @param {object} data   ctx.data
   * @param {object} opts   {theme: 'light'|'dark', detail: 'high'|'low'}
   */
  constructor(data, { theme = 'light', detail = 'high' } = {}) {
    this.data = data;
    this.theme = theme;
    this.detail = detail;
    this.group = new THREE.Group();
    this.group.name = 'equipment';
    this.entries = new Map();
    this.issues = [];
    this.layout = null;
    this.scenario = null;
    this.animated = [];
    this.fermentorFrame = null;
    this.cutawayId = null;
    this.palette = null;
  }

  /** The state a unit is drawn from, and whether it runs in the scenario. */
  stateFor(id, scenario) {
    const own = this.data.unitState(id, scenario);
    // A unit the simulation bypasses (extra.bypassed: no design, no cost, the
    // feed passes straight through) does not run any more than an inactive one.
    const active = !!own && own.active !== false && own.extra?.bypassed !== true;
    if (active) return { state: own, active, from: scenario };
    // an idle unit is drawn (ghosted) at the size it has where it runs
    const state = bestUnitState(this.data.raw, id, scenario) ?? own;
    let from = null;
    for (const sc of this.data.scenarioIds) { if (this.data.unitState(id, sc) === state) { from = sc; break; } }
    return { state, active, from, bypassed: own?.extra?.bypassed === true };
  }

  /**
   * What a viewer should know about how a unit is drawn: the notes of the
   * equipment library ("drawn 1.46x larger", "72 of 74 trays") and the
   * scene's own (ghosted because idle or bypassed, and where its size is from).
   * @returns {string[]}
   */
  drawingNotes(id) {
    const e = this.entries.get(id);
    if (!e) return [];
    const notes = [];
    if (!e.active) {
      const where = e.from && e.from !== this.scenario ? ` Its size is taken from scenario ${this.data.raw?.scenarios?.[e.from]?.label ?? e.from}, where it runs.` : ' The simulation gives no size for it; it is drawn at a typical size.';
      notes.push(e.bypassed
        ? `Ghosted: bypassed in this scenario. The feed passes straight through and nothing is processed, so no internals, liquid or motion are shown.${where}`
        : `Ghosted: idle in this scenario (no flow).${where}`);
    }
    if (e.group.userData.fallback) notes.push('Drawn as a plain box: this unit could not be built from its data.');
    for (const n of e.group.userData.notes ?? e.group.userData.eq?.notes ?? []) if (typeof n === 'string' && n) notes.push(n);
    return notes;
  }

  safeBuild(unit, state, detail) {
    try {
      const g = buildEquipment(unit, state, { theme: this.theme, detail });
      const ud = g.userData;
      if (!ud.footprint || !(ud.footprint.w > 0) || !(ud.footprint.d > 0) || !ud.ports) throw new Error('builder returned no footprint/ports');
      return g;
    } catch (err) {
      if (!this.issues.some((i) => i.unit === unit.id && i.type === 'build')) this.issues.push({ unit: unit.id, kind: unit.kind, type: 'build', message: String(err?.message ?? err) });
      return fallbackEquipment(unit, err);
    }
  }

  /**
   * Footprint envelope of every unit over all scenarios (the plot plan must
   * not depend on the scenario). Builds are low detail, de-duplicated by
   * design signature and time-sliced: `tick()` is awaited every ~12 ms.
   *
   * The scene shows the units at `this.detail`, where ladders, platforms and
   * nozzles can stick out a little further than the low-detail outline. That
   * allowance is measured once per unit (one extra build at full detail) and
   * added to the envelope; `build()` reports any unit that still outgrows
   * its slot as an issue.
   */
  async measureEnvelopes(tick) {
    const sizes = new Map();
    let t0 = performance.now();
    const outline = (unit, state, detail) => {
      const g = this.safeBuild(unit, state, detail);
      const m = { w: g.userData.footprint.w, d: g.userData.footprint.d, h: g.userData.height };
      this.disposeGroup(g);
      return m;
    };
    for (const unit of this.data.units) {
      let w = 0, d = 0, h = 0;
      const seen = new Set();
      for (const sc of this.data.scenarioIds) {
        const { state } = this.stateFor(unit.id, sc);
        const key = keyOf(unit.id, state);
        if (seen.has(key)) continue;
        seen.add(key);
        let m = measured.get(key);
        if (m) stats.hits += 1;
        else {
          m = outline(unit, state, 'low');
          measured.set(key, m);
          stats.built += 1;
          if (tick && performance.now() - t0 > 12) { await tick(); t0 = performance.now(); }
        }
        w = Math.max(w, m.w); d = Math.max(d, m.d); h = Math.max(h, m.h);
      }
      const extraKey = `${unit.id}|extra|${this.detail}`;
      let extra = measured.get(extraKey);
      if (!extra) {
        extra = { w: 0, d: 0, h: 0 };
        if (this.detail !== 'low') {
          const { state } = this.stateFor(unit.id, this.data.scenarioIds[0]);
          const lo = measured.get(keyOf(unit.id, state)), hi = outline(unit, state, this.detail);
          stats.built += 1;
          extra = { w: Math.max(0, hi.w - lo.w), d: Math.max(0, hi.d - lo.d), h: Math.max(0, hi.h - lo.h) };
        }
        measured.set(extraKey, extra);
      }
      sizes.set(unit.id, { w: w + 1.2 * extra.w + SLOT_ALLOWANCE, d: d + 1.2 * extra.d + SLOT_ALLOWANCE, h: h + extra.h });
    }
    return sizes;
  }

  disposeGroup(g) {
    if (g.userData.fallback) {
      g.traverse((o) => { o.geometry?.dispose(); o.material?.dispose?.(); });
    } else disposeEquipment(g);
    g.removeFromParent();
  }

  setLayout(layout) { this.layout = layout; }

  /**
   * Build (first call) or update (later calls) the equipment for a scenario.
   * @returns {Promise<string[]>} ids of the units that were (re)built
   */
  async build(scenario, tick) {
    this.scenario = scenario;
    const changed = [];
    let t0 = performance.now();
    for (const unit of this.data.units) {
      const lu = this.layout.units.get(unit.id);
      if (!lu) continue;
      const { state, active, from, bypassed } = this.stateFor(unit.id, scenario);
      const sig = signature(state);
      let e = this.entries.get(unit.id);
      if (!e) {
        e = { id: unit.id, unit, lu, group: null, sig: null, active, box: new THREE.Box3(), anchor: new THREE.Vector3(),
          tint: null, hover: false, selected: false, highlighted: false, dimmed: false };
        this.entries.set(unit.id, e);
      }
      e.active = active; e.from = from; e.bypassed = !!bypassed;
      if (e.sig !== sig || !e.group) {
        if (e.group) this.disposeGroup(e.group);
        const g = this.safeBuild(unit, state, this.detail);
        // Centred along the row; across it the unit stands at the front of its
        // slot (the side of its pipe way), so a unit that is smaller in this
        // scenario than the slot keeps short pipes and its pumps close by.
        const depth = lu.yaw % 2 === 1 ? g.userData.footprint.w : g.userData.footprint.d;
        g.position.set(lu.x, 0, lu.z + (lu.front ?? 0) * Math.max(0, lu.d - depth) / 2);
        g.rotation.y = lu.yaw * Math.PI / 2;
        g.updateMatrixWorld(true);
        this.group.add(g);
        e.group = g; e.sig = sig;
        this.refreshGeometry(e);
        if ((e.geo.w > lu.w + 0.05 || e.geo.d > lu.d + 0.05) && !this.issues.some((i) => i.unit === unit.id && i.type === 'slot')) {
          this.issues.push({ unit: unit.id, kind: unit.kind, type: 'slot',
            message: `footprint ${e.geo.w.toFixed(2)} x ${e.geo.d.toFixed(2)} m outgrows its plot slot ${lu.w.toFixed(2)} x ${lu.d.toFixed(2)} m in scenario ${scenario}` });
        }
        e.applied = null;
        changed.push(unit.id);
        if (this.cutawayId === unit.id) g.userData.setCutaway?.(true);
        if (this.fermentorFrame && g.userData.setFermentorFrame) g.userData.setFermentorFrame(this.fermentorFrame);
        if (tick && performance.now() - t0 > 14) { await tick(changed.length, this.data.units.length); t0 = performance.now(); }
      }
      this.applyVisual(e);
    }
    this.animated = [...this.entries.values()].filter((e) => typeof e.group.userData.update === 'function');
    return changed;
  }

  /** World-space outline, ports and label anchor of a freshly built unit. */
  refreshGeometry(e) {
    const ud = e.group.userData, lu = e.lu;
    const odd = lu.yaw % 2 === 1;
    const w = odd ? ud.footprint.d : ud.footprint.w, d = odd ? ud.footprint.w : ud.footprint.d;
    const m = e.group.matrixWorld;
    const tp = (v) => { const p = v.clone().applyMatrix4(m); return [p.x, p.y, p.z]; };
    const td = (v) => { const p = v.clone().transformDirection(m); return [p.x, p.y, p.z]; };
    const x = e.group.position.x, z = e.group.position.z;
    e.geo = {
      x, z, w, d, h: ud.height,
      ports: {
        ins: (ud.ports.ins ?? []).map((p) => ({ p: tp(p.position), d: td(p.direction), medium: p.medium ?? 'fluid', shape: p.shape ?? 'nozzle' })),
        outs: (ud.ports.outs ?? []).map((p) => ({ p: tp(p.position), d: td(p.direction), medium: p.medium ?? 'fluid', shape: p.shape ?? 'nozzle' })),
      },
    };
    e.box.min.set(x - w / 2, 0, z - d / 2);
    e.box.max.set(x + w / 2, ud.height, z + d / 2);
    e.anchor.copy(ud.labelAnchor ?? new THREE.Vector3(0, ud.height + 1, 0)).applyMatrix4(m);
  }

  /** unit id -> world geometry, as the router wants it */
  geo() {
    const out = new Map();
    for (const e of this.entries.values()) out.set(e.id, e.geo);
    return out;
  }

  // ------------------------------------------------------------ appearance
  setPalette(palette) { this.palette = palette; for (const e of this.entries.values()) this.applyVisual(e, true); }

  materialsOf(e) {
    const ud = e.group.userData;
    return ud.fallback ? [ud.fallbackMaterial] : (ud.eq?.materials ?? []);
  }

  /**
   * Push the combined state of one unit to its meshes: ghost (idle in the
   * scenario), tint (overlay value, or the dim colour while another set is
   * highlighted) and emissive lift (selected / hovered / highlighted).
   */
  applyVisual(e, force = false) {
    const p = this.palette;
    const ghost = !e.active || !!e.veiled;
    const tint = e.dimmed ? p?.dim ?? null : e.tint;
    const strength = e.dimmed ? 0.92 : 0.85;
    const emissive = e.selected ? p?.selectEmissive : e.hover ? p?.hoverEmissive : e.highlighted ? p?.highlightEmissive : 0;
    const key = `${ghost}|${tint == null ? '-' : (tint.getHex ? tint.getHex() : tint)}|${strength}|${emissive ?? 0}`;
    if (!force && e.applied === key) return;
    const prev = e.applied ? e.applied.split('|') : null;
    e.applied = key;
    const g = e.group, ud = g.userData;
    if (ud.fallback) {
      const m = ud.fallbackMaterial;
      m.color.set(tint ?? 0x9aa7b1);
      m.transparent = ghost; m.opacity = ghost ? 0.22 : 1; m.depthWrite = !ghost;
      m.emissive.set(emissive ?? 0);
      m.needsUpdate = true;
      return;
    }
    if (force || !prev || prev[0] !== String(ghost)) setGhost(g, ghost);
    if (force || !prev || prev[1] !== key.split('|')[1] || prev[2] !== String(strength)) tintEquipment(g, tint ?? null, strength);
    for (const m of this.materialsOf(e)) m.emissive?.set(emissive ?? 0);
  }

  /** `colorOf(unitId)` -> colour (hex string / number / THREE.Color) or null for the unit's own colours. */
  setTints(colorOf) {
    const c = new THREE.Color();
    for (const e of this.entries.values()) {
      const v = colorOf ? colorOf(e.id) : null;
      e.tint = v == null ? null : c.set(v).clone();
      this.applyVisual(e);
    }
  }

  /**
   * Emphasise a set of units and dim the rest. `active` false clears it; an
   * active highlight with no units (streams only) dims every unit.
   */
  setHighlight(ids, active = !!ids?.size) {
    for (const e of this.entries.values()) {
      const inSet = !!active && !!ids?.has(e.id);
      e.highlighted = inSet;
      e.dimmed = !!active && !inSet;
      this.applyVisual(e);
    }
  }

  /** Ghost a set of running units for a while (they stand in the line of sight of an isolated unit). */
  setVeil(ids) {
    for (const e of this.entries.values()) {
      const on = !!ids?.has(e.id);
      if (!!e.veiled !== on) { e.veiled = on; this.applyVisual(e); }
    }
  }

  /** The unit the fermentation lab plays its batch in (the first one that takes frames), or null. */
  fermentorId() {
    for (const e of this.entries.values()) if (typeof e.group.userData.setFermentorFrame === 'function') return e.id;
    return null;
  }

  setFlag(flag, id) {
    for (const e of this.entries.values()) {
      const on = e.id === id;
      if (e[flag] !== on) { e[flag] = on; this.applyVisual(e); }
    }
  }

  setTheme(theme, palette) {
    this.theme = theme;
    this.palette = palette;
    for (const e of this.entries.values()) {
      if (!e.group.userData.fallback) setEquipmentTheme(e.group, theme);
      this.applyVisual(e, true);
      // Some colours (liquids coloured from the composition) are baked for the theme when a unit is
      // built: mark the unit so the next build() makes it afresh and both themes look the same.
      e.sig = null;
    }
  }

  /** Open the cutaway of one unit (and close the previous one). */
  setCutaway(id) {
    if (this.cutawayId === id) return false;
    const prev = this.entries.get(this.cutawayId);
    try { prev?.group.userData.setCutaway?.(false); } catch (err) { console.warn('[scene] cutaway', err); }
    this.cutawayId = id ?? null;
    const e = this.entries.get(id);
    try { e?.group.userData.setCutaway?.(true); } catch (err) { console.warn('[scene] cutaway', err); }
    this.animated = [...this.entries.values()].filter((x) => typeof x.group.userData.update === 'function');
    return true;
  }

  /** Forward a fermentation-lab frame to every fermentor (null: back to steady state). */
  setFermentorFrame(frame) {
    this.fermentorFrame = frame ?? null;
    let any = false;
    for (const e of this.entries.values()) {
      const fn = e.group.userData.setFermentorFrame;
      if (typeof fn !== 'function') continue;
      try { fn(frame ?? null); any = true; } catch (err) { console.warn('[scene] fermentor frame', err); }
    }
    return any;
  }

  /** Per-frame animation of agitators, drums, fans. Idle units stand still. */
  update(dt, t, flowing) {
    for (const e of this.animated) {
      try { e.group.userData.update(dt, t, flowing && e.active); } catch (err) {
        console.warn('[scene] update', e.id, err);
        this.animated = this.animated.filter((x) => x !== e);       // a broken animation is dropped, not retried every frame
      }
    }
  }

  dispose() {
    for (const e of this.entries.values()) if (e.group) this.disposeGroup(e.group);
    this.entries.clear();
    this.group.removeFromParent();
  }
}
