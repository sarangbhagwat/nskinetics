// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// `Builder`: the canvas an equipment kind is drawn on.
//
// A kind builder adds painted parts (boxes, rods, lathes, pipes, ...) in
// metres; the builder places them through a transform stack and, at the end,
// merges everything into very few meshes:
//
//   body    always drawn (supports, nozzles, platforms, piping)
//   shell   the pressure envelope: drawn normally, removed in a cutaway
//   solid   internals, built lazily the first time the cutaway opens
//   glass   transparent internals (liquids, ghosted enclosures)
//
// `body` and `shell` share ONE mesh: shell triangles are stored last and the
// cutaway only shortens the draw range, so a closed unit is one draw call.
// Vessel shells registered through `shell()` come back in the cutaway as a
// sectioned copy (a wedge removed, cut faces painted) that turns its opening
// towards the camera, so the internals read from any side.
import * as THREE from 'three';
import * as G from './primitives.js';
import { colorOf, surfaceOf, createMaterial, tintEquipment } from './materials.js';
import { Design, clamp, fmtLength } from './design.js';

const IDENTITY = new THREE.Matrix4();
const AXIS_ROT = {
  y: new THREE.Matrix4(),
  x: new THREE.Matrix4().makeRotationZ(-Math.PI / 2),     // lathe axis (+Y) -> +X
  z: new THREE.Matrix4().makeRotationX(Math.PI / 2),      // lathe axis (+Y) -> +Z
};
const AXIS_VEC = { x: new THREE.Vector3(1, 0, 0), y: new THREE.Vector3(0, 1, 0), z: new THREE.Vector3(0, 0, 1) };

function toMatrix(tf) {
  if (tf.isMatrix4) return tf;
  const m = new THREE.Matrix4();
  const e = new THREE.Euler(tf.rx ?? 0, tf.ry ?? 0, tf.rz ?? 0, 'YXZ');
  m.makeRotationFromEuler(e);
  m.setPosition(tf.x ?? 0, tf.y ?? 0, tf.z ?? 0);
  return m;
}

/**
 * Merge painted parts into one geometry with `color` and `aSurf` attributes.
 * Returns the vertex ranges per palette key (for re-theming) and the
 * untinted colour array (for overlays).
 */
function mergeParts(parts, theme, { rgba = false, ao = true } = {}) {
  let nv = 0, ni = 0;
  for (const p of parts) {
    const g = p.geometry;
    if (!g.getAttribute('normal')) g.computeVertexNormals();
    nv += g.getAttribute('position').count;
    ni += g.index ? g.index.count : g.getAttribute('position').count;
  }
  const cs = rgba ? 4 : 3;
  const pos = new Float32Array(nv * 3);
  const nor = new Float32Array(nv * 3);
  const col = new Float32Array(nv * cs);
  const surf = new Uint8Array(nv * 2);
  const idx = nv > 65535 ? new Uint32Array(ni) : new Uint16Array(ni);
  const aoArr = ao ? new Float64Array(nv) : null;      // full precision: setEquipmentTheme repeats this arithmetic exactly
  const ranges = [];
  let v0 = 0, i0 = 0;
  for (const p of parts) {
    const g = p.geometry;
    const gp = g.getAttribute('position');
    const gn = g.getAttribute('normal');
    const n = gp.count;
    pos.set(gp.array.subarray(0, n * 3), v0 * 3);
    nor.set(gn.array.subarray(0, n * 3), v0 * 3);
    const [r, gg, b] = colorOf(p.key, theme);
    const [rough, metal] = p.surf ?? surfaceOf(p.key);
    const shade = p.shade ?? 1;
    for (let v = 0; v < n; v++) {
      const k = v0 + v;
      // Baked contact shading: parts darken slightly towards the ground,
      // which anchors merged equipment without any ambient-occlusion pass.
      let f = shade;
      if (aoArr) {
        const y = gp.array[v * 3 + 1];
        const t = Math.min(1, Math.max(0, y / 1.6));
        const a = 0.78 + 0.22 * t * t * (3 - 2 * t);
        aoArr[k] = a;
        f *= a;
      }
      col[k * cs] = r * f; col[k * cs + 1] = gg * f; col[k * cs + 2] = b * f;
      if (rgba) col[k * cs + 3] = p.alpha ?? 1;
      surf[k * 2] = Math.round(rough * 255); surf[k * 2 + 1] = Math.round(metal * 255);
    }
    if (g.index) {
      const gi = g.index.array;
      for (let i = 0; i < gi.length; i++) idx[i0 + i] = gi[i] + v0;
      i0 += gi.length;
    } else {
      for (let i = 0; i < n; i++) idx[i0 + i] = v0 + i;
      i0 += n;
    }
    ranges.push({ start: v0, count: n, key: p.key, shade });
    v0 += n;
    if (!p.keep) g.dispose();
  }
  const geometry = new THREE.BufferGeometry();
  geometry.setAttribute('position', new THREE.BufferAttribute(pos, 3));
  geometry.setAttribute('normal', new THREE.BufferAttribute(nor, 3));
  geometry.setAttribute('color', new THREE.BufferAttribute(col, cs));
  geometry.setAttribute('aSurf', new THREE.BufferAttribute(surf, 2, true));
  geometry.setIndex(new THREE.BufferAttribute(idx, 1));
  geometry.computeBoundingBox();
  geometry.computeBoundingSphere();
  return { geometry, ranges, base: col.slice(), ao: aoArr };
}

function makeMesh(parts, material, theme, opts) {
  const merged = mergeParts(parts, theme, opts);
  const mesh = new THREE.Mesh(merged.geometry, material);
  mesh.userData.eqRanges = merged.ranges;
  mesh.userData.eqBase = merged.base;
  mesh.userData.eqAO = merged.ao;
  mesh.userData.baseColor = material.color.clone();
  mesh.castShadow = !material.transparent;
  mesh.receiveShadow = !material.transparent;
  return mesh;
}

export class Builder {
  /**
   * @param {object} env  {unit, state, design, theme, detail, options}
   * @param {string} defaultLayer  'body' for the unit, 'solid' for its cutaway
   */
  constructor(env, defaultLayer = 'body') {
    this.env = env;
    this.unit = env.unit;
    this.design = env.design;
    this.hi = env.detail !== 'low';
    this.defaultLayer = defaultLayer;
    this.layers = { body: [], shell: [], solid: [], glass: [] };
    this.stack = [IDENTITY];
    this.shells = [];
    this.ghosts = [];
    this.internalFns = [];
    this.rotors = [];
    this.extras = [];
    this.updaters = [];
    this.ports = { ins: [], outs: [] };
    this.nIns = env.unit?.ins?.length ?? 0;
    this.nOuts = env.unit?.outs?.length ?? 0;
    this.info = {};
    this.notes = [];
    this.api = {};
    this.labelAnchor = null;
    this.themeFns = [];
    this.anchors = {};             // named points (unit coordinates) published as userData.anchors
  }

  /** The theme the unit is painted in now (it follows setEquipmentTheme, also for a cutaway built later). */
  get theme() { return this.env.theme; }

  /**
   * Register fn(theme) for colours this library cannot repaint by itself:
   * materials a kind creates on its own (beacons, liquid surfaces). Parts
   * painted through the builder need nothing: they follow the theme through
   * their colour key (a palette name, a `mixKey`, or a function of the theme).
   */
  onTheme(fn) { this.themeFns.push(fn); return this; }

  // ------------------------------------------------------------ honesty
  /** Add a drawing note for students (once). */
  note(text) {
    if (!this.notes.includes(text)) this.notes.push(text);
    return this;
  }

  /**
   * Clamp a size that comes from the simulation to what can be drawn. When
   * the clamp changes the value, a plain-language note says so: the twin
   * never resizes simulated equipment silently.
   * `what` is the subject of the note ("This tank", "The shell diameter").
   */
  fit(value, lo, hi, what, fmt = fmtLength) {
    const v = clamp(value, lo, hi);
    if (Math.abs(v - value) > 1e-9 * Math.max(1, Math.abs(value))) {
      this.note(v > value
        ? `${what} is drawn at ${fmt(v)} so that it can be seen. The simulation says ${fmt(value)}.`
        : `${what} is drawn at ${fmt(v)}. The simulation says ${fmt(value)}, which is beyond what this model can show.`);
    }
    return v;
  }

  // ------------------------------------------------------------ transforms
  get M() { return this.stack[this.stack.length - 1]; }

  /** Run `fn` with a local frame: a Matrix4 or {x, y, z, rx, ry, rz}. */
  at(tf, fn) {
    this.stack.push(new THREE.Matrix4().multiplyMatrices(this.M, toMatrix(tf)));
    try { return fn(this); } finally { this.stack.pop(); }
  }

  /** Run `fn` in a frame whose origin is `pos` and whose +X runs along `dir` (Y stays up where it can). */
  along(pos, dir, fn) {
    const x = G.vec(dir).clone().normalize();
    const z = Math.abs(x.y) > 0.99 ? new THREE.Vector3(0, 0, 1) : new THREE.Vector3().crossVectors(x, AXIS_VEC.y).normalize();
    const y = new THREE.Vector3().crossVectors(z, x).normalize();
    const p = G.vec(pos);
    const m = new THREE.Matrix4().makeBasis(x, y, z).setPosition(p.x, p.y, p.z);
    return this.at(m, fn);
  }

  /** A point of the current frame in unit coordinates. */
  world(p) { return G.vec(p).clone().applyMatrix4(this.M); }

  /** A direction of the current frame in unit coordinates. */
  worldDir(d) { return G.vec(d).clone().transformDirection(this.M); }

  // ------------------------------------------------------------ detail
  /** Radial segment count for a radius (halved at low detail). */
  seg(r) {
    let s;
    if (r < 0.06) s = 6; else if (r < 0.15) s = 8; else if (r < 0.4) s = 12;
    else if (r < 1) s = 18; else if (r < 2.5) s = 28; else if (r < 6) s = 40; else s = 56;
    return this.hi ? s : Math.max(6, Math.round(s * 0.5));
  }

  // ------------------------------------------------------------ parts
  /**
   * Add a geometry painted with a palette key (or a hex colour).
   * opts: {layer, shade, alpha, ghost} - `ghost` (an opacity) keeps a shell
   * part visible as a translucent enclosure in the cutaway.
   */
  add(geometry, key = 'steel', opts = {}) {
    if (this.M !== IDENTITY) geometry.applyMatrix4(this.M);
    return this.addRaw(geometry, key, opts);
  }

  addRaw(geometry, key, opts = {}) {
    let layer = opts.layer ?? this.defaultLayer;
    if (this.defaultLayer === 'solid' && (layer === 'body' || layer === 'shell')) layer = 'solid';
    const part = { geometry, key, shade: opts.shade, alpha: opts.alpha, surf: opts.surf };
    if (layer === 'shell' && opts.ghost) { part.keep = true; this.ghosts.push({ ...part, alpha: opts.ghost }); }
    this.layers[layer].push(part);
    return this;
  }

  box(x, y, z, w, h, d, key, opts = {}) {
    const g = G.box(w, h, d);
    if (opts.ry) g.rotateY(opts.ry);
    return this.add(g.translate(x, y, z), key, opts);
  }

  /** Vertical cylinder/cone with base centre at (x, y, z). opts: {rTop, seg, open}. */
  cyl(x, y, z, r, h, key, opts = {}) {
    const g = G.cylinder(r, opts.rTop ?? r, h, opts.seg ?? this.seg(Math.max(r, opts.rTop ?? r)), opts.open);
    return this.add(g.translate(x, y, z), key, opts);
  }

  rod(p1, p2, r, key, opts = {}) {
    return this.add(G.rod(p1, p2, r, opts.seg ?? this.seg(r), opts.open, opts.r2 ?? r), key, opts);
  }

  sphere(x, y, z, r, key, opts = {}) {
    return this.add(G.sphere(r, opts.seg ?? this.seg(r)).translate(x, y, z), key, opts);
  }

  /** Torus about `axis` centred at (x, y, z). */
  torus(x, y, z, R, r, key, opts = {}) {
    const g = G.torus(R, r, opts.seg ?? this.seg(R), this.hi ? 6 : 4);
    g.applyMatrix4(AXIS_ROT[opts.axis ?? 'y']);
    return this.add(g.translate(x, y, z), key, opts);
  }

  /** Surface of revolution about `axis` through (x, y, z). */
  lathe(x, y, z, profile, key, opts = {}) {
    const rMax = profile.reduce((m, p) => Math.max(m, p[0]), 0);
    const g = G.lathe(profile, opts.seg ?? this.seg(rMax), opts);
    g.applyMatrix4(AXIS_ROT[opts.axis ?? 'y']);
    return this.add(g.translate(x, y, z), key, opts);
  }

  pipe(points, r, key = 'pipe', opts = {}) {
    return this.add(G.pipe(points, r, { seg: this.seg(r), steps: this.hi ? 4 : 2, ...opts }), key, opts);
  }

  arc(x, y, z, R, a0, a1, r, key, opts = {}) {
    const g = G.arc(R, 0, a0, a1, r, { seg: this.hi ? 6 : 4, ...opts });
    return this.add(g.translate(x, y, z), key, opts);
  }

  frustum(x, y, z, w0, d0, w1, d1, h, key, opts = {}) {
    return this.add(G.frustum(w0, d0, w1, d1, h, opts.ox, opts.oz).translate(x, y, z), key, opts);
  }

  // ------------------------------------------------------------ nozzles
  /** Pipe flange: a short disc of ~1.7 pipe radii centred at `pos`, facing `dir`. */
  flange(pos, dir, r, key = 'flange') {
    const p = G.vec(pos), d = G.vec(dir).clone().normalize();
    const t = Math.max(0.03, r * 0.28);
    return this.rod(p.clone().addScaledVector(d, -t / 2), p.clone().addScaledVector(d, t / 2), r * 1.7, key);
  }

  /** Flanged nozzle stub from `pos` (on a surface) along `dir`; returns the flange face. */
  nozzle(pos, dir, r = 0.1, len = 0.3, key = 'pipe') {
    const p = G.vec(pos), d = G.vec(dir).clone().normalize();
    const end = p.clone().addScaledVector(d, len);
    this.rod(p.clone().addScaledVector(d, -Math.min(0.15, r)), end, r, key);
    this.flange(end.clone().addScaledVector(d, -Math.max(0.015, r * 0.14)), d, r);
    return end;
  }

  /**
   * Chute / conveyor connection for bulk solids: a short square spout from
   * `pos` along `dir` with a bolting frame; returns its open end.
   */
  chute(pos, dir, r = 0.25, len = 0.4, key = 'galvanized') {
    const p = G.vec(pos), d = G.vec(dir).clone().normalize();
    this.along(p, d, () => {
      this.box(len / 2 - 0.05, -r, 0, len + 0.1, 2 * r, 2 * r, key);
      this.box(len - 0.05, -r * 1.22, 0, 0.05, 2.44 * r, 2.44 * r, 'flange');
    });
    return p.clone().addScaledVector(d, len);
  }

  /**
   * Declare the next inlet ('in') or outlet ('out') port: draws a flanged
   * nozzle from `pos` along `dir` and registers the flange face. Returns
   * false (and draws nothing) when the unit has no stream left for it.
   * opts: {r, len, index, stub: false to register a bare point,
   *        medium: 'solids' | 'gas' (default: a pipe connection),
   *        chute: true to draw a square solids spout instead of a round nozzle}
   * A port of bulk solids is published with `medium: 'solids'` and
   * `shape: 'chute'`, so the scene can attach a conveyor instead of a pipe.
   */
  port(type, pos, dir, opts = {}) {
    const list = type === 'in' ? this.ports.ins : this.ports.outs;
    const max = type === 'in' ? this.nIns : this.nOuts;
    let index = opts.index;
    if (index == null) { index = 0; while (list[index]) index++; }
    if (index >= max || list[index]) return false;
    const d = G.vec(dir).clone().normalize();
    const r = opts.r ?? 0.12;
    const medium = opts.medium ?? (opts.chute ? 'solids' : 'fluid');
    const chute = opts.chute ?? (medium === 'solids' && opts.stub !== false);
    const len = opts.len ?? Math.max(0.25, r * 2);
    const end = opts.stub === false ? G.vec(pos).clone() : (chute ? this.chute(pos, d, r, len, opts.key) : this.nozzle(pos, d, r, len, opts.key));
    list[index] = { position: this.world(end), direction: this.worldDir(d), radius: r, medium, shape: opts.shape ?? (medium === 'solids' ? 'chute' : (opts.stub === false ? 'opening' : 'nozzle')) };
    return true;
  }

  /** True while the unit still has an undeclared port of this type. */
  needs(type) {
    const list = type === 'in' ? this.ports.ins : this.ports.outs;
    const max = type === 'in' ? this.nIns : this.nOuts;
    for (let i = 0; i < max; i++) if (!list[i]) return true;
    return false;
  }

  /** Declare every remaining port of a type with `fn(k)` -> {pos, dir, r?, len?} (k = 0, 1, ...). */
  restPorts(type, fn) {
    let k = 0;
    while (this.needs(type) && k < 64) {
      const s = fn(k++);
      this.port(type, s.pos, s.dir, s);
    }
  }

  // ------------------------------------------------------------ shells
  /**
   * Register a sectionable shell with its axis through (x, y, z).
   * `handle.lathe(profile, key)` adds a surface of revolution to the shell
   * layer and remembers it for the cutaway. opts: {axis, gap (rad)}.
   */
  shell(x = 0, y = 0, z = 0, opts = {}) {
    const frame = new THREE.Matrix4().multiplyMatrices(this.M,
      new THREE.Matrix4().makeTranslation(x, y, z).multiply(AXIS_ROT[opts.axis ?? 'y']));
    const sh = { frame, gap: opts.gap ?? 2.0, pieces: [], follow: opts.follow !== false };
    this.shells.push(sh);
    const self = this;
    sh.lathe = function lathe(profile, key = 'steel', o = {}) {
      const rMax = profile.reduce((m, p) => Math.max(m, p[0]), 0);
      const seg = o.seg ?? self.seg(rMax);
      sh.pieces.push({ profile, key, seg, shade: o.shade, rim: o.rim !== false });
      self.addRaw(G.lathe(profile, seg, o).applyMatrix4(frame), key, { layer: 'shell', shade: o.shade });
      return sh;
    };
    return sh;
  }

  /**
   * A cylindrical vessel shell (heads included) standing with its bottom
   * tangent line at (x, y, z). opts: {r, h, top, bottom, axis, key, gap}.
   * Returns {shell, r, h, yBottom, yTop} in the caller's frame (for axis y).
   */
  vessel(x, y, z, opts) {
    const { r, h, top = { kind: 'ellip' }, bottom = { kind: 'ellip' }, key = 'steel' } = opts;
    const sh = this.shell(x, y, z, opts);
    const profile = G.vesselProfile(r, h, top, bottom, this.hi ? 6 : 3);
    sh.lathe(profile, key, opts);
    const db = bottom.depth ?? G.headDepth(r, bottom.kind);
    const dt = top.depth ?? G.headDepth(r, top.kind);
    return { shell: sh, r, h, yBottom: y - db, yTop: y + h + dt, depthBottom: db, depthTop: dt };
  }

  /** Register internals, built on the first `setCutaway(true)`: fn(cutBuilder). */
  internals(fn) {
    this.internalFns.push({ fn, matrix: this.M });
    return this;
  }

  // ------------------------------------------------------------ animation
  /**
   * A rigid rotating part. `fn(rb)` draws it around the pivot (its own
   * origin); it then spins about `axis` at `speed` rad/s while flowing.
   * opts: {axis: 'x'|'y'|'z', speed, always}
   */
  rotor(pivot, opts, fn) {
    const rb = new Builder(this.env, 'body');
    fn(rb);
    const parts = [...rb.layers.body, ...rb.layers.shell, ...rb.layers.solid];
    if (!parts.length) return null;
    const matrix = new THREE.Matrix4().multiplyMatrices(this.M, new THREE.Matrix4().makeTranslation(...G.vec(pivot).toArray()));
    const rotor = { parts, matrix, axis: AXIS_VEC[opts.axis ?? 'y'], speed: opts.speed ?? 2, always: !!opts.always, inner: this.defaultLayer === 'solid' };
    this.rotors.push(rotor);
    return rotor;
  }

  /** Add a ready-made Object3D (instanced internals, animated liquids). */
  object(obj) {
    obj.applyMatrix4(this.M);
    // contract: every mesh carries its base colour; hand-made meshes are left alone by tintEquipment
    obj.traverse((o) => {
      if (!o.isMesh || o.userData.baseColor || !o.material?.color) return;
      o.userData.baseColor = o.material.color.clone();
      if (!o.userData.eqRanges) o.userData.eqNoTint = true;
    });
    this.extras.push(obj);
    return obj;
  }

  /**
   * Instanced copies of one painted geometry (trays, tubes, modules).
   * matrices: Matrix4[]; colors: optional per-instance [r, g, b] multipliers,
   * either an array (the same in both themes) or a function theme -> array
   * (re-evaluated by setEquipmentTheme, e.g. composition colours).
   */
  instanced(geometry, key, matrices, opts = {}) {
    const merged = mergeParts([{ geometry, key, shade: opts.shade, alpha: opts.alpha }], this.theme, { ao: false, rgba: !!opts.glass });
    const material = opts.glass ? this.env.material('glass') : this.env.material('inner');
    const mesh = new THREE.InstancedMesh(merged.geometry, material, matrices.length);
    for (let i = 0; i < matrices.length; i++) mesh.setMatrixAt(i, matrices[i]);
    if (opts.colors) {
      const colors = typeof opts.colors === 'function' ? opts.colors(this.theme) : opts.colors;
      const c = new THREE.Color();
      for (let i = 0; i < matrices.length; i++) mesh.setColorAt(i, c.setRGB(...colors[i]));
      if (typeof opts.colors === 'function') mesh.userData.eqInstanceColors = opts.colors;
    }
    mesh.instanceMatrix.needsUpdate = true;
    mesh.userData.eqRanges = merged.ranges;
    mesh.userData.eqBase = merged.base;
    mesh.userData.baseColor = material.color.clone();
    mesh.userData.eqNoTint = true;
    mesh.castShadow = !opts.glass;
    mesh.frustumCulled = false;       // instances spread far beyond the prototype's bounds
    this.object(mesh);
    this.env.track(mesh);
    return mesh;
  }

  /** Per-frame callback: fn(dt, t, flowing). Keep it cheap. */
  onUpdate(fn) { this.updaters.push(fn); return this; }
}

// --------------------------------------------------------------- assembly
function rotorMesh(rotor, env) {
  const mesh = makeMesh(rotor.parts, env.material(rotor.inner ? 'inner' : 'solid'), env.theme, { ao: false });
  mesh.applyMatrix4(rotor.matrix);
  env.track(mesh);
  return mesh;
}

/** Sectioned copy of a registered shell, opening towards the camera. */
function cutShellMesh(sh, env) {
  const parts = [];
  const phiStart = sh.gap / 2, phiLength = Math.PI * 2 - sh.gap;
  for (const piece of sh.pieces) {
    const seg = Math.max(6, Math.round(piece.seg * phiLength / (Math.PI * 2)));
    parts.push({ geometry: G.lathe(piece.profile, seg, { phiStart, phiLength }), key: piece.key, shade: (piece.shade ?? 1) });
    if (piece.rim) {
      // Wall thickness is exaggerated (it would be ~10 mm) so the cut reads as a section.
      const rMax = piece.profile.reduce((m, p) => Math.max(m, p[0]), 0);
      const t = Math.min(0.12, Math.max(0.03, rMax * 0.035));
      parts.push({ geometry: G.profileRim(piece.profile, phiStart, t), key: 'section' });
      parts.push({ geometry: G.profileRim(piece.profile, phiStart + phiLength, t), key: 'section' });
    }
  }
  const mesh = makeMesh(parts, env.material('inner'), env.theme, { ao: false });
  mesh.matrixAutoUpdate = false;
  mesh.matrix.copy(sh.frame);
  mesh.frustumCulled = false;
  env.track(mesh);
  if (sh.follow && env.options.cutawayFollow !== false) {
    const inv = new THREE.Matrix4(), rot = new THREE.Matrix4(), v = new THREE.Vector3();
    mesh.onBeforeRender = (renderer, scene, camera) => {
      const parent = mesh.parent;
      if (!parent) return;
      inv.multiplyMatrices(parent.matrixWorld, sh.frame).invert();
      if (camera.isOrthographicCamera) v.set(0, 0, 1).transformDirection(camera.matrixWorld).transformDirection(inv);
      else v.setFromMatrixPosition(camera.matrixWorld).applyMatrix4(inv);
      rot.makeRotationY(Math.atan2(v.x, v.z));
      mesh.matrix.multiplyMatrices(sh.frame, rot);
      mesh.matrixWorld.multiplyMatrices(parent.matrixWorld, mesh.matrix);
    };
  }
  return mesh;
}

/**
 * Turn a filled Builder into the THREE.Group of the equipment contract
 * (README section 3).
 */
export function assemble(b, kind, opts = {}) {
  const env = b.env;
  const group = new THREE.Group();
  const content = new THREE.Group();
  content.name = 'content';
  group.add(content);
  group.name = `equipment:${env.unit?.id ?? kind}`;

  const eq = { meshes: [], materials: [], theme: env.theme, tint: null, ghost: false };
  group.userData.eq = eq;

  // --- main mesh: body first, shell last (see file header)
  const bodyParts = b.layers.body;
  const shellParts = b.layers.shell;
  let main = null;
  let shellStart = Infinity;
  if (bodyParts.length + shellParts.length > 0) {
    let bodyIndices = 0;
    for (const p of bodyParts) bodyIndices += p.geometry.index ? p.geometry.index.count : p.geometry.getAttribute('position').count;
    main = makeMesh([...bodyParts, ...shellParts], env.material('solid'), env.theme);
    main.name = 'body';
    shellStart = bodyIndices;
    content.add(main);
    env.track(main);
  }
  const rotorObjs = [];
  for (const r of b.rotors) {
    const mesh = rotorMesh(r, env);
    content.add(mesh);
    rotorObjs.push({ mesh, rotor: r });
  }
  // animated extras (level gauges, beacons) have their own materials; they live in one group so that a
  // ghosted unit can hide them whatever the kind's own code does with their visibility
  const extrasGroup = new THREE.Group();
  extrasGroup.name = 'extras';
  for (const o of b.extras) extrasGroup.add(o);
  content.add(extrasGroup);

  // --- bounds -> footprint centred on X/Z, base on Y = 0
  const bounds = new THREE.Box3();
  content.updateMatrixWorld(true);
  for (const child of [...content.children, ...extrasGroup.children]) {
    if (!child.geometry) continue;
    child.geometry.computeBoundingBox();
    bounds.union(child.geometry.boundingBox.clone().applyMatrix4(child.matrix));
  }
  if (bounds.isEmpty()) bounds.set(new THREE.Vector3(-0.5, 0, -0.5), new THREE.Vector3(0.5, 1, 0.5));
  // a low-detail model takes the envelope of its high-detail twin, so that the
  // footprint, the ports and the anchors are the same at every level of detail
  if (opts.bounds) bounds.copy(opts.bounds);
  eq.bounds = bounds;
  const offset = new THREE.Vector3(-(bounds.min.x + bounds.max.x) / 2, -Math.min(0, bounds.min.y), -(bounds.min.z + bounds.max.z) / 2);
  content.position.copy(offset);
  const w = bounds.max.x - bounds.min.x, d = bounds.max.z - bounds.min.z;
  const height = bounds.max.y + offset.y;

  // --- ports: declared ones, then a visible fallback so the count always matches
  const ports = { ins: [], outs: [] };
  for (const [type, n, list] of [['ins', b.nIns, b.ports.ins], ['outs', b.nOuts, b.ports.outs]]) {
    for (let i = 0; i < n; i++) {
      const p = list[i];
      if (p) {
        ports[type].push({ position: p.position.clone().add(offset), direction: p.direction.clone(), radius: p.radius, medium: p.medium, shape: p.shape });
      } else {
        const sign = type === 'ins' ? -1 : 1;
        const y = Math.min(height * 0.8, 0.8 + 0.5 * i);
        const z = ((i % 3) - 1) * Math.min(d * 0.25, 0.6);
        ports[type].push({ position: new THREE.Vector3(sign * w / 2, y, z), direction: new THREE.Vector3(sign, 0, 0), radius: 0.1, medium: 'fluid', shape: 'nozzle', fallback: true });
      }
    }
  }

  // --- cutaway (lazy)
  const hasCutaway = b.shells.length > 0 || b.internalFns.length > 0 || b.ghosts.length > 0;
  let cut = null;
  let cutOn = false;
  const updaters = [...b.updaters];
  const spinning = rotorObjs.map(({ mesh, rotor }) => ({ mesh, rotor }));

  const themeFns = [...b.themeFns];
  function buildCutaway() {
    env.theme = eq.theme;                 // a cutaway opened after a theme change is built in the current theme
    const cb = new Builder(env, 'solid');
    for (const { fn, matrix } of b.internalFns) cb.at(matrix, () => fn(cb));
    const g = new THREE.Group();
    g.name = 'cutaway';
    for (const sh of b.shells) g.add(cutShellMesh(sh, env));
    if (cb.layers.solid.length) {
      const mesh = makeMesh(cb.layers.solid, env.material('inner'), env.theme, { ao: false });
      mesh.name = 'internals';
      mesh.userData.eqNoTint = true;      // internals keep their own colours under an overlay
      g.add(mesh); env.track(mesh);
    }
    const glassParts = [...cb.layers.glass, ...b.ghosts.map((p) => ({ ...p, geometry: p.geometry.clone() }))];
    if (glassParts.length) {
      const mesh = makeMesh(glassParts, env.material('glass'), env.theme, { ao: false, rgba: true });
      mesh.name = 'glass';
      mesh.userData.eqNoTint = true;
      mesh.renderOrder = 2;
      g.add(mesh); env.track(mesh);
    }
    for (const r of cb.rotors) {
      const mesh = rotorMesh(r, env);
      mesh.userData.eqNoTint = true;
      g.add(mesh);
      spinning.push({ mesh, rotor: r });
    }
    for (const o of cb.extras) g.add(o);
    updaters.push(...cb.updaters);
    themeFns.push(...cb.themeFns);
    Object.assign(b.api, cb.api);
    content.add(g);
    return g;
  }

  function setCutaway(on) {
    on = !!on;
    if (!hasCutaway) return;
    if (on && !cut) {
      cut = buildCutaway();
      // the sectioned shell was not there when the unit was tinted
      if (eq.tint) tintEquipment(group, eq.tint, eq.tintStrength);
    }
    cutOn = on;
    if (cut) cut.visible = on && !eq.ghost;
    if (main) main.geometry.setDrawRange(0, on && !eq.ghost ? shellStart : Infinity);
    group.userData.cutaway = on;
    b.api.onCutaway?.(on);
  }

  let time = 0;
  function update(dt, t, flowing = true) {
    time = t ?? time + dt;
    if (eq.ghost) return;                 // a ghosted (idle, bypassed or veiled) unit shows no motion
    for (const s of spinning) {
      if (!(flowing || s.rotor.always)) continue;
      if (s.rotor.inner && !cutOn) continue;
      s.mesh.rotateOnAxis(s.rotor.axis, s.rotor.speed * dt);
    }
    for (const fn of updaters) fn(dt, time, flowing, cutOn);
  }

  const labelAnchor = b.labelAnchor
    ? b.labelAnchor.clone().add(offset)
    : new THREE.Vector3(0, height + Math.max(0.6, Math.min(2.5, height * 0.08)), 0);
  // named anchors: moved into group coordinates in place (kind APIs keep referring to the same vectors)
  // and mirrored as empty Object3Ds named `anchor:<name>` for scene code that prefers nodes
  const anchors = {};
  for (const [name, p] of Object.entries(b.anchors)) {
    anchors[name] = p.add(offset);
    const node = new THREE.Object3D();
    node.name = `anchor:${name}`;
    node.position.copy(p);
    group.add(node);
  }

  Object.assign(group.userData, {
    unitId: env.unit?.id ?? null,
    kind,
    footprint: { w, d },
    height,
    ports,
    labelAnchor,
    anchors,
    hasCutaway,
    cutaway: false,
    setCutaway,
    info: b.info,
    notes: b.notes,
    designActive: env.design.active,       // false: built without usable design results (idle or bypassed unit)
    hasDesign: env.design.hasDesign,
    onGhost: (on) => {
      setCutaway(cutOn);
      extrasGroup.visible = !on;          // no gauges, beacons or other animated extras on a ghost
    },
  });
  if (spinning.length || updaters.length || b.internalFns.length) group.userData.update = update;
  // kind-specific API (e.g. setFermentorFrame) declared by the builder
  for (const [k, fn] of Object.entries(b.api)) if (k !== 'onCutaway' && k !== 'onTheme') group.userData[k] = fn;
  // called by setEquipmentTheme after the vertex colours are repainted
  group.userData.onTheme = (theme) => {
    env.theme = theme;
    for (const fn of themeFns) fn(theme);
    b.api.onTheme?.(theme);
  };
  group.userData.api = b.api;
  return group;
}

/** Shared construction environment of one unit (materials, tracking). */
export function createEnv(unit, unitState, options = {}) {
  const theme = options.theme === 'dark' ? 'dark' : 'light';
  const detail = options.detail === 'low' ? 'low' : 'high';
  const mats = {};
  const env = {
    unit: unit ?? { id: null, ins: [], outs: [] },
    state: unitState,
    design: new Design(unitState),
    theme, detail, options,
    eq: null,
    tracked: [],
    material(kind) {
      if (!mats[kind]) { mats[kind] = createMaterial(kind); env.materials.push(mats[kind]); }
      return mats[kind];
    },
    materials: [],
    track(mesh) { env.tracked.push(mesh); },
  };
  return env;
}

/** Bind the env's tracking lists to the assembled group's registry. */
export function bindRegistry(group, env) {
  const eq = group.userData.eq;
  eq.meshes = env.tracked;
  eq.materials = env.materials;
}
