// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Pipe meshes. All ~190 pipes are TWO draw calls: one merged mesh of the
// flowing pipes and one of the idle (zero-flow, translucent) ones. Per
// vertex: colour, the arc length along the pipe and its flow speed. The
// shader does the rest:
//
//   * flow animation: comet-shaped dashes travel along the arc length in the
//     flow direction (bright head, fading tail, so the direction reads even
//     on a paused frame); they fade out when a dash is smaller than a pixel;
//   * visibility: a pipe never gets thinner than ~1.2 px on screen (the tube
//     is inflated along its radial offsets in the vertex shader), so the
//     piping still reads as lines from the plant overview;
//   * still mode (the animation cannot run: slow renderer, reduced motion):
//     the dashes stand still and arrowheads along every run show the flow
//     direction instead. They are a third mesh that is only drawn then, and
//     grow with the pipe so that they never get smaller than a few pixels.
//
// Picking is analytic (ray against the pipe centrelines), which is cheaper
// and more forgiving than ray casting thin tubes.
import * as THREE from 'three';
import { PIPE_SIDES, DASH_PERIOD } from './constants.js';

const N = PIPE_SIDES;
const MIN_PX_SOLID = 1.15, MIN_PX_IDLE = 0.7;      // least half-width of a pipe on screen, px
const _a = new THREE.Vector3(), _b = new THREE.Vector3(), _c = new THREE.Vector3(), _d = new THREE.Vector3();
const _col = new THREE.Color();
// Arrowheads of the still mode, in pipe radii: half-width of the base and length; one about every ARROW_EVERY metres of a straight run.
const ARROW_BASE = 2.8, ARROW_LEN = 6.6, ARROW_EVERY = 30;

// ----------------------------------------------------------------- shader
function patch(material, uniforms, minPx) {
  const own = { uMinPx: { value: minPx } };
  material.onBeforeCompile = (shader) => {
    Object.assign(shader.uniforms, uniforms, own);
    shader.vertexShader = shader.vertexShader
      .replace('#include <common>', `#include <common>
attribute vec3 aOffset;
attribute vec4 aFlow;
uniform float uTime, uPx, uMinPx, uPeriod;
varying vec3 vFlow;`)
      .replace('#include <begin_vertex>', `#include <begin_vertex>
{
  vec4 twC = modelViewMatrix * vec4(position - aOffset * aFlow.w, 1.0);
  float twWant = uMinPx * uPx * max(0.0, -twC.z);
  transformed += aOffset * max(0.0, twWant - aFlow.w);
}
vFlow = vec3(aFlow.x / uPeriod, fract(uTime * aFlow.y / uPeriod), aFlow.z);`);
    shader.fragmentShader = shader.fragmentShader
      .replace('#include <common>', `#include <common>
uniform vec3 uDash, uBand;
uniform float uFlowOn, uDashGlow, uDashMix, uPeriod;
varying vec3 vFlow;`)
      .replace('#include <color_fragment>', `#include <color_fragment>
// vFlow.z carries the cues of the pipe as bits: 1 flow dashes, 2 rings (utility), 4 broken line (no flow)
float twBits = floor(vFlow.z + 0.5);
float twDash = mod(twBits, 2.0), twRing = mod(floor(twBits / 2.0), 2.0), twGap = mod(floor(twBits / 4.0), 2.0);
float twM = vFlow.x * uPeriod;                       // metres along the pipe
float twFine = 1.0 - smoothstep(0.1, 0.36, fwidth(vFlow.x));
if (twGap > 0.5 && fract(twM / 1.5) > 0.62 && fwidth(twM / 1.5) < 0.3) discard;
float twRingAmt = twRing * (1.0 - step(0.2, fract(twM / 2.2))) * (1.0 - smoothstep(0.12, 0.4, fwidth(twM / 2.2)));
diffuseColor.rgb = mix(diffuseColor.rgb, uBand, twRingAmt * 0.82);
float twPh = fract(vFlow.x - vFlow.y);
float twAmt = smoothstep(0.12, 0.42, twPh) * (1.0 - smoothstep(0.42, 0.5, twPh))
  * twDash * uFlowOn * twFine * (1.0 - twRingAmt);
diffuseColor.rgb = mix(diffuseColor.rgb, uDash, twAmt * uDashMix);`)
      .replace('#include <emissivemap_fragment>', `#include <emissivemap_fragment>
totalEmissiveRadiance += uDash * twAmt * uDashGlow;`);
  };
  material.customProgramCacheKey = () => 'twin-pipe-2';
  material.userData.own = own;
  return material;
}

// ----------------------------------------------------------- geometry writer
class Writer {
  constructor(nVerts, nIndex) {
    this.pos = new Float32Array(nVerts * 3);
    this.nor = new Float32Array(nVerts * 3);
    this.off = new Float32Array(nVerts * 3);
    this.col = new Float32Array(nVerts * 3);
    this.flow = new Float32Array(nVerts * 4);
    this.idx = new Uint32Array(nIndex);
    this.v = 0; this.i = 0;
    this.r = 0; this.g = 0; this.b = 0; this.speed = 0; this.flag = 0; this.radius = 0.1;
  }

  vert(px, py, pz, nx, ny, nz, ox, oy, oz, s) {
    const v = this.v++;
    this.pos[v * 3] = px; this.pos[v * 3 + 1] = py; this.pos[v * 3 + 2] = pz;
    this.nor[v * 3] = nx; this.nor[v * 3 + 1] = ny; this.nor[v * 3 + 2] = nz;
    this.off[v * 3] = ox; this.off[v * 3 + 1] = oy; this.off[v * 3 + 2] = oz;
    this.col[v * 3] = this.r; this.col[v * 3 + 1] = this.g; this.col[v * 3 + 2] = this.b;
    this.flow[v * 4] = s; this.flow[v * 4 + 1] = this.speed; this.flow[v * 4 + 2] = this.flag; this.flow[v * 4 + 3] = this.radius;
    return v;
  }

  tri(a, b, c) { this.idx[this.i++] = a; this.idx[this.i++] = b; this.idx[this.i++] = c; }
}

const tubeVerts = (n) => n * N + 2 * (N + 1);
const tubeIndex = (n) => (n - 1) * N * 6 + 2 * N * 3;
const CONE_VERTS = 2 * N + 1 + N, CONE_INDEX = N * 3 + N * 3;

/**
 * Extrude a mitred tube along an axis-parallel polyline. At a bend the ring
 * lies in the bisecting plane, so the two legs meet without a gap or an
 * extra elbow mesh; smooth normals make it read as a bend.
 */
function writeTube(w, pts, r, s0, duct = false) {
  const n = pts.length;
  const u = [];                                   // unit radial offsets of the running cross-section
  _a.set(pts[1][0] - pts[0][0], pts[1][1] - pts[0][1], pts[1][2] - pts[0][2]).normalize();
  _b.set(0, 1, 0);
  if (Math.abs(_a.y) > 0.9) _b.set(1, 0, 0);
  _c.crossVectors(_a, _b).normalize();            // first radial axis
  _d.crossVectors(_a, _c).normalize();            // second radial axis
  for (let k = 0; k < N; k++) {
    const t = (k / N) * Math.PI * 2;
    // a duct is the same ring with its diagonal points pushed out to the corners of a square
    const f = duct && k % 2 === 1 ? Math.SQRT2 : 1;
    u.push(new THREE.Vector3().addScaledVector(_c, Math.cos(t) * f).addScaledVector(_d, Math.sin(t) * f));
  }
  const dA = new THREE.Vector3(), dB = new THREE.Vector3(), m = new THREE.Vector3(), o = new THREE.Vector3();
  let s = s0;
  const base = w.v;
  w.radius = r;
  for (let i = 0; i < n; i++) {
    const p = pts[i];
    if (i > 0) { dA.set(p[0] - pts[i - 1][0], p[1] - pts[i - 1][1], p[2] - pts[i - 1][2]); s += dA.length(); dA.normalize(); }
    if (i < n - 1) dB.set(pts[i + 1][0] - p[0], pts[i + 1][1] - p[1], pts[i + 1][2] - p[2]).normalize();
    const bend = i > 0 && i < n - 1;
    if (bend) m.addVectors(dA, dB);
    const denom = bend ? dA.dot(m) : 1;
    for (let k = 0; k < N; k++) {
      o.copy(u[k]);
      if (bend && denom > 0.05) o.addScaledVector(dA, -u[k].dot(m) / denom);
      const len = o.length();
      w.vert(p[0] + o.x * r, p[1] + o.y * r, p[2] + o.z * r, o.x / len, o.y / len, o.z / len, o.x, o.y, o.z, s);
      if (bend) { const keep = u[k].length(); u[k].copy(o).addScaledVector(dB, -o.dot(dB)).setLength(keep); }
    }
  }
  for (let i = 0; i < n - 1; i++) {
    for (let k = 0; k < N; k++) {
      const a = base + i * N + k, b = base + i * N + ((k + 1) % N);
      const c = a + N, d = b + N;
      w.tri(a, b, c); w.tri(b, d, c);
    }
  }
  // end caps
  for (const end of [0, n - 1]) {
    const p = pts[end], q = pts[end === 0 ? 1 : n - 2];
    _a.set(p[0] - q[0], p[1] - q[1], p[2] - q[2]).normalize();
    const sEnd = end === 0 ? s0 : s;
    const centre = w.vert(p[0], p[1], p[2], _a.x, _a.y, _a.z, 0, 0, 0, sEnd);
    const ring = w.v;
    for (let k = 0; k < N; k++) {
      const src = base + end * N + k;
      w.vert(w.pos[src * 3], w.pos[src * 3 + 1], w.pos[src * 3 + 2], _a.x, _a.y, _a.z, w.off[src * 3], w.off[src * 3 + 1], w.off[src * 3 + 2], sEnd);
    }
    for (let k = 0; k < N; k++) {
      const a = ring + k, b = ring + ((k + 1) % N);
      if (end === 0) w.tri(centre, b, a); else w.tri(centre, a, b);
    }
  }
  return s - s0;
}

/** Arrow head of a boundary stream: base at `p`, tip at p + dir * len. */
function writeCone(w, p, dir, rBase, len) {
  _a.set(dir[0], dir[1], dir[2]).normalize();
  _b.set(0, 1, 0);
  if (Math.abs(_a.y) > 0.9) _b.set(1, 0, 0);
  _c.crossVectors(_a, _b).normalize();
  _d.crossVectors(_a, _c).normalize();
  const flag = w.flag; w.flag = 0;
  const base = w.v;
  const slope = rBase / len;
  for (let k = 0; k < N; k++) {
    const t = (k / N) * Math.PI * 2, cx = Math.cos(t), sx = Math.sin(t);
    const ox = _c.x * cx + _d.x * sx, oy = _c.y * cx + _d.y * sx, oz = _c.z * cx + _d.z * sx;
    const nx = ox + _a.x * slope, ny = oy + _a.y * slope, nz = oz + _a.z * slope, nl = Math.hypot(nx, ny, nz);
    w.vert(p[0] + ox * rBase, p[1] + oy * rBase, p[2] + oz * rBase, nx / nl, ny / nl, nz / nl, 0, 0, 0, 0);
    w.vert(p[0] + _a.x * len, p[1] + _a.y * len, p[2] + _a.z * len, nx / nl, ny / nl, nz / nl, 0, 0, 0, 0);
  }
  for (let k = 0; k < N; k++) {
    const a = base + k * 2, b = base + ((k + 1) % N) * 2;
    w.tri(a, b, a + 1);
  }
  const centre = w.vert(p[0], p[1], p[2], -_a.x, -_a.y, -_a.z, 0, 0, 0, 0);
  const ring = w.v;
  for (let k = 0; k < N; k++) w.vert(w.pos[(base + k * 2) * 3], w.pos[(base + k * 2) * 3 + 1], w.pos[(base + k * 2) * 3 + 2], -_a.x, -_a.y, -_a.z, 0, 0, 0, 0);
  for (let k = 0; k < N; k++) w.tri(centre, ring + ((k + 1) % N), ring + k);
  w.flag = flag;
}

/**
 * Arrowhead around the pipe axis, its middle at `p`, pointing along `dir`.
 * Its vertices are offsets from `p` in pipe radii (w.radius), so the vertex
 * shader that keeps a thin pipe visible scales the arrowhead with it.
 */
function writeArrow(w, p, dir) {
  _a.set(dir[0], dir[1], dir[2]).normalize();
  _b.set(0, 1, 0);
  if (Math.abs(_a.y) > 0.9) _b.set(1, 0, 0);
  _c.crossVectors(_a, _b).normalize();
  _d.crossVectors(_a, _c).normalize();
  const r = w.radius, half = ARROW_LEN / 2, slope = ARROW_BASE / ARROW_LEN;
  const vert = (ox, oy, oz, nx, ny, nz) => w.vert(p[0] + ox * r, p[1] + oy * r, p[2] + oz * r, nx, ny, nz, ox, oy, oz, 0);
  const base = w.v;
  for (let k = 0; k < N; k++) {
    const t = (k / N) * Math.PI * 2, cx = Math.cos(t), sx = Math.sin(t);
    const ux = _c.x * cx + _d.x * sx, uy = _c.y * cx + _d.y * sx, uz = _c.z * cx + _d.z * sx;
    const nx = ux + _a.x * slope, ny = uy + _a.y * slope, nz = uz + _a.z * slope, nl = Math.hypot(nx, ny, nz);
    vert(ux * ARROW_BASE - _a.x * half, uy * ARROW_BASE - _a.y * half, uz * ARROW_BASE - _a.z * half, nx / nl, ny / nl, nz / nl);
    vert(_a.x * half, _a.y * half, _a.z * half, nx / nl, ny / nl, nz / nl);
  }
  for (let k = 0; k < N; k++) {
    const a = base + k * 2, b = base + ((k + 1) % N) * 2;
    w.tri(a, b, a + 1);
  }
  const centre = vert(-_a.x * half, -_a.y * half, -_a.z * half, -_a.x, -_a.y, -_a.z);
  const ring = w.v;
  for (let k = 0; k < N; k++) {
    const o = (base + k * 2) * 3;
    w.vert(w.pos[o], w.pos[o + 1], w.pos[o + 2], -_a.x, -_a.y, -_a.z, w.off[o], w.off[o + 1], w.off[o + 2], 0);
  }
  for (let k = 0; k < N; k++) w.tri(centre, ring + ((k + 1) % N), ring + k);
}

/**
 * Where the arrowheads of one pipe stand: [point, direction] pairs, about one
 * every ARROW_EVERY metres of a straight run that has room for it, and at
 * least one a pipe. `shift` (0..1) moves them along, so that the arrowheads
 * of parallel pipes do not line up.
 */
function arrowPlaces(points, radius, shift) {
  const need = Math.max(2.4, 2.2 * ARROW_LEN * radius);
  const out = [];
  let longest = -1, longestLen = 0;
  for (let i = 0; i + 1 < points.length; i++) {
    const a = points[i], b = points[i + 1];
    const d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]], len = Math.hypot(d[0], d[1], d[2]);
    if (len > longestLen) { longestLen = len; longest = i; }
    if (len < need) continue;
    const n = Math.max(1, Math.round(len / ARROW_EVERY));
    // keep clear of the bends: the middle of the arrowhead stays `need / 2` away from both ends
    const lo = need / 2, span = len - need;
    for (let j = 0; j < n; j++) {
      const f = (lo + (span * (j + (n === 1 ? 0.35 + 0.3 * shift : shift))) / n) / len;
      out.push([[a[0] + d[0] * f, a[1] + d[1] * f, a[2] + d[2] * f], d]);
    }
  }
  if (!out.length && longest >= 0 && longestLen > ARROW_LEN * radius) {
    const a = points[longest], b = points[longest + 1];
    out.push([[(a[0] + b[0]) / 2, (a[1] + b[1]) / 2, (a[2] + b[2]) / 2], [b[0] - a[0], b[1] - a[1], b[2] - a[2]]]);
  }
  return out;
}

function toGeometry(w, old) {
  const g = old ?? new THREE.BufferGeometry();
  // typed arrays are trimmed views: nothing is copied
  const set = (name, arr, size, n) => g.setAttribute(name, new THREE.BufferAttribute(arr.subarray(0, n * size), size));
  set('position', w.pos, 3, w.v); set('normal', w.nor, 3, w.v); set('aOffset', w.off, 3, w.v);
  set('color', w.col, 3, w.v); set('aFlow', w.flow, 4, w.v);
  g.setIndex(new THREE.BufferAttribute(w.idx.subarray(0, w.i), 1));
  g.computeBoundingSphere();
  g.computeBoundingBox();
  return g;
}

function hashPhase(id) {
  let h = 2166136261;
  for (let i = 0; i < id.length; i++) { h ^= id.charCodeAt(i); h = Math.imul(h, 16777619); }
  return ((h >>> 0) % 1000) / 1000 * DASH_PERIOD;
}

// ------------------------------------------------------------------ system
export class PipeSystem {
  constructor() {
    this.group = new THREE.Group();
    this.group.name = 'pipes';
    this.uniforms = {
      uTime: { value: 0 }, uPx: { value: 0.001 }, uPeriod: { value: DASH_PERIOD },
      uDash: { value: new THREE.Color(0xffffff) }, uDashGlow: { value: 0 }, uDashMix: { value: 0.5 }, uFlowOn: { value: 1 },
      uBand: { value: new THREE.Color(0x10202c) },
    };
    this.matSolid = patch(new THREE.MeshStandardMaterial({ vertexColors: true, roughness: 0.5, metalness: 0.2 }), this.uniforms, MIN_PX_SOLID);
    this.matIdle = patch(new THREE.MeshStandardMaterial({ vertexColors: true, roughness: 0.7, metalness: 0.0,
      transparent: true, opacity: 0.42, depthWrite: false }), this.uniforms, MIN_PX_IDLE);
    this.matHalo = {
      hover: patch(new THREE.MeshBasicMaterial({ color: 0xffffff, transparent: true, opacity: 0.4, depthWrite: false }), this.uniforms, 3.2),
      select: patch(new THREE.MeshBasicMaterial({ color: 0xffffff, transparent: true, opacity: 0.55, depthWrite: false }), this.uniforms, 4.0),
    };
    this.solid = new THREE.Mesh(new THREE.BufferGeometry(), this.matSolid);
    this.idle = new THREE.Mesh(new THREE.BufferGeometry(), this.matIdle);
    this.solid.castShadow = true; this.solid.receiveShadow = true;
    this.idle.renderOrder = 1;
    // arrowheads of the still mode (see setStill): drawn only then
    this.arrows = new THREE.Mesh(new THREE.BufferGeometry(), this.matSolid);
    this.arrows.visible = false;
    this.arrows.userData.noPick = true;
    this.still = false;
    this.arrowCount = 0;
    this.arrowList = [];
    this.arrowShape = { base: ARROW_BASE, length: ARROW_LEN, minPx: MIN_PX_SOLID };     // in pipe radii (tests)
    this.arrowTint = new THREE.Color(0x000000);
    this.arrowMix = 0.4;
    this.halo = { hover: new THREE.Mesh(new THREE.BufferGeometry(), this.matHalo.hover), select: new THREE.Mesh(new THREE.BufferGeometry(), this.matHalo.select) };
    for (const m of Object.values(this.halo)) { m.visible = false; m.renderOrder = 3; m.frustumCulled = false; }
    this.group.add(this.solid, this.idle, this.arrows, this.halo.hover, this.halo.select);
    this.routes = new Map();
    this.styles = new Map();
    this.haloIds = { hover: null, select: null };
    this.hasFlow = false;
  }

  /** @param {Map<string, {id, points, terminal}>} routes result of routePipes */
  setRoutes(routes) {
    this.routes = routes;
    for (const r of routes.values()) {
      let len = 0;
      r.cum = [0];
      for (let i = 1; i < r.points.length; i++) {
        len += Math.hypot(r.points[i][0] - r.points[i - 1][0], r.points[i][1] - r.points[i - 1][1], r.points[i][2] - r.points[i - 1][2]);
        r.cum.push(len);
      }
      r.length = len;
    }
  }

  /**
   * Rebuild both meshes. `styleOf(id)` -> {radius, color: THREE.Color,
   * speed (m/s), flowing: boolean, dash: boolean}. Cheap enough (a few ms) to run on every
   * scenario, overlay or highlight change.
   */
  rebuild(styleOf) {
    this.styles.clear();
    const count = { solid: [0, 0], idle: [0, 0] };
    for (const r of this.routes.values()) {
      if (r.points.length < 2) continue;
      const st = styleOf(r.id);
      this.styles.set(r.id, st);
      const c = count[st.flowing && !st.veil ? 'solid' : 'idle'];
      const cone = r.terminal && !r.terminal.noArrow;
      c[0] += tubeVerts(r.points.length) + (cone ? CONE_VERTS : 0);
      c[1] += tubeIndex(r.points.length) + (cone ? CONE_INDEX : 0);
    }
    this.hasFlow = false;
    for (const key of ['solid', 'idle']) {
      const w = new Writer(count[key][0], count[key][1]);
      for (const r of this.routes.values()) {
        const st = this.styles.get(r.id);
        if (!st || (st.flowing && !st.veil ? 'solid' : 'idle') !== key) continue;
        w.r = st.color.r; w.g = st.color.g; w.b = st.color.b;
        w.speed = st.flowing ? st.speed : 0;
        w.flag = ((st.dash ?? st.flowing) ? 1 : 0) + (st.band ? 2 : 0) + (st.gap ? 4 : 0);
        if (st.flowing && !st.veil) this.hasFlow = true;
        writeTube(w, r.points, st.radius, hashPhase(r.id), !!st.duct);
        if (r.terminal && !r.terminal.noArrow) {
          const t = r.terminal, len = Math.max(0.55, st.radius * 5.5), rb = Math.max(0.2, st.radius * 2.3);
          // an outgoing arrow starts at the pipe end; an incoming one ends at the pipe start
          const p = t.end === 'source' ? t.at : [t.at[0] - t.dir[0] * len, t.at[1] - t.dir[1] * len, t.at[2] - t.dir[2] * len];
          writeCone(w, p, t.dir, rb, len);
        }
      }
      const mesh = this[key];
      mesh.geometry.dispose();
      mesh.geometry = toGeometry(w);
      mesh.visible = w.v > 0;
    }
    this.setHalo('hover', this.haloIds.hover);
    this.setHalo('select', this.haloIds.select);
    this.arrowsStale = true;
    if (this.still) this.buildArrows();
  }

  /**
   * Still mode: the flow animation cannot run, so arrowheads along the pipes
   * show the direction instead of moving dashes.
   * @returns {boolean} whether anything changed
   */
  setStill(on) {
    on = !!on;
    if (on === this.still) return false;
    this.still = on;
    if (on && this.arrowsStale) this.buildArrows();
    this.arrows.visible = on && this.arrowCount > 0;
    return true;
  }

  /** Arrowheads on every pipe that shows flow dashes. */
  buildArrows() {
    this.arrowsStale = false;
    const places = [];
    for (const r of this.routes.values()) {
      const st = this.styles.get(r.id);
      if (!st || !st.flowing || st.veil || !(st.dash ?? true) || r.points.length < 2) continue;
      for (const [p, dir] of arrowPlaces(r.points, st.radius, hashPhase(r.id) / DASH_PERIOD)) places.push([st, p, dir, r.id]);
    }
    const w = new Writer(places.length * CONE_VERTS, places.length * CONE_INDEX);
    w.speed = 0; w.flag = 0;
    // for pick(): [pipe id, middle, unit direction, pipe radius]
    this.arrowList = places.map(([st, p, dir, id]) => { const l = Math.hypot(dir[0], dir[1], dir[2]) || 1; return [id, p, [dir[0] / l, dir[1] / l, dir[2] / l], st.radius]; });
    for (const [st, p, dir] of places) {
      // the colour of the pipe, shaded so that the arrowhead stands out against it
      _col.copy(st.color).lerp(this.arrowTint, this.arrowMix);
      w.r = _col.r; w.g = _col.g; w.b = _col.b;
      w.radius = st.radius;
      writeArrow(w, p, dir);
    }
    this.arrowCount = places.length;
    this.arrows.geometry.dispose();
    this.arrows.geometry = toGeometry(w);
    this.arrows.visible = this.still && places.length > 0;
  }

  /** Translucent sleeve around one pipe (hover / selection), or null. */
  setHalo(kind, id) {
    this.haloIds[kind] = id;
    const mesh = this.halo[kind];
    const r = id ? this.routes.get(id) : null;
    const st = id ? this.styles.get(id) : null;
    mesh.geometry.dispose();
    if (!r || !st || r.points.length < 2) { mesh.geometry = new THREE.BufferGeometry(); mesh.visible = false; return; }
    const w = new Writer(tubeVerts(r.points.length), tubeIndex(r.points.length));
    w.speed = 0; w.flag = 0;
    writeTube(w, r.points, st.radius * 1.8 + 0.06, 0);
    mesh.geometry = toGeometry(w);
    mesh.visible = true;
  }

  setTheme(theme) {
    this.uniforms.uDash.value.setHex(theme.dash);
    this.uniforms.uBand.value.setHex(theme.band ?? 0x10202c);
    this.uniforms.uDashGlow.value = theme.dashEmissive;
    this.uniforms.uDashMix.value = theme.dashMix;
    this.arrowTint.setHex(theme.arrow ?? 0x000000);
    this.arrowMix = theme.arrowMix ?? 0.4;
    this.arrowsStale = true;
    this.matHalo.hover.color.setHex(theme.hover);
    this.matHalo.select.color.setHex(theme.select);
  }

  /** Per frame: time of the flow animation and the size of a pixel (see the shader). */
  update(time, camera, viewportHeight, flowOn = true) {
    this.uniforms.uTime.value = time;
    this.uniforms.uFlowOn.value = flowOn ? 1 : 0;            // flow display off: plain pipes, no frozen dashes
    this.uniforms.uPx.value = (2 * Math.tan(THREE.MathUtils.degToRad(camera.fov) / 2)) / Math.max(1, viewportHeight);
  }

  /**
   * Pipes along a ray: `exact` is the nearest pipe the ray really hits (its
   * drawn radius, including the minimum width on screen), `near` the best one
   * within `tolPx` screen pixels of its centreline.
   * @returns {{exact: {id, distance, point}|null, near: {id, distance, point}|null}}
   */
  pick(ray, tolPx = 5) {
    const px = this.uniforms.uPx.value;
    let exact = null, near = null;
    const o = ray.origin, d = ray.direction;
    for (const r of this.routes.values()) {
      const st = this.styles.get(r.id);
      if (!st || st.veil) continue;
      const minPx = st.flowing ? MIN_PX_SOLID : MIN_PX_IDLE;
      const pts = r.points;
      for (let i = 0; i + 1 < pts.length; i++) {
        const a = pts[i], b = pts[i + 1];
        // closest points of the ray o + t d and the segment a + s (b - a)
        const ux = b[0] - a[0], uy = b[1] - a[1], uz = b[2] - a[2];
        const wx = o.x - a[0], wy = o.y - a[1], wz = o.z - a[2];
        const uu = ux * ux + uy * uy + uz * uz;
        const ud = ux * d.x + uy * d.y + uz * d.z;
        const uw = ux * wx + uy * wy + uz * wz, dw = d.x * wx + d.y * wy + d.z * wz;
        const den = uu - ud * ud;
        let s = den > 1e-9 ? (uw - ud * dw) / den : 0;
        s = Math.min(1, Math.max(0, s));
        const t = s * ud - dw;
        if (t <= 0) continue;
        const dx = wx + d.x * t - ux * s, dy = wy + d.y * t - uy * s, dz = wz + d.z * t - uz * s;
        const dist = Math.hypot(dx, dy, dz);
        const drawn = Math.max(st.radius, minPx * px * t);
        const reach = Math.max(drawn, tolPx * px * t);
        if (dist > reach) continue;
        const point = [a[0] + ux * s, a[1] + uy * s, a[2] + uz * s];
        // the surface of the tube is nearer than its centreline
        const front = Math.max(0.01, t - Math.sqrt(Math.max(0, drawn * drawn - dist * dist)));
        if (dist <= drawn && (!exact || front < exact.distance)) exact = { id: r.id, distance: front, point };
        // prefer the pipe whose centreline is nearest in screen terms, then the nearer one
        const score = t + (dist / reach) * 0.5;
        if (!near || score < near.score) near = { id: r.id, distance: t, score, point };
      }
    }
    // an arrowhead of the still mode is wider than its pipe: what the ray hits of it is that pipe
    if (this.still) {
      for (const [id, p, a, radius] of this.arrowList) {
        const t0 = (p[0] - o.x) * d.x + (p[1] - o.y) * d.y + (p[2] - o.z) * d.z;
        if (t0 <= 0) continue;
        const rr = Math.max(radius, MIN_PX_SOLID * px * t0), len = ARROW_LEN * rr;
        // closest points of the ray and the axis of the cone, from its base (s = 0) to its tip (s = 1)
        const ux = a[0] * len, uy = a[1] * len, uz = a[2] * len;
        const wx = o.x - (p[0] - ux / 2), wy = o.y - (p[1] - uy / 2), wz = o.z - (p[2] - uz / 2);
        const uu = len * len, ud = ux * d.x + uy * d.y + uz * d.z;
        const uw = ux * wx + uy * wy + uz * wz, dw = d.x * wx + d.y * wy + d.z * wz;
        const den = uu - ud * ud;
        let s = den > 1e-9 ? (uw - ud * dw) / den : 0;
        s = Math.min(1, Math.max(0, s));
        const t = s * ud - dw;
        if (t <= 0) continue;
        const dist = Math.hypot(wx + d.x * t - ux * s, wy + d.y * t - uy * s, wz + d.z * t - uz * s);
        const wide = ARROW_BASE * rr * (1 - s);
        if (dist > wide) continue;
        const front = Math.max(0.01, t - Math.sqrt(Math.max(0, wide * wide - dist * dist)));
        if (!exact || front < exact.distance) exact = { id, distance: front, point: p };
      }
    }
    return { exact, near };
  }

  /**
   * Does a pipe (other than those in `skip`) cross the sight line a -> b?
   * Used to choose a camera position with a clear view.
   */
  obstructs(a, b, skip) {
    const dx = b.x - a.x, dy = b.y - a.y, dz = b.z - a.z;
    const dd = dx * dx + dy * dy + dz * dz;
    for (const r of this.routes.values()) {
      if (skip?.has(r.id)) continue;
      const st = this.styles.get(r.id);
      if (!st || st.veil || !st.flowing) continue;
      const rad = st.radius + 0.04;
      const pts = r.points;
      for (let i = 0; i + 1 < pts.length; i++) {
        const p = pts[i], q = pts[i + 1];
        const ux = q[0] - p[0], uy = q[1] - p[1], uz = q[2] - p[2];
        const wx = a.x - p[0], wy = a.y - p[1], wz = a.z - p[2];
        const uu = ux * ux + uy * uy + uz * uz, ud = ux * dx + uy * dy + uz * dz;
        const uw = ux * wx + uy * wy + uz * wz, dw = dx * wx + dy * wy + dz * wz;
        const den = uu * dd - ud * ud;
        let s = den > 1e-9 ? (uw * dd - ud * dw) / den : 0;
        s = Math.min(1, Math.max(0, s));
        const t = Math.min(0.97, Math.max(0, (s * ud - dw) / dd));       // the last 3 % belong to the object looked at
        const ex = wx + dx * t - ux * s, ey = wy + dy * t - uy * s, ez = wz + dz * t - uz * s;
        if (ex * ex + ey * ey + ez * ez < rad * rad) return true;
      }
    }
    return false;
  }

  /** Point half way along a pipe (label, screen position, camera focus). */
  midpoint(id, out = new THREE.Vector3()) {
    const r = this.routes.get(id);
    if (!r || r.points.length < 2) return null;
    const half = r.length / 2;
    let i = 1;
    while (i < r.cum.length - 1 && r.cum[i] < half) i++;
    const a = r.points[i - 1], b = r.points[i];
    const f = (half - r.cum[i - 1]) / Math.max(1e-6, r.cum[i] - r.cum[i - 1]);
    return out.set(a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f, a[2] + (b[2] - a[2]) * f);
  }

  bounds(id, out = new THREE.Box3()) {
    const r = this.routes.get(id);
    if (!r) return null;
    out.makeEmpty();
    for (const p of r.points) out.expandByPoint(_a.set(p[0], p[1], p[2]));
    return out;
  }

  dispose() {
    for (const m of [this.solid, this.idle, this.arrows, this.halo.hover, this.halo.select]) m.geometry.dispose();
    for (const m of [this.matSolid, this.matIdle, this.matHalo.hover, this.matHalo.select]) m.dispose();
    this.group.removeFromParent();
  }
}
