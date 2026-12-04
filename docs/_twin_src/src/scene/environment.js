// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Everything of the site that is not equipment or piping: ground, area
// pads, roads, the steel of the pipe rack and of the sub-racks, painted
// area names, north arrow and scale bar, fence, trucks at the loading
// points, the sky and the light rig.
//
// Cost: the whole environment is ~10 draw calls. Flat layers (ground, apron,
// roads, pads, paint) are merged per material and separated by polygon
// offset instead of height, so they never z-fight however far the camera is;
// steel is one InstancedMesh; one 4096 px shadow map covers the site and is
// re-rendered only when something that casts a shadow changes.
import * as THREE from 'three';
import { mergeGeometries } from 'three/addons/utils/BufferGeometryUtils.js';
import { steelMembers, tierY } from './steel.js';
import {
  RACK_HALF, RACK_BAY, SUB_WIDTH, AISLE, ROAD_WIDTH, Y_EW, Y_NS, TIER_STEP,
} from './constants.js';

const UP = new THREE.Vector3(0, 1, 0);

/** Flat rectangle in the ground plane as a (non-indexed-safe) geometry. */
function rect(x0, z0, x1, z1, y = 0) {
  const g = new THREE.PlaneGeometry(Math.abs(x1 - x0), Math.abs(z1 - z0));
  g.rotateX(-Math.PI / 2);
  g.translate((x0 + x1) / 2, y, (z0 + z1) / 2);
  return g;
}

function flatMaterial(layer, extra = {}) {
  // layer 0 is the lowest; higher layers win the depth test where they overlap
  return new THREE.MeshStandardMaterial({ roughness: 0.95, metalness: 0, polygonOffset: true,
    polygonOffsetFactor: -layer, polygonOffsetUnits: -4 * layer, ...extra });
}

/** White text on a transparent canvas; the material colour tints it per theme. */
function textTexture(lines, { width = 1024, height = 256, sizes = [110, 64], align = 'left' } = {}) {
  const canvas = document.createElement('canvas');
  canvas.width = width; canvas.height = height;
  const c = canvas.getContext('2d');
  c.fillStyle = '#fff';
  c.textBaseline = 'alphabetic';
  c.textAlign = align;
  let y = 0;
  lines.forEach((line, i) => {
    let size = sizes[Math.min(i, sizes.length - 1)];
    const face = '"Segoe UI", system-ui, -apple-system, "Helvetica Neue", Arial, sans-serif';
    const max = width - 16;
    c.font = `${i === 0 ? 700 : 500} ${size}px ${face}`;
    y += size * 1.08;
    // a long line first shrinks (several area codes on one pad), then is cut
    const wide = c.measureText(line).width;
    if (wide > max) { size = Math.max(size * 0.6, size * max / wide); c.font = `${i === 0 ? 700 : 500} ${Math.floor(size)}px ${face}`; }
    let text = line;
    while (c.measureText(text).width > max && text.length > 4) text = `${text.slice(0, -2).trimEnd()}…`;
    c.fillText(text, align === 'left' ? 8 : width / 2, y);
  });
  const tex = new THREE.CanvasTexture(canvas);
  tex.colorSpace = THREE.SRGBColorSpace;
  tex.anisotropy = 8;
  tex.generateMipmaps = true;
  return tex;
}

function glowTexture() {
  const canvas = document.createElement('canvas');
  canvas.width = 128; canvas.height = 128;
  const c = canvas.getContext('2d');
  const g = c.createRadialGradient(64, 64, 0, 64, 64, 64);
  g.addColorStop(0, 'rgba(255,214,150,0.85)');
  g.addColorStop(0.35, 'rgba(255,196,120,0.32)');
  g.addColorStop(1, 'rgba(255,180,100,0)');
  c.fillStyle = g; c.fillRect(0, 0, 128, 128);
  const tex = new THREE.CanvasTexture(canvas);
  tex.colorSpace = THREE.SRGBColorSpace;
  return tex;
}

/** A parked road tanker (liquids) or tipper (solids) around the origin, along +X. */
function truckGeometry(solid, palette) {
  const parts = [];
  const paint = (g, hex) => {
    const c = new THREE.Color(hex);
    const n = g.getAttribute('position').count;
    const col = new Float32Array(n * 3);
    for (let i = 0; i < n; i++) { col[i * 3] = c.r; col[i * 3 + 1] = c.g; col[i * 3 + 2] = c.b; }
    g.setAttribute('color', new THREE.BufferAttribute(col, 3));
    parts.push(g.index ? g.toNonIndexed() : g);
  };
  paint(new THREE.BoxGeometry(2.3, 2.5, 2.45).translate(4.6, 1.75, 0), palette.truck);            // cab
  paint(new THREE.BoxGeometry(11.5, 0.3, 2.3).translate(-0.3, 1.05, 0), palette.truckDark);        // chassis
  if (solid) paint(new THREE.BoxGeometry(8.6, 2.2, 2.5).translate(-1.6, 2.3, 0), palette.truckTank);
  else paint(new THREE.CylinderGeometry(1.2, 1.2, 8.8, 18).rotateZ(Math.PI / 2).translate(-1.6, 2.45, 0), palette.truckTank);
  for (const x of [4.3, -3.6, -5.0, 1.6]) {
    for (const z of [-1.05, 1.05]) paint(new THREE.CylinderGeometry(0.52, 0.52, 0.4, 12).rotateX(Math.PI / 2).translate(x, 0.52, z), palette.truckDark);
  }
  const g = mergeGeometries(parts);
  for (const p of parts) p.dispose();
  return g;
}

export class Environment {
  constructor(renderer, scene) {
    this.renderer = renderer;
    this.scene = scene;
    this.group = new THREE.Group();
    this.group.name = 'environment';
    scene.add(this.group);
    this.disposables = [];
    this.palette = null;
    this.shadowDirty = true;

    // --- sky: a gradient dome that follows the camera
    this.skyUniforms = { uTop: { value: new THREE.Color() }, uHorizon: { value: new THREE.Color() }, uBottom: { value: new THREE.Color() } };
    this.sky = new THREE.Mesh(new THREE.SphereGeometry(1, 32, 16), new THREE.ShaderMaterial({
      uniforms: this.skyUniforms, side: THREE.BackSide, depthWrite: false, depthTest: false, fog: false,
      vertexShader: 'varying vec3 vDir; void main(){ vDir = normalize(position); vec4 p = modelViewMatrix * vec4(position, 0.0); gl_Position = projectionMatrix * vec4(p.xyz, 1.0); gl_Position.z = gl_Position.w; }',
      fragmentShader: `uniform vec3 uTop, uHorizon, uBottom; varying vec3 vDir;
        void main(){ float h = normalize(vDir).y;
          vec3 c = h > 0.0 ? mix(uHorizon, uTop, pow(clamp(h, 0.0, 1.0), 0.55)) : mix(uHorizon, uBottom, clamp(-h * 6.0, 0.0, 1.0));
          gl_FragColor = vec4(c, 1.0);
          #include <colorspace_fragment>
        }`,
    }));
    this.sky.frustumCulled = false;
    this.sky.renderOrder = -100;
    scene.add(this.sky);

    // --- lights
    this.hemi = new THREE.HemisphereLight(0xffffff, 0x888888, 1);
    this.sun = new THREE.DirectionalLight(0xffffff, 2);
    this.sun.castShadow = true;
    this.sun.shadow.mapSize.set(4096, 4096);
    this.sun.shadow.bias = -0.0006;
    this.sun.shadow.normalBias = 0.06;
    scene.add(this.hemi, this.sun, this.sun.target);
    scene.fog = new THREE.Fog(0xffffff, 100, 1000);
    this.pmrem = null;
    this.envMaps = new Map();          // palette -> render target of its environment map
    this.envMapDue = false;            // the present palette has no environment map yet (see useEnvMap)
  }

  track(...objs) { for (const o of objs) this.disposables.push(o); return objs[0]; }

  /** Build the static site from the plot plan. */
  build(layout) {
    this.layout = layout;
    const { site, bounds, pads, aisles } = layout;
    this.radius = Math.hypot(bounds.x1 - bounds.x0, bounds.z1 - bounds.z0) / 2;
    this.centre = new THREE.Vector3((site.x0 + site.x1) / 2, 0, (site.z0 + site.z1) / 2);

    // ---- flat layers
    const far = this.radius * 14;
    this.mGround = this.track(flatMaterial(0));
    const ground = new THREE.Mesh(this.track(rect(this.centre.x - far, this.centre.z - far, this.centre.x + far, this.centre.z + far)), this.mGround);
    this.mApron = this.track(flatMaterial(1));
    const apron = new THREE.Mesh(this.track(rect(bounds.x0, bounds.z0, bounds.x1, bounds.z1)), this.mApron);

    // roads: a ring road around the blocks, the aisles between them, a gate road to the east
    const ring = { x0: site.x0 - 9, x1: site.x1 + 9, z0: site.z0 - 12, z1: site.z1 + 12 };
    const hw = ROAD_WIDTH / 2;
    const roads = [
      rect(ring.x0 - hw, ring.z0 - hw, ring.x1 + hw, ring.z0 + hw), rect(ring.x0 - hw, ring.z1 - hw, ring.x1 + hw, ring.z1 + hw),
      rect(ring.x0 - hw, ring.z0 - hw, ring.x0 + hw, ring.z1 + hw), rect(ring.x1 - hw, ring.z0 - hw, ring.x1 + hw, ring.z1 + hw),
      rect(ring.x1 + hw, -hw, bounds.x1 + far * 0.2, hw), rect(bounds.x0 - far * 0.2, -hw, ring.x0 - hw, hw),
    ];
    const lines = [];
    const dash = (x0, z0, x1, z1) => {
      const len = Math.hypot(x1 - x0, z1 - z0), n = Math.floor(len / 9);
      const dx = (x1 - x0) / len, dz = (z1 - z0) / len;
      for (let i = 0; i < n; i++) {
        const a = i * 9 + 2, b = a + 4;
        const ax = x0 + dx * a, az = z0 + dz * a, bx = x0 + dx * b, bz = z0 + dz * b;
        lines.push(rect(Math.min(ax, bx) - (dz ? 0.09 : 0), Math.min(az, bz) - (dx ? 0.09 : 0), Math.max(ax, bx) + (dz ? 0.09 : 0), Math.max(az, bz) + (dx ? 0.09 : 0)));
      }
    };
    dash(ring.x0, ring.z0, ring.x1, ring.z0); dash(ring.x0, ring.z1, ring.x1, ring.z1);
    dash(ring.x0, ring.z0, ring.x0, ring.z1); dash(ring.x1, ring.z0, ring.x1, ring.z1);
    dash(ring.x1 + hw, 0, bounds.x1 + 60, 0);
    for (const a of aisles) {
      const zEdge = a.side * (RACK_HALF + 0.9), zRing = a.side < 0 ? ring.z0 : ring.z1;
      roads.push(rect(a.x - 3, Math.min(zEdge, zRing), a.x + 3, Math.max(zEdge, zRing)));
    }
    this.mRoad = this.track(flatMaterial(2));
    const road = new THREE.Mesh(this.track(mergeGeometries(roads)), this.mRoad);
    roads.forEach((g) => g.dispose());

    const padGeos = pads.map((p) => rect(p.x0, p.z0, p.x1, p.z1));
    // the rack runs on its own strip of concrete
    padGeos.push(rect(site.x0 + 1, -RACK_HALF - 0.4, site.x1 - 1, RACK_HALF + 0.4));
    this.mPad = this.track(flatMaterial(3));
    const pad = new THREE.Mesh(this.track(mergeGeometries(padGeos)), this.mPad);
    padGeos.forEach((g) => g.dispose());

    // paint: pad borders and road markings
    for (const p of pads) {
      const t = 0.14;
      lines.push(rect(p.x0, p.z0, p.x1, p.z0 + t), rect(p.x0, p.z1 - t, p.x1, p.z1), rect(p.x0, p.z0, p.x0 + t, p.z1), rect(p.x1 - t, p.z0, p.x1, p.z1));
    }
    this.mPaint = this.track(flatMaterial(4, { roughness: 0.8 }));
    const paint = new THREE.Mesh(this.track(mergeGeometries(lines)), this.mPaint);
    lines.forEach((g) => g.dispose());
    for (const m of [ground, apron, road, pad, paint]) { m.receiveShadow = true; m.matrixAutoUpdate = false; this.group.add(m); }
    this.groundMesh = ground;

    this.decalMaterials = [];          // (area names are DOM labels: readable from every side)
    this.mSteel = this.track(new THREE.MeshStandardMaterial({ roughness: 0.65, metalness: 0.25 }));
    this.gBox = this.track(new THREE.BoxGeometry(1, 1, 1));
    const top = Y_EW + TIER_STEP + 0.45, zc = RACK_HALF - 0.15, bay = RACK_BAY;
    const m4 = new THREE.Matrix4();

    // ---- lamps (night shift): heads on every third bent of the main rack (where it stands) + pools of light on the ground
    const lamps = [];
    const rackCh = layout.channels.find((c) => c.kind === 'rack');
    for (let x = site.x0 + 3; x <= site.x1 - 3; x += bay * 3) {
      if (rackCh && (x < rackCh.lo - bay || x > rackCh.hi + bay)) continue;
      lamps.push([x, top + 0.2, -zc - 0.5], [x, top + 0.2, zc + 0.5]);
    }
    this.rackLamps = lamps.length;
    for (const p of pads) {
      const zOut = p.side < 0 ? p.z0 : p.z1;
      for (let x = p.x0 + 6; x < p.x1 - 3; x += 24) lamps.push([x, 9, zOut]);
    }
    this.mLamp = this.track(new THREE.MeshBasicMaterial({ color: 0xffe2b0, fog: false }));
    const heads = new THREE.InstancedMesh(this.track(new THREE.SphereGeometry(0.28, 8, 6)), this.mLamp, lamps.length);
    lamps.forEach((p, i) => heads.setMatrixAt(i, m4.makeTranslation(p[0], p[1], p[2])));
    heads.frustumCulled = false;
    const pools = mergeGeometries(lamps.map((p) => rect(p[0] - 11, p[2] - 11, p[0] + 11, p[2] + 11)));
    this.mPool = this.track(new THREE.MeshBasicMaterial({ map: this.track(glowTexture()), transparent: true, depthWrite: false,
      blending: THREE.AdditiveBlending, polygonOffset: true, polygonOffsetFactor: -6, polygonOffsetUnits: -24, opacity: 0.5, fog: true }));
    const pool = new THREE.Mesh(this.track(pools), this.mPool);
    pool.renderOrder = 3;
    // lamp posts on the pads belong to the steel look but are few: reuse the lamp head material's instancing budget
    this.lampGroup = new THREE.Group();
    this.lampGroup.add(heads, pool);
    this.group.add(this.lampGroup);
    this.lampHeads = heads; this.lampAt = lamps;
    this.setSteel(null);

    // ---- trucks (positions come from the pipe router)
    this.truckGroup = new THREE.Group();
    this.group.add(this.truckGroup);
    this.shadowDirty = true;
  }

  /**
   * Structural steel as one InstancedMesh: the bents of the main rack, the
   * sub-racks and the pipe bridges over the aisles, and the fence. A sub-rack
   * or bridge is only built along the stretch that carries pipe (`use`, from
   * the pipe router), so an empty pipe way stays an open aisle instead of a
   * row of idle portals.
   * @param {Map<string, Array<[number, number]>>|null} use  channel id -> used stretches
   */
  setSteel(use, extras = []) {
    const layout = this.layout, { bounds } = layout;
    const members = steelMembers(layout, use ?? new Map());
    const key = `${members.length}:${members.reduce((h, m) => (h * 31 + Math.round(m[0] * 7 + m[1] * 13 + m[2] * 17 + m[4] * 3)) | 0, 7)}|${extras.map((t) => `${t.kind}${Math.round(t.x * 4)},${Math.round(t.z * 4)}`).join(';')}`;
    if (this.steel && key === this.steelKey) return;
    this.steelKey = key;
    // [cx, cy, cz, sx, sy, sz, kind, rotX]; kind: 0 steel, 1 fence, 2 concrete, 3 wall, 4 roof, 5 glass, 6 tote, 7 dark, 8 sign
    const boxes = members.slice();
    const box = (cx, cy, cz, sx, sy, sz, kind = 0) => boxes.push([cx, cy, cz, sx, sy, sz, kind, 0]);

    // ---- bund (dike) wall around the flammable product tanks
    for (const b of layout.bunds ?? []) {
      const w = b.x1 - b.x0, d = b.z1 - b.z0, cx = (b.x0 + b.x1) / 2, cz = (b.z0 + b.z1) / 2;
      box(cx, b.h / 2, b.z0, w + b.t, b.h, b.t, 2); box(cx, b.h / 2, b.z1, w + b.t, b.h, b.t, 2);
      box(b.x0, b.h / 2, cz, b.t, b.h, d, 2); box(b.x1, b.h / 2, cz, b.t, b.h, d, 2);
      // steps over the wall at the rack side, towards the pumps: a flight up, a landing on the wall, a flight down
      const zs = Math.abs(b.z0) < Math.abs(b.z1) ? b.z0 : b.z1, sg = Math.abs(b.z0) < Math.abs(b.z1) ? 1 : -1;
      const n = Math.max(1, Math.round(b.h / 0.3)), rise = b.h / n;
      for (const x of [b.x0 + 3, b.x1 - 3]) {
        for (let i = 0; i < n; i++) for (const s of [-1, 1]) box(x, rise * (i + 0.5), zs + s * sg * (0.45 + (n - 1 - i) * 0.3), 1.0, 0.06, 0.3, 0);
        box(x, b.h + 0.06, zs, 1.0, 0.06, 0.9, 0);
        // handrails along both flights and the landing
        for (const dx of [-0.5, 0.5]) box(x + dx, b.h + 1.0, zs, 0.04, 0.04, 0.9, 1);
        for (const dx of [-0.5, 0.5]) for (const dz of [-0.45, 0.45]) box(x + dx, b.h + 0.53, zs + dz, 0.04, 0.94, 0.04, 1);
      }
    }
    for (const p of layout.pads) {
      const cx = (p.x0 + p.x1) / 2, far = p.side < 0 ? p.z0 : p.z1, s = p.side;
      if (p.kind === 'control') {
        // control room with the motor control centre (MCC) and the transformers, at the far side of its pad
        const zc = far - s * 9;
        box(cx - 6, 2.6, zc, 24, 5.2, 12, 3); box(cx - 6, 5.35, zc, 25, 0.3, 13, 4);
        box(cx - 6, 2.9, zc - s * 6.02, 20, 1.5, 0.08, 5);                       // window band towards the plant
        box(cx - 16, 1.1, zc - s * 6.03, 1.6, 2.2, 0.1, 7);                        // door
        box(cx + 13, 2.0, zc + s * 1.5, 10, 4.0, 9, 3); box(cx + 13, 4.15, zc + s * 1.5, 10.8, 0.3, 9.8, 4);   // MCC annex
        for (const dx of [10, 14.5]) { box(cx + dx, 1.1, zc - s * 7.5, 2.6, 2.2, 2.0, 7); box(cx + dx, 0.12, zc - s * 7.5, 3.4, 0.24, 2.8, 2); }
      } else if (p.kind === 'loading' && layout.loading) {
        // loading rack: a canopy over the bays, a platform between them, the product pump skid at the rack side
        const bays = layout.loading.bays, z = layout.loading.z;
        const x0 = bays[0].x - 4.2, x1 = bays[bays.length - 1].x + 4.2;
        box((x0 + x1) / 2, 6.7, z, x1 - x0 + 1, 0.25, 14, 4);
        const cols = [x0, x1, ...bays.slice(1).map((b, i) => (b.x + bays[i].x) / 2)];
        for (const x of cols) for (const dz of [-6, 6]) box(x, 3.3, z + dz, 0.3, 6.6, 0.3, 0);
        for (const x of cols.slice(2)) {
          box(x, 3.25, z, 1.4, 0.12, 10, 0);                                     // loading platform
          for (const dx of [-0.7, 0.7]) box(x + dx, 3.85, z, 0.05, 1.1, 10, 1);   // handrails
          box(x, 0.12, z, 1.6, 0.24, 13, 2);                                     // kerb island
          for (let i = 0; i < 10; i++) box(x, 0.3 + i * 0.3, z + 5.4 + (9 - i) * 0.28 * 1, 1.0, 0.05, 0.28, 0);   // stair
        }
        for (const b of bays) box(b.x, 0.5, z - s * 9.2, 1.8, 0.9, 0.9, 7);     // pump skid of each product at the rack side
        // vent stack of the loading arms and tank breathing vents, at the outer corner of the pad, with its header from the canopy
        const xs = p.x1 - 2.5, zv = far - s * 2.5;
        box(xs, 0.25, zv, 2.2, 0.5, 2.2, 2); box(xs, 9.5, zv, 0.5, 18, 0.5, 0); box(xs, 18.7, zv, 0.8, 0.5, 0.8, 7);
        box(xs, 12, zv, 1.5, 0.08, 1.5, 0);
        for (const dx of [-0.75, 0.75]) box(xs + dx, 12.55, zv, 0.04, 1.1, 1.5, 1);
        for (const dz of [-0.75, 0.75]) box(xs, 12.55, zv + dz, 1.5, 1.1, 0.04, 1);
        box(xs, 6.95, (z + s * 7 + zv) / 2, 0.16, 0.16, Math.abs(zv - (z + s * 7)), 0);
        this.ventStack = { x: xs, y: 19, z: zv };
      }
    }
    // ---- battery-limit plates at the ends of the main rack
    const rack = layout.channels.find((c) => c.kind === 'rack');
    const tiers = Math.max(2, use?.get?.('rack')?.tiers ?? 2);
    // the lamps of the main rack sit on its top beam, however many tiers it carries
    if (this.lampHeads) {
      const m4 = new THREE.Matrix4(), yTop = tierY('x', tiers - 1) + 0.5 + 0.35;
      for (let i = 0; i < this.rackLamps; i++) this.lampHeads.setMatrixAt(i, m4.makeTranslation(this.lampAt[i][0], yTop, this.lampAt[i][2]));
      this.lampHeads.instanceMatrix.needsUpdate = true;
    }
    if (rack) for (const x of [rack.lo + 0.4, rack.hi - 0.4]) box(x + (x < 0 ? -0.5 : 0.5), tierY('x', tiers - 1) + 1.3, 0, 0.12, 0.9, 2 * RACK_HALF - 0.6, 8);
    // ---- totes and drums of the small chemical feeds
    for (const t of extras) {
      if (t.kind !== 'tote') continue;
      box(t.x, 0.08, t.z, 1.25, 0.16, 1.25, 7);
      box(t.x, 0.7, t.z, 1.05, 1.05, 1.05, 6);
      for (const [dx, dz] of [[-0.56, -0.56], [0.56, -0.56], [-0.56, 0.56], [0.56, 0.56]]) box(t.x + dx, 0.7, t.z + dz, 0.05, 1.12, 0.05, 0);
    }
    // ---- fence
    const f = { x0: bounds.x0 + 3, x1: bounds.x1 - 3, z0: bounds.z0 + 3, z1: bounds.z1 - 3 };
    for (const [x0, z0, x1, z1] of [[f.x0, f.z0, f.x1, f.z0], [f.x0, f.z1, f.x1, f.z1], [f.x0, f.z0, f.x0, f.z1], [f.x1, f.z0, f.x1, f.z1]]) {
      const len = Math.hypot(x1 - x0, z1 - z0), n = Math.round(len / 5);
      for (let i = 0; i <= n; i++) box(x0 + (x1 - x0) * (i / n), 1.1, z0 + (z1 - z0) * (i / n), 0.07, 2.2, 0.07, 1);
      for (const y of [2.15, 1.2]) box((x0 + x1) / 2, y, (z0 + z1) / 2, Math.abs(x1 - x0) + 0.05, 0.05, Math.abs(z1 - z0) + 0.05, 1);
    }
    if (this.steel) { this.group.remove(this.steel); this.steel.dispose(); }
    const steel = new THREE.InstancedMesh(this.gBox, this.mSteel, boxes.length);
    const m4 = new THREE.Matrix4(), q = new THREE.Quaternion(), v = new THREE.Vector3(), sc = new THREE.Vector3(), xAxis = new THREE.Vector3(1, 0, 0);
    boxes.forEach((b, i) => {
      q.setFromAxisAngle(xAxis, b[7] || 0);
      steel.setMatrixAt(i, m4.compose(v.set(b[0], b[1], b[2]), q, sc.set(b[3], b[4], b[5])));
    });
    this.steelKinds = boxes.map((b) => b[6]);
    this.paintSteel(steel);
    // world boxes of the structural members: sight-line tests of the camera
    this.steelBoxes = boxes.filter((b) => b[6] === 0 || b[6] === 3).map((b) => new THREE.Box3().setFromCenterAndSize(new THREE.Vector3(b[0], b[1], b[2]), new THREE.Vector3(b[3], b[4], b[5])));
    steel.instanceMatrix.needsUpdate = true;
    steel.castShadow = true; steel.receiveShadow = true;
    steel.frustumCulled = false;
    this.steel = steel;
    this.group.add(steel);
    this.shadowDirty = true;
  }

  /** Instance colours of steel, fence, concrete, buildings and totes for the present theme. */
  paintSteel(steel = this.steel) {
    const p = this.palette;
    const colors = [p.rackSteel, p.fence, p.concrete ?? 0xb9bdb8, p.wall ?? 0xd9d4c8, p.roof ?? 0x5c6770, p.glass ?? 0x2f4a5c, p.tote ?? 0xf1f1ea, p.truckDark, p.sign ?? 0xd9a514]
      .map((hex) => new THREE.Color(hex));
    this.steelKinds.forEach((k, i) => steel.setColorAt(i, colors[k] ?? colors[0]));
    if (steel.instanceColor) steel.instanceColor.needsUpdate = true;
  }

  /** @param {Array<{x, z, yaw, solid}>} list  parking positions (yaw in quarter turns) */
  setTrucks(list) {
    this.truckList = list;
    for (const m of this.truckGroup.children) m.geometry.dispose();
    this.truckGroup.clear();
    if (!this.mTruck) this.mTruck = this.track(new THREE.MeshStandardMaterial({ vertexColors: true, roughness: 0.55, metalness: 0.2 }));
    for (const t of list) {
      const mesh = new THREE.Mesh(truckGeometry(t.solid, this.palette), this.mTruck);
      mesh.position.set(t.x, 0, t.z);
      mesh.rotation.y = t.yaw * Math.PI / 2;
      mesh.castShadow = true; mesh.receiveShadow = true;
      this.truckGroup.add(mesh);
    }
    this.shadowDirty = true;
  }

  /** Rack steel as glass (a unit is shown isolated from its surroundings), or back to steel. */
  setVeil(on) {
    if (!!this.veiled === !!on || !this.mSteel) return;
    this.veiled = !!on;
    this.mSteel.transparent = this.veiled;
    this.mSteel.opacity = this.veiled ? 0.14 : 1;
    this.mSteel.depthWrite = !this.veiled;
    this.mSteel.needsUpdate = true;
    // the shadows stay as they are: isolating a unit is a matter of selection, not of geometry
  }

  setTheme(palette) {
    this.palette = palette;
    this.skyUniforms.uTop.value.setHex(palette.skyTop);
    this.skyUniforms.uHorizon.value.setHex(palette.skyHorizon);
    this.skyUniforms.uBottom.value.setHex(palette.skyBottom);
    this.scene.fog.color.setHex(palette.fog);
    this.hemi.color.setHex(palette.hemiSky); this.hemi.groundColor.setHex(palette.hemiGround); this.hemi.intensity = palette.hemiIntensity;
    this.sun.color.setHex(palette.sun); this.sun.intensity = palette.sunIntensity;
    this.renderer.toneMappingExposure = palette.exposure;
    if (this.layout) {
      this.mGround.color.setHex(palette.ground); this.mApron.color.setHex(palette.apron);
      this.mRoad.color.setHex(palette.road); this.mPad.color.setHex(palette.pad); this.mPaint.color.setHex(palette.roadLine);
      for (const m of this.decalMaterials) m.color.setHex(palette.paint);
      this.paintSteel();
      this.lampGroup.visible = palette.lamps > 0;
      this.placeSun();
      if (this.truckList) this.setTrucks(this.truckList);
    }
    this.useEnvMap();
    this.shadowDirty = true;
  }

  /** Aim the single shadow map at the site: an orthographic frustum that just contains it. */
  placeSun() {
    const { bounds } = this.layout;
    const dir = new THREE.Vector3(...this.palette.sunDir).normalize();
    const target = this.centre.clone();
    this.sun.target.position.copy(target);
    this.sun.position.copy(target).addScaledVector(dir, this.radius * 2.2);
    this.sun.target.updateMatrixWorld();
    this.sun.updateMatrixWorld();
    const cam = this.sun.shadow.camera;
    cam.position.copy(this.sun.position);
    cam.up.copy(UP);
    cam.lookAt(target);
    cam.updateMatrixWorld();
    const inv = cam.matrixWorld.clone().invert();
    const box = new THREE.Box3();
    const p = new THREE.Vector3();
    for (const x of [bounds.x0 + 14, bounds.x1 - 14]) for (const z of [bounds.z0 + 14, bounds.z1 - 14]) for (const y of [0, 70]) box.expandByPoint(p.set(x, y, z).applyMatrix4(inv));
    cam.left = box.min.x; cam.right = box.max.x; cam.bottom = box.min.y; cam.top = box.max.y;
    cam.near = Math.max(1, -box.max.z - 5); cam.far = -box.min.z + 5;
    cam.updateProjectionMatrix();
    this.shadowDirty = true;
  }

  /**
   * Image-based light from the sky gradient of the present theme, so metals
   * have something to reflect. A map made earlier is used at once. A new one
   * is filtered on the GPU (about a second in a software renderer), so the
   * scene makes it with buildEnvMap() in a task of its own, after the frame
   * that shows the new colours: `envMapDue` says that it is wanted.
   */
  useEnvMap() {
    const made = this.envMaps.get(this.palette);
    this.scene.environmentIntensity = this.palette.envIntensity;
    if (made) { this.scene.environment = made.texture; this.envMapDue = false; } else this.envMapDue = true;
  }

  /** Make (again) the environment map of the present palette and use it. */
  buildEnvMap() {
    this.envMapDue = false;
    try {
      this.pmrem ??= new THREE.PMREMGenerator(this.renderer);
      const s = new THREE.Scene();
      const dome = new THREE.Mesh(this.sky.geometry, this.sky.material.clone());
      dome.material.depthTest = false;
      dome.scale.setScalar(50);
      s.add(dome);
      const old = this.envMaps.get(this.palette);
      const target = this.pmrem.fromScene(s, 0.03, 1, 200);
      this.envMaps.set(this.palette, target);
      dome.material.dispose();
      this.scene.environment = target.texture;
      this.scene.environmentIntensity = this.palette.envIntensity;
      old?.dispose();
    } catch (err) {
      console.warn('[scene] environment map unavailable', err);
      this.scene.environment = null;
    }
  }

  /**
   * Per frame: the sky follows the camera, and the fog starts behind what is
   * being looked at, so a close-up is crisp and the overview still fades
   * into the horizon.
   */
  update(camera, target) {
    this.sky.position.copy(camera.position);
    this.sky.scale.setScalar(camera.far * 0.9);
    if (this.palette && target) {
      const d = camera.position.distanceTo(target);
      this.scene.fog.near = d + this.radius * this.palette.fogNear;
      this.scene.fog.far = d + this.radius * this.palette.fogFar;
    }
  }

  dispose() {
    for (const m of this.truckGroup?.children ?? []) m.geometry.dispose();
    for (const d of this.disposables) d.dispose?.();
    this.steel?.dispose();
    this.sky.geometry.dispose(); this.sky.material.dispose();
    this.sun.shadow.map?.dispose();
    for (const target of this.envMaps.values()) target.dispose();
    this.envMaps.clear();
    this.pmrem?.dispose();
    this.scene.environment = null;
    this.scene.remove(this.group, this.sky, this.hemi, this.sun, this.sun.target);
  }
}
