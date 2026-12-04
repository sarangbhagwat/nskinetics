// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// fermentor: the battery of fed-batch fermentors (V406).
//
// Sized from the design: "Number of reactors" tanks of "Reactor volume"
// each, H/D = 1.5 as usual for large corn-ethanol fermentors. Every tank has
// a jacketed lower shell, an external recirculation cooling loop (pump +
// plate exchanger), a top-entering agitator, an air sparger and a vent to
// the common header. A central pipe alley carries the feed, spike-feed,
// yeast and air headers.
//
// `setFermentorFrame(frame)` animates the battery from the fermentation lab
// (README section 2, `fermentor:frame`): liquid level from `volumeFraction`
// (also shown outside on each tank's level gauge), broth colour from cell
// density / ethanol / isobutanol / glucose, bubbles only when `aerated`, and
// a pulse on the spike-feed nozzles when `spike` is set.
import * as THREE from 'three';
import * as F from '../fittings.js';
import * as G from '../primitives.js';
import { clamp, cylinderFromVolume } from '../design.js';
import { createFluidMaterial, paletteColor } from '../materials.js';

const TAU = Math.PI * 2;
const IDLE = { volumeFraction: 0.85, glucose: 20, ethanol: 60, isobutanol: 0, cells: 8, aerated: false, spike: false };
const FILL = 0.9;                 // liquid height at volumeFraction = 1, as a fraction of the straight shell

const sat = (x, k) => (x > 0 ? x / (x + k) : 0);
const C = {
  thin: new THREE.Color(0xd8c690), mash: new THREE.Color(0xb48a45), cream: new THREE.Color(0xefe4bb),
  amber: new THREE.Color(0xc2702a), coral: new THREE.Color(0xd85a4a),
};

/**
 * Broth colour of a frame. Sugar-rich mash is a dark tan; it lightens as
 * glucose is consumed, turns creamy with yeast, amber with ethanol and
 * coral with isobutanol (so the scenarios look different at a glance).
 */
export function brothColor(frame, out = new THREE.Color()) {
  out.copy(C.thin).lerp(C.mash, sat(frame.glucose ?? 0, 120));
  out.lerp(C.cream, 0.55 * sat(frame.cells ?? 0, 15));
  out.lerp(C.amber, 0.6 * sat(frame.ethanol ?? 0, 70));
  out.lerp(C.coral, 0.65 * sat(frame.isobutanol ?? 0, 12));
  return out;
}

export function fermentor(b, d) {
  // (the alley equipment is drawn at real size, so the tanks have a 4 m diameter floor)
  const V = Math.max(d.num(['Reactor volume', 'Total volume', 'Volume'], 'volume', 3000), 80);
  const N = d.count(['Number of reactors'], 4, 1, 12);
  const { D, H } = cylinderFromVolume(V, 1.5);
  const r = D / 2;
  const padH = 0.5;
  const roofH = r / 5;
  const yEave = padH + H, yApex = yEave + roofH;
  const A = 4.0;                                   // half width of the pipe alley
  const rows = N >= 4 ? [-1, 1] : [-1];
  const cols = Math.ceil(N / rows.length);
  const pitch = D + 2.2;
  const xs = (i) => (i - (cols - 1) / 2) * pitch;
  const tanks = [];
  for (let i = 0; i < N; i++) {
    const side = rows[i % rows.length];
    tanks.push({ x: xs(Math.floor(i / rows.length)), z: side * (A + r), side });
  }
  const xa = xs(0) - r * 0.55, xb = xs(cols - 1) + r * 0.55;      // rack extent
  const yRack = clamp(H * 0.25, 4.5, 6.0);
  const s = clamp(D * 0.16, 1.0, 2.6);                             // agitator drive scale
  const rFeed = clamp(D * 0.014, 0.1, 0.22);
  const ySpike = yEave - 1.2;
  const yLiq0 = padH + 0.02;
  const chord = (dx) => Math.sqrt(Math.max(0.04, r * r - dx * dx));     // half chord of a tank at offset dx
  const yVent = yEave + 0.9;                       // vent header, under the catwalk
  const yCat = yApex + 0.25;                       // catwalk / roof walkway level

  // ------------------------------------------------------------- tanks
  const gaugeSites = [], spikeSites = [];
  for (const t of tanks) {
    const toAlley = -t.side;                      // z direction from the tank towards the alley
    F.padRound(b, r + 0.5, padH, t.x, t.z);
    const sh = b.shell(t.x, padH, t.z, { gap: 2.1 });
    sh.lathe([[r, 0], [r, H], [r + 0.08, H], [r + 0.08, H + 0.06], [0, H + roofH + 0.06]], 'stainless');
    if (b.hi) for (let y = 2.4; y < H - 0.5; y += 2.4) sh.lathe([[r + 0.012, y - 0.025], [r + 0.012, y + 0.025]], 'stainless', { shade: 0.88, rim: false });
    // cooling jacket: three dimple-jacket zones on the lower shell
    for (let k = 0; k < 3; k++) {
      const y0 = H * (0.08 + k * 0.19), y1 = y0 + H * 0.15;
      sh.lathe([[r, y0], [r + 0.07, y0 + 0.07], [r + 0.07, y1 - 0.07], [r, y1]], 'insulation', { shade: 0.94, rim: false });
    }
    // agitator drive on the roof, vent nozzle, manway
    F.agitatorDrive(b, t.x, yApex + 0.02, t.z, s);
    F.manway(b, [t.x + r * 0.5, yEave + roofH * 0.5 + 0.04, t.z - toAlley * r * 0.3], [0, 1, 0], 0.3);
    F.manway(b, [t.x + r * 0.6, padH + 1.0, t.z - toAlley * r * 0.8], [0.6, 0, -toAlley * 0.8], 0.32);
    // vent line to the header above the alley
    b.pipe([[t.x - r * 0.25, yEave + roofH * 0.75, t.z], [t.x - r * 0.25, yApex + 0.9, t.z], [t.x - r * 0.25, yApex + 0.9, t.z + toAlley * (r * 0.75)],
      [t.x - r * 0.25, yVent, t.z + toAlley * (r + 0.6)], [t.x - r * 0.25, yVent, 1.2]], 0.16, 'stainless', { bend: 0.5 });
    // walkway from the alley catwalk to the drive, roof-edge handrail on the alley side
    const zEdge = t.side * 0.6;                   // edge of the alley catwalk on this tank's side
    const yWalk = yCat;
    F.platformRect(b, t.x + 0.9, Math.min(zEdge, t.z + toAlley * s * 0.5), t.x + 1.9, Math.max(zEdge, t.z + toAlley * s * 0.5), yWalk, { rails: 'ew' });
    b.box(t.x + 1.4, yEave + roofH * 0.45, t.z + toAlley * r * 0.55, 0.9, yWalk - (yEave + roofH * 0.45) - 0.06, 0.1, 'steelDark');
    b.box(t.x + 1.4, yEave + 0.05, t.z + toAlley * (r - 0.1), 0.9, yWalk - yEave - 0.1, 0.1, 'steelDark');
    // feed branch (mid shell), yeast, spike feed (upper shell, accent flange), air to the sparger
    const zShell = t.z + toAlley * r;
    b.pipe([[t.x, yRack, -0.9], [t.x, yRack, zShell]], rFeed, 'pipe');
    b.flange([t.x, yRack, zShell - toAlley * 0.12], [0, 0, 1], rFeed);
    b.pipe([[t.x + 0.7, yRack, 0.9], [t.x + 0.7, yRack + 0.5, 0.9], [t.x + 0.7, yRack + 0.5, zShell - toAlley * 0.45], [t.x + 0.7, ySpike, zShell - toAlley * 0.45],
      [t.x + 0.7, ySpike, t.z + toAlley * chord(0.7)]], rFeed * 0.7, 'pipe', { bend: 0.3 });
    b.flange([t.x + 0.7, ySpike, t.z + toAlley * (chord(0.7) + 0.1)], [0, 0, 1], rFeed * 0.75, 'accent');
    spikeSites.push(new THREE.Vector3(t.x + 0.7, ySpike, t.z + toAlley * (chord(0.7) + 0.14)));
    b.pipe([[t.x - 0.7, yRack, 0.3], [t.x - 0.7, yRack - 0.5, 0.3], [t.x - 0.7, yRack - 0.5, zShell - toAlley * 0.4], [t.x - 0.7, padH + 0.9, zShell - toAlley * 0.4],
      [t.x - 0.7, padH + 0.9, t.z + toAlley * chord(0.7)]], rFeed * 0.75, 'svcGas', { bend: 0.3 });
    b.pipe([[t.x + 1.3, yRack, -0.3], [t.x + 1.3, yRack + 0.3, -0.3], [t.x + 1.3, yRack + 0.3, t.z + toAlley * chord(1.3)]], 0.05, 'pipe', { bend: 0.15 });
    // drain to the beer header
    b.pipe([[t.x - 1.6, padH + 0.5, t.z + toAlley * chord(1.6)], [t.x - 1.6, padH + 0.5, -1.9]], rFeed, 'pipe');
    F.valve(b, [t.x - 1.6, padH + 0.5, zShell - toAlley * 0.9], [0, 0, toAlley], rFeed, {});
    // external recirculation cooling loop: pump -> plate exchanger -> return above the jacket
    const xl = t.x + r * 0.45, zl = toAlley * 2.7;
    b.at({ x: xl, z: zl, ry: Math.PI }, () => F.pumpSet(b, 2.0, { plinth: 0.15 }));
    const zs = t.z + toAlley * chord(xl + 1.4 - t.x);
    const axisY = 0.15 + 0.08 + 0.4;
    b.pipe([[xl + 1.4, padH + 0.6, zs], [xl + 1.4, axisY, zl], [xl + 1.2, axisY, zl]], 0.14, 'pipe', { bend: 0.3 });
    // plate-and-frame exchanger
    const xe = xl - 2.2;
    b.box(xe, 0, zl, 1.4, 0.15, 1.2, 'concrete');
    b.box(xe - 0.55, 0.15, zl, 0.1, 1.9, 0.9, 'svcWater');
    b.box(xe + 0.55, 0.15, zl, 0.1, 1.9, 0.9, 'svcWater');
    b.box(xe, 0.35, zl, 1.0, 1.5, 0.78, 'stainless', { shade: 0.9 });
    if (b.hi) for (let k = 0; k < 9; k++) b.box(xe - 0.44 + k * 0.11, 0.33, zl, 0.02, 1.54, 0.8, 'steelDark');
    b.rod([xe - 0.6, 1.95, zl + 0.3], [xe + 0.6, 1.95, zl + 0.3], 0.03, 'flange', { seg: 6 });
    b.rod([xe - 0.6, 1.95, zl - 0.3], [xe + 0.6, 1.95, zl - 0.3], 0.03, 'flange', { seg: 6 });
    b.pipe([[xl + 0.6, 1.15, zl - 0.144], [xl + 0.6, 1.6, zl - 0.144], [xe + 0.6, 1.6, zl - 0.144]], 0.11, 'pipe', { bend: 0.25 });
    const zr = t.z + toAlley * chord(xe - 0.9 - t.x);
    const yRet = padH + H * 0.66;
    b.pipe([[xe - 0.6, 1.6, zl], [xe - 0.9, 1.6, zl], [xe - 0.9, 1.6, zr - toAlley * 0.4], [xe - 0.9, yRet, zr - toAlley * 0.4], [xe - 0.9, yRet, zr]], 0.11, 'pipe', { bend: 0.3 });
    b.nozzle([xe + 0.25, 0.6, zl - toAlley * 0.45], [0, 0, -toAlley], 0.08, 0.3, 'svcWater');     // chilled water in/out
    b.nozzle([xe - 0.25, 1.5, zl - toAlley * 0.45], [0, 0, -toAlley], 0.08, 0.3, 'svcWater');
    // level gauge on the outer side (its fill is animated)
    const gz = t.z - toAlley * (r + 0.2);
    b.box(t.x, padH + 0.3, gz, 0.42, H * FILL + 0.3, 0.1, 'dark');
    for (const yy of [padH + 0.6, padH + H * FILL]) b.rod([t.x, yy, t.z - toAlley * r], [t.x, yy, gz], 0.04, 'pipe', { seg: 6 });
    gaugeSites.push({ x: t.x, z: gz - toAlley * 0.06 });
  }

  // ------------------------------------------------------ alley: rack, headers
  F.frame(b, xa, -1.35, xb, 1.35, [yRack - 0.25], { nx: Math.max(1, Math.round((xb - xa) / 7)), nz: 1, col: 0.22 });
  const headers = [
    { z: -0.9, r: rFeed, key: 'pipe' },             // in 0  initial glucose feed
    { z: -0.3, r: 0.06, key: 'pipe' },              // in 1  yeast
    { z: 0.9, r: rFeed * 0.75, key: 'pipe' },       // in 2  glucose spike feed
    { z: 0.3, r: rFeed * 0.8, key: 'svcGas' },      // in 3  compressed air
  ];
  headers.forEach((h, i) => {
    b.rod([xa - 1.2, yRack, h.z], [xb + 0.4, yRack, h.z], h.r, h.key);
    b.port('in', [xa - 1.2, yRack, h.z], [-1, 0, 0], { r: h.r, index: i, len: 0.3 });
  });
  b.restPorts('in', (k) => ({ pos: [xa - 1.2, yRack - 0.6, -0.9 + k * 0.5], dir: [-1, 0, 0], r: 0.08 }));
  // stair tower at the east end, catwalk along the alley at roof level
  const xt = xb + (xs(cols - 1) + r - xb) + 2.4;
  const tw = 1.5;
  F.frame(b, xt - tw, -tw, xt + tw, tw, [yCat], { nx: 1, nz: 1, brace: false, col: 0.2 });
  const flights = Math.max(2, Math.round(yCat / 3.4));
  const rise = yCat / flights;
  for (let k = 0; k < flights; k++) {
    const dir = k % 2 === 0 ? 1 : -1;
    const z0 = dir > 0 ? -tw + 0.55 : tw - 0.55;
    F.stairs(b, [xt + (k % 2 === 0 ? -0.65 : 0.65), k * rise, z0], [xt + (k % 2 === 0 ? -0.65 : 0.65), (k + 1) * rise, -z0], 0.9);
    if (k < flights - 1) b.box(xt, (k + 1) * rise - 0.06, -z0 + dir * 0.3, 2 * tw - 0.3, 0.06, 0.55, 'galvanized');
  }
  F.platformRect(b, xs(0) + 0.9, -0.6, xt + tw, 0.6, yCat, { rails: '' });
  F.handrail(b, [[xs(0) + 0.9, -0.56], [xs(0) + 0.9, 0.56]], yCat);
  for (const side of [-1, 1]) {
    // side rails, open where a tank walkway joins the catwalk
    let x = xs(0) + 0.9;
    const gaps = tanks.filter((t) => t.side === side).map((t) => [t.x + 0.9, t.x + 1.9]).sort((p, q) => p[0] - q[0]);
    for (const [g0, g1] of gaps) {
      if (g0 - x > 0.3) F.handrail(b, [[x, side * 0.56], [g0, side * 0.56]], yCat);
      x = g1;
    }
    if (xt - tw - x > 0.3) F.handrail(b, [[x, side * 0.56], [xt - tw, side * 0.56]], yCat);
  }
  // catwalk hangers from the rack columns up to the deck
  for (let x = xa; x <= xb + 0.01; x += (xb - xa) / Math.max(1, Math.round((xb - xa) / 7))) {
    for (const z of [-0.55, 0.55]) b.box(x, yRack - 0.25, z, 0.14, yCat - yRack + 0.19, 0.14, 'steelDark');
  }
  // vent header (to the scrubber) and beer header
  const xv0 = xs(0) - r * 0.25;
  b.pipe([[xv0, yVent, 1.2], [xt + tw + 1.0, yVent, 1.2], [xt + tw + 1.0, 6.0, 1.2], [xt + tw + 1.8, 6.0, 1.2]], 0.22, 'stainless', { bend: 0.6 });
  b.port('out', [xt + tw + 1.8, 6.0, 1.2], [1, 0, 0], { r: 0.22, index: 0, len: 0.3 });
  b.rod([xs(0) - 1.6, padH + 0.5, -1.9], [xt + tw + 1.8, padH + 0.5, -1.9], rFeed * 1.1, 'pipe');
  b.port('out', [xt + tw + 1.8, padH + 0.5, -1.9], [1, 0, 0], { r: rFeed * 1.1, index: 1, len: 0.3 });
  b.restPorts('out', (k) => ({ pos: [xt + tw + 1.8, padH + 1.2 + k * 0.5, -1.9], dir: [1, 0, 0], r: 0.1 }));
  for (let x = xs(0); x < xt; x += 6) F.pipeSupport(b, x + 2.2, padH + 0.5, -1.9, rFeed * 1.1);

  b.info = { reactors: N, reactorVolume: V, diameter: D, height: H, layout: `${rows.length} x ${cols}` };
  b.notes.push('All tanks follow the same lab frame (a real battery runs its batches staggered).');
  b.labelAnchor = G.V(0, yApex + s * 1.6 + 2.0, 0);

  // ------------------------------------------------------ animated state
  const st = { frame: { ...IDLE }, level: IDLE.volumeFraction, pulse: 0, lastUpdate: -1, color: brothColor(IDLE) };
  const dyn = { liquid: null, bubbles: null, ripple: null };

  // level gauges (always visible): one merged strip per battery, scaled in Y
  const gaugeMat = createFluidMaterial('broth', b.theme, 1);
  gaugeMat.emissive = new THREE.Color(0x000000);
  gaugeMat.userData.eqFluid = true;
  const gaugeGeo = mergeGeo(gaugeSites.map((g) => G.box(0.3, 1, 0.06).translate(g.x, 0, g.z)));
  const gauge = new THREE.Mesh(gaugeGeo, gaugeMat);
  gauge.position.y = padH + 0.4;
  gauge.name = 'level-gauges';
  b.object(gauge);

  // spike beacons: rings on the spike-feed nozzles, shown only while pulsing
  const beaconMat = new THREE.MeshBasicMaterial({ color: paletteColor('accent', b.theme), transparent: true, opacity: 0.9, depthWrite: false });
  beaconMat.userData.eqFluid = true;
  const beacon = new THREE.InstancedMesh(new THREE.TorusGeometry(0.9, 0.13, 6, 28).rotateX(Math.PI / 2), beaconMat, spikeSites.length);
  beacon.name = 'spike-beacons';
  beacon.visible = false;
  beacon.frustumCulled = false;
  b.object(beacon);
  const m4 = new THREE.Matrix4(), q0 = new THREE.Quaternion(), sc = new THREE.Vector3();
  function placeBeacons(k) {
    // k: 0 -> 1 over the pulse; the ring grows and fades
    const size = 1 + 2.2 * k;
    for (let i = 0; i < spikeSites.length; i++) beacon.setMatrixAt(i, m4.compose(spikeSites[i], q0, sc.set(size, size, size)));
    beacon.instanceMatrix.needsUpdate = true;
    beaconMat.opacity = 0.95 * (1 - k * 0.8);
  }
  placeBeacons(0);

  function apply() {
    const f = st.frame;
    const hLiq = Math.max(0.02, clamp(f.volumeFraction ?? 0, 0, 1) * FILL * H);
    gauge.scale.y = hLiq;
    gaugeMat.color.copy(st.color);
    if (dyn.liquid) {
      dyn.liquid.scale.y = hLiq;
      dyn.liquid.material.color.copy(st.color);
      dyn.liquid.material.opacity = 0.72 + 0.2 * sat(f.cells ?? 0, 15);     // yeast makes the broth turbid
    }
    if (dyn.bubbles) dyn.bubbles.visible = !!f.aerated;
    st.hLiq = hLiq;
  }

  /** Animate the battery from a `fermentor:frame` payload; `null` ends playback. */
  function setFermentorFrame(frame) {
    st.frame = frame ? { ...IDLE, ...frame } : { ...IDLE };
    brothColor(st.frame, st.color);
    if (frame && frame.spike) {
      st.pulse = 1;
      beacon.visible = true;
      placeBeacons(0.15);
    } else if (!frame || performance.now() - st.lastUpdate > 500) {
      // nobody is driving update(): do not leave a stale beacon on screen
      st.pulse = 0;
      beacon.visible = false;
    }
    apply();
  }
  b.api.setFermentorFrame = setFermentorFrame;

  b.onUpdate((dt, t, flowing, cutOn) => {
    st.lastUpdate = performance.now();
    if (st.pulse > 0) {
      st.pulse = Math.max(0, st.pulse - dt / 1.4);
      const k = 1 - st.pulse;
      placeBeacons(k);
      beacon.visible = st.pulse > 0;
      if (dyn.ripple) {
        dyn.ripple.visible = cutOn && st.pulse > 0;
        dyn.placeRipples(k, yLiq0 + st.hLiq + 0.03);
        dyn.ripple.material.opacity = 0.9 * st.pulse;
      }
    } else if (dyn.ripple) dyn.ripple.visible = false;
    if (cutOn && dyn.bubbles && dyn.bubbles.visible) dyn.animateBubbles(t);
  });

  // ------------------------------------------------------------ internals
  b.internals((c) => {
    // broth: one mesh for the whole battery, unit height, scaled to the level
    const liquidMat = createFluidMaterial('broth', c.theme, 0.8);
    liquidMat.userData.eqFluid = true;
    const liquid = new THREE.Mesh(mergeGeo(tanks.map((t) => G.cylinder(r * 0.985, r * 0.985, 1, c.seg(r)).translate(t.x, 0, t.z))), liquidMat);
    liquid.position.y = yLiq0;
    liquid.name = 'broth';
    liquid.renderOrder = 1;
    c.object(liquid);
    dyn.liquid = liquid;

    const di = D * 0.36;                                   // impeller diameter ~ D/3
    for (const t of tanks) {
      // baffles (D/12), sparger ring under the bottom impeller, dip pipe of the spike feed
      for (let i = 0; i < 4; i++) {
        const a = Math.PI / 4 + i * Math.PI / 2;
        c.box(t.x + (r - D / 24 - 0.05) * Math.sin(a), padH + 0.4, t.z + (r - D / 24 - 0.05) * Math.cos(a), 0.03, H * 0.86, D / 12, 'stainless', { ry: a });
      }
      c.torus(t.x, padH + D * 0.12, t.z, di * 0.4, 0.09, 'svcGas', { seg: 28 });
      c.rod([t.x - 0.7, padH + 0.9, t.z - t.side * (r - 0.05)], [t.x - 0.7, padH + 0.9, t.z - t.side * di * 0.38], 0.08, 'svcGas');
      c.rod([t.x - 0.7, padH + 0.9, t.z - t.side * di * 0.38], [t.x - 0.5, padH + D * 0.12, t.z - t.side * di * 0.38], 0.08, 'svcGas');
      c.rod([t.x + 0.7, ySpike, t.z - t.side * (r - 0.05)], [t.x + 0.7, ySpike, t.z - t.side * (r - 1.0)], rFeed * 0.7, 'accent');
      c.rotor([t.x, 0, t.z], { speed: 0.9 }, (rb) => {
        // shaft with a Rushton turbine above the sparger (gas dispersion) and hydrofoils above (bulk blending)
        rb.cyl(0, padH + D * 0.2, 0, clamp(D * 0.012, 0.06, 0.16), yApex - padH - D * 0.2, 'stainless', { seg: 8 });
        F.impeller(rb, padH + D * 0.22, di, 'rushton');
        F.impeller(rb, padH + D * 0.22 + H * 0.3, di, 'hydrofoil');
        if (H > 1.2 * D) F.impeller(rb, padH + D * 0.22 + H * 0.58, di, 'hydrofoil');
      });
    }

    // bubbles: instanced spheres rising from each sparger, drawn only when aerated
    const per = c.hi ? 70 : 30;
    const nb = per * tanks.length;
    const bubbleMat = new THREE.MeshStandardMaterial({ color: 0xffffff, transparent: true, opacity: 0.55, roughness: 0.1, depthWrite: false });
    bubbleMat.userData.eqFluid = true;
    const bubbles = new THREE.InstancedMesh(new THREE.SphereGeometry(1, 8, 6), bubbleMat, nb);
    bubbles.frustumCulled = false;
    bubbles.name = 'bubbles';
    bubbles.renderOrder = 2;
    let seed = 11;
    const rnd = () => { seed = (seed * 16807) % 2147483647; return seed / 2147483647; };
    const seeds = [];
    for (let i = 0; i < nb; i++) {
      const t = tanks[i % tanks.length];
      const a = rnd() * TAU, rr = di * 0.4 * (0.5 + rnd() * 1.6);
      seeds.push({ x: t.x + Math.min(rr, r * 0.9) * Math.sin(a), z: t.z + Math.min(rr, r * 0.9) * Math.cos(a), phase: rnd(), speed: 0.1 + rnd() * 0.08, size: (0.1 + rnd() * 0.14) * clamp(D / 14, 0.25, 1.2), wob: rnd() * TAU });
    }
    const bm = new THREE.Matrix4(), bp = new THREE.Vector3(), bs = new THREE.Vector3();
    dyn.animateBubbles = (time) => {
      const top = st.hLiq ?? H * 0.7;
      const base = padH + D * 0.12;
      for (let i = 0; i < nb; i++) {
        const sd = seeds[i];
        const u = (sd.phase + time * sd.speed) % 1;
        const y = base + u * Math.max(0.1, yLiq0 + top - base);
        const spread = 1 + u * 1.2;                         // the plume widens as it rises
        const tk = tanks[i % tanks.length];
        bp.set(tk.x + (sd.x - tk.x) * spread + 0.15 * Math.sin(time * 2 + sd.wob), y, tk.z + (sd.z - tk.z) * spread + 0.15 * Math.cos(time * 1.7 + sd.wob));
        const dx = bp.x - tk.x, dz = bp.z - tk.z, rr = Math.hypot(dx, dz), lim = r * 0.93;
        if (rr > lim) { bp.x = tk.x + dx * lim / rr; bp.z = tk.z + dz * lim / rr; }
        const sz = sd.size * (0.7 + 0.5 * u);               // bubbles grow as hydrostatic pressure drops
        bubbles.setMatrixAt(i, bm.compose(bp, q0, bs.set(sz, sz, sz)));
      }
      bubbles.instanceMatrix.needsUpdate = true;
    };
    c.object(bubbles);
    dyn.bubbles = bubbles;

    // ripple rings on the broth surface during a spike (one instance per tank)
    const rippleMat = new THREE.MeshBasicMaterial({ color: paletteColor('accent', c.theme), transparent: true, opacity: 0.9, depthWrite: false });
    rippleMat.userData.eqFluid = true;
    const ripple = new THREE.InstancedMesh(new THREE.TorusGeometry(r * 0.8, 0.12, 6, 40).rotateX(Math.PI / 2), rippleMat, tanks.length);
    ripple.visible = false;
    ripple.frustumCulled = false;
    ripple.name = 'spike-ripple';
    c.object(ripple);
    dyn.ripple = ripple;
    dyn.placeRipples = (k, y) => {
      const sz = 0.15 + k;
      for (let i = 0; i < tanks.length; i++) ripple.setMatrixAt(i, bm.compose(bp.set(tanks[i].x, y, tanks[i].z), q0, bs.set(sz, 1, sz)));
      ripple.instanceMatrix.needsUpdate = true;
    };

    apply();
    dyn.placeRipples(0, yLiq0 + (Number.isFinite(st.hLiq) ? st.hLiq : 0) + 0.03);
    dyn.animateBubbles(0);
  });
}

function mergeGeo(list) {
  let n = 0;
  const flat = list.map((g) => { const ng = g.index ? g.toNonIndexed() : g; n += ng.getAttribute('position').count; return ng; });
  const pos = new Float32Array(n * 3), nor = new Float32Array(n * 3);
  let o = 0;
  for (const g of flat) {
    pos.set(g.getAttribute('position').array, o * 3);
    nor.set(g.getAttribute('normal').array, o * 3);
    o += g.getAttribute('position').count;
  }
  const out = new THREE.BufferGeometry();
  out.setAttribute('position', new THREE.BufferAttribute(pos, 3));
  out.setAttribute('normal', new THREE.BufferAttribute(nor, 3));
  return out;
}
