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
// each (every tank of the design is drawn, in bays of two rows along a pipe
// alley: one bay up to 12 tanks, two bays up to 32, ...), H/D = 1.5 as usual
// for large corn-ethanol fermentors. Every tank has a jacketed lower shell,
// an external recirculation cooling loop (pump + plate exchanger), a
// top-entering agitator, an air sparger and a vent to the common header. The
// alley carries the feed, spike-feed, yeast and air headers.
//
// A battery runs its batches staggered, so the tanks are shown at different
// points of the batch cycle (filling, fermenting, emptying), taken from the
// design's loading, fermentation and cleaning times. ONE tank, marked with an
// orange collar, follows the fermentation lab instead:
// `setFermentorFrame(frame)` (README section 2, `fermentor:frame`) sets its
// liquid level from `volumeFraction` (1 = the design working volume, which
// leaves the design headspace), its broth colour on an ordered ramp from the
// glucose-rich start to the product-rich end, bubbles only while `aerated`,
// and a pulse on its spike-feed nozzle when `spike` is set. The optional
// frame fields `progress`, `glucoseFraction`, `ethanolFraction`,
// `isobutanolFraction` and `label` are used when present.
import * as THREE from 'three';
import * as F from '../fittings.js';
import * as G from '../primitives.js';
import { clamp, cylinderFromVolume } from '../design.js';
import { createFluidMaterial, paletteColor } from '../materials.js';

const TAU = Math.PI * 2;

const num = (x) => (typeof x === 'number' && Number.isFinite(x) ? x : null);
const C = {
  start: new THREE.Color(0x6a4420),    // glucose-rich mash: dark brown
  mid: new THREE.Color(0xb98a3a),      // ochre
  end: new THREE.Color(0xf2d25c),      // ethanol-rich beer: pale gold
  iso: new THREE.Color(0xe2604e),      // isobutanol-rich broth: coral
};

/**
 * How far a batch has moved from its glucose-rich start (0) to its
 * product-rich end (1). Uses the relative pools of a lab frame when present
 * (`ethanolFraction`, `isobutanolFraction`, `glucoseFraction`), otherwise
 * the concentrations in g/L, otherwise `progress`.
 */
export function brothProgress(frame) {
  const g = num(frame.glucose) ?? 0, e = num(frame.ethanol) ?? 0, i = num(frame.isobutanol) ?? 0;
  const gf = num(frame.glucoseFraction), ef = num(frame.ethanolFraction), jf = num(frame.isobutanolFraction);
  if (ef != null || jf != null) {
    const prod = Math.max(ef ?? 0, jf ?? 0);
    return clamp(0.7 * prod + 0.3 * (gf != null ? 1 - gf : prod), 0, 1);
  }
  const P = e + 3 * i;
  if (P + g > 0) return clamp(P / (P + g + 5), 0, 1);
  return clamp(num(frame.progress) ?? 0, 0, 1);
}

/**
 * Broth colour of a frame: one ordered ramp, dark brown (glucose-rich
 * start) -> ochre -> pale gold (ethanol-rich end); the product-rich end
 * turns coral in proportion to the isobutanol share, so the ethanol and
 * isobutanol scenarios look different at a glance.
 */
export function brothColor(frame, out = new THREE.Color()) {
  const u = brothProgress(frame);
  if (u < 0.5) out.copy(C.start).lerp(C.mid, u * 2); else out.copy(C.mid).lerp(C.end, u * 2 - 1);
  const e = num(frame.ethanol) ?? 0, i = num(frame.isobutanol) ?? 0;
  const share = e + 3 * i > 0 ? (3 * i) / (e + 3 * i) : 0;
  return out.lerp(C.iso, 0.8 * share * u);
}

/**
 * The state of a tank standing at fraction `phase` of the plant's batch
 * cycle (filling -> fermenting -> emptying and cleaning), from the design's
 * loading, fermentation and cleaning times and its final titers.
 */
function cycleState(phase, cyc) {
  const t = phase * cyc.total;
  if (t < cyc.load) {
    const k = t / cyc.load;
    return { stage: 'filling', volumeFraction: 0.06 + (cyc.v0 - 0.06) * k, glucose: cyc.glucose0, ethanol: 0, isobutanol: 0, aerated: false, progress: 0 };
  }
  if (t < cyc.load + cyc.ferm) {
    const p = (t - cyc.load) / cyc.ferm;
    return {
      stage: 'fermenting', volumeFraction: cyc.v0 + (1 - cyc.v0) * p,
      glucose: cyc.glucose0 * (1 - p) * (1 - p), ethanol: cyc.ethanol * p, isobutanol: cyc.isobutanol * p,
      aerated: p * cyc.ferm < cyc.airOff, progress: p,
    };
  }
  const k = (t - cyc.load - cyc.ferm) / Math.max(1e-6, cyc.clean);
  return { stage: 'emptying', volumeFraction: Math.max(0, 1 - k / 0.6), glucose: 0, ethanol: cyc.ethanol, isobutanol: cyc.isobutanol, aerated: false, progress: 1 };
}

export function fermentor(b, d) {
  // (the alley equipment is drawn at real size, so the tanks have a 4 m diameter floor)
  const Vdata = d.num(['Reactor volume', 'Total volume', 'Volume'], 'volume', 3000);
  const V = Math.max(Vdata, 80);
  const N = d.count(['Number of reactors'], 4, 1);                 // every reactor of the design is drawn
  const FILL = clamp(d.extraNum('working_volume_fraction', 0.9), 0.5, 0.95);   // liquid height at volumeFraction = 1
  const { D, H } = cylinderFromVolume(V, 1.5);
  const r = D / 2;
  const padH = 0.5;
  const roofH = r / 5;
  const yEave = padH + H, yApex = yEave + roofH;
  const A = 4.0;                                   // half width of the pipe alley
  // bays of two rows along a pipe alley: 1 bay up to 12 tanks, 2 up to 32, 3 up to 48, ...
  const bays = N <= 12 ? 1 : Math.ceil(N / 12);
  const sides = N >= 4 ? [-1, 1] : [-1];
  const rowsTotal = bays * sides.length;
  const cols = Math.ceil(N / rowsTotal);
  const pitch = D + 2.2;
  const bayPitch = 2 * (A + D) + 6.0;              // 6 m access road between the bays
  const bayZ = (k) => (k - (bays - 1) / 2) * bayPitch;
  const xs = (i) => (i - (cols - 1) / 2) * pitch;
  const tanks = [];
  for (let i = 0; i < N; i++) {
    const row = i % rowsTotal, bay = Math.floor(row / sides.length), side = sides[row % sides.length];
    const x = xs(Math.floor(i / rowsTotal)), z = side * (A + r);
    tanks.push({ index: i, x, z, zg: bayZ(bay) + z, side, bay });
  }
  // the tank that follows the lab batch: west end of the south-most row
  const lab = tanks.reduce((best, t) => (t.x < best.x - 0.01 || (Math.abs(t.x - best.x) < 0.01 && t.zg > best.zg) ? t : best), tanks[0]).index;
  const xa = xs(0) - r * 0.55, xb = xs(cols - 1) + r * 0.55;      // rack extent
  const yRack = clamp(H * 0.25, 4.5, 6.0);
  const s = clamp(D * 0.16, 1.0, 2.6);                             // agitator drive scale
  const rFeed = clamp(D * 0.014, 0.1, 0.22);
  const ySpike = yEave - 1.2;
  const yLiq0 = padH + 0.02;
  const chord = (dx) => Math.sqrt(Math.max(0.04, r * r - dx * dx));     // half chord of a tank at offset dx
  const yVent = yEave + 0.9;                       // vent header, under the catwalk
  const yCat = yApex + 0.25;                       // catwalk / roof walkway level
  const xt = xb + (xs(cols - 1) + r - xb) + 2.4;   // stair tower at the east end of each alley
  const tw = 1.5;
  const headers = [
    { z: -0.9, r: rFeed, key: 'pipe' },             // in 0  initial glucose feed
    { z: -0.3, r: 0.06, key: 'pipe' },              // in 1  yeast
    { z: 0.9, r: rFeed * 0.75, key: 'pipe' },       // in 2  glucose spike feed
    { z: 0.3, r: rFeed * 0.8, key: 'svcGas' },      // in 3  compressed air
  ];
  // several bays: inlet headers meet on a tiered pipe bridge across the west end
  const xc = xs(0) - r - 1.8;                      // clear of the tanks between two alleys
  const tierY = (i) => yRack + 0.8 * i;
  const xVent = xt + tw + 1.8, xBeer = xt + tw + 2.6, xOut = xt + tw + 3.4;

  const gaugeSites = [];
  let spikeSite = null, airSite = null;

  // ------------------------------------------------------------- one bay
  function drawBay(k) {
    for (const t of tanks) {
      if (t.bay !== k) continue;
      const toAlley = -t.side;                      // z direction from the tank towards the alley
      const isLab = t.index === lab;
      F.padRound(b, r + 0.5, padH, t.x, t.z);
      const sh = b.shell(t.x, padH, t.z, { gap: 2.1 });
      sh.lathe([[r, 0], [r, H], [r + 0.08, H], [r + 0.08, H + 0.06], [0, H + roofH + 0.06]], 'stainless');
      if (b.hi) for (let y = 2.4; y < H - 0.5; y += 2.4) sh.lathe([[r + 0.012, y - 0.025], [r + 0.012, y + 0.025]], 'stainless', { shade: 0.88, rim: false });
      // cooling jacket: three dimple-jacket zones on the lower shell
      for (let j = 0; j < 3; j++) {
        const y0 = H * (0.08 + j * 0.19), y1 = y0 + H * 0.15;
        sh.lathe([[r, y0], [r + 0.07, y0 + 0.07], [r + 0.07, y1 - 0.07], [r, y1]], 'insulation', { shade: 0.94, rim: false });
      }
      // the lab-batch tank wears an orange collar under the eave
      if (isLab) sh.lathe([[r + 0.02, H * 0.9], [r + 0.16, H * 0.9 + 0.1], [r + 0.16, H * 0.97 - 0.1], [r + 0.02, H * 0.97]], 'accent', { rim: false });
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
      if (isLab) spikeSite = b.world([t.x + 0.7, ySpike, t.z + toAlley * (chord(0.7) + 0.14)]);
      b.pipe([[t.x - 0.7, yRack, 0.3], [t.x - 0.7, yRack - 0.5, 0.3], [t.x - 0.7, yRack - 0.5, zShell - toAlley * 0.4], [t.x - 0.7, padH + 0.9, zShell - toAlley * 0.4],
        [t.x - 0.7, padH + 0.9, t.z + toAlley * chord(0.7)]], rFeed * 0.75, 'svcGas', { bend: 0.3 });
      if (isLab) airSite = b.world([t.x - 0.7, padH + 0.9, t.z + toAlley * (chord(0.7) + 0.12)]);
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
      if (b.hi && N <= 12) for (let j = 0; j < 9; j++) b.box(xe - 0.44 + j * 0.11, 0.33, zl, 0.02, 1.54, 0.8, 'steelDark');
      b.rod([xe - 0.6, 1.95, zl + 0.3], [xe + 0.6, 1.95, zl + 0.3], 0.03, 'flange', { seg: 6 });
      b.rod([xe - 0.6, 1.95, zl - 0.3], [xe + 0.6, 1.95, zl - 0.3], 0.03, 'flange', { seg: 6 });
      b.pipe([[xl + 0.6, 1.15, zl - 0.144], [xl + 0.6, 1.6, zl - 0.144], [xe + 0.6, 1.6, zl - 0.144]], 0.11, 'pipe', { bend: 0.25 });
      const zr = t.z + toAlley * chord(xe - 0.9 - t.x);
      const yRet = padH + H * 0.66;
      b.pipe([[xe - 0.6, 1.6, zl], [xe - 0.9, 1.6, zl], [xe - 0.9, 1.6, zr - toAlley * 0.4], [xe - 0.9, yRet, zr - toAlley * 0.4], [xe - 0.9, yRet, zr]], 0.11, 'pipe', { bend: 0.3 });
      b.nozzle([xe + 0.25, 0.6, zl - toAlley * 0.45], [0, 0, -toAlley], 0.08, 0.3, 'svcWater');     // chilled water in/out
      b.nozzle([xe - 0.25, 1.5, zl - toAlley * 0.45], [0, 0, -toAlley], 0.08, 0.3, 'svcWater');
      // level gauge on the outer side (its fill is animated); a tick marks the working level
      const gz = t.z - toAlley * (r + 0.2);
      b.box(t.x, padH + 0.3, gz, 0.42, H * FILL + 0.3, 0.1, 'dark');
      for (const yy of [padH + 0.6, padH + H * FILL]) b.rod([t.x, yy, t.z - toAlley * r], [t.x, yy, gz], 0.04, 'pipe', { seg: 6 });
      const gw = b.world([t.x, 0, gz - toAlley * 0.06]);
      gaugeSites[t.index] = { x: gw.x, z: gw.z };
    }

    // ---- alley: rack, headers
    F.frame(b, xa, -1.35, xb, 1.35, [yRack - 0.25], { nx: Math.max(1, Math.round((xb - xa) / 7)), nz: 1, col: 0.22 });
    headers.forEach((h, i) => {
      if (bays === 1) {
        b.rod([xa - 1.2, yRack, h.z], [xb + 0.4, yRack, h.z], h.r, h.key);
        b.port('in', [xa - 1.2, yRack, h.z], [-1, 0, 0], { r: h.r, index: i, len: 0.3 });
      } else {
        b.rod([xa - 0.9, yRack, h.z], [xb + 0.4, yRack, h.z], h.r, h.key);
        // up to this header's tier of the pipe bridge
        const pts = i === 0 ? [[xa - 0.9, yRack, h.z], [xc, yRack, h.z]]
          : [[xa - 0.9, yRack, h.z], [xa - 1.4, yRack, h.z], [xa - 1.4, tierY(i), h.z], [xc, tierY(i), h.z]];
        b.pipe(pts, h.r, h.key, { bend: Math.max(0.15, h.r * 2) });
      }
    });
    // stair tower at the east end, catwalk along the alley at roof level
    F.frame(b, xt - tw, -tw, xt + tw, tw, [yCat], { nx: 1, nz: 1, brace: false, col: 0.2 });
    const flights = Math.max(2, Math.round(yCat / 3.4));
    const rise = yCat / flights;
    for (let j = 0; j < flights; j++) {
      const dir = j % 2 === 0 ? 1 : -1;
      const z0 = dir > 0 ? -tw + 0.55 : tw - 0.55;
      F.stairs(b, [xt + (j % 2 === 0 ? -0.65 : 0.65), j * rise, z0], [xt + (j % 2 === 0 ? -0.65 : 0.65), (j + 1) * rise, -z0], 0.9);
      if (j < flights - 1) b.box(xt, (j + 1) * rise - 0.06, -z0 + dir * 0.3, 2 * tw - 0.3, 0.06, 0.55, 'galvanized');
    }
    F.platformRect(b, xs(0) + 0.9, -0.6, xt + tw, 0.6, yCat, { rails: '' });
    F.handrail(b, [[xs(0) + 0.9, -0.56], [xs(0) + 0.9, 0.56]], yCat);
    for (const side of [-1, 1]) {
      // side rails, open where a tank walkway joins the catwalk
      let x = xs(0) + 0.9;
      const gaps = tanks.filter((t) => t.bay === k && t.side === side).map((t) => [t.x + 0.9, t.x + 1.9]).sort((p, q) => p[0] - q[0]);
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
    b.pipe([[xv0, yVent, 1.2], [xt + tw + 1.0, yVent, 1.2], [xt + tw + 1.0, 6.0, 1.2], [xVent, 6.0, 1.2]], 0.22, 'stainless', { bend: 0.6 });
    b.rod([xs(0) - 1.6, padH + 0.5, -1.9], [bays === 1 ? xVent : xBeer, padH + 0.5, -1.9], rFeed * 1.1, 'pipe');
    for (let x = xs(0); x < xt; x += 6) F.pipeSupport(b, x + 2.2, padH + 0.5, -1.9, rFeed * 1.1);
    if (bays === 1) {
      b.port('out', [xVent, 6.0, 1.2], [1, 0, 0], { r: 0.22, index: 0, len: 0.3 });
      b.port('out', [xVent, padH + 0.5, -1.9], [1, 0, 0], { r: rFeed * 1.1, index: 1, len: 0.3 });
    }
  }
  for (let k = 0; k < bays; k++) b.at({ z: bayZ(k) }, () => drawBay(k));

  // ------------------------------------------- manifolds joining the bays
  if (bays > 1) {
    const zA = bayZ(0), zB = bayZ(bays - 1);
    // west pipe bridge: one tier per inlet header, a tee to the battery limit at its middle
    F.frame(b, xc - 0.5, zA - 1.35, xc + 0.5, zB + 1.35, headers.map((h, i) => tierY(i) - h.r - 0.02),
      { nx: 1, nz: Math.max(2, Math.round((zB - zA + 2.7) / 8)), col: 0.2, brace: false });
    headers.forEach((h, i) => {
      b.rod([xc, tierY(i), zA + h.z], [xc, tierY(i), zB + h.z], h.r, h.key);
      for (const z of [zA + h.z, zB + h.z]) b.sphere(xc, tierY(i), z, h.r * 1.05, h.key, { seg: 8 });
      b.rod([xc, tierY(i), 0], [xc - 1.0, tierY(i), 0], h.r, h.key);
      b.port('in', [xc - 1.0, tierY(i), 0], [-1, 0, 0], { r: h.r, index: i, len: 0.3 });
    });
    // east collectors: vent gas at 6 m, beer at grade
    b.rod([xVent, 6.0, zA + 1.2], [xVent, 6.0, zB + 1.2], 0.24, 'stainless');
    for (const z of [zA + 1.2, zB + 1.2]) b.sphere(xVent, 6.0, z, 0.25, 'stainless', { seg: 10 });
    b.rod([xVent, 6.0, 0], [xOut, 6.0, 0], 0.24, 'stainless');
    b.port('out', [xOut, 6.0, 0], [1, 0, 0], { r: 0.24, index: 0, len: 0.3 });
    const rB = rFeed * 1.25;
    b.rod([xBeer, padH + 0.5, zA - 1.9], [xBeer, padH + 0.5, zB - 1.9], rB, 'pipe');
    for (const z of [zA - 1.9, zB - 1.9]) b.sphere(xBeer, padH + 0.5, z, rB * 1.05, 'pipe', { seg: 8 });
    b.rod([xBeer, padH + 0.5, 0], [xOut, padH + 0.5, 0], rB, 'pipe');
    b.port('out', [xOut, padH + 0.5, 0], [1, 0, 0], { r: rB, index: 1, len: 0.3 });
    const nSup = Math.max(2, Math.round((zB - zA) / 8));
    for (let j = 0; j <= nSup; j++) {
      const z = zA + 3.4 + (zB - zA - 5.0) * j / nSup;
      b.box(xVent, 0, z, 0.3, 0.05, 0.3, 'concrete');
      b.box(xVent, 0.05, z, 0.16, 6.0 - 0.24 - 0.05, 0.16, 'steelDark');
      F.pipeSupport(b, xBeer, padH + 0.5, z + 0.6, rB, 'z');
    }
  }
  const xPortW = bays === 1 ? xa - 1.2 : xc - 1.0;
  b.restPorts('in', (j) => ({ pos: [xPortW, yRack - 0.7, -0.9 + j * 0.5], dir: [-1, 0, 0], r: 0.08 }));
  b.restPorts('out', (j) => ({ pos: [bays === 1 ? xVent : xOut, padH + 1.4 + j * 0.5, bays === 1 ? -1.9 : 1.0], dir: [1, 0, 0], r: 0.1 }));

  // ---------------------------------------------- batch cycle of the plant
  const ex = d.extra;
  const ferm = Math.max(1, num(ex.tau) ?? 48);
  const cyc = {
    load: Math.max(0.5, num(ex.loading_time) ?? d.num('Loading time', null, 6)),
    ferm,
    clean: Math.max(0.5, num(ex.cleaning_and_unloading_time) ?? 3),
    v0: (num(ex.n_spikes) ?? 0) > 0 ? 0.7 : 1,      // a fed batch starts part full and is topped up by its spike feeds
    glucose0: 160,
    ethanol: Math.max(0, num(ex.ethanol_titer) ?? 100),
    isobutanol: Math.max(0, num(ex.isobutanol_titer) ?? 0),
    airOff: (num(ex.air_flow_kmol_per_h) ?? 0) > 0 ? (num(ex.tau_stop_aeration) ?? 0) : 0,
  };
  cyc.total = cyc.load + cyc.ferm + cyc.clean;
  // tanks are started one after the other; the lab-batch tank idles mid-fermentation
  const order = tanks.map((t) => t.index).sort((p, q) => (p === lab ? -1 : q === lab ? 1 : p - q));
  const statics = [];
  order.forEach((idx, j) => {
    const phase = ((cyc.load + 0.55 * cyc.ferm) / cyc.total + j / N) % 1;
    statics[idx] = cycleState(phase, cyc);
  });
  const stages = { filling: 0, fermenting: 0, emptying: 0 };
  for (const st0 of statics) stages[st0.stage]++;

  const tLab = tanks[lab];
  const labAnchor = G.V(tLab.x, yApex + s * 1.6 + 1.2, tLab.zg);
  b.anchors.labBatch = labAnchor;
  const labBatch = { tank: lab, anchor: labAnchor, label: null, playing: false };
  b.api.labBatch = labBatch;
  b.info = {
    reactors: N, reactorVolume: V, diameter: D, height: H, layout: `${rowsTotal} x ${cols}`, bays,
    workingVolumeFraction: FILL, labTank: lab, cycle: { loading: cyc.load, fermentation: cyc.ferm, cleaning: cyc.clean }, stages,
  };
  b.notes.push(`All ${N} fermentors of the design are drawn at their design size (${Math.round(V)} m³ each).`);
  b.notes.push('The tank with the orange collar plays the batch from the fermentation lab. The other tanks are frozen at staggered points of the batch cycle (filling, fermenting, emptying), because a real battery starts its batches one after the other.');
  b.notes.push(`A full tank is filled to ${Math.round(FILL * 100)} % of its height: the design working volume. The space above is headspace for foam and gas.`);
  if (Vdata < 80) b.notes.push(`Each tank is drawn at 80 m³ (the design says ${Vdata.toFixed(1)} m³) so that it can be seen.`);
  b.labelAnchor = G.V(0, yApex + s * 1.6 + 2.0, 0);

  // ------------------------------------------------------ animated state
  const st = { frame: null, pulse: 0, lastUpdate: -1, states: statics.map((x) => ({ ...x, color: brothColor(x), hLiq: 0 })) };
  const dyn = { liquid: null, bubbles: null, ripple: null };
  const m4 = new THREE.Matrix4(), q0 = new THREE.Quaternion(), sc = new THREE.Vector3(), p3 = new THREE.Vector3();

  // level gauges (always visible): one instance per tank, scaled in Y
  const gaugeMat = createFluidMaterial(0xffffff, b.theme, 1);
  gaugeMat.userData.eqFluid = true;
  const gauge = new THREE.InstancedMesh(G.box(0.3, 1, 0.06), gaugeMat, N);
  gauge.name = 'level-gauges';
  gauge.frustumCulled = false;
  b.object(gauge);

  // spike beacon: a ring on the lab tank's spike-feed nozzle, shown only while pulsing
  const beaconMat = new THREE.MeshBasicMaterial({ color: paletteColor('accent', b.theme), transparent: true, opacity: 0.9, depthWrite: false });
  beaconMat.userData.eqFluid = true;
  const beacon = new THREE.Mesh(new THREE.TorusGeometry(0.9, 0.14, 6, 28).rotateX(Math.PI / 2), beaconMat);
  beacon.name = 'spike-beacon';
  beacon.position.copy(spikeSite);
  beacon.visible = false;
  b.object(beacon);
  function placeBeacon(k) {
    // k: 0 -> 1 over the pulse; the ring grows and fades
    beacon.scale.setScalar(1 + 2.6 * k);
    beaconMat.opacity = 0.95 * (1 - k * 0.8);
  }
  // air-on marker: a yellow ring on the lab tank's air inlet while the batch is aerated
  const airMat = new THREE.MeshBasicMaterial({ color: paletteColor('svcGas', b.theme), transparent: true, opacity: 0.9, depthWrite: false });
  airMat.userData.eqFluid = true;
  const airRing = new THREE.Mesh(new THREE.TorusGeometry(0.42, 0.09, 6, 20).rotateX(Math.PI / 2), airMat);
  airRing.name = 'air-on';
  airRing.position.copy(airSite);
  b.object(airRing);
  b.api.onTheme = (theme) => {
    beaconMat.color.copy(paletteColor('accent', theme));
    airMat.color.copy(paletteColor('svcGas', theme));
    if (dyn.ripple) dyn.ripple.material.color.copy(paletteColor('accent', theme));
  };

  function apply() {
    for (let i = 0; i < N; i++) {
      const t = tanks[i];
      const x = st.states[i];
      if (i === lab) {
        const f = st.frame ?? statics[i];
        x.volumeFraction = f.volumeFraction ?? 0; x.aerated = !!f.aerated;
        brothColor(f, x.color);
      }
      x.hLiq = Math.max(0.02, clamp(x.volumeFraction ?? 0, 0, 1) * FILL * H);
      gauge.setMatrixAt(i, m4.compose(p3.set(gaugeSites[i].x, padH + 0.4, gaugeSites[i].z), q0, sc.set(1, x.hLiq, 1)));
      gauge.setColorAt(i, x.color);
      if (dyn.liquid) {
        dyn.liquid.setMatrixAt(i, m4.compose(p3.set(t.x, yLiq0, t.zg), q0, sc.set(1, x.hLiq, 1)));
        dyn.liquid.setColorAt(i, x.color);
      }
    }
    gauge.instanceMatrix.needsUpdate = true;
    gauge.instanceColor.needsUpdate = true;
    if (dyn.liquid) { dyn.liquid.instanceMatrix.needsUpdate = true; dyn.liquid.instanceColor.needsUpdate = true; }
    airRing.visible = st.states[lab].aerated;
    if (dyn.bubbles) dyn.animateBubbles(st.time ?? 0);
  }

  /** Animate the lab-batch tank from a `fermentor:frame` payload; `null` ends playback. */
  function setFermentorFrame(frame) {
    st.frame = frame ? { volumeFraction: 1, glucose: 0, ethanol: 0, isobutanol: 0, aerated: false, spike: false, ...frame } : null;
    labBatch.label = frame && typeof frame.label === 'string' ? frame.label : null;
    labBatch.playing = !!frame;
    if (frame && frame.spike) {
      st.pulse = 1;
      beacon.visible = true;
      placeBeacon(0.15);
    } else if (!frame || performance.now() - st.lastUpdate > 500) {
      // nobody is driving update(): do not leave a stale beacon on screen
      st.pulse = 0;
      beacon.visible = false;
    }
    apply();
  }
  b.api.setFermentorFrame = setFermentorFrame;
  apply();

  b.onUpdate((dt, t, flowing, cutOn) => {
    st.lastUpdate = performance.now();
    st.time = t;
    if (st.pulse > 0) {
      st.pulse = Math.max(0, st.pulse - dt / 1.4);
      const k = 1 - st.pulse;
      placeBeacon(k);
      beacon.visible = st.pulse > 0;
      if (dyn.ripple) {
        dyn.ripple.visible = cutOn && st.pulse > 0;
        dyn.placeRipple(k);
        dyn.ripple.material.opacity = 0.9 * st.pulse;
      }
    } else if (dyn.ripple) dyn.ripple.visible = false;
    if (airRing.visible) airRing.scale.setScalar(1 + 0.25 * Math.sin(t * 5));
    if (cutOn && dyn.bubbles) dyn.animateBubbles(t);
  });

  // ------------------------------------------------------------ internals
  b.internals((c) => {
    // broth: one instance per tank, unit height, scaled to its level and coloured by its state
    const liquidMat = createFluidMaterial(0xffffff, c.theme, 0.84);
    liquidMat.userData.eqFluid = true;
    const liquid = new THREE.InstancedMesh(G.cylinder(r * 0.985, r * 0.985, 1, c.seg(r)), liquidMat, N);
    liquid.name = 'broth';
    liquid.renderOrder = 1;
    liquid.frustumCulled = false;
    c.object(liquid);
    dyn.liquid = liquid;

    const di = D * 0.36;                                   // impeller diameter ~ D/3
    for (const t of tanks) {
      // baffles (D/12), sparger ring under the bottom impeller, dip pipe of the spike feed
      for (let i = 0; i < 4; i++) {
        const a = Math.PI / 4 + i * Math.PI / 2;
        c.box(t.x + (r - D / 24 - 0.05) * Math.sin(a), padH + 0.4, t.zg + (r - D / 24 - 0.05) * Math.cos(a), 0.03, H * 0.86, D / 12, 'stainless', { ry: a });
      }
      c.torus(t.x, padH + D * 0.12, t.zg, di * 0.4, 0.09, 'svcGas', { seg: 28 });
      c.rod([t.x - 0.7, padH + 0.9, t.zg - t.side * (r - 0.05)], [t.x - 0.7, padH + 0.9, t.zg - t.side * di * 0.38], 0.08, 'svcGas');
      c.rod([t.x - 0.7, padH + 0.9, t.zg - t.side * di * 0.38], [t.x - 0.5, padH + D * 0.12, t.zg - t.side * di * 0.38], 0.08, 'svcGas');
      c.rod([t.x + 0.7, ySpike, t.zg - t.side * (r - 0.05)], [t.x + 0.7, ySpike, t.zg - t.side * (r - 1.0)], rFeed * 0.7, 'accent');
      // working-level mark on the wall (the level of a full batch)
      c.torus(t.x, padH + FILL * H, t.zg, r * 0.985, 0.035, 'steelDark', { seg: c.seg(r) });
      c.rotor([t.x, 0, t.zg], { speed: 0.9 }, (rb) => {
        // shaft with a Rushton turbine above the sparger (gas dispersion) and hydrofoils above (bulk blending)
        rb.cyl(0, padH + D * 0.2, 0, clamp(D * 0.012, 0.06, 0.16), yApex - padH - D * 0.2, 'stainless', { seg: 8 });
        F.impeller(rb, padH + D * 0.22, di, 'rushton');
        F.impeller(rb, padH + D * 0.22 + H * 0.3, di, 'hydrofoil');
        if (H > 1.2 * D) F.impeller(rb, padH + D * 0.22 + H * 0.58, di, 'hydrofoil');
      });
    }

    // bubbles: instanced spheres rising from the sparger of every tank that is being aerated
    const per = c.hi ? clamp(Math.round(640 / N), 28, 90) : 24;
    const nb = per * N;
    const bubbleMat = new THREE.MeshStandardMaterial({ color: 0xffffff, transparent: true, opacity: 0.6, roughness: 0.1, depthWrite: false });
    bubbleMat.userData.eqFluid = true;
    const bubbles = new THREE.InstancedMesh(new THREE.SphereGeometry(1, 8, 6), bubbleMat, nb);
    bubbles.frustumCulled = false;
    bubbles.name = 'bubbles';
    bubbles.renderOrder = 2;
    let seed = 11;
    const rnd = () => { seed = (seed * 16807) % 2147483647; return seed / 2147483647; };
    const seeds = [];
    for (let i = 0; i < nb; i++) {
      const a = rnd() * TAU, rr = Math.min(di * 0.4 * (0.5 + rnd() * 1.6), r * 0.9);
      seeds.push({ dx: rr * Math.sin(a), dz: rr * Math.cos(a), phase: rnd(), speed: 0.1 + rnd() * 0.08, size: (0.12 + rnd() * 0.16) * clamp(D / 14, 0.25, 1.2), wob: rnd() * TAU });
    }
    const bm = new THREE.Matrix4(), bp = new THREE.Vector3(), bs = new THREE.Vector3();
    dyn.animateBubbles = (time) => {
      const base = padH + D * 0.12;
      for (let i = 0; i < nb; i++) {
        const sd = seeds[i];
        const tk = tanks[i % N];
        const x = st.states[i % N];
        const top = yLiq0 + x.hLiq;
        if (!x.aerated || top - base < 0.3) { bubbles.setMatrixAt(i, bm.makeScale(0, 0, 0)); continue; }
        const u = (sd.phase + time * sd.speed) % 1;
        const y = base + u * (top - base);
        const spread = 1 + u * 1.2;                         // the plume widens as it rises
        bp.set(tk.x + sd.dx * spread + 0.15 * Math.sin(time * 2 + sd.wob), y, tk.zg + sd.dz * spread + 0.15 * Math.cos(time * 1.7 + sd.wob));
        const dx = bp.x - tk.x, dz = bp.z - tk.zg, rr = Math.hypot(dx, dz), lim = r * 0.93;
        if (rr > lim) { bp.x = tk.x + dx * lim / rr; bp.z = tk.zg + dz * lim / rr; }
        const sz = sd.size * (0.7 + 0.5 * u);               // bubbles grow as hydrostatic pressure drops
        bubbles.setMatrixAt(i, bm.compose(bp, q0, bs.set(sz, sz, sz)));
      }
      bubbles.instanceMatrix.needsUpdate = true;
    };
    c.object(bubbles);
    dyn.bubbles = bubbles;

    // ripple ring on the lab tank's broth surface during a spike
    const rippleMat = new THREE.MeshBasicMaterial({ color: paletteColor('accent', c.theme), transparent: true, opacity: 0.9, depthWrite: false });
    rippleMat.userData.eqFluid = true;
    const ripple = new THREE.Mesh(new THREE.TorusGeometry(r * 0.8, 0.14, 6, 40).rotateX(Math.PI / 2), rippleMat);
    ripple.visible = false;
    ripple.name = 'spike-ripple';
    c.object(ripple);
    dyn.ripple = ripple;
    dyn.placeRipple = (k) => {
      const sz = 0.15 + k;
      ripple.position.set(tLab.x, yLiq0 + st.states[lab].hLiq + 0.03, tLab.zg);
      ripple.scale.set(sz, 1, sz);
    };

    apply();
    dyn.placeRipple(0);
  });
}
