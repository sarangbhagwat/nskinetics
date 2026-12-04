// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Wastewater treatment train (high-rate anaerobic process): internal
// circulation reactor, anaerobic membrane bioreactor, polishing filter,
// belt thickener, reverse osmosis and biogas upgrading.
import * as THREE from 'three';
import * as F from '../fittings.js';
import * as G from '../primitives.js';
import { clamp, scaled } from '../design.js';

const TAU = Math.PI * 2;

// --------------------------------------------------------- anaerobic reactor
/**
 * Internal circulation (IC) reactor: a tall, slender tower made of two UASB
 * stages on top of each other. Biogas collected by the first-stage hoods
 * lifts water through the riser to the degassing tank on the roof; the
 * degassed water falls back through the downcomer to the bottom, which
 * recirculates and fluidises the granular sludge bed without a pump.
 *
 * Sized from "Total volume" (m3) at H/D = 3.5 (tower height limited to 26 m).
 * Ports: in 0 influent (bottom); outs biogas, effluent, waste sludge.
 */
export function anaerobic_reactor(b, d) {
  const V = d.num('Total volume', 'volume', 900);
  // tall and slender (H/D 3.5) for the internal circulation; taller than 26 m the tank is made wider instead
  let D = Math.cbrt(4 * V / (Math.PI * 3.5)), H = 3.5 * D;
  if (H > 26) { H = 26; D = Math.sqrt(4 * V / (Math.PI * H)); }
  const r = D / 2;
  const y0 = 0.4;
  F.padRound(b, r + 0.9, 0.4);
  F.pad(b, 6.5, 4.0, 0.25, r + 3.6, 0);
  const sh = b.shell(0, y0, 0, { gap: 1.9 });
  sh.lathe([[0, 0], [r, 0], [r, H], [0, H + r * 0.12]], 'steel');
  if (b.hi) for (let k = 1; k < 7; k++) b.torus(0, y0 + (k / 7) * H, 0, r + 0.01, 0.045, 'steelDark');
  // degassing tank (gas-liquid separator) on the roof
  const rg = r * 0.42, hg = clamp(D * 0.45, 1.8, 3.5), yg = y0 + H + r * 0.12 + 0.9;
  const xg = 0;
  F.legs(b, xg, 0, rg * 0.85, 4, y0 + H + 0.05, yg, 0.09);
  const dg = b.vessel(xg, yg, 0, { r: rg, h: hg, key: 'stainless', gap: 1.9 });
  // riser and downcomer nozzles between roof and degasser
  b.rod([-rg * 0.45, y0 + H, 0], [-rg * 0.45, yg, 0], rg * 0.2, 'pipe');
  b.rod([rg * 0.45, y0 + H, 0], [rg * 0.45, yg, 0], rg * 0.2, 'pipe');
  // roof handrail, spiral-free access: caged ladders with rest platforms on the north-west
  if (b.hi) {
    const n = 20, pts = [];
    for (let k = 0; k <= n; k++) { const a = (k / n) * TAU; pts.push([(r - 0.1) * Math.sin(a), (r - 0.1) * Math.cos(a)]); }
    F.handrail(b, pts, y0 + H);
  }
  const aL = -2.2, flights = Math.max(2, Math.ceil(H / 8));
  for (let k = 0; k < flights; k++) {
    const ya = y0 + (k / flights) * H, yb2 = y0 + ((k + 1) / flights) * H;
    const a = aL + (k % 2) * 0.32;
    F.ladder(b, (r + 0.02) * Math.sin(a), (r + 0.02) * Math.cos(a), ya, yb2, a, { cage: true, extend: k === flights - 1 ? 1.0 : 0.2 });
    if (k < flights - 1) F.platformRing(b, 0, yb2, 0, r + 0.02, r + 1.0, aL - 0.25, aL + 0.6, {});
  }
  const rp = clamp(r * 0.07, 0.1, 0.22);
  // influent: distribution ring main around the base feeding radial inlets
  b.arc(0, y0 + 0.7, 0, r + 0.35, -Math.PI * 0.95, -Math.PI * 0.05, rp, 'pipe');
  for (let k = 0; k < 4; k++) { const a = -Math.PI * (0.15 + 0.233 * k); b.rod([(r + 0.35) * Math.sin(a), y0 + 0.7, (r + 0.35) * Math.cos(a)], [(r - 0.05) * Math.sin(a), y0 + 0.7, (r - 0.05) * Math.cos(a)], rp * 0.7, 'pipe'); }
  b.pipe([[-(r + 0.35), y0 + 0.7, 0], [-(r + 1.4), y0 + 0.7, 0]], rp, 'pipe');
  b.port('in', [-(r + 1.4), y0 + 0.7, 0], [-1, 0, 0], { r: rp, index: 0 });
  // biogas: from the degasser dome down the east side
  const yTop = yg + hg + dg.depthTop;
  const xe = r + 0.45;
  b.pipe([[xg, yTop - 0.03, 0], [xg, yTop + 0.6, 0], [xe, yTop + 0.6, -r * 0.5], [xe, 3.2, -r * 0.5], [r + 7.4, 3.2, -r * 0.5]], rp * 0.8, 'svcGas', { bend: rp * 3 });
  b.port('out', [r + 7.4, 3.2, -r * 0.5], [1, 0, 0], { r: rp * 0.8, index: 0 });
  // effluent: overflow launder nozzle near the top, down to the effluent pump and cooler at grade
  const ye = y0 + H * 0.93;
  b.pipe([[r - 0.05, ye, 0.6], [xe, ye, 0.6], [xe, 1.0, 0.6], [r + 1.6, 1.0, 0.6]], rp, 'pipe', { bend: rp * 3 });
  let outE = null;
  b.at({ x: r + 2.4, y: 0.25, z: 0.6 }, () => {
    const ps = F.pumpSet(b, 1.7, { plinth: 0.12 });
    b.rod([-0.85, ps.suction.y, 0], ps.suction, ps.rs, 'pipe');
    b.rod([-0.85, 0.75, 0], [-0.85, ps.suction.y, 0], rp, 'pipe');
    // recirculation / temperature-control exchanger
    F.exchangerBody(b, 1.4, 1.0, 0.9, 0.32, 3.4, { headKey: 'svcWater' });
    F.saddles(b, [2.2, 4.0], 1.0, 0.9, 0.32, { pier: 0.3 });
    b.pipe([ps.discharge, [ps.discharge.x, 1.7, ps.discharge.z], [1.9, 1.7, ps.discharge.z], [1.9, 1.7, 0.9], [1.9, 1.3, 0.9]], ps.rd, 'pipe', { bend: 0.15 });
    b.pipe([[4.3, 1.3, 0.9], [4.3, 1.7, 0.9], [5.0, 1.7, 0.9]], ps.rd, 'pipe', { bend: 0.15 });
    outE = [5.0, 1.7, 0.9];
    b.port('out', outE, [1, 0, 0], { r: Math.max(0.09, ps.rd), index: 1 });
  });
  // waste sludge draw-off with its pump on the south side
  b.pipe([[0.8, y0 + 0.35, r - 0.05], [0.8, y0 + 0.35, r + 1.2]], rp * 0.8, 'pipe');
  F.valve(b, [0.8, y0 + 0.35, r + 0.6], [0, 0, 1], rp * 0.8, {});
  b.port('out', [0.8, y0 + 0.35, r + 1.2], [0, 0, 1], { r: rp * 0.8, index: 2 });
  F.manway(b, [(r - 0.02) * Math.sin(0.9), y0 + 1.2, (r - 0.02) * Math.cos(0.9)], [Math.sin(0.9), 0, Math.cos(0.9)], 0.32);
  b.restPorts('in', (k) => ({ pos: [-(r - 0.03), y0 + 1.6 + k * 0.5, 0], dir: [-1, 0, 0], r: 0.1 }));
  b.restPorts('out', (k) => ({ pos: [0, y0 + 1.4 + k * 0.5, -(r - 0.03)], dir: [0, 0, -1], r: 0.1 }));
  b.info = { totalVolume: V, diameter: D, height: H, HRT_h: d.raw('HRT')?.[0] };
  b.note('The tank holds the simulated total volume. Its tall, slender shape and the equipment around it are typical of this reactor type; the simulation gives only the volume.');
  b.labelAnchor = G.V(0, yTop + 2.2, 0);

  let bubbles = null;
  const seeds = [];
  b.internals((c) => {
    const ri = r * 0.975;
    // liquid, with the expanded granular sludge bed in the lower compartment
    F.liquid(c, 0, y0 + 0.03, 0, ri, H * 0.93, 'water', 0.3);
    c.cyl(0, y0 + 0.05, 0, ri * 0.99, H * 0.3, 'sludge', { layer: 'glass', alpha: 0.55 });
    c.cyl(0, y0 + 0.05 + H * 0.3, 0, ri * 0.99, H * 0.12, 'sludge', { layer: 'glass', alpha: 0.25 });
    // two three-phase separators: rows of gas hoods; first stage feeds the riser
    for (const [u, key] of [[0.5, 'accent'], [0.84, 'stainless']]) {
      const y = y0 + H * u;
      c.lathe(0, y, 0, [[ri * 0.98, 0], [ri * 0.6, ri * 0.28], [ri * 0.56, ri * 0.28], [ri * 0.94, 0]], key, { seg: 28 });
      c.lathe(0, y - ri * 0.1, 0, [[ri * 0.5, 0], [ri * 0.16, ri * 0.4], [ri * 0.12, ri * 0.4], [ri * 0.46, 0]], key, { seg: 22 });
    }
    // riser (gas lift) and downcomer
    c.rod([-rg * 0.45, y0 + H * 0.5 + ri * 0.2, 0], [-rg * 0.45, yg + hg * 0.5, 0], rg * 0.2, 'stainless', { open: true });
    c.rod([rg * 0.45, y0 + 0.6, 0], [rg * 0.45, yg + 0.05, 0], rg * 0.2, 'steelDark', { open: true });
    c.rod([rg * 0.45, y0 + 0.6, 0], [rg * 0.45, y0 + 0.2, 0], rg * 0.2, 'steelDark', { r2: rg * 0.5, open: true });
    F.liquid(c, xg, yg, 0, rg, hg * 0.45, 'water', 0.45);
    // inlet distribution laterals
    for (let k = 0; k < 4; k++) { const a = -Math.PI * (0.15 + 0.233 * k); c.rod([(ri) * Math.sin(a), y0 + 0.7, ri * Math.cos(a)], [0.3 * Math.sin(a), y0 + 0.45, 0.3 * Math.cos(a)], rp * 0.6, 'steelDark'); }
    // biogas bubbles rising through the bed and up the riser
    const n = c.hi ? 140 : 50;
    const mats = [];
    for (let i = 0; i < n; i++) {
      const inRiser = i % 4 === 0;
      const a = (i * 2.399) % TAU, rad = inRiser ? rg * 0.12 * ((i * 0.37) % 1) : ri * 0.85 * Math.sqrt((i * 0.618) % 1);
      seeds.push({ x: (inRiser ? -rg * 0.45 : 0) + rad * Math.sin(a), z: rad * Math.cos(a), ph: (i * 0.731) % 1, inRiser, s: 0.05 + 0.07 * ((i * 0.29) % 1) });
      mats.push(new THREE.Matrix4());
    }
    bubbles = c.instanced(G.sphere(1, 6), 'vapor', mats, { glass: true, alpha: 0.7 });
    place(0);
  });
  const m4 = new THREE.Matrix4();
  function place(t) {
    if (!bubbles) return;
    for (let i = 0; i < seeds.length; i++) {
      const s = seeds[i];
      const u = (s.ph + t * (s.inRiser ? 0.35 : 0.12)) % 1;
      const y = s.inRiser ? y0 + H * 0.55 + u * (yg + hg * 0.4 - y0 - H * 0.55) : y0 + 0.3 + u * H * 0.5;
      const k = s.s * (0.6 + 0.6 * u);
      bubbles.setMatrixAt(i, m4.makeScale(k, k, k).setPosition(s.x, y, s.z));
    }
    bubbles.instanceMatrix.needsUpdate = true;
  }
  let clock = 0;
  b.onUpdate((dt, t, flowing, cutOn) => { if (cutOn && flowing && bubbles) { clock += dt; place(clock); } });
}

// ------------------------------------------------------ membrane bioreactor
/**
 * Anaerobic membrane bioreactor (AnMBR): covered concrete membrane tanks in
 * parallel trains, each holding a row of submerged hollow-fibre cassettes.
 * Permeate is drawn through the fibres under slight vacuum; recirculated
 * biogas scours the fibres. Train and cassette counts are the design results
 * ("Treatment train", "Cassette per train").
 * Ports: ins influent, recycle, NaOCl, citric acid, bisulfite, air;
 *        outs biogas, permeate, waste sludge, vent.
 */
export function membrane_bioreactor(b, d) {
  const trainsData = d.count('Treatment train', 2, 1), perData = d.count('Cassette per train', 12, 1);
  const trains = Math.min(trainsData, 12), per = Math.min(perData, 60);
  const modules = d.count('Module per cassette', 44, 1);
  const cl = 2.1, cw = 1.75, chh = 2.5;                      // cassette envelope (m), typical of 40-48 module cassettes
  const pitch = cl + 0.35;
  const Lt = per * pitch + 1.6, Wt = cw + 1.5, wall = 0.35, Hw = 4.2;
  const W = trains * Wt + (trains + 1) * wall;
  const x0 = -Lt / 2, z0 = -W / 2;
  const yb = 0.5;
  F.pad(b, Lt + 13, W + 3, 0.2, 1.0, 0);
  b.box(0, 0.2, 0, Lt + 2 * wall + 0.6, 0.3, W + 0.6, 'concrete');                               // base slab
  // walls: outer walls and train dividers; they turn translucent in the cutaway
  const wopt = { layer: 'shell', ghost: 0.12 };
  for (let i = 0; i <= trains; i++) b.box(0, yb, z0 + wall / 2 + i * (Wt + wall), Lt + 2 * wall, Hw, wall, 'concrete', wopt);
  for (const sx of [-1, 1]) b.box(sx * (Lt / 2 + wall / 2), yb, 0, wall, Hw, W - 0.002, 'concrete', wopt);
  const yt = yb + Hw;
  const zT = (i) => z0 + wall + Wt / 2 + i * (Wt + wall);
  // gas-tight covers with access hatches per cassette, removed in the cutaway
  for (let i = 0; i < trains; i++) {
    b.box(0, yt, zT(i), Lt, 0.12, Wt + 0.1, 'galvanized', { layer: 'shell' });
    if (b.hi) for (let k = 0; k < per; k++) b.box(x0 + 1.2 + k * pitch + cl / 2 - 0.35, yt + 0.12, zT(i), cl * 0.8, 0.05, cw * 0.8, 'steel', { layer: 'shell', shade: 0.9 + 0.1 * (k % 2) });
    // permeate header along the train with a drop to every cassette
    b.rod([x0 + 0.8, yt + 0.55, zT(i) + Wt / 2 - 0.25], [Lt / 2 + 2.2, yt + 0.55, zT(i) + Wt / 2 - 0.25], 0.14, 'svcWater');
    // gas sparge header
    b.rod([x0 + 0.8, yt + 0.4, zT(i) - Wt / 2 + 0.25], [Lt / 2 + 1.2, yt + 0.4, zT(i) - Wt / 2 + 0.25], 0.11, 'svcGas');
    if (b.hi) for (let k = 0; k < per; k += 2) for (const [zz, rr2, yy] of [[Wt / 2 - 0.25, 0.14, 0.55], [-Wt / 2 + 0.25, 0.11, 0.4]]) b.box(x0 + 1.2 + k * pitch + cl / 2, yt + 0.12, zT(i) + zz, 0.1, yy - rr2 - 0.1, 0.1, 'steelDark');
  }
  // walkways on the outer walls, stair at the east end
  F.handrail(b, [[x0, z0 + 0.1], [Lt / 2, z0 + 0.1]], yt + 0.0);
  F.handrail(b, [[x0, -z0 - 0.1], [Lt / 2, -z0 - 0.1]], yt + 0.0);
  F.handrail(b, [[x0 - wall + 0.1, z0 + 0.1], [x0 - wall + 0.1, -z0 - 0.1]], yt);
  F.stairs(b, [Lt / 2 + wall + yt * 1.2, 0.2, z0 + 0.6], [Lt / 2 + wall, yt, z0 + 0.6], 0.9);
  // east end: permeate pumps, biogas recirculation blowers
  const xe = Lt / 2 + wall + 3.4;
  const ports = {};
  for (let i = 0; i < trains; i++) {
    const zp = zT(i) + Wt / 2 - 0.25;
    b.pipe([[Lt / 2 + 2.2, yt + 0.55, zp], [Lt / 2 + 2.2, 0.95, zp], [xe - 0.75, 0.95, zp]], 0.14, 'svcWater', { bend: 0.4 });
    b.at({ x: xe, y: 0.2, z: zp }, () => {
      const ps = F.pumpSet(b, 1.5, { plinth: 0.12 });
      b.rod([-0.75, ps.suction.y, 0], ps.suction, ps.rs, 'svcWater');
      b.pipe([ps.discharge, [ps.discharge.x, 1.6, ps.discharge.z], [1.6, 1.6, ps.discharge.z]], ps.rd, 'svcWater', { bend: 0.15 });
      ports[i] = b.world([1.6, 1.6, ps.discharge.z]);
    });
    // blower
    const zb = zT(i) - Wt / 2 + 0.25;
    b.pipe([[Lt / 2 + 1.2, yt + 0.4, zb], [Lt / 2 + 1.2, 0.9, zb], [xe - 0.6, 0.9, zb]], 0.11, 'svcGas', { bend: 0.3 });
    b.box(xe + 0.1, 0.2, zb, 1.4, 1.1, 1.0, 'galvanized');
    b.along([xe + 0.8, 0.75, zb], [1, 0, 0], () => F.motor(b, 0.25, 0.9, {}));
  }
  // permeate collector to one outlet
  const xo = xe + 1.6;
  const pv = Object.values(ports);
  if (pv.length > 1) b.rod([xo, 1.6, pv[0].z], [xo, 1.6, pv[pv.length - 1].z], 0.12, 'svcWater');
  b.pipe([[xo, 1.6, pv[pv.length - 1].z], [xo + 1.0, 1.6, pv[pv.length - 1].z]], 0.12, 'svcWater');
  b.port('out', [xo + 1.0, 1.6, pv[pv.length - 1].z], [1, 0, 0], { r: 0.12, index: 1 });
  // biogas offtake from the covers to a header at the east
  const zg = z0 - 0.5;
  for (let i = 0; i < trains; i++) b.pipe([[Lt * 0.3, yt + 0.1, zT(i)], [Lt * 0.3, yt + 1.3, zT(i)], [Lt * 0.3, yt + 1.3, zg]], 0.1, 'svcGas', { bend: 0.3 });
  b.pipe([[Lt * 0.3, yt + 1.3, zg], [Lt * 0.3, 2.6, zg], [xo + 1.0, 2.6, zg]], 0.12, 'svcGas', { bend: 0.35 });
  b.port('out', [xo + 1.0, 2.6, zg], [1, 0, 0], { r: 0.12, index: 0 });
  // waste sludge (south) and vent (up)
  b.port('out', [Lt * 0.1, yb + 0.5, -z0], [0, 0, 1], { r: 0.12, len: 0.5, index: 2 });
  b.rod([-Lt * 0.3, yt + 0.1, zT(0)], [-Lt * 0.3, yt + 2.2, zT(0)], 0.1, 'galvanized');
  b.port('out', [-Lt * 0.3, yt + 2.2, zT(0)], [0, 1, 0], { r: 0.1, len: 0.3, index: 3 });
  // west end: influent channel with inlets, and the membrane-cleaning chemical station
  const xw = x0 - wall;
  b.box(xw - 0.8, yb, 0, 1.6, Hw * 0.75, W * 0.8, 'concrete');
  b.port('in', [xw - 1.6, yb + Hw * 0.5, -W * 0.2], [-1, 0, 0], { r: 0.16, len: 0.5, index: 0 });
  b.port('in', [xw - 1.6, yb + Hw * 0.5, W * 0.2], [-1, 0, 0], { r: 0.13, len: 0.5, index: 1 });
  const chem = [['svcChem', 'NaOCl'], ['yellow', 'citric acid'], ['svcSteam', 'bisulfite']];
  const xcS = xw - 4.2;
  b.box(xcS, 0.2, 0, 2.6, 0.12, 6.6, 'concrete');
  b.box(xcS, 0.32, 3.25, 2.6, 0.3, 0.1, 'concrete'); b.box(xcS, 0.32, -3.25, 2.6, 0.3, 0.1, 'concrete');
  b.box(xcS - 1.25, 0.32, 0, 0.1, 0.3, 6.6, 'concrete'); b.box(xcS + 1.25, 0.32, 0, 0.1, 0.3, 6.6, 'concrete');
  chem.forEach(([key], i) => {
    const z = (i - 1) * 2.1;
    b.cyl(xcS, 0.32, z, 0.8, 1.9, 'wall');
    b.cyl(xcS, 2.22, z, 0.8, 0.25, 'wall', { rTop: 0.25 });
    b.cyl(xcS, 1.0, z, 0.81, 0.3, key, { open: true });
    b.box(xcS + 1.0, 0.32, z + 0.5, 0.35, 0.5, 0.3, 'motor');                                   // metering pump
    b.pipe([[xcS + 1.0, 0.82, z + 0.5], [xcS + 1.0, 1.2, z + 0.5], [xw - 1.3, 1.2, z + 0.5]], 0.04, 'pipe', { bend: 0.1 });
    b.port('in', [xcS - 1.25, 1.4, z], [-1, 0, 0], { r: 0.06, len: 0.3, index: 2 + i });
    b.rod([xcS - 0.8, 1.4, z], [xcS - 1.25, 1.4, z], 0.06, 'pipe');
  });
  b.port('in', [xw - 1.6, yb + Hw * 0.5, 0], [-1, 0, 0], { r: 0.12, len: 0.5, index: 5 });
  b.restPorts('in', (k) => ({ pos: [xw - 1.6, yb + 0.6, (k - 1) * 0.8], dir: [-1, 0, 0], r: 0.08 }));
  b.restPorts('out', (k) => ({ pos: [Lt / 2 + wall, yb + 1 + k * 0.5, 0], dir: [1, 0, 0], r: 0.08 }));
  b.note(`${trains < trainsData || per < perData ? `${trains} of ${trainsData} trains and ${per} of ${perData} cassettes per train are drawn` : `All ${trains} membrane trains and all ${per} cassettes per train of the simulation are drawn`}. Each cassette stands for ${modules} membrane modules.`);
  b.note('The concrete tank is sized to fit the cassettes; pumps, blowers and chemical tanks are drawn at typical sizes.');
  b.info = { trains, cassettesPerTrain: per, modulesPerCassette: modules, totalModules: d.count('Total membrane modules', trains * per * modules), tankLength: Lt, volume: d.extraNum('volume', undefined) };
  b.labelAnchor = G.V(0, yt + 3.0, 0);

  b.internals((c) => {
    // mixed liquor
    for (let i = 0; i < trains; i++) c.box(0, yb + 0.02, zT(i), Lt - 0.04, Hw * 0.86, Wt - 0.04, 'sludge', { layer: 'glass', alpha: 0.24 });
    // cassettes: frame, hollow-fibre curtain block, permeate collectors
    const frame = [];
    const bar = (x, y, z, w, h, dd) => frame.push(G.box(w, h, dd).translate(x, y, z));
    for (const sx of [-1, 1]) for (const sz of [-1, 1]) bar(sx * (cl / 2 - 0.04), 0, sz * (cw / 2 - 0.04), 0.08, chh, 0.08);
    for (const y of [0, chh - 0.08]) { for (const sz of [-1, 1]) bar(0, y, sz * (cw / 2 - 0.04), cl, 0.08, 0.08); for (const sx of [-1, 1]) bar(sx * (cl / 2 - 0.04), y, 0, 0.08, 0.08, cw); }
    const mats = [];
    for (let i = 0; i < trains; i++) for (let k = 0; k < per; k++) {
      mats.push(new THREE.Matrix4().makeTranslation(x0 + 1.2 + k * pitch + cl / 2, yb + 0.5, zT(i)));
    }
    c.instanced(mergeBoxes(frame), 'stainless', mats);
    // fibre curtains: thin vertical sheets (a few per cassette stand for the 40-48 modules)
    const sheets = [];
    const ns = c.hi ? 9 : 4;
    for (let s = 0; s < ns; s++) sheets.push(G.box(0.05, chh - 0.5, cw - 0.3).translate(-cl / 2 + 0.2 + (s / (ns - 1)) * (cl - 0.4), 0.25, 0));
    c.instanced(mergeBoxes(sheets), 'membrane', mats);
    // sparge pipes under the cassettes
    for (let i = 0; i < trains; i++) c.rod([x0 + 0.8, yb + 0.3, zT(i)], [Lt / 2 - 0.4, yb + 0.3, zT(i)], 0.07, 'steelDark');
  });
}

/** Merge a list of BufferGeometries of the same layout into one (positions + normals + index). */
function mergeBoxes(list) {
  const pos = [], nor = [], idx = [];
  let base = 0;
  for (const g of list) {
    const p = g.getAttribute('position'), n = g.getAttribute('normal');
    for (let i = 0; i < p.count; i++) { pos.push(p.getX(i), p.getY(i), p.getZ(i)); nor.push(n.getX(i), n.getY(i), n.getZ(i)); }
    const ix = g.getIndex();
    if (ix) for (let i = 0; i < ix.count; i++) idx.push(base + ix.getX(i));
    else for (let i = 0; i < p.count; i++) idx.push(base + i);
    base += p.count;
  }
  const out = new THREE.BufferGeometry();
  out.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3));
  out.setAttribute('normal', new THREE.Float32BufferAttribute(nor, 3));
  out.setIndex(idx);
  return out;
}

// -------------------------------------------------------------------- filter
/**
 * Polishing (anaerobic) filters: covered tanks filled with random plastic
 * packing on which a biofilm grows; the water flows up through the media.
 *
 * Drawn from the design: `extra.number_of_filters` tanks of
 * `extra.filter_diameter`, each holding its share of the media volume
 * ("Volume [ft3]"), so the media depth is volume / (number x area). Without
 * those results (unit inactive) one tank of the design volume at H/D = 0.6.
 * Ports: ins influent, recycle, air; outs biogas, effluent, sludge, vent.
 */
export function filter(b, d) {
  const V = d.num('Volume', 'volume', 240, 'ft3');
  const nData = Math.round(d.extraNum('number_of_filters', 0));
  const dData = d.extraNum('filter_diameter', 0);
  const known = nData >= 1 && dData > 0;
  const N = known ? Math.min(nData, 48) : 1;
  const D = known ? dData : Math.cbrt(4 * V / (Math.PI * 0.6));
  const r = D / 2;
  const hmReal = known ? V / (nData * Math.PI * r * r) : 0.6 * D * 0.66;      // media depth
  const hm = Math.max(hmReal, 0.4);
  const yPl = 0.55;                                           // bottom plenum under the media support
  const H = known ? yPl + hm + 0.75 : 0.6 * D;                // + freeboard
  const rows = N <= 3 ? 1 : N <= 12 ? 2 : N <= 27 ? 3 : 4;
  const cols = Math.ceil(N / rows);
  const px = D + 1.4, pz = D + 2.2;
  const xOf = (i) => (i - (cols - 1) / 2) * px, zOf = (j) => (j - (rows - 1) / 2) * pz;
  const sites = [];
  for (let k = 0; k < N; k++) sites.push({ x: xOf(Math.floor(k / rows)), z: zOf(k % rows), row: k % rows, col: Math.floor(k / rows) });
  const y0 = 0.35;
  const cover = 0.15 + r * 0.16;
  const yt = y0 + H + cover;
  const rp = clamp(r * 0.05, 0.09, 0.18);
  const rh = N > 1 ? rp * 1.3 : rp;                           // common headers
  const yIn = y0 + 0.5, yG = yt + 0.6, ye = y0 + H - 0.4, yE = 0.95;
  const xW = xOf(0) - r - 1.0, xE = xOf(cols - 1) + r + 0.9, xP = xOf(cols - 1) + r + 1.5;
  const zIn = (j) => zOf(j) - r - 0.5, zEf = (j) => zOf(j) + r + 0.5;

  for (const s of sites) {
    const { x, z } = s;
    F.padRound(b, r + 0.5, 0.35, x, z);
    const sh = b.shell(x, y0, z, { gap: 2.0 });
    // concrete wall with a low conical gas-tight cover
    sh.lathe([[0, 0], [r, 0], [r, H], [r + 0.12, H], [r + 0.12, H + 0.15], [r * 0.2, H + cover], [0, H + cover]], 'concrete');
    // influent from the row header, biogas from the cover apex, effluent overflow down to the row header
    b.rod([x, yIn, z - r + 0.03], [x, yIn, zIn(s.row)], rp * 0.8, 'pipe');
    b.pipe([[x, yt - 0.02, z], [x, yG, z]], rp * 0.7, 'svcGas');
    b.pipe([[x + r * 0.6, ye, z + r * 0.78], [x + r * 0.6, ye, zEf(s.row)], [x + r * 0.6, yE, zEf(s.row)]], rp * 0.8, 'pipe', { bend: rp * 2.5 });
    b.cyl(x + r * 0.45, y0 + H + cover * 0.5, z, 0.18, 0.5, 'red', { seg: 8 });                    // pressure/vacuum relief
    const a0 = 2.3;
    F.ladder(b, x + (r + 0.13) * Math.sin(a0), z + (r + 0.13) * Math.cos(a0), 0.35, y0 + H + 0.15, a0, {});
    if (H > 2.4) F.manway(b, [x + (r - 0.02) * Math.sin(0.7), y0 + 1.0, z + (r - 0.02) * Math.cos(0.7)], [Math.sin(0.7), 0, Math.cos(0.7)], 0.32);
  }
  // row headers (influent north of each row, effluent south, biogas over the covers) and the cross headers joining them
  for (let j = 0; j < rows; j++) {
    const inRow = sites.filter((s) => s.row === j);
    const xLast = inRow[inRow.length - 1].x;
    b.rod([xW, yIn, zIn(j)], [xLast, yIn, zIn(j)], rh, 'pipe');
    b.rod([xOf(0), yG, zOf(j)], [xE, yG, zOf(j)], rh * 0.8, 'svcGas');
    b.rod([xOf(0) + r * 0.6, yE, zEf(j)], [xP, yE, zEf(j)], rh, 'pipe');
  }
  if (rows > 1) {
    b.rod([xW, yIn, zIn(0)], [xW, yIn, zIn(rows - 1)], rh, 'pipe');
    b.rod([xE, yG, zOf(0)], [xE, yG, zOf(rows - 1)], rh * 0.8, 'svcGas');
    b.rod([xP, yE, zEf(0)], [xP, yE, zEf(rows - 1)], rh, 'pipe');
    for (const [x, y, z, rr, key] of [[xW, yIn, zIn(0), rh, 'pipe'], [xW, yIn, zIn(rows - 1), rh, 'pipe'], [xE, yG, zOf(rows - 1), rh * 0.8, 'svcGas'], [xP, yE, zEf(0), rh, 'pipe']]) b.sphere(x, y, z, rr * 1.03, key, { seg: 8 });
  }
  // influent, recycle and air enter the first row header at the west end
  b.port('in', [xW, yIn, zIn(0)], [-1, 0, 0], { r: rh, len: 0.6, index: 0 });
  b.port('in', [xW + 0.5, yIn, zIn(0)], [0, 0, -1], { r: rp * 0.8, len: 0.6, index: 1 });
  b.port('in', [xW + 1.1, yIn, zIn(0)], [0, 0, -1], { r: rp * 0.7, len: 0.6, index: 2 });
  // biogas: down from the header and out to the east
  b.pipe([[xE, yG, zOf(0)], [xE, 2.8, zOf(0)], [xE + 4.9, 2.8, zOf(0)]], rh * 0.8, 'svcGas', { bend: rp * 3 });
  b.port('out', [xE + 4.9, 2.8, zOf(0)], [1, 0, 0], { r: rh * 0.8, index: 0 });
  // effluent header -> pump at grade
  const zP = zEf(rows - 1);
  F.pad(b, 5.0, 3.0, 0.25, xP + 1.9, zP);
  b.at({ x: xP + 0.75, y: 0.25, z: zP }, () => {
    const ps = F.pumpSet(b, 1.5, { plinth: 0.12 });
    b.rod([-0.75, ps.suction.y, 0], ps.suction, ps.rs, 'pipe');
    b.rod([-0.75, 0.7, 0], [-0.75, ps.suction.y, 0], rh, 'pipe');
    b.pipe([ps.discharge, [ps.discharge.x, 1.6, ps.discharge.z], [3.3, 1.6, ps.discharge.z]], ps.rd, 'pipe', { bend: 0.15 });
    b.port('out', [3.3, 1.6, ps.discharge.z], [1, 0, 0], { r: Math.max(0.09, ps.rd), index: 1 });
  });
  // sludge drain (first tank of the south row) and vent (first tank)
  const s0 = sites.find((s) => s.col === 0 && s.row === rows - 1) ?? sites[0];
  b.port('out', [s0.x - r * 0.6, y0 + 0.3, s0.z + r * 0.78], [0, 0, 1], { r: rp * 0.8, len: 0.25 * r + 0.6, index: 2 });
  b.rod([sites[0].x - r * 0.5, y0 + H + cover * 0.5 - 0.05, sites[0].z], [sites[0].x - r * 0.5, yt + 1.2, sites[0].z], rp * 0.8, 'galvanized');
  b.port('out', [sites[0].x - r * 0.5, yt + 1.2, sites[0].z], [0, 1, 0], { r: rp * 0.8, len: 0.3, index: 3, medium: 'gas' });
  b.restPorts('in', (k) => ({ pos: [xW + 1.7 + k * 0.5, yIn, zIn(0)], dir: [0, 0, -1], r: 0.08 }));
  b.restPorts('out', (k) => ({ pos: [xE + 4.9, 2.2 - k * 0.4, zOf(0)], dir: [1, 0, 0], r: 0.08, stub: false }));
  b.info = {
    filters: N, diameter: D, mediaDepth: hm, tankHeight: H, volume: V,
    packing_m3: (d.raw('Packing LDPE')?.[0] ?? 0) + (d.raw('Packing HDPE')?.[0] ?? 0),
  };
  if (known) {
    b.note(`${N < nData ? `${N} of ${nData}` : `All ${N}`} filter tanks of the simulation are drawn, each ${D.toFixed(1)} m across with ${hmReal.toFixed(1)} m of packing.`);
    if (hm > hmReal) b.note(`The packing is drawn ${hm.toFixed(1)} m deep so that it can be seen.`);
    b.note('The space under and above the packing is drawn at typical proportions; the simulation gives only the packing volume, the number of tanks and their diameter.');
  } else {
    b.note('This unit has no design results in this scenario: one tank of a default size is drawn.');
  }
  b.labelAnchor = G.V(0, yt + 2.2, 0);

  b.internals((c) => {
    const ri = r - 0.06;
    const per = c.hi ? clamp(Math.round(1400 / N), 70, 520) : clamp(Math.round(400 / N), 30, 160);
    const piece = G.cylinder(1, 1, 1, 6, true).translate(0, -0.5, 0);
    const q = new THREE.Quaternion(), e = new THREE.Euler(), p = new THREE.Vector3(), sc = new THREE.Vector3();
    const yM0 = y0 + yPl, yM1 = yM0 + (known ? hm : H * 0.66);
    const grades = [[yM0, (yM0 + yM1) / 2, 'packing', []], [(yM0 + yM1) / 2, yM1, 'accent', []]];
    for (const s of sites) {
      F.liquid(c, s.x, y0 + 0.03, s.z, ri, H - 0.3, 'water', 0.35);
      c.cyl(s.x, yM0 - 0.06, s.z, ri, 0.06, 'steelDark');                                           // media support grid
      // packing: two grades of random plastic media (lower LDPE, upper HDPE)
      for (const [ya, yb2, key, mats] of grades) {
        for (let i = 0; i < per; i++) {
          const a = (i * 2.399963) % TAU, rad = ri * 0.96 * Math.sqrt((i + 0.5) / per);
          const y = ya + (yb2 - ya) * ((i * 0.6180339) % 1);
          const sz = 0.16 + 0.1 * ((i * 0.317) % 1);
          e.set((i * 1.3) % 3.1, (i * 2.1) % 3.1, (i * 0.7) % 3.1);
          mats.push(new THREE.Matrix4().compose(p.set(s.x + rad * Math.sin(a), y, s.z + rad * Math.cos(a)), q.setFromEuler(e), sc.set(sz, sz * 0.9, sz)));
        }
        // rim of media against the wall so the bed reads as full from the side
        c.cyl(s.x, ya, s.z, ri * 0.995, yb2 - ya, key, { layer: 'glass', alpha: 0.28, open: true });
      }
      // bottom distribution laterals
      for (let k = -2; k <= 2; k++) { const z = k * ri * 0.36, hw = Math.sqrt(ri * ri - z * z) * 0.92; c.rod([s.x - hw, y0 + 0.4, s.z + z], [s.x + hw, y0 + 0.4, s.z + z], 0.06, 'steelDark'); }
    }
    for (const [, , key, mats] of grades) c.instanced(piece, key, mats);
  });
}

// ------------------------------------------------------------ belt thickener
/**
 * Gravity belt thickener: flocculated sludge is spread on a moving porous
 * belt; free water drains through it into the filtrate tray while rows of
 * plows turn the sludge over. Machine count from "Number of thickeners".
 * Ports: ins sludge feeds; out 0 filtrate (effluent), out 1 thickened sludge.
 */
export function belt_thickener(b, d) {
  const nData = d.count('Number of thickeners', 1, 1);
  const n = Math.min(nData, 12);
  const flow = d.state.F_mass_in > 0 ? d.state.F_mass_in : 60000;
  const s = scaled(1, flow / n, 80000, 0.3, 0.8, 1.35);
  const L = 5.6 * s, W = 2.4 * s, yBelt = 1.5 * s;
  const pz = W + 1.6;
  const zOf = (i) => (i - (n - 1) / 2) * pz;
  F.pad(b, L + 6.5, n * pz + 1.5, 0.2, 0.3, 0);
  for (let i = 0; i < n; i++) {
    b.at({ z: zOf(i), y: 0.2 }, () => {
      // frame
      for (const sx of [-1, -0.33, 0.33, 1]) for (const sz of [-1, 1]) b.box(sx * L / 2, 0, sz * (W / 2 + 0.08), 0.12, yBelt + 0.25, 0.12, 'steelDark');
      for (const sz of [-1, 1]) for (const y of [yBelt - 0.35 * s, yBelt + 0.2]) b.box(0, y, sz * (W / 2 + 0.08), L + 0.12, 0.12, 0.1, 'steelDark');
      // belt: top and return strands, rollers at both ends (the east one is driven)
      const rr = 0.22 * s;
      b.box(0, yBelt, 0, L - 2 * rr, 0.03, W - 0.1, 'membrane');
      b.box(0, yBelt - 2 * rr, 0, L - 2 * rr, 0.03, W - 0.1, 'membrane', { shade: 0.8 });
      for (const sx of [-1, 1]) b.rotor([sx * (L / 2 - rr), yBelt - rr + 0.015, 0], { axis: 'z', speed: 1.2 }, (rb) => {
        rb.rod([0, 0, -W / 2], [0, 0, W / 2], rr, 'rubber');
        rb.box(0, -rr * 0.9, W / 2 + 0.03, 0.06, rr * 1.8, 0.02, 'yellow');
      });
      b.along([L / 2 - rr, yBelt - rr + 0.015, W / 2 + 0.2], [0, 0, 1], () => F.motor(b, 0.16 * s, 0.7 * s, { feet: false }));
      // sludge blanket thinning towards the discharge, turned by rows of plows
      b.add(G.frustum(L * 0.72, W * 0.8, L * 0.72, W * 0.7, 0.06, 0, 0).translate(-L * 0.05, yBelt + 0.03, 0), 'sludge');
      const rows = b.hi ? 6 : 3;
      for (let k = 0; k < rows; k++) {
        const x = -L * 0.3 + (k / (rows - 1)) * L * 0.6;
        b.box(x, yBelt + 0.45 * s, 0, 0.06, 0.06, W + 0.2, 'steelDark');
        for (let q = 0; q < 5; q++) b.at({ x, y: yBelt + 0.05, z: (q - 2 + (k % 2) * 0.5) * W * 0.17, ry: 0.5 }, () => b.box(0, 0, 0, 0.22 * s, 0.4 * s, 0.03, 'accent'));
      }
      // feed box (flocculated sludge spreads over the belt) and discharge chute
      b.box(-L / 2 + 0.55 * s, yBelt + 0.05, 0, 0.9 * s, 0.6 * s, W * 0.85, 'stainless');
      b.add(G.frustum(0.9 * s, W * 0.9, 0.5 * s, W * 0.5, 1.0 * s).rotateX(Math.PI).translate(L / 2 + 0.35 * s, yBelt - 0.1, 0), 'stainless');
      // filtrate tray under the belt, draining to one side; belt wash box
      b.add(G.frustum(L * 0.8, W * 0.9, L * 0.25, W * 0.3, 0.45 * s).rotateX(Math.PI).translate(0, yBelt - 2 * rr - 0.08, 0), 'galvanized');
      b.box(L * 0.25, yBelt - 2 * rr - 0.3 * s, 0, 0.4 * s, 0.22 * s, W, 'svcWater');
    });
  }
  // flocculation tank (polymer mixing) upstream, common to the machines
  const xf = -L / 2 - 2.4, rf = 0.9 * s, hf = 2.4 * s;
  const yfb = 0.2 + yBelt + 0.3;
  F.legs(b, xf, 0, rf * 0.85, 4, 0.2, yfb, 0.08);
  const fv = b.vessel(xf, yfb, 0, { r: rf, h: hf, key: 'stainless', bottom: { kind: 'cone', depth: rf * 0.6, r: 0.12 }, top: { kind: 'flat' } });
  F.agitatorDrive(b, xf, fv.yTop, 0, 0.9 * s);
  for (let i = 0; i < n; i++) b.pipe([[xf + rf - 0.03, yfb + hf * 0.75, 0], [xf + rf + 0.5, yfb + hf * 0.75, zOf(i)], [-L / 2 + 0.55 * s, yfb + hf * 0.75, zOf(i)], [-L / 2 + 0.55 * s, 0.2 + yBelt + 0.6 * s, zOf(i)]], 0.1 * s, 'pipe', { bend: 0.25 });
  const nIn = b.nIns;
  for (let k = 0; k < nIn; k++) {
    const a = -Math.PI / 2 + (k - (nIn - 1) / 2) * 0.7;
    b.port('in', [xf + (rf - 0.02) * Math.sin(a), yfb + hf * 0.5, (rf - 0.02) * Math.cos(a)], [Math.sin(a), 0, Math.cos(a)], { r: 0.09 * s, len: 0.4, index: k });
  }
  // filtrate (effluent) pump and thickened-sludge pump at the east
  const xp = L / 2 + 1.9;
  const zlast = zOf(n - 1), zfirst = zOf(0);
  b.at({ x: xp, y: 0.2, z: zfirst - 0.2 }, () => {
    const ps = F.pumpSet(b, 1.5, { plinth: 0.1 });
    b.pipe([[-xp + L * 0.25, 0.2 + 0.25, 0.2], [-0.9, 0.25 + 0.2, 0.2], [-0.9, ps.suction.y, 0], ps.suction], ps.rs, 'svcWater', { bend: 0.12 });
    b.pipe([ps.discharge, [ps.discharge.x, 1.5, ps.discharge.z], [1.5, 1.5, ps.discharge.z]], ps.rd, 'svcWater', { bend: 0.15 });
    b.port('out', [1.5, 1.5, ps.discharge.z], [1, 0, 0], { r: Math.max(0.08, ps.rd), index: 0 });
  });
  // thickened sludge leaves the chute through a short screw to the south
  const yCh = 0.2 + yBelt - 0.1 - 1.0 * s;
  b.box(L / 2 + 0.35 * s, yCh - 0.3 * s, zlast + W * 0.25, 0.5 * s, 0.32 * s, W * 0.5 + 0.5 * s, 'galvanized');
  b.port('out', [L / 2 + 0.35 * s, yCh - 0.14 * s, zlast + W * 0.5 + 0.25 * s], [0, 0, 1], { r: 0.13 * s, len: 0.3, index: 1 });
  b.restPorts('in', (k) => ({ pos: [xf, yfb + hf * (0.3 + 0.15 * k), rf - 0.02], dir: [0, 0, 1], r: 0.08 }));
  b.restPorts('out', (k) => ({ pos: [L / 2 + 0.2, 0.6 + k * 0.4, zlast + W / 2], dir: [0, 0, 1], r: 0.08 }));
  b.info = { machines: n, beltWidth: W - 0.1, beltLength: L };
  b.note(`${n < nData ? `${n} of ${nData}` : n === 1 ? 'The one' : `All ${n}`} belt thickener${nData > 1 ? 's' : ''} of the simulation ${n < nData ? 'are' : nData > 1 ? 'are' : 'is'} drawn. The machine size is typical for the sludge flow; the simulation gives only the number of machines.`);
  b.labelAnchor = G.V(0, yfb + hf + 2.2, 0);
  b.internals((c) => {
    F.liquid(c, xf, yfb, 0, rf, hf * 0.8, 'sludge', 0.55);
    c.rotor([xf, yfb + 0.2, 0], { speed: 1.5 }, (rb) => { rb.cyl(0, 0, 0, 0.05 * s, hf + 0.2, 'stainless', { seg: 8 }); F.impeller(rb, 0.3 * s, rf * 1.1, 'hydrofoil'); });
  });
}

// ----------------------------------------------------------- reverse osmosis
/**
 * Reverse-osmosis skid: a high-pressure pump pushes water through racks of
 * pressure vessels, each holding spiral-wound membrane elements in series;
 * permeate leaves through the central tubes, the concentrate (brine) is
 * staged 2:1 to raise recovery. Vessel count from the design flow at
 * ~8 m3/h feed per 8-inch vessel.
 * Ports: in 0 feed; out 0 permeate (treated water), out 1 brine.
 */
export function reverse_osmosis(b, d) {
  const Q = d.num(['Volumetric flow', 'Flow rate'], 'volflow', 150, 'm3/hr');
  const nNeed = Math.max(3, Math.ceil(Q / 8));
  const nv = Math.min(nNeed, 360);
  const rows = clamp(Math.ceil(Math.sqrt(nv / 1.5)), 2, 8);
  const cols1 = Math.max(1, Math.ceil(nv * 2 / 3 / rows)), cols2 = Math.max(1, Math.ceil(nv / 3 / rows));
  const rv = 0.13, Lv = 6.6, pv = 0.36;
  const yR0 = 0.75;
  const Wr = (cols1 + cols2) * pv + 0.9;
  F.pad(b, Lv + 7.0, Wr + 3.2, 0.2, -1.4, 0);
  b.box(0, 0.2, 0, Lv + 0.6, 0.15, Wr + 0.3, 'steelDark');
  const zc = (j) => -Wr / 2 + 0.3 + (j < cols1 ? j : j + 1.3) * pv + pv / 2;
  const cut = { j: cols1 + cols2 - 1, i: rows - 1 };            // the vessel sectioned in the cutaway (front, top)
  // rack uprights
  for (const x of [-Lv * 0.32, Lv * 0.32]) {
    for (const z of [-Wr / 2 + 0.15, zc(cols1 - 1) + pv * 0.9, Wr / 2 - 0.15]) b.box(x, 0.35, z, 0.1, yR0 + rows * pv - 0.2, 0.1, 'steelDark');
    for (let i = 0; i < rows; i++) b.box(x, yR0 + i * pv - rv - 0.05, 0, 0.08, 0.05, Wr - 0.3, 'steelDark');
  }
  for (let j = 0; j < cols1 + cols2; j++) for (let i = 0; i < rows; i++) {
    const y = yR0 + i * pv, z = zc(j);
    if (j === cut.j && i === cut.i) {
      const sh = b.shell(-Lv / 2, y, z, { axis: 'x', gap: 2.4 });
      sh.lathe([[0, 0], [rv, 0], [rv, Lv], [0, Lv]], 'wall');
    } else b.rod([-Lv / 2, y, z], [Lv / 2, y, z], rv, 'wall', { seg: b.hi ? 10 : 6 });
    for (const sx of [-1, 1]) b.rod([sx * (Lv / 2 - 0.02), y, z], [sx * (Lv / 2 + 0.07), y, z], rv * 1.12, 'steelDark', { seg: b.hi ? 10 : 6 });
  }
  const yTop = yR0 + rows * pv;
  // headers: feed manifold (west, stage 1), interstage (east), concentrate and permeate
  const zA = zc(0), zB = zc(cols1 - 1), zC = zc(cols1), zD = zc(cols1 + cols2 - 1);
  const xW = -Lv / 2 - 0.3, xE = Lv / 2 + 0.3;
  for (let j = 0; j < cols1 + cols2; j++) {
    const z = zc(j);
    b.rod([j < cols1 ? xW : xE, yR0 - 0.1, z + rv + 0.04], [j < cols1 ? xW : xE, yTop - pv + 0.15, z + rv + 0.04], 0.05, 'pipe', { seg: 6 });       // feed risers
    b.rod([j < cols1 ? xE : xW, yR0 - 0.1, z + rv + 0.04], [j < cols1 ? xE : xW, yTop - pv + 0.15, z + rv + 0.04], 0.05, j < cols1 ? 'pipe' : 'svcChem', { seg: 6 });
    b.rod([xE + 0.25, yR0 - 0.1, z - rv - 0.02], [xE + 0.25, yTop - pv + 0.15, z - rv - 0.02], 0.04, 'svcWater', { seg: 6 });                        // permeate risers
  }
  b.rod([xW, yR0 - 0.1, zA], [xW, yR0 - 0.1, zB + rv + 0.04], 0.09, 'pipe');
  b.pipe([[xE, yR0 - 0.1, zA], [xE, yR0 - 0.1, zD + rv + 0.04]], 0.08, 'pipe');                                                                    // stage 1 concentrate -> stage 2 feed
  b.rod([xW, yR0 - 0.1, zC], [xW, yR0 - 0.1, zD + rv + 0.3], 0.07, 'svcChem');
  b.rod([xE + 0.25, yR0 - 0.3, zA - rv], [xE + 0.25, yR0 - 0.3, zD], 0.09, 'svcWater');
  for (let j = 0; j < cols1 + cols2; j++) b.rod([xE + 0.25, yR0 - 0.3, zc(j) - rv - 0.02], [xE + 0.25, yR0 - 0.1, zc(j) - rv - 0.02], 0.04, 'svcWater', { seg: 6 });
  // feed side (west): cartridge filters and high-pressure pump
  const xp = -Lv / 2 - 3.0;
  const zPump = Math.min(zA + 0.5, zB);
  b.at({ x: xp, y: 0.2, z: zPump }, () => {
    const ps = F.pumpSet(b, 2.4, { plinth: 0.15, key: 'stainless' });
    const dz = ps.discharge.z, yh = yR0 - 0.1 - 0.2;
    b.pipe([ps.discharge, [ps.discharge.x, yR0 + 1.0, dz], [1.9, yR0 + 1.0, dz], [1.9, yh, dz], [xW - xp, yh, dz]], ps.rd, 'pipe', { bend: 0.2 });
    b.port('in', [ps.suction.x - 0.05, ps.suction.y, 0], [-1, 0, 0], { r: ps.rs, len: 0.5, index: 0 });
  });
  for (let k = 0; k < 2; k++) {
    const zf = zD - k * 0.9;
    b.cyl(xp - 0.3, 0.2 + 0.45, zf, 0.3, 1.5, 'stainless'); b.sphere(xp - 0.3, 0.2 + 1.95, zf, 0.3, 'stainless');
    F.legs(b, xp - 0.3, zf, 0.25, 3, 0.2, 0.7, 0.04);
  }
  // control panel and CIP tank
  b.box(xp + 1.4, 0.2, zD + 0.2, 0.5, 1.9, 1.2, 'galvanized');
  b.box(xp + 1.14, 1.3, zD + 0.2, 0.02, 0.4, 0.6, 'dark');
  // outlets (east)
  b.pipe([[xE + 0.25, yR0 - 0.3, zD], [xE + 0.25, yR0 - 0.3, Wr / 2 + 0.5], [xE + 1.6, yR0 - 0.3, Wr / 2 + 0.5]], 0.09, 'svcWater', { bend: 0.25 });
  b.port('out', [xE + 1.6, yR0 - 0.3, Wr / 2 + 0.5], [1, 0, 0], { r: 0.1, index: 0 });
  b.pipe([[xW, yR0 - 0.1, zD + rv + 0.3], [xW, 0.5, zD + rv + 0.3], [xW, 0.5, Wr / 2 + 1.0], [xE + 1.6, 0.5, Wr / 2 + 1.0]], 0.07, 'svcChem', { bend: 0.2 });
  F.valve(b, [0, 0.5, Wr / 2 + 1.0], [1, 0, 0], 0.07, { actuator: true });
  b.port('out', [xE + 1.6, 0.5, Wr / 2 + 1.0], [1, 0, 0], { r: 0.08, index: 1 });
  b.restPorts('in', (k) => ({ pos: [xp - 1.0, 0.8 + k * 0.3, zD], dir: [-1, 0, 0], r: 0.06 }));
  b.restPorts('out', (k) => ({ pos: [xE + 1.0, 1.4 + k * 0.3, -Wr / 2], dir: [1, 0, 0], r: 0.06 }));
  b.note(`The simulation gives only the water flow (${Math.round(Q)} m³/h). It is drawn as ${(cols1 + cols2) * rows} membrane pressure vessels at about 8 m³/h each, a typical loading${nv < nNeed ? ` (${nv} of ${nNeed} needed)` : ''}.`);
  b.info = { flow_m3h: Q, pressureVessels: (cols1 + cols2) * rows, stages: 2, waterRecovery: d.extraNum('water_recovery', undefined) };
  b.labelAnchor = G.V(0, yTop + 1.6, 0);
  b.internals((c) => {
    // spiral-wound elements in series, linked by the permeate tube
    const y = yR0 + cut.i * pv, z = zc(cut.j), ne = 6, Le = (Lv - 0.4) / ne;
    for (let k = 0; k < ne; k++) {
      const xa = -Lv / 2 + 0.2 + k * Le;
      c.rod([xa + 0.04, y, z], [xa + Le - 0.04, y, z], rv * 0.86, 'membrane');
      for (const xx of [xa + 0.04, xa + Le - 0.06]) c.rod([xx, y, z], [xx + 0.02, y, z], rv * 0.9, 'accent');
    }
    c.rod([-Lv / 2 + 0.05, y, z], [Lv / 2 + 0.1, y, z], rv * 0.2, 'svcWater');
  });
}

// ----------------------------------------------------------- biogas upgrading
/**
 * Biogas upgrading skid (to renewable natural gas): knock-out drum,
 * H2S-removal vessels (activated carbon / iron sponge), compressor,
 * membrane CO2 separation stages and an off-gas vent.
 * BioSTEAM gives no design results for this unit; scaled gently with the
 * inlet mass flow.
 * Ports: in 0 raw biogas; out 0 RNG, out 1 remaining biogas (to the boiler).
 */
export function biogas_upgrading(b, d) {
  const flow = d.state.F_mass_in > 0 ? d.state.F_mass_in : 1200;
  const s = scaled(1, flow, 1300, 0.3, 0.8, 1.4);
  const L = 10.5 * s, W = 3.6 * s;
  F.pad(b, L + 1.5, W + 1.6, 0.2);
  b.box(0, 0.2, 0, L, 0.18, W, 'steelDark');
  const y0 = 0.38;
  // knock-out drum (removes condensate)
  const xk = -L / 2 + 1.0 * s;
  F.legs(b, xk, 0, 0.4 * s, 3, y0, y0 + 0.5, 0.05);
  const ko = b.vessel(xk, y0 + 0.5 + 0.2 * s, 0, { r: 0.45 * s, h: 1.8 * s, key: 'steel' });
  b.port('in', [xk - 0.45 * s + 0.02, y0 + 0.5 + 0.2 * s + 0.9 * s, 0], [-1, 0, 0], { r: 0.1 * s, len: 0.5, index: 0 });
  // two lead-lag H2S adsorbers
  const xa = [-L / 2 + 2.7 * s, -L / 2 + 4.3 * s], ra = 0.6 * s, ha = 2.6 * s;
  const yab = y0 + 0.55 + 0.3 * s;
  const ads = xa.map((x) => { F.legs(b, x, -W * 0.12, ra * 0.85, 4, y0, yab, 0.06); return b.vessel(x, yab, -W * 0.12, { r: ra, h: ha, key: 'steel', gap: 2.0 }); });
  const yx = Math.max(ko.yTop, ads[0].yTop) + 0.4;                      // crossover elevation
  b.pipe([[xk, ko.yTop - 0.02, 0], [xk, yx, 0], [xa[0], yx, -W * 0.12], [xa[0], ads[0].yTop - 0.02, -W * 0.12]], 0.08 * s, 'svcGas', { bend: 0.2 * s });
  b.pipe([[xa[0], yab - ads[0].depthBottom + 0.02, -W * 0.12], [xa[0], y0 + 0.25, -W * 0.12], [(xa[0] + xa[1]) / 2, y0 + 0.25, -W * 0.12], [(xa[0] + xa[1]) / 2, yx, -W * 0.12], [xa[1], yx, -W * 0.12], [xa[1], ads[1].yTop - 0.02, -W * 0.12]], 0.08 * s, 'svcGas', { bend: 0.18 * s });
  // compressor package (acoustic enclosure) with an air-cooled aftercooler on top
  const xc = 0.9 * s;
  b.box(xc, y0, -W * 0.1, 2.4 * s, 1.9 * s, 2.0 * s, 'galvanized');
  b.box(xc, y0 + 1.9 * s, -W * 0.1, 2.0 * s, 0.25 * s, 1.6 * s, 'steelDark');
  b.cyl(xc, y0 + 2.15 * s, -W * 0.1, 0.6 * s, 0.12 * s, 'dark', { seg: 16 });
  b.box(xc, y0 + 0.3, -W * 0.1 + 1.0 * s + 0.01, 0.9 * s, 1.3 * s, 0.02, 'steelDark');                 // door
  b.pipe([[xa[1], yab - ads[1].depthBottom + 0.02, -W * 0.12], [xa[1], y0 + 0.25, -W * 0.12], [xc - 1.2 * s, y0 + 0.25, -W * 0.12]], 0.08 * s, 'svcGas', { bend: 0.18 * s });
  // membrane stages: rack of inclined-free horizontal modules
  const xm = L / 2 - 2.6 * s, Lm = 3.4 * s, rm = 0.14 * s;
  const nm = 3;
  for (const x of [xm - Lm * 0.3, xm + Lm * 0.3]) b.box(x, y0, W * 0.22, 0.1, 0.5 + nm * 0.45 * s, 0.9 * s, 'steelDark');
  for (let i = 0; i < nm; i++) for (let j = 0; j < 2; j++) {
    const y = y0 + 0.6 + i * 0.45 * s, z = W * 0.22 + (j - 0.5) * 0.45 * s;
    b.rod([xm - Lm / 2, y, z], [xm + Lm / 2, y, z], rm, 'stainless');
    for (const sx of [-1, 1]) b.rod([xm + sx * Lm / 2, y, z], [xm + sx * (Lm / 2 + 0.06), y, z], rm * 1.15, 'steelDark');
  }
  b.pipe([[xc + 1.2 * s, y0 + 1.0 * s, -W * 0.1], [xm - Lm / 2 - 0.4, y0 + 1.0 * s, -W * 0.1], [xm - Lm / 2 - 0.4, y0 + 1.0 * s, W * 0.22], [xm - Lm / 2 - 0.4, y0 + 0.6 + (nm - 1) * 0.45 * s, W * 0.22]], 0.06 * s, 'svcGas', { bend: 0.15 * s });
  b.rod([xm - Lm / 2 - 0.4, y0 + 0.5, W * 0.22], [xm - Lm / 2 - 0.4, y0 + 0.7 + (nm - 1) * 0.45 * s, W * 0.22], 0.06 * s, 'svcGas');
  // RNG product line with a metering run, and the CO2-rich tail gas line
  b.rod([xm + Lm / 2 + 0.35, y0 + 0.5, W * 0.22], [xm + Lm / 2 + 0.35, y0 + 0.7 + (nm - 1) * 0.45 * s, W * 0.22], 0.06 * s, 'svcProduct');
  b.pipe([[xm + Lm / 2 + 0.35, y0 + 0.9, W * 0.22], [L / 2 + 0.7, y0 + 0.9, W * 0.22]], 0.07 * s, 'svcProduct');
  b.port('out', [L / 2 + 0.7, y0 + 0.9, W * 0.22], [1, 0, 0], { r: 0.07 * s, index: 0 });
  b.pipe([[xm, y0 + 0.6 - rm, W * 0.22 - 0.22 * s], [xm, y0 + 0.2, W * 0.22 - 0.22 * s], [xm, y0 + 0.2, -W * 0.3], [L / 2 + 0.7, y0 + 0.2, -W * 0.3]], 0.06 * s, 'svcGas', { bend: 0.12 * s });
  b.port('out', [L / 2 + 0.7, y0 + 0.2, -W * 0.3], [1, 0, 0], { r: 0.08 * s, index: 1 });
  // analyser shelter / control panel and vent stack
  b.box(L / 2 - 0.8 * s, y0, -W * 0.28, 1.0 * s, 2.0 * s, 0.9 * s, 'wall');
  F.stack(b, L / 2 - 2.2 * s, y0, -W * 0.36, 0.1 * s, 5.5 * s, { band: false });
  b.port('in', [-L / 2 - 0.0, y0 + 0.5, W * 0.3], [-1, 0, 0], { r: 0.06, len: 0.4, index: 1 });
  b.restPorts('in', (k) => ({ pos: [-L / 2, y0 + 0.5 + k * 0.3, -W * 0.3], dir: [-1, 0, 0], r: 0.06 }));
  b.restPorts('out', (k) => ({ pos: [L / 2, y0 + 1.5 + k * 0.3, 0], dir: [1, 0, 0], r: 0.06 }));
  b.info = { feed_kg_h: flow, process: 'H2S removal + compression + membrane CO2 separation' };
  b.note('The simulation does not size this unit. A typical biogas-upgrading skid is drawn, scaled with the biogas flow.');
  b.labelAnchor = G.V(0, y0 + 5.5 * s + 1.2, 0);
  b.internals((c) => {
    xa.forEach((x, i) => {
      c.cyl(x, yab + 0.1, -W * 0.12, ra * 0.97, 0.05, 'steelDark');
      c.cyl(x, yab + 0.15, -W * 0.12, ra * 0.97, ha * 0.75, 'dark', { shade: i === 0 ? 1 : 1.5 });
      c.cyl(x, yab + 0.15 + ha * 0.75, -W * 0.12, ra * 0.97, 0.08, 'concrete');
    });
  });
}
