// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Rotating machinery: compressor (multi-stage centrifugal) and centrifuge
// (decanter / disc-stack).
import * as F from '../fittings.js';
import * as G from '../primitives.js';
import { clamp, scaled } from '../design.js';

const TAU = Math.PI * 2;

// --------------------------------------------------------------- compressor
/**
 * Multi-stage centrifugal air compressor on a skid: motor, speed-increasing
 * gearbox, three-stage casing with intercoolers below, inlet filter and an
 * aftercooler. Scaled with the fourth root of the shaft power (design
 * "Ideal power" / unit power): machine size grows slowly with duty.
 * Ports: in 0 suction (inlet filter), out 0 discharge (after the aftercooler).
 */
export function compressor(b, d) {
  const kW = d.powerKW(['Ideal power'], 300);
  const s = scaled(1, kW, 400, 0.25, 0.65, 1.7);
  const stages = 3;
  const L = 7.2 * s, W = 3.0 * s;
  F.pad(b, L + 1.2, W + 2.4, 0.25, 0, -0.3 * s);
  b.box(0, 0.25, 0, L, 0.3, W, 'steelDark');                                    // skid
  const y0 = 0.55, ya = y0 + 1.25 * s;                                         // shaft axis
  // motor
  const rm = 0.62 * s, Lm = 2.2 * s;
  b.along([L / 2 - 0.2 * s - Lm, ya, 0], [1, 0, 0], () => F.motor(b, rm, Lm, { feet: false }));    // shaft end towards the gearbox
  b.box(L / 2 - 0.2 * s - Lm * 0.55, y0, 0, Lm * 0.7, ya - rm * 0.95 - y0, rm * 1.7, 'motor', { shade: 0.8 });
  // gearbox (speed increaser) and coupling guards
  const xg = L / 2 - 0.2 * s - Lm - 0.75 * s;
  b.box(xg, y0, 0, 1.0 * s, ya - y0 + 0.55 * s, 1.3 * s, 'gear');
  b.box(xg + 0.62 * s, ya - 0.22 * s, 0, 0.3 * s, 0.44 * s, 0.5 * s, 'yellow');
  b.box(xg - 0.62 * s, ya - 0.22 * s, 0, 0.3 * s, 0.44 * s, 0.5 * s, 'yellow');
  // compressor casing: horizontally split barrel with one volute bulge per stage
  const xc1 = xg - 0.75 * s, Lc = 2.5 * s, xc0 = xc1 - Lc;
  const rc = 0.62 * s;
  const sh = b.shell(xc0, ya, 0, { axis: 'x', gap: 2.3 });
  const prof = [[0, 0], [rc * 0.6, 0], [rc * 0.6, Lc * 0.04]];
  for (let k = 0; k < stages; k++) {
    const u0 = 0.06 + k * 0.3, rr = rc * (1 - k * 0.1);
    prof.push([rr * 0.8, Lc * u0], [rr, Lc * (u0 + 0.05)], [rr, Lc * (u0 + 0.19)], [rr * 0.8, Lc * (u0 + 0.24)]);
  }
  prof.push([rc * 0.6, Lc * 0.97], [rc * 0.6, Lc], [0, Lc]);
  sh.lathe(prof, 'steel');
  b.box(xc0 + Lc / 2, ya - 0.03, 0, Lc * 0.96, 0.06, rc * 2.25, 'flange', { layer: 'shell' });      // split-line flange
  for (const u of [0.12, 0.88]) b.box(xc0 + Lc * u, y0, 0, 0.3 * s, ya - rc * 0.55 - y0, rc * 1.6, 'steelDark');
  // intercoolers alongside (one between each pair of stages) and the aftercooler
  const ri = 0.3 * s, zi = -(W / 2 + 0.9 * s);
  for (let k = 0; k < stages; k++) {
    const yi = 0.25 + 0.5 + ri + k * (ri * 2 + 0.25);
    F.exchangerBody(b, xc0 - 0.2 * s, yi, zi, ri, Lc + 0.9 * s, { headKey: 'svcWater' });
    // stage discharge -> cooler -> next stage suction
    const xs = xc0 + Lc * (0.06 + k * 0.3 + 0.12);
    b.pipe([[xs, ya - rc * 0.8, -rc * 0.3], [xs, yi, -rc * 0.3 - 0.3], [xs, yi, zi + ri - 0.02]], 0.13 * s, 'pipe', { bend: 0.3 * s });
  }
  for (const u of [0.15, 0.85]) b.box(xc0 - 0.2 * s + (Lc + 0.9 * s) * u, 0.25, zi, 0.25, 0.5 + stages * (ri * 2 + 0.25), ri * 1.7, 'steelDark');
  // inlet filter-silencer and suction duct
  const xf = xc0 - 1.5 * s;
  b.box(xf, 0.25, 0, 1.6 * s, 2.3 * s, 1.8 * s, 'galvanized');
  for (let k = 0; k < (b.hi ? 6 : 3); k++) b.box(xf - 0.8 * s - 0.02, 0.55 + k * (1.7 * s / (b.hi ? 6 : 3)), 0, 0.05, 0.12 * s, 1.5 * s, 'dark');
  b.pipe([[xf, 2.3 * s + 0.2, 0], [xf, 2.9 * s + 0.2, 0], [xc0 + Lc * 0.1, 2.9 * s + 0.2, 0], [xc0 + Lc * 0.1, ya + rc * 0.75, 0]], 0.24 * s, 'galvanized', { bend: 0.4 * s });
  b.port('in', [xf - 0.8 * s, 1.4 * s, 0], [-1, 0, 0], { stub: false, r: 0.5 * s, index: 0 });
  // discharge from the aftercooler
  const yOut = 0.25 + 0.5 + ri + (stages - 1) * (ri * 2 + 0.25);
  const xo = xc0 - 0.2 * s + Lc + 0.9 * s;
  b.pipe([[xo - 0.3 * s, yOut, zi - ri + 0.02], [xo - 0.3 * s, yOut, zi - ri - 0.5], [L / 2 + 0.6, yOut, zi - ri - 0.5]], 0.12 * s, 'pipe', { bend: 0.25 * s });
  b.port('out', [L / 2 + 0.6, yOut, zi - ri - 0.5], [1, 0, 0], { r: 0.12 * s, index: 0 });
  // lube oil console
  b.box(L / 2 - 1.0 * s, 0.25, W / 2 + 0.7, 1.6 * s, 0.9 * s, 0.9 * s, 'steelDark');
  b.cyl(L / 2 - 1.4 * s, 0.25 + 0.9 * s, W / 2 + 0.7, 0.14 * s, 0.5 * s, 'motor', { seg: 8 });
  b.restPorts('in', (k) => ({ pos: [xf, 1.0 + k * 0.4, 0.9 * s], dir: [0, 0, 1], r: 0.1 }));
  b.restPorts('out', (k) => ({ pos: [L / 2, 1.0 + k * 0.4, W / 2 - 0.3], dir: [1, 0, 0], r: 0.1 }));
  b.info = { shaftPowerKW: kW, stages, type: d.raw('Type')?.[0] ?? 'Centrifugal' };
  const nPar = Math.round(d.raw('Compressors in parallel')?.[0] ?? 1);
  b.note(`The simulation gives the compressor's power (${Math.round(kW)} kW), not its dimensions. A typical three-stage machine with coolers is drawn; its size grows slowly with the power.`);
  if (nPar > 1) b.note(`One of ${nPar} identical compressors in parallel is drawn.`);
  b.labelAnchor = G.V(0, 2.9 * s + 1.4, 0);
  b.internals((c) => {
    // rotor: shaft with one shrouded impeller per stage, each smaller as the gas gets denser
    c.rotor([xc0, ya, 0], { axis: 'x', speed: 14 }, (rb) => {
      rb.rod([-0.2 * s, 0, 0], [Lc + 0.3 * s, 0, 0], 0.07 * s, 'steelDark');
      for (let k = 0; k < stages; k++) {
        const u0 = 0.06 + k * 0.3, rr = rc * (1 - k * 0.1) * 0.82;
        rb.lathe(Lc * (u0 + 0.06), 0, 0, [[0.09 * s, 0], [rr, 0.02], [rr, 0.06 * s], [rr * 0.45, 0.1 * s], [0.14 * s, 0.26 * s], [0.09 * s, 0.26 * s]], 'accent', { axis: 'x', seg: 20 });
        for (let q = 0; q < 8; q++) rb.at({ x: Lc * (u0 + 0.06) + 0.07 * s, rx: (q / 8) * TAU }, () => rb.box(0, rr * 0.35, 0, 0.05 * s, rr * 0.62, 0.015, 'stainless'));
      }
    });
    // diaphragms between stages (return channels)
    for (let k = 1; k < stages; k++) c.add(G.lathe([[rc * 0.25, 0], [rc * 0.72, 0], [rc * 0.72, 0.05], [rc * 0.25, 0.05]], 20, { phiStart: Math.PI * 0.5, phiLength: Math.PI }).rotateZ(-Math.PI / 2).translate(xc0 + Lc * (0.04 + k * 0.3), ya, 0), 'steelDark');
  });
}

// --------------------------------------------------------------- centrifuge
/**
 * Centrifuge. Solids service (DDGS, sludge) is a decanter: a horizontal
 * solid-bowl machine whose scroll conveys the cake up the conical beach
 * while the clarified liquid overflows at the other end. The corn-oil
 * (liquid-liquid) service is a vertical disc-stack separator.
 *
 * One decanter handles ~60 m3/h; larger design flows are drawn as machines
 * in parallel ("Number of centrifuges" when the design gives it).
 */
export function centrifuge(b, d) {
  const cls = `${b.unit.cls ?? ''} ${b.unit.line ?? ''}`.toLowerCase();
  if (/liquid/.test(cls)) return discStack(b, d);
  const Q = d.num('Flow rate', 'volflow', 60, 'm3/hr');
  const given = d.raw('Number of centrifuges')?.[0];
  const nNeed = Math.max(1, given > 0 ? Math.round(given) : Math.ceil(Q / 60));
  const n = Math.min(nNeed, 24);
  const each = Q / n;
  const s = scaled(1, each, 50, 0.3, 0.75, 1.3);
  const Lb = 3.2 * s, rb = 0.38 * s;                         // bowl
  const yd = 2.4;                                            // operating floor: cake must fall into a conveyor
  const pz = 2.6 * s;
  const zOf = (i) => (i - (n - 1) / 2) * pz;
  const W = Lb + 3.2 * s, Dp = n * pz + 1.0;
  const sludge = /sludge/.test(cls);
  F.pad(b, W + 1.5, Dp + 1.0, 0.15);
  F.frame(b, -W / 2, -Dp / 2, W / 2, Dp / 2, [yd], { nx: Math.max(1, Math.round(W / 5)), nz: Math.max(1, Math.round(Dp / 5)), col: 0.2 });
  b.box(0, yd, 0, W + 0.2, 0.08, Dp + 0.2, 'galvanized');
  const yf = yd + 0.08;
  F.handrail(b, [[-W / 2, Dp / 2], [-W / 2, -Dp / 2], [W / 2, -Dp / 2], [W / 2, Dp / 2], [-W / 2 + 1.2, Dp / 2]], yf);
  F.stairs(b, [-W / 2 + 0.6, 0.15, Dp / 2 + yd * 1.15], [-W / 2 + 0.6, yf, Dp / 2 + 0.05], 0.85);
  const ya = yf + 0.55 * s + rb * 1.3;
  for (let i = 0; i < n; i++) {
    const z = zOf(i);
    const x0 = -Lb / 2 - 0.3 * s;
    // base frame on vibration isolators
    b.box(0, yf + 0.12, z, Lb + 2.2 * s, 0.3 * s, rb * 3.2, 'steelDark');
    for (const sx of [-1, 1]) for (const sz of [-1, 1]) b.cyl(sx * (Lb / 2 + 0.6 * s), yf, z + sz * rb * 1.3, 0.1, 0.12, 'yellow', { seg: 8 });
    // casing: cylindrical over the clarifier section, conical over the beach (feed/solids end at -X)
    const sh = b.shell(x0, ya, z, { axis: 'x', gap: 2.3 });
    sh.lathe([[0, 0], [rb * 0.75, 0], [rb * 0.8, 0.05], [rb * 1.32, Lb * 0.36], [rb * 1.32, Lb], [0, Lb]], 'stainless');
    b.box(x0 + Lb * 0.5, yf + 0.12 + 0.3 * s, z, Lb * 0.9, ya - rb * 0.9 - (yf + 0.12 + 0.3 * s), rb * 1.6, 'steelDark');
    // pillow blocks, scroll gearbox (liquid end) and belt-driven main motor beside the bowl
    b.box(x0 - 0.2 * s, yf + 0.12 + 0.3 * s, z, 0.3 * s, ya - (yf + 0.12 + 0.3 * s) + 0.15 * s, 0.5 * s, 'gear');
    b.box(x0 + Lb + 0.2 * s, yf + 0.12 + 0.3 * s, z, 0.3 * s, ya - (yf + 0.12 + 0.3 * s) + 0.15 * s, 0.5 * s, 'gear');
    b.rod([x0 + Lb + 0.35 * s, ya, z], [x0 + Lb + 0.95 * s, ya, z], rb * 0.62, 'gear');
    b.box(x0 + Lb + 0.5 * s, ya - rb * 1.1, z - rb * 1.6, 0.4 * s, rb * 2.2, rb * 3.4, 'yellow');             // belt guard
    b.along([x0 + Lb + 0.3 * s, ya - rb * 0.3, z - rb * 2.6], [-1, 0, 0], () => F.motor(b, 0.3 * s, 1.2 * s, {}));
    // feed tube (axial, at the conical end)
    b.pipe([[x0 + 0.1, ya, z], [x0 - 0.9 * s, ya, z], [x0 - 0.9 * s, ya + 0.9 * s, z]], 0.07 * s, 'pipe', { bend: 0.2 * s });
    // cake chute through the floor (beach end), centrate pipe (clarifier end)
    b.add(G.frustum(rb * 1.5, rb * 2.2, rb * 1.1, rb * 1.4, ya - rb * 0.6 - yd + 1.2).rotateX(Math.PI).translate(x0 + Lb * 0.14, ya - rb * 0.6, z), 'stainless');
    b.pipe([[x0 + Lb * 0.9, ya - rb * 1.2, z], [x0 + Lb * 0.9, yd - 0.8, z]], 0.12 * s, 'pipe');
    b.internals((c) => {
      // bowl (drawn translucent), scroll, liquid pond and cake on the beach
      c.lathe(x0, ya, z, [[rb * 0.45, 0.06], [rb * 1.12, Lb * 0.36], [rb * 1.12, Lb * 0.96], [rb * 0.4, Lb * 0.96]], 'stainless', { axis: 'x', layer: 'glass', alpha: 0.22 });
      c.lathe(x0, ya, z, [[rb * 1.08, Lb * 0.4], [rb * 1.08, Lb * 0.94], [rb * 0.82, Lb * 0.94], [rb * 0.82, Lb * 0.3]], sludge ? 'sludge' : 'slurry', { axis: 'x', layer: 'glass', alpha: 0.5 });
      c.rotor([x0, ya, z], { axis: 'x', speed: 5 }, (r2) => {
        r2.lathe(0, 0, 0, [[0, 0.08], [rb * 0.3, 0.1], [rb * 0.42, Lb * 0.36], [rb * 0.42, Lb * 0.94], [0, Lb * 0.94]], 'steelDark', { axis: 'x', seg: 14 });
        const turns = 9;
        // scroll flights: a helix whose radius follows the bowl (conical on the beach)
        const frames = [];
        const steps = turns * (c.hi ? 16 : 9);
        for (let k = 0; k <= steps; k++) {
          const u = k / steps, x = Lb * (0.1 + 0.82 * u);
          const R = (u < 0.3 ? rb * (0.5 + 0.55 * (u / 0.3)) : rb * 1.05) * 0.78;
          const a = u * turns * TAU;
          frames.push({ p: G.V(x, R * Math.cos(a), R * Math.sin(a)), n: G.V(0, Math.cos(a), Math.sin(a)), b: G.V(1, 0, 0), r: R * 0.3 });
        }
        r2.add(G.sweep(frames, rb * 0.2, 4, true), 'accent');
      });
      c.cyl(x0 + Lb * 0.14, yd - 0.9, z, rb * 0.6, 0.8, sludge ? 'sludge' : 'ddgs', { rTop: rb * 0.25, seg: 10 });
    });
  }
  // headers: feed above, centrate and cake below the floor
  const zA = zOf(0), zB = zOf(n - 1);
  const xF = -Lb / 2 - 0.3 * s - 0.9 * s, yF = ya + 0.9 * s;
  if (n > 1) b.rod([xF, yF, zA], [xF, yF, zB], 0.09 * s, 'pipe');
  b.pipe([[xF, yF, zA], [xF, yF, -Dp / 2 - 0.4]], 0.09 * s, 'pipe');
  b.port('in', [xF, yF, -Dp / 2 - 0.4], [0, 0, -1], { r: 0.09 * s, index: 0 });
  const xL = -Lb / 2 - 0.3 * s + Lb * 0.9, xS = -Lb / 2 - 0.3 * s + Lb * 0.14;
  b.rod([xL, yd - 0.8, zA], [xL, yd - 0.8, Dp / 2 + 0.5], 0.14 * s, 'pipe');
  b.box(xS, yd - 1.6, (zA + zB) / 2 + 0.3, 0.7, 0.5, zB - zA + 2.2, 'galvanized');                             // cake conveyor
  for (const zz of [zA - 0.5, zB + 1.0]) b.box(xS, 0.15, zz, 0.15, yd - 1.75, 0.15, 'steelDark');
  // BioSTEAM orders the outlets [solids, liquid] for the DDGS decanter and [centrate, sludge] for the sludge centrifuge
  b.port('out', [xS, yd - 1.35, zB + 1.4], [0, 0, 1], { r: 0.22, len: 0.3, index: sludge ? 1 : 0, medium: 'solids' });
  b.port('out', [xL, yd - 0.8, Dp / 2 + 0.5], [0, 0, 1], { r: 0.14 * s, index: sludge ? 0 : 1 });
  b.restPorts('in', (k) => ({ pos: [-W / 2, yf + 0.5 + k * 0.3, 0], dir: [-1, 0, 0], r: 0.08 }));
  b.restPorts('out', (k) => ({ pos: [W / 2, yf + 0.5 + k * 0.3, 0], dir: [1, 0, 0], r: 0.08 }));
  b.info = { flow_m3h: Q, machines: n, bowlDiameter: 2 * rb, bowlLength: Lb, type: 'decanter' };
  if (given > 0) b.note(`${n < nNeed ? `${n} of ${nNeed}` : n === 1 ? 'The one' : `All ${n}`} centrifuge${nNeed > 1 ? 's' : ''} of the simulation ${nNeed > 1 ? 'are' : 'is'} drawn.`);
  else b.note(`The simulation gives only the total flow (${Math.round(Q)} m³/h). It is drawn as ${n === 1 ? 'one decanter centrifuge' : `${n} decanter centrifuges side by side`}, because one large machine handles about 60 m³/h${n < nNeed ? ` (${n} of ${nNeed} needed)` : ''}.`);
  b.note('The machine dimensions are typical for the flow; the simulation does not size the bowl.');
  b.labelAnchor = G.V(0, ya + rb * 1.4 + 1.6, 0);
}

/** Disc-stack (liquid-liquid) centrifuge: vertical bowl with a stack of conical discs. */
function discStack(b, d) {
  const Q = d.num('Flow rate', 'volflow', 14, 'm3/hr');
  const s = scaled(1, Q, 13.5, 0.3, 0.75, 2.0);
  const R = 0.55 * s;
  F.pad(b, 3.4 * s, 2.6 * s, 0.2, 0.5 * s, 0);
  // frame housing the vertical spindle and gear, motor flange-mounted at the side
  b.box(0, 0.2, 0, 1.3 * s, 0.9 * s, 1.3 * s, 'gear');
  b.along([0.65 * s, 0.2 + 0.5 * s, 0], [1, 0, 0], () => F.motor(b, 0.3 * s, 1.3 * s, { feet: false }));
  b.box(1.3 * s, 0.2, 0, 0.9 * s, 0.2 + 0.5 * s - 0.3 * s - 0.2, 0.5 * s, 'motor', { shade: 0.8 });
  const yb = 0.2 + 0.9 * s;
  // bowl hood: cylinder with a conical top, sectioned in the cutaway
  const sh = b.shell(0, yb, 0, { gap: 2.2 });
  sh.lathe([[R * 1.1, 0], [R * 1.1, R * 0.9], [R * 0.45, R * 1.9], [R * 0.3, R * 1.9], [R * 0.3, R * 2.3], [0, R * 2.3]], 'stainless');
  sh.lathe([[R * 1.1, -0.02], [R * 1.25, -0.02], [R * 1.25, 0.08], [R * 1.1, 0.08]], 'flange', { rim: false });
  // feed in at the top centre; light phase (oil) and heavy phase leave through paring discs at the top
  const yt = yb + R * 2.3;
  b.pipe([[0, yt - 0.02, 0], [0, yt + 0.5 * s, 0], [-1.3 * s, yt + 0.5 * s, 0]], 0.07 * s, 'pipe', { bend: 0.18 * s });
  b.port('in', [-1.3 * s, yt + 0.5 * s, 0], [-1, 0, 0], { r: 0.07 * s, index: 0 });
  b.pipe([[0, yb + R * 2.1, R * 0.3], [0, yb + R * 2.1, 1.0 * s], [0, 0.8, 1.0 * s], [0, 0.8, 1.3 * s + 0.3]], 0.05 * s, 'svcSolvent', { bend: 0.15 * s });
  b.port('out', [0, 0.8, 1.3 * s + 0.3], [0, 0, 1], { r: 0.05 * s, index: 0 });
  b.pipe([[0, yb + R * 2.0, -R * 0.3], [0, yb + R * 2.0, -1.0 * s], [0, 0.6, -1.0 * s], [0, 0.6, -1.3 * s - 0.3]], 0.06 * s, 'pipe', { bend: 0.15 * s });
  b.port('out', [0, 0.6, -1.3 * s - 0.3], [0, 0, -1], { r: 0.06 * s, index: 1 });
  b.restPorts('in', (k) => ({ pos: [-0.65 * s, 0.6 + k * 0.2, 0], dir: [-1, 0, 0], r: 0.05 }));
  b.restPorts('out', (k) => ({ pos: [0, 0.4 + k * 0.2, 0.65 * s], dir: [0, 0, 1], r: 0.05 }));
  b.info = { flow_m3h: Q, bowlDiameter: 2 * R, type: 'disc stack' };
  b.note(`The simulation gives only the flow (${Q.toFixed(0)} m³/h). A typical disc-stack centrifuge is drawn; its size grows slowly with the flow.`);
  b.labelAnchor = G.V(0, yt + 1.4 * s, 0);
  b.internals((c) => {
    c.rotor([0, yb, 0], { axis: 'y', speed: 12 }, (rb) => {
      // bowl, distributor and the disc stack (thin conical plates shorten the settling distance)
      rb.lathe(0, 0, 0, [[R * 0.25, 0.05], [R * 0.95, 0.12], [R * 0.95, R * 0.8], [R * 0.36, R * 1.75]], 'steelDark', { seg: 24, phiStart: 1.2, phiLength: TAU - 2.4 });
      const nd = c.hi ? 12 : 6;
      for (let k = 0; k < nd; k++) {
        const y = R * 0.3 + (k / nd) * R * 1.0;
        rb.lathe(0, y, 0, [[R * 0.78, 0], [R * 0.28, R * 0.42]], 'accent', { seg: 20, shade: 0.8 + 0.2 * (k % 2) });
      }
      rb.cyl(0, 0, 0, 0.07 * s, R * 1.9, 'stainless', { seg: 8 });
    });
    c.cyl(0, yb - 0.6 * s, 0, 0.06 * s, 0.6 * s, 'stainless', { seg: 8 });
  });
}
