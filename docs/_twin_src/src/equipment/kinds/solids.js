// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Solids handling and thermal equipment: grain_handling (receiving and
// elevator, grain cleaner, DDGS load-out), conveyor, hammer_mill,
// drum_dryer, thermal_oxidizer.
//
// BioSTEAM costs most of these from a flow rate only; sizes are scaled from
// typical dry-grind plant equipment at the corn model's base flows.
import * as F from '../fittings.js';
import * as G from '../primitives.js';
import { clamp, scaled, fmtVolume } from '../design.js';

const TAU = Math.PI * 2;

// ----------------------------------------------------------- grain_handling
/**
 * Grain handling. Three BioSTEAM classes share this kind:
 *  - GrainHandling: truck receiving pit under a shed and a bucket elevator
 *    lifting the corn to the storage bins;
 *  - CleaningSystem: scalper/screen cleaner with a trash chute (2 outlets);
 *  - DDGSHandling: flat DDGS storage with conveyor fill and truck load-out.
 */
export function grain_handling(b, d) {
  const cls = `${b.unit.cls ?? ''} ${b.unit.line ?? ''}`.toLowerCase();
  if (/clean/.test(cls)) return cleaner(b, d);
  if (/ddgs/.test(cls)) return ddgsLoadout(b, d);
  return receiving(b, d);
}

function receiving(b, d) {
  const flow = d.num('Flow rate', 'massflow', 46000);
  const hE = scaled(30, flow, 46375, 0.15, 18, 38);          // elevator leg height
  // receiving shed over the dump pit (drive-through, open ends)
  const sw = 7, sd = 16, sh = 6.5;
  F.pad(b, sw + 1, sd + 1, 0.15, -1, 0);
  for (const x of [-1 - sw / 2, -1 + sw / 2]) {
    for (let k = 0; k <= 3; k++) b.box(x, 0.15, -sd / 2 + 0.3 + k * (sd - 0.6) / 3, 0.3, sh, 0.3, 'steelDark');
    b.box(x, 0.15 + sh * 0.45, 0, 0.08, sh * 0.55, sd - 0.3, 'wall', { layer: 'shell', ghost: 0.2 });
  }
  b.add(G.prism([[-sw / 2 - 0.4, 0], [sw / 2 + 0.4, 0], [sw / 2 + 0.4, 0.15], [0, 1.4], [-sw / 2 - 0.4, 0.15]], sd + 0.6).translate(-1, 0.15 + sh, 0), 'roof', { layer: 'shell', ghost: 0.2 });
  // dump pit grating and truck lane kerbs
  b.box(-1, 0.15, 0, 3.2, 0.06, 5, 'dark');
  for (let k = -4; k <= 4; k++) b.box(-1, 0.2, k * 0.55, 3.2, 0.03, 0.08, 'galvanized');
  b.port('in', [-1 - sw / 2 - 0.5, 1.2, 0], [-1, 0, 0], { stub: false, r: 0.4, medium: 'solids' });   // corn arrives by truck
  // bucket elevator: boot at the pit, twin-leg casing, head with drive and discharge spout
  const xe = -1 + sw / 2 + 1.6;
  b.box(xe, 0, 0, 1.6, 1.6, 1.3, 'galvanized', { shade: 0.9 });                         // boot
  b.box((xe - 1 + 0.2) / 2 + 0.6, 0.3, 0, xe - 1.2, 0.7, 0.9, 'galvanized', { shade: 0.85 });   // pit drag conveyor
  for (const s of [-1, 1]) b.box(xe + s * 0.38, 1.6, 0, 0.5, hE - 1.6, 0.9, 'galvanized', { layer: 'shell', ghost: 0.25 });
  b.box(xe, hE, 0, 1.9, 1.5, 1.2, 'galvanized');                                        // head section
  b.rod([xe, hE + 0.8, 0.6], [xe, hE + 0.8, 1.0], 0.5, 'gear');
  b.along([xe, hE + 0.8, 1.0], [0, 0, 1], () => F.motor(b, 0.3, 1.0, { feet: false }));
  if (b.hi) for (let y = 5; y < hE - 2; y += 5) b.box(xe, y, 0, 1.5, 0.12, 1.0, 'steelDark');
  // service platform and ladder at the head
  F.platformRect(b, xe - 1.6, -1.5, xe + 1.6, -0.6, hE - 0.2, { rails: 'nwe' });
  F.ladder(b, xe + 0.4, -0.6 - 0.02, 0, hE - 0.2, Math.PI, { cage: true });
  // support tower (four legs, braced)
  for (const [sx, sz] of [[-1, -1], [1, -1], [1, 1], [-1, 1]]) b.box(xe + sx * 1.3, 0, sz * 1.1, 0.18, hE - 0.3, 0.18, 'steelDark');
  if (b.hi) {
    for (let y = 0.5; y < hE - 5; y += 5) {
      for (const sz of [-1.1, 1.1]) { b.rod([xe - 1.3, y, sz], [xe + 1.3, y + 5, sz], 0.04, 'steelDark', { seg: 4 }); b.rod([xe + 1.3, y, sz], [xe - 1.3, y + 5, sz], 0.04, 'steelDark', { seg: 4 }); }
      b.box(xe, y + 5, 1.1, 2.6, 0.1, 0.1, 'steelDark'); b.box(xe, y + 5, -1.1, 2.6, 0.1, 0.1, 'steelDark');
    }
  }
  // discharge spout towards the bins
  const xs = xe + 4.5, ys = hE - 2.2;
  b.rod([xe + 0.9, hE + 0.3, 0], [xs, ys, 0], 0.32, 'galvanized');
  b.port('out', [xs, ys, 0], [0.87, -0.5, 0], { r: 0.32, len: 0.3, medium: 'solids' });
  b.restPorts('in', (k) => ({ pos: [-1, 1.0, -sd / 2 - 0.2 - k], dir: [0, 0, -1], r: 0.2, stub: false }));
  b.restPorts('out', (k) => ({ pos: [xe + 0.8, 0.8 + k * 0.5, 0], dir: [1, 0, 0], r: 0.2 }));
  b.info = { flow, elevatorHeight: hE, role: 'receiving and elevator' };
  b.note('The simulation gives only the grain flow. A typical truck-receiving pit with a bucket elevator is drawn at a fixed size.');
  b.labelAnchor = G.V(0, hE + 3, 0);
  b.internals((c) => {
    // belt and buckets inside the leg, grain in the pit hopper
    const nb = c.hi ? 26 : 10;
    for (let k = 0; k < nb; k++) {
      const y = 1.9 + (k / nb) * (hE - 2.0);
      c.box(xe - 0.38, y, 0, 0.3, 0.22, 0.6, 'grain');
      c.box(xe - 0.38, y - 0.05, 0, 0.34, 0.06, 0.66, 'steelDark');
      c.box(xe + 0.38, y + 0.3, 0, 0.3, 0.05, 0.6, 'steelDark');
    }
    for (const s of [-1, 1]) c.box(xe + s * 0.38 - s * 0.19, 1.7, 0, 0.03, hE - 1.4, 0.62, 'rubber');
    c.add(G.frustum(3.0, 4.8, 0.8, 0.8, 0.6).translate(-1, 0.2, 0), 'grain');
  });
}

function cleaner(b, d) {
  const flow = d.num('Flow rate', 'massflow', 46000);
  const s = scaled(1, flow, 46375, 0.25, 0.7, 1.5);
  const w = 4.4 * s, dp = 3.2 * s, yd = 3.6;
  F.pad(b, w + 2.4, dp + 1.6, 0.15);
  F.frame(b, -w / 2, -dp / 2, w / 2, dp / 2, [yd], { nx: 1, nz: 1, col: 0.18 });
  b.box(0, yd, 0, w + 0.1, 0.06, dp + 0.1, 'galvanized');
  F.handrail(b, [[-w / 2, -dp / 2], [w / 2, -dp / 2], [w / 2, dp / 2], [-w / 2, dp / 2]], yd + 0.06);
  F.stairs(b, [-w / 2 - 0.5, 0.15, dp / 2 - yd * 1.1], [-w / 2 - 0.5, yd + 0.06, dp / 2 - 0.3], 0.8);
  // inclined rotary-drum scalper in a dust-tight housing, on vibration mounts
  const L = w * 0.78, r = dp * 0.26;
  b.at({ y: yd + 0.06 + r + 0.55, rz: -0.09 }, () => {
    b.box(0, -r - 0.15, 0, L, 2 * r + 0.3, 2 * r + 0.35, 'steel', { layer: 'shell', ghost: 0.18 });
    b.box(L * 0.2, r + 0.15, 0, L * 0.3, 0.05, r * 1.4, 'dark', { layer: 'shell' });         // inspection door
    b.along([L / 2, 0, 0], [1, 0, 0], () => F.motor(b, 0.22, 0.8, { feet: false }));
    b.internals((c) => {
      c.rotor([0, 0, 0], { axis: 'x', speed: 1.5 }, (rb) => {
        // perforated drum: hoops and longitudinal bars
        for (let k = 0; k <= 6; k++) rb.torus(-L * 0.46 + k * L * 0.92 / 6, 0, 0, r * 0.92, 0.035, 'steelDark', { axis: 'x', seg: 20 });
        for (let k = 0; k < 14; k++) {
          const a = (k / 14) * TAU;
          rb.rod([-L * 0.46, r * 0.92 * Math.cos(a), r * 0.92 * Math.sin(a)], [L * 0.46, r * 0.92 * Math.cos(a), r * 0.92 * Math.sin(a)], 0.02, 'galvanized', { seg: 4 });
        }
        rb.rod([-L * 0.5, 0, 0], [L * 0.5, 0, 0], 0.07, 'steelDark');
      });
      c.box(0, -r * 0.92, 0, L * 0.8, r * 0.3, r * 1.1, 'grain');
    });
  });
  for (const x of [-L * 0.38, L * 0.38]) for (const z of [-r, r]) b.cyl(x, yd + 0.06, z, 0.1, 0.5, 'yellow', { seg: 8 });
  // inlet spout on top (upstream end), clean-grain hopper below the deck, trash chute at the far end
  b.port('in', [-L * 0.36, yd + 0.06 + 2 * r + 0.95, 0], [0, 1, 0], { r: 0.28, len: 0.5, index: 0, medium: 'solids' });
  b.add(G.frustum(L * 0.7, 2 * r, 0.6, 0.6, 1.6).rotateX(Math.PI).translate(-L * 0.05, yd - 0.02, 0), 'steel');
  b.pipe([[-L * 0.05, yd - 1.6, 0], [-L * 0.05, 0.9, 0], [w / 2 + 0.8, 0.9, 0]], 0.25, 'galvanized', { bend: 0.5 });
  b.port('out', [w / 2 + 0.8, 0.9, 0], [1, 0, 0], { r: 0.25, index: 0, medium: 'solids' });
  b.pipe([[L * 0.46, yd + 0.4, 0], [L * 0.46 + 0.5, yd + 0.2, 0], [L * 0.46 + 0.5, 1.6, dp / 2 + 0.6], [L * 0.46 + 0.5, 1.2, dp / 2 + 0.6]], 0.16, 'galvanized', { bend: 0.4 });
  b.port('out', [L * 0.46 + 0.5, 1.2, dp / 2 + 0.6], [0, -1, 0], { r: 0.16, len: 0.25, index: 1, medium: 'solids' });
  // aspiration: cyclone and fan pulling dust off the screen
  const xc = -w / 2 + 0.9, zc = -dp / 2 - 0.0 + 0.8;
  b.lathe(xc, yd + 0.06, zc, [[0.1, 0.4], [0.45, 1.6], [0.45, 2.6], [0, 2.6]], 'galvanized');
  b.pipe([[xc, yd + 2.66, zc], [xc, yd + 3.1, zc], [xc + 1.2, yd + 3.1, zc]], 0.14, 'galvanized', { bend: 0.3 });
  b.restPorts('in', (k) => ({ pos: [-w / 2, yd + 1 + k * 0.4, 0], dir: [-1, 0, 0], r: 0.15 }));
  b.restPorts('out', (k) => ({ pos: [w / 2, yd + 1 + k * 0.4, 0], dir: [1, 0, 0], r: 0.15 }));
  b.info = { flow, role: 'grain cleaner (scalper)' };
  b.note('The simulation gives only the grain flow. A typical grain cleaner is drawn at a fixed size.');
}

function ddgsLoadout(b, d) {
  const flow = d.num('Flow rate', 'massflow', 12000);
  const s = scaled(1, flow, 12238, 0.33, 0.7, 1.5);
  const w = 22 * s, dp = 13 * s, h = 6.5;
  const top = F.building(b, 0, 0, w, dp, h, { roof: 'gable', layer: 'shell', ghost: 0.16, rise: 2.4,
    doors: [{ side: 'e', w: 4.2, h: 4.6, off: -dp * 0.2 }, { side: 'e', w: 4.2, h: 4.6, off: dp * 0.2 }] });
  // inclined belt conveyor from grade into the ridge
  const x0 = -w / 2 - 9, y1 = h + 1.6;
  b.rod([x0, 0.9, 0], [-w / 2 + 1.0, y1, 0], 0.55, 'galvanized', { seg: 4 });
  for (let k = 1; k <= 3; k++) {
    const x = x0 + (k / 4) * (-w / 2 + 1 - x0), y = 0.9 + (k / 4) * (y1 - 0.9);
    b.box(x, 0, 0.5, 0.14, y - 0.4, 0.14, 'steelDark'); b.box(x, 0, -0.5, 0.14, y - 0.4, 0.14, 'steelDark');
  }
  b.box(x0 - 0.3, 0, 0, 1.4, 1.3, 1.2, 'steel');
  b.port('in', [x0 - 1.0, 0.8, 0], [-1, 0, 0], { r: 0.25, len: 0.3, index: 0, medium: 'solids' });
  // truck load-out spout
  b.pipe([[w / 2 - 1.5, h * 0.8, 0], [w / 2 + 2.2, h * 0.8, 0], [w / 2 + 2.2, 4.3, 0]], 0.3, 'galvanized', { bend: 0.6 });
  b.port('out', [w / 2 + 2.2, 4.3, 0], [0, -1, 0], { r: 0.3, len: 0.3, index: 0, medium: 'solids' });
  b.box(w / 2 + 2.2, 0, 0, 3.4, 0.12, 9, 'concrete');
  b.restPorts('in', (k) => ({ pos: [-w / 2, 1 + k * 0.5, dp * 0.3], dir: [-1, 0, 0], r: 0.15 }));
  b.restPorts('out', (k) => ({ pos: [w / 2, 1 + k * 0.5, dp * 0.4], dir: [1, 0, 0], r: 0.15 }));
  b.info = { flow, role: 'DDGS storage and load-out' };
  b.note('The simulation gives only the product flow. A typical storage and truck load-out building is drawn at a fixed size.');
  b.labelAnchor = G.V(0, top + 1.5, 0);
  b.internals((c) => {
    // DDGS piles on the floor under the tripper conveyor
    for (let k = 0; k < 3; k++) {
      const x = -w * 0.3 + k * w * 0.27;
      c.lathe(x, 0.16, 0, [[dp * 0.4, 0], [0, dp * 0.4 * 0.62]], 'ddgs', { seg: 28 });
    }
    c.box(0, h + 0.9, 0, w * 0.86, 0.35, 0.9, 'galvanized');
  });
}

// ----------------------------------------------------------------- conveyor
/**
 * Screw conveyor for wet distillers grains (a covered U-trough with a
 * rotating helical flight), slightly inclined, with its drive at the head.
 * Length scales weakly with the flow rate.
 */
export function conveyor(b, d) {
  const flow = d.num('Flow rate', 'massflow', 12000);
  const L = scaled(9, flow, 12555, 0.3, 6, 14);
  const r = scaled(0.3, flow, 12555, 0.33, 0.22, 0.5);
  const rise = L * 0.2;
  const ang = Math.atan2(rise, L);
  const y0 = 1.0;
  const dir = [Math.cos(ang), Math.sin(ang), 0];
  F.pad(b, L + 1.6, 2.0, 0.12);
  b.along([-L / 2, y0, 0], dir, () => {
    const Ls = L / Math.cos(ang);
    // trough (U section) and bolted covers
    b.add(G.prism([[-r * 1.1, 0], [-r * 1.1, -r * 0.2], [-r * 0.78, -r * 0.98], [0, -r * 1.2], [r * 0.78, -r * 0.98], [r * 1.1, -r * 0.2], [r * 1.1, 0]], Ls).rotateY(Math.PI / 2).translate(Ls / 2, 0, 0), 'galvanized', { layer: 'shell', ghost: 0.18 });
    b.box(Ls / 2, 0, 0, Ls, 0.04, r * 2.3, 'galvanized', { layer: 'shell', shade: 0.9 });
    if (b.hi) for (let x = 1; x < Ls; x += 1.5) b.box(x, -r * 1.25, 0, 0.06, r * 1.3, r * 2.4, 'steelDark');
    // end plates, drive (gear reducer + motor) at the head
    b.box(0, -r * 1.25, 0, 0.05, r * 1.35, r * 2.3, 'steelDark');
    b.box(Ls, -r * 1.25, 0, 0.05, r * 1.35, r * 2.3, 'steelDark');
    b.box(Ls + 0.3, -r * 0.5, 0, 0.5, r * 1.0, r * 1.2, 'gear');
    b.along([Ls + 0.55, 0, 0], [1, 0, 0], () => F.motor(b, r * 0.6, r * 2.6, { feet: false }));
    // inlet hopper at the tail
    b.add(G.frustum(r * 1.8, r * 1.8, r * 3.2, r * 3.2, r * 2).translate(r * 2.2, 0.04, 0), 'galvanized');
    b.internals((c) => {
      c.rotor([0, -r * 0.2, 0], { axis: 'x', speed: 2.5 }, (rb) => {
        rb.rod([0.05, 0, 0], [Ls - 0.05, 0, 0], r * 0.2, 'steelDark');
        // flight: a helix of pitch ~ one diameter
        const turns = Math.max(3, Math.round(Ls / (2 * r)));
        const g = G.helix(r * 0.52, 0, Ls - 0.2, turns, r * 0.36, { seg: 4, stepsPerTurn: c.hi ? 14 : 8 });
        g.rotateZ(-Math.PI / 2).translate(0.1, 0, 0);
        rb.add(g, 'stainless');
      });
      c.box(Ls / 2, -r * 1.12, 0, Ls * 0.94, r * 0.5, r * 1.3, 'ddgs');
    });
  });
  // supports
  for (const u of [0.12, 0.5, 0.88]) {
    const x = -L / 2 + u * L, y = y0 + u * rise - r * 1.25;
    b.box(x, 0.12, r * 0.9, 0.12, y - 0.12, 0.12, 'steelDark'); b.box(x, 0.12, -r * 0.9, 0.12, y - 0.12, 0.12, 'steelDark');
    b.box(x, y - 0.1, 0, 0.14, 0.1, r * 2.2, 'steelDark');
  }
  b.port('in', [-L / 2 + r * 2.2, y0 + r * 2.5, 0], [0, 1, 0], { r: r * 1.0, len: 0.25, medium: 'solids' });
  // discharge spout under the head
  const xh = L / 2 - 0.5, yh = y0 + rise - r * 1.4 - 0.1;
  b.cyl(xh, yh - 0.7, 0, r * 0.8, 0.8, 'galvanized', { seg: 10 });
  b.port('out', [xh, yh - 0.7, 0], [0, -1, 0], { r: r * 0.8, len: 0.2, medium: 'solids' });
  b.restPorts('in', (k) => ({ pos: [-L / 2, y0 + 0.2 + k * 0.3, 0], dir: [-1, 0, 0], r: 0.1 }));
  b.restPorts('out', (k) => ({ pos: [L / 2, y0 + rise + k * 0.3, r], dir: [0, 0, 1], r: 0.1 }));
  b.info = { flow, length: L, screwDiameter: r * 2 };
  b.note('The simulation gives only the flow of wet grains. A typical screw conveyor is drawn; its diameter grows with the flow and its length is chosen to fit the plant layout.');
}

// -------------------------------------------------------------- hammer_mill
/**
 * Hammer mill: a rotor of swinging hammers shatters the kernels against a
 * perforated screen. Direct-coupled motor (the corn model charges 314 kW at
 * 46 t/h), feeder on top, plenum hopper underneath.
 */
export function hammer_mill(b, d) {
  const flow = d.num('Flow rate', 'massflow', 46000);
  const s = scaled(1, flow, 46235, 0.3, 0.7, 1.5);
  const R = 0.75 * s, wd = 1.5 * s;                           // rotor radius, mill width (along Z = shaft axis)
  const yd = 2.6;                                             // mill floor above the plenum
  F.pad(b, 5.2 * s + 1, 4.2 * s + 2.6, 0.15, 0, 0.9 * s);
  F.frame(b, -2.4 * s, -1.4 * s, 2.4 * s, 3.4 * s, [yd], { nx: 1, nz: 1, col: 0.2 });
  b.box(0, yd, 1.0 * s, 4.9 * s, 0.08, 4.9 * s, 'galvanized');
  const ys = yd + 0.08 + R + 0.35;                            // shaft axis
  // housing: teardrop section (round below, flat-shouldered above), extruded along the shaft
  const outline = [];
  for (let k = 0; k <= 16; k++) { const a = Math.PI + (k / 16) * Math.PI; outline.push([R * 1.12 * Math.cos(a), R * 1.12 * Math.sin(a)]); }
  outline.push([R * 1.12, R * 0.75], [R * 0.6, R * 1.25], [-R * 0.6, R * 1.25], [-R * 1.12, R * 0.75]);
  b.add(G.prism(outline, wd).translate(0, ys, 0), 'steel', { layer: 'shell', ghost: 0.2 });
  b.box(0, yd + 0.08, 0, R * 2.5, 0.3, wd * 1.15, 'steelDark');
  for (const sx of [-1, 1]) b.box(sx * R * 1.13, ys - R * 0.3, 0, 0.05, R * 1.0, wd * 0.8, 'yellow', { layer: 'shell' });     // screen access doors
  // feeder (rotary) and inlet chute with a magnet on top
  b.add(G.frustum(R * 1.1, wd * 0.9, R * 1.5, wd * 0.9, 0.7).translate(0, ys + R * 1.25, 0), 'steel');
  b.box(0, ys + R * 1.25 + 0.7, 0, R * 1.5, 0.5, wd * 0.9, 'gear');
  b.port('in', [0, ys + R * 1.25 + 1.2, 0], [0, 1, 0], { r: 0.3 * s, len: 0.5, medium: 'solids' });
  // bearings, coupling guard, motor on the same floor
  b.box(0, ys - 0.2, wd / 2 + 0.25, 0.5, 0.4, 0.3, 'steelDark');
  b.box(0, ys - 0.2, -wd / 2 - 0.25, 0.5, 0.4, 0.3, 'steelDark');
  b.box(0, ys - 0.3, wd / 2 + 0.75, 0.6, 0.6, 0.6, 'yellow');
  const rm = 0.42 * s, Lm = 1.7 * s;
  b.along([0, ys, wd / 2 + 1.05], [0, 0, 1], () => F.motor(b, rm, Lm, {}));
  b.box(0, yd + 0.08, wd / 2 + 1.05 + Lm / 2, rm * 2.2, ys - rm * 1.12 - yd - 0.08, Lm * 0.7, 'steelDark');
  // plenum hopper under the floor with the air-relief filter
  b.add(G.frustum(R * 2.2, wd, 0.5, 0.5, 1.5).rotateX(Math.PI).translate(0, yd, 0), 'steel');
  b.pipe([[0, yd - 1.5, 0], [0, 0.75, 0], [2.4 * s + 0.6, 0.75, 0]], 0.25, 'galvanized', { bend: 0.5 });
  b.port('out', [2.4 * s + 0.6, 0.75, 0], [1, 0, 0], { r: 0.25, medium: 'solids' });
  b.box(-1.6 * s, yd + 0.08, 2.6 * s, 1.0, 2.2, 1.0, 'galvanized');
  b.pipe([[-R * 0.9, yd - 0.5, 0.2], [-1.6 * s, yd - 0.5, 0.2], [-1.6 * s, yd - 0.5, 2.6 * s], [-1.6 * s, yd + 0.1, 2.6 * s]], 0.14, 'galvanized', { bend: 0.3 });
  F.handrail(b, [[-2.45 * s, -1.45 * s], [2.45 * s, -1.45 * s], [2.45 * s, 3.45 * s], [-2.45 * s, 3.45 * s]], yd + 0.08);
  F.stairs(b, [-2.45 * s - 0.5, 0.15, 3.0 * s - yd * 1.15], [-2.45 * s - 0.5, yd + 0.08, 3.0 * s], 0.8);
  b.restPorts('in', (k) => ({ pos: [-R * 0.5 - k * 0.2, ys + R * 1.25 + 1.2, wd * 0.3], dir: [0, 1, 0], r: 0.1 }));
  b.restPorts('out', (k) => ({ pos: [2.4 * s, 1.2 + k * 0.4, 0.6], dir: [1, 0, 0], r: 0.1 }));
  b.info = { flow, rotorDiameter: 2 * R, motorKW: d.powerKW([], null) };
  b.note('The simulation gives only the corn flow and the motor power. A typical hammer mill is drawn; its size grows slowly with the flow.');
  b.labelAnchor = G.V(0, ys + R * 1.25 + 2.6, 0.9 * s);
  b.internals((c) => {
    // rotor: discs on the shaft carrying rows of free-swinging hammers
    c.rotor([0, ys, 0], { axis: 'z', speed: 9 }, (rb) => {
      rb.rod([0, 0, -wd / 2 - 0.4], [0, 0, wd / 2 + 0.9], 0.09 * s, 'steelDark');
      const nd = 5;
      for (let k = 0; k < nd; k++) {
        const z = -wd * 0.4 + k * wd * 0.8 / (nd - 1);
        rb.rod([0, 0, z - 0.02], [0, 0, z + 0.02], R * 0.6, 'steelDark');
        for (let q = 0; q < 4; q++) {
          const a = (q / 4) * TAU + k * 0.4;
          rb.at({ z, rz: a }, () => rb.box(0, R * 0.5, 0, 0.09 * s, R * 0.48, 0.04, 'accent'));
        }
      }
    });
    // screen: perforated arc under the rotor
    c.add(G.lathe([[R * 1.03, -wd * 0.45], [R * 1.03, wd * 0.45]], 24, { phiStart: -Math.PI * 0.45, phiLength: Math.PI * 0.9 }).rotateX(Math.PI / 2).translate(0, ys, 0), 'steelDark');
    c.add(G.frustum(R * 1.6, wd * 0.8, 0.3, 0.3, 0.5).rotateX(Math.PI).translate(0, yd - 0.7, 0), 'grain');
  });
}

// --------------------------------------------------------------- drum_dryer
/**
 * Direct-fired rotary drum dryer for DDGS: burner and furnace at the feed
 * end, a rotating drum with lifting flights riding on trunnion rollers, a
 * discharge hood with cyclones and an exhaust fan.
 *
 * Diameter and total length are the design results. BioSTEAM sizes ONE
 * drum from the evaporation rate, which makes it far longer than any real
 * shell; it is drawn as parallel drums of the same diameter (each at most
 * ~8 diameters long) with the same total length, volume and area.
 * Ports: in 0 wet solids, in 1 air, in 2 natural gas; out 0 dried solids,
 * out 1 hot (humid) gas, out 2 combustion emissions.
 */
export function drum_dryer(b, d) {
  const Ddata = d.num('Diameter', 'length', 3.3);
  const D = clamp(Ddata, 0.8, 7);
  const Ltot = d.num('Length', 'length', D * 8, 'm');
  const n = clamp(Math.ceil(Ltot / (8.2 * D)), 1, 8);
  const L = Ltot / n;
  const r = D / 2;
  const yc = r + 1.5;
  const pz = D + 2.6;
  const zOf = (i) => (i - (n - 1) / 2) * pz;
  const x0 = -L / 2, x1 = L / 2;
  const Lf = D * 1.5;                                         // furnace length
  F.pad(b, L + Lf + D * 3 + 9, n * pz + 2, 0.2, D * 0.5, 0);
  for (let i = 0; i < n; i++) {
    const z = zOf(i);
    // furnace (refractory lined) with burner and gas train
    b.lathe(x0 - Lf - 0.3, yc, z, [[0, 0], [r * 0.5, 0], [r * 0.95, Lf * 0.25], [r * 0.95, Lf], [r * 0.75, Lf + 0.3], [0, Lf + 0.3]], 'brick', { axis: 'x' });
    b.box(x0 - Lf * 0.5, 0.2, z, Lf * 0.6, yc - r * 0.9 - 0.2, r * 1.2, 'steelDark');
    b.rod([x0 - Lf - 1.2, yc, z], [x0 - Lf - 0.3, yc, z], r * 0.3, 'red');                       // burner
    b.pipe([[x0 - Lf - 0.9, yc - r * 0.3, z], [x0 - Lf - 0.9, 0.7, z], [x0 - Lf - 0.9, 0.7, z - r - 0.6]], 0.07, 'svcGas', { bend: 0.15 });
    // wet cake feed chute into the drum throat
    b.pipe([[x0 - 0.2, yc + r + 2.0, z], [x0 - 0.2, yc + r + 0.6, z], [x0 + 0.5, yc + r * 0.2, z]], r * 0.28, 'galvanized', { bend: r * 0.5 });
    // drum shell (sectioned in the cutaway); tyres, girth gear and seams turn with it
    const sh = b.shell(x0, yc, z, { axis: 'x', gap: 2.2 });
    sh.lathe([[r * 0.8, 0], [r, 0.4], [r, L - 0.4], [r * 0.8, L]], 'steel');
    b.rotor([x0, yc, z], { axis: 'x', speed: 0.5 }, (rb) => {
      for (const u of [0.2, 0.8]) rb.lathe(u * L, 0, 0, [[r + 0.02, -0.18], [r + 0.2, -0.18], [r + 0.2, 0.18], [r + 0.02, 0.18]], 'steelDark', { axis: 'x' });   // riding rings
      rb.lathe(L * 0.3, 0, 0, [[r + 0.02, -0.12], [r + 0.26, -0.12], [r + 0.26, 0.12], [r + 0.02, 0.12]], 'gear', { axis: 'x' });                           // girth gear
      const nt = b.hi ? 36 : 12;
      for (let k = 0; k < nt; k++) rb.at({ x: L * 0.3, rx: (k / nt) * TAU }, () => rb.box(0, r + 0.25, 0, 0.22, 0.08, 0.1, 'gear', { shade: 0.8 }));
      // longitudinal seams / stiffeners make the rotation readable
      for (let k = 0; k < 4; k++) rb.at({ rx: (k / 4) * TAU + 0.3 }, () => rb.box(L * 0.55, r + 0.005, 0, L * 0.38, 0.03, 0.12, 'steel', { shade: 0.8 }));
      for (let k = 0; k < 3; k++) rb.at({ rx: (k / 3) * TAU }, () => rb.box(L * 0.1, r + 0.005, 0, L * 0.12, 0.03, 0.12, 'steel', { shade: 0.8 }));
    });
    // trunnion roller stations and the pinion drive
    for (const u of [0.2, 0.8]) {
      const x = x0 + u * L;
      b.box(x, 0.2, z, 1.2, yc - r - 0.75, D * 0.95, 'concrete');
      for (const s of [-1, 1]) b.rod([x - 0.25, yc - (r + 0.2) * 0.87 - 0.26, z + s * (r + 0.2) * 0.5 + s * 0.26 * 0.5], [x + 0.25, yc - (r + 0.2) * 0.87 - 0.26, z + s * (r + 0.2) * 0.5 + s * 0.26 * 0.5], 0.3, 'steelDark');
    }
    b.box(x0 + L * 0.3 + 1.4, 0.2, z + r * 0.8, 2.2, 0.5, 1.2, 'concrete');
    b.box(x0 + L * 0.3 + 0.7, 0.7, z + r * 0.8, 0.8, 0.7, 0.8, 'gear');
    b.along([x0 + L * 0.3 + 1.2, 1.05, z + r * 0.8], [1, 0, 0], () => F.motor(b, 0.32, 1.2, {}));
    // discharge hood: product drops out below, humid gas leaves on top
    b.box(x1 + D * 0.35, yc - r * 1.25, z, D * 0.8, D * 1.3, D * 1.2, 'steel', { layer: 'shell', ghost: 0.2 });
    b.add(G.frustum(D * 0.8, D * 1.2, 0.5, 0.5, yc - r * 1.25 - 0.9).rotateX(Math.PI).translate(x1 + D * 0.35, yc - r * 1.25, z), 'steel');
    b.pipe([[x1 + D * 0.35, yc + r * 1.35, z], [x1 + D * 0.35, yc + r * 1.35 + 1.4, z], [x1 + D * 1.2 + 1.0, yc + r * 1.35 + 1.4, z]], r * 0.45, 'galvanized', { bend: r * 0.8 });
    b.internals((c) => {
      // lifting flights shower the solids through the hot gas (they turn with the drum)
      c.rotor([x0, yc, z], { axis: 'x', speed: 0.5 }, (rb) => {
        const nf = 12;
        for (let k = 0; k < nf; k++) rb.at({ rx: (k / nf) * TAU }, () => {
          rb.box(L * 0.5, r * 0.82, 0, L * 0.9, r * 0.16, 0.03, 'steelDark');
          rb.box(L * 0.5, r * 0.82, r * 0.06, L * 0.9, 0.03, r * 0.12, 'steelDark');
        });
      });
      // bed of solids along the bottom, darkening as it dries; flame at the feed end
      c.box(x0 + L * 0.5, yc - r * 0.97, z, L * 0.92, r * 0.28, r * 1.1, 'ddgs');
      c.lathe(x0 - Lf * 0.7, yc, z, [[0, 0], [r * 0.35, Lf * 0.15], [r * 0.5, Lf * 0.5], [r * 0.3, Lf * 0.95], [0, Lf * 1.5]], 'flame', { axis: 'x', layer: 'glass', alpha: 0.55 });
      // falling curtain of particles
      const np = c.hi ? 60 : 20;
      for (let k = 0; k < np; k++) {
        const u = (k + 0.5) / np;
        c.box(x0 + L * (0.06 + 0.88 * u), yc - r * 0.7 + ((k * 37) % 11) / 11 * r * 1.3, z + (((k * 53) % 17) / 17 - 0.5) * r * 1.1, 0.08, 0.3, 0.08, 'ddgs');
      }
    });
  }
  const zLo = zOf(0), zHi = zOf(n - 1);
  // common wet-cake distribution conveyor over the feed ends
  const yFeed = yc + r + 2.0;
  b.box(x0 - 0.2, yFeed, (zLo + zHi) / 2 - 0.9, 0.9, 0.7, zHi - zLo + 2.6, 'galvanized');
  b.box(x0 - 0.2, 0.2, zLo - 1.9, 0.2, yFeed - 0.2, 0.2, 'steelDark');
  b.box(x0 - 0.2, 0.2, zHi + 0.3 + r, 0.2, yFeed - 0.2, 0.2, 'steelDark');
  b.port('in', [x0 - 0.2, yFeed + 0.35, zLo - 2.2], [0, 0, -1], { r: 0.3, len: 0.3, index: 0, medium: 'solids' });
  // combustion air fan and header, natural gas header
  const xAir = x0 - Lf - 2.0;
  b.rod([xAir + 0.5, yc + r * 0.7, zLo - r * 0.2], [xAir + 0.5, yc + r * 0.7, zHi + r * 0.2], 0.35, 'galvanized');
  for (let i = 0; i < n; i++) b.rod([xAir + 0.5, yc + r * 0.7, zOf(i)], [x0 - Lf + 0.2, yc + r * 0.7, zOf(i)], 0.25, 'galvanized');
  b.box(xAir + 0.5, 0.2, zLo - r * 0.2 - 1.2, 1.6, yc + r * 0.7 + 0.5, 1.6, 'galvanized', { shade: 0.9 });
  b.port('in', [xAir - 0.3, yc * 0.6, zLo - r * 0.2 - 1.2], [-1, 0, 0], { r: 0.45, len: 0.3, index: 1, medium: 'gas' });
  b.rod([x0 - Lf - 0.9, 0.7, zLo - r - 0.6], [x0 - Lf - 0.9, 0.7, zHi - r - 0.6 + 0.01], 0.09, 'svcGas');
  b.port('in', [x0 - Lf - 0.9, 0.7, zLo - r - 0.6], [0, 0, -1], { r: 0.09, index: 2 });
  // dried product conveyor under the hoods
  const xd = x1 + D * 0.35;
  b.box(xd, 0.25, (zLo + zHi) / 2 + 0.6, 0.7, 0.6, zHi - zLo + D + 1.2, 'galvanized', { shade: 0.9 });
  b.port('out', [xd, 0.55, zHi + D / 2 + 1.2], [0, 0, 1], { r: 0.25, len: 0.3, index: 0, medium: 'solids' });
  // exhaust: header -> cyclone -> fan -> to the thermal oxidizer; short furnace purge stack for the emissions
  const xh = x1 + D * 1.2 + 1.0, yh = yc + r * 1.35 + 1.4;
  b.rod([xh, yh, zLo - 0.01], [xh, yh, zHi + D * 0.8 + 2.0], r * 0.55, 'galvanized');
  const zc = zHi + D * 0.8 + 2.0, rc = D * 0.55;
  b.lathe(xh, 0.2, zc, [[0, 1.0], [rc * 0.25, 1.0], [rc, 1.0 + rc * 2.4], [rc, 1.0 + rc * 4.4], [0, 1.0 + rc * 4.4]], 'galvanized');
  F.legs(b, xh, zc, rc * 0.8, 4, 0.2, 1.2 + rc * 2.6, 0.1);
  const ytop = 1.2 + rc * 4.4;
  b.pipe([[xh, ytop - 0.05, zc], [xh, ytop + 1.0, zc], [xh + rc + 2.2, ytop + 1.0, zc], [xh + rc + 2.2, 1.6, zc]], rc * 0.4, 'galvanized', { bend: rc * 0.6 });
  b.box(xh + rc + 2.2, 0.2, zc, 1.8, 1.6, 1.4, 'galvanized', { shade: 0.9 });                // exhaust fan
  b.along([xh + rc + 2.2, 0.9, zc - 0.7], [0, 0, -1], () => F.motor(b, 0.35, 1.2, {}));
  b.port('out', [xh + rc + 3.1, 1.0, zc], [1, 0, 0], { r: rc * 0.4, len: 0.4, index: 1, medium: 'gas' });
  const xs = x0 - Lf * 0.5, zs = zHi + r + 1.4;
  const top = F.stack(b, xs, 0.2, zs, 0.35, yc + r + 6, { band: false });
  b.pipe([[xs, yc, zHi + r * 0.9], [xs, yc, zs]], 0.25, 'galvanized');
  b.port('out', [xs, top, zs], [0, 1, 0], { r: 0.28, index: 2, stub: false, medium: 'gas' });
  b.restPorts('in', (k) => ({ pos: [x0 - Lf - 1.2, 1 + k * 0.4, zLo], dir: [-1, 0, 0], r: 0.1 }));
  b.restPorts('out', (k) => ({ pos: [xd + 0.35, 1.5 + k * 0.4, zLo], dir: [1, 0, 0], r: 0.1 }));
  b.info = { diameter: D, designLength: Ltot, drums: n, drumLength: L };
  if (n > 1) b.notes.push(`The simulation sizes a single drum ${Ltot.toFixed(0)} m long, longer than any real dryer shell. It is drawn as ${n} drums side by side, each ${L.toFixed(1)} m long, with the same diameter and the same total length, volume and drying area.`);
  if (Math.abs(D - Ddata) > 1e-6) b.notes.push(`Drum diameter drawn as ${D.toFixed(1)} m (the simulation says ${Ddata.toFixed(1)} m).`);
  b.notes.push('The furnace, cyclone, fans and conveyors are drawn at typical proportions to the drum; the simulation sizes only the drum.');
  b.labelAnchor = G.V(0, yc + r + 3.5, 0);
}

// --------------------------------------------------------- thermal_oxidizer
/**
 * Thermal oxidizer: dryer off-gas is burnt with natural gas in a
 * refractory-lined chamber and released through a stack.
 * One chamber per design "Number of vessels", each sized from the design
 * "Vessel volume" (L = 3.2 D); several chambers share overhead waste-gas and
 * fuel-gas headers, an outlet manifold and one stack.
 * Ports: in 0 waste gas, in 1 air, in 2 natural gas; out 0 stack gas.
 */
export function thermal_oxidizer(b, d) {
  const V = b.fit(d.num(['Vessel volume', 'Total volume', 'Volume'], 'volume', 10, 'm3'), 1.5, 1e4, 'Each combustion chamber', fmtVolume);
  const nData = d.count(['Number of vessels'], 1, 1);
  const nv = Math.min(nData, 8);
  const D = Math.cbrt((4 * V) / (Math.PI * 3.2));
  const r = D / 2 + 0.15;                                     // + refractory and casing
  const L = 3.2 * D;
  const yc = r + 0.9;
  const x0 = -L / 2;
  const pz = 2 * r + 3.4;
  const zOf = (k) => (k - (nv - 1) / 2) * pz;
  const rw = clamp(r * 0.45, 0.2, 0.6);
  const yH = yc + r + 1.1;                                    // overhead headers (several chambers)
  const xs = x0 + L + 0.9 + r * 1.6;
  F.pad(b, L + r * 5 + 4, (nv - 1) * pz + r * 2 + 3.4, 0.2, r * 1.2, 0);
  for (let k = 0; k < nv; k++) {
    b.at({ z: zOf(k) }, () => {
      const sh = b.shell(x0, yc, 0, { axis: 'x', gap: 2.2 });
      sh.lathe([[0, -0.25], [r * 0.6, -0.25], [r, 0.1], [r, L], [r * 0.7, L + 0.4], [r * 0.7, L + 0.9]], 'steel');
      if (b.hi) for (let j = 1; j < 4; j++) sh.lathe([[r + 0.012, j * L / 4 - 0.04], [r + 0.012, j * L / 4 + 0.04]], 'steelDark', { rim: false });
      // refractory lining with a choke ring that promotes mixing (the "three T's": time, temperature, turbulence);
      // part of the shell so that it is sectioned with it
      sh.lathe([[r - 0.14, L - 0.02], [r - 0.14, L * 0.65], [r * 0.55, L * 0.62], [r * 0.55, L * 0.58], [r - 0.14, L * 0.55], [r - 0.14, 0.12]], 'brick', { rim: false });
      F.saddles(b, [x0 + L * 0.2, x0 + L * 0.8], yc, 0, r);
      // burner with its combustion-air blower
      b.rod([x0 - 1.1, yc, 0], [x0 - 0.25, yc, 0], r * 0.42, 'red');
      b.box(x0 - 1.3, 0.2, 0, 0.6, yc - 0.2 - r * 0.3, 0.6, 'steelDark');
      b.box(x0 - 1.0, 0.2, -r - 1.0, 1.3, 1.3, 1.1, 'galvanized');
      b.pipe([[x0 - 1.0, 1.5, -r - 1.0], [x0 - 1.0, yc, -r - 1.0], [x0 - 0.8, yc, -r * 0.42]], 0.2, 'galvanized', { bend: 0.4 });
      b.along([x0 - 0.35, 0.85, -r - 1.0], [1, 0, 0], () => F.motor(b, 0.25, 0.9, {}));
      // combustion air: the first blower carries the port, the others draw in ambient air
      if (!(k === 0 && b.port('in', [x0 - 1.65, 0.85, -r - 1.0], [-1, 0, 0], { r: 0.22, len: 0.25, index: 1, medium: 'gas' }))) b.nozzle([x0 - 1.65, 0.85, -r - 1.0], [-1, 0, 0], 0.22, 0.25);
      if (nv === 1) {
        // waste gas inlet (tangential, near the burner end) and the fuel-gas train
        b.port('in', [x0 + L * 0.12, yc, -r + 0.02], [0, 0, -1], { r: rw, len: 0.6, index: 0, medium: 'gas' });
        b.pipe([[x0 - 0.7, yc - r * 0.42, 0], [x0 - 0.7, 0.6, 0], [x0 - 0.7, 0.6, r + 0.9]], 0.06, 'svcGas', { bend: 0.15 });
        F.valve(b, [x0 - 0.7, 0.6, r * 0.5 + 0.3], [0, 0, 1], 0.06, {});
        b.port('in', [x0 - 0.7, 0.6, r + 0.9], [0, 0, 1], { r: 0.06, index: 2, medium: 'gas' });
      } else {
        // drops from the overhead headers
        b.rod([x0 + L * 0.12, yH, 0], [x0 + L * 0.12, yc + r - 0.03, 0], rw * 0.8, 'steel');
        b.rod([x0 - 0.7, yH, 0], [x0 - 0.7, yc + r * 0.4, 0], 0.06, 'svcGas');
        F.valve(b, [x0 - 0.7, (yH + yc + r * 0.4) / 2, 0], [0, 1, 0], 0.06, {});
      }
      // outlet duct towards the stack
      b.rod([x0 + L + 0.85, yc, 0], [xs, yc, 0], r * 0.7, 'steel');
    });
  }
  const rs = r * 0.62 * Math.sqrt(nv);
  const hs = clamp(D * 10 * (nv > 1 ? 1.25 : 1), 12, 36);
  if (nv > 1) {
    const zA = zOf(0), zB = zOf(nv - 1);
    b.rod([x0 + L * 0.12, yH, zA - r - 1.2], [x0 + L * 0.12, yH, zB], rw * 1.1, 'steel');
    b.sphere(x0 + L * 0.12, yH, zB, rw * 1.1, 'steel', { seg: 10 });
    b.port('in', [x0 + L * 0.12, yH, zA - r - 1.2], [0, 0, -1], { r: rw * 1.1, len: 0.5, index: 0, medium: 'gas' });
    b.rod([x0 - 0.7, yH, zA], [x0 - 0.7, yH, zB + r + 1.2], 0.08, 'svcGas');
    b.port('in', [x0 - 0.7, yH, zB + r + 1.2], [0, 0, 1], { r: 0.08, index: 2, medium: 'gas' });
    for (const z of [zA - r - 0.7, zB + r + 0.7]) { F.pipeSupport(b, x0 + L * 0.12, yH, z, rw * 1.1, 'z'); F.pipeSupport(b, x0 - 0.7, yH, z, 0.08, 'z'); }
    for (let k = 0; k < nv - 1; k++) { const z = (zOf(k) + zOf(k + 1)) / 2; F.pipeSupport(b, x0 + L * 0.12, yH, z, rw * 1.1, 'z'); }
    // outlet manifold across the chamber outlets
    b.rod([xs, yc, zA], [xs, yc, zB], r * 0.75, 'steel');
    for (const z of [zA, zB]) b.sphere(xs, yc, z, r * 0.75, 'steel', { seg: 12 });
  }
  const top = F.stack(b, xs, 0.2, 0, rs * 1.25, hs, { rTop: rs });
  b.port('out', [xs, top, 0], [0, 1, 0], { r: rs, index: 0, stub: false, medium: 'gas' });
  F.ladder(b, xs, rs * 1.25, 0.2, hs * 0.55, 0, { cage: true, extend: 0 });
  F.platformRing(b, xs, hs * 0.55, 0, rs * 1.1, rs * 1.1 + 0.9, -0.9, 0.9, {});
  b.restPorts('in', (k) => ({ pos: [x0 + L * (0.3 + 0.15 * k), yc, zOf(0) - r], dir: [0, 0, -1], r: 0.12 }));
  b.restPorts('out', (k) => ({ pos: [x0 + L * 0.6, yc + r, zOf(nv - 1) + k * 0.01], dir: [0, 1, 0], r: 0.12 }));
  b.info = { chambers: nv, chamberVolume: V, chamberDiameter: D, chamberLength: L, stackHeight: hs };
  b.note(nData === 1
    ? `The one combustion chamber of the simulation is drawn; it holds the simulated ${fmtVolume(V)}.`
    : `${nv < nData ? `${nv} of ${nData}` : `All ${nv}`} combustion chambers of the simulation are drawn, each holding the simulated ${fmtVolume(V)}.`);
  b.note('The chamber proportions, burners, blowers and the stack are typical; the simulation gives only the number and volume of the chambers.');
  b.labelAnchor = G.V(xs * 0.3, yH + 1.6, 0);
  b.internals((c) => {
    // flame at each burner
    for (let k = 0; k < nv; k++) c.lathe(x0 - 0.2, yc, zOf(k), [[0, 0], [r * 0.3, L * 0.08], [r * 0.5, L * 0.25], [r * 0.3, L * 0.42], [0, L * 0.55]], 'flame', { axis: 'x', layer: 'glass', alpha: 0.6 });
  });
}
