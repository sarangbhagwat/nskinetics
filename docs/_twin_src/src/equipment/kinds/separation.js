// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Separations without trays: molecular sieve (pressure-swing adsorption on
// zeolite 3A) and decanter (gravity liquid-liquid settler).
import * as THREE from 'three';
import * as F from '../fittings.js';
import * as G from '../primitives.js';
import { mixColor } from '../materials.js';
import { clamp } from '../design.js';

// ----------------------------------------------------------- molecular sieve
/**
 * Molecular-sieve dehydration unit: two zeolite beds in pressure-swing
 * service. Superheated wet vapour flows DOWN through the adsorbing bed
 * (water is retained in the 3 A pores, alcohol passes); meanwhile the other
 * bed is regenerated under vacuum by a slip of dry product flowing UP, and
 * that water-rich purge is condensed and recycled to distillation.
 *
 * Bed diameter from the design mass flow at ~0.3 m/s superficial vapour
 * velocity (vapour density ~2.4 kg/m3); bed height 2.2 D (4-9 m).
 * Ports: in 0 wet vapour; outs water-rich recycle / dry product (matched by
 * stream name, BioSTEAM order [water-rich, product] by default).
 */
export function molecular_sieve(b, d) {
  const flow = d.num('Flow rate', 'massflow', 10000, 'kg/hr');
  const area = flow / 2.4 / 3600 / 0.3;
  const Dcalc = Math.sqrt(4 * area / Math.PI);
  const D = clamp(Dcalc, 1.2, 6), r = D / 2;
  const H = clamp(2.2 * D, 4, 11);
  const sp = D + 2.2;                                  // bed pitch
  const xs = [-sp / 2, sp / 2];
  const hd = G.headDepth(r, 'ellip');
  const yb = 0.3 + 1.7 + hd;                            // bottom tangent line
  const yTop = yb + H + hd;
  F.pad(b, sp + D + 5.5, D + 7.0, 0.3, 0.6, -0.4);
  const outs = b.unit.outs ?? [];
  const iWater = /ethanol|product|dry|anhydr/i.test(String(outs[0])) && !/water/i.test(String(outs[0])) ? 1 : 0;
  const iProd = 1 - iWater;
  const rp = clamp(r * 0.11, 0.1, 0.24);
  const beds = [];
  xs.forEach((x, i) => {
    F.skirt(b, x, 0, r * 0.96, 0.3, yb);
    const v = b.vessel(x, yb, 0, { r, h: H, key: 'insulation', gap: 2.1 });
    beds.push(v);
    for (const u of [0.02, 0.98]) b.torus(x, yb + H * u, 0, r + 0.01, 0.035, 'steelDark');
    F.manway(b, [x + (i ? 1 : -1) * r, yb + H * 0.9, 0], [i ? 1 : -1, 0, 0], 0.28);
    // top nozzle with the two switching valves (feed in / regeneration out)
    b.rod([x, yTop - 0.05, 0], [x, yTop + 0.9, 0], rp, 'pipe');
    // bottom nozzle leaves through the skirt to the front
    b.pipe([[x, yb - hd + 0.05, 0], [x, 1.1, 0], [x, 1.1, r + 1.4]], rp, 'pipe', { bend: rp * 2.5 });
  });
  const yH = yTop + 0.9;
  // feed header (insulated: superheated vapour) across the bed tops, riser at the west
  const xW = xs[0] - r - 1.5;
  b.pipe([[xW - 0.6, 1.3, 1.0], [xW, 1.3, 1.0], [xW, yH, 1.0], [xs[1], yH, 1.0]], rp * 1.25, 'insulation', { bend: rp * 3 });
  b.port('in', [xW - 0.6, 1.3, 1.0], [-1, 0, 0], { r: rp * 1.25, index: 0 });
  // regeneration header on the other side, down to the vacuum condenser skid behind
  const zR = -1.0;
  b.pipe([[xs[0], yH, zR], [xs[1] + r + 1.3, yH, zR], [xs[1] + r + 1.3, 2.4, zR], [xs[1] + r + 1.3, 2.4, -r - 1.6]], rp * 0.9, 'svcWater', { bend: rp * 3 });
  xs.forEach((x) => {
    b.pipe([[x, yH, 0], [x, yH, 1.0]], rp, 'insulation');
    b.pipe([[x, yH, 0], [x, yH, zR]], rp * 0.9, 'svcWater');
    F.valve(b, [x, yH, 0.5], [0, 0, 1], rp, { actuator: true });
    F.valve(b, [x, yH, zR * 0.5], [0, 0, 1], rp * 0.9, { actuator: true, actuatorKey: 'yellow' });
  });
  // product header along the front, with the regeneration slip valves
  const zP = r + 1.4;
  b.pipe([[xs[0], 1.1, zP], [xs[1] + r + 2.6, 1.1, zP]], rp, 'svcProduct');
  xs.forEach((x) => F.valve(b, [x, 1.1, r + 0.7], [0, 0, 1], rp, { actuator: true }));
  b.port('out', [xs[1] + r + 2.6, 1.1, zP], [1, 0, 0], { r: rp, index: iProd });
  // regeneration condenser (shell and tube), receiver and liquid-ring vacuum pump
  const xc = xs[1] + r + 1.3, zc = -r - 2.3, rc = clamp(r * 0.3, 0.3, 0.6), Lc = clamp(D * 1.4, 3, 5.5);
  F.exchangerBody(b, xc - Lc + 0.6, 2.4, zc, rc, Lc, { headKey: 'svcWater' });
  F.saddles(b, [xc - Lc * 0.75 + 0.6, xc - Lc * 0.25 + 0.6], 2.4, zc, rc, { pier: 1.2 });
  b.rod([xc, 2.4, -r - 1.6], [xc, 2.4, zc + rc * 0.8], rp * 0.9, 'svcWater');
  const xr = xc - Lc * 0.5 + 0.6;
  b.at({ x: xr, y: 0.3, z: zc }, () => {
    b.rod([-0.9, 0.75, 0], [0.9, 0.75, 0], 0.42, 'steel');                         // regeneration receiver
    for (const sx of [-1, 1]) { b.sphere(sx * 0.9, 0.75, 0, 0.42, 'steel'); b.box(sx * 0.6, 0, 0, 0.12, 0.4, 0.6, 'steelDark'); }
    b.rod([0, 1.1, 0], [0, 2.1 - rc, 0], 0.08, 'pipe');
  });
  b.at({ x: xr + 2.4, y: 0.3, z: zc - 0.1 }, () => {
    const ps = F.pumpSet(b, 1.5, { plinth: 0.12 });
    b.pipe([[-1.5, 0.75, 0.1], [ps.suction.x - 0.05, ps.suction.y, 0.1], [ps.suction.x - 0.05, ps.suction.y, 0], ps.suction], ps.rs, 'pipe', { bend: 0.12 });
    b.pipe([ps.discharge, [ps.discharge.x, 1.6, ps.discharge.z], [1.9, 1.6, ps.discharge.z]], ps.rd, 'svcWater', { bend: 0.15 });
    b.port('out', [1.9, 1.6, ps.discharge.z], [1, 0, 0], { r: Math.max(0.08, ps.rd), index: iWater });
  });
  // access: one platform across both bed heads, caged ladder up the west bed
  const yP = yb + H + 0.25;
  F.platformRect(b, xs[0] - 0.9, r * 0.25 + 1.3, xs[1] + 0.9, r * 0.25 + 2.5, yP + 0.0, { rails: 'sew' });
  for (const x of xs) b.box(x, yb + H * 0.6, r * 0.25 + 1.9, 0.15, yP - yb - H * 0.6 - 0.06, 0.15, 'steelDark');
  for (const x of xs) b.rod([x, yb + H * 0.6 + 0.07, r * 0.8], [x, yb + H * 0.6 + 0.07, r * 0.25 + 1.9], 0.07, 'steelDark', { seg: 4 });
  F.ladder(b, xs[0] - 0.9 - 0.25, r * 0.25 + 1.9, 0.3, yP, -Math.PI / 2, {});
  b.restPorts('in', (k) => ({ pos: [xW, 0.9 + k * 0.4, -0.5], dir: [-1, 0, 0], r: 0.08 }));
  b.restPorts('out', (k) => ({ pos: [xs[1] + r + 2.6, 0.7 + k * 0.4, 0], dir: [1, 0, 0], r: 0.08 }));
  b.info = { feed_kg_h: flow, beds: 2, bedDiameter: D, bedHeight: H, adsorbent: 'zeolite 3A' };
  b.note('Two beds are drawn, as in a real unit: in the cutaway the left bed is drying the vapour (the wet zone moves down) while the right bed is being regenerated under vacuum.');
  b.note(`The simulation gives only the vapour flow (${flow < 10 ? flow.toFixed(1) : Math.round(flow)} kg/h). The bed diameter is worked out from it for a typical vapour speed of 0.3 m/s; the bed height and the rest are typical proportions.`);
  if (D > Dcalc + 1e-6) b.note(`Almost nothing flows through this unit in this scenario, so the beds are drawn at a minimum of ${D.toFixed(1)} m across instead of the ${Dcalc < 0.1 ? 'few centimetres' : `${Dcalc.toFixed(2)} m`} the flow would need.`);
  else if (D < Dcalc - 1e-6) b.note(`The beds are drawn ${D.toFixed(1)} m across; the flow would need ${Dcalc.toFixed(1)} m.`);
  b.labelAnchor = G.V(0, yH + 1.6, 0);

  b.internals((c) => {
    xs.forEach((x, i) => {
      const rr = r * 0.975, y0 = yb + 0.05, hb = H - 0.5;
      c.cyl(x, y0 - 0.06, 0, rr, 0.06, 'steelDark');                               // support grid
      c.cyl(x, y0, 0, rr, 0.22, 'concrete');                                       // inert ceramic balls
      // zeolite bed: bed 0 is on-stream (water-loaded from the top down to the mass-transfer zone),
      // bed 1 is being regenerated (nearly dry, a thin wet heel left at the top where the purge leaves)
      const wet = i === 0 ? 0.55 : 0.12, mtz = 0.12;
      const yDry = y0 + 0.22, hDry = hb * (1 - wet - mtz);
      c.cyl(x, yDry, 0, rr, hDry, 'zeolite');
      c.cyl(x, yDry + hDry, 0, rr, hb * mtz, 'zeolite', { shade: 0.82 });
      c.cyl(x, yDry + hDry + hb * mtz, 0, rr, hb * wet, 'zeolite', { shade: 0.62 });
      c.cyl(x, yDry + hDry + hb * mtz, 0, rr * 1.004, hb * wet, 'water', { layer: 'glass', alpha: 0.4, open: true });
      c.cyl(x, y0 + 0.22 + hb, 0, rr, 0.16, 'concrete');                           // hold-down layer
      // flow arrows: down through the adsorbing bed, up through the regenerating bed
      const ya = yb + H * 0.5, dirn = i === 0 ? -1 : 1;
      c.cyl(x, ya - 0.5, r + 0.35, 0.05, 1.0, i === 0 ? 'accent' : 'svcWater', { seg: 6 });
      c.cyl(x, dirn > 0 ? ya + 0.5 : ya - 0.5 - 0.3, r + 0.35, dirn > 0 ? 0.14 : 0.001, 0.3, i === 0 ? 'accent' : 'svcWater', { rTop: dirn > 0 ? 0.001 : 0.14, seg: 8 });
    });
  });
}

// ------------------------------------------------------------------ decanter
/**
 * Liquid-liquid settler (decanter): a horizontal drum in which the
 * isobutanol-rich organic phase floats on the aqueous phase. Feed enters
 * through a diffuser, a plate-pack coalescer grows the droplets, the heavy
 * aqueous phase leaves from the bottom ahead of the weir and the light
 * organic phase overflows the weir.
 *
 * Design "Length"/"Diameter" (ft) are used directly; a drum shorter than
 * 3 m is enlarged uniformly so it stays readable in the plant (noted).
 * Ports: in 0 feed (west head); out 0 organic, out 1 aqueous.
 */
export function decanter(b, d) {
  const trueL = d.num('Length', 'length', 2.4), trueD = d.num('Diameter', 'length', 0.6);
  const k = Math.max(1, 3.0 / trueL);
  const L = trueL * k, D = trueD * k, r = D / 2;
  const hd = G.headDepth(r, 'ellip');
  const yc = 1.25 + r;
  const x0 = -L / 2;
  F.pad(b, L + 2.4, D + 2.2, 0.2, 0.2, 0);
  b.vessel(x0, yc, 0, { axis: 'x', r, h: L, key: 'steel', gap: 2.2 });
  F.saddles(b, [x0 + L * 0.2, x0 + L * 0.8], yc, 0, r, { pier: 0.2 + 0.25 });
  const rp = clamp(r * 0.2, 0.05, 0.12);
  // feed nozzle on the west head
  b.port('in', [x0 - hd, yc, 0], [-1, 0, 0], { r: rp, len: 0.35, index: 0 });
  // aqueous (heavy) outlet: bottom nozzle ahead of the weir, interface control valve
  const xw = x0 + L * 0.78;
  const xa = x0 + L * 0.62;
  b.pipe([[xa, yc - r + 0.03, 0], [xa, 0.6, 0], [xa, 0.6, -r - 0.5], [L / 2 + hd + 0.7, 0.6, -r - 0.5]], rp, 'svcWater', { bend: rp * 2.5 });
  F.valve(b, [x0 + L * 0.9, 0.6, -r - 0.5], [1, 0, 0], rp, { actuator: true });
  b.port('out', [L / 2 + hd + 0.7, 0.6, -r - 0.5], [1, 0, 0], { r: rp, index: 1 });
  // organic (light) outlet: bottom nozzle behind the weir
  const xo = x0 + L * 0.9;
  b.pipe([[xo, yc - r + 0.03, 0], [xo, 0.85, 0], [xo, 0.85, r + 0.5], [L / 2 + hd + 0.7, 0.85, r + 0.5]], rp, 'svcSolvent', { bend: rp * 2.5 });
  b.port('out', [L / 2 + hd + 0.7, 0.85, r + 0.5], [1, 0, 0], { r: rp, index: 0 });
  // vent / relief nozzle and interface level bridle with a sight glass
  b.nozzle([x0 + L * 0.5, yc + r - 0.02, 0], [0, 1, 0], rp * 0.8, 0.3);
  b.cyl(x0 + L * 0.5, yc + r + 0.3, 0, rp * 1.3, rp * 4, 'red', { seg: 8 });
  const zb = r + 0.22, xg = x0 + L * 0.5;
  b.cyl(xg, yc - r * 0.75, zb, 0.04, r * 1.5, 'dark', { seg: 6 });
  for (const y of [yc - r * 0.7, yc + r * 0.7]) b.rod([xg, y, Math.sqrt(Math.max(0, r * r - (y - yc) ** 2)) - 0.02], [xg, y, zb], 0.025, 'pipe', { seg: 5 });
  F.manway(b, [x0 + L * 0.3, yc + r - 0.03, 0], [0, 1, 0], Math.min(0.28, r * 0.6));
  b.restPorts('in', (i) => ({ pos: [x0 + L * (0.12 + 0.08 * i), yc + r - 0.02, 0], dir: [0, 1, 0], r: rp * 0.8 }));
  b.restPorts('out', (i) => ({ pos: [x0 + L * (0.7 - 0.1 * i), yc + r - 0.02, 0], dir: [0, 1, 0], r: rp * 0.8 }));
  b.info = { length: trueL, diameter: trueD, drawnScale: k, organic_w_isobutanol: d.extra.organic_w_Isobutanol, aqueous_w_isobutanol: d.extra.aqueous_w_Isobutanol };
  if (k > 1.001) b.note(`Drawn ${k.toFixed(1)} times larger than its simulated size (${trueL.toFixed(2)} m long, ${trueD.toFixed(2)} m across) so that it can be seen.`);
  else b.note('The drum is drawn at its simulated length and diameter.');
  b.note('The nozzles, weir and coalescer plates inside are typical; the simulation gives only the drum size and the two liquid compositions.');
  b.labelAnchor = G.V(0, yc + r + 1.5, 0);

  b.internals((c) => {
    const ri = r * 0.97;
    const yi = -r * 0.2, ys = r * 0.55;                                            // interface, organic surface
    const xm = x0 + L * 0.78 / 2, Lm = L * 0.78;
    // phase colours from the two simulated compositions (mass fraction of isobutanol, the rest water)
    const wOrg = clamp(Number(d.extra.organic_w_Isobutanol ?? 0.875), 0, 1), wAq = clamp(Number(d.extra.aqueous_w_Isobutanol ?? 0.1), 0, 1);
    const organic = mixColor('isobutanol', 'water', wOrg, c.theme).hex, aqueous = mixColor('isobutanol', 'water', wAq, c.theme).hex;
    c.add(G.segmentSlab(ri, -ri, yi, Lm).translate(xm, yc, 0), aqueous, { layer: 'glass', alpha: 0.6 });
    c.add(G.segmentSlab(ri, yi, ys, Lm).translate(xm, yc, 0), organic, { layer: 'glass', alpha: 0.6 });
    // organic compartment behind the weir
    c.add(G.segmentSlab(ri, -ri, r * 0.05, L * 0.22 - 0.02).translate(xw + L * 0.11, yc, 0), organic, { layer: 'glass', alpha: 0.6 });
    // overflow weir
    c.add(G.segmentSlab(ri, -ri, ys - 0.02, 0.03, 12).translate(xw, yc, 0), 'stainless');
    // inlet diffuser (slotted pipe) and calming baffle
    c.rod([x0 - hd + 0.02, yc, 0], [x0 + L * 0.1, yc, 0], rp, 'steelDark');
    c.add(G.segmentSlab(ri, -r * 0.55, r * 0.75, 0.025, 8).translate(x0 + L * 0.16, yc, 0), 'steelDark');
    // dispersion band: the unsettled emulsion wedge that thins out towards the weir
    c.add(G.segmentSlab(ri * 0.99, yi - r * 0.16, yi + r * 0.16, L * 0.14).translate(x0 + L * 0.24, yc, 0), 'broth', { layer: 'glass', alpha: 0.55 });
    // plate-pack coalescer: inclined parallel plates
    const np = c.hi ? 9 : 5, xp = x0 + L * 0.42, Lp = L * 0.16;
    for (let i = 0; i < np; i++) {
      const y = -r * 0.7 + (i / (np - 1)) * r * 1.25;
      const hw = Math.sqrt(Math.max(0.01, ri * ri - y * y)) * 0.92;
      c.at({ x: xp, y: yc + y, z: 0, rz: 0.22 }, () => c.box(0, 0, 0, Lp, 0.012, hw * 2, 'accent'));
    }
    // droplets rising / settling ahead of the pack
    const drop = G.sphere(1, 6);
    const mats = [], cols = [];
    const m = new THREE.Matrix4();
    for (let i = 0; i < (c.hi ? 60 : 24); i++) {
      const u = (i * 0.618) % 1, w = (i * 0.377) % 1, q = (i * 0.859) % 1;
      const y = -r * 0.75 + w * r * 1.2, z = (q - 0.5) * r * 1.1, sz = 0.012 + 0.02 * ((i * 0.23) % 1) * k;
      mats.push(m.clone().makeScale(sz, sz, sz).setPosition(x0 + L * (0.19 + 0.2 * u), yc + y, z));
      cols.push(y > yi ? [0.55, 0.75, 1] : [1, 0.75, 0.3]);
    }
    c.instanced(drop, 0xffffff, mats, { colors: cols });
  });
}
