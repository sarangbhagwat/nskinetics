// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Utility packages: boiler + turbogenerator island, clean-in-place skid and
// plant/instrument air package.
import * as THREE from 'three';
import * as F from '../fittings.js';
import * as G from '../primitives.js';
import { scaled } from '../design.js';

const TAU = Math.PI * 2;

// ------------------------------------------------------ boiler turbogenerator
/**
 * Boiler and turbogenerator island. A solid-fuel/gas boiler (furnace with
 * water walls, steam drum, convective back pass) raises steam; the flue gas
 * is cleaned in a baghouse (with lime injection for acid gases) and leaves
 * through the stack; the steam expands through a turbine that drives the
 * generator in the turbine hall.
 *
 * Scaled from the design steam "Flow rate" (kg/h); the turbine-generator
 * from "Work" (kW).
 * Ports: ins solids, biogas, makeup water, natural gas, lime, boiler
 * chemicals, air; outs emissions (stack), blowdown, ash.
 */
export function boiler_turbogenerator(b, d) {
  const steam = d.num('Flow rate', 'massflow', 100000, 'kg/hr');
  const workKW = d.num('Work', 'power', 10000, 'kW');
  const s = scaled(1, steam, 100000, 1 / 3, 0.7, 2.2);
  const st = scaled(1, workKW, 10000, 0.3, 0.7, 2.0);            // turbine set scale
  const S = (v) => v * s;
  // The boiler island (furnace, back pass, baghouse, fans, stack) grows with the steam rate; the turbine
  // hall and the transformer grow with the generator, which is far smaller than the boiler in the
  // steam-hungry scenarios (20 MW on a 430 t/h boiler): they are sized on `st`, not on `s`.
  const E = (v) => v * st;
  const tw = E(17), td = E(9), th = E(9), tx = S(1), tz = S(10.5) + td / 2;
  const zPad0 = S(-10.5), zPad1 = tz + td / 2 + 1.0;
  F.pad(b, S(36), zPad1 - zPad0, 0.25, S(8.5), (zPad0 + zPad1) / 2);
  const fx0 = S(-4.5), fx1 = S(6), fz0 = S(-4.5), fz1 = S(8.5);
  const levels = [S(6), S(12), S(18), S(24)];
  F.frame(b, fx0, fz0, fx1, fz1, levels, { nx: 2, nz: 3, col: 0.3 });
  // access: stair tower on the north-east corner, perimeter walkway at two levels
  if (b.hi) {
    for (const y of [levels[1], levels[3]]) {
      F.handrail(b, [[fx0, fz0], [fx1, fz0], [fx1, fz1], [fx0, fz1], [fx0, fz0]], y);
      b.box((fx0 + fx1) / 2, y + 0.005, fz0 + 0.5, fx1 - fx0, 0.04, 1.0, 'galvanized');     // grating laid on the beams
      b.box((fx0 + fx1) / 2, y + 0.005, fz1 - 0.5, fx1 - fx0, 0.04, 1.0, 'galvanized');
    }
  }
  let yPrev = 0.25;
  levels.forEach((y, i) => {
    const xa = fx1 + 0.6 + (i % 2 ? S(5) : 0), xb = fx1 + 0.6 + (i % 2 ? 0 : S(5));
    F.stairs(b, [xa, yPrev, fz0 + 0.6], [xb, y, fz0 + 0.6], 0.9);
    yPrev = y;
  });
  // ---- furnace casing (sectioned as a ghost in the cutaway) with ash hopper
  const ghost = { layer: 'shell', ghost: 0.16 };
  const fw = S(6), fd = S(7), fxc = S(-0.5), fy0 = S(5), fy1 = S(21);
  b.box(fxc, fy0, 0, fw, fy1 - fy0, fd, 'insulation', ghost);
  b.add(G.frustum(fw, fd, S(1.0), S(1.0), fy0 - S(2.2)).rotateX(Math.PI).translate(fxc, fy0, 0), 'insulation', ghost);
  if (b.hi) for (let k = 1; k < 6; k++) b.box(fxc, fy0 + (k / 6) * (fy1 - fy0), 0, fw + 0.16, 0.2, fd + 0.16, 'steelDark', { layer: 'shell' });   // buckstays
  // steam drum on top, with risers and external downcomers
  const yDrum = S(22.4), rDrum = S(0.8);
  b.rod([fxc, yDrum, -fd / 2 - S(0.2)], [fxc, yDrum, fd / 2 + S(0.2)], rDrum, 'insulation');
  for (const sz of [-1, 1]) b.sphere(fxc, yDrum, sz * (fd / 2 + S(0.2)), rDrum, 'insulation');
  for (const sz of [-0.3, 0.3]) b.box(fxc, fy1, sz * fd, S(1.2), yDrum - rDrum * 0.8 - fy1, 0.2, 'steelDark');
  if (b.hi) for (let k = 0; k < 5; k++) b.rod([fxc - S(1.5), fy1 - 0.05, (k - 2) * fd * 0.2], [fxc - rDrum * 0.6, yDrum - rDrum * 0.6, (k - 2) * fd * 0.2], S(0.09), 'steelDark', { seg: 6 });
  for (const sz of [-1, 1]) b.pipe([[fxc + rDrum * 0.5, yDrum - rDrum * 0.7, sz * (fd / 2 + S(0.1))], [fxc + rDrum * 0.5, fy1 + S(0.3), sz * (fd / 2 + S(0.3))], [fxc + rDrum * 0.5, fy0 + S(0.5), sz * (fd / 2 + S(0.3))], [fxc + rDrum * 0.5, fy0 + S(0.5), sz * (fd / 2 - 0.05)]], S(0.22), 'insulation', { bend: S(0.5) });
  b.cyl(fxc, yDrum + rDrum - 0.02, S(1.5), S(0.12), S(1.2), 'red', { seg: 8 });                                          // drum safety valve
  // ---- convective back pass (superheater / economiser / air heater) and gas crossover
  const bx = S(4.2), bw = S(2.6), bd = S(6), by0 = S(8), by1 = S(20);
  b.box(bx, by0, 0, bw, by1 - by0, bd, 'insulation', ghost);
  b.box((fxc + fw / 2 + bx - bw / 2) / 2, S(17), 0, bx - bw / 2 - fxc - fw / 2 + 0.1, S(2.8), bd * 0.9, 'insulation', ghost);
  b.add(G.frustum(bw, bd, S(0.8), S(0.8), by0 - S(5.6)).rotateX(Math.PI).translate(bx, by0, 0), 'insulation', ghost);
  // ---- fuel feed: inclined conveyor gallery to the metering bin on the front (west) wall
  const xFront = fxc - fw / 2;
  // (a cleated belt: on a taller boiler it climbs more steeply, up to about 45 degrees, instead of reaching further out)
  const pTop = [xFront - S(0.9), S(10.6), 0];
  const pIn = [pTop[0] - 14.6 * (s > 1 ? Math.sqrt(s) : s), 1.3, 0];
  F.duct(b, pIn, pTop, S(1.3), S(1.0), 'galvanized');
  for (const u of [0.2, 0.5, 0.78]) {
    const x = pIn[0] + (pTop[0] - pIn[0]) * u, y = pIn[1] + (pTop[1] - pIn[1]) * u;
    for (const sz of [-1, 1]) b.rod([x, 0.25, sz * S(1.4)], [x, y - S(0.5), sz * S(0.5)], 0.09, 'steelDark', { seg: 6 });
  }
  b.box(pIn[0], 0.25, 0, S(1.8), 1.6, S(1.8), 'galvanized');                                                              // tail (loading) hopper
  b.port('in', [pIn[0] - S(0.9), 1.2, 0], [-1, 0, 0], { stub: false, r: 0.4, index: 0 });
  b.add(G.frustum(S(2.0), S(3.0), S(0.9), S(1.6), S(2.6)).rotateX(Math.PI).translate(xFront - S(1.0), S(10.4), 0), 'steel');   // metering bin
  F.duct(b, [xFront - S(1.0), S(7.8), 0], [xFront + 0.1, S(6.9), 0], S(1.4), S(0.7), 'steel');                               // feeder chute / spreader
  // ---- gas burners (biogas, natural gas) low on the front wall
  [[1, -1.9], [3, 1.9]].forEach(([index, z]) => {
    const zz = S(z), yb = S(6.2);
    b.rod([xFront - S(0.9), yb, zz], [xFront + 0.05, yb, zz], S(0.5), 'steelDark');
    b.rod([xFront - S(1.1), yb, zz], [xFront - S(0.9), yb, zz], S(0.6), 'steel');
    b.pipe([[xFront - S(0.5), yb - S(0.5), zz], [xFront - S(0.5), 0.9, zz], [fx0 - S(2.0), 0.9, zz]], S(0.1), 'svcGas', { bend: S(0.3) });
    F.valve(b, [fx0 - S(1.0), 0.9, zz], [1, 0, 0], S(0.1), { actuator: true });
    b.port('in', [fx0 - S(2.0), 0.9, zz], [-1, 0, 0], { r: S(0.1), index });
  });
  // ---- combustion air: forced-draught fan on the north side, duct to the windbox
  const zf = fz0 - S(2.4);
  b.box(fxc, 0.25, zf, S(2.0), 0.25, S(2.4), 'concrete');
  b.rod([fxc - S(0.35), S(1.6), zf], [fxc + S(0.35), S(1.6), zf], S(1.0), 'galvanized');                                  // fan casing
  b.along([fxc + S(0.4), S(1.6), zf], [1, 0, 0], () => F.motor(b, S(0.4), S(1.4), {}));
  b.box(fxc - S(1.0), 0.5, zf, S(1.2), S(2.2), S(1.6), 'galvanized');                                                     // inlet silencer
  b.port('in', [fxc - S(1.0), S(1.6), zf - S(0.8)], [0, 0, -1], { stub: false, r: 0.5, index: 6 });
  F.duct(b, [fxc, S(2.5), zf], [fxc, S(4.0), zf + S(1.4)], S(1.2), S(0.8), 'galvanized');
  F.duct(b, [fxc, S(4.0), zf + S(1.3)], [fxc, S(4.0), -fd * 0.33], S(1.2), S(0.8), 'galvanized');
  // ---- deaerator on the south bay with boiler feed pumps beneath; makeup water and chemicals come in here
  const zd = S(6.6), yd = levels[1] + S(1.3), rd = S(1.1), Ld = S(6.5);
  b.rod([fxc - Ld / 2, yd, zd], [fxc + Ld / 2, yd, zd], rd, 'insulation');
  for (const sx of [-1, 1]) { b.sphere(fxc + sx * Ld / 2, yd, zd, rd, 'insulation'); b.box(fxc + sx * Ld * 0.3, levels[1], zd, 0.3, yd - rd * 0.8 - levels[1], rd * 1.5, 'steelDark'); }
  b.cyl(fxc, yd + rd * 0.8, zd, rd * 0.7, rd * 1.6, 'insulation'); b.sphere(fxc, yd + rd * 2.4, zd, rd * 0.7, 'insulation');   // deaerating dome
  b.pipe([[fxc - Ld * 0.3, yd - rd + 0.05, zd], [fxc - Ld * 0.3, 1.0, zd], [fx0 - S(2.0), 1.0, zd]], S(0.13), 'svcWater', { bend: S(0.4) });
  b.port('in', [fx0 - S(2.0), 1.0, zd], [-1, 0, 0], { r: S(0.13), index: 2 });
  for (const k of [0, 1]) b.at({ x: fxc + S(1.5), y: 0.25, z: zd - S(0.9) + k * S(1.8), ry: 0 }, () => {
    const ps = F.pumpSet(b, S(2.2), { plinth: 0.15 });
    b.pipe([[ps.suction.x - 0.05, S(11.5), 0], [ps.suction.x - 0.05, ps.suction.y, 0], ps.suction], ps.rs, 'svcWater', { bend: 0.2 });
    b.pipe([ps.discharge, [ps.discharge.x, S(3.2), ps.discharge.z], [ps.discharge.x, S(3.2), -S(3.0) - k * S(1.8)]], ps.rd, 'svcWater', { bend: 0.2 });
  });
  // amine / phosphate dosing skid
  b.box(fx0 + S(1.2), 0.25, zd + S(0.9), S(1.6), 0.15, S(1.4), 'steelDark');
  b.cyl(fx0 + S(1.2), 0.4, zd + S(0.9), S(0.5), S(1.3), 'wall'); b.cyl(fx0 + S(1.2), 0.4 + S(0.6), zd + S(0.9), S(0.51), S(0.2), 'svcChem', { open: true });
  b.port('in', [fx0 + S(0.7), 0.4 + S(1.0), zd + S(0.9)], [-1, 0, 0], { r: 0.06, len: S(2.5), index: 5 });
  // ---- blowdown flash tank
  const xb = fx1 - S(1.6), zb2 = zd;
  F.legs(b, xb, zb2, S(0.5), 3, 0.25, 0.9, 0.05);
  const bv = b.vessel(xb, 0.9 + S(0.25), zb2, { r: S(0.6), h: S(1.8), key: 'insulation' });
  b.rod([xb, bv.yTop - 0.03, zb2], [xb, bv.yTop + S(3), zb2], S(0.12), 'svcSteam');
  b.pipe([[xb, 0.9, zb2], [xb, 0.6, zb2], [fx1 + S(1.6), 0.6, zb2]], S(0.09), 'pipe', { bend: 0.2 });
  b.port('out', [fx1 + S(1.6), 0.6, zb2], [1, 0, 0], { r: S(0.09), index: 1 });
  // ---- flue gas: back pass -> baghouse -> induced-draught fan -> stack
  const hx0 = S(10), hw = S(6), hd2 = S(6), hy0 = S(6.2), hy1 = S(12);
  const hxc = hx0 + hw / 2;
  F.duct(b, [bx + bw / 2 - 0.05, S(8.4), 0], [hx0 + 0.05, S(8.4), 0], S(2.2), S(1.6), 'galvanized');
  F.frame(b, hx0 + 0.3, -hd2 / 2 + 0.3, hx0 + hw - 0.3, hd2 / 2 - 0.3, [hy0], { nx: 2, nz: 1, col: 0.22 });
  b.box(hxc, hy0, 0, hw, hy1 - hy0, hd2, 'galvanized', { layer: 'shell', ghost: 0.18 });
  b.box(hxc, hy1, 0, hw * 0.9, S(1.3), hd2 * 0.8, 'galvanized', { layer: 'shell', ghost: 0.18, shade: 0.9 });                 // clean-air plenum (pulse-jet headers)
  for (let k = 0; k < 3; k++) {
    const x = hx0 + hw * (k + 0.5) / 3;
    b.add(G.frustum(hw / 3, hd2, S(0.5), S(0.5), hy0 - S(3.4)).rotateX(Math.PI).translate(x, hy0, 0), 'galvanized');
    b.rod([x, S(3.4), 0], [x, S(2.3), 0], S(0.18), 'steelDark');                                                             // rotary valve + chute
    b.box(x, S(2.9), 0, S(0.5), S(0.3), S(0.5), 'steelDark');
  }
  F.handrail(b, [[hx0, -hd2 / 2], [hx0 + hw, -hd2 / 2], [hx0 + hw, hd2 / 2], [hx0, hd2 / 2], [hx0, -hd2 / 2]], hy1);
  F.ladder(b, hx0 + hw * 0.8, hd2 / 2 + 0.02, 0.25, hy1, 0, {});
  // lime (sorbent) silo with injection line into the duct ahead of the baghouse
  const lx = S(8.2), lz = S(-6.8), lr = S(1.3);
  F.legs(b, lx, lz, lr * 0.9, 4, 0.25, S(4.2), 0.1);
  const lv = b.vessel(lx, S(4.2) + lr * 1.1, lz, { r: lr, h: S(4.5), key: 'steel', top: { kind: 'cone', depth: lr * 0.25, r: 0.1 }, bottom: { kind: 'cone', depth: lr * 1.1, r: S(0.15) } });
  b.cyl(lx, S(4.2) + lr * 1.1 + S(2.2), lz, lr + 0.012, S(0.4), 'svcChem', { open: true });
  b.pipe([[lx, S(4.25), lz], [lx, S(3.2), lz], [lx, S(3.2), -S(1.4)], [lx, S(7.7), -S(1.4)]], S(0.08), 'pipe', { bend: S(0.3) });
  b.pipe([[lx, 1.1, lz - lr - 0.25], [lx, lv.yTop + 0.3, lz - lr - 0.25], [lx, lv.yTop + 0.3, lz - 0.2]], S(0.08), 'pipe', { bend: S(0.3) });   // pneumatic fill line
  b.port('in', [lx, 1.1, lz - lr - 0.25], [0, 0, -1], { r: S(0.08), len: 0.5, index: 4 });
  // ash drag conveyor under the hoppers to a skip
  const yAsh = S(1.7);
  b.box((fxc + hx0 + hw * 5 / 6) / 2, yAsh, 0, hx0 + hw * 5 / 6 - fxc + S(0.8), S(0.5), S(0.7), 'steelDark');
  b.rod([fxc, S(2.2) + 0.02, 0], [fxc, yAsh + S(0.5), 0], S(0.3), 'steelDark');
  b.rod([bx, S(5.6), 0], [bx, yAsh + S(0.5), 0], S(0.25), 'steelDark');
  const ax = hx0 + hw * 5 / 6 + S(1.6);
  b.box(ax, 0.25, 0, S(2.2), S(1.3), S(4.6), 'steelDark');
  b.box(ax, 0.25 + S(1.3) - 0.04, 0, S(2.0), 0.05, S(4.4), 'concrete');                                                        // ash
  b.port('out', [ax, 0.25 + S(0.7), -S(2.3)], [0, 0, -1], { stub: false, r: 0.3, index: 2 });
  // induced-draught fan and stack
  const ix = S(19.5), sx = S(25);
  F.duct(b, [hx0 + hw - 0.05, hy1 + S(0.65), 0], [ix, hy1 + S(0.65), 0], S(1.8), S(1.2), 'galvanized');
  F.duct(b, [ix, hy1 + S(1.25), 0], [ix, S(3.0), 0], S(1.8), S(1.2), 'galvanized');
  b.rod([ix, S(1.9), -S(0.5)], [ix, S(1.9), S(0.5)], S(1.5), 'galvanized');
  b.box(ix, 0.25, 0, S(3.2), 0.3, S(2.6), 'concrete');
  b.along([ix, S(1.9), S(0.55)], [0, 0, 1], () => F.motor(b, S(0.5), S(1.8), {}));
  F.duct(b, [ix + S(1.0), S(2.6), 0], [sx, S(2.6), 0], S(1.3), S(1.3), 'galvanized');
  const hStack = S(40);
  const yStack = F.stack(b, sx, 0.25, 0, S(1.35), hStack, { rTop: S(1.0) });
  if (b.hi) { F.platformRing(b, sx, 0.25 + hStack * 0.6, 0, S(1.35) * 0.9, S(1.35) * 0.9 + 1.0, -1.2, 1.2, {}); F.ladder(b, sx, S(1.2), 0.25, 0.25 + hStack * 0.6, 0, { cage: true }); }
  b.port('out', [sx, yStack, 0], [0, 1, 0], { stub: false, r: S(1.0), index: 0 });
  // ---- turbine hall with the steam turbine-generator set
  F.building(b, tx, tz, tw, td, th, { roof: 'gable', layer: 'shell', ghost: 0.16, doors: [{ side: 'w', w: E(3.5), h: E(4.5) }, { side: 's', w: 1.2, h: 2.4, off: E(4) }] });
  const ty = 0.15 + 2.6 * st + 1.25 * st;                                                                                   // shaft axis above the pedestal table
  b.box(tx, 0.15, tz, 11.5 * st, 2.6 * st, 3.2 * st, 'concrete');                                                             // pedestal (condenser sits within)
  b.box(tx - 2.6 * st, 0.15, tz + 2.6 * st, 3.0 * st, 2.2 * st, 2.0 * st, 'steel');                                           // surface condenser
  // turbine casing (sectioned): inlet end small, exhaust end large
  const cx0 = tx - 5.0 * st, cl = 4.6 * st;
  const sh = b.shell(cx0, ty, tz, { axis: 'x', gap: 2.2 });
  sh.lathe([[0, 0], [0.55 * st, 0], [0.7 * st, 0.15 * st], [0.95 * st, cl * 0.25], [1.05 * st, cl * 0.5], [1.45 * st, cl * 0.72], [1.45 * st, cl * 0.96], [0.5 * st, cl], [0, cl]], 'insulation');
  b.box(cx0 + cl * 0.5, ty - 1.25 * st, tz, cl * 0.9, 0.5 * st, 1.6 * st, 'steelDark');
  b.box(cx0 + cl * 0.84, 0.15 + 2.6 * st - 0.01, tz, cl * 0.25, ty - 0.15 - 2.6 * st, 2.0 * st, 'steel', { shade: 0.9 });          // exhaust hood to condenser
  // reduction gear and generator with exciter
  const gx0 = cx0 + cl + 0.5 * st;
  b.box(gx0 + 0.6 * st, 0.15 + 2.6 * st, tz, 1.3 * st, 1.9 * st, 1.7 * st, 'gear');
  b.rod([gx0 + 1.5 * st, ty, tz], [gx0 + 5.0 * st, ty, tz], 1.05 * st, 'motor');
  b.box(gx0 + 3.25 * st, 0.15 + 2.6 * st, tz, 3.2 * st, ty - 0.15 - 2.6 * st, 1.9 * st, 'motor', { shade: 0.85 });
  b.box(gx0 + 3.25 * st, ty + 0.9 * st, tz, 2.2 * st, 0.6 * st, 1.4 * st, 'motor', { shade: 0.9 });                           // air cooler housing
  b.rod([gx0 + 5.0 * st, ty, tz], [gx0 + 5.7 * st, ty, tz], 0.5 * st, 'accent');                                              // exciter
  // main steam line from the superheater outlet to the turbine stop valve
  b.pipe([[bx, by1 - S(1.5), bd / 2 - 0.05], [bx, by1 - S(1.5), S(9.3)], [bx, ty + 2.2 * st, S(9.3)], [cx0 + 0.5 * st, ty + 2.2 * st, tz], [cx0 + 0.5 * st, ty + 0.6 * st, tz]], S(0.28), 'svcSteam', { bend: S(0.9) });
  // generator step-up transformer outside the hall, with bus duct
  const trx = tx + tw / 2 + E(3.2), trz = tz;
  b.box(trx, 0.25, trz, E(3.6), 0.2, E(3.0), 'concrete');
  b.box(trx, 0.45, trz, E(2.2), E(2.2), E(1.5), 'galvanized');
  for (const sz of [-1, 1]) for (let k = 0; k < (b.hi ? 6 : 3); k++) b.box(trx - E(0.9) + k * E(1.8) / (b.hi ? 5 : 2), 0.7, trz + sz * E(1.0), 0.06, E(1.7), E(0.45), 'steelDark');
  for (let k = 0; k < 3; k++) { b.cyl(trx + E(-0.6 + 0.6 * k), 0.45 + E(2.2), trz, E(0.09), E(0.8), 'brick', { seg: 8 }); b.cyl(trx + E(-0.6 + 0.6 * k), 0.45 + E(3.0), trz, E(0.05), E(0.15), 'steel', { seg: 6 }); }
  b.cyl(trx + E(0.9), 0.45 + E(2.2), trz + E(0.4), E(0.25), E(0.5), 'galvanized', { seg: 10 });
  F.duct(b, [tx + tw / 2 - 0.05, E(2.4), trz], [trx - E(1.1), E(2.4), trz], E(0.6), E(0.4), 'steel');
  b.restPorts('in', (k) => ({ pos: [fx0 - 0.1, 1.4 + k * 0.4, S(3)], dir: [-1, 0, 0], r: 0.08 }));
  b.restPorts('out', (k) => ({ pos: [fx1 + 0.1, 1.4 + k * 0.4, S(3)], dir: [1, 0, 0], r: 0.08 }));
  b.info = { steam_kg_h: steam, turbogeneratorKW: workKW, stackHeight: hStack, boilerHeight: fy1, boilerScale: s, turbineScale: st, furnace: { w: fw, d: fd, h: fy1 - fy0 }, turbineHall: { w: tw, d: td, h: th } };
  b.note(`The simulation gives only the steam flow (${Math.round(steam / 1000)} t/h) and the electricity produced (${(workKW / 1000).toFixed(1)} MW). A typical boiler house, turbine hall and stack are drawn; their size grows with those two numbers.`);
  b.labelAnchor = G.V(fxc, levels[3] + 3, 0);

  b.internals((c) => {
    // furnace: grate with burning fuel bed, flame, membrane water walls (the tubes ARE the wall)
    c.box(fxc, fy0 + S(0.3), 0, fw * 0.94, S(0.12), fd * 0.94, 'steelDark');
    c.box(fxc, fy0 + S(0.42), 0, fw * 0.9, S(0.25), fd * 0.9, 'flame', { layer: 'glass', alpha: 0.85 });
    c.add(G.frustum(fw * 0.8, fd * 0.8, fw * 0.25, fd * 0.3, S(8)).translate(fxc, fy0 + S(0.6), 0), 'flame', { layer: 'glass', alpha: 0.4 });
    c.add(G.frustum(fw * 0.5, fd * 0.5, fw * 0.1, fd * 0.15, S(5)).translate(fxc, fy0 + S(0.6), 0), 'yellow', { layer: 'glass', alpha: 0.45 });
    const tube = G.cylinder(S(0.05), S(0.05), fy1 - fy0 - S(0.6), 5, true).translate(0, fy0 + S(0.3), 0);
    const mats = [];
    const nt = c.hi ? 22 : 10;
    for (let k = 0; k <= nt; k++) {
      const u = k / nt - 0.5;
      mats.push(new THREE.Matrix4().makeTranslation(fxc + u * fw * 0.94, 0, -fd * 0.47));
      mats.push(new THREE.Matrix4().makeTranslation(fxc - fw * 0.47, 0, u * fd * 0.94));
      mats.push(new THREE.Matrix4().makeTranslation(fxc + fw * 0.47, 0, u * fd * 0.94));
    }
    c.instanced(tube, 'steelDark', mats);
    // pendant superheater platens at the furnace exit, economiser banks in the back pass
    for (let k = 0; k < 5; k++) c.box(fxc + fw * 0.2, S(15.5), (k - 2) * fd * 0.17, fw * 0.4, S(4.8), S(0.12), 'svcSteam');
    for (let k = 0; k < 3; k++) c.box(bx, by0 + S(1.2) + k * S(3.3), 0, bw * 0.86, S(2.3), bd * 0.86, 'copper', { shade: 0.8 + 0.1 * k });
    // baghouse: rows of filter bags hanging from the tube sheet
    c.box(hxc, hy1 - S(0.4), 0, hw * 0.96, S(0.08), hd2 * 0.96, 'steelDark');
    const bag = G.cylinder(S(0.11), S(0.11), hy1 - hy0 - S(1.2), 6, true).translate(0, hy0 + S(0.7), 0);
    const bm = [];
    const nb = c.hi ? 9 : 5;
    for (let i = 0; i < nb; i++) for (let j = 0; j < nb; j++) bm.push(new THREE.Matrix4().makeTranslation(hx0 + hw * (0.08 + 0.84 * i / (nb - 1)), 0, -hd2 * 0.42 + hd2 * 0.84 * j / (nb - 1)));
    c.instanced(bag, 'membrane', bm);
    // turbine rotor: shaft with bladed discs growing towards the exhaust
    c.rotor([cx0, ty, tz], { axis: 'x', speed: 10 }, (rb) => {
      rb.rod([-0.3 * st, 0, 0], [cl + 0.5 * st, 0, 0], 0.16 * st, 'steelDark');
      const nd = c.hi ? 9 : 5;
      for (let k = 0; k < nd; k++) {
        const u = k / (nd - 1), x = cl * (0.12 + 0.78 * u), R = st * (0.5 + 0.8 * u * u);
        rb.rod([x, 0, 0], [x + 0.06 * st, 0, 0], R * 0.55, 'steel');
        const nb2 = 12;
        for (let q = 0; q < nb2; q++) rb.at({ x: x + 0.03 * st, rx: (q / nb2) * TAU }, () => rb.at({ y: R * 0.78, ry: 0.5 }, () => rb.box(0, -R * 0.24, 0, 0.02, R * 0.48, 0.09 * st, 'accent')));
      }
    });
    // generator rotor hint
    c.rotor([gx0 + 1.4 * st, ty, tz], { axis: 'x', speed: 10 }, (rb) => { rb.rod([-0.9 * st, 0, 0], [0.1 * st, 0, 0], 0.14 * st, 'steelDark'); });
  });
}

// ------------------------------------------------------------- CIP package
/**
 * Clean-in-place skid: caustic, acid and rinse-water tanks, a supply pump,
 * an inline heater (plate exchanger) and the valve manifold that routes
 * cleaning solutions to the fermentors and back. BioSTEAM costs it as a
 * package (NREL basis), so the skid has a fixed, typical size.
 * Ports: in 0 CIP chemicals/make-up; out 0 CIP supply.
 */
export function cip_package(b, d) {
  const L = 7.2, W = 2.8;
  F.pad(b, L + 1.2, W + 1.4, 0.2);
  b.box(0, 0.2, 0, L, 0.16, W, 'stainless');
  const y0 = 0.36;
  const tanks = [['svcChem', 'caustic'], ['yellow', 'acid'], ['svcWater', 'rinse water']];
  const r = 0.75, h = 2.1;
  const yb = y0 + 0.75;
  const liquids = [];
  tanks.forEach(([band], i) => {
    const x = -L / 2 + 1.1 + i * 1.85, z = -W / 2 + 0.95;
    F.legs(b, x, z, r * 0.85, 4, y0, yb, 0.05, 'stainless');
    const v = b.vessel(x, yb, z, { r, h, key: 'stainless', bottom: { kind: 'cone', depth: r * 0.45, r: 0.06 }, top: { kind: 'dish' }, gap: 2.0 });
    b.cyl(x, yb + h * 0.55, z, r + 0.012, 0.22, band, { open: true });
    F.manway(b, [x, v.yTop - 0.04, z + r * 0.4], [0, 1, 0], 0.2);
    // outlet to the suction header, return (spray ball) line on top
    b.pipe([[x, yb - r * 0.45 + 0.02, z], [x, y0 + 0.25, z], [x, y0 + 0.25, W / 2 - 0.7]], 0.05, 'stainless', { bend: 0.12 });
    F.valve(b, [x, y0 + 0.25, z + r + 0.35], [0, 0, 1], 0.05, { actuator: true, actuatorKey: 'svcWater' });
    b.pipe([[x - r * 0.5, v.yTop - 0.1, z], [x - r * 0.5, v.yTop + 0.35, z], [x - r * 0.5, v.yTop + 0.35, W / 2 - 0.35]], 0.04, 'stainless', { bend: 0.1 });
    liquids.push([x, z, band === 'svcWater' ? 'water' : band]);
  });
  const xl = -L / 2 + 1.1, xr2 = -L / 2 + 1.1 + 2 * 1.85;
  const yTopH = yb + h + G.headDepth(r, 'dish') + 0.35;
  b.rod([xl - r * 0.5, yTopH, W / 2 - 0.35], [L / 2 - 0.4, yTopH, W / 2 - 0.35], 0.05, 'stainless');             // return header
  b.rod([L / 2 - 0.4, y0, W / 2 - 0.35], [L / 2 - 0.4, yTopH, W / 2 - 0.35], 0.05, 'stainless');
  b.rod([xl, y0 + 0.25, W / 2 - 0.7], [xr2 + 1.3, y0 + 0.25, W / 2 - 0.7], 0.06, 'stainless');                   // suction header
  // supply pump
  b.at({ x: xr2 + 2.1, y: y0, z: W / 2 - 0.7 }, () => {
    const ps = F.pumpSet(b, 1.5, { plinth: 0, key: 'stainless' });
    b.pipe([[-0.8, 0.25, 0], [ps.suction.x - 0.04, 0.25, 0], [ps.suction.x - 0.04, ps.suction.y, 0], ps.suction], ps.rs, 'stainless', { bend: 0.1 });
    // discharge -> plate heater -> supply outlet
    b.pipe([ps.discharge, [ps.discharge.x, 1.35, ps.discharge.z], [ps.discharge.x, 1.35, -1.0], [0.2, 1.35, -1.0]], ps.rd, 'stainless', { bend: 0.12 });
  });
  // plate heat exchanger (frame, plate pack, tie bars)
  const xh = xr2 + 2.3, zh = W / 2 - 1.7 - 0.25;
  b.box(xh, y0, zh, 0.9, 1.5, 0.08, 'steel'); b.box(xh, y0, zh - 0.7, 0.9, 1.5, 0.08, 'steel');
  b.box(xh, y0 + 0.15, zh - 0.35, 0.7, 1.2, 0.6, 'stainless', { shade: 0.85 });
  for (const [dx, dy] of [[-0.38, 0.2], [0.38, 0.2], [-0.38, 1.3], [0.38, 1.3]]) b.rod([xh + dx, y0 + dy, zh + 0.1], [xh + dx, y0 + dy, zh - 0.8], 0.025, 'steelDark', { seg: 6 });
  b.pipe([[xh + 0.25, y0 + 1.25, zh + 0.04], [xh + 0.25, y0 + 1.25, zh + 0.3], [L / 2 + 0.5, y0 + 1.25, zh + 0.3]], 0.05, 'stainless', { bend: 0.12 });
  b.port('out', [L / 2 + 0.5, y0 + 1.25, zh + 0.3], [1, 0, 0], { r: 0.06, index: 0 });
  // control panel
  b.box(L / 2 - 0.5, y0, -W / 2 + 0.5, 0.6, 1.8, 0.8, 'stainless'); b.box(L / 2 - 0.81, y0 + 1.1, -W / 2 + 0.5, 0.02, 0.4, 0.5, 'dark');
  // make-up / chemical inlet to the top return header side
  b.pipe([[-L / 2 - 0.5, 1.0, W / 2 - 0.35], [xl - r * 0.5 - 0.3, 1.0, W / 2 - 0.35], [xl - r * 0.5 - 0.3, yTopH, W / 2 - 0.35], [xl - r * 0.5, yTopH, W / 2 - 0.35]], 0.05, 'stainless', { bend: 0.12 });
  b.port('in', [-L / 2 - 0.5, 1.0, W / 2 - 0.35], [-1, 0, 0], { r: 0.06, index: 0 });
  b.restPorts('in', (k) => ({ pos: [-L / 2, 0.8 + k * 0.3, 0], dir: [-1, 0, 0], r: 0.05 }));
  b.restPorts('out', (k) => ({ pos: [L / 2, 0.8 + k * 0.3, 0], dir: [1, 0, 0], r: 0.05 }));
  b.info = { flow_kg_h: d.num('Flow rate', 'massflow', undefined, 'kg/hr'), tanks: tanks.map((t) => t[1]) };
  b.note('The simulation only costs this cleaning system as a package. A typical skid of tanks and pumps is drawn at a fixed size.');
  b.labelAnchor = G.V(0, yTopH + 1.3, 0);
  b.internals((c) => {
    liquids.forEach(([x, z, key], i) => F.liquid(c, x, yb, z, r, h * (0.55 + 0.15 * i), key, 0.55));
    for (const [x, z] of liquids) c.sphere(x, yb + h - 0.05, z, 0.09, 'stainless', { seg: 8 });       // spray ball
  });
}

// --------------------------------------------------------------- air package
/**
 * Plant and instrument air package: packaged air compressor, wet receiver,
 * twin-tower desiccant dryer (one tower drying while the other regenerates)
 * and the dry-air receiver. Scaled with the cube root of the design flow.
 * Ports: in 0 ambient air; out 0 plant air.
 */
export function air_package(b, d) {
  const flow = d.num('Flow rate', 'massflow', 40000, 'kg/hr');
  const s = scaled(1, flow, 45000, 1 / 3, 0.7, 1.4);
  const L = 11 * s, W = 4.2 * s;
  F.pad(b, L + 1.2, W + 1.2, 0.2);
  const y0 = 0.2;
  // packaged compressor (acoustic enclosure with cooling-air louvres and roof cooler)
  const xc = -L / 2 + 2.0 * s;
  b.box(xc, y0, 0, 3.4 * s, 2.3 * s, 2.4 * s, 'svcWater');
  b.box(xc, y0 + 2.3 * s, 0, 2.6 * s, 0.3 * s, 1.8 * s, 'steelDark');
  for (const dx of [-0.7, 0.7]) b.cyl(xc + dx * s, y0 + 2.6 * s, 0, 0.5 * s, 0.1 * s, 'dark', { seg: 16 });
  for (let k = 0; k < (b.hi ? 7 : 3); k++) b.box(xc - 1.7 * s - 0.02, y0 + 0.5 * s + k * (1.3 * s / (b.hi ? 7 : 3)), 0, 0.05, 0.09 * s, 1.6 * s, 'dark');
  b.box(xc + 0.5 * s, y0 + 0.3, 1.2 * s + 0.01, 1.0 * s, 1.6 * s, 0.02, 'steelDark');
  b.port('in', [xc - 1.7 * s, y0 + 1.15 * s, 0], [-1, 0, 0], { stub: false, r: 0.4 * s, index: 0 });
  // wet receiver
  const rr = 0.75 * s, hr = 3.2 * s;
  const xw = xc + 3.3 * s, zr = -W * 0.18;
  F.legs(b, xw, zr, rr * 0.85, 4, y0, y0 + 0.6, 0.06);
  const wv = b.vessel(xw, y0 + 0.6 + rr * 0.5, zr, { r: rr, h: hr, key: 'steel', gap: 2.0 });
  b.pipe([[xc + 1.7 * s, y0 + 1.5 * s, zr], [xw - rr + 0.02, y0 + 1.5 * s, zr]], 0.1 * s, 'pipe');
  b.cyl(xw, wv.yTop - 0.02, zr, 0.07 * s, 0.4 * s, 'red', { seg: 8 });                               // relief valve
  // twin-tower desiccant dryer with switching valves and a purge muffler
  const xd = xw + 2.5 * s, rt = 0.42 * s, ht = 2.6 * s;
  const towers = [-0.6 * s, 0.6 * s].map((dz) => {
    F.legs(b, xd, zr + dz + 0.6 * s, rt * 0.85, 3, y0, y0 + 0.7, 0.05);
    return b.vessel(xd, y0 + 0.7 + rt * 0.5, zr + dz + 0.6 * s, { r: rt, h: ht, key: 'svcChem', gap: 2.0 });
  });
  const zt = [zr, zr + 1.2 * s];
  b.pipe([[xd, towers[0].yTop - 0.02, zt[0]], [xd, towers[0].yTop + 0.3, zt[0]], [xd, towers[0].yTop + 0.3, zt[1]], [xd, towers[1].yTop - 0.02, zt[1]]], 0.06 * s, 'pipe', { bend: 0.15 * s });
  b.pipe([[xd, y0 + 0.7 - 0.0, zt[0]], [xd, y0 + 0.4, zt[0]], [xd, y0 + 0.4, zt[1]], [xd, y0 + 0.7, zt[1]]], 0.06 * s, 'pipe', { bend: 0.12 * s });
  F.valve(b, [xd, towers[0].yTop + 0.3, (zt[0] + zt[1]) / 2], [0, 0, 1], 0.06 * s, { actuator: true });
  b.pipe([[xw, wv.yTop - 0.02, zr], [xw, wv.yTop + 0.45, zr], [xd - 0.9 * s, wv.yTop + 0.45, zr], [xd - 0.9 * s, y0 + 0.4, (zt[0] + zt[1]) / 2], [xd, y0 + 0.4, (zt[0] + zt[1]) / 2]], 0.08 * s, 'pipe', { bend: 0.2 * s });
  b.cyl(xd + 0.5 * s, y0 + 0.4, (zt[0] + zt[1]) / 2, 0.12 * s, 0.6 * s, 'steelDark', { seg: 8 });       // purge muffler
  b.box(xd + 0.75 * s, y0, zr - 0.5 * s, 0.4 * s, 1.5 * s, 0.6 * s, 'galvanized');                     // dryer controller
  // dry-air receiver (larger) and outlet
  const xr = xd + 2.6 * s, r2 = 0.95 * s, h2 = 4.0 * s;
  F.legs(b, xr, 0, r2 * 0.85, 4, y0, y0 + 0.7, 0.07);
  const dv = b.vessel(xr, y0 + 0.7 + r2 * 0.5, 0, { r: r2, h: h2, key: 'steel', gap: 2.0 });
  b.pipe([[xd, towers[0].yTop + 0.3, zt[1] - 0.3 * s], [xd + 1.1 * s, towers[0].yTop + 0.3, zt[1] - 0.3 * s], [xd + 1.1 * s, y0 + 1.6 * s, 0], [xr - r2 + 0.02, y0 + 1.6 * s, 0]], 0.08 * s, 'pipe', { bend: 0.2 * s });
  b.cyl(xr, dv.yTop - 0.02, 0, 0.08 * s, 0.45 * s, 'red', { seg: 8 });
  b.cyl(xr, y0 + 0.7 + r2 * 0.5 + h2 * 0.5, 0, r2 + 0.012, 0.3 * s, 'svcWater', { open: true });
  b.port('out', [xr + r2 - 0.02, y0 + 0.7 + r2 * 0.5 + h2 * 0.75, 0], [1, 0, 0], { r: 0.1 * s, len: 0.5, index: 0 });
  b.restPorts('in', (k) => ({ pos: [-L / 2, 0.8 + k * 0.3, W * 0.3], dir: [-1, 0, 0], r: 0.06 }));
  b.restPorts('out', (k) => ({ pos: [L / 2, 0.8 + k * 0.3, W * 0.3], dir: [1, 0, 0], r: 0.06 }));
  b.info = { flow_kg_h: flow, compressorKW: d.powerKW([], undefined) };
  b.note('The simulation only costs this plant-air system as a package. A typical compressor, dryer and receiver skid is drawn, scaled with the air flow.');
  b.labelAnchor = G.V(0, dv.yTop + 1.6, 0);
  b.internals((c) => {
    // desiccant beds: one drying (moist from the bottom), the other regenerating
    towers.forEach((t, i) => {
      const z = zt[i];
      c.cyl(xd, y0 + 0.7 + rt * 0.5 + 0.1, z, rt * 0.96, ht * 0.85, 'zeolite', { shade: i ? 1 : 0.75 });
      if (!i) c.cyl(xd, y0 + 0.7 + rt * 0.5 + 0.1, z, rt * 0.965, ht * 0.4, 'water', { layer: 'glass', alpha: 0.4, open: true });
    });
    // demister pad in the wet receiver, condensate at the bottom
    c.cyl(xw, y0 + 0.6 + rr * 0.5 + hr * 0.8, zr, rr * 0.96, 0.15, 'galvanized');
    F.liquid(c, xw, y0 + 0.6 + rr * 0.5, zr, rr, hr * 0.08, 'water', 0.6);
  });
}
