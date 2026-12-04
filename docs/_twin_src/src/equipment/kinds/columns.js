// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Towers: distillation_column (trayed, with condenser, reflux drum and
// kettle reboiler) and scrubber (packed vent scrubber).
import * as THREE from 'three';
import * as F from '../fittings.js';
import * as G from '../primitives.js';
import { clamp } from '../design.js';
import { chemicalKey, mixKey, colorOf } from '../materials.js';

const TAU = Math.PI * 2;

/** Sieve tray: deck with a chordal downcomer opening, outlet weir and downcomer apron (one geometry). */
function trayGeometry(r, spacing) {
  const cx = r * 0.62;                                   // downcomer chord at 0.62 r (~12 % of the area)
  const half = Math.sqrt(r * r - cx * cx);
  const parts = [
    G.plate(G.chordDisc(r * 0.975, cx), 0.02),
    G.box(0.015, Math.min(0.07, spacing * 0.18), half * 1.96).translate(cx, 0.01, 0),              // outlet weir
    G.box(0.012, spacing * 0.8, half * 1.96).translate(cx, -spacing * 0.8, 0),                    // downcomer apron
  ];
  return mergeSimple(parts);
}

/** Concatenate position/normal-only geometries (non-indexed result). */
function mergeSimple(parts) {
  let n = 0;
  const flat = parts.map((g) => {
    const ng = g.index ? g.toNonIndexed() : g;
    if (!ng.getAttribute('normal')) ng.computeVertexNormals();
    n += ng.getAttribute('position').count;
    return ng;
  });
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

const MW = { water: 18.015, ethanol: 46.07, isobutanol: 74.12 };
const num = (x) => (typeof x === 'number' && Number.isFinite(x) ? x : null);

/**
 * What the liquid in a column is made of, from the BioSTEAM results of a
 * binary column (`extra.LHK` and the light-key fractions of both products):
 * palette keys of the light and heavy key, the light key's mass fraction in
 * the distillate and in the bottoms, and `at(f)` = its mass fraction on the
 * tray at height fraction f (0 = bottom tray, 1 = top tray), which follows
 * the stage-by-stage profile when the design has one.
 */
function columnLiquids(ex) {
  const lhk = Array.isArray(ex.LHK) && ex.LHK.length === 2 ? ex.LHK : ['Ethanol', 'Water'];
  const [lk, hk] = lhk;
  const known = Array.isArray(ex.LHK) && ex.LHK.length === 2;
  const mL = MW[String(lk).toLowerCase()] ?? 60, mH = MW[String(hk).toLowerCase()] ?? 18;
  const toW = (x) => (x * mL) / (x * mL + (1 - x) * mH);
  const xTop = num(ex[`distillate_x_${lk}`]) ?? num(ex.y_top);
  const xBot = num(ex[`bottoms_x_${lk}`]) ?? num(ex.x_bot);
  const wTop = num(ex[`distillate_w_${lk}`]) ?? (xTop != null ? toW(xTop) : 0.9);
  const wBot = num(ex[`bottoms_w_${lk}`]) ?? (xBot != null ? toW(xBot) : 0.001);
  const xs = Array.isArray(ex.stages?.x) && ex.stages.x.length > 1 && ex.stages.x.every((v) => num(v) != null) ? ex.stages.x : null;
  const at = (f) => {
    if (!xs) return wBot + (wTop - wBot) * f;
    const u = clamp(f, 0, 1) * (xs.length - 1), i = Math.min(xs.length - 2, Math.floor(u));
    const x = xs[i] + (xs[i + 1] - xs[i]) * (u - i);
    return clamp(toW(clamp(x, 0, 1)), Math.min(wBot, wTop), Math.max(wBot, wTop));
  };
  return { lk, hk, keyL: chemicalKey(lk), keyH: chemicalKey(hk), wTop, wBot, at, known, profile: !!xs };
}

// ------------------------------------------------------ distillation_column
/**
 * Trayed distillation column.
 *
 * Sized from the BioSTEAM design: Diameter, Height (tangent to tangent) and
 * Actual stages; the feed nozzle sits at the feed tray (Theoretical feed
 * stage / Theoretical stages, counted from the top as BioSTEAM does).
 * Ports: in 0 feed (at the feed tray), out 0 distillate, out 1 bottoms
 * (reboiler). With a total condenser the distillate is liquid, taken from
 * the reflux pump discharge; with a partial condenser
 * (`extra.partial_condenser`) it leaves as vapour from the top of the reflux
 * drum and the pump returns all of the condensate as reflux.
 *
 * Cutaway: every tray of the design; the liquid on the trays, in the sump
 * and in the reflux drum is coloured by its composition (light key / heavy
 * key of the column, from the stage profile and the product compositions).
 */
export function distillation_column(b, d) {
  const rectD = d.num('Rectifier diameter', 'length', 0);
  const stripD = d.num('Stripper diameter', 'length', 0);
  const D = d.num('Diameter', 'length', 0) || Math.max(rectD, stripD) || 2.0;
  const H = d.num('Height', 'length', 0)
    || (d.num('Rectifier height', 'length', 0) + d.num('Stripper height', 'length', 0)) || 16;
  const nTheo = d.count(['Theoretical stages'], 0, 0);
  let n = d.count(['Actual stages'], 0, 0)
    || (d.count(['Rectifier stages'], 0, 0) + d.count(['Stripper stages'], 0, 0))
    || Math.max(8, Math.round(H * 0.85 / 0.5));
  const feedTheo = d.count(['Theoretical feed stage'], 0, 0);
  const feedFrac = nTheo > 0 && feedTheo > 0 ? clamp(feedTheo / nTheo, 0.05, 0.95) : 0.5;
  const drawn = Math.min(n, 150);                               // every tray of the design (cap far above any real column)
  const feedTray = clamp(Math.round(feedFrac * n), 1, n);       // counted from the top
  const r = D / 2;

  const padH = 0.3;
  const sk = clamp(D * 1.1, 2.0, 3.6);                          // skirt: NPSH for the bottoms / reboiler head
  const yT = padH + sk;                                         // bottom tangent line
  const zoneBot = yT + H * 0.1, zoneTop = yT + H * 0.95;        // trayed zone (sump below, disengagement above)
  const spacing = (zoneTop - zoneBot) / n;
  const trayY = (i) => zoneTop - (i - 0.5) * spacing;           // i = 1 is the top tray
  const yFeed = trayY(feedTray) + spacing * 0.5;

  F.padRound(b, r + 0.7, padH);
  F.skirt(b, 0, 0, r * 0.98, padH, yT + 0.02, 'steel');
  const v = b.vessel(0, yT, 0, { r, h: H, key: 'insulation', gap: 2.1 });
  if (b.hi) {
    // insulation cladding bands
    for (let y = 2.5; y < H - 0.5; y += 3) v.shell.lathe([[r + 0.012, y - 0.03], [r + 0.012, y + 0.03]], 'insulation', { shade: 0.85, rim: false });
  }

  // ---- platforms, ladders and manways on the south (+Z) side
  const levels = [];
  const nPlat = Math.max(1, Math.round(H / 7));
  for (let k = 1; k <= nPlat; k++) levels.push(yT + (k / nPlat) * (H - 1.0));
  let prev = 0;
  const span = 1.1, delta = 0.5 / r;                              // platform half-arc; ladder just past its end
  levels.forEach((y, k) => {
    const side = k % 2 === 0 ? 1 : -1;
    const top = k === levels.length - 1;
    F.platformRing(b, 0, y, 0, r, r + 1.0, -span, span, { openStart: side < 0 || !top, openEnd: side > 0 || !top });
    const a = side * (span + delta);
    F.ladder(b, r * Math.sin(a), r * Math.cos(a), prev, y, a, { cage: y - prev > 4 });
    F.manway(b, [0, y + 0.85, r - 0.02], [0, 0, 1], 0.3);
    prev = y;
  });
  F.manway(b, [0, yT + 0.6, r - 0.02], [0, 0, 1], 0.3);

  // ---- feed
  const rf = clamp(D * 0.07, 0.1, 0.25);
  b.port('in', [-r, yFeed, 0], [-1, 0, 0], { r: rf, len: 0.4 });
  b.restPorts('in', (k) => ({ pos: [-r * Math.cos(0.5 + k * 0.3), yFeed - spacing * 3 * (k + 1), -r * Math.sin(0.5 + k * 0.3)], dir: [-Math.cos(0.5 + k * 0.3), 0, -Math.sin(0.5 + k * 0.3)], r: rf * 0.8 }));

  // ---- overhead: vapour line -> condenser -> reflux drum on a structure east of the column
  const rv = clamp(D * 0.11, 0.14, 0.4);
  const rc = clamp(D * 0.24, 0.35, 0.7), Lc = clamp(D * 2.2, 3.6, 6.5);
  const rd = clamp(D * 0.3, 0.45, 0.9), Ld = clamp(D * 2.0, 3.2, 6.0);
  const sx0 = r + 1.3, sx1 = sx0 + Math.max(Lc, Ld) + 0.6;
  const yDrum = Math.min(4.2 + rd, yT + H * 0.45);              // drum elevated for reflux pump NPSH
  const yCond = yDrum + rd + 1.2 + rc;
  const lv1 = yDrum - rd - 0.25, lv2 = yCond - rc - 0.25;
  F.frame(b, sx0, -1.3, sx1, 1.3, [lv1, lv2], { nx: 1, nz: 1 });
  F.exchangerBody(b, sx0 + 0.3, yCond, 0, rc, Lc, { key: 'steel' });
  F.saddles(b, [sx0 + 0.3 + Lc * 0.25, sx0 + 0.3 + Lc * 0.75], yCond, 0, rc, { base: lv2 });
  const xcIn = sx0 + 0.3 + Lc * 0.3, xcOut = sx0 + 0.3 + Lc * 0.75;
  b.pipe([[0, v.yTop - 0.03, 0], [0, v.yTop + 0.9, 0], [xcIn, v.yTop + 0.9, 0], [xcIn, yCond + rc - 0.02, 0]], rv, 'insulation', { bend: rv * 3 });
  // cooling water connections on the channel
  b.nozzle([sx0 + 0.3 + Lc * 0.05, yCond, rc * 0.5], [0, 0, 1], rc * 0.25, 0.5, 'svcWater');
  b.nozzle([sx0 + 0.3 + Lc * 0.05, yCond, -rc * 0.5], [0, 0, -1], rc * 0.25, 0.5, 'svcWater');
  // reflux drum
  const xd0 = sx0 + 0.5;
  b.vessel(xd0, yDrum, 0, { axis: 'x', r: rd, h: Ld - 0.4, key: 'steel' });
  F.saddles(b, [xd0 + (Ld - 0.4) * 0.2, xd0 + (Ld - 0.4) * 0.8], yDrum, 0, rd, { base: lv1 });
  b.pipe([[xcOut, yCond - rc + 0.02, 0], [xcOut, yDrum + rd - 0.02, 0]], rv * 0.7, 'pipe');
  // reflux pump at grade, reflux line back to the top tray, distillate to the battery limit
  const xp = (sx0 + sx1) / 2;
  let pumpTop = null;
  b.at({ x: xp, z: 0, ry: Math.PI }, () => { pumpTop = F.pumpSet(b, 1.5, { plinth: 0.15 }); });
  const xDrumOut = xp + 0.75 + 0.3;
  b.pipe([[xDrumOut, yDrum - rd + 0.02, 0], [xDrumOut, pumpTop.axisY, 0], [xp + 0.75, pumpTop.axisY, 0]], 0.1, 'pipe', { bend: 0.2 });
  const pdx = xp + 1.5 * 0.3, pdz = -1.5 * 0.16 * 0.45, pdy = pumpTop.top;
  const yRef = trayY(1) + spacing * 0.6;
  b.pipe([[pdx, pdy, pdz], [pdx, lv1 - 0.6, pdz], [pdx, lv1 - 0.6, -1.0], [r + 0.5, lv1 - 0.6, -1.0], [r + 0.5, yRef, -1.0], [r * 0.72, yRef, -r * 0.72 - 0.0]], 0.08, 'pipe', { bend: 0.2 });
  const partial = d.extra.partial_condenser === true;
  if (partial) {
    // partial condenser: the uncondensed overhead is the product and leaves the drum as vapour
    const rvd = clamp(D * 0.09, 0.12, 0.3);
    const xv = xd0 + (Ld - 0.4) * 0.9, yv = yDrum + rd + 0.25 + rvd;
    b.pipe([[xv, yDrum + rd - 0.02, 0], [xv, yv, 0], [sx1 + 0.35, yv, 0]], rvd, 'insulation', { bend: rvd * 1.6 });
    b.port('out', [sx1 + 0.35, yv, 0], [1, 0, 0], { r: rvd, index: 0 });
  } else {
    const rdist = clamp(D * 0.05, 0.08, 0.18);
    b.pipe([[pdx, lv1 - 0.6, pdz], [sx1 + 0.35, lv1 - 0.6, pdz]], rdist, 'pipe');
    b.port('out', [sx1 + 0.35, lv1 - 0.6, pdz], [1, 0, 0], { r: rdist, index: 0 });
  }

  // ---- kettle reboiler at grade on the north (-Z) side
  const rk = clamp(D * 0.36, 0.5, 1.1), Lk = clamp(D * 2.2, 3.2, 6.5);
  const zk = -(r + rk + 0.9), yk = rk + 0.75;
  const kx0 = -Lk * 0.55;
  // enlarged shell (vapour disengagement above the bundle), conical transition to the tube-side channel
  b.lathe(kx0, yk, zk, [[0, 0], [rk * 0.55, 0], [rk * 0.55, Lk * 0.16], [rk * 0.6, Lk * 0.16], [rk, Lk * 0.34], [rk, Lk * 0.9],
    [rk * 0.8, Lk * 0.97], [0, Lk]], 'insulation', { axis: 'x' });
  b.flange([kx0 + Lk * 0.16, yk, zk], [1, 0, 0], rk * 0.4);
  F.saddles(b, [kx0 + Lk * 0.45, kx0 + Lk * 0.82], yk, zk, rk);
  b.nozzle([kx0 + Lk * 0.08, yk + rk * 0.55, zk], [0, 1, 0], rk * 0.16, 0.45, 'svcSteam');       // steam in
  b.nozzle([kx0 + Lk * 0.08, yk - rk * 0.55, zk], [0, -1, 0], rk * 0.12, 0.3, 'svcSteam');        // condensate out
  const rl = clamp(D * 0.08, 0.1, 0.3);
  // liquid from the column sump to the kettle, vapour back under the bottom tray
  b.pipe([[-r * 0.3, yT + H * 0.03, -r * 0.94], [-r * 0.3, yT + H * 0.03, zk], [-r * 0.3, yk + rk - 0.02, zk]], rl, 'insulation', { bend: rl * 2.5 });
  b.pipe([[r * 0.45, yk + rk - 0.02, zk], [r * 0.45, yT + H * 0.075, zk], [r * 0.45, yT + H * 0.075, -r * 0.88]], rl * 1.3, 'insulation', { bend: rl * 3 });
  const xb = kx0 + Lk * 0.9;
  const yb = Math.max(0.3, yk - rk - 0.35);
  // bottoms run at grade past the overhead structure, so the nozzle ends on the east edge of the plot
  const xbo = Math.max(kx0 + Lk + 0.5, zk < -1.5 ? sx1 + 0.35 : 0);
  b.pipe([[xb, yk - rk + 0.02, zk], [xb, yb, zk], [xbo, yb, zk]], rl * 0.8, 'pipe', { bend: 0.2 });
  b.port('out', [xbo, yb, zk], [1, 0, 0], { r: rl * 0.8, index: 1 });
  b.restPorts('out', (k) => ({ pos: [r * Math.cos(-0.6 - k * 0.3), yFeed + spacing * 4 * (k + 1), r * Math.sin(-0.6 - k * 0.3)], dir: [Math.cos(-0.6 - k * 0.3), 0, Math.sin(-0.6 - k * 0.3)], r: rf * 0.8 }));

  const liq = columnLiquids(d.extra);
  b.info = {
    diameter: D, height: H, stages: n, drawnTrays: drawn, feedTray, feedFraction: feedFrac, traySpacing: spacing,
    condenser: partial ? 'partial' : 'total', lightKey: liq.lk, heavyKey: liq.hk, distillateLightKeyMassFraction: liq.wTop, bottomsLightKeyMassFraction: liq.wBot,
  };
  if (drawn < n) b.notes.push(`${drawn} of ${n} trays drawn.`);
  else b.notes.push(`All ${n} trays of the design are drawn in the cutaway.`);
  b.notes.push(partial
    ? 'Partial condenser: only the reflux is condensed. The product leaves the reflux drum as vapour.'
    : 'Total condenser: all the overhead vapour is condensed. Part returns as reflux, the rest is the liquid product.');
  b.notes.push(liq.known
    ? `Liquid colours in the cutaway show composition: ${String(liq.lk).toLowerCase()} is ${Math.round(liq.wTop * 100)} % by mass at the top and ${liq.wBot < 0.005 ? 'almost absent' : `${Math.round(liq.wBot * 100)} %`} at the bottom; the rest is mostly ${String(liq.hk).toLowerCase()}.`
    : 'This column is not in use in this scenario, so it is drawn with default sizes and liquid colours.');
  b.notes.push('The condenser, reflux drum and reboiler are drawn at typical proportions to the column; the simulation reports only their heat duties.');
  b.labelAnchor = G.V(0, v.yTop + 1.8, 0);

  // ---- internals
  b.internals((c) => {
    const step = n / drawn;
    const sp = spacing * step;
    const mats = [], liqMats = [], colors = [], liqColors = [];
    const m = new THREE.Matrix4(), q = new THREE.Quaternion(), s = new THREE.Vector3(1, 1, 1);
    const feedDrawn = clamp(Math.round(feedTray / step), 1, drawn);
    // liquid tint by composition: light key / heavy key mass fraction on each tray
    // composition colours as colour keys: they are resolved per theme, also by setEquipmentTheme
    const cTop = mixKey(liq.keyL, liq.keyH, liq.wTop), cBot = mixKey(liq.keyL, liq.keyH, liq.wBot);
    for (let i = 1; i <= drawn; i++) {
      const y = zoneTop - (i - 0.5) * sp;
      q.setFromAxisAngle(G.UP, i % 2 ? 0 : Math.PI);
      mats.push(m.compose(new THREE.Vector3(0, y, 0), q, s).clone());
      liqMats.push(m.compose(new THREE.Vector3(0, y + 0.02, 0), q, s).clone());
      const isFeed = i === feedDrawn;
      colors.push(isFeed ? [1.0, 0.42, 0.08] : (i < feedDrawn ? [1, 1, 1] : [0.86, 0.9, 0.95]));
      liqColors.push(mixKey(liq.keyL, liq.keyH, liq.at(drawn > 1 ? 1 - (i - 1) / (drawn - 1) : 1)));
    }
    c.instanced(trayGeometry(r, sp), 'stainless', mats, { colors });
    const film = G.plate(G.chordDisc(r * 0.96, r * 0.62), Math.min(0.05, sp * 0.2));
    c.instanced(film, 0xffffff, liqMats, { glass: true, alpha: 0.6, colors: (theme) => liqColors.map((key) => colorOf(key, theme)) });
    // feed pipe (accent) onto the feed tray, sump liquid, reboiler return baffle
    const yf = zoneTop - (feedDrawn - 0.5) * sp + sp * 0.55;
    c.rod([-r, yf, 0], [r * 0.3, yf, 0], rf * 0.7, 'accent');
    c.torus(0, yf, 0, r * 0.985, 0.04, 'accent', { seg: c.seg(r) });
    F.liquid(c, 0, yT - v.depthBottom * 0.2, 0, r * 0.96, H * 0.06 + v.depthBottom * 0.2, cBot, 0.66);
    c.cyl(0, yT - v.depthBottom * 0.55, 0, r * 0.8, v.depthBottom * 0.36, cBot, { layer: 'glass', alpha: 0.66, rTop: r * 0.955 });
    // condensed overhead in the reflux drum (about half full; a third with a partial condenser)
    c.add(G.segmentSlab(rd * 0.96, -rd * 0.96, partial ? -rd * 0.3 : 0, Ld - 0.4).translate(xd0 + (Ld - 0.4) / 2, yDrum, 0), cTop, { layer: 'glass', alpha: 0.6 });
    // reflux distributor at the top
    c.rod([r * 0.7, yRef, -r * 0.7], [0, yRef, 0], 0.06, 'pipe');
  });
}

// ----------------------------------------------------------------- scrubber
/**
 * Packed vent scrubber: fermentation off-gas rises through random packing
 * against a downflow of water that absorbs the ethanol vapour.
 *
 * BioSTEAM costs it from the gas flow only. The diameter here follows a
 * superficial gas velocity of 1.5 m/s (CO2 near ambient, 1.8 kg/m3), a
 * typical 70 %-of-flood design for 50 mm rings; height is ~5.5 D.
 * Ports: in 0 water (top), in 1 vent gas (bottom); out 0 vent (top),
 * out 1 scrubber bottoms.
 */
export function scrubber(b, d) {
  const flow = d.num('Flow rate', 'massflow', 15000);
  const D = clamp(Math.sqrt((4 * (flow / 1.8 / 3600)) / (Math.PI * 1.5)), 0.8, 4.0);
  const r = D / 2;
  const H = clamp(5.5 * D, 6, 16);
  const padH = 0.25, sk = clamp(D * 0.8, 1.0, 2.2);
  const yT = padH + sk;
  F.padRound(b, r + 0.5, padH);
  F.skirt(b, 0, 0, r * 0.98, padH, yT + 0.02, 'steel');
  const v = b.vessel(0, yT, 0, { r, h: H, key: 'stainless', top: { kind: 'cone', depth: r * 0.7, r: r * 0.3 }, gap: 2.1 });
  const yBed0 = yT + H * 0.22, yBed1 = yT + H * 0.74;
  const rg = clamp(D * 0.14, 0.15, 0.4);
  // gas in (below the bed), water in (above the bed), vent stack on top, liquid out at the bottom
  b.port('in', [-r, yT + H * 0.85, 0], [-1, 0, 0], { r: clamp(D * 0.05, 0.06, 0.12), index: 0 });
  b.port('in', [-r, yT + H * 0.12, 0], [-1, 0, 0], { r: rg, index: 1, len: 0.4, medium: 'gas' });
  const yStack = v.yTop + 1.2;
  b.cyl(0, v.yTop - 0.02, 0, r * 0.3, 1.2, 'stainless');
  b.port('out', [0, yStack, 0], [0, 1, 0], { r: r * 0.3, index: 0, len: 0.25, medium: 'gas' });
  b.note(`The simulation gives only the gas flow (${Math.round(flow)} kg/h). The tower diameter is worked out from it for a typical gas speed of 1.5 m/s; the height and the packing are typical proportions.`);
  const rl = clamp(D * 0.06, 0.07, 0.15);
  const yo = Math.max(0.3, padH + 0.25);
  b.pipe([[0, v.yBottom + 0.03, 0], [0, yo, 0], [r + 0.4, yo, 0]], rl, 'pipe', { bend: 0.2 });
  b.port('out', [r + 0.4, yo, 0], [1, 0, 0], { r: rl, index: 1 });
  b.restPorts('in', (k) => ({ pos: [0, yT + H * 0.5 + k * 0.5, -r], dir: [0, 0, -1], r: 0.08 }));
  b.restPorts('out', (k) => ({ pos: [r, yT + H * 0.5 + k * 0.5, 0], dir: [1, 0, 0], r: 0.08 }));
  // packing manways, access
  F.manway(b, [0, yBed1 + 0.5, r - 0.02], [0, 0, 1], clamp(r * 0.4, 0.22, 0.3));
  F.manway(b, [0, yBed0 - 0.45, r - 0.02], [0, 0, 1], clamp(r * 0.4, 0.22, 0.3));
  const yPlat = yBed1 - 0.4;
  F.platformRing(b, 0, yPlat, 0, r, r + 0.9, -1.1, 1.1, {});
  F.ladder(b, (r + 0.65) * Math.sin(0.8), (r + 0.65) * Math.cos(0.8), 0, yPlat, 0.8);
  b.info = { diameter: D, height: H, packedHeight: yBed1 - yBed0, gasFlow: flow };
  b.labelAnchor = G.V(0, yStack + 1.2, 0);

  b.internals((c) => {
    // packed bed on a support grid, with a few hundred loose rings on its surface
    c.cyl(0, yBed0, 0, r * 0.955, yBed1 - yBed0, 'packing', { seg: c.seg(r) });
    c.cyl(0, yBed0 - 0.06, 0, r * 0.97, 0.06, 'steelDark');
    const ringR = clamp(D * 0.035, 0.035, 0.08);
    const ring = G.cylinder(ringR, ringR, ringR * 1.8, 8, true);
    const count = c.hi ? 420 : 140;
    const mats = [];
    const m = new THREE.Matrix4(), q = new THREE.Quaternion(), e = new THREE.Euler(), s = new THREE.Vector3(1, 1, 1);
    // deterministic pseudo-random scatter (no Math.random: a unit must rebuild identically)
    let seed = 7;
    const rnd = () => { seed = (seed * 16807) % 2147483647; return seed / 2147483647; };
    for (let i = 0; i < count; i++) {
      const onTop = i % 5 === 0;
      const a = rnd() * TAU;
      const rr = onTop ? r * 0.9 * Math.sqrt(rnd()) : r * 0.955;
      const y = onTop ? yBed1 + ringR * 0.4 : yBed0 + rnd() * (yBed1 - yBed0);
      e.set(rnd() * Math.PI, rnd() * Math.PI, rnd() * Math.PI);
      mats.push(m.compose(new THREE.Vector3(rr * Math.sin(a), y, rr * Math.cos(a)), q.setFromEuler(e), s).clone());
    }
    c.instanced(ring, 'stainless', mats, { shade: 0.9 });
    // liquid distributor: header and laterals with drip points
    const yd = yBed1 + 0.55;
    c.rod([-r, yT + H * 0.85, 0], [-r * 0.2, yT + H * 0.85, 0], 0.05, 'pipe');
    c.rod([-r * 0.2, yT + H * 0.85, 0], [-r * 0.2, yd, 0], 0.05, 'pipe');
    c.rod([-r * 0.8, yd, 0], [r * 0.8, yd, 0], 0.05, 'pipe');
    for (const xx of [-0.55, -0.2, 0.2, 0.55]) c.rod([r * xx, yd, -r * 0.7], [r * xx, yd, r * 0.7], 0.03, 'pipe', { seg: 6 });
    // demister pad under the vent, sump liquid
    c.cyl(0, yT + H * 0.93, 0, r * 0.96, 0.15, 'galvanized', { seg: c.seg(r) });
    F.liquid(c, 0, yT, 0, r * 0.97, H * 0.07, 'water', 0.6);
    c.lathe(0, yT, 0, [[0, -v.depthBottom * 0.9], [r * 0.5, -v.depthBottom * 0.78], [r * 0.9, -v.depthBottom * 0.3], [r * 0.95, 0]], 'water', { layer: 'glass', alpha: 0.6 });
    // gas inlet pipe turned down
    c.pipe([[-r, yT + H * 0.12, 0], [-r * 0.2, yT + H * 0.12, 0], [-r * 0.2, yT + H * 0.09, 0]], rg * 0.8, 'pipe', { bend: rg });
  });
}
