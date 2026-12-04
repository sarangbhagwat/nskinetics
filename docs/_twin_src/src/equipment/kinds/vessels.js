// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Tanks, bins and vessels: tank, mix_tank, storage_tank, hopper, silo,
// fire_water_tank, process_water_center, generic.
//
// Sizing: BioSTEAM reports "Total volume" for every tank; the diameter and
// height follow from it with an aspect ratio typical of the service.
import * as F from '../fittings.js';
import * as G from '../primitives.js';
import { clamp, cylinderFromVolume, scaled, fmtVolume } from '../design.js';

const TAU = Math.PI * 2;
const WEST = -Math.PI / 2;      // angle of -X (inlets)
const EAST = Math.PI / 2;       // angle of +X (outlets)

/** Nozzle site on a vertical shell: {pos, dir} at angle a and height y. */
function shellSite(x, z, r, y, a) {
  const d = F.dirOf(a);
  return { pos: [x + d.x * r, y, z + d.z * r], dir: [d.x, 0, d.z] };
}

/** Inlets fanned around the upper shell on the west side, outlets low on the east side. */
function tankPorts(b, x, z, r, yIn, yOut, rn) {
  b.restPorts('in', (k) => {
    const a = WEST + (k === 0 ? 0 : Math.ceil(k / 2) * 0.55 * (k % 2 ? 1 : -1));
    return { ...shellSite(x, z, r, yIn - (k > 4 ? 0.5 : 0), a), r: k === 0 ? rn : rn * 0.75 };
  });
  b.restPorts('out', (k) => {
    const a = EAST + (k === 0 ? 0 : Math.ceil(k / 2) * 0.6 * (k % 2 ? 1 : -1));
    return { ...shellSite(x, z, r, yOut + (k > 0 ? 0.3 : 0), a), r: rn };
  });
}

/**
 * Flat-bottom, field-erected tank on a concrete ringwall (API 650 style).
 * Returns {r, y0, yEave, yTop, shell, roofAt(rr)}.
 */
function flatTank(b, o) {
  const r = o.D / 2, H = o.H;
  const x = o.x ?? 0, z = o.z ?? 0;
  const key = o.key ?? 'steel';
  const y0 = F.padRound(b, r + 0.35, o.padH ?? 0.3, x, z);
  // Self-supporting cone roof at the 1:6 slope of API 650, or a shallow dome.
  const roofH = o.roof === 'dome' ? r * 0.3 : (o.roof === 'flat' ? 0.05 : r / 6);
  const sh = b.shell(x, y0, z, { gap: o.gap ?? 2.0 });
  const profile = [[r, 0], [r, H]];
  if (o.roof === 'dome') {
    const n = b.hi ? 6 : 3;
    for (let k = 1; k <= n; k++) {
      const t = (k / n) * Math.PI / 2;
      profile.push([r * Math.cos(t), H + roofH * Math.sin(t)]);
    }
    profile[profile.length - 1][0] = 0;
  } else {
    profile.push([r + 0.06, H], [r + 0.06, H + 0.05], [0, H + roofH + 0.05]);
  }
  sh.lathe(profile, key);
  if (b.hi && o.seams !== false) {
    // shell courses: plates are ~2.4 m wide, each girth weld shows as a seam
    for (let y = 2.4; y < H - 0.6; y += 2.4) sh.lathe([[r + 0.012, y - 0.025], [r + 0.012, y + 0.025]], key, { shade: 0.88, rim: false });
  }
  sh.lathe([[r, H - 0.16], [r + 0.1, H - 0.16], [r + 0.1, H - 0.08], [r, H - 0.08]], key, { shade: 0.9, rim: false });   // top angle
  if (o.band) sh.lathe([[r + 0.014, H * 0.78], [r + 0.014, H * 0.78 + Math.max(0.3, H * 0.07)]], o.band, { rim: false });
  const roofAt = (rr) => y0 + H + 0.05 + (o.roof === 'dome' ? roofH * Math.sqrt(Math.max(0, 1 - (rr / r) ** 2)) : roofH * (1 - rr / r));
  return { r, x, z, y0, yEave: y0 + H, yTop: y0 + H + roofH + 0.05, shell: sh, roofAt, H };
}

/** Dished-head vessel on legs. Returns {r, yT (bottom tangent), yEave, yTop, yBottom, shell}. */
function legVessel(b, o) {
  const r = o.D / 2, H = o.H;
  const x = o.x ?? 0, z = o.z ?? 0;
  const legH = o.legH ?? clamp(r * 0.9, 0.5, 1.4);
  const head = o.head ?? 'dish';
  const db = G.headDepth(r, head);
  const yT = legH + db;
  const v = b.vessel(x, yT, z, { r, h: H, top: { kind: head }, bottom: { kind: o.bottom ?? head }, key: o.key ?? 'stainless', gap: o.gap });
  const n = r > 1.2 ? 6 : 4;
  F.legs(b, x, z, r * 0.98, n, 0, yT + 0.15, clamp(r * 0.09, 0.04, 0.12));
  if (o.band) v.shell.lathe([[r + 0.012, H * 0.7], [r + 0.012, H * 0.7 + Math.max(0.2, H * 0.08)]], o.band, { rim: false });
  return { r, x, z, yT, yEave: yT + H, yTop: v.yTop, yBottom: v.yBottom, shell: v.shell, H };
}

/** Bottom outlet of a leg vessel: drain nozzle from the head, turned out to the east. */
function bottomOutlet(b, t, rn) {
  const y = Math.max(0.25, t.yBottom - 0.35);
  b.pipe([[t.x, t.yBottom + 0.05, t.z], [t.x, y, t.z], [t.x + t.r + 0.2, y, t.z]], rn);
  b.port('out', [t.x + t.r + 0.2, y, t.z], [1, 0, 0], { r: rn });
}

/** Gooseneck vent on a roof/head at (x, y, z). */
function vent(b, x, y, z, r = 0.06) {
  b.pipe([[x, y - 0.05, z], [x, y + 0.45, z], [x + 0.3, y + 0.45, z], [x + 0.3, y + 0.25, z]], r, 'pipe', { bend: r * 2.2 });
}

// --------------------------------------------------------------------- tank
/**
 * Day / chemical tank. Below ~60 m3 a shop-built vessel on legs (stainless
 * for enzymes and yeast), above that a flat-bottom tank; anhydrous ammonia
 * is kept in a horizontal pressure "bullet".
 */
export function tank(b, d) {
  const V = b.fit(d.num(['Total volume', 'Volume'], 'volume', 12), 0.5, 1e6, 'This tank', fmtVolume);
  const wvf = clamp(d.extraNum('working_volume_fraction', 0.8), 0.3, 0.92);      // liquid level in the cutaway
  const svc = F.serviceOf(b.unit);
  const text = `${b.unit.cls ?? ''} ${b.unit.line ?? ''} ${b.unit.name ?? ''}`.toLowerCase();
  b.info = { volume: V, service: svc.name, workingVolumeFraction: wvf };
  b.note('The tank holds the simulated volume. Its proportions, nozzles and fittings are typical; the simulation gives only the volume.');
  if (/ammonia/.test(text)) return bullet(b, V, svc);
  const agitated = (b.env.state?.power > 0.05) || /yeast|sacchar/.test(text) || b.nIns >= 3;
  const rn = clamp(0.05 + Math.cbrt(V) * 0.02, 0.06, 0.16);
  let t;
  if (V >= 60) {
    const { D, H } = cylinderFromVolume(V, 1.25);
    t = flatTank(b, { D, H, key: 'stainless', roof: 'dome', band: svc.band, seams: false });
    tankPorts(b, 0, 0, t.r, t.yEave - 0.5, t.y0 + 0.45, rn);
    F.manway(b, [t.r * Math.cos(0.6), t.y0 + 0.9, t.r * Math.sin(0.6)], [Math.cos(0.6), 0, Math.sin(0.6)], 0.3);
    F.ladder(b, 0, t.r, t.y0, t.yEave, 0);
    b.internals((c) => F.liquid(c, 0, t.y0 + 0.02, 0, t.r, t.H * wvf, svc.liquid));
  } else {
    const { D, H } = cylinderFromVolume(V * 0.9, 1.5);          // heads hold the rest
    t = legVessel(b, { D, H, band: svc.band });
    tankPorts(b, 0, 0, t.r, t.yEave - Math.min(0.3, H * 0.15), 0, rn);
    bottomOutlet(b, t, rn);
    if (t.yEave > 3.5) F.ladder(b, 0, t.r, 0, t.yEave, 0);
    F.levelGauge(b, 0, 0, t.r, t.yT + H * 0.1, t.yT + H * 0.9, Math.PI * 0.8);
    b.internals((c) => F.liquid(c, 0, t.yT, 0, t.r, H * wvf, svc.liquid));
  }
  const s = clamp(t.r * 0.5, 0.35, 1.2);
  if (agitated) {
    const top = F.agitatorDrive(b, 0, t.yTop - 0.03, 0, s);
    b.internals((c) => {
      const y0 = (t.yT ?? t.y0) + t.r * 0.45;
      c.rotor([0, 0, 0], { speed: 2.2 }, (rb) => {
        rb.cyl(0, y0, 0, s * 0.06, t.yTop - y0, 'stainless', { seg: 8 });
        F.impeller(rb, y0 + 0.05, t.r * 0.8, 'hydrofoil');
      });
    });
    b.info.agitated = true;
    } else {
    F.manway(b, [0, t.yTop - 0.04, 0], [0, 1, 0], clamp(t.r * 0.3, 0.15, 0.3));
  }
  vent(b, t.r * 0.55, (t.roofAt ? t.roofAt(t.r * 0.55) : t.yTop - t.r * 0.12), 0, clamp(rn * 0.6, 0.04, 0.08));
}

/** Horizontal pressure storage vessel on saddles (L/D = 4), relief valve on top. */
function bullet(b, V, svc) {
  const D = Math.cbrt(V / (Math.PI * 1.08));      // V ~ pi/4 D^2 (4D) + two 2:1 heads
  const r = D / 2, L = 4 * D;
  const yc = r + clamp(r * 0.7, 0.5, 1.0);
  const x0 = -L / 2;
  const v = b.vessel(x0, yc, 0, { axis: 'x', r, h: L, key: 'steel', gap: 2.2 });
  if (svc.band) v.shell.lathe([[r + 0.012, L * 0.46], [r + 0.012, L * 0.54]], svc.band, { rim: false });
  F.saddles(b, [x0 + L * 0.2, x0 + L * 0.8], yc, 0, r);
  // pressure relief valve + vent stack, level gauge, top manway
  b.nozzle([L * 0.25, yc + r, 0], [0, 1, 0], 0.07, 0.25);
  b.cyl(L * 0.25, yc + r + 0.25, 0, 0.11, 0.3, 'red');
  b.pipe([[L * 0.25, yc + r + 0.5, 0], [L * 0.25, yc + r + 0.75, 0], [L * 0.25, yc + r + 0.75, 0.3]], 0.05, 'pipe', { bend: 0.1 });
  F.manway(b, [-L * 0.2, yc + r - 0.02, 0], [0, 1, 0], 0.28);
  const rn = 0.07;
  b.pipe([[x0 + L * 0.08, yc - r + 0.03, 0], [x0 + L * 0.08, 0.3, 0], [x0 - r * 0.5 - 0.3, 0.3, 0]], rn);
  b.port('in', [x0 - r * 0.5 - 0.3, 0.3, 0], [-1, 0, 0], { r: rn });
  b.pipe([[x0 + L * 0.92, yc - r + 0.03, 0], [x0 + L * 0.92, 0.3, 0], [x0 + L + r * 0.5 + 0.3, 0.3, 0]], rn);
  b.port('out', [x0 + L + r * 0.5 + 0.3, 0.3, 0], [1, 0, 0], { r: rn });
  b.restPorts('in', (k) => ({ pos: [-L * 0.1 + k * 0.5, yc + r, 0], dir: [0, 1, 0], r: 0.05 }));
  b.restPorts('out', (k) => ({ pos: [L * 0.1 + k * 0.5, yc + r, 0], dir: [0, 1, 0], r: 0.05 }));
  b.internals((c) => {
    // liquefied gas fills the lower ~80 % of the shell
    const lv = r * 0.5;
    c.add(G.segmentSlab(r * 0.97, -r * 0.97, lv, L * 0.99).translate(0, yc, 0), svc.liquid, { layer: 'glass', alpha: 0.5 });
  });
  b.info.diameter = D; b.info.length = L; b.info.orientation = 'horizontal';
}

// ----------------------------------------------------------------- mix_tank
/**
 * Agitated, baffled tank (slurry mixing, liquefaction, surge): flat bottom,
 * H/D ~ 1.15, top-entering agitator; hot services are insulated.
 */
export function mix_tank(b, d) {
  const V = b.fit(d.num(['Total volume', 'Volume'], 'volume', 60), 1, 1e6, 'This tank', fmtVolume);
  const wvf = clamp(d.extraNum('working_volume_fraction', 0.8), 0.3, 0.92);
  const { D, H } = cylinderFromVolume(V, 1.15);
  const text = `${b.unit.cls ?? ''} ${b.unit.line ?? ''} ${b.unit.name ?? ''}`.toLowerCase();
  const hot = /liquef|cook|slurry|sacchar/.test(text);
  const t = flatTank(b, { D, H, key: hot ? 'insulation' : 'stainless', roof: 'cone', seams: hot });
  const rn = clamp(0.06 + D * 0.02, 0.08, 0.2);
  tankPorts(b, 0, 0, t.r, t.yEave - 0.45, t.y0 + 0.45, rn);
  F.manway(b, [t.r * Math.cos(0.7), t.y0 + 0.9, t.r * Math.sin(0.7)], [Math.cos(0.7), 0, Math.sin(0.7)], 0.3);
  // access: caged ladder and a walkway to the drive
  F.ladder(b, 0, t.r, t.y0, t.yEave + 0.1, 0);
  const yw = t.yTop + 0.12;
  F.platformRect(b, -0.45, 0.3, 0.45, t.r + 0.15, yw, { rails: 'ew' });
  for (const zz of [t.r * 0.5, t.r - 0.1]) b.box(0, t.roofAt(zz) - 0.05, zz, 0.7, yw - t.roofAt(zz), 0.08, 'steelDark');
  const s = clamp(D * 0.28, 0.7, 2.0);
  F.agitatorDrive(b, 0, t.yTop - 0.03, 0, s);
  vent(b, -t.r * 0.6, t.roofAt(t.r * 0.6), 0, 0.07);
  b.info = { volume: V, diameter: D, height: H, agitated: true, workingVolumeFraction: wvf };
  b.note(`The tank holds the simulated volume and is shown ${Math.round(wvf * 100)} % full, its design working level. Its proportions, baffles and agitator are typical; the simulation gives only the volume and the stirring power.`);
  b.internals((c) => {
    const fill = H * wvf;
    F.liquid(c, 0, t.y0 + 0.02, 0, t.r, fill, 'slurry');
    // four wall baffles, width D/12 (standard fully-baffled configuration)
    for (let i = 0; i < 4; i++) {
      const a = Math.PI / 4 + i * Math.PI / 2;
      c.box((t.r - D / 24 - 0.03) * Math.sin(a), t.y0 + 0.2, (t.r - D / 24 - 0.03) * Math.cos(a), 0.02, H * 0.9, D / 12, 'stainless', { ry: a });
    }
    c.rotor([0, 0, 0], { speed: 1.6 }, (rb) => {
      const yb = t.y0 + D * 0.3;
      rb.cyl(0, yb - 0.1, 0, clamp(D * 0.012, 0.04, 0.1), t.yTop - yb, 'stainless', { seg: 8 });
      F.impeller(rb, yb, D * 0.4, 'hydrofoil');
      if (fill > D * 0.75) F.impeller(rb, yb + D * 0.42, D * 0.36, 'hydrofoil');
    });
  });
}

// ------------------------------------------------------------- storage_tank
/**
 * Atmospheric product/intermediate storage (API 650): flat bottom, cone
 * roof, spiral stairway, roof handrail. Volatile products get an internal
 * floating roof, visible in the cutaway.
 */
export function storage_tank(b, d) {
  const V = b.fit(d.num(['Total volume', 'Volume'], 'volume', 250), 1, 1e6, 'This tank', fmtVolume);
  const svc = F.serviceOf(b.unit);
  b.note('The liquid level in the cutaway is an example: the level in a storage tank rises and falls with deliveries.');
  if (V < 40) return shopTank(b, V, svc);
  b.note('The tank holds the simulated volume. Its squat shape, stairway and roof fittings are typical of field-built storage tanks.');
  // large tanks are squat (shell height limited by plate courses and soil load)
  const ratio = clamp(1.25 - 0.14 * Math.log10(V), 0.7, 1.15);
  const { D, H } = cylinderFromVolume(V, ratio);
  const t = flatTank(b, { D, H, key: 'steel', roof: 'cone', band: svc.band });
  const rn = clamp(0.07 + D * 0.012, 0.09, 0.25);
  tankPorts(b, 0, 0, t.r, t.y0 + 0.6, t.y0 + 0.6, rn);
  F.manway(b, [t.r * Math.cos(0.9), t.y0 + 0.9, t.r * Math.sin(0.9)], [Math.cos(0.9), 0, Math.sin(0.9)], 0.32);
  if (H > 4.5) {
    const aEnd = F.spiralStair(b, 0, 0, t.r, t.y0, t.yEave, Math.PI * 0.15);
    F.platformRing(b, 0, t.yEave, 0, t.r, t.r + 0.9, aEnd - 0.05, aEnd + 0.9 / t.r + 0.25, { openStart: true, brackets: false });
  } else {
    F.ladder(b, 0, t.r, t.y0, t.yEave, 0);
  }
  // roof: perimeter handrail, gauge hatch, pressure/vacuum vent
  const rr = t.r - 0.05, yr = t.yEave + 0.05;
  const np = Math.max(8, Math.round(TAU * rr / (b.hi ? 1.6 : 3.2)));
  for (let k = 0; k < np; k++) {
    const a = (k / np) * TAU;
    b.box(rr * Math.sin(a), yr, rr * Math.cos(a), 0.05, 1.05, 0.05, 'yellow', { ry: a });
  }
  b.arc(0, yr + 1.05, 0, rr, 0, TAU, 0.025, 'yellow', { capped: false });
  if (b.hi) b.arc(0, yr + 0.55, 0, rr, 0, TAU, 0.02, 'yellow', { seg: 4, capped: false });
  const rv = t.r * 0.35;
  b.cyl(rv, t.roofAt(rv) - 0.05, 0, 0.12, 0.35, 'pipe');
  b.cyl(rv, t.roofAt(rv) + 0.3, 0, 0.2, 0.18, 'galvanized');                      // PV vent
  F.manway(b, [-rv, t.roofAt(rv) - 0.02, 0.4], [0, 1, 0], 0.25);                  // gauge hatch
  b.info = { volume: V, diameter: D, height: H, service: svc.name, floatingRoof: !!svc.volatile };
  b.internals((c) => {
    const fill = H * 0.68;
    F.liquid(c, 0, t.y0 + 0.02, 0, t.r, fill, svc.liquid, 0.6);
    if (svc.volatile) {
      // internal floating roof: a deck riding on the liquid cuts evaporation losses
      const yf = t.y0 + fill;
      c.cyl(0, yf, 0, t.r - 0.12, 0.1, 'galvanized');
      c.torus(0, yf + 0.1, 0, t.r - 0.1, 0.06, 'rubber');
      const nl = b.hi ? 8 : 4;
      for (let k = 0; k < nl; k++) {
        const a = (k / nl) * TAU;
        c.cyl(t.r * 0.6 * Math.sin(a), yf - 1.0, t.r * 0.6 * Math.cos(a), 0.04, 1.6, 'galvanized', { seg: 6 });
      }
    }
  });
}

/**
 * Small storage tank (below 40 m3): a shop-built horizontal tank on saddles
 * (L/D = 3) standing in a kerbed spill containment, filled from the west and
 * drawn off at the east end.
 */
function shopTank(b, V, svc) {
  const D = Math.cbrt(V / (Math.PI * 0.833));      // V = pi/4 D^2 (3D) + two 2:1 heads
  const r = D / 2, L = 3 * D;
  const y0 = 0.2;
  const yc = y0 + r + clamp(r * 0.6, 0.35, 0.8);
  const x0 = -L / 2;
  const W = L + D + 1.8, Dp = D + 2.0;
  F.pad(b, W, Dp, y0);
  for (const s of [-1, 1]) {                         // containment kerb
    b.box(0, y0, s * (Dp / 2 - 0.06), W, 0.3, 0.12, 'concrete');
    b.box(s * (W / 2 - 0.06), y0, 0, 0.12, 0.3, Dp - 0.24, 'concrete');
  }
  const v = b.vessel(x0, yc, 0, { axis: 'x', r, h: L, key: 'steel', gap: 2.2 });
  if (svc.band) v.shell.lathe([[r + 0.012, L * 0.44], [r + 0.012, L * 0.56]], svc.band, { rim: false });
  b.at({ y: y0 }, () => F.saddles(b, [x0 + L * 0.2, x0 + L * 0.8], yc - y0, 0, r));
  const rn = clamp(0.03 + D * 0.03, 0.04, 0.1);
  // fill line over the west head into the top, draw-off from the bottom at the east end
  const xi = x0 + L * 0.14, xo = x0 + L * 0.9, xw = x0 - r * 0.5 - 0.55, xe = x0 + L + r * 0.5 + 0.55;
  b.pipe([[xi, yc + r - 0.02, 0], [xi, yc + r + 0.3, 0], [xw, yc + r + 0.3, 0], [xw, y0 + 0.5, 0], [xw - 0.3, y0 + 0.5, 0]], rn, 'pipe', { bend: rn * 2.2 });
  b.port('in', [xw - 0.3, y0 + 0.5, 0], [-1, 0, 0], { r: rn });
  b.pipe([[xo, yc - r + 0.02, 0], [xo, y0 + 0.5, 0], [xe + 0.3, y0 + 0.5, 0]], rn, 'pipe', { bend: rn * 2.2 });
  b.port('out', [xe + 0.3, y0 + 0.5, 0], [1, 0, 0], { r: rn });
  b.restPorts('in', (k) => ({ pos: [-L * 0.1 + k * 0.4, yc + r, 0], dir: [0, 1, 0], r: rn * 0.8 }));
  b.restPorts('out', (k) => ({ pos: [L * 0.15 + k * 0.4, yc + r, 0], dir: [0, 1, 0], r: rn * 0.8 }));
  // top fittings: manway, vent with flame arrester, dip/gauge hatch
  F.manway(b, [-L * 0.28, yc + r - 0.02, 0], [0, 1, 0], clamp(r * 0.45, 0.14, 0.28));
  vent(b, L * 0.32, yc + r, 0, clamp(rn * 0.7, 0.03, 0.06));
  b.cyl(L * 0.02, yc + r - 0.02, 0, clamp(r * 0.12, 0.04, 0.08), 0.18, 'galvanized', { seg: 8 });
  b.info = { volume: V, diameter: D, length: L, orientation: 'horizontal', service: svc.name, floatingRoof: false };
  b.note('Below 40 m³ a storage tank is drawn as a small horizontal shop-built tank in a spill kerb; the simulation gives only its volume.');
  b.labelAnchor = G.V(0, yc + r + 1.2, 0);
  b.internals((c) => {
    c.add(G.segmentSlab(r * 0.97, -r * 0.97, r * 0.3, L * 0.99).translate(0, yc, 0), svc.liquid, { layer: 'glass', alpha: 0.55 });
  });
}

// ------------------------------------------------------------------- hopper
/**
 * Solids bin with a conical discharge hopper on a steel support frame, bin
 * vent filter on the roof and a rotary airlock at the outlet. A weigh tank
 * (cls *WeighTank*) hangs on load cells.
 */
export function hopper(b, d) {
  const V = b.fit(d.num(['Total volume', 'Volume'], 'volume', 30), 1.2, 1e6, 'This hopper', fmtVolume);
  b.note('The hopper holds the simulated volume. Its cone, support frame, vent filter and feeder are typical; the simulation gives only the volume.');
  // straight side 1.2 D plus a cone 0.8 D tall (about 32 deg half angle: mass flow for meal)
  const D = Math.cbrt(V / 1.152);
  const r = D / 2, Hs = 1.2 * D, Hc = 0.8 * D;
  const ro = clamp(r * 0.14, 0.12, 0.3);
  const clear = clamp(D * 0.3, 0.9, 1.8);                        // room for the feeder under the cone
  const yc = clear + Hc;                                         // cone/cylinder junction
  const text = `${b.unit.cls ?? ''} ${b.unit.line ?? ''}`.toLowerCase();
  const weigh = /weigh/.test(text);
  const sh = b.shell(0, yc, 0, {});
  sh.lathe([[0, -Hc], [ro, -Hc], [r, 0], [r, Hs], [r * 0.25, Hs + r * 0.25], [0, Hs + r * 0.25]], 'steel');
  sh.lathe([[r, -0.12], [r + 0.12, -0.12], [r + 0.12, 0.06], [r, 0.06]], 'steelDark', { rim: false });       // ring girder
  // support frame: four columns under the ring girder, braced
  const cr = (r + 0.06) * Math.SQRT1_2;
  const col = clamp(D * 0.04, 0.1, 0.22);
  for (const [sx, sz] of [[1, 1], [1, -1], [-1, -1], [-1, 1]]) {
    b.box(sx * cr, 0, sz * cr, col, yc - 0.12, col, 'steelDark');
    b.box(sx * cr, 0, sz * cr, col * 2.4, 0.04, col * 2.4, 'steelDark');
    if (weigh) b.box(sx * cr, yc - 0.3, sz * cr, col * 1.8, 0.18, col * 1.8, 'yellow');     // load cell
  }
  if (b.hi) {
    for (const s of [1, -1]) {
      b.rod([-cr, 0.15, s * cr], [cr, yc * 0.62, s * cr], 0.035, 'steelDark', { seg: 4 });
      b.rod([cr, 0.15, s * cr], [-cr, yc * 0.62, s * cr], 0.035, 'steelDark', { seg: 4 });
      b.rod([s * cr, 0.15, -cr], [s * cr, yc * 0.62, cr], 0.035, 'steelDark', { seg: 4 });
      b.rod([s * cr, 0.15, cr], [s * cr, yc * 0.62, -cr], 0.035, 'steelDark', { seg: 4 });
    }
  }
  F.pad(b, D + 1, D + 1, 0.15);
  // rotary airlock feeder under the cone
  const yo = yc - Hc;
  b.cyl(0, yo - 0.25, 0, ro * 1.1, 0.25, 'steelDark', { seg: 10 });
  b.rod([0, yo - 0.25 - ro * 1.3, -ro * 1.6], [0, yo - 0.25 - ro * 1.3, ro * 1.6], ro * 1.3, 'gear');
  b.along([0, yo - 0.25 - ro * 1.3, ro * 1.6], [0, 0, 1], () => F.motor(b, ro * 0.8, ro * 2.6, { feet: false }));
  const yout = Math.max(0.3, yo - 0.25 - ro * 2.6);
  b.pipe([[0, yo - 0.25 - ro * 2.4, 0], [0, yout, 0], [r * 0.9, yout, 0]], ro * 0.9, 'pipe');
  b.port('out', [r * 0.9, yout, 0], [1, 0, 0], { r: ro * 0.9, medium: 'solids' });
  // roof: fill spout (inlet), bin vent filter, access
  const yTop = yc + Hs + r * 0.25;
  b.port('in', [-r * 0.45, yc + Hs + r * 0.14, 0], [0, 1, 0], { r: clamp(r * 0.12, 0.1, 0.25), len: 0.5, medium: 'solids' });
  b.box(r * 0.5, yc + Hs + r * 0.1, 0, r * 0.45, clamp(r * 0.6, 0.5, 1.4), r * 0.45, 'galvanized');           // bin vent filter
  b.cyl(r * 0.5, yc + Hs + r * 0.1 + clamp(r * 0.6, 0.5, 1.4), 0, r * 0.1, 0.25, 'dark', { seg: 8 });
  if (yc + Hs > 3) F.ladder(b, 0, r, yc - 0.1, yc + Hs, 0, { cage: Hs > 4 });
  b.restPorts('in', (k) => ({ pos: [r * 0.5 * Math.sin(2 + k), yc + Hs + r * 0.12, r * 0.5 * Math.cos(2 + k)], dir: [0, 1, 0], r: 0.08 }));
  b.restPorts('out', (k) => shellSite(0, 0, r, yc + 0.5 + k * 0.4, EAST));
  b.info = { volume: V, diameter: D, height: yTop, weighing: weigh };
  b.internals((c) => {
    // stored solids: fill the cone and ~60 % of the straight side, heaped under the spout
    const hf = Hs * 0.6;
    c.lathe(0, yc, 0, [[ro * 0.9, -Hc + 0.02], [r * 0.97, 0], [r * 0.97, hf], [0, hf + r * 0.45]], 'grain', { seg: c.seg(r) });
  });
}

// --------------------------------------------------------------------- silo
/**
 * Grain storage: corrugated steel bins with conical roofs, fed from a
 * catwalk conveyor along the peaks and emptied by a reclaim conveyor in a
 * tunnel at the base. One bin holds at most ~5500 m3.
 */
export function silo(b, d) {
  const V = b.fit(d.num(['Total volume', 'Volume'], 'volume', 5000), 50, 1e7, 'The grain storage', fmtVolume);
  const nNeed = Math.ceil(V / 5500);
  const n = clamp(nNeed, 1, 16);
  const each = V / n;
  // eave height ~ 1.1 D; the 28 deg roof cone adds ~10 % of volume
  const D = Math.cbrt((4 * each) / (Math.PI * 1.2));
  const r = D / 2, H = 1.1 * D;
  const roofH = r * Math.tan(28 * Math.PI / 180);
  const pitch = D + 1.6;
  const x0 = -((n - 1) * pitch) / 2;
  const yPeak = 0.4 + H + roofH;
  for (let i = 0; i < n; i++) {
    const x = x0 + i * pitch;
    F.padRound(b, r + 0.5, 0.4, x, 0);
    const sh = b.shell(x, 0.4, 0, { gap: 1.9 });
    // corrugated wall: a sine-like zigzag swept around the axis
    const wall = [];
    const pitchC = b.hi ? 0.5 : 2.5;
    const nc = Math.max(2, Math.round(H / pitchC));
    for (let k = 0; k <= nc; k++) {
      const y = (k / nc) * H;
      wall.push([r + (k % 2 ? 0.035 : 0), y]);
    }
    sh.lathe(wall, 'galvanized', { crease: 3 });
    sh.lathe([[r + 0.15, H - 0.05], [r * 0.08, H + roofH], [0, H + roofH]], 'galvanized', { shade: 1.06 });
    // vertical stiffeners
    const ns = b.hi ? 20 : 8;
    for (let k = 0; k < ns; k++) {
      const a = (k / ns) * TAU;
      b.box(x + (r + 0.06) * Math.sin(a), 0.4, (r + 0.06) * Math.cos(a), 0.12, H, 0.07, 'galvanized', { ry: a, shade: 0.85, layer: 'shell' });
    }
    // roof cap + vents
    b.cyl(x, 0.4 + H + roofH - 0.05, 0, r * 0.1, 0.5, 'galvanized');
    for (let k = 0; k < 4; k++) {
      const a = Math.PI / 4 + k * Math.PI / 2;
      b.box(x + r * 0.6 * Math.sin(a), 0.4 + H + roofH * 0.4 - 0.05, r * 0.6 * Math.cos(a), 0.5, 0.35, 0.5, 'galvanized', { ry: a, shade: 0.8 });
    }
    b.box(x, 0.4, r + 0.04, 0.9, 1.9, 0.08, 'dark');                                   // access door
    F.ladder(b, x + r * Math.sin(0.5), r * Math.cos(0.5), 0.4, 0.4 + H, 0.5);
    b.internals((c) => {
      const fill = H * 0.82;
      c.lathe(x, 0.42, 0, [[r * 0.97, 0], [r * 0.97, fill - r * 0.35], [0, fill + r * 0.18]], 'grain', { seg: c.seg(r) });
    });
  }
  // fill conveyor on a catwalk over the peaks, arriving from the west
  const yc = yPeak + 0.6;
  const xa = x0 - r - 2.0, xb = x0 + (n - 1) * pitch + 0.8;
  F.platformRect(b, xa, 0.35, xb, 1.35, yc, { rails: 'se' });
  b.box((xa + xb) / 2, yc, -0.15, xb - xa, 0.7, 0.9, 'galvanized', { shade: 0.9 });  // enclosed drag conveyor
  for (let i = 0; i < n; i++) b.cyl(x0 + i * pitch, yPeak + 0.3, -0.15, 0.3, 0.35, 'steelDark', { seg: 8 });
  // catwalk support trestle at the west end
  b.box(xa + 0.4, 0, -0.5, 0.25, yc - 0.1, 0.25, 'steelDark');
  b.box(xa + 0.4, 0, 1.0, 0.25, yc - 0.1, 0.25, 'steelDark');
  if (b.hi) {
    for (let y = 2; y < yc - 3; y += 6) {
      b.rod([xa + 0.4, y, -0.5], [xa + 0.4, y + 6 > yc - 0.2 ? yc - 0.2 : y + 6, 1.0], 0.05, 'steelDark', { seg: 4 });
    }
  }
  b.port('in', [xa, yc + 0.35, -0.15], [-1, 0, 0], { r: 0.3, len: 0.4, medium: 'solids' });
  // reclaim conveyor tunnel at grade
  const xe = x0 + (n - 1) * pitch + r + 2.0;
  b.box((x0 - r * 0.2 + xe) / 2, 0, -r - 0.9, xe - (x0 - r * 0.2), 0.9, 1.0, 'galvanized', { shade: 0.85 });
  for (let i = 0; i < n; i++) b.box(x0 + i * pitch, 0.1, -r - 0.2, 0.6, 0.6, 0.8, 'steelDark');
  b.port('out', [xe, 0.5, -r - 0.9], [1, 0, 0], { r: 0.3, len: 0.4, medium: 'solids' });
  b.info = { volume: V, bins: n, diameter: D, eaveHeight: H };
  b.note(n < nNeed
    ? `${n} of the ${nNeed} bins needed are drawn (${Math.round(each)} m³ each).`
    : `The simulation gives one total volume (${Math.round(V)} m³). It is drawn as ${n === 1 ? 'one bin' : `${n} bins of ${Math.round(each)} m³ each`}, because a single steel grain bin holds about 5,500 m³ at most.`);
}

// ---------------------------------------------------------- fire_water_tank
/**
 * Fire water storage with its pump house. BioSTEAM costs it from the plant
 * flow only; the volume follows the NREL basis (2270 m3 at 8343 kg/h).
 */
export function fire_water_tank(b, d) {
  const flow = d.num('Flow rate', 'massflow', 4000);
  const V = scaled(2270, flow, 8343, 0.7, 150, 4000);
  const { D, H } = cylinderFromVolume(V, 0.85);
  const t = flatTank(b, { D, H, key: 'steel', roof: 'cone', band: 'red' });
  F.ladder(b, 0, t.r, t.y0, t.yEave, 0);
  F.manway(b, [-t.r * Math.cos(0.9), t.y0 + 0.9, t.r * Math.sin(0.9)], [-Math.cos(0.9), 0, Math.sin(0.9)], 0.3);
  // pump house (electric + diesel fire pumps) and a red ring-main riser
  const hx = t.r + 3.2;
  F.building(b, hx, 0, 4.2, 5.5, 3.2, { roof: 'mono', doors: [{ side: 's', w: 1.2, h: 2.2, key: 'red' }] });
  b.pipe([[t.r - 0.05, t.y0 + 0.5, 0], [hx - 2.1, t.y0 + 0.5, 0]], 0.15, 'red');
  b.pipe([[hx, 3.3, -1.2], [hx, 4.3, -1.2]], 0.09, 'dark');                           // diesel exhaust
  b.pipe([[hx + 2.1, 0.6, 1.5], [hx + 3.0, 0.6, 1.5], [hx + 3.0, 1.2, 1.5]], 0.1, 'red', { bend: 0.2 });
  b.cyl(hx + 3.0, 1.2, 1.5, 0.14, 0.25, 'red');                                      // hydrant
  b.port('in', [-t.r, t.y0 + 0.6, 0], [-1, 0, 0], { r: 0.12 });
  b.restPorts('in', (k) => shellSite(0, 0, t.r, t.y0 + 1.2 + k * 0.4, WEST + 0.4));
  b.restPorts('out', (k) => ({ pos: [hx + 2.1, 0.6 + k * 0.5, -1.5], dir: [1, 0, 0], r: 0.1 }));
  b.info = { volume: V, diameter: D, height: H };
  b.note(`The simulation gives only a water flow for this unit. The tank volume (${Math.round(V)} m³) is an estimate scaled from a published reference plant design.`);
  b.internals((c) => F.liquid(c, 0, t.y0 + 0.02, 0, t.r, H * 0.9, 'water'));
}

// ----------------------------------------------------- process_water_center
/**
 * Process water tank with its circulation pumps and distribution header.
 * Volume follows the NREL basis (946 m3 at 451 555 kg/h process water).
 */
export function process_water_center(b, d) {
  const flow = d.num(['Process water flow rate', 'Flow rate'], 'massflow', 100000);
  const V = scaled(946, flow, 451555, 0.7, 60, 3000);
  const { D, H } = cylinderFromVolume(V, 1.0);
  const t = flatTank(b, { D, H, key: 'steel', roof: 'cone', band: 'svcWater', x: -2.5 });
  F.ladder(b, t.x, t.r, t.y0, t.yEave, 0);
  // inlets: RO water, RO make-up, recycled process water, make-up water
  b.restPorts('in', (k) => shellSite(t.x, 0, t.r, t.yEave - 0.5, WEST + (k - 1.5) * 0.45));
  // two circulation pumps on a skid, suction from the tank, common discharge header
  const px = t.x + t.r + 2.4;
  F.pad(b, 4.2, 5.2, 0.15, px, 0);
  const L = 1.9;
  const hy = 2.3;
  for (const s of [-1, 1]) {
    b.at({ x: px, y: 0.15, z: s * 1.3 }, () => {
      const p = F.pumpSet(b, L, { plinth: 0.12 });
      b.pipe([[t.x + t.r - px - 0.02, p.suction.y, 0], [p.suction.x, p.suction.y, 0]], p.rs, 'pipe');
      b.pipe([[p.discharge.x, p.discharge.y, p.discharge.z], [p.discharge.x, hy - 0.15, p.discharge.z], [p.discharge.x, hy - 0.15, -s * 1.3 + p.discharge.z * 0]], p.rd, 'pipe', { bend: 0.15 });
    });
  }
  const hxp = px - L * 0.3;
  b.pipe([[hxp, hy, -1.9], [hxp, hy, 1.9]], 0.14, 'svcWater');
  F.pipeSupport(b, hxp, hy, 1.75, 0.14, 'z');
  F.pipeSupport(b, hxp, hy, -1.75, 0.14, 'z');
  // outlets: RO-grade water, process water (header ends), excess water (tank overflow)
  b.port('out', [hxp, hy, 1.9], [0, 0, 1], { r: 0.14 });
  b.port('out', [hxp, hy, -1.9], [0, 0, -1], { r: 0.14 });
  b.restPorts('out', (k) => shellSite(t.x, 0, t.r, t.yEave - 0.4 - k * 0.4, EAST + 1.2));
  b.info = { volume: V, diameter: D, height: H };
  b.note(`The simulation gives only water flows for this unit. The tank volume (${Math.round(V)} m³) is an estimate scaled from a published reference plant design.`);
  b.internals((c) => F.liquid(c, t.x, t.y0 + 0.02, 0, t.r, H * 0.75, 'water'));
}

// ------------------------------------------------------------------ generic
/** Fallback for unknown kinds: a vertical process vessel on a skirt. */
export function generic(b, d) {
  const V = d.num(['Total volume', 'Volume', 'Vessel volume', 'Reactor volume'], 'volume', 14);
  const D = d.num('Diameter', 'length', 0) || Math.cbrt((4 * V) / (Math.PI * 2.5));
  const H = d.num(['Height', 'Length'], 'length', 0) || D * 2.5;
  const r = D / 2;
  const sk = clamp(D * 0.8, 0.8, 2.5);
  const db = G.headDepth(r, 'ellip');
  F.padRound(b, r + 0.4, 0.2);
  F.skirt(b, 0, 0, r, 0.2, 0.2 + sk + db);
  const yT = 0.2 + sk + db;
  const v = b.vessel(0, yT, 0, { r, h: H, key: 'steel' });
  const rn = clamp(D * 0.06, 0.07, 0.2);
  tankPorts(b, 0, 0, r, yT + H * 0.7, yT + H * 0.12, rn);
  F.manway(b, [0, yT + H * 0.3, r], [0, 0, 1], clamp(r * 0.35, 0.2, 0.3));
  if (H > 4) F.ladder(b, r * Math.sin(2.4), r * Math.cos(2.4), 0.2, yT + H, 2.4);
  b.nozzle([0, v.yTop - 0.02, 0], [0, 1, 0], rn * 0.8, 0.25);
  b.info = { diameter: D, height: H };
  b.note('There is no dedicated 3D model for this type of unit: a plain process vessel is drawn in its place.');
  b.internals((c) => F.liquid(c, 0, yT, 0, r, H * 0.5, 'water'));
}
