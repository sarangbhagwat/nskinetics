// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Shared plant fittings drawn on a `Builder`: foundations, supports,
// platforms, ladders, stairs, drives, small machines and buildings. Each
// function draws in the builder's current frame (metres, Y up).
//
// Angles follow the lathe convention: a = 0 points to +Z, a = PI/2 to +X.
import * as G from './primitives.js';

const { V } = G;
const TAU = Math.PI * 2;
export const dirOf = (a) => V(Math.sin(a), 0, Math.cos(a));

// ------------------------------------------------------------ foundations
/** Concrete slab centred at (x, z), top at height h. */
export function pad(b, w, d, h = 0.25, x = 0, z = 0) {
  b.box(x, 0, z, w, h, d, 'concrete');
  return h;
}

/** Round concrete foundation (ringwall / octagonal pier). */
export function padRound(b, r, h = 0.3, x = 0, z = 0) {
  b.cyl(x, 0, z, r, h, 'concrete', { seg: b.hi ? Math.max(16, b.seg(r)) : 12 });
  return h;
}

// --------------------------------------------------------------- supports
/** n pipe legs on a circle of radius r from y0 up to y1, with base plates. */
export function legs(b, x, z, r, n, y0, y1, legR = 0.08, key = 'steelDark') {
  for (let i = 0; i < n; i++) {
    const a = (i + 0.5) / n * TAU;
    const px = x + r * Math.sin(a), pz = z + r * Math.cos(a);
    b.cyl(px, y0, pz, legR, y1 - y0, key, { seg: 8 });
    b.box(px, y0, pz, legR * 3.2, 0.03, legR * 3.2, key);
  }
}

/** Cylindrical support skirt with base ring and a dark access opening. */
export function skirt(b, x, z, r, y0, y1, key = 'steel') {
  b.cyl(x, y0, z, r, y1 - y0, key, { open: true, shade: 0.92 });
  b.cyl(x, y0, z, r * 1.08, 0.06, 'steelDark');
  // access opening (drawn proud of the shell so it never z-fights)
  const a = -Math.PI / 4;
  const h = Math.min(1.0, (y1 - y0) * 0.5);
  b.at({ x: x + (r + 0.005) * Math.sin(a), y: y0 + 0.35, z: z + (r + 0.005) * Math.cos(a), ry: a }, () => {
    b.box(0, 0, 0, 0.55, h, 0.02, 'dark');
  });
}

/**
 * Saddle supports of a horizontal vessel whose axis runs along X at height
 * yc: steel saddles on concrete piers at each x of `xs`.
 */
export function saddles(b, xs, yc, z, r, opts = {}) {
  const w = opts.w ?? Math.max(0.18, r * 0.3);
  const half = r * 0.82;
  const base = opts.base ?? 0;                       // deck level the saddles stand on
  const pier = base > 0 ? 0 : Math.min(opts.pier ?? 0.3, Math.max(0.05, yc - r - 0.05));
  const n = 8;
  const outline = [[-half, base + pier], [half, base + pier]];
  const a0 = Math.asin(Math.min(1, half / r));
  for (let k = 0; k <= n; k++) {
    const a = a0 - (k / n) * 2 * a0;
    outline.push([r * Math.sin(a), yc - r * Math.cos(a)]);
  }
  for (const x of xs) {
    if (pier > 0.06) b.box(x, 0, z, w * 1.8, pier, half * 2.3, 'concrete');
    // prism outline is (z, y); rotate so its extrusion runs along X
    const g = G.prism(outline, w).rotateY(Math.PI / 2).translate(x, 0, z);
    b.add(g, opts.key ?? 'steelDark');
  }
}

/** Short pipe support: a post with a shoe under a pipe at (x, y, z). */
export function pipeSupport(b, x, y, z, r = 0.15, along = 'x') {
  b.box(x, 0, z, 0.3, 0.05, 0.3, 'concrete');
  b.box(x, 0.05, z, 0.1, Math.max(0.05, y - r - 0.1), 0.1, 'steelDark');
  const w = Math.max(0.3, r * 2.4);
  b.box(x, y - r - 0.05, z, along === 'x' ? 0.12 : w, 0.05, along === 'x' ? w : 0.12, 'steelDark');
}

// -------------------------------------------------------------- handrails
/** Handrail along a horizontal polyline at deck level y: posts, top and knee rail. */
export function handrail(b, pts, y, opts = {}) {
  const h = opts.h ?? 1.1;
  const pr = 0.025;
  for (let i = 0; i < pts.length - 1; i++) {
    const a = V(pts[i][0], y, pts[i][1]), c = V(pts[i + 1][0], y, pts[i + 1][1]);
    const len = a.distanceTo(c);
    if (len < 0.05) continue;
    const n = Math.max(1, Math.round(len / (b.hi ? 1.5 : 3)));
    for (let k = 0; k <= n; k++) {
      if (k === 0 && i > 0) continue;
      const p = a.clone().lerp(c, k / n);
      b.box(p.x, y, p.z, 0.05, h, 0.05, 'yellow');
    }
    b.rod(a.clone().setY(y + h), c.clone().setY(y + h), pr, 'yellow', { seg: 5 });
    if (b.hi) b.rod(a.clone().setY(y + h * 0.5), c.clone().setY(y + h * 0.5), pr * 0.8, 'yellow', { seg: 4 });
  }
}

/**
 * Circular service platform around a vessel axis at (x, z): grating deck
 * from rIn to rOut between angles a0..a1, with a handrail on the outside.
 * opts: {rail, brackets, openStart, openEnd}
 */
export function platformRing(b, x, y, z, rIn, rOut, a0, a1, opts = {}) {
  const t = 0.05;
  const full = a1 - a0 >= TAU - 1e-6;
  const seg = Math.max(4, Math.round(b.seg(rOut) * (a1 - a0) / TAU));
  b.lathe(x, y - t, z, [[rIn, 0], [rOut, 0], [rOut, t], [rIn, t], [rIn, 0]], 'galvanized',
    { seg, phiStart: a0, phiLength: a1 - a0, capEnds: !full, crease: 0.1 });
  // kick plate + support brackets back to the shell
  if (opts.brackets !== false) {
    const nb = Math.max(2, Math.round((a1 - a0) / 0.9));
    for (let k = 0; k <= nb; k++) {
      if (full && k === nb) break;
      const a = a0 + (k / nb) * (a1 - a0);
      const d = dirOf(a);
      b.rod([x + d.x * rIn, y - t - (rOut - rIn) * 0.7, z + d.z * rIn], [x + d.x * (rOut - 0.05), y - t, z + d.z * (rOut - 0.05)], 0.035, 'steelDark', { seg: 4 });
    }
  }
  if (opts.rail === false) return;
  const h = 1.1, rr = rOut - 0.04;
  const arcLen = (a1 - a0) * rr;
  const n = Math.max(2, Math.round(arcLen / (b.hi ? 1.4 : 2.8)));
  for (let k = 0; k <= n; k++) {
    if (full && k === n) break;
    const a = a0 + (k / n) * (a1 - a0);
    b.box(x + rr * Math.sin(a), y, z + rr * Math.cos(a), 0.05, h, 0.05, 'yellow', { ry: a });
  }
  b.arc(x, y + h, z, rr, a0, a1, 0.025, 'yellow', { capped: !full });
  if (b.hi) b.arc(x, y + h * 0.5, z, rr, a0, a1, 0.02, 'yellow', { seg: 4, capped: !full });
  if (!full) {
    for (const [a, open] of [[a0, opts.openStart], [a1, opts.openEnd]]) {
      if (open) continue;
      const d = dirOf(a);
      for (const hh of b.hi ? [h, h * 0.5] : [h]) {
        b.rod([x + d.x * (rIn + 0.05), y + hh, z + d.z * (rIn + 0.05)], [x + d.x * rr, y + hh, z + d.z * rr], 0.022, 'yellow', { seg: 4 });
      }
    }
  }
}

/** Rectangular grating platform with handrails on the named sides ('n','s','e','w' = -Z,+Z,+X,-X). */
export function platformRect(b, x0, z0, x1, z1, y, opts = {}) {
  const t = 0.06;
  const rails = opts.rails ?? 'nsew';
  b.box((x0 + x1) / 2, y - t, (z0 + z1) / 2, x1 - x0, t, z1 - z0, opts.key ?? 'galvanized');
  const i = 0.04;
  if (rails.includes('n')) handrail(b, [[x0 + i, z0 + i], [x1 - i, z0 + i]], y);
  if (rails.includes('s')) handrail(b, [[x0 + i, z1 - i], [x1 - i, z1 - i]], y);
  if (rails.includes('w')) handrail(b, [[x0 + i, z0 + i], [x0 + i, z1 - i]], y);
  if (rails.includes('e')) handrail(b, [[x1 - i, z0 + i], [x1 - i, z1 - i]], y);
}

/**
 * Vertical ladder standing at (x, z), facing outward along angle `a`, from
 * y0 to y1; a safety cage starts 2.3 m above the base (OSHA practice for
 * fixed ladders taller than ~6 m).
 */
export function ladder(b, x, z, y0, y1, a, opts = {}) {
  const height = y1 - y0;
  if (height < 0.6) return;
  const cage = opts.cage ?? height > 5;
  b.at({ x, z, ry: a }, () => {
    const hw = 0.23, off = 0.2;       // half width, stand-off from the wall
    for (const s of [-1, 1]) b.box(s * hw, y0, off, 0.05, height + (opts.extend ?? 1.0), 0.02, 'yellow');
    const step = b.hi ? 0.3 : 0.9;
    for (let y = y0 + 0.3; y < y1; y += step) b.rod([-hw, y, off], [hw, y, off], 0.014, 'yellow', { seg: 4 });
    for (let y = y0 + 0.5; y < y1; y += 2.5) {
      for (const s of [-1, 1]) b.rod([s * hw, y, 0], [s * hw, y, off], 0.015, 'steelDark', { seg: 4 });
    }
    if (cage && b.hi) {
      const R = 0.36, cy0 = y0 + 2.3;
      for (let y = cy0; y <= y1 + 0.9; y += 1.1) {
        b.add(G.arc(R, y, -Math.PI / 2, Math.PI / 2, 0.012, { seg: 4, steps: 6 }).translate(0, 0, off + 0.02), 'yellow');
      }
      for (const aa of [-1.2, -0.6, 0, 0.6, 1.2]) {
        b.box(R * Math.sin(aa), cy0, off + 0.02 + R * Math.cos(aa), 0.025, y1 + 0.9 - cy0, 0.008, 'yellow', { ry: aa });
      }
    }
  });
}

/** Straight stair flight from p0 (foot) to p1 (head), both [x, y, z]. */
export function stairs(b, p0, p1, width = 0.8) {
  const a = G.vec(p0), c = G.vec(p1);
  const run = Math.hypot(c.x - a.x, c.z - a.z), rise = c.y - a.y;
  const ang = Math.atan2(c.x - a.x, c.z - a.z);
  b.at({ x: a.x, y: a.y, z: a.z, ry: ang }, () => {
    for (const s of [-1, 1]) {
      b.rod([s * width / 2, 0, 0], [s * width / 2, rise, run], 0.06, 'steelDark', { seg: 4 });
      b.rod([s * width / 2, 1.0, 0], [s * width / 2, rise + 1.0, run], 0.022, 'yellow', { seg: 4 });
      const np = Math.max(1, Math.round(run / 1.6));
      for (let k = 0; k <= np; k++) {
        const u = k / np;
        b.box(s * width / 2, rise * u, run * u, 0.04, 1.0, 0.04, 'yellow');
      }
    }
    const n = Math.max(2, Math.round(rise / (b.hi ? 0.2 : 0.5)));
    for (let k = 1; k <= n; k++) {
      const u = (k - 0.5) / n;
      b.box(0, rise * u, run * u, width, 0.03, Math.min(0.28, run / n * 1.05), 'galvanized');
    }
  });
}

/**
 * Spiral stairway wrapped around a tank of radius r (API 650 style): treads
 * cantilevered from the shell, outer stringer and handrail, from y0 to y1
 * starting at angle a0. Returns the end angle.
 */
export function spiralStair(b, x, z, r, y0, y1, a0, opts = {}) {
  const width = opts.width ?? 0.75;
  const rise = y1 - y0;
  // 38 degree climb along the shell circumference
  const sweepAngle = (rise / Math.tan(38 * Math.PI / 180)) / (r + width / 2) * (opts.dir ?? 1);
  const ro = r + width;
  const turns = sweepAngle / TAU;
  const spt = b.hi ? 28 : 14;
  b.add(G.helix(ro, y0, y1, turns, 0.05, { a0, seg: 4, stepsPerTurn: spt }).translate(x, 0, z), 'steelDark');
  b.add(G.helix(ro, y0 + 1.05, y1 + 1.05, turns, 0.025, { a0, seg: 4, stepsPerTurn: spt }).translate(x, 0, z), 'yellow');
  const n = Math.max(3, Math.round(rise / (b.hi ? 0.2 : 0.6)));
  for (let k = 0; k < n; k++) {
    const u = (k + 0.5) / n;
    const a = a0 + u * sweepAngle;
    const rm = r + width / 2;
    b.box(x + rm * Math.sin(a), y0 + u * rise, z + rm * Math.cos(a), 0.26, 0.03, width, 'galvanized', { ry: a + Math.PI / 2 });
  }
  const np = Math.max(2, Math.round(Math.abs(sweepAngle) * ro / 1.8));
  for (let k = 0; k <= np; k++) {
    const u = k / np, a = a0 + u * sweepAngle;
    b.box(x + ro * Math.sin(a), y0 + u * rise, z + ro * Math.cos(a), 0.04, 1.05, 0.04, 'yellow');
  }
  return a0 + sweepAngle;
}

// ------------------------------------------------------------- structures
/**
 * Open steel structure: columns on a grid between (x0, z0) and (x1, z1),
 * beams at each level of `levels`, optional cross bracing.
 */
export function frame(b, x0, z0, x1, z1, levels, opts = {}) {
  const c = opts.col ?? 0.2;
  const top = levels[levels.length - 1];
  const nx = opts.nx ?? Math.max(1, Math.round((x1 - x0) / 6));
  const nz = opts.nz ?? Math.max(1, Math.round((z1 - z0) / 6));
  const xs = [], zs = [];
  for (let i = 0; i <= nx; i++) xs.push(x0 + (x1 - x0) * i / nx);
  for (let k = 0; k <= nz; k++) zs.push(z0 + (z1 - z0) * k / nz);
  const key = opts.key ?? 'steelDark';
  for (const x of xs) for (const z of zs) {
    if (opts.perimeter && x !== x0 && x !== x1 && z !== z0 && z !== z1) continue;
    b.box(x, 0, z, c, top, c, key);
    b.box(x, 0, z, c * 2, 0.04, c * 2, key);
  }
  for (const y of levels) {
    for (const z of zs) b.box((x0 + x1) / 2, y - c, z, x1 - x0 + c, c, c * 0.7, key);
    for (const x of xs) b.box(x, y - c, (z0 + z1) / 2, c * 0.7, c, z1 - z0 + c, key);
  }
  if (opts.brace !== false && b.hi) {
    const yb0 = 0.1, yb1 = levels[0] - c;
    for (const z of [z0, z1]) {
      b.rod([xs[0], yb0, z], [xs[1], yb1, z], 0.04, key, { seg: 4 });
      b.rod([xs[1], yb0, z], [xs[0], yb1, z], 0.04, key, { seg: 4 });
    }
  }
}

/**
 * Simple industrial building. opts: {roof: 'gable'|'mono'|'flat', key,
 * roofKey, layer, ghost, doors: [{side, w, h, x}], bands}. Returns roof top.
 */
export function building(b, x, z, w, d, h, opts = {}) {
  const key = opts.key ?? 'wall';
  const o = { layer: opts.layer, ghost: opts.ghost };
  b.box(x, 0, z, w, 0.15, d, 'concrete');
  b.box(x, 0.15, z, w - 0.1, h - 0.15, d - 0.1, key, o);
  const rise = opts.roof === 'flat' ? 0.25 : (opts.rise ?? Math.min(d * 0.18, 2.2));
  if (opts.roof === 'flat') {
    b.box(x, h, z, w + 0.2, rise, d + 0.2, opts.roofKey ?? 'roof', o);
  } else {
    const hw = d / 2 + 0.25;
    const outline = opts.roof === 'mono'
      ? [[-hw, 0], [hw, 0], [hw, 0.2], [-hw, rise + 0.2]]
      : [[-hw, 0], [hw, 0], [hw, 0.12], [0, rise + 0.12], [-hw, 0.12]];
    b.add(G.prism(outline, w + 0.4).rotateY(Math.PI / 2).translate(x, h, z), opts.roofKey ?? 'roof', o);
  }
  // doors and louvres sit proud of the wall (no coplanar faces)
  for (const door of opts.doors ?? []) {
    const dw = door.w ?? 3, dh = door.h ?? 3.5, off = door.off ?? 0;
    const k = door.key ?? 'dark';
    if (door.side === 's') b.box(x + off, door.y ?? 0.15, z + d / 2 - 0.03, dw, dh, 0.06, k, o);
    if (door.side === 'n') b.box(x + off, door.y ?? 0.15, z - d / 2 + 0.03, dw, dh, 0.06, k, o);
    if (door.side === 'e') b.box(x + w / 2 - 0.03, door.y ?? 0.15, z + off, 0.06, dh, dw, k, o);
    if (door.side === 'w') b.box(x - w / 2 + 0.03, door.y ?? 0.15, z + off, 0.06, dh, dw, k, o);
  }
  return h + rise;
}

/** Self-supporting steel stack with a top stiffening ring; returns its top y. */
export function stack(b, x, y0, z, r, h, opts = {}) {
  const key = opts.key ?? 'galvanized';
  const rTop = opts.rTop ?? r * 0.8;
  b.cyl(x, y0, z, r, h, key, { rTop, layer: opts.layer });
  b.cyl(x, y0, z, r * 1.25, Math.min(0.4, h * 0.03), 'steelDark', { rTop: r * 1.02 });
  b.torus(x, y0 + h - 0.05, z, rTop + 0.02, 0.04, 'steelDark');
  b.cyl(x, y0 + h - 0.02, z, rTop * 0.92, 0.03, 'dark');            // dark throat
  if (opts.band !== false && h > 8) {
    // aviation/warning band near the top
    b.cyl(x, y0 + h * 0.88, z, rTop + (r - rTop) * 0.12 + 0.012, h * 0.05, opts.bandKey ?? 'red', { open: true });
  }
  return y0 + h;
}

// ----------------------------------------------------------------- drives
/**
 * TEFC electric motor: shaft end at the frame origin, body along +X.
 * Use inside `b.along(pos, dir, ...)`.
 */
export function motor(b, r, len, opts = {}) {
  const key = opts.key ?? 'motor';
  const seg = b.seg(r);
  b.rod([0, 0, 0], [len * 0.08, 0, 0], r * 0.25, 'flange', { seg: 8 });                // shaft
  b.rod([len * 0.08, 0, 0], [len * 0.2, 0, 0], r * 0.82, key, { seg, r2: r });         // drive-end bell
  b.rod([len * 0.2, 0, 0], [len * 0.8, 0, 0], r, key, { seg });                        // stator frame
  b.rod([len * 0.8, 0, 0], [len, 0, 0], r * 1.04, 'dark', { seg });                    // fan cowl
  if (b.hi) {
    const nf = 10;                                                                    // cooling fins
    for (let i = 0; i < nf; i++) {
      const a = (i / nf) * TAU + 0.3;
      if (Math.sin(a) > 0.85) continue;                                               // terminal box sits there
      b.at({ x: len * 0.5, rx: a }, () => b.box(0, r * 0.98, 0, len * 0.56, r * 0.1, r * 0.06, key, { shade: 0.9 }));
    }
  }
  b.box(len * 0.5, r * 0.9, 0, len * 0.22, r * 0.45, r * 0.7, key, { shade: 0.85 });   // terminal box
  if (opts.feet !== false) {
    for (const s of [-1, 1]) b.box(len * 0.5, -r * 1.12, s * r * 0.7, len * 0.55, r * 0.22, r * 0.3, key, { shade: 0.8 });
  }
}

/**
 * End-suction centrifugal pump set on a common baseplate, total length L
 * along +X, centred on the frame origin, standing on y = 0.
 * Suction is axial at -X, discharge vertical on top of the volute.
 * Returns the nozzle geometry {suction, discharge, r, axisY} (frame coords).
 */
export function pumpSet(b, L, opts = {}) {
  const W = L * 0.36;
  const plinth = opts.plinth ?? 0.2;
  const yA = plinth + 0.08 + L * 0.2;                 // shaft axis height
  const rv = L * 0.16;                                // volute radius
  const rm = L * 0.12;                                // motor radius
  const rs = L * 0.07, rd = L * 0.055;                // suction / discharge nozzle radii
  if (plinth > 0) b.box(0, 0, 0, L * 1.05, plinth, W * 1.25, 'concrete');
  b.box(0, plinth, 0, L, 0.08, W, 'steelDark');       // fabricated baseplate
  const xv = -L * 0.3;                                // volute plane
  const key = opts.key ?? 'steel';
  // volute casing: a snail-shell disc with a tangential, upward discharge
  b.rod([xv - L * 0.06, yA, 0], [xv + L * 0.06, yA, 0], rv, key);
  b.rod([xv - L * 0.075, yA, 0], [xv - L * 0.06, yA, 0], rv * 0.9, key, { r2: rv });
  b.rod([xv + L * 0.06, yA, 0], [xv + L * 0.09, yA, 0], rv * 0.75, key);              // back cover
  b.rod([xv, yA, rv * 0.45], [xv, yA + rv * 1.25, rv * 0.45], rd * 1.05, key);        // discharge neck
  const discharge = b.nozzle([xv, yA + rv * 1.25, rv * 0.45], [0, 1, 0], rd, L * 0.08);
  const suction = b.nozzle([xv - L * 0.075, yA, 0], [-1, 0, 0], rs, L * 0.12);
  b.box(xv, plinth + 0.08, 0, L * 0.1, yA - rv * 0.7 - plinth - 0.08, rv * 1.1, key, { shade: 0.85 });   // casing foot
  // bearing frame, coupling guard, motor
  b.rod([xv + L * 0.09, yA, 0], [xv + L * 0.27, yA, 0], rv * 0.42, key, { shade: 0.9 });
  b.box(xv + L * 0.2, plinth + 0.08, 0, L * 0.08, yA - plinth - 0.08 - rv * 0.3, rv * 0.7, key, { shade: 0.85 });
  const xc = xv + L * 0.27;
  b.at({ x: xc + L * 0.065, y: yA - rv * 0.5, z: 0 }, () => {
    // coupling guard: a yellow half-barrel over the shaft
    b.lathe(0, 0, 0, [[0, -L * 0.065], [rv * 0.5, -L * 0.065], [rv * 0.5, L * 0.065], [0, L * 0.065]], 'yellow',
      { axis: 'x', seg: 8 });
  });
  const xm = xc + L * 0.13;
  b.along([xm, yA, 0], [1, 0, 0], () => motor(b, rm, L / 2 - xm, { feet: false }));
  b.box(xm + (L / 2 - xm) * 0.5, plinth + 0.08, 0, (L / 2 - xm) * 0.6, yA - rm * 0.95 - plinth - 0.08, rm * 1.5, 'motor', { shade: 0.8 });
  return { suction, discharge, rs, rd, axisY: yA, top: yA + rv * 1.25 + L * 0.08 };
}

/**
 * Manual gate valve on a pipe of radius r at `pos`, pipe axis along `dir`,
 * handwheel pointing along `up`.
 */
export function valve(b, pos, dir, r, opts = {}) {
  b.along(pos, dir, () => {
    const L = r * 3.2;
    b.rod([-L / 2, 0, 0], [L / 2, 0, 0], r * 1.25, opts.key ?? 'steelDark');
    b.flange([-L / 2, 0, 0], [1, 0, 0], r);
    b.flange([L / 2, 0, 0], [1, 0, 0], r);
    b.rod([0, 0, 0], [0, r * 2.6, 0], r * 0.55, opts.key ?? 'steelDark');             // bonnet
    b.rod([0, r * 2.6, 0], [0, r * 4.2, 0], r * 0.14, 'flange', { seg: 6 });          // stem
    if (opts.actuator) {
      // pneumatic diaphragm actuator of a control valve
      b.lathe(0, r * 4.0, 0, [[0, 0], [r * 1.2, 0], [r * 2.4, r * 0.5], [r * 2.4, r * 0.8], [r * 1.2, r * 1.4], [0, r * 1.4]],
        opts.actuatorKey ?? 'red', { seg: 14 });
      b.box(r * 0.9, r * 2.4, 0, r * 0.8, r * 1.2, r * 0.6, 'galvanized');            // positioner
    } else {
      b.torus(0, r * 4.2, 0, r * 1.5, r * 0.12, opts.wheelKey ?? 'red', { seg: 12 });
      b.rod([-r * 1.5, r * 4.2, 0], [r * 1.5, r * 4.2, 0], r * 0.08, opts.wheelKey ?? 'red', { seg: 4 });
      b.rod([0, r * 4.2, -r * 1.5], [0, r * 4.2, r * 1.5], r * 0.08, opts.wheelKey ?? 'red', { seg: 4 });
    }
  });
}

/** Round manway with cover and davit hinge at `pos` on a surface, facing `dir`. */
export function manway(b, pos, dir, r = 0.3) {
  const p = G.vec(pos), d = G.vec(dir).clone().normalize();
  b.rod(p.clone().addScaledVector(d, -0.05), p.clone().addScaledVector(d, 0.18), r, 'pipe');
  b.rod(p.clone().addScaledVector(d, 0.18), p.clone().addScaledVector(d, 0.25), r * 1.25, 'flange');
  if (b.hi) b.rod(p.clone().addScaledVector(d, 0.25), p.clone().addScaledVector(d, 0.33), r * 0.12, 'flange', { seg: 6 });
}

/**
 * Agitator drive on top of a vessel: stool, gearbox and vertical motor.
 * Stands at (x, y, z); `s` is its overall scale (m). Returns its top y.
 */
export function agitatorDrive(b, x, y, z, s) {
  b.cyl(x, y, z, s * 0.32, s * 0.35, 'steelDark', { rTop: s * 0.24 });       // mounting stool
  b.box(x, y + s * 0.35, z, s * 0.6, s * 0.4, s * 0.6, 'gear');             // gear reducer
  b.along([x, y + s * 0.75, z], [0, 1, 0], () => motor(b, s * 0.22, s * 0.85, { feet: false }));
  return y + s * 1.6;
}

/**
 * Impeller + shaft drawn in a rotor frame (origin on the shaft axis).
 * kind: 'hydrofoil' (3 pitched blades, axial flow, low shear: the usual
 * choice for blending and fermentation) or 'rushton' (6-blade disc turbine,
 * radial flow: gas dispersion).
 */
export function impeller(rb, y, d, kind = 'hydrofoil') {
  const r = d / 2;
  rb.cyl(0, y - d * 0.04, 0, d * 0.07, d * 0.08, 'stainless', { seg: 10 });
  if (kind === 'rushton') {
    rb.cyl(0, y - 0.01, 0, r * 0.7, 0.02, 'stainless', { seg: 18 });
    for (let i = 0; i < 6; i++) {
      const a = (i / 6) * TAU;
      rb.at({ ry: a }, () => rb.box(0, y - d * 0.1, r * 0.8, 0.02, d * 0.2, r * 0.42, 'stainless'));
    }
  } else {
    for (let i = 0; i < 3; i++) {
      const a = (i / 3) * TAU;
      rb.at({ ry: a }, () => rb.at({ z: r * 0.55, y, rz: 0.5 }, () => rb.box(0, -0.01, 0, d * 0.2, 0.02, r * 0.9, 'stainless')));
    }
  }
}

/**
 * Auxiliary shell-and-tube exchanger body (condensers, reboilers,
 * intercoolers): axis along +X from x0, centreline (y, z), shell radius r,
 * length L. Channel with a flat bolted cover at the x0 end, dished shell
 * cover at the other. Layer follows opts.layer.
 */
export function exchangerBody(b, x0, y, z, r, L, opts = {}) {
  const key = opts.key ?? 'steel';
  const hk = opts.headKey ?? key;
  const ch = Math.min(L * 0.14, r * 1.6);                    // channel length
  const o = { layer: opts.layer, shade: opts.shade };
  b.rod([x0 + ch, y, z], [x0 + L - ch, y, z], r, key, o);
  // front end: channel barrel closed by a flat bolted cover (removed to clean the tubes)
  const tc = Math.min(ch * 0.18, 0.12);
  b.rod([x0 + tc, y, z], [x0 + ch, y, z], r * 0.97, hk, { ...o, shade: 0.95 });
  b.rod([x0, y, z], [x0 + tc, y, z], r * 1.14, 'flange', o);
  // rear end: shell cover with a dished head
  b.rod([x0 + L - ch, y, z], [x0 + L - ch * 0.5, y, z], r * 0.97, hk, { ...o, shade: 0.95 });
  b.rod([x0 + L - ch * 0.5, y, z], [x0 + L - ch * 0.16, y, z], r * 0.97, hk, { ...o, shade: 0.95, r2: r * 0.8 });
  b.rod([x0 + L - ch * 0.16, y, z], [x0 + L, y, z], r * 0.8, hk, { ...o, shade: 0.95, r2: r * 0.3 });
  for (const xa of [x0 + ch, x0 + L - ch]) b.flange([xa, y, z], [1, 0, 0], r * 0.68);   // girth flanges (~1.15 r)
  return { ch };
}

/** Rectangular duct between two points (cross-section w x h). */
export function duct(b, p0, p1, w, h, key = 'galvanized', opts = {}) {
  const a = G.vec(p0), c = G.vec(p1);
  const len = a.distanceTo(c);
  b.along(a, c.clone().sub(a), () => b.box(len / 2, -h / 2, 0, len, h, w, key, opts));
}

/** Vertical level gauge (sight strip) on a vessel wall at angle a. */
export function levelGauge(b, x, z, r, y0, y1, a) {
  const d = dirOf(a);
  const px = x + d.x * (r + 0.12), pz = z + d.z * (r + 0.12);
  b.cyl(px, y0, pz, 0.035, y1 - y0, 'dark', { seg: 6 });
  for (const y of [y0 + 0.05, y1 - 0.05]) b.rod([x + d.x * r, y, z + d.z * r], [px, y, pz], 0.025, 'pipe', { seg: 5 });
  return V(px, y0, pz);
}

/** A body of liquid in a vertical cylinder (cutaway): radius r, from y0, depth h. */
export function liquid(c, x, y0, z, r, h, key = 'water', alpha = 0.62) {
  if (h <= 0.01) return;
  c.cyl(x, y0, z, r * 0.985, h, key, { layer: 'glass', alpha, seg: c.seg(r) });
}

/**
 * What a storage vessel holds, guessed from its stream and unit names: the
 * colour of its service band and of the liquid shown in the cutaway.
 * Colour is a secondary cue only; the fittings differ too.
 */
export function serviceOf(unit) {
  const text = [unit?.id, unit?.name, unit?.line, unit?.cls, ...(unit?.ins ?? []), ...(unit?.outs ?? [])]
    .filter(Boolean).join(' ').toLowerCase();
  if (/isobutanol/.test(text)) return { band: 'svcSolvent', liquid: 'organic', volatile: true, name: 'isobutanol' };
  if (/denatur|gasoline/.test(text)) return { band: 'svcGas', liquid: 'organic', volatile: true, name: 'denaturant' };
  if (/ethanol/.test(text)) return { band: 'svcProduct', liquid: 'svcProduct', volatile: true, name: 'ethanol' };
  if (/fire/.test(text)) return { band: 'red', liquid: 'water', name: 'fire water' };
  if (/acid|ammonia|lime|naocl|caustic|bisulfite|cip|chem/.test(text)) return { band: 'svcChem', liquid: 'svcChem', name: 'chemical' };
  if (/amylase|enzyme|yeast/.test(text)) return { band: 'svcChem', liquid: 'slurry', name: 'enzyme' };
  if (/water|condensate/.test(text)) return { band: 'svcWater', liquid: 'water', name: 'water' };
  if (/oil/.test(text)) return { band: 'svcSolvent', liquid: 'organic', name: 'oil' };
  return { band: null, liquid: 'broth', name: 'process' };
}
