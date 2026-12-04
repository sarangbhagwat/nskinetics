// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Pure geometry primitives of the equipment library. Every function returns a
// BufferGeometry with `position` and `normal` only (indexed or not), in
// metres, ready to be placed and merged by `Builder` (builder.js). Nothing
// here knows about materials, units or the scene.
import * as THREE from 'three';

const V = (x = 0, y = 0, z = 0) => new THREE.Vector3(x, y, z);
const UP = V(0, 1, 0);

/** Accept a Vector3 or an [x, y, z] array. */
export function vec(p) {
  return p.isVector3 ? p : V(p[0], p[1], p[2]);
}

function strip(g) {
  g.deleteAttribute('uv');
  return g;
}

/** Box with its base centre at the origin. */
export function box(w, h, d) {
  return strip(new THREE.BoxGeometry(w, h, d).translate(0, h / 2, 0));
}

/** Vertical cylinder / cone frustum with its base centre at the origin. */
export function cylinder(rBottom, rTop, h, seg = 16, open = false) {
  return strip(new THREE.CylinderGeometry(rTop, rBottom, h, seg, 1, open).translate(0, h / 2, 0));
}

/** Capped cylinder between two points. */
export function rod(p1, p2, r, seg = 8, open = false, r2 = r) {
  const a = vec(p1), b = vec(p2);
  const d = b.clone().sub(a);
  const len = d.length() || 1e-6;
  const g = new THREE.CylinderGeometry(r2, r, len, seg, 1, open);
  g.translate(0, len / 2, 0);
  g.applyQuaternion(new THREE.Quaternion().setFromUnitVectors(UP, d.multiplyScalar(1 / len)));
  g.translate(a.x, a.y, a.z);
  return strip(g);
}

export function sphere(r, seg = 12) {
  return strip(new THREE.SphereGeometry(r, seg, Math.max(6, Math.round(seg * 0.6))));
}

/** Torus lying in the XZ plane (axis = Y). */
export function torus(R, r, seg = 24, tube = 6) {
  return strip(new THREE.TorusGeometry(R, r, tube, seg).rotateX(Math.PI / 2));
}

/**
 * Surface of revolution about +Y of a profile [[r, y], ...].
 *
 * The profile is walked with the OUTSIDE on its right (a closed vessel goes
 * axis-bottom -> out -> up -> axis-top). Unlike THREE.LatheGeometry, corners
 * sharper than `crease` keep hard normals, so a flat head meets its shell
 * with a crisp edge while a dished head stays smooth.
 *
 * `phiStart`/`phiLength` open the surface (cutaways, platforms); `capEnds`
 * then closes the two meridian cuts for convex, closed profiles.
 */
export function lathe(profile, seg = 24, opts = {}) {
  const { phiStart = 0, phiLength = Math.PI * 2, capEnds = false, crease = 0.5 } = opts;
  const full = phiLength >= Math.PI * 2 - 1e-6;
  const n = profile.length;
  // Per-segment normals in the (r, y) half-plane.
  const segN = [];
  for (let j = 0; j < n - 1; j++) {
    const dr = profile[j + 1][0] - profile[j][0];
    const dy = profile[j + 1][1] - profile[j][1];
    const l = Math.hypot(dr, dy) || 1;
    segN.push([dy / l, -dr / l]);
  }
  // Rings: one per profile point, duplicated at creases.
  const rings = [];                     // {r, y, nr, ny}
  const segRing = [];                   // for each profile segment: [ringStart, ringEnd]
  for (let j = 0; j < n - 1; j++) {
    const a = segN[j];
    let start;
    const prev = j > 0 ? segN[j - 1] : null;
    if (prev && Math.acos(Math.min(1, Math.max(-1, prev[0] * a[0] + prev[1] * a[1]))) <= crease) {
      // smooth joint: average the normal on the shared ring
      const shared = rings[rings.length - 1];
      const nr = shared.nr + a[0], ny = shared.ny + a[1];
      const l = Math.hypot(nr, ny) || 1;
      shared.nr = nr / l; shared.ny = ny / l;
      start = rings.length - 1;
    } else {
      rings.push({ r: profile[j][0], y: profile[j][1], nr: a[0], ny: a[1] });
      start = rings.length - 1;
    }
    rings.push({ r: profile[j + 1][0], y: profile[j + 1][1], nr: a[0], ny: a[1] });
    segRing.push([start, rings.length - 1]);
  }
  const cols = seg + 1;
  const pos = [], nor = [], idx = [];
  for (const ring of rings) {
    for (let i = 0; i <= seg; i++) {
      const phi = phiStart + (i / seg) * phiLength;
      const s = Math.sin(phi), c = Math.cos(phi);
      pos.push(ring.r * s, ring.y, ring.r * c);
      nor.push(ring.nr * s, ring.ny, ring.nr * c);
    }
  }
  for (const [ra, rb] of segRing) {
    const r0 = rings[ra].r, r1 = rings[rb].r;
    for (let i = 0; i < seg; i++) {
      const a = ra * cols + i, b = ra * cols + i + 1, c = rb * cols + i + 1, d = rb * cols + i;
      if (r0 > 1e-9) idx.push(a, b, c);
      if (r1 > 1e-9) idx.push(a, c, d);
    }
  }
  if (!full && capEnds) {
    // Fan-triangulate the profile polygon on both meridian planes.
    for (const [phi, flip] of [[phiStart, true], [phiStart + phiLength, false]]) {
      const s = Math.sin(phi), c = Math.cos(phi);
      const nx = flip ? -c : c, nz = flip ? s : -s;      // tangent direction, pointing out of the solid
      const base = pos.length / 3;
      for (const [r, y] of profile) { pos.push(r * s, y, r * c); nor.push(nx, 0, nz); }
      for (let j = 1; j < n - 1; j++) {
        if (flip) idx.push(base, base + j, base + j + 1);
        else idx.push(base, base + j + 1, base + j);
      }
    }
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3));
  g.setAttribute('normal', new THREE.Float32BufferAttribute(nor, 3));
  g.setIndex(idx);
  return g;
}

/**
 * Ribbon of width `t` along a lathe profile on the meridian plane `phi`,
 * pointing inwards: the visible wall thickness of a sectioned shell.
 */
export function profileRim(profile, phi, t) {
  const s = Math.sin(phi), c = Math.cos(phi);
  const pos = [], idx = [];
  for (const [r, y] of profile) {
    const ri = Math.max(0, r - t);
    pos.push(r * s, y, r * c, ri * s, y, ri * c);
  }
  for (let j = 0; j < profile.length - 1; j++) {
    const a = 2 * j;
    idx.push(a, a + 1, a + 3, a, a + 3, a + 2);
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3));
  g.setIndex(idx);
  g.computeVertexNormals();
  return g;
}

// ---------------------------------------------------------- vessel profiles
/** Head profile points from the tangent line outward->axis. kind: ellip | dish | hemi | cone | flat. */
function headPoints(r, kind, depth, steps) {
  const pts = [];
  if (kind === 'flat' || depth <= 1e-6) return [[0, 0]];
  if (kind === 'cone') return [[0, depth]];
  for (let k = 1; k <= steps; k++) {
    const t = (k / steps) * Math.PI / 2;
    pts.push([r * Math.cos(t), depth * Math.sin(t)]);
  }
  pts[pts.length - 1][0] = 0;
  return pts;
}

/** Default head depth for a head kind (2:1 ellipsoidal, torispherical, ...). */
export function headDepth(r, kind) {
  switch (kind) {
    case 'ellip': return r * 0.5;          // 2:1 semi-ellipsoidal (ASME)
    case 'dish': return r * 0.34;          // torispherical, approximated by a flat ellipse
    case 'hemi': return r;
    case 'cone': return r * 0.6;
    default: return 0;
  }
}

/**
 * Closed profile of a cylindrical vessel standing on y = 0 (bottom tangent
 * line) with straight height `h`; the bottom head hangs below 0.
 * top/bottom: {kind, depth?, r?} where `r` truncates a cone (outlet radius).
 */
export function vesselProfile(r, h, top = { kind: 'ellip' }, bottom = { kind: 'ellip' }, steps = 6) {
  const db = bottom.depth ?? headDepth(r, bottom.kind);
  const dt = top.depth ?? headDepth(r, top.kind);
  const p = [];
  // bottom head: axis -> tangent line
  if (bottom.kind === 'cone' && bottom.r) {
    p.push([0, -db], [bottom.r, -db]);
  } else {
    const hp = headPoints(r, bottom.kind, db, steps).reverse();
    for (const [rr, yy] of hp) p.push([rr, -yy]);
  }
  p.push([r, 0], [r, h]);
  if (top.kind === 'cone' && top.r) {
    p.push([top.r, h + dt], [0, h + dt]);
  } else {
    for (const [rr, yy] of headPoints(r, top.kind, dt, steps)) p.push([rr, h + yy]);
  }
  return p;
}

// --------------------------------------------------------------- sweeps
/**
 * Tube through a list of frames [{p, n, b}] (centre, normal, binormal).
 * The building block of pipes, handrails and coils.
 */
export function sweep(frames, r, seg = 8, capped = true) {
  const pos = [], nor = [], idx = [];
  const cols = seg + 1;
  for (const f of frames) {
    const rr = f.r ?? r;
    for (let i = 0; i <= seg; i++) {
      const a = (i / seg) * Math.PI * 2;
      const cx = Math.cos(a), sx = Math.sin(a);
      const nx = f.n.x * cx + f.b.x * sx, ny = f.n.y * cx + f.b.y * sx, nz = f.n.z * cx + f.b.z * sx;
      pos.push(f.p.x + nx * rr, f.p.y + ny * rr, f.p.z + nz * rr);
      nor.push(nx, ny, nz);
    }
  }
  for (let k = 0; k < frames.length - 1; k++) {
    for (let i = 0; i < seg; i++) {
      const a = k * cols + i, b = a + 1, c = (k + 1) * cols + i + 1, d = (k + 1) * cols + i;
      idx.push(a, b, c, a, c, d);
    }
  }
  if (capped && frames.length > 1) {
    for (const [f, sign] of [[frames[0], -1], [frames[frames.length - 1], 1]]) {
      const t = f.n.clone().cross(f.b).multiplyScalar(sign);
      const base = pos.length / 3;
      const rr = f.r ?? r;
      pos.push(f.p.x, f.p.y, f.p.z); nor.push(t.x, t.y, t.z);
      for (let i = 0; i <= seg; i++) {
        const a = (i / seg) * Math.PI * 2;
        const cx = Math.cos(a), sx = Math.sin(a);
        pos.push(f.p.x + (f.n.x * cx + f.b.x * sx) * rr, f.p.y + (f.n.y * cx + f.b.y * sx) * rr,
          f.p.z + (f.n.z * cx + f.b.z * sx) * rr);
        nor.push(t.x, t.y, t.z);
      }
      for (let i = 0; i < seg; i++) {
        if (sign > 0) idx.push(base, base + 1 + i, base + 2 + i);
        else idx.push(base, base + 2 + i, base + 1 + i);
      }
    }
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3));
  g.setAttribute('normal', new THREE.Float32BufferAttribute(nor, 3));
  g.setIndex(idx);
  return g;
}

function perpendicular(d) {
  const ref = Math.abs(d.y) < 0.9 ? UP : V(1, 0, 0);
  return ref.clone().cross(d).normalize();
}

/**
 * Pipe along a polyline with long-radius elbows at the corners.
 * points: [[x,y,z] | Vector3]; `bend` is the elbow radius (default 1.5 D,
 * the long-radius elbow of ASME B16.9), clipped where legs are short.
 */
export function pipe(points, r, opts = {}) {
  const { seg = 8, bend = r * 3, steps = 4, capped = true } = opts;
  const pts = points.map(vec);
  const frames = [];
  let n = null, b = null;
  const push = (p, d) => {
    if (!n) { n = perpendicular(d); b = d.clone().cross(n).normalize(); }
    frames.push({ p: p.clone(), n: n.clone(), b: b.clone() });
  };
  for (let i = 0; i < pts.length; i++) {
    const p = pts[i];
    if (i === 0) { push(p, pts[1].clone().sub(p).normalize()); continue; }
    if (i === pts.length - 1) { push(p, p.clone().sub(pts[i - 1]).normalize()); continue; }
    const d1 = p.clone().sub(pts[i - 1]);
    const d2 = pts[i + 1].clone().sub(p);
    const l1 = d1.length(), l2 = d2.length();
    d1.normalize(); d2.normalize();
    const cos = Math.min(1, Math.max(-1, d1.dot(d2)));
    const theta = Math.acos(cos);
    if (theta < 0.02 || l1 < 1e-6 || l2 < 1e-6) { push(p, d1); continue; }
    // tangent length of the elbow, clipped to 45 % of the adjacent legs
    let R = bend;
    let t = R * Math.tan(theta / 2);
    const tMax = 0.45 * Math.min(l1, l2);
    if (t > tMax) { t = tMax; R = t / Math.tan(theta / 2); }
    const u = d2.clone().addScaledVector(d1, -cos).normalize();      // towards the elbow centre
    const start = p.clone().addScaledVector(d1, -t);
    const centre = start.clone().addScaledVector(u, R);
    const axis = d1.clone().cross(u).normalize();
    const n0 = n.clone(), b0 = b.clone();
    for (let k = 0; k <= steps; k++) {
      const a = (k / steps) * theta;
      const pos = centre.clone().addScaledVector(u, -R * Math.cos(a)).addScaledVector(d1, R * Math.sin(a));
      const q = new THREE.Quaternion().setFromAxisAngle(axis, a);
      n = n0.clone().applyQuaternion(q); b = b0.clone().applyQuaternion(q);
      frames.push({ p: pos, n: n.clone(), b: b.clone() });
    }
  }
  return sweep(frames, r, seg, capped);
}

/** Tube along a horizontal circular arc (handrails, ring headers, spargers). */
export function arc(R, y, a0, a1, r, opts = {}) {
  const { seg = 6, steps = Math.max(3, Math.ceil(Math.abs(a1 - a0) / 0.26)), capped = true } = opts;
  const frames = [];
  const by = a1 >= a0 ? -1 : 1;          // keeps n x b along the direction of travel
  for (let k = 0; k <= steps; k++) {
    const a = a0 + (k / steps) * (a1 - a0);
    const s = Math.sin(a), c = Math.cos(a);
    frames.push({ p: V(R * s, y, R * c), n: V(s, 0, c), b: V(0, by, 0) });
  }
  return sweep(frames, r, seg, capped);
}

/** Helical tube about +Y (coils, spiral stair stringers). */
export function helix(R, y0, y1, turns, r, opts = {}) {
  const { seg = 6, stepsPerTurn = 20, a0 = 0 } = opts;
  const steps = Math.max(4, Math.ceil(Math.abs(turns) * stepsPerTurn));
  const frames = [];
  for (let k = 0; k <= steps; k++) {
    const u = k / steps;
    const a = a0 + u * turns * Math.PI * 2;
    const s = Math.sin(a), c = Math.cos(a);
    frames.push({ p: V(R * s, y0 + u * (y1 - y0), R * c), n: V(s, 0, c), b: V(0, turns >= 0 ? -1 : 1, 0) });
  }
  return sweep(frames, r, seg, true);
}

// ----------------------------------------------------------------- solids
/**
 * Rectangular frustum (hoppers, hoods, pyramid roofs): bottom w0 x d0 at
 * y = 0, top w1 x d1 at y = h, optionally shifted by (ox, oz). Closed.
 */
export function frustum(w0, d0, w1, d1, h, ox = 0, oz = 0) {
  const b = [[-w0 / 2, 0, -d0 / 2], [w0 / 2, 0, -d0 / 2], [w0 / 2, 0, d0 / 2], [-w0 / 2, 0, d0 / 2]];
  const t = [[ox - w1 / 2, h, oz - d1 / 2], [ox + w1 / 2, h, oz - d1 / 2], [ox + w1 / 2, h, oz + d1 / 2], [ox - w1 / 2, h, oz + d1 / 2]];
  const pos = [];
  const quad = (a, b2, c, d) => { pos.push(...a, ...b2, ...c, ...a, ...c, ...d); };
  quad(b[3], b[2], b[1], b[0]);
  quad(t[0], t[1], t[2], t[3]);
  for (let i = 0; i < 4; i++) {
    const j = (i + 1) % 4;
    quad(b[i], b[j], t[j], t[i]);
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3));
  g.computeVertexNormals();
  return fixWinding(g);
}

/** Flip triangles whose normal points towards the centroid (convex solids only). */
function fixWinding(g) {
  const p = g.getAttribute('position');
  const c = V();
  for (let i = 0; i < p.count; i++) c.add(V(p.getX(i), p.getY(i), p.getZ(i)));
  c.multiplyScalar(1 / p.count);
  const a = V(), b = V(), d = V(), nrm = V(), mid = V();
  for (let i = 0; i < p.count; i += 3) {
    a.fromBufferAttribute(p, i); b.fromBufferAttribute(p, i + 1); d.fromBufferAttribute(p, i + 2);
    nrm.copy(b).sub(a).cross(d.clone().sub(a));
    mid.copy(a).add(b).add(d).multiplyScalar(1 / 3).sub(c);
    if (nrm.dot(mid) < 0) {
      p.setXYZ(i + 1, d.x, d.y, d.z); p.setXYZ(i + 2, b.x, b.y, b.z);
    }
  }
  g.computeVertexNormals();
  return g;
}

/**
 * Prism: a 2D outline [[x, y], ...] (in the XY plane, counter-clockwise)
 * extruded along +Z by `depth`, centred on Z. Volutes, gables, chutes.
 */
export function prism(outline, depth, holes = []) {
  const shape = new THREE.Shape(outline.map(([x, y]) => new THREE.Vector2(x, y)));
  for (const h of holes) shape.holes.push(new THREE.Path(h.map(([x, y]) => new THREE.Vector2(x, y))));
  const g = new THREE.ExtrudeGeometry(shape, { depth, bevelEnabled: false, curveSegments: 4 });
  g.translate(0, 0, -depth / 2);
  return strip(g);
}

/** Flat plate from a 2D outline lying in the XZ plane at y = 0 (double-sided use). */
export function plate(outline, thickness = 0.02) {
  const g = prism(outline.map(([x, z]) => [x, -z]), thickness);
  g.rotateX(-Math.PI / 2);          // XY -> XZ, extrusion -> +Y
  return g;
}

/**
 * Slice of a horizontal cylinder (axis along X, length L, centred on the
 * origin) between the heights y0..y1 measured from its axis: the liquid in a
 * horizontal drum, a weir plate.
 */
export function segmentSlab(r, y0, y1, L, n = 10) {
  const pts = [];
  const half = (y) => Math.sqrt(Math.max(1e-6, r * r - y * y));
  for (let k = 0; k <= n; k++) { const y = y0 + (k / n) * (y1 - y0); pts.push([half(y), y]); }
  for (let k = n; k >= 0; k--) { const y = y0 + (k / n) * (y1 - y0); pts.push([-half(y), y]); }
  return prism(pts, L).rotateY(Math.PI / 2);
}

/** Outline of a circle with a chord segment removed (a tray deck with its downcomer). */
export function chordDisc(r, chordX, n = 28) {
  // keep x <= chordX
  const a = Math.acos(Math.max(-1, Math.min(1, chordX / r)));
  const pts = [];
  for (let k = 0; k <= n; k++) {
    const t = a + (k / n) * (Math.PI * 2 - 2 * a);
    pts.push([r * Math.cos(t), r * Math.sin(t)]);
  }
  return pts;
}

export { V, UP };
