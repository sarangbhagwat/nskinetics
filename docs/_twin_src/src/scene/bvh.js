// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// A small bounding-volume hierarchy over the triangles of one piece of
// equipment, for picking. The equipment library merges a unit into a few
// large meshes (a battery of 24 fermentors is one of them), and testing a ray
// against every triangle of such a mesh costs tens of milliseconds; with the
// tree it is a few hundredths. Built on first use, in world space, from what
// is visible at that moment.
import * as THREE from 'three';

const LEAF = 6;                    // triangles in a leaf
const _m = new THREE.Matrix4(), _a = new THREE.Vector3(), _b = new THREE.Vector3(), _c = new THREE.Vector3();

/** Is the object drawn (itself and every parent up to `root` visible)? */
function shown(object, root) {
  for (let o = object; o; o = o.parent) {
    if (!o.visible) return false;
    if (o === root) break;
  }
  return true;
}

/**
 * World-space triangles of the visible, pickable meshes below `root`:
 * Float32Array, nine numbers a triangle.
 */
export function collectTriangles(root) {
  root.updateWorldMatrix(true, true);
  const parts = [];
  let total = 0;
  root.traverse((o) => {
    if (!o.isMesh || o.userData.noPick || !shown(o, root)) return;
    const pos = o.geometry?.getAttribute?.('position');
    if (!pos) return;
    const index = o.geometry.index;
    const n = Math.floor((index ? index.count : pos.count) / 3);
    const copies = o.isInstancedMesh ? o.count : 1;
    if (n > 0 && copies > 0) { parts.push({ o, pos, index, n, copies }); total += n * copies; }
  });
  const tris = new Float32Array(total * 9);
  let k = 0;
  for (const { o, pos, index, n, copies } of parts) {
    for (let c = 0; c < copies; c++) {
      if (o.isInstancedMesh) { o.getMatrixAt(c, _m); _m.premultiply(o.matrixWorld); } else _m.copy(o.matrixWorld);
      for (let t = 0; t < n; t++) {
        const i0 = index ? index.getX(3 * t) : 3 * t, i1 = index ? index.getX(3 * t + 1) : 3 * t + 1, i2 = index ? index.getX(3 * t + 2) : 3 * t + 2;
        _a.fromBufferAttribute(pos, i0).applyMatrix4(_m);
        _b.fromBufferAttribute(pos, i1).applyMatrix4(_m);
        _c.fromBufferAttribute(pos, i2).applyMatrix4(_m);
        tris[k++] = _a.x; tris[k++] = _a.y; tris[k++] = _a.z;
        tris[k++] = _b.x; tris[k++] = _b.y; tris[k++] = _b.z;
        tris[k++] = _c.x; tris[k++] = _c.y; tris[k++] = _c.z;
      }
    }
  }
  return tris;
}

/**
 * @param {Float32Array} tris  nine numbers a triangle
 * @returns {{tris, order: Uint32Array, boxes: Float32Array, links: Int32Array, count: number}}
 *   node i: boxes[6i..6i+5] = min xyz, max xyz; links[2i] = first triangle of a
 *   leaf (in `order`) or -(left child) - 1 (the right child is the next
 *   node after the left subtree: links[2i + 1] for an inner node), links[2i + 1]
 *   = number of triangles of a leaf, or the right child of an inner node.
 */
export function buildBVH(tris) {
  const n = tris.length / 9;
  const order = new Uint32Array(n);
  const cen = new Float32Array(n * 3), lo = new Float32Array(n * 3), hi = new Float32Array(n * 3);
  for (let i = 0; i < n; i++) {
    order[i] = i;
    for (let a = 0; a < 3; a++) {
      const p = tris[9 * i + a], q = tris[9 * i + 3 + a], r = tris[9 * i + 6 + a];
      const mn = Math.min(p, q, r), mx = Math.max(p, q, r);
      lo[3 * i + a] = mn; hi[3 * i + a] = mx; cen[3 * i + a] = (mn + mx) / 2;
    }
  }
  const cap = 2 * n + 1;
  let boxes = new Float32Array(cap * 6), links = new Int32Array(cap * 2);
  let count = 0;
  const stack = [];                // [node, start, end]
  if (n > 0) { stack.push(0, 0, n); count = 1; }
  while (stack.length) {
    const end = stack.pop(), start = stack.pop(), node = stack.pop();
    let x0 = Infinity, y0 = Infinity, z0 = Infinity, x1 = -Infinity, y1 = -Infinity, z1 = -Infinity;
    let cx0 = Infinity, cy0 = Infinity, cz0 = Infinity, cx1 = -Infinity, cy1 = -Infinity, cz1 = -Infinity;
    for (let i = start; i < end; i++) {
      const t = 3 * order[i];
      if (lo[t] < x0) x0 = lo[t]; if (lo[t + 1] < y0) y0 = lo[t + 1]; if (lo[t + 2] < z0) z0 = lo[t + 2];
      if (hi[t] > x1) x1 = hi[t]; if (hi[t + 1] > y1) y1 = hi[t + 1]; if (hi[t + 2] > z1) z1 = hi[t + 2];
      if (cen[t] < cx0) cx0 = cen[t]; if (cen[t + 1] < cy0) cy0 = cen[t + 1]; if (cen[t + 2] < cz0) cz0 = cen[t + 2];
      if (cen[t] > cx1) cx1 = cen[t]; if (cen[t + 1] > cy1) cy1 = cen[t + 1]; if (cen[t + 2] > cz1) cz1 = cen[t + 2];
    }
    const b = 6 * node;
    boxes[b] = x0; boxes[b + 1] = y0; boxes[b + 2] = z0; boxes[b + 3] = x1; boxes[b + 4] = y1; boxes[b + 5] = z1;
    if (end - start <= LEAF) { links[2 * node] = start; links[2 * node + 1] = end - start; continue; }
    // split at the middle of the centroids along their longest axis
    const ex = cx1 - cx0, ey = cy1 - cy0, ez = cz1 - cz0;
    const axis = ex >= ey && ex >= ez ? 0 : ey >= ez ? 1 : 2;
    const mid = axis === 0 ? (cx0 + cx1) / 2 : axis === 1 ? (cy0 + cy1) / 2 : (cz0 + cz1) / 2;
    let i = start, j = end - 1;
    while (i <= j) {
      if (cen[3 * order[i] + axis] < mid) i++;
      else { const t = order[i]; order[i] = order[j]; order[j] = t; j--; }
    }
    if (i === start || i === end) i = (start + end) >> 1;          // all centroids in one place: halve
    const left = count, right = count + 1;
    count += 2;
    links[2 * node] = -left - 1;
    links[2 * node + 1] = right;
    stack.push(right, i, end, left, start, i);
  }
  boxes = boxes.slice(0, count * 6);
  links = links.slice(0, count * 2);
  return { tris, order, boxes, links, count };
}

const _stack = new Int32Array(256);

/**
 * Nearest hit of the ray o + t d (d of unit length) with the triangles, both
 * faces: the distance t, or Infinity. Hits farther than `far` do not count.
 */
export function raycastBVH(bvh, o, d, far = Infinity) {
  if (!bvh.count) return Infinity;
  const { tris, order, boxes, links } = bvh;
  const ox = o.x, oy = o.y, oz = o.z, dx = d.x, dy = d.y, dz = d.z;
  const ix = 1 / (dx || 1e-20), iy = 1 / (dy || 1e-20), iz = 1 / (dz || 1e-20);
  let best = far, sp = 0;
  _stack[sp++] = 0;
  while (sp) {
    const node = _stack[--sp], b = 6 * node;
    // slab test
    let t0 = (boxes[b] - ox) * ix, t1 = (boxes[b + 3] - ox) * ix;
    let tmin = Math.min(t0, t1), tmax = Math.max(t0, t1);
    t0 = (boxes[b + 1] - oy) * iy; t1 = (boxes[b + 4] - oy) * iy;
    tmin = Math.max(tmin, Math.min(t0, t1)); tmax = Math.min(tmax, Math.max(t0, t1));
    t0 = (boxes[b + 2] - oz) * iz; t1 = (boxes[b + 5] - oz) * iz;
    tmin = Math.max(tmin, Math.min(t0, t1)); tmax = Math.min(tmax, Math.max(t0, t1));
    if (!(tmax >= Math.max(tmin, 0)) || tmin > best) continue;
    const link = links[2 * node];
    if (link < 0) {
      if (sp + 2 > _stack.length) continue;                         // deeper than any tree built here
      _stack[sp++] = links[2 * node + 1];
      _stack[sp++] = -link - 1;
      continue;
    }
    const end = link + links[2 * node + 1];
    for (let i = link; i < end; i++) {
      const p = 9 * order[i];
      // Moller-Trumbore, both faces
      const ax = tris[p], ay = tris[p + 1], az = tris[p + 2];
      const e1x = tris[p + 3] - ax, e1y = tris[p + 4] - ay, e1z = tris[p + 5] - az;
      const e2x = tris[p + 6] - ax, e2y = tris[p + 7] - ay, e2z = tris[p + 8] - az;
      const px = dy * e2z - dz * e2y, py = dz * e2x - dx * e2z, pz = dx * e2y - dy * e2x;
      const det = e1x * px + e1y * py + e1z * pz;
      if (det > -1e-12 && det < 1e-12) continue;
      const inv = 1 / det;
      const sx = ox - ax, sy = oy - ay, sz = oz - az;
      const u = (sx * px + sy * py + sz * pz) * inv;
      if (u < 0 || u > 1) continue;
      const qx = sy * e1z - sz * e1y, qy = sz * e1x - sx * e1z, qz = sx * e1y - sy * e1x;
      const v = (dx * qx + dy * qy + dz * qz) * inv;
      if (v < 0 || u + v > 1) continue;
      const t = (e2x * qx + e2y * qy + e2z * qz) * inv;
      if (t > 1e-6 && t < best) best = t;
    }
  }
  return best;
}
