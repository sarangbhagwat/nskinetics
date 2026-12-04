// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Picking: what is under a pointer, and the pointer gestures that turn into
// hover and selection.
//
//   equipment  bounding boxes first (118 cheap tests), then real triangles of
//              the few candidates, nearest first, through a tree per unit;
//   pipes      analytic distance from the ray to the pipe centrelines.
//
// What you point at is what you get: a ray that hits equipment selects that
// equipment unless a pipe is really drawn in front of it at that pixel. The
// forgiving tolerances apply only where the ray hits nothing: a pipe within a
// few pixels (wider for a finger), a tiny unit (tee, valve) by its box, any
// unit within the width of its outline. One more rule: the outline rim of
// the selected unit is painted over everything, so a pointer on that rim
// picks the selected unit.
//
// A click/tap is a press and release without travel; a drag is left to the
// orbit controls. Hover is evaluated at most once per animation frame.
import * as THREE from 'three';
import { collectTriangles, buildBVH, raycastBVH } from './bvh.js';

const _ndc = new THREE.Vector2(), _p = new THREE.Vector3(), _box = new THREE.Box3();
// px: sample points over the width of the outline (rim 2.6 px and its soft dark edge)
const RIM = [];
for (const r of [1.5, 3, 4.2]) for (let k = 0; k < 8; k++) RIM.push([r * Math.cos(k * Math.PI / 4 + r), r * Math.sin(k * Math.PI / 4 + r)]);

export class Picker {
  /**
   * @param {object} o {canvas, camera, plant, pipes, onHover(target|null, x, y), onSelect(target|null), preferred(): unitId|null,
   *   rimAt(x, y): boolean|null  is the outline rim of the preferred unit painted at this canvas pixel}
   *   target = {type: 'unit'|'stream', id}; x, y in canvas-relative pixels
   */
  constructor(o) {
    Object.assign(this, o);
    this.raycaster = new THREE.Raycaster();
    this.trees = new Map();            // unit id -> triangle tree for picking
    this.pointers = new Map();
    this.tap = null;
    this.pendingHover = null;
    this.hoverRaf = 0;
    const c = this.canvas;
    this.handlers = {
      pointerdown: (e) => this.onDown(e), pointermove: (e) => this.onMove(e), pointerup: (e) => this.onUp(e),
      pointercancel: (e) => this.onCancel(e), pointerleave: (e) => this.onLeave(e),
    };
    for (const [type, fn] of Object.entries(this.handlers)) c.addEventListener(type, fn);
  }

  /**
   * The triangles of a unit as it is drawn now, in a tree (see bvh.js). Built
   * when a ray first enters the box of the unit; forget() drops the trees
   * when the equipment changed (scenario, cutaway).
   */
  treeOf(e) {
    let tree = this.trees.get(e.id);
    if (!tree || tree.group !== e.group) {
      tree = buildBVH(collectTriangles(e.group));
      tree.group = e.group;
      this.trees.set(e.id, tree);
    }
    return tree;
  }

  /** The equipment changed shape (or one unit did): build its tree afresh at the next pick. */
  forget(id = null) {
    if (id) this.trees.delete(id); else this.trees.clear();
  }

  /** Nearest triangle hit of the equipment along the current ray: {type, id, distance, point} or null. */
  unitHit(ray, only = null) {
    const cands = [];
    for (const e of this.plant.entries.values()) {
      if (only && e.id !== only) continue;
      _box.copy(e.box).expandByScalar(0.12);
      if (!ray.intersectBox(_box, _p)) continue;
      cands.push({ e, d: _p.distanceTo(ray.origin) });
    }
    cands.sort((a, b) => a.d - b.d);
    let unit = null;
    for (const c of cands) {
      if (unit && c.d > unit.distance) break;
      const t = raycastBVH(this.treeOf(c.e), ray.origin, ray.direction, unit ? unit.distance : Infinity);
      if (t < (unit ? unit.distance : Infinity)) unit = { type: 'unit', id: c.e.id, distance: t, point: ray.at(t, new THREE.Vector3()) };
    }
    this.cands = cands;
    return unit;
  }

  /**
   * @param {number} clientX @param {number} clientY  client coordinates
   * @param {number} [tolPx]  pipe tolerance in pixels
   * @param {boolean} [readback]  may ask the outline mask (a small GPU readback): for a click or a
   *   call of the API, never for the hover that runs while the pointer moves
   * @returns {{type, id, distance, point: THREE.Vector3}|null}
   */
  pick(clientX, clientY, tolPx = 5, readback = true) {
    const rect = this.canvas.getBoundingClientRect();
    if (rect.width < 2 || rect.height < 2) return null;
    const aim = (dx, dy) => {
      _ndc.set(((clientX + dx - rect.left) / rect.width) * 2 - 1, -((clientY + dy - rect.top) / rect.height) * 2 + 1);
      this.raycaster.setFromCamera(_ndc, this.camera);
      return this.raycaster.ray;
    };
    _ndc.set(((clientX - rect.left) / rect.width) * 2 - 1, -((clientY - rect.top) / rect.height) * 2 + 1);
    if (Math.abs(_ndc.x) > 1 || Math.abs(_ndc.y) > 1) return null;
    this.camera.updateMatrixWorld();
    const ray = aim(0, 0);
    const asStream = (p) => ({ type: 'stream', id: p.id, distance: p.distance, point: new THREE.Vector3(...p.point) });
    const unit = this.unitHit(ray);
    const cands = this.cands;
    const pipe = this.pipes.pick(ray, tolPx);
    let result = null;
    if (unit) {
      // the ray hits equipment: a pipe wins only where it is really drawn in front of it
      result = pipe.exact && pipe.exact.distance < unit.distance ? asStream(pipe.exact) : unit;
    } else if (pipe.exact) result = asStream(pipe.exact);
    else {
      // nothing under the pointer itself: be forgiving
      const small = cands.find((c) => { const s = c.e.box.getSize(_p); return Math.max(s.x, s.y, s.z) < 3.6; });
      if (small && (!pipe.near || small.d <= pipe.near.distance + 0.5)) {
        result = { type: 'unit', id: small.e.id, distance: small.d, point: ray.at(small.d, new THREE.Vector3()) };
      } else if (pipe.near) result = asStream(pipe.near);
      else {
        for (const [dx, dy] of RIM) {
          const hit = this.unitHit(aim(dx, dy));
          if (hit && (!result || hit.distance < result.distance)) result = hit;
        }
      }
    }
    // The outline of the selected unit belongs to it. The rim is painted
    // outside the silhouette of the unit and shows through whatever stands in
    // front, so a pointer on the rim means the unit, also over a pipe.
    const own = this.preferred?.();
    if (own && !(result?.type === 'unit' && result.id === own)) {
      const e = this.plant.entries.get(own);
      const painted = readback ? this.rimAt?.(clientX - rect.left, clientY - rect.top) ?? null : null;
      if (painted && e) {
        const d = e.box.getCenter(_p).distanceTo(this.raycaster.ray.origin);
        result = { type: 'unit', id: own, distance: d, point: e.box.getCenter(new THREE.Vector3()) };
      } else if (painted === null && !this.unitHit(aim(0, 0), own)) {
        // no mask to ask (hover, or nothing was drawn since the selection changed): sample around the pointer
        for (const [dx, dy] of RIM) {
          const hit = this.unitHit(aim(dx, dy), own);
          if (hit) { result = hit; break; }
        }
      }
    }
    return result;
  }

  // ------------------------------------------------------------ gestures
  onDown(e) {
    this.pointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
    this.tap = this.pointers.size === 1 && (e.pointerType !== 'mouse' || e.button === 0)
      ? { id: e.pointerId, x: e.clientX, y: e.clientY, type: e.pointerType, t: performance.now() } : null;
    if (e.pointerType !== 'mouse') this.onHover?.(null);
  }

  onMove(e) {
    if (this.tap && e.pointerId === this.tap.id) {
      const slop = this.tap.type === 'mouse' ? 5 : 11;
      if (Math.hypot(e.clientX - this.tap.x, e.clientY - this.tap.y) > slop) this.tap = null;
    }
    if (e.pointerType !== 'mouse') return;
    if (e.buttons) { if (!this.tap) this.onHover?.(null); return; }          // dragging: no hover
    this.pendingHover = { x: e.clientX, y: e.clientY };
    if (!this.hoverRaf) {
      this.hoverRaf = requestAnimationFrame(() => {
        this.hoverRaf = 0;
        const p = this.pendingHover;
        this.pendingHover = null;
        if (!p) return;
        const hit = this.pick(p.x, p.y, 5, false);
        const rect = this.canvas.getBoundingClientRect();
        this.onHover?.(hit ? { type: hit.type, id: hit.id } : null, p.x - rect.left, p.y - rect.top);
      });
    }
  }

  onUp(e) {
    this.pointers.delete(e.pointerId);
    const tap = this.tap;
    this.tap = null;
    if (!tap || tap.id !== e.pointerId) return;
    if (tap.type !== 'mouse' && performance.now() - tap.t > 700) return;         // a long press is not a tap
    const hit = this.pick(e.clientX, e.clientY, tap.type === 'mouse' ? 5 : 14);
    this.onSelect?.(hit ? { type: hit.type, id: hit.id } : null);
  }

  onCancel(e) { this.pointers.delete(e.pointerId); this.tap = null; }

  onLeave(e) {
    if (e.pointerType === 'mouse') { this.pendingHover = null; this.onHover?.(null); }
  }

  dispose() {
    for (const [type, fn] of Object.entries(this.handlers)) this.canvas.removeEventListener(type, fn);
    if (this.hoverRaf) cancelAnimationFrame(this.hoverRaf);
  }
}
