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
//              the few candidates, nearest first; a tiny unit (tee, valve) is
//              accepted on its box alone so it is not a pixel hunt;
//   pipes      analytic distance from the ray to the pipe centrelines with a
//              tolerance in screen pixels (wider for a finger).
//
// A click/tap is a press and release without travel; a drag is left to the
// orbit controls. Hover is evaluated at most once per animation frame.
import * as THREE from 'three';

const _ndc = new THREE.Vector2(), _p = new THREE.Vector3(), _box = new THREE.Box3();

export class Picker {
  /**
   * @param {object} o {canvas, camera, plant, pipes, onHover(target|null, x, y), onSelect(target|null)}
   *   target = {type: 'unit'|'stream', id}; x, y in canvas-relative pixels
   */
  constructor(o) {
    Object.assign(this, o);
    this.raycaster = new THREE.Raycaster();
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
   * @param {number} clientX @param {number} clientY  client coordinates
   * @param {number} [tolPx]  pipe tolerance in pixels
   * @returns {{type, id, distance, point: THREE.Vector3}|null}
   */
  pick(clientX, clientY, tolPx = 5) {
    const rect = this.canvas.getBoundingClientRect();
    if (rect.width < 2 || rect.height < 2) return null;
    _ndc.set(((clientX - rect.left) / rect.width) * 2 - 1, -((clientY - rect.top) / rect.height) * 2 + 1);
    if (Math.abs(_ndc.x) > 1 || Math.abs(_ndc.y) > 1) return null;
    this.camera.updateMatrixWorld();
    this.raycaster.setFromCamera(_ndc, this.camera);
    const ray = this.raycaster.ray;
    const cands = [];
    for (const e of this.plant.entries.values()) {
      _box.copy(e.box).expandByScalar(0.12);
      if (!ray.intersectBox(_box, _p)) continue;
      cands.push({ e, d: _p.distanceTo(ray.origin) });
    }
    cands.sort((a, b) => a.d - b.d);
    let unit = null;
    for (const c of cands) {
      if (unit && c.d > unit.distance) break;
      const hit = this.raycaster.intersectObject(c.e.group, true).find((h) => h.object.visible);
      if (hit && (!unit || hit.distance < unit.distance)) unit = { type: 'unit', id: c.e.id, distance: hit.distance, point: hit.point.clone() };
    }
    if (!unit) {
      const small = cands.find((c) => { const s = c.e.box.getSize(_p); return Math.max(s.x, s.y, s.z) < 3.6; });
      if (small) unit = { type: 'unit', id: small.e.id, distance: small.d, point: ray.at(small.d, new THREE.Vector3()) };
    }
    const pipe = this.pipes.pick(ray, tolPx);
    if (pipe && (!unit || pipe.distance < unit.distance - 0.05)) {
      return { type: 'stream', id: pipe.id, distance: pipe.distance, point: new THREE.Vector3(...pipe.point) };
    }
    return unit;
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
        const hit = this.pick(p.x, p.y, 5);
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
