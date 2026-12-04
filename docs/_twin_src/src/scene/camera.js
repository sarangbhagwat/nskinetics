// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Camera rig: damped orbit controls kept above ground and inside the site,
// eased fly-to (a cut when motion is reduced), and framing that respects the
// panels of the UI.
//
// Insets: the UI covers parts of the viewport with panels. Instead of
// correcting every target, the projection itself is shifted (a view offset)
// so the orbit target is drawn at the centre of the UNCOVERED rectangle, and
// "fit this box" is solved against that rectangle. Orbiting, zoom-to-cursor,
// picking and label projection all keep working because they use the same
// projection matrix.
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

// Home view: from the south-west at a 3/4 angle (west is left, the process
// runs left to right). The plant is about twice as long as it is deep, so in
// a free viewport that is taller than wide (a phone, or the desktop with both
// panels open) that view leaves it as a thin strip: there the camera swings
// towards the west end and looks along the rack, so the plant runs up the
// screen and fills it. Candidates are [azimuth, polar]; the first is the default.
const HOME_VIEWS = [[-0.36, 0.93], [-0.62, 0.9], [-0.88, 0.86], [-1.12, 0.82], [-1.3, 0.8]];
const ease = (t) => (t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2);
const _v = new THREE.Vector3(), _s = new THREE.Spherical(), _s2 = new THREE.Spherical();

const GLIDE_TAU = 0.177;      // s: time constant of the glide after a drag (a damping factor of 0.09 at 60 frames a second)
const GLIDE_MS = 700;         // ms after the last input when the rest of the glide is taken at once
const INPUTS = ['pointerdown', 'pointermove', 'pointerup', 'wheel'];

export class CameraRig {
  /**
   * @param {HTMLCanvasElement} canvas
   * @param {object} opts {onChange(), reducedMotion(): boolean}
   */
  constructor(canvas, { onChange, reducedMotion }) {
    this.canvas = canvas;
    this.onChange = onChange;
    this.reducedMotion = reducedMotion;
    this.camera = new THREE.PerspectiveCamera(34, 1, 1, 8000);
    this.camera.position.set(0, 120, 220);
    this.controls = new OrbitControls(this.camera, canvas);
    const c = this.controls;
    c.enableDamping = true;
    c.dampingFactor = 0.09;
    c.screenSpacePanning = false;             // pan along the ground, like sliding a map
    c.zoomToCursor = true;
    c.maxPolarAngle = Math.PI / 2 - 0.035;    // never below the ground
    c.minPolarAngle = 0.02;
    c.minDistance = 5;
    c.rotateSpeed = 0.7;
    c.zoomSpeed = 1.1;
    c.touches = { ONE: THREE.TOUCH.ROTATE, TWO: THREE.TOUCH.DOLLY_PAN };
    this.changeHandler = () => { this.clampTarget(); this.onChange?.(); };
    this.startHandler = () => { this.tween = null; };
    c.addEventListener('change', this.changeHandler);
    c.addEventListener('start', this.startHandler);
    // The glide after a drag is given GLIDE_MS of real time, counted from the last input.
    this.lastInput = 0;
    this.inputHandler = () => { this.lastInput = performance.now(); };
    for (const type of INPUTS) canvas.addEventListener(type, this.inputHandler, { passive: true });
    this.insets = { left: 0, right: 0, top: 0, bottom: 0 };
    this.rawInsets = null;
    this.size = { w: 1, h: 1 };
    this.limits = null;
    this.tween = null;
    this.homeBox = new THREE.Box3(new THREE.Vector3(-50, 0, -50), new THREE.Vector3(50, 20, 50));
    this.keepClear = [];
  }

  /** Site extents: orbit limits and the box the home view frames. */
  setSite(site, bounds) {
    this.homeBox.set(new THREE.Vector3(site.x0, 0, site.z0), new THREE.Vector3(site.x1, 22, site.z1));
    this.homeContent = null;
    this.limits = new THREE.Box3(new THREE.Vector3(bounds.x0, 0, bounds.z0), new THREE.Vector3(bounds.x1, 70, bounds.z1));
    const r = Math.hypot(bounds.x1 - bounds.x0, bounds.z1 - bounds.z0) / 2;
    this.baseMaxDistance = r * 3.4;
    this.controls.maxDistance = this.baseMaxDistance;
    this.camera.far = r * 40;
    this.camera.updateProjectionMatrix();
    this.updateLimits();
  }

  /**
   * What the home view frames: the plant itself (equipment and main rack of
   * the present scenario) rather than the whole site; the apron and the
   * perimeter road around it are context. `content`: the boxes that must not
   * show behind a keep-clear rectangle (default: the box itself).
   * @param {THREE.Box3} box  @param {THREE.Box3[]} [content]
   */
  setHome(box, content = null) {
    this.homeBox.copy(box);
    this.homeContent = content;
    this.updateLimits();
  }

  /** Free (uncovered) rectangle of the viewport in pixels. */
  freeSize() {
    const { w, h } = this.size, i = this.insets;
    return { w: Math.max(1, w - i.left - i.right), h: Math.max(1, h - i.top - i.bottom) };
  }

  /** The home view for the present free viewport: {azimuth, polar, target, distance}. */
  homeView() {
    const free = this.freeSize();
    // a wide viewport always gets the default; a narrow one the candidate that shows the plant largest
    const views = free.w / free.h >= 1.3 ? HOME_VIEWS.slice(0, 1) : HOME_VIEWS;
    let best = null;
    views.forEach(([azimuth, polar], i) => {
      const dir = new THREE.Vector3().setFromSphericalCoords(1, polar, azimuth);
      const f = this.fit(this.homeBox, dir, 0.03, this.homeContent);
      const score = f.distance * (1 + 0.04 * i);          // prefer the familiar view unless turning gains something
      if (!best || score < best.score) best = { azimuth, polar, dir, score, ...f };
    });
    return best;
  }

  /**
   * The farthest zoom must always show the whole plant: in a narrow (phone,
   * portrait) viewport or behind wide panels that is much farther away than
   * in a wide one, so the limit follows the home distance.
   */
  updateLimits() {
    if (!this.baseMaxDistance || this.homeBox.isEmpty()) return;
    this.controls.maxDistance = Math.max(this.baseMaxDistance, 1.3 * this.homeView().distance);
  }

  /**
   * Keep the orbit centre on the site. The camera moves by the same amount:
   * otherwise panning against the edge would leave the centre behind and the
   * camera would back away from it with every drag.
   */
  clampTarget() {
    if (!this.limits) return;
    const t = this.controls.target;
    _v.copy(t);
    t.clamp(this.limits.min, this.limits.max);
    if (_v.x !== t.x || _v.y !== t.y || _v.z !== t.z) this.camera.position.add(_v.subVectors(t, _v));
  }

  resize(w, h) {
    this.size = { w: Math.max(1, w), h: Math.max(1, h) };
    this.camera.aspect = this.size.w / this.size.h;
    this.applyInsets();
  }

  /** Pixels of the viewport covered by UI on each side. */
  setInsets(insets = {}) {
    this.rawInsets = { left: insets.left, right: insets.right, top: insets.top, bottom: insets.bottom };
    this.applyInsets();
  }

  applyInsets() {
    const { w, h } = this.size;
    const raw = this.rawInsets ?? {};
    const px = (v, max) => Math.min(Math.max(0, Number(v) || 0), max);
    let left = px(raw.left, w), right = px(raw.right, w), top = px(raw.top, h), bottom = px(raw.bottom, h);
    // panels never claim more than 70 % of a dimension (narrow phones)
    const fx = Math.min(1, (0.7 * w) / Math.max(1, left + right)), fy = Math.min(1, (0.7 * h) / Math.max(1, top + bottom));
    left *= fx; right *= fx; top *= fy; bottom *= fy;
    this.insets = { left, right, top, bottom };
    const dx = (left - right) / 2, dy = (top - bottom) / 2;
    if (Math.abs(dx) > 0.5 || Math.abs(dy) > 0.5) this.camera.setViewOffset(w, h, -dx, -dy, w, h);
    else this.camera.clearViewOffset();
    this.camera.updateProjectionMatrix();
    this.updateLimits();
    this.onChange?.();
  }

  // ------------------------------------------------------------- poses
  getPose() {
    return { position: this.camera.position.toArray(), target: this.controls.target.toArray() };
  }

  /** @param {{position: number[], target: number[]}} pose */
  setPose(pose, { duration } = {}) {
    if (!pose?.position || !pose?.target) return;
    this.flyTo(new THREE.Vector3().fromArray(pose.position), new THREE.Vector3().fromArray(pose.target), duration);
  }

  flyTo(position, target, duration = 900) {
    if (this.reducedMotion?.() || !(duration > 0)) {
      this.tween = null;
      this.camera.position.copy(position);
      this.controls.target.copy(target);
      this.clampTarget();
      this.controls.update();
      this.onChange?.();
      return;
    }
    this.tween = {
      t: 0, duration: duration / 1000,
      fromTarget: this.controls.target.clone(), toTarget: target.clone(),
      from: new THREE.Spherical().setFromVector3(_v.copy(this.camera.position).sub(this.controls.target)),
      to: new THREE.Spherical().setFromVector3(_v.copy(position).sub(target)),
    };
    // turn the short way round
    const tw = this.tween;
    while (tw.to.theta - tw.from.theta > Math.PI) tw.to.theta -= Math.PI * 2;
    while (tw.to.theta - tw.from.theta < -Math.PI) tw.to.theta += Math.PI * 2;
    this.onChange?.();
  }

  /**
   * Rectangles of the view (container pixels: {left, top, width, height})
   * that framing keeps clear, e.g. an open legend card in a corner.
   */
  setKeepClear(rects) {
    this.keepClear = (rects ?? []).filter((r) => r && r.width > 4 && r.height > 4).slice(0, 3);
    this.updateLimits();
  }

  /** Uncovered rectangle of the viewport in NDC, shrunk by `margin` (a fraction of the viewport) on every side. */
  freeRect(margin = 0) {
    const { w, h } = this.size;
    const { left, right, top, bottom } = this.insets;
    const m = margin * 2;
    return { x0: (left / w) * 2 - 1 + m, x1: 1 - (right / w) * 2 - m, y0: (bottom / h) * 2 - 1 + m, y1: 1 - (top / h) * 2 - m };
  }

  /**
   * The rectangles a framed object may use (NDC, without margin): the free
   * rectangle, or, when something stands in a corner of it (see
   * setKeepClear), the alternatives that step aside of it horizontally or
   * vertically. The fit takes the one that shows the object largest.
   */
  freeRects() {
    const { w, h } = this.size;
    const i = this.insets;
    let list = [{ l: i.left, t: i.top, r: w - i.right, b: h - i.bottom }];
    for (const o of this.keepClear ?? []) {
      const next = [];
      for (const f of list) {
        const ol = Math.max(f.l, o.left), or = Math.min(f.r, o.left + o.width), ot = Math.max(f.t, o.top), ob = Math.min(f.b, o.top + o.height);
        if (or - ol < 2 || ob - ot < 2) { next.push(f); continue; }
        const fw = f.r - f.l, fh = f.b - f.t;
        for (const c of [{ ...f, l: or }, { ...f, r: ol }, { ...f, t: ob }, { ...f, b: ot }]) {
          if (c.r - c.l >= 0.45 * fw && c.b - c.t >= 0.45 * fh) next.push(c);
        }
        if (!next.length) next.push(f);
      }
      list = next;
    }
    return list.map((f) => ({ x0: (f.l / w) * 2 - 1, x1: (f.r / w) * 2 - 1, y0: 1 - (f.b / h) * 2, y1: 1 - (f.t / h) * 2 }));
  }

  /** NDC bounding rectangle of a box seen from `target + dir * d`, or null if a corner is behind the camera. */
  projectBox(box, target, dir, d, cam = this.camera.clone()) {
    cam.position.copy(target).addScaledVector(dir, d);
    cam.lookAt(target);
    cam.updateMatrixWorld();
    const r = { x0: Infinity, x1: -Infinity, y0: Infinity, y1: -Infinity };
    for (let i = 0; i < 8; i++) {
      _v.set(i & 1 ? box.max.x : box.min.x, i & 2 ? box.max.y : box.min.y, i & 4 ? box.max.z : box.min.z).applyMatrix4(cam.matrixWorldInverse);
      if (_v.z > -cam.near) return null;
      _v.applyMatrix4(cam.projectionMatrix);
      r.x0 = Math.min(r.x0, _v.x); r.x1 = Math.max(r.x1, _v.x); r.y0 = Math.min(r.y0, _v.y); r.y1 = Math.max(r.y1, _v.y);
    }
    return r;
  }

  /**
   * Smallest distance along `dir` (unit vector from the target to the camera)
   * at which every corner of the box is inside the NDC rectangle `free`.
   */
  fitDistance(box, target, dir, free, cam = this.camera.clone()) {
    const fits = (d) => {
      const r = this.projectBox(box, target, dir, d, cam);
      return !!r && r.x0 >= free.x0 && r.x1 <= free.x1 && r.y0 >= free.y0 && r.y1 <= free.y1;
    };
    let lo = 2, hi = Math.max(50, this.camera.far * 0.45);
    if (!fits(hi)) return hi;
    for (let i = 0; i < 24; i++) { const mid = (lo + hi) / 2; if (fits(mid)) hi = mid; else lo = mid; }
    return hi;
  }

  /**
   * Fit a box from direction `dir`: the distance, and a look-at point moved
   * along the ground so that the box sits in the middle of the uncovered
   * rectangle (in perspective the near half of a box looks larger than the
   * far half, so looking at its centre leaves it off-centre and smaller).
   * `margin` is the share of the free rectangle kept clear on every side.
   * @returns {{target: THREE.Vector3, distance: number}}
   */
  fit(box, dir, margin = 0.06, content = null) {
    let best = null;
    const rects = this.freeRects();
    for (const rect of rects) {
      const f = this.fitIn(box, dir, rect, margin);
      if (!best || f.distance < best.distance) best = f;
    }
    if (this.keepClear?.length) {
      // Or the whole free rectangle, as long as nothing of the box shows behind what stands in its
      // corner: seen at an angle a box leaves the corners of its bounding rectangle empty.
      const { w, h } = this.size, i = this.insets, pad = 10;
      const clear = this.keepClear.map((o) => ({ x0: ((o.left - pad) / w) * 2 - 1, x1: ((o.left + o.width + pad) / w) * 2 - 1,
        y0: 1 - ((o.top + o.height + pad) / h) * 2, y1: 1 - ((o.top - pad) / h) * 2 }));
      const full = { x0: (i.left / w) * 2 - 1, x1: 1 - (i.right / w) * 2, y0: (i.bottom / h) * 2 - 1, y1: 1 - (i.top / h) * 2 };
      const f = this.fitIn(box, dir, full, margin, clear, content ?? [box]);
      if (!best || f.distance < best.distance) best = f;
    }
    return best;
  }

  /** Does anything of the box, seen from `target + dir * d`, show inside one of the NDC rectangles? */
  shows(boxes, target, dir, d, cam, rects) {
    cam.position.copy(target).addScaledVector(dir, d);
    cam.lookAt(target);
    cam.updateMatrixWorld();
    return boxes.some((box) => this.showsBox(box, cam, rects));
  }

  showsBox(box, cam, rects) {
    const c = [];
    for (let i = 0; i < 8; i++) {
      _v.set(i & 1 ? box.max.x : box.min.x, i & 2 ? box.max.y : box.min.y, i & 4 ? box.max.z : box.min.z).project(cam);
      c.push([_v.x, _v.y]);
    }
    const inside = (x, y) => rects.some((r) => x > r.x0 && x < r.x1 && y > r.y0 && y < r.y1);
    // along the twelve edges
    for (let a = 0; a < 8; a++) {
      for (const bit of [1, 2, 4]) {
        if (a & bit) continue;
        const b = a | bit;
        for (let k = 0; k <= 12; k++) if (inside(c[a][0] + (c[b][0] - c[a][0]) * k / 12, c[a][1] + (c[b][1] - c[a][1]) * k / 12)) return true;
      }
    }
    // a rectangle wholly inside the outline of the ground or of the top face
    const within = (q, x, y) => {
      let sign = 0;
      for (let k = 0; k < 4; k++) {
        const p0 = q[k], p1 = q[(k + 1) % 4];
        const cr = (p1[0] - p0[0]) * (y - p0[1]) - (p1[1] - p0[1]) * (x - p0[0]);
        if (cr !== 0) { if (sign && Math.sign(cr) !== sign) return false; sign = Math.sign(cr); }
      }
      return true;
    };
    for (const face of [[c[0], c[1], c[5], c[4]], [c[2], c[3], c[7], c[6]]]) {
      if (rects.some((r) => within(face, (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))) return true;
    }
    return false;
  }

  fitIn(box, dir, rect, margin, clear = null, content = null) {
    const cam = this.camera.clone();
    // the margin is a share of the rectangle that is free, so a view between two open panels is not framed from afar
    const mx = margin * (rect.x1 - rect.x0), my = margin * (rect.y1 - rect.y0);
    const free = { x0: rect.x0 + mx, x1: rect.x1 - mx, y0: rect.y0 + my, y1: rect.y1 - my };
    const target = box.getCenter(new THREE.Vector3());
    if (clear) {
      // centre as without the obstacle, then back away until nothing shows behind it
      const f = this.fitIn(box, dir, rect, margin);
      let lo = f.distance, hi = f.distance * 2.2;
      if (!this.shows(content, f.target, dir, lo, cam, clear)) return f;
      if (this.shows(content, f.target, dir, hi, cam, clear)) return { target: f.target, distance: Infinity };
      for (let k = 0; k < 14; k++) { const mid = (lo + hi) / 2; if (this.shows(content, f.target, dir, mid, cam, clear)) lo = mid; else hi = mid; }
      return { target: f.target, distance: hi };
    }
    let distance = this.fitDistance(box, target, dir, free, cam);
    const horizontal = Math.hypot(dir.x, dir.z);
    if (horizontal > 1e-3 && dir.y > 0.2) {
      const tanHalf = Math.tan(THREE.MathUtils.degToRad(this.camera.fov) / 2);
      for (let i = 0; i < 5; i++) {
        const r = this.projectBox(box, target, dir, distance, cam);
        if (!r) break;
        const ex = (r.x0 + r.x1) / 2 - (free.x0 + free.x1) / 2, ey = (r.y0 + r.y1) / 2 - (free.y0 + free.y1) / 2;
        if (Math.abs(ex) < 0.004 && Math.abs(ey) < 0.004) break;
        const halfH = distance * tanHalf, halfW = halfH * this.camera.aspect;
        // camera right is (dir.z, 0, -dir.x); "forward along the ground" is -(dir.x, 0, dir.z)
        const sx = (ex * halfW) / horizontal, sz = (ey * halfH) / dir.y / horizontal;
        target.x += dir.z * sx - dir.x * sz;
        target.z += -dir.x * sx - dir.z * sz;
        distance = this.fitDistance(box, target, dir, free, cam);
      }
    }
    return { target, distance };
  }

  /**
   * Frame a box. The camera keeps its compass direction (unless `azimuth` is
   * given) and settles at a 3/4 elevation.
   * @param {THREE.Box3} box
   * @param {object} [opts] {duration, azimuth, polar, margin, minDistance}
   */
  frameBox(box, { duration, azimuth, polar, margin = 0.08, minDistance = 9 } = {}) {
    const here = this.view();
    const theta = azimuth ?? here.azimuth;
    const phi = polar ?? THREE.MathUtils.clamp(here.polar, 0.72, 1.12);
    const dir = new THREE.Vector3().setFromSphericalCoords(1, phi, theta);
    const { target, distance } = this.fit(box, dir, margin);
    this.flyTo(target.clone().addScaledVector(dir, Math.max(minDistance, distance)), target, duration);
    return { azimuth: theta, polar: phi };
  }

  /** Compass direction and elevation the camera has, or is flying to: {azimuth, polar}. */
  view() {
    if (this.tween) return { azimuth: this.tween.to.theta, polar: this.tween.to.phi };
    _s.setFromVector3(_v.copy(this.camera.position).sub(this.controls.target));
    return { azimuth: _s.theta, polar: _s.phi };
  }

  /** The whole plant, as large as the free viewport allows (see HOME_VIEWS). */
  home({ duration } = {}) {
    const v = this.homeView();
    this.flyTo(v.target.clone().addScaledVector(v.dir, v.distance), v.target, duration);
  }

  // ----------------------------------------------------------- keyboard
  orbit(dTheta, dPhi) {
    this.tween = null;
    const t = this.controls.target;
    _s.setFromVector3(_v.copy(this.camera.position).sub(t));
    _s.theta += dTheta;
    _s.phi = THREE.MathUtils.clamp(_s.phi + dPhi, this.controls.minPolarAngle + 0.02, this.controls.maxPolarAngle);
    this.camera.position.setFromSpherical(_s).add(t);
    this.controls.update();
    this.onChange?.();
  }

  dolly(factor) {
    this.tween = null;
    const t = this.controls.target;
    _v.copy(this.camera.position).sub(t);
    const d = THREE.MathUtils.clamp(_v.length() * factor, this.controls.minDistance, this.controls.maxDistance);
    this.camera.position.copy(t).addScaledVector(_v.normalize(), d);
    this.controls.update();
    this.onChange?.();
  }

  /** Advance tween and damping. @returns {boolean} true while the camera is still moving */
  update(dt) {
    if (this.tween) {
      const tw = this.tween;
      tw.t = Math.min(1, tw.t + dt / tw.duration);
      const k = ease(tw.t);
      this.controls.target.lerpVectors(tw.fromTarget, tw.toTarget, k);
      _s2.radius = Math.exp(Math.log(tw.from.radius) + (Math.log(tw.to.radius) - Math.log(tw.from.radius)) * k);
      _s2.theta = tw.from.theta + (tw.to.theta - tw.from.theta) * k;
      _s2.phi = tw.from.phi + (tw.to.phi - tw.from.phi) * k;
      this.camera.position.setFromSpherical(_s2).add(this.controls.target);
      this.camera.lookAt(this.controls.target);
      if (tw.t >= 1) this.tween = null;
      // keep the controls' internal state in step without letting damping fight the tween
      const damping = this.controls.enableDamping;
      this.controls.enableDamping = false;
      this.controls.update();
      this.controls.enableDamping = damping;
      return true;
    }
    // The glide takes the same real time at any frame rate, and it ends: what is left of it after
    // GLIDE_MS is taken in one step (far below a pixel at 60 frames a second), so that a slow renderer
    // does not go on drawing for half a minute after a drag.
    const c = this.controls;
    c.dampingFactor = THREE.MathUtils.clamp(1 - Math.exp(-Math.max(dt, 0.004) / GLIDE_TAU), 0.02, 0.9);
    const moved = c.update();
    if (moved && performance.now() - this.lastInput > GLIDE_MS) {
      c.enableDamping = false;
      c.update();
      c.enableDamping = true;
    }
    return moved;
  }

  dispose() {
    this.controls.removeEventListener('change', this.changeHandler);
    this.controls.removeEventListener('start', this.startHandler);
    for (const type of INPUTS) this.canvas.removeEventListener(type, this.inputHandler);
    this.controls.dispose();
  }
}
