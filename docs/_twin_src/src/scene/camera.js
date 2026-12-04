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

// home view: from the south-west at a 3/4 angle (west is left, the process runs left to right)
const HOME_AZIMUTH = -0.36, HOME_POLAR = 0.93;
const ease = (t) => (t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2);
const _v = new THREE.Vector3(), _s = new THREE.Spherical(), _s2 = new THREE.Spherical();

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
    this.insets = { left: 0, right: 0, top: 0, bottom: 0 };
    this.rawInsets = null;
    this.size = { w: 1, h: 1 };
    this.limits = null;
    this.tween = null;
    this.homeBox = new THREE.Box3(new THREE.Vector3(-50, 0, -50), new THREE.Vector3(50, 20, 50));
  }

  /** Site extents: orbit limits and the box the home view frames. */
  setSite(site, bounds) {
    this.homeBox.set(new THREE.Vector3(site.x0, 0, site.z0), new THREE.Vector3(site.x1, 22, site.z1));
    this.limits = new THREE.Box3(new THREE.Vector3(bounds.x0, 0, bounds.z0), new THREE.Vector3(bounds.x1, 70, bounds.z1));
    const r = Math.hypot(bounds.x1 - bounds.x0, bounds.z1 - bounds.z0) / 2;
    this.baseMaxDistance = r * 3.4;
    this.controls.maxDistance = this.baseMaxDistance;
    this.camera.far = r * 40;
    this.camera.updateProjectionMatrix();
    this.updateLimits();
  }

  /**
   * The farthest zoom must always show the whole plant: in a narrow (phone,
   * portrait) viewport or behind wide panels that is much farther away than
   * in a wide one, so the limit follows the home distance.
   */
  updateLimits() {
    if (!this.baseMaxDistance || this.homeBox.isEmpty()) return;
    const target = this.homeBox.getCenter(new THREE.Vector3());
    const dir = new THREE.Vector3().setFromSphericalCoords(1, HOME_POLAR, HOME_AZIMUTH);
    this.controls.maxDistance = Math.max(this.baseMaxDistance, 1.3 * this.fitDistance(this.homeBox, target, dir, 0.03));
  }

  clampTarget() {
    if (this.limits) this.controls.target.clamp(this.limits.min, this.limits.max);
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
   * Smallest distance along `dir` (unit vector from the target to the camera)
   * at which every corner of the box is inside the uncovered rectangle.
   */
  fitDistance(box, target, dir, margin = 0.06) {
    const cam = this.camera.clone();
    const { w, h } = this.size;
    const { left, right, top, bottom } = this.insets;
    // uncovered rectangle in NDC, shrunk by the margin
    const mx = margin * 2, my = margin * 2;
    const nx0 = (left / w) * 2 - 1 + mx, nx1 = 1 - (right / w) * 2 - mx;
    const ny0 = (bottom / h) * 2 - 1 + my, ny1 = 1 - (top / h) * 2 - my;
    const corners = [];
    for (const x of [box.min.x, box.max.x]) for (const y of [box.min.y, box.max.y]) for (const z of [box.min.z, box.max.z]) corners.push(new THREE.Vector3(x, y, z));
    const fits = (d) => {
      cam.position.copy(target).addScaledVector(dir, d);
      cam.lookAt(target);
      cam.updateMatrixWorld();
      for (const c of corners) {
        _v.copy(c).applyMatrix4(cam.matrixWorldInverse);
        if (_v.z > -cam.near) return false;
        _v.applyMatrix4(cam.projectionMatrix);
        if (_v.x < nx0 || _v.x > nx1 || _v.y < ny0 || _v.y > ny1) return false;
      }
      return true;
    };
    let lo = 2, hi = Math.max(50, this.camera.far * 0.45);
    if (!fits(hi)) return hi;
    for (let i = 0; i < 26; i++) { const mid = (lo + hi) / 2; if (fits(mid)) hi = mid; else lo = mid; }
    return hi;
  }

  /**
   * Frame a box. The camera keeps its compass direction (unless `azimuth` is
   * given) and settles at a 3/4 elevation.
   * @param {THREE.Box3} box
   * @param {object} [opts] {duration, azimuth, polar, margin, minDistance}
   */
  frameBox(box, { duration, azimuth, polar, margin = 0.08, minDistance = 9 } = {}) {
    const target = box.getCenter(new THREE.Vector3());
    _s.setFromVector3(_v.copy(this.camera.position).sub(this.controls.target));
    const theta = azimuth ?? _s.theta;
    const phi = polar ?? THREE.MathUtils.clamp(_s.phi, 0.72, 1.12);
    const dir = new THREE.Vector3().setFromSphericalCoords(1, phi, theta);
    const d = Math.max(minDistance, this.fitDistance(box, target, dir, margin));
    this.flyTo(target.clone().addScaledVector(dir, d), target, duration);
  }

  /** The whole plant from the south-west at a 3/4 angle (west is left, the process runs left to right). */
  home({ duration } = {}) {
    this.frameBox(this.homeBox, { duration, azimuth: HOME_AZIMUTH, polar: HOME_POLAR, margin: 0.03 });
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
    return this.controls.update();
  }

  dispose() {
    this.controls.removeEventListener('change', this.changeHandler);
    this.controls.removeEventListener('start', this.startHandler);
    this.controls.dispose();
  }
}
