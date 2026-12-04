// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Outline of the selected, hovered and highlighted equipment.
//
// A tint or an emissive lift alone is hard to see on pale or ghosted
// equipment, so the units are also outlined in screen space: their meshes are
// drawn flat into a mask (one colour channel per class), and a full-screen
// pass paints a rim of constant pixel width where the mask ends. The rim
// shows through whatever stands in front, so a selected unit can be found
// even behind the rack. Costs one small extra pass, and only while something
// is outlined.
import * as THREE from 'three';

const LAYER = { select: 2, hover: 3, highlight: 4 };
const CHANNEL = { select: 0xff0000, hover: 0x00ff00, highlight: 0x0000ff };
const RIM_WIDTH = 2.6, RIM_EDGE = 1.4;                 // px: the coloured rim and its soft dark edge
const RIM_REACH = RIM_WIDTH + RIM_EDGE + 0.8;         // how far from the silhouette a pixel is still painted (the mask is filtered)

export class Outliner {
  constructor(renderer) {
    this.renderer = renderer;
    this.target = new THREE.WebGLRenderTarget(4, 4, { depthBuffer: false, generateMipmaps: false, minFilter: THREE.LinearFilter, magFilter: THREE.LinearFilter });
    this.maskMaterial = new THREE.MeshBasicMaterial({ color: 0xffffff, side: THREE.DoubleSide, depthTest: false, depthWrite: false,
      blending: THREE.AdditiveBlending, transparent: true, fog: false, toneMapped: false });
    this.layers = new THREE.Layers();
    this.sets = { select: [], hover: [], highlight: [] };
    this.active = false;
    this.fresh = false;            // the mask shows the present sets
    this.material = new THREE.ShaderMaterial({
      uniforms: {
        tMask: { value: this.target.texture }, uTexel: { value: new THREE.Vector2(1, 1) }, uWidth: { value: RIM_WIDTH },
        uSelect: { value: new THREE.Color(0xff7a00) }, uHover: { value: new THREE.Color(0x1f9cff) }, uHighlight: { value: new THREE.Color(0xffc400) },
        uEdge: { value: new THREE.Color(0x000000) },
      },
      vertexShader: 'varying vec2 vUv; void main() { vUv = uv; gl_Position = vec4(position.xy, 0.0, 1.0); }',
      fragmentShader: `
uniform sampler2D tMask; uniform vec2 uTexel; uniform float uWidth;
uniform vec3 uSelect, uHover, uHighlight, uEdge;
varying vec2 vUv;
vec3 ring(float r) {
  vec3 m = vec3(0.0);
  for (int i = 0; i < 8; i++) {
    float a = 0.7853982 * float(i) + r;
    m = max(m, texture2D(tMask, vUv + vec2(cos(a), sin(a)) * uTexel * r).rgb);
  }
  return m;
}
void main() {
  vec3 c = texture2D(tMask, vUv).rgb;
  vec3 near = max(ring(uWidth), ring(uWidth * 0.5));
  vec3 wide = ring(uWidth + ${RIM_EDGE.toFixed(1)});
  // the rim lies outside the object; a thin dark edge keeps it readable on light ground and sky
  vec3 rim = clamp(near, 0.0, 1.0) * (1.0 - clamp(c, 0.0, 1.0));
  vec3 halo = clamp(wide, 0.0, 1.0) * (1.0 - clamp(c, 0.0, 1.0));
  float a = max(rim.r, max(rim.g, rim.b));
  float h = max(halo.r, max(halo.g, halo.b));
  if (h < 0.02) discard;
  vec3 col = rim.r >= rim.g && rim.r >= rim.b ? uSelect : (rim.g >= rim.b ? uHover : uHighlight);
  gl_FragColor = vec4(mix(uEdge, col, smoothstep(0.0, 0.6, a)), max(a, h * 0.38));
  #include <colorspace_fragment>
}`,
      transparent: true, depthTest: false, depthWrite: false, toneMapped: false,
    });
    this.quad = new THREE.Mesh(new THREE.PlaneGeometry(2, 2), this.material);
    this.quad.frustumCulled = false;
    this.quadScene = new THREE.Scene();
    this.quadScene.add(this.quad);
    this.quadCamera = new THREE.OrthographicCamera(-1, 1, 1, -1, 0, 1);
    this.clearColor = new THREE.Color();
  }

  setTheme(palette) {
    const u = this.material.uniforms;
    u.uSelect.value.setHex(palette.select);
    u.uHover.value.setHex(palette.hover);
    u.uHighlight.value.setHex(palette.highlight ?? 0xffc400);
    u.uEdge.value.setHex(palette.outlineEdge ?? 0x000000);
  }

  /** Mask at CSS-pixel resolution (the rim is a few pixels wide and soft). */
  setSize(w, h) {
    this.target.setSize(Math.max(2, Math.round(w)), Math.max(2, Math.round(h)));
    this.material.uniforms.uTexel.value.set(1 / Math.max(2, w), 1 / Math.max(2, h));
  }

  /** @param {'select'|'hover'|'highlight'} kind  @param {THREE.Object3D[]} roots */
  set(kind, roots) {
    const layer = LAYER[kind];
    for (const root of this.sets[kind]) root.traverse((o) => o.layers.disable(layer));
    this.sets[kind] = roots.filter(Boolean);
    for (const root of this.sets[kind]) root.traverse((o) => { if (o.isMesh && o.visible) o.layers.enable(layer); });
    this.active = Object.values(this.sets).some((s) => s.length > 0);
    this.fresh = false;
  }

  /**
   * Is the rim of the SELECTED equipment painted at this pixel? Read from the
   * mask of the last frame, so the answer is what is on screen.
   * @param {number} x @param {number} y  CSS pixels from the top left of the canvas
   * @returns {boolean|null} null when there is no current mask to ask
   */
  rimAt(x, y) {
    if (!this.sets.select.length) return false;
    if (!this.fresh) return null;
    const w = this.target.width, h = this.target.height, R = 5;
    const cx = Math.floor(x), cy = h - 1 - Math.floor(y);
    if (cx < 0 || cy < 0 || cx >= w || cy >= h) return false;
    const x0 = Math.max(0, cx - R), y0 = Math.max(0, cy - R), x1 = Math.min(w - 1, cx + R), y1 = Math.min(h - 1, cy + R);
    const bw = x1 - x0 + 1, bh = y1 - y0 + 1;
    const buf = this.rimBuffer ?? (this.rimBuffer = new Uint8Array((2 * R + 1) * (2 * R + 1) * 4));
    this.renderer.readRenderTargetPixels(this.target, x0, y0, bw, bh, buf);
    const at = (px, py) => buf[((py - y0) * bw + (px - x0)) * 4];           // red = the selection
    if (at(cx, cy) > 140) return false;                                     // inside the silhouette: no rim
    for (let py = y0; py <= y1; py++) {
      for (let px = x0; px <= x1; px++) {
        if (at(px, py) > 24 && Math.hypot(px - cx, py - cy) <= RIM_REACH) return true;
      }
    }
    return false;
  }

  /** Call right after the scene was rendered to the canvas. */
  render(scene, camera) {
    if (!this.active) return;
    const r = this.renderer;
    const background = scene.background, override = scene.overrideMaterial, autoClear = r.autoClear;
    const alpha = r.getClearAlpha();
    r.getClearColor(this.clearColor);
    this.layers.mask = camera.layers.mask;
    scene.background = null;
    scene.overrideMaterial = this.maskMaterial;
    r.setRenderTarget(this.target);
    r.setClearColor(0x000000, 0);
    r.clear();
    r.autoClear = false;
    for (const kind of ['highlight', 'hover', 'select']) {
      if (!this.sets[kind].length) continue;
      camera.layers.set(LAYER[kind]);
      this.maskMaterial.color.setHex(CHANNEL[kind]);
      r.render(scene, camera);
    }
    camera.layers.mask = this.layers.mask;
    scene.background = background;
    scene.overrideMaterial = override;
    r.setRenderTarget(null);
    r.setClearColor(this.clearColor, alpha);
    r.render(this.quadScene, this.quadCamera);
    r.autoClear = autoClear;
    this.fresh = true;
  }

  dispose() {
    for (const kind of Object.keys(this.sets)) this.set(kind, []);
    this.target.dispose();
    this.maskMaterial.dispose();
    this.material.dispose();
    this.quad.geometry.dispose();
  }
}
