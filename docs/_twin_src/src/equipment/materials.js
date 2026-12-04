// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Materials of the procedural equipment library.
//
// Every piece of equipment is a handful of merged meshes whose appearance is
// carried by VERTEX attributes instead of many materials, so a whole unit
// costs one or two draw calls:
//
//   color  (rgb or rgba, linear)  the palette colour of the part
//   aSurf  (roughness, metalness) the surface finish of the part
//
// The palette below is the single source of colour. Each part remembers the
// palette key it was painted with, which is what makes a unit re-themable
// (`setEquipmentTheme`), tintable for overlays (`tintEquipment`) and
// ghostable (`setGhost`) without rebuilding its geometry.
import * as THREE from 'three';

// ------------------------------------------------------------------ palette
// key: [light theme, dark theme, roughness, metalness]
// Metalness is kept moderate on purpose: the twin is lit by plain lights and
// may have no environment map, where a fully metallic surface renders black.
const P = {
  // --- construction materials
  steel:      [0xb7c1c9, 0x93a0ab, 0.62, 0.18],   // painted carbon steel (vessels, casings)
  steelDark:  [0x5f6c78, 0x56636f, 0.60, 0.25],   // structural steel, frames, supports
  stainless:  [0xd3d9dd, 0xb6c0c8, 0.34, 0.42],   // stainless process equipment
  insulation: [0xe3e5e3, 0xc3c9cc, 0.42, 0.32],   // aluminium cladding over insulation
  galvanized: [0x9da7ad, 0x7f8a92, 0.55, 0.30],   // grating, ladders, ducting
  concrete:   [0xb9b5ab, 0x86847f, 0.95, 0.00],   // foundations, basins
  yellow:     [0xf0b400, 0xd9a300, 0.60, 0.05],   // safety yellow: handrails, guards
  rubber:     [0x2c3137, 0x23282d, 0.85, 0.00],   // belts, seals, tyres
  pipe:       [0x8f9ca7, 0x76838e, 0.55, 0.25],   // process piping, nozzles
  flange:     [0x77848f, 0x64707b, 0.50, 0.35],   // flanges, bolting
  motor:      [0x2f6f9f, 0x3a78a8, 0.55, 0.15],   // electric motors, drives
  gear:       [0x3f7a5a, 0x3d7556, 0.55, 0.15],   // gearboxes, machine housings
  red:        [0xc2392b, 0xc2392b, 0.60, 0.05],   // fire protection
  brick:      [0xa9643f, 0x8f5536, 0.90, 0.00],   // refractory, burner blocks
  wall:       [0xcfd4d6, 0x98a2a9, 0.85, 0.02],   // building cladding
  roof:       [0x7f8b94, 0x5d6972, 0.75, 0.10],   // building roofs
  dark:       [0x3a4148, 0x2e353b, 0.70, 0.10],   // louvres, openings, shadowed parts
  copper:     [0xb9773f, 0xb9773f, 0.40, 0.45],   // heat-transfer tubes (cutaway)
  membrane:   [0xe9e4d2, 0xd6d1c0, 0.80, 0.00],   // membrane modules, filter media
  packing:    [0xc9c2b0, 0xb5ae9d, 0.85, 0.00],   // random packing, sieve beads
  zeolite:    [0xd9c7a0, 0xc7b58f, 0.90, 0.00],   // molecular sieve beads
  grain:      [0xd8b24a, 0xcba640, 0.90, 0.00],   // corn, meal
  ddgs:       [0x9a7440, 0x8d6a3a, 0.95, 0.00],   // distillers grains
  // --- service bands (never the only cue: tanks also differ in shape/fittings)
  svcWater:   [0x3f82c4, 0x4a8fd0, 0.60, 0.05],
  svcProduct: [0x2e9d6a, 0x35a873, 0.60, 0.05],
  svcSolvent: [0xd9822b, 0xe08c36, 0.60, 0.05],
  svcChem:    [0x8a63b8, 0x9670c4, 0.60, 0.05],
  svcSteam:   [0xd0d4d6, 0xb9bfc3, 0.45, 0.30],
  svcGas:     [0xe6c229, 0xe6c229, 0.60, 0.05],
  // --- cutaway
  section:    [0xe4572e, 0xf06a40, 0.70, 0.00],   // cut faces of a sectioned shell
  accent:     [0xff7a1a, 0xff8c33, 0.60, 0.00],   // highlighted internals (feed stage, spike nozzle)
  // --- fluids (drawn with the transparent material; alpha set per part)
  water:      [0x4a98cf, 0x57a4da, 0.15, 0.00],
  broth:      [0xc9a55c, 0xc9a55c, 0.25, 0.00],
  organic:    [0xe6b84a, 0xeec25a, 0.15, 0.00],
  ethanol:    [0xe6b84a, 0xeec25a, 0.15, 0.00],   // ethanol-rich liquid: gold
  isobutanol: [0xe2604e, 0xee6f5c, 0.15, 0.00],   // isobutanol-rich liquid: coral
  slurry:     [0xb89a5e, 0xb89a5e, 0.35, 0.00],
  vapor:      [0xdfeaf2, 0xdfeaf2, 0.30, 0.00],
  sludge:     [0x6b5a43, 0x6b5a43, 0.50, 0.00],
  flame:      [0xff8a1f, 0xff8a1f, 0.40, 0.00],
};

export const PALETTE_KEYS = Object.keys(P);

const scratch = new THREE.Color();

/**
 * Linear-space [r, g, b] of a colour key in a theme. A key is
 *   - a palette name ('steel', 'water', ...): its light or dark shade;
 *   - a mix key (`mixKey`): two palette colours blended, each in the theme's
 *     shade, so that the blend follows the theme too;
 *   - a function theme -> [r, g, b] (linear);
 *   - a hex number: a literal colour, the same in both themes.
 * Everything a unit is painted with goes through here, both when it is built
 * and when `setEquipmentTheme` repaints it, so the two always agree.
 */
export function colorOf(key, theme = 'light') {
  if (typeof key === 'function') return key(theme);
  if (key && typeof key === 'object' && key.mix) {
    const [ka, kb, w] = key.mix;
    const a = colorOf(ka, theme), b = colorOf(kb, theme);
    return [b[0] + (a[0] - b[0]) * w, b[1] + (a[1] - b[1]) * w, b[2] + (a[2] - b[2]) * w];
  }
  const hex = typeof key === 'number' ? key : (P[key] ?? P.steel)[theme === 'dark' ? 1 : 0];
  scratch.setHex(hex);
  return [scratch.r, scratch.g, scratch.b];
}

/** True if a colour key can look different in the other theme (everything but a literal hex colour). */
export function isThemed(key) {
  return typeof key !== 'number';
}

/** [roughness, metalness] of a colour key (hex colours and functions read as painted steel, a mix as its first colour). */
export function surfaceOf(key) {
  if (key && typeof key === 'object' && key.mix) return surfaceOf(key.mix[0]);
  const p = typeof key === 'string' ? (P[key] ?? P.steel) : P.steel;
  return [p[2], p[3]];
}

/** `THREE.Color` of a palette key, for one-off materials (liquids, beacons). */
export function paletteColor(key, theme = 'light') {
  const [r, g, b] = colorOf(key, theme);
  return new THREE.Color(r, g, b);
}

const CHEMICAL_KEYS = { water: 'water', ethanol: 'ethanol', isobutanol: 'isobutanol' };

/** Palette key of the liquid colour of a chemical ('Water', 'Ethanol', 'Isobutanol'; anything else reads as a generic organic). */
export function chemicalKey(name) {
  return CHEMICAL_KEYS[String(name ?? '').trim().toLowerCase()] ?? 'organic';
}

/**
 * Colour key of a two-component liquid: mass fraction `w` of `keyA` in `keyB`
 * (palette keys), mixed in linear space. Paint parts with the key itself
 * (`b.add(geometry, mixKey('ethanol', 'water', 0.4))`): it is resolved for the
 * theme at build time and again by `setEquipmentTheme`, without a rebuild.
 */
export function mixKey(keyA, keyB, w) {
  return Object.freeze({ mix: Object.freeze([keyA, keyB, Math.max(0, Math.min(1, Number(w) || 0))]) });
}

/**
 * The same mix resolved for one theme: {key, rgb: linear [r, g, b], hex}.
 * `rgb` and `hex` are a snapshot for that theme only; anything that is drawn
 * must be painted with `key` so that it follows a theme change.
 */
export function mixColor(keyA, keyB, w, theme = 'light') {
  const key = mixKey(keyA, keyB, w);
  const rgb = colorOf(key, theme);
  return { key, rgb, hex: new THREE.Color(rgb[0], rgb[1], rgb[2]).getHex() };
}

// --------------------------------------------------------------- materials
// Per-vertex roughness/metalness. In WebGLRenderer the standard shader is
// patched to read `aSurf`; any other renderer ignores the hook and falls back
// to the uniform roughness/metalness set below, which still looks right.
function patchSurface(material) {
  material.onBeforeCompile = (shader) => {
    shader.vertexShader = shader.vertexShader
      .replace('#include <common>', '#include <common>\nattribute vec2 aSurf;\nvarying vec2 vSurf;')
      .replace('#include <begin_vertex>', '#include <begin_vertex>\nvSurf = aSurf;');
    shader.fragmentShader = shader.fragmentShader
      .replace('#include <common>', '#include <common>\nvarying vec2 vSurf;')
      .replace('#include <roughnessmap_fragment>', '#include <roughnessmap_fragment>\nroughnessFactor = clamp(vSurf.x, 0.04, 1.0);')
      .replace('#include <metalnessmap_fragment>', '#include <metalnessmap_fragment>\nmetalnessFactor = clamp(vSurf.y, 0.0, 1.0);');
  };
  material.customProgramCacheKey = () => 'twin-equipment-surf';
  return material;
}

/**
 * Create one of the three equipment materials. Each unit owns its instances
 * (so it can be tinted or ghosted alone); the shader programs are shared.
 *
 *   solid   opaque, single sided: the closed outer geometry of a unit
 *   inner   opaque, double sided: sectioned shells and internals (open geometry)
 *   glass   transparent, double sided, rgba vertex colours: liquids, ghost shells
 */
export function createMaterial(kind) {
  let m;
  if (kind === 'glass') {
    m = new THREE.MeshStandardMaterial({
      vertexColors: true, transparent: true, depthWrite: false, side: THREE.DoubleSide,
      roughness: 0.2, metalness: 0.0,
    });
  } else {
    m = new THREE.MeshStandardMaterial({
      vertexColors: true, roughness: 0.6, metalness: 0.15,
      side: kind === 'inner' ? THREE.DoubleSide : THREE.FrontSide,
    });
    patchSurface(m);
  }
  m.name = `eq-${kind}`;
  m.userData.eqKind = kind;
  return m;
}

/** Plain (uniform colour) material for the few animated extras (liquid, beacon). */
export function createFluidMaterial(key, theme, opacity = 0.8) {
  return new THREE.MeshStandardMaterial({
    color: paletteColor(key, theme), transparent: opacity < 1, opacity,
    depthWrite: opacity >= 1, side: THREE.DoubleSide, roughness: 0.2, metalness: 0,
  });
}

// ------------------------------------------------- per-unit colour registry
// `group.userData.eq` (set by the builder) lists every vertex-coloured mesh of
// a unit: {meshes: [mesh], materials: [material], theme, tint, ghost}.
// A mesh keeps `userData.eqRanges` = [{start, count, key, shade}] (vertex
// ranges and the colour key they were painted with, see `colorOf`),
// `userData.eqBase` (the untinted colour array), `userData.eqAO` (the baked
// contact shading per vertex) and, for instanced meshes whose instance
// colours depend on the theme, `userData.eqInstanceColors` (theme -> colours).
// That is all `setEquipmentTheme` needs to repaint a unit in place.

function eqOf(group) {
  return group?.userData?.eq ?? null;
}

function writeColors(mesh, tint, strength) {
  const attr = mesh.geometry.getAttribute('color');
  const base = mesh.userData.eqBase;
  if (!attr || !base) return;
  const out = attr.array;
  const n = attr.itemSize;
  if (!tint) {
    out.set(base);
  } else {
    // Mix towards the tint but keep a little of each part's own lightness so
    // the equipment still reads as an object, not a silhouette.
    const k = strength;
    for (let i = 0; i < out.length; i += n) {
      const lum = 0.2126 * base[i] + 0.7152 * base[i + 1] + 0.0722 * base[i + 2];
      const f = 0.72 + 0.56 * Math.min(lum, 0.6);
      out[i] = base[i] * (1 - k) + tint.r * f * k;
      out[i + 1] = base[i + 1] * (1 - k) + tint.g * f * k;
      out[i + 2] = base[i + 2] * (1 - k) + tint.b * f * k;
      if (n === 4) out[i + 3] = base[i + 3];
    }
  }
  attr.needsUpdate = true;
}

/**
 * Recolour a whole unit for an overlay (temperature, cost, ...), or restore
 * its own colours with `null`.
 * @param {THREE.Group} group  a group returned by `buildEquipment`
 * @param {THREE.ColorRepresentation | null} color
 * @param {number} [strength=0.85]  0 keeps the palette, 1 is the flat tint
 */
export function tintEquipment(group, color, strength = 0.85) {
  const eq = eqOf(group);
  if (!eq) return;
  eq.tint = color == null ? null : new THREE.Color(color);
  eq.tintStrength = strength;
  for (const mesh of eq.meshes) {
    if (mesh.userData.eqNoTint) continue;
    writeColors(mesh, eq.tint, strength);
  }
}

/**
 * Draw a unit as a translucent ghost (inactive/bypassed in the scenario).
 * Internals opened by a cutaway are hidden while ghosted.
 */
export function setGhost(group, on, opacity = 0.22) {
  const eq = eqOf(group);
  if (!eq) return;
  eq.ghost = !!on;
  for (const m of eq.materials) {
    if (m.userData.eqKind === 'glass' || m.userData.eqFluid) continue;
    m.transparent = eq.ghost;
    m.opacity = eq.ghost ? opacity : 1;
    m.depthWrite = !eq.ghost;
    m.needsUpdate = true;
  }
  group.userData.onGhost?.(eq.ghost);
}

/**
 * Repaint a unit for the other theme, in place (no geometry is rebuilt; it
 * keeps tint, ghost and cutaway state). The result is identical, buffer for
 * buffer, to the same unit built fresh in that theme: every theme-dependent
 * colour is resolved again from its colour key, including the composition
 * colours (`mixKey`), per-instance colours and the materials kinds registered
 * with `Builder.onTheme`. A cutaway opened later is built in the new theme.
 */
export function setEquipmentTheme(group, theme) {
  const eq = eqOf(group);
  if (!eq || eq.theme === theme) return;
  eq.theme = theme;
  for (const mesh of eq.meshes) {
    const ranges = mesh.userData.eqRanges;
    const base = mesh.userData.eqBase;
    if (!ranges || !base) continue;
    const n = mesh.geometry.getAttribute('color').itemSize;
    const ao = mesh.userData.eqAO;
    for (const r of ranges) {
      if (!isThemed(r.key)) continue;                 // literal colours do not change with the theme
      const [cr, cg, cb] = colorOf(r.key, theme);
      for (let v = r.start; v < r.start + r.count; v++) {
        // the same arithmetic, in the same order, as mergeParts: a repainted unit is identical to a fresh one
        let f = r.shade;
        if (ao) f *= ao[v];
        base[v * n] = cr * f; base[v * n + 1] = cg * f; base[v * n + 2] = cb * f;
      }
    }
    writeColors(mesh, mesh.userData.eqNoTint ? null : eq.tint, eq.tintStrength ?? 0.85);
    // per-instance colours that depend on the theme (composition-coloured tray liquid, ...)
    const perInstance = mesh.userData.eqInstanceColors;
    if (perInstance && mesh.isInstancedMesh) {
      const colors = perInstance(theme);
      for (let i = 0; i < mesh.count; i++) mesh.setColorAt(i, scratch.setRGB(colors[i][0], colors[i][1], colors[i][2]));
      if (mesh.instanceColor) mesh.instanceColor.needsUpdate = true;
    }
  }
  // materials and extras with their own colours (registered with Builder.onTheme / userData.onTheme)
  group.userData.onTheme?.(theme);
}

/** Free every geometry and material of a unit (also the lazily built cutaway). */
export function disposeEquipment(group) {
  if (!group) return;
  group.traverse((o) => {
    if (o.geometry) o.geometry.dispose();
    const mats = Array.isArray(o.material) ? o.material : (o.material ? [o.material] : []);
    for (const m of mats) m.dispose();
    if (o.isInstancedMesh) o.dispose();
  });
  const eq = eqOf(group);
  if (eq) { eq.meshes.length = 0; eq.materials.length = 0; }
  group.clear();
}
