// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// How data becomes appearance: the radius, colour and dash speed of every
// pipe, and the tint of every unit, for the active scenario and overlay.
// Overlay colours come ONLY from core/overlays.js (`overlayScale`), so the
// scene and the legend of the UI can never disagree.
import * as THREE from 'three';
import { overlayScale } from '../core/overlays.js';
import { PIPE_R_MIN, PIPE_R_MAX, PIPE_R_IDLE } from './constants.js';

/**
 * Pipe radius from mass flow: logarithmic, because flows span five decades
 * (1 kg/h of chemicals to 900 t/h of dryer gas), with a visibility floor.
 */
export function pipeRadius(F_mass) {
  if (!(F_mass > 0)) return PIPE_R_IDLE;
  const u = Math.min(1, Math.log10(1 + F_mass / 50) / 4.3);
  return PIPE_R_MIN + (PIPE_R_MAX - PIPE_R_MIN) * u;
}

/** Dash speed (m/s on screen) from volumetric flow: logarithmic and clamped, so everything visibly moves. */
export function dashSpeed(F_vol) {
  if (!(F_vol > 0)) return 0.7;
  return Math.min(4.2, 0.7 + 0.75 * Math.log10(1 + F_vol));
}

/** Position 0..1 of a value on an overlay scale (for the mass-flow width exaggeration). */
function scalePosition(scale, v) {
  if (v == null || scale.min == null || !(scale.max > scale.min)) return 0;
  const u = scale.log ? Math.log(Math.max(v, scale.min) / scale.min) / Math.log(scale.max / scale.min) : (v - scale.min) / (scale.max - scale.min);
  return Math.min(1, Math.max(0, u));
}

/**
 * @param {object} o {data, scenario, overlay, palette, highlight: {active, units: Set, streams: Set}}
 * @returns {{scale, styleOf(streamId), tintOf(unitId)}}
 */
export function makeAppearance({ data, scenario, overlay, palette, highlight }) {
  let scale = null;
  try { scale = overlayScale(overlay, scenario); } catch (err) { console.warn('[scene] overlay', overlay, err); }
  const neutral = new THREE.Color(palette.neutral);
  const dim = new THREE.Color(palette.dim);
  const service = Object.fromEntries(Object.entries(palette.pipe).map(([k, v]) => [k, new THREE.Color(v)]));
  const tmp = new THREE.Color();

  function styleOf(id) {
    const st = data.streamState(id, scenario);
    const s = data.stream(id);
    const flowing = !!st && st.F_mass > 0;
    let radius = pipeRadius(st?.F_mass);
    let color;
    if (scale) {
      const v = flowing ? scale.streamValue(id) : null;
      const hex = v == null ? null : scale.colorOf(v);
      color = hex ? tmp.set(hex).clone() : neutral;
      // "where does the mass go?": width carries the value too
      if (scale.id === 'mass_flow' && flowing) radius = 0.06 + 0.27 * Math.pow(scalePosition(scale, v), 1.3);
    } else if (!flowing) color = service.idle;
    else if (s?.role === 'product') color = service.product;
    else if (s?.role === 'utility') color = service.utility;
    else color = service[{ l: 'liquid', g: 'gas', s: 'solid', mixed: 'mixed' }[st.phase] ?? 'liquid'];
    const dimmed = highlight.active && !highlight.streams.has(id);
    if (dimmed) color = color.clone().lerp(dim, 0.86);
    return { radius, color, speed: dashSpeed(st?.F_vol), flowing, dash: flowing && !dimmed };
  }

  function tintOf(id) {
    if (!scale) return null;
    const v = scale.unitValue(id);
    const hex = v == null ? null : scale.colorOf(v);
    return hex ?? palette.neutral;
  }

  return { scale, styleOf, tintOf };
}
