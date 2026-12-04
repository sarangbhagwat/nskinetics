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
import { PIPE_R_MIN, PIPE_R_MAX, PIPE_R_IDLE, PIPE_EXAGGERATION, PIPE_VELOCITY } from './constants.js';

/** Fluid class of a stream state: 'liquid' | 'gas' | 'solid' | 'mixed' (a "liquid" lighter than 50 kg/m3 is a gas). */
export function fluidClass(st) {
  if (st?.F_vol > 0 && st.F_mass / st.F_vol < 50) return 'gas';
  return { l: 'liquid', g: 'gas', s: 'solid', mixed: 'mixed' }[st?.phase] ?? 'liquid';
}

/** Nominal bore (m) of a stream: the diameter that carries its volume flow at the typical velocity of its class. */
export function nominalBore(st) {
  if (!(st?.F_vol > 0)) return 0;
  return Math.sqrt((4 * st.F_vol / 3600) / (Math.PI * PIPE_VELOCITY[fluidClass(st)]));
}

/**
 * Drawn pipe radius: PIPE_EXAGGERATION times the nominal bore, between a
 * visibility floor and a cap. Monotonic in the flow within a fluid class.
 */
export function pipeRadius(st) {
  if (!(st?.F_mass > 0)) return PIPE_R_IDLE;
  return Math.min(PIPE_R_MAX, Math.max(PIPE_R_MIN, (PIPE_EXAGGERATION * nominalBore(st)) / 2));
}

/**
 * The radius the pipe router keeps free for each stream: the largest radius
 * the pipe takes in this scenario under any overlay (the mass-flow overlay
 * widens some pipes), so pipes that run free without an overlay also do with one.
 * @returns {(streamId: string) => number}
 */
export function routeRadius(data, scenario) {
  let scale = null;
  try { scale = overlayScale('mass_flow', scenario); } catch { scale = null; }
  return (id) => {
    const st = data.streamState(id, scenario);
    const base = pipeRadius(st);
    if (!scale || !(st?.F_mass > 0)) return base;
    const v = scale.streamValue(id);
    return Math.max(base, Math.min(PIPE_R_MAX, 0.04 + 0.24 * Math.pow(scalePosition(scale, v), 1.3)));
  };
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
 * @param {object} o {data, scenario, overlay, palette, highlight: {active, units: Set, streams: Set},
 *   only: Set<streamId>|null  the pipes of an isolated unit; all others are veiled (thin, translucent),
 *   ducts: Set<streamId>|null  streams that run between solids ports of the equipment: drawn as conveyor ducts}
 * @returns {{scale, styleOf(streamId), tintOf(unitId)}}
 */
export function makeAppearance({ data, scenario, overlay, palette, highlight, only = null, ducts = null }) {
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
    let radius = pipeRadius(st);
    // a stream between solids ports of the equipment (chutes, conveyors) is conveyed solids whatever its phase label
    const cls = flowing && ducts?.has(id) ? 'solid' : fluidClass(st);
    let color, band = false;
    if (scale) {
      const v = flowing ? scale.streamValue(id) : null;
      const hex = v == null ? null : scale.colorOf(v);
      color = hex ? tmp.set(hex).clone() : neutral;
      // "where does the mass go?": width carries the value too
      if (scale.id === 'mass_flow' && flowing) radius = Math.min(PIPE_R_MAX, 0.04 + 0.24 * Math.pow(scalePosition(scale, v), 1.3));
    } else if (!flowing) color = service.idle;
    else if (s?.role === 'product') color = service.product;
    else if (s?.role === 'utility') { color = service.utility; band = true; }
    else color = service[cls];
    const dimmed = highlight.active && !highlight.streams.has(id);
    if (dimmed) color = color.clone().lerp(dim, 0.86);
    // cues that do not rely on colour: a square duct for conveyed solids, rings on utilities, a broken line without flow
    const duct = flowing && cls === 'solid';
    if (only && !only.has(id)) return { radius: Math.min(radius, 0.03), color: color.clone().lerp(dim, 0.6), speed: 0, flowing, dash: false, veil: true, duct };
    return { radius, color, speed: dashSpeed(st?.F_vol), flowing, dash: flowing && !dimmed, band: band && !dimmed, gap: !flowing, duct };
  }

  function tintOf(id) {
    if (!scale) return null;
    const v = scale.unitValue(id);
    const hex = v == null ? null : scale.colorOf(v);
    return hex ?? palette.neutral;
  }

  return { scale, styleOf, tintOf };
}
