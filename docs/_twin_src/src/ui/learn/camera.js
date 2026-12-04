// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Tour camera for small equipment. Pure logic over the scene's public API
// (README section 4 and its additions): no DOM, no three.js.
//
// The scene frames low equipment (a decanter, a pump) from almost straight
// above, so that the pipe rack next to it cannot hide it. That is safe for a
// click in Explore, but in a tour the unit is the subject of the stop and a
// plan view of a small vessel teaches little. `closeUp` looks for a 3/4 view
// from the side instead: it tries eight compass directions around the unit,
// asks the scene's picker how much of the unit a viewer would really see from
// each, and flies to the clearest one. When none is clear it leaves the
// scene's own framing in place.
//
// A scene that brings its own close-up can expose
//   scene.closeUp(unitId, {duration}) -> boolean
// and this module then only forwards to it.

const DIRECTIONS = 8;

function spherical(pose) {
  const [px, py, pz] = pose.position;
  const [tx, ty, tz] = pose.target;
  const x = px - tx; const y = py - ty; const z = pz - tz;
  const r = Math.hypot(x, y, z);
  return { r, phi: r > 0 ? Math.acos(Math.min(1, Math.max(-1, y / r))) : 0, theta: Math.atan2(x, z) };
}

/** Camera pose at distance r from `target`, `phi` off the vertical, compass angle `theta`. */
export function poseAt(target, r, phi, theta) {
  return {
    position: [
      target[0] + r * Math.sin(phi) * Math.sin(theta),
      target[1] + r * Math.cos(phi),
      target[2] + r * Math.sin(phi) * Math.cos(theta),
    ],
    target: [...target],
  };
}

const validPose = (p) => Array.isArray(p?.position) && Array.isArray(p?.target)
  && [...p.position, ...p.target].every((v) => Number.isFinite(v));

/**
 * Share (0..1) of a small screen patch around the unit in which a click
 * would select the unit: 0 when pipes or other equipment cover it.
 */
export function visibleShare(scene, unitId, { grid = 5, spacing = 28 } = {}) {
  const at = scene.unitScreenPosition(unitId);
  if (!at || !at.visible) return 0;
  const half = (grid - 1) / 2;
  let hits = 0;
  for (let i = 0; i < grid; i++) {
    for (let j = 0; j < grid; j++) {
      const hit = scene.pick(at.x + (i - half) * spacing, at.y + (j - half) * spacing);
      if (hit && hit.type === 'unit' && hit.id === unitId) hits += 1;
    }
  }
  return hits / (grid * grid);
}

/**
 * Fly to an oblique close-up of one small unit.
 *
 * @param {object} scene    the scene API (ctx.scene); may be missing
 * @param {string} unitId
 * @param {object} [opts]
 * @param {number} [opts.duration]     ms of the flight (0 = jump)
 * @param {number} [opts.steep=0.6]    the close-up only replaces a framing steeper than this (rad off the vertical)
 * @param {number} [opts.polar=1.0]    elevation of the close-up (rad off the vertical, about 57 degrees)
 * @param {number} [opts.zoom=0.8]     distance as a share of the scene's own framing distance
 * @param {number} [opts.minDistance=9]
 * @param {number} [opts.minShare=0.3] least visible share that is worth leaving the scene's framing for
 * @returns {boolean} true when the camera is flying to a close-up; false when
 *   the scene's own framing was left as it is (tall unit, hidden unit, no scene)
 */
export function closeUp(scene, unitId, { duration, steep = 0.6, polar = 1.0, zoom = 0.8, minDistance = 9, minShare = 0.3 } = {}) {
  if (!scene || !unitId) return false;
  if (typeof scene.closeUp === 'function') return !!scene.closeUp(unitId, { duration });
  for (const fn of ['focus', 'getPose', 'setPose', 'pick', 'unitScreenPosition']) {
    if (typeof scene[fn] !== 'function') return false;
  }
  const start = scene.getPose();
  if (!validPose(start)) return false;
  const target = { type: 'unit', id: unitId };
  // the scene's own framing gives the look-at point and a distance that fits the unit
  if (scene.focus(target, { duration: 0 }) === false) return false;
  const framed = scene.getPose();
  const own = validPose(framed) ? spherical(framed) : null;
  const again = () => { scene.setPose(start, { duration: 0 }); scene.focus(target, { duration }); };
  if (!own || !(own.r > 0) || own.phi >= steep) { again(); return false; }   // already seen from the side

  const heading = spherical(start).theta;
  const r = Math.max(minDistance, own.r * zoom);
  let best = null;
  for (let k = 0; k < DIRECTIONS; k++) {
    // nearest compass directions first (0, +45, -45, +90, ...): the camera turns as little as it can
    const turn = Math.ceil(k / 2) * (k % 2 ? 1 : -1);
    const pose = poseAt(framed.target, r, polar, heading + (turn * 2 * Math.PI) / DIRECTIONS);
    scene.setPose(pose, { duration: 0 });
    const share = visibleShare(scene, unitId);
    if (!best || share > best.share + 0.1) best = { pose, share };   // a longer turn must be clearly better
    if (best.share >= 0.9) break;
  }
  if (!best || best.share < minShare) { again(); return false; }
  scene.setPose(start, { duration: 0 });
  scene.setPose(best.pose, { duration });
  return true;
}
