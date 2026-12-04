// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// The learning UI's only door to the 3D scene API (README section 4). Pure:
// no DOM, no three.js.
//
// The application also runs without its 3D view: when WebGL is missing,
// src/main.js sets `ctx.scene = null` and the shell shows "3D view
// unavailable". Tours then run as narrated walkthroughs and exercises work as
// usual, so nothing here may assume a scene. Every call goes through
// `sceneAccess`, which answers null (or does nothing) when the scene, the
// method or its result is missing, and never throws.

const NUMBERS = (list) => Array.isArray(list) && list.length === 3 && list.every((v) => Number.isFinite(v));

/**
 * @param {() => object|null|undefined} getScene  reads the current scene (ctx.scene)
 * @returns {{available, unitSize, getPose, isolate}}
 */
export function sceneAccess(getScene) {
  const scene = () => {
    try { return getScene() ?? null; } catch (err) { return null; }
  };
  const call = (name, args = []) => {
    const s = scene();
    if (!s || typeof s[name] !== 'function') return undefined;
    try { return s[name](...args); } catch (err) { return undefined; }
  };
  return {
    /**
     * False only when the application says it has no 3D view (`ctx.scene ===
     * null`). A scene that is not attached yet, or a page without one that
     * still listens to the bus (the dev harness), counts as available.
     */
    available() {
      try { return getScene() !== null; } catch (err) { return true; }
    },
    /** Drawn size of a unit in metres, {w, d, h}, or null. */
    unitSize(unitId) {
      const list = call('listUnits');
      const u = Array.isArray(list) ? list.find((x) => x && x.id === unitId) : null;
      return u && [u.w, u.d, u.h].every((v) => Number.isFinite(v)) ? { w: u.w, d: u.d, h: u.h } : null;
    },
    /** The camera pose {position: [x, y, z], target: [x, y, z]}, or null. */
    getPose() {
      const p = call('getPose');
      return p && NUMBERS(p.position) && NUMBERS(p.target) ? { position: [...p.position], target: [...p.target] } : null;
    },
    /** Isolate a unit from its surroundings, or end the isolation (null). */
    isolate(unitId) { call('isolate', [unitId]); },
  };
}
