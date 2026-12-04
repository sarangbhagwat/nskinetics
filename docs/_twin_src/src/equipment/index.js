// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Procedural 3D equipment library of the digital twin (README section 3).
//
//   import { KINDS, buildEquipment, tintEquipment, setGhost } from '../equipment/index.js';
//   const group = buildEquipment(unit, data.unitState(unit.id), {theme: 'dark', detail: 'high'});
//   scene.add(group);                       // footprint centred on X/Z, base at Y = 0, metres
//   group.userData.ports.ins[0].position;   // group-local nozzle of unit.ins[0]
//   group.userData.setCutaway(true);        // internals
//   group.userData.update?.(dt, t, flowing) // per frame
//
// Every kind is one builder function `(b, design, env)` drawing on a
// `Builder` (builder.js); `assemble` turns the result into the contract group.
import { Builder, assemble, createEnv, bindRegistry } from './builder.js';
import { guessKind } from './classify.js';
import { disposeEquipment } from './materials.js';
import * as vessels from './kinds/vessels.js';
import * as piping from './kinds/piping.js';
import * as columns from './kinds/columns.js';
import { fermentor } from './kinds/fermentor.js';
import * as heat from './kinds/heat.js';
import * as solids from './kinds/solids.js';
import * as machines from './kinds/machines.js';
import * as separation from './kinds/separation.js';
import * as wastewater from './kinds/wastewater.js';
import * as utilities from './kinds/utilities.js';

const BUILDERS = {
  ...vessels, ...piping, ...columns, fermentor, ...heat, ...solids,
  ...machines, ...separation, ...wastewater, ...utilities,
};

/** Every equipment kind, in the order of README section 3. */
export const KINDS = [
  'grain_handling', 'silo', 'hammer_mill', 'conveyor', 'hopper', 'tank', 'mix_tank', 'storage_tank',
  'jet_cooker', 'pump', 'compressor', 'valve', 'heat_exchanger', 'evaporator', 'fermentor', 'scrubber',
  'distillation_column', 'molecular_sieve', 'decanter', 'centrifuge', 'drum_dryer', 'thermal_oxidizer',
  'mixer', 'splitter', 'anaerobic_reactor', 'membrane_bioreactor', 'filter', 'belt_thickener',
  'reverse_osmosis', 'boiler_turbogenerator', 'cooling_tower', 'chiller', 'heat_exchanger_network',
  'process_water_center', 'cip_package', 'air_package', 'fire_water_tank', 'biogas_upgrading', 'generic',
];
const KIND_SET = new Set(KINDS);

/**
 * The kinds whose model has a cutaway (`userData.hasCutaway === true`): the
 * single source of truth for cutaway buttons, tours and labels. Every kind
 * except pumps, valves, splitters, the chiller and the heat-exchanger
 * network, which have nothing instructive inside at this level of detail.
 * The contract checks fail if a built unit disagrees with this list.
 */
export const CUTAWAY_KINDS = Object.freeze(KINDS.filter((k) => !['pump', 'valve', 'splitter', 'chiller', 'heat_exchanger_network'].includes(k)));
const CUTAWAY_SET = new Set(CUTAWAY_KINDS);

/** True if units of this kind (a kind name or a unit record) have a cutaway. */
export function supportsCutaway(kindOrUnit) {
  return CUTAWAY_SET.has(typeof kindOrUnit === 'string' ? kindOrUnit : kindOf(kindOrUnit));
}

/** The kind a unit record is drawn as (`unit.kind`, else guessed from its class, else 'generic'). */
export function kindOf(unit) {
  if (unit && KIND_SET.has(unit.kind)) return unit.kind;
  const guess = guessKind(unit);
  return KIND_SET.has(guess) ? guess : 'generic';
}

/**
 * Build the 3D model of one unit.
 * @param {object} unit       record of data.units ({id, kind, cls, ins, outs, ...})
 * @param {object} [unitState] record of data.unitState(...) (design results); may be missing/inactive
 * @param {object} [options]  {theme: 'light'|'dark', detail: 'high'|'low', cutawayFollow: boolean}
 * @returns {THREE.Group} see README section 3 for `group.userData`
 */
export function buildEquipment(unit, unitState, options = {}) {
  let kind = kindOf(unit);
  let env = createEnv(unit, unitState, options);
  let b = new Builder(env);
  try {
    (BUILDERS[kind] ?? BUILDERS.generic)(b, env.design, env);
  } catch (err) {
    // A malformed design record must never take the scene down: draw the generic vessel.
    console.warn(`[equipment] ${unit?.id ?? '?'} (${kind}) failed, drawing a generic vessel:`, err);
    env = createEnv(unit, undefined, options);
    b = new Builder(env);
    BUILDERS.generic(b, env.design, env);
    b.notes.push(`The 3D model of this unit could not be built from its data (${err.message}); a plain vessel is drawn in its place.`);
  }
  if (!env.design.active && !b.notes.some((n) => /not in use|bypassed/.test(n))) {
    b.note(env.design.bypassed
      ? 'This unit is bypassed in this scenario, so the simulation gives no design for it: it is drawn at a default size.'
      : 'This unit is not in use in this scenario, so the simulation gives no design for it: it is drawn at a default size.');
  }
  let bounds;
  if (env.detail === 'low' && options.sameEnvelope !== false) {
    // the envelope is defined by the high-detail model (see assemble)
    const ref = buildEquipment(unit, unitState, { ...options, detail: 'high' });
    bounds = ref.userData.eq.bounds.clone();
    disposeEquipment(ref);
  }
  const group = assemble(b, kind, { bounds });
  bindRegistry(group, env);
  return group;
}

/**
 * Measure a unit without keeping its model: builds it (high detail), reads
 * the contract values and disposes the geometry. Needs no DOM, canvas or
 * WebGL, so it runs in plain Node (a few milliseconds per unit) and is
 * deterministic: the same unit record and state always give the same result.
 * @returns {{kind, footprint: {w, d}, height, ports: {ins, outs}, labelAnchor,
 *            anchors, hasCutaway, notes, info, designActive}}
 */
export function measureEquipment(unit, unitState, options = {}) {
  const group = buildEquipment(unit, unitState, { ...options, detail: 'high' });
  const u = group.userData;
  const out = {
    kind: u.kind, footprint: { ...u.footprint }, height: u.height,
    ports: {
      ins: u.ports.ins.map((p) => ({ ...p, position: p.position.clone(), direction: p.direction.clone() })),
      outs: u.ports.outs.map((p) => ({ ...p, position: p.position.clone(), direction: p.direction.clone() })),
    },
    labelAnchor: u.labelAnchor.clone(),
    anchors: Object.fromEntries(Object.entries(u.anchors).map(([k, v]) => [k, v.clone()])),
    hasCutaway: u.hasCutaway, notes: [...u.notes], info: u.info, designActive: u.designActive,
  };
  disposeEquipment(group);
  return out;
}

export { tintEquipment, setGhost, setEquipmentTheme, disposeEquipment, PALETTE_KEYS, paletteColor, colorOf, chemicalKey, mixKey, mixColor } from './materials.js';
export { brothColor, brothProgress } from './kinds/fermentor.js';
export { bestUnitState } from './design.js';
export { guessKind } from './classify.js';
