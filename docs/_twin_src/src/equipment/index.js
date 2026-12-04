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
    b.notes.push(`Builder for kind "${kind}" failed: ${err.message}`);
  }
  const group = assemble(b, kind);
  bindRegistry(group, env);
  return group;
}

export { tintEquipment, setGhost, setEquipmentTheme, disposeEquipment, PALETTE_KEYS, paletteColor } from './materials.js';
export { bestUnitState } from './design.js';
export { guessKind } from './classify.js';
