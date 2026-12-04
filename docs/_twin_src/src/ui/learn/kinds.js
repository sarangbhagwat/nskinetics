// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Which equipment kinds have something to show in the cutaway view.
//
// The fact belongs to the equipment library (src/equipment): a built model
// says `group.userData.hasCutaway`. The library has no static list to import
// (the flag only exists on a built 3D group), so this is a mirror of it.
// tests/learn.test.mjs builds every kind and fails when the two disagree.
// If src/equipment/index.js ever exports such a list (`CUTAWAY_KINDS`),
// import it here and delete this one.

/**
 * Every kind whose 3D model opens in the cutaway view. Not in the list:
 * pump, valve, splitter, chiller and heat_exchanger_network, which are drawn
 * as closed fittings or packages.
 */
export const CUTAWAY_KINDS = new Set([
  'grain_handling', 'silo', 'hammer_mill', 'conveyor', 'hopper', 'tank', 'mix_tank', 'storage_tank',
  'jet_cooker', 'compressor', 'heat_exchanger', 'evaporator', 'fermentor', 'scrubber',
  'distillation_column', 'molecular_sieve', 'decanter', 'centrifuge', 'drum_dryer', 'thermal_oxidizer',
  'mixer', 'anaerobic_reactor', 'membrane_bioreactor', 'filter', 'belt_thickener', 'reverse_osmosis',
  'boiler_turbogenerator', 'cooling_tower', 'process_water_center', 'cip_package', 'air_package',
  'fire_water_tank', 'biogas_upgrading', 'generic',
]);

/** True when the cutaway view shows something for this kind of equipment. */
export function kindHasInternals(kind) {
  return CUTAWAY_KINDS.has(kind);
}
