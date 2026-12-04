// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Fallback mapping from a BioSTEAM class name to an equipment kind, used
// only when a unit record carries no (or an unknown) `kind`. The exporter's
// `units[i].kind` is authoritative.

const RULES = [
  [/GrainHandling|CleaningSystem|DDGSHandling/i, 'grain_handling'],
  [/CornStorage|Silo/i, 'silo'],
  [/HammerMill|Mill$/i, 'hammer_mill'],
  [/Conveyor|ScrewFeeder|ConveyingBelt/i, 'conveyor'],
  [/Hopper|SurgeTank$|WeighTank|Bin$/i, 'hopper'],
  [/StorageTank/i, 'storage_tank'],
  [/FireWater/i, 'fire_water_tank'],
  [/MixTank|SlurryMixTank|Liquefaction|CookedSlurry|Saccharification/i, 'mix_tank'],
  [/JetCooker/i, 'jet_cooker'],
  [/Pump/i, 'pump'],
  [/Compressor|Blower|Turbine/i, 'compressor'],
  [/Valve/i, 'valve'],
  [/HeatExchangerNetwork/i, 'heat_exchanger_network'],
  [/^HX|HeatExchanger/i, 'heat_exchanger'],
  [/Evaporator/i, 'evaporator'],
  [/Ferment|Bioreactor|BatchReactor/i, 'fermentor'],
  [/Scrubber|Absorber|Stripper/i, 'scrubber'],
  [/Distillation|Column/i, 'distillation_column'],
  [/MolecularSieve|Adsorption/i, 'molecular_sieve'],
  [/Settler|Decanter(?!Centrifuge)|LLE/i, 'decanter'],
  [/Centrifuge/i, 'centrifuge'],
  [/DrumDryer|Dryer/i, 'drum_dryer'],
  [/ThermalOxidizer|Oxidizer|Flare/i, 'thermal_oxidizer'],
  [/InternalCirculation|UASB|AnaerobicDigest/i, 'anaerobic_reactor'],
  [/MBR|MembraneBioreactor/i, 'membrane_bioreactor'],
  [/PolishingFilter|Filter/i, 'filter'],
  [/BeltThickener|Thickener/i, 'belt_thickener'],
  [/ReverseOsmosis/i, 'reverse_osmosis'],
  [/BiogasUpgrading/i, 'biogas_upgrading'],
  [/BoilerTurbogenerator|Boiler/i, 'boiler_turbogenerator'],
  [/CoolingTower/i, 'cooling_tower'],
  [/ChilledWater|Refrigeration|Chiller/i, 'chiller'],
  [/ProcessWaterCenter/i, 'process_water_center'],
  [/CIP/i, 'cip_package'],
  [/AirDistribution/i, 'air_package'],
  [/Splitter/i, 'splitter'],
  [/Mixer|Junction/i, 'mixer'],
  [/Tank/i, 'tank'],
];

/** Best-effort equipment kind of a unit record ({cls, line}). */
export function guessKind(unit) {
  const cls = unit?.cls ?? '';
  for (const [re, kind] of RULES) if (re.test(cls)) return kind;
  const line = unit?.line ?? '';
  for (const [re, kind] of RULES) if (re.test(line.replace(/\s+/g, ''))) return kind;
  return 'generic';
}
