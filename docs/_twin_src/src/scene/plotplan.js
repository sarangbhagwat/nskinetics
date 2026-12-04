// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// The hand-tuned part of the plot plan: which process areas form which block,
// on which side of the main pipe rack, and which large equipment stands in
// which row. Everything else (sizes, spacing, pump strips, pipe ways) is
// computed by layout.js from the equipment footprints and the stream graph.
//
// Robustness: unit ids listed here that do not exist are ignored; units of
// the data that are listed nowhere are appended to the last row of the first
// block that names their area (or to a block generated for the area).
//
// Engineering logic of the arrangement (a corn dry-grind plant, flow from
// west to east along the rack):
//   north of the rack, the process train in order: grain receiving and
//     silos, milling and cook/liquefaction/saccharification, the sugar
//     evaporators, the fermentor battery, then distillation and dehydration;
//   south of the rack, what serves or follows it: utilities next to the
//     front end (the boiler burns the cleaning rejects and the biogas),
//     wastewater treatment, stillage processing and the DDGS dryer below the
//     beer column whose bottoms it takes, and the product tank farm with the
//     loadout at the east gate.
// Rows are listed from the rack outwards; short equipment goes in front of
// tall equipment so the default view (from the south-west) hides little.

export const PLOT_PLAN = {
  sides: {
    north: ['receiving', 'cook', 'sugar', 'fermentation', 'distillation', 'dehydration'],
    south: ['utilities', 'wastewater', 'stillage', 'tankfarm'],
  },
  blocks: {
    receiving: {
      areas: ['feedstock_acquisition'],
      rows: [['MH101', 'V102']],
    },
    cook: {
      areas: ['feedstock_saccharification'],
      rows: [
        ['V307', 'E313', 'V314', 'V310', 'V321'],
        // dosing tanks behind their consumers, the dry milling line between them
        ['V305', 'V301', 'V303', 'V107', 'W106', 'V105', 'M104', 'MH103', 'V317', 'V319'],
      ],
    },
    sugar: {
      areas: ['sugar_solution_preparation'],
      rows: [['F301'], ['F302']],
    },
    fermentation: {
      areas: ['fermentation'],
      // compressor, yeast tank, vent scrubber and beer well in front of the battery
      rows: [['K330', 'V403', 'V409', 'V412'], ['V406']],
    },
    distillation: {
      areas: ['alcohol_recovery', 'isobutanol_purification'],
      rows: [['D201', 'D202'], ['D203', 'U202', 'D204']],
    },
    dehydration: {
      areas: ['ethanol_purification'],
      // the ethanol-only train (inactive in most scenarios) stands behind
      rows: [['U201'], ['D205', 'D206', 'U203']],
    },
    utilities: {
      areas: ['boiler', 'cooling_utility_facilities', 'other_facilities', 'heat_exchanger_network'],
      title: 'Utilities',
      rows: [['BT801', 'PWC901', 'HXN1001', 'CIP901', 'ADP901'], ['CT901', 'CWP901', 'FWT901']],
    },
    wastewater: {
      areas: ['wastewater_treatment'],
      rows: [['R701', 'R702', 'R703', 'S704'], ['S702', 'S703', 'Upgrading']],
    },
    stillage: {
      areas: ['DDGS_recovery'],
      rows: [['V601', 'C603', 'V605', 'Ev607', 'C603_2'], ['MH604', 'D610', 'X611']],
    },
    tankfarm: {
      areas: ['storage_and_handling'],
      rows: [['V509', 'V511', 'V513', 'V514'], ['MH612']],
    },
  },
  // Quarter turns about +Y (counter-clockwise seen from above). The library
  // draws equipment with inlets on -X and outlets on +X, which is already the
  // west -> east direction of the plant.
  yaw: {
    V102: 3,          // silo row perpendicular to the rack, outlet towards it
    V303: 3,          // horizontal ammonia bullet end-on to the rack
  },
  // Low equipment that stands in the pump strip although it is not a pump.
  aux: ['HX101', 'E402', 'H301', 'H302', 'H601', 'H201', 'H202', 'H203', 'H204', 'H205', 'H206'],
  // Anchor of a pump-strip item when the stream graph alone would pick badly.
  anchor: {},
  // Boundary streams shown at grade with a truck instead of a rack tie-in.
  trucks: ['corn', 'ethanol', 'isobutanol', 'DDGS', 'crude_oil'],
};
