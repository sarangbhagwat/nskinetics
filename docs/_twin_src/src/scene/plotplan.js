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
//     evaporators, the fermentor battery, distillation and dehydration, and
//     at the east gate the product tank farm and the truck loading rack;
//   south of the rack, what serves or follows it: wastewater treatment at
//     the west end, the utilities next to it (the boiler burns the biogas),
//     stillage processing with the DDGS dryer and its store below the beer
//     column whose bottoms it takes, then the control room.
//
// Separation rules behind the order (checked by `siteIssues` in layout.js):
//   * fired equipment (boiler, dryer burners, thermal oxidizer) stands at
//     least 60 m from the flammable product tanks: the tank farm is on the
//     other side of the rack from the dryer, east of the distillation block;
//   * the boiler is not next to the grain silos and elevator (dust);
//   * the cooling tower stands at the outer edge, away from the boiler, so
//     its plume does not drift into the boiler air intake;
//   * product tanks share one bund and stand half a diameter apart (in the
//     spirit of NFPA 30); their pumps and the loading rack are outside it;
//   * the bund holds 110 % of its largest tank in any scenario, net of the
//     ground the tanks stand on, behind a wall no higher than 1.8 m (higher
//     walls need special access): the bund is made deep enough for that;
//   * road tankers load at a rack on the perimeter road, not at the tank.
// Rows are listed from the rack outwards. The default view looks north from
// the south-west, so north of the rack the tall equipment stands in the back
// rows where it hides nothing.

export const PLOT_PLAN = {
  sides: {
    north: ['receiving', 'cook', 'sugar', 'fermentation', 'distillation', 'tankfarm', 'loading'],
    south: ['wastewater', 'utilities', 'stillage', 'control'],
  },
  blocks: {
    receiving: {
      areas: ['feedstock_acquisition'],
      rows: [['MH101', 'V102']],
    },
    cook: {
      areas: ['feedstock_saccharification'],
      rows: [
        ['V307', 'E313', 'V314', 'V310', 'V321'],          // slurry, jet cooker, liquefaction, saccharification
        ['V305', 'V301', 'V303', 'V317', 'V319'],          // dosing tanks behind their consumers
        ['V107', 'W106', 'V105', 'M104', 'MH103'],         // dry milling line, next to the silos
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
      areas: ['alcohol_recovery', 'ethanol_purification', 'isobutanol_purification'],
      title: 'Distillation and dehydration',
      rows: [
        ['D203', 'U202', 'D204'],                          // isobutanol stripper, decanter, drying column
        ['D201', 'D202', 'U201'],                          // beer column, rectifier, molecular sieves
        ['D205', 'D206', 'U203'],                          // ethanol-only train (idle in most scenarios)
      ],
    },
    utilities: {
      areas: ['boiler', 'cooling_utility_facilities', 'other_facilities', 'heat_exchanger_network'],
      title: 'Utilities',
      // boiler at the west end of the first row, cooling tower at the east end of the last
      rows: [['BT801', 'CWP901'], ['PWC901', 'HXN1001', 'CIP901', 'ADP901', 'FWT901'], ['CT901']],
      align: ['start', 'center', 'end'],
    },
    wastewater: {
      areas: ['wastewater_treatment'],
      rows: [['R701', 'R702'], ['R703', 'S704', 'S702', 'S703', 'Upgrading']],
    },
    stillage: {
      areas: ['DDGS_recovery'],
      // the DDGS store next to the dryer that fills it; its load-out is on the road behind
      rows: [['V601', 'C603', 'MH604', 'V605', 'C603_2'], ['Ev607'], ['MH612', 'D610', 'X611']],
      align: ['center', 'center', 'start'],
    },
    control: {
      fixed: { w: 44, d: 26 }, kind: 'control', title: 'Control room and MCC',
    },
    tankfarm: {
      areas: ['storage_and_handling'],
      // one row inside one bund: no pipe way between the tanks
      rows: [['V509', 'V511', 'V513', 'V514']],
    },
    loading: {
      fixed: { w: 30, d: 26 }, kind: 'loading', title: 'Truck loading',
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
  // Flammable product tanks that share a bund (dike) wall.
  bund: ['V509', 'V511', 'V513', 'V514'],
  // Net capacity of the bund as a share of its largest tank (the largest in any scenario), and its wall height in m.
  bundRule: { share: 1.1, wall: 1.8 },
  // Separation rules: [kinds or ids of group A, of group B, least distance in m, what it is about].
  // A name matches a unit id, or a part of the unit's kind.
  separation: [
    [['BT801', 'D610', 'X611'], ['V509', 'V511', 'V513', 'V514'], 60, 'fired equipment to flammable product storage'],
    [['BT801', 'D610', 'X611'], ['V102', 'MH101', 'MH103'], 30, 'fired equipment to grain handling (dust)'],
    [['BT801'], ['CT901'], 15, 'boiler to cooling tower'],
  ],
  // Boundary streams shown at grade with a truck instead of a rack tie-in.
  // Liquid products load at the truck loading rack; solids at their unit.
  trucks: ['corn', 'ethanol', 'isobutanol', 'DDGS', 'crude_oil'],
};
