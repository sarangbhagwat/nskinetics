// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Dimensions of the plot plan and of the piping system, in metres.
// Scene axes: +X east, +Y up, +Z south (README, Conventions). The main pipe
// rack runs west -> east along z = 0; process blocks sit north (z < 0) and
// south (z > 0) of it.

// ------------------------------------------------------------- plot plan
export const RACK_HALF = 4.2;        // half width of the main pipe rack
export const RACK_BAY = 8;             // spacing of the rack bents along the rack, m
export const RACK_EDGE = 1.4;        // clear strip between the rack and the first equipment
export const SUB_WIDTH = 4.2;        // width of a sub-rack (corridor between two equipment rows)
export const ROW_BACK = 1.6;         // clear strip behind an equipment row
export const AUX_GAP = 1.6;          // between the pump strip and the equipment row it serves
export const AISLE = 10;             // gap between two blocks (access road + N-S pipe way)
export const BLOCK_PAD = 2.5;        // pad margin around the equipment of a block
export const GAP_MAIN = 2.6;         // minimum gap between two units of a row
export const GAP_AUX = 1.3;          // minimum gap between two pumps / tees of a pump strip
export const AUX_MAX_HEIGHT = 3.9;   // taller equipment never stands in a pump strip (pipes pass over it)
export const SITE_MARGIN = 26;       // from the outermost pad to the fence
export const ROAD_WIDTH = 7;

// ---------------------------------------------------------------- piping
// The classic rack rule: east-west runs and north-south runs travel at
// different elevations, so two pipes that cross in plan never collide.
export const Y_NS = 4.5;             // north-south runs (connectors, aisles)
export const Y_EW = 5.3;             // east-west runs, first tier (rack and sub-racks)
export const TIER_STEP = 1.2;        // each further tier of lanes (a crossing tier passes half way between two)
export const LANE_PITCH = 0.62;      // centre to centre distance of two lanes
export const PORT_CLEAR = 0.75;      // a pipe leaves the footprint of its unit by this much
export const PORT_PITCH = 0.42;      // spacing of parallel drops on one side of a unit
export const STUB = 0.45;            // straight length out of a nozzle
export const Y_MIN = 0.3;            // lowest pipe centreline above grade
export const DIRECT_MAX = 26;        // longest "direct" (grade level) connection between neighbours

// ---------------------------------------------------------------- pipes
// A pipe is drawn PIPE_EXAGGERATION times its nominal bore (the bore that
// carries its volume flow at a typical line velocity), with a floor so that
// dosing lines stay visible and a cap so that the big gas ducts fit the lanes.
export const PIPE_EXAGGERATION = 1.5;
export const PIPE_VELOCITY = { liquid: 1.8, gas: 18, solid: 1.0, mixed: 4 };   // m/s
export const PIPE_R_MIN = 0.03;      // floor: 60 mm drawn diameter
export const PIPE_R_MAX = 0.28;      // cap: 560 mm drawn diameter
export const PIPE_R_IDLE = 0.03;     // zero-flow pipe (ghosted)
export const PIPE_SIDES = 8;
export const DASH_PERIOD = 3.6;      // metres between two flow dashes
