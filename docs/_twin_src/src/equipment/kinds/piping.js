// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Piping items: mixer, splitter, valve, pump. They are small on purpose
// (a mixer in BioSTEAM is a pipe tee, not a vessel) but drawn larger than
// life so they can be found and picked: pumps are at least 1.5 m long.
import * as F from '../fittings.js';
import * as G from '../primitives.js';
import { clamp } from '../design.js';

const R = 0.13;           // header pipe radius of mixers and splitters, m
const Y = 0.85;           // header centreline above grade, m

/** Side branch k of a header: alternates +Z / -Z, marching along X. */
function branchSite(k, x0, pitch) {
  const side = k % 2 === 0 ? 1 : -1;
  return { x: x0 + Math.floor(k / 2) * pitch, side };
}

// -------------------------------------------------------------------- mixer
/**
 * Stream mixer: a pipe manifold. The first inlet runs straight through,
 * the others join through branch tees, and an in-line static mixer blends
 * the combined stream before the outlet.
 */
export function mixer(b) {
  const nIn = Math.max(1, b.nIns), nOut = Math.max(1, b.nOuts);
  const nb = nIn - 1 + (nOut - 1);
  const pitch = 0.55;
  const L = 1.7 + Math.ceil(Math.max(0, nIn - 1) / 2) * pitch + Math.ceil(Math.max(0, nOut - 1) / 2) * pitch;
  const xa = -L / 2, xb = L / 2;
  const xBranch = xa + 0.4;
  const xm0 = xBranch + Math.ceil(Math.max(0, nIn - 1) / 2) * pitch + 0.05;
  const xm1 = xm0 + 0.75;
  b.rod([xa + 0.1, Y, 0], [xm0, Y, 0], R, 'pipe');
  b.rod([xm1, Y, 0], [xb - 0.1, Y, 0], R, 'pipe');
  b.port('in', [xa + 0.1, Y, 0], [-1, 0, 0], { r: R, len: 0.1 });
  for (let k = 0; k < nIn - 1; k++) {
    const s = branchSite(k, xBranch, pitch);
    b.rod([s.x, Y, 0], [s.x, Y, s.side * 0.5], R * 0.8, 'pipe');
    b.port('in', [s.x, Y, s.side * 0.5], [0, 0, s.side], { r: R * 0.8, len: 0.12 });
  }
  // static mixer: a flanged spool slightly larger than the line (sectioned in the cutaway)
  const sh = b.shell(xm0, Y, 0, { axis: 'x', gap: 2.4 });
  sh.lathe([[R * 1.22, 0], [R * 1.22, xm1 - xm0]], 'stainless', { rim: false });
  b.flange([xm0, Y, 0], [1, 0, 0], R);
  b.flange([xm1, Y, 0], [1, 0, 0], R);
  for (let k = 0; k < nOut - 1; k++) {
    const s = branchSite(k, xm1 + 0.3, pitch);
    b.rod([s.x, Y, 0], [s.x, Y, s.side * 0.5], R * 0.8, 'pipe');
    b.port('out', [s.x, Y, s.side * 0.5], [0, 0, s.side], { r: R * 0.8, len: 0.12, index: k + 1 });
  }
  b.port('out', [xb - 0.1, Y, 0], [1, 0, 0], { r: R, len: 0.1, index: 0 });
  F.pipeSupport(b, xa + 0.22, Y, 0, R);
  F.pipeSupport(b, xb - 0.22, Y, 0, R);
  b.info = { inlets: nIn, outlets: nOut, branches: nb };
  b.note('A mixer is only a point where streams join. It is drawn as a short pipe manifold with an in-line static mixer, at a fixed size chosen so it can be seen; it has no simulated size.');
  b.labelAnchor = G.V(0, Y + 0.9, 0);
  b.internals((c) => {
    // helical mixing elements, alternately left- and right-handed
    const n = 4, len = (xm1 - xm0) / n;
    for (let i = 0; i < n; i++) {
      const g = G.helix(R * 0.5, 0, len, (i % 2 ? -0.5 : 0.5), R * 0.42, { seg: 4, stepsPerTurn: 16, a0: i * Math.PI / 2 });
      g.rotateZ(-Math.PI / 2).translate(xm0 + i * len, Y, 0);
      c.add(g, 'accent');
    }
  });
}

// ----------------------------------------------------------------- splitter
/**
 * Stream splitter: a header with one valved branch per outlet; the valve
 * positions set the split fraction.
 */
export function splitter(b) {
  const nIn = Math.max(1, b.nIns), nOut = Math.max(1, b.nOuts);
  const pitch = 0.7;
  const L = 1.9 + Math.ceil(Math.max(0, nOut - 1) / 2) * pitch + Math.ceil(Math.max(0, nIn - 1) / 2) * 0.5;
  const xa = -L / 2, xb = L / 2;
  b.rod([xa + 0.1, Y, 0], [xb - 0.1, Y, 0], R, 'pipe');
  b.port('in', [xa + 0.1, Y, 0], [-1, 0, 0], { r: R, len: 0.1 });
  for (let k = 0; k < nIn - 1; k++) {
    const s = branchSite(k, xa + 0.4, 0.5);
    b.rod([s.x, Y, 0], [s.x, Y, s.side * 0.5], R * 0.8, 'pipe');
    b.port('in', [s.x, Y, s.side * 0.5], [0, 0, s.side], { r: R * 0.8, len: 0.12 });
  }
  const xBranch = xa + 0.75 + Math.ceil(Math.max(0, nIn - 1) / 2) * 0.5;
  // straight-through outlet with its control valve
  F.valve(b, [xb - 0.55, Y, 0], [1, 0, 0], R, { key: 'steelDark' });
  b.port('out', [xb - 0.1, Y, 0], [1, 0, 0], { r: R, len: 0.1, index: 0 });
  for (let k = 0; k < nOut - 1; k++) {
    const s = branchSite(k, xBranch, pitch);
    b.rod([s.x, Y, 0], [s.x, Y, s.side * 0.95], R * 0.85, 'pipe');
    F.valve(b, [s.x, Y, s.side * 0.5], [0, 0, s.side], R * 0.85, { key: 'steelDark' });
    b.port('out', [s.x, Y, s.side * 0.95], [0, 0, s.side], { r: R * 0.85, len: 0.12, index: k + 1 });
  }
  F.pipeSupport(b, xa + 0.22, Y, 0, R);
  F.pipeSupport(b, xb - 0.95, Y, 0, R);
  b.info = { inlets: nIn, outlets: nOut };
  b.note('A splitter is only a point where one stream is divided. It is drawn as a short pipe header with valves, at a fixed size chosen so it can be seen; it has no simulated size.');
  b.labelAnchor = G.V(0, Y + 1.0, 0);
}

// -------------------------------------------------------------------- valve
/** Throttling (control) valve with a pneumatic actuator on a pipe spool. */
export function valve(b) {
  const L = 1.5;
  b.rod([-L / 2 + 0.1, Y, 0], [L / 2 - 0.1, Y, 0], R, 'pipe');
  F.valve(b, [0, Y, 0], [1, 0, 0], R * 1.15, { actuator: true, key: 'steelDark' });
  b.port('in', [-L / 2 + 0.1, Y, 0], [-1, 0, 0], { r: R, len: 0.1 });
  b.port('out', [L / 2 - 0.1, Y, 0], [1, 0, 0], { r: R, len: 0.1 });
  b.restPorts('in', (k) => ({ pos: [-0.45, Y, 0.15 + k * 0.1], dir: [0, 0, 1], r: R * 0.6 }));
  b.restPorts('out', (k) => ({ pos: [0.45, Y, 0.15 + k * 0.1], dir: [0, 0, 1], r: R * 0.6 }));
  F.pipeSupport(b, -L / 2 + 0.3, Y, 0, R);
  F.pipeSupport(b, L / 2 - 0.3, Y, 0, R);
  b.note('This valve is drawn at a fixed size chosen so it can be seen; the simulation gives only the pressure drop across it.');
  b.labelAnchor = G.V(0, Y + 1.2, 0);
}

// --------------------------------------------------------------------- pump
/**
 * End-suction centrifugal pump with its motor on a common baseplate.
 * Length grows with the logarithm of motor power from the 1.5 m visibility
 * floor (a fractional-kW dosing pump) to ~2.6 m at 110 kW.
 */
export function pump(b, d) {
  const kW = d.powerKW(['Motor size', 'Power'], 4);
  const L = clamp(1.5 + 0.5 * Math.log10(1 + kW), 1.5, 3.0);
  const p = F.pumpSet(b, L);
  b.port('in', p.suction, [-1, 0, 0], { stub: false, r: p.rs, shape: 'nozzle' });
  b.port('out', p.discharge, [0, 1, 0], { stub: false, r: p.rd, shape: 'nozzle' });
  b.restPorts('in', (k) => ({ pos: [-L * 0.3, p.axisY, -L * 0.16 - 0.02], dir: [0, 0, -1], r: p.rs * 0.6, len: 0.15 + k * 0.1 }));
  b.restPorts('out', (k) => ({ pos: [-L * 0.3 + L * 0.03, p.axisY, L * 0.2], dir: [0, 0, 1], r: p.rd * 0.6, len: 0.15 + k * 0.1 }));
  b.info = { motorPower: kW, drawnLength: L };
  b.note(kW < 1
    ? `This pump is drawn ${L.toFixed(1)} m long so that it can be seen. With a motor of ${kW < 0.1 ? 'well under 1 kW' : `${kW.toFixed(1)} kW`}, the real pump would be small enough to carry.`
    : `Pumps are drawn a little larger than life (${L.toFixed(1)} m long for this ${Math.round(kW)} kW motor) so that they can be seen among the big vessels.`);
  b.labelAnchor = G.V(0, p.top + 0.5, 0);
}
