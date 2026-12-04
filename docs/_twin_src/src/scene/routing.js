// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Orthogonal pipe router. Pure (plain arrays, no three.js), so it runs under
// node for tests.
//
// Every stream becomes a polyline of axis-parallel segments:
//
//   nozzle -> stub -> clear of the unit's footprint            ("escape")
//   then EITHER a direct run at grade to a neighbour of the same block,
//   OR up to the pipe way of the unit's row, along numbered lanes of
//      sub-rack / aisle / main rack, and down again at the other unit.
//
// Piping rules encoded here:
//   * east-west runs at Y_EW (+ tiers), north-south runs at Y_NS: pipes that
//     cross in plan are at different elevations;
//   * a pipe way is divided into lanes; two pipes share a lane only if their
//     runs do not overlap (interval colouring), so parallel runs sit side by
//     side instead of on top of each other;
//   * drops next to a unit are spaced by PORT_PITCH so several nozzles on one
//     side give a tidy row of risers;
//   * boundary streams end at the edge of the pipe way with a battery-limit
//     flag, vents go up, and the truck streams of the plot plan go to grade.
import {
  Y_NS, Y_EW, TIER_STEP, LANE_PITCH, PORT_CLEAR, PORT_PITCH, STUB, Y_MIN, DIRECT_MAX,
} from './constants.js';

const EPS = 1e-4;
const add = (a, b, k = 1) => [a[0] + b[0] * k, a[1] + b[1] * k, a[2] + b[2] * k];

/** Remove repeated points and merge collinear segments. */
export function cleanPolyline(pts) {
  const out = [];
  for (const p of pts) {
    const q = out[out.length - 1];
    if (q && Math.abs(q[0] - p[0]) < 1e-3 && Math.abs(q[1] - p[1]) < 1e-3 && Math.abs(q[2] - p[2]) < 1e-3) continue;
    out.push(p);
  }
  for (let i = out.length - 2; i > 0; i--) {
    const a = out[i - 1], b = out[i], c = out[i + 1];
    const u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]], v = [c[0] - b[0], c[1] - b[1], c[2] - b[2]];
    const lu = Math.hypot(...u), lv = Math.hypot(...v);
    const dot = (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (lu * lv);
    if (dot > 0.9999) out.splice(i, 1);                    // straight on
    else if (dot < -0.9999) out.splice(i, 1);              // doubling back: drop the spike
  }
  return out;
}

function rectOf(g, grow = 0) {
  return { x0: g.x - g.w / 2 - grow, x1: g.x + g.w / 2 + grow, z0: g.z - g.d / 2 - grow, z1: g.z + g.d / 2 + grow };
}

/** Does the plan segment a-b (axis parallel) pass through the rectangle? */
function segHitsRect(a, b, r) {
  const x0 = Math.min(a[0], b[0]), x1 = Math.max(a[0], b[0]);
  const z0 = Math.min(a[2], b[2]), z1 = Math.max(a[2], b[2]);
  return x1 > r.x0 && x0 < r.x1 && z1 > r.z0 && z0 < r.z1;
}

// ------------------------------------------------------------------ escape
/** First decision of a nozzle: on which side of its unit the pipe leaves. */
function exitSide(port, R, f) {
  const [px, , pz] = port.p;
  const [dx, dy, dz] = port.d;
  const frontEdge = f > 0 ? R.z1 : R.z0;
  if (Math.abs(dy) > 0.7) {
    const dFront = Math.abs(frontEdge - pz) * 0.8, dLeft = px - R.x0, dRight = R.x1 - px;
    if (dFront <= dLeft && dFront <= dRight) return 'front';
    return dLeft <= dRight ? 'left' : 'right';
  }
  if (Math.abs(dx) >= Math.abs(dz)) return dx > 0 ? 'right' : 'left';
  return Math.sign(dz) === f ? 'front' : 'back';
}

/**
 * Escape paths of every connected nozzle of one unit.
 * @returns {Map<string, {pts, E, S, cx, side}>} keyed "in:<i>" / "out:<i>":
 *   pts  nozzle ... E (the point clear of the footprint, at nozzle height)
 *   S    where the north-south connector starts (above/below E, at Y_NS)
 *   cx   x of that connector
 */
function unitEscapes(unit, g, lu) {
  const R = rectOf(g);
  const f = lu.front;
  const frontEdge = f > 0 ? R.z1 : R.z0, backEdge = f > 0 ? R.z0 : R.z1;
  const list = [];
  for (const [type, ids] of [['in', unit.ins], ['out', unit.outs]]) {
    ids.forEach((sid, i) => {
      const port = g.ports[type === 'in' ? 'ins' : 'outs'][i];
      if (!sid || !port) return;
      const vertical = Math.abs(port.d[1]) > 0.7;
      const pS = vertical
        ? [port.p[0], port.d[1] > 0 ? port.p[1] + STUB : Math.max(Y_MIN, port.p[1] - STUB), port.p[2]]
        : add(port.p, [port.d[0], 0, port.d[2]], STUB);
      pS[1] = Math.max(Y_MIN, pS[1]);
      list.push({ key: `${type}:${i}`, port, pS, side: exitSide(port, R, f) });
    });
  }
  // a nozzle on the back goes round the nearer end of the unit
  for (const e of list) e.lane = e.side === 'back' ? (e.pS[0] < g.x ? 'left' : 'right') : e.side;
  // risers along one side: the nozzle nearest to the pipe way takes the inner position
  for (const lane of ['left', 'right']) {
    const group = list.filter((e) => e.lane === lane)
      .sort((a, b) => Math.abs(frontEdge - a.pS[2]) - Math.abs(frontEdge - b.pS[2]) || a.pS[1] - b.pS[1]);
    group.forEach((e, k) => { e.off = PORT_CLEAR + k * PORT_PITCH; });
  }
  const backs = list.filter((e) => e.side === 'back').sort((a, b) => Math.abs(a.pS[0] - g.x) - Math.abs(b.pS[0] - g.x));
  backs.forEach((e, k) => { e.backOff = PORT_CLEAR + k * PORT_PITCH; });
  const fronts = list.filter((e) => e.side === 'front').sort((a, b) => a.pS[0] - b.pS[0]);
  fronts.forEach((e, k) => {
    e.cx = e.pS[0];
    if (k > 0 && e.cx < fronts[k - 1].cx + PORT_PITCH) e.cx = fronts[k - 1].cx + PORT_PITCH;
  });
  const out = new Map();
  for (const e of list) {
    const y = e.pS[1];
    let pts, E;
    if (e.side === 'front') {
      const zE = frontEdge + f * PORT_CLEAR;
      E = [e.cx, y, zE];
      pts = [e.port.p, e.pS, [e.pS[0], y, zE], E];
    } else {
      const xE = e.lane === 'left' ? Math.min(R.x0 - e.off, e.pS[0]) : Math.max(R.x1 + e.off, e.pS[0]);
      if (e.side === 'back') {
        const zB = backEdge - f * e.backOff;
        E = [xE, y, zB];
        pts = [e.port.p, e.pS, [e.pS[0], y, zB], E];
      } else {
        E = [xE, y, e.pS[2]];
        pts = [e.port.p, e.pS, E];
      }
    }
    out.set(e.key, { pts, E, S: [E[0], Y_NS, E[2]], cx: E[0], side: e.side, lane: e.lane });
  }
  return out;
}

// ------------------------------------------------------------- direct runs
/**
 * A run at grade between two escape points of the same block, or null when
 * every simple orthogonal path would pass through equipment.
 */
function directRun(Es, Ed, obstacles) {
  const y = Math.max(Y_MIN, Math.min(Es[1], Ed[1]));
  const a = [Es[0], y, Es[2]], b = [Ed[0], y, Ed[2]];
  const len = Math.abs(a[0] - b[0]) + Math.abs(a[2] - b[2]);
  if (len > DIRECT_MAX) return null;
  const blockers = obstacles.filter((o) => o.h + 0.5 > y);
  const zm = (a[2] + b[2]) / 2, xm = (a[0] + b[0]) / 2;
  const candidates = [
    [a, [b[0], y, a[2]], b],
    [a, [a[0], y, b[2]], b],
    [a, [a[0], y, zm], [b[0], y, zm], b],
    [a, [xm, y, a[2]], [xm, y, b[2]], b],
  ];
  for (const path of candidates) {
    let ok = true;
    for (let i = 0; i + 1 < path.length && ok; i++) {
      for (const o of blockers) if (segHitsRect(path[i], path[i + 1], o.rect)) { ok = false; break; }
    }
    if (ok) return path;
  }
  return null;
}

// ------------------------------------------------------------------ lanes
function laneGeometry(ch, lane) {
  const n = Math.max(1, Math.floor((2 * ch.half) / LANE_PITCH) + 1);
  const tier = Math.floor(lane / n), slot = lane % n;
  const c = ch.c + (slot - (n - 1) / 2) * LANE_PITCH + (tier % 2 ? LANE_PITCH / 2 : 0);
  const y = ch.axis === 'x' ? Y_EW + tier * TIER_STEP : (tier === 0 ? Y_NS : Y_EW + (tier - 0.5) * TIER_STEP);
  return { c, y };
}

/**
 * Order in which the slots of a pipe way are tried. On the main rack a pipe
 * between two north blocks keeps to the north half (and south to south), so
 * drops do not criss-cross under the rack.
 */
function slotOrder(ch, affinity) {
  const n = Math.max(1, Math.floor((2 * ch.half) / LANE_PITCH) + 1);
  const idx = [...Array(n).keys()];
  if (ch.kind !== 'rack' || !affinity) {
    const mid = (n - 1) / 2;
    return idx.sort((a, b) => Math.abs(a - mid) - Math.abs(b - mid));
  }
  return affinity < 0 ? idx : idx.reverse();
}

// ------------------------------------------------------------------- main
/**
 * @param {object} args
 * @param {object[]} args.units      data.units
 * @param {object[]} args.streams    data.streams
 * @param {object} args.layout       result of computeLayout
 * @param {Map} args.geo             unit id -> {x, z, w, d, h, ports: {ins: [{p, d}], outs: [...]}} (world, this scenario)
 * @param {Set<string>} [args.gas]   streams that are a gas wherever they flow (vents, air intakes)
 * @param {Map} [args.channelUse] filled with channel id -> [[lo, hi], ...]: the stretches of each pipe way
 *                               that carry pipe in this scenario (the scene only builds steel there)
 * @returns {Map<string, {id, points, mode, terminal}>}
 */
export function routePipes({ units, streams, layout, geo, gas = new Set(), channelUse = null }) {
  const unitById = new Map(units.map((u) => [u.id, u]));
  const chById = new Map(layout.channels.map((c) => [c.id, c]));
  const blockById = new Map(layout.blocks.map((b) => [b.id, b]));
  const trucks = new Set(layout.plan?.trucks ?? []);
  const escapes = new Map();
  for (const u of units) {
    const g = geo.get(u.id), lu = layout.units.get(u.id);
    if (g && lu) escapes.set(u.id, unitEscapes(u, g, lu));
  }
  const obstacles = [...geo.entries()].map(([id, g]) => ({ id, h: g.h, rect: rectOf(g, 0.2) }));
  const xChannels = layout.channels.filter((c) => c.axis === 'x');
  const zChannels = layout.channels.filter((c) => c.axis === 'z');
  const crosses = (e, a) => a.c >= e.lo - EPS && a.c <= e.hi + EPS && e.c >= a.lo - EPS && e.c <= a.hi + EPS;

  const routes = new Map();
  const legsByChannel = new Map();
  const pending = [];
  const use = (id, a, b) => {
    if (!channelUse) return;
    if (!channelUse.has(id)) channelUse.set(id, []);
    channelUse.get(id).push([Math.min(a, b), Math.max(a, b)]);
  };

  for (const s of streams) {
    const src = s.source && unitById.get(s.source), dst = s.sink && unitById.get(s.sink);
    const eS = src ? escapes.get(src.id)?.get(`out:${src.outs.indexOf(s.id)}`) : null;
    const eD = dst ? escapes.get(dst.id)?.get(`in:${dst.ins.indexOf(s.id)}`) : null;
    if (src && dst) {
      if (!eS || !eD) continue;
      const lS = layout.units.get(src.id), lD = layout.units.get(dst.id);
      // --- neighbours of one block: straight across at grade
      if (lS.block === lD.block) {
        const run = directRun(eS.E, eD.E, obstacles);
        if (run) {
          routes.set(s.id, { id: s.id, mode: 'direct', terminal: null,
            points: cleanPolyline([...eS.pts, ...run, ...[...eD.pts].reverse()]) });
          continue;
        }
      }
      // --- through the pipe ways
      const chA = chById.get(lS.channel), chB = chById.get(lD.channel);
      const xA = eS.cx, xB = eD.cx;
      let legs;
      if (chA === chB) legs = [{ ch: chA, from: xA, to: xB }];
      else {
        let best = null;
        const consider = (cost, l) => { if (!best || cost < best.cost) best = { cost, legs: l }; };
        const turn = 4;
        for (const a of zChannels) {
          if (crosses(chA, a) && crosses(chB, a)) {
            consider(Math.abs(xA - a.c) + Math.abs(chA.c - chB.c) + Math.abs(a.c - xB) + 2 * turn,
              [{ ch: chA, from: xA, to: a.c }, { ch: a, from: chA.c, to: chB.c }, { ch: chB, from: a.c, to: xB }]);
          }
        }
        const rack = chById.get('rack');
        if (chA !== rack && chB !== rack) {
          for (const a of zChannels) {
            if (!crosses(chA, a) || !crosses(rack, a)) continue;
            for (const b of zChannels) {
              if (b === a || !crosses(chB, b) || !crosses(rack, b)) continue;
              consider(Math.abs(xA - a.c) + Math.abs(chA.c) + Math.abs(a.c - b.c) + Math.abs(chB.c) + Math.abs(b.c - xB) + 4 * turn,
                [{ ch: chA, from: xA, to: a.c }, { ch: a, from: chA.c, to: 0 }, { ch: rack, from: a.c, to: b.c },
                  { ch: b, from: 0, to: chB.c }, { ch: chB, from: b.c, to: xB }]);
            }
          }
        }
        if (!best) continue;
        legs = best.legs;
      }
      const affinity = lS.side === lD.side ? lS.side : 0;
      for (const leg of legs) {
        leg.affinity = affinity;
        if (!legsByChannel.has(leg.ch.id)) legsByChannel.set(leg.ch.id, []);
        legsByChannel.get(leg.ch.id).push(leg);
      }
      pending.push({ s, eS, eD, legs });
      continue;
    }

    // ----------------------------------------------------- boundary streams
    const end = src ? 'source' : 'sink';
    const unit = src ?? dst;
    const e = src ? eS : eD;
    if (!unit || !e) continue;
    const g = geo.get(unit.id), lu = layout.units.get(unit.id);
    const port = g.ports[src ? 'outs' : 'ins'][(src ? unit.outs : unit.ins).indexOf(s.id)];
    const flow = src ? 1 : -1;                       // +1: the pipe leaves the plant at its far end
    let pts, terminal;
    if (trucks.has(s.id)) {
      const block = blockById.get(lu.block);
      const lane = e.lane;
      if (port.d[1] < -0.7) {
        // loading spout: the truck stands under it
        const yEnd = Math.max(2.9, port.p[1] - 1.0);
        pts = [port.p, [port.p[0], Math.min(port.p[1] - 0.2, yEnd), port.p[2]]];
        terminal = { type: 'truck', at: pts[1], dir: [0, -flow, 0], truck: { x: port.p[0], z: port.p[2], yaw: 0 } };
      } else if ((lane === 'left' && (lu.rowEnd === -1 || lu.rowEnd === 2)) || (lane === 'right' && lu.rowEnd >= 1)) {
        // end of a row: load / unload in the aisle
        const sx = lane === 'left' ? -1 : 1;
        const T = [e.E[0] + sx * 3.2, e.E[1], e.E[2]];
        pts = [...e.pts, T];
        terminal = { type: 'truck', at: T, dir: [sx * flow, 0, 0], truck: { x: T[0] + sx * 2.4, z: T[2], yaw: 1 } };
      } else if (lu.lastRow && e.side !== 'front') {
        // last row: loading bay on the road behind the block
        const zT = lu.side * (block.u1 + 1.5);
        const T = [e.E[0], e.E[1], zT];
        pts = [...e.pts, T];
        terminal = { type: 'truck', at: T, dir: [0, 0, lu.side * flow], truck: { x: T[0], z: zT + lu.side * 2.6, yaw: 0 } };
      } else {
        const out = e.lane === 'left' ? [-1, 0, 0] : e.lane === 'right' ? [1, 0, 0] : [0, 0, lu.front];
        const T = add(e.E, out, 1.4);
        pts = [...e.pts, T];
        terminal = { type: 'flag', at: T, dir: [out[0] * flow, 0, out[2] * flow] };
      }
    } else if (gas.has(s.id) && (src ? s.role === 'waste' || s.role === 'product' : /(^|_)air(_|$)/i.test(s.id))) {
      // vent stack (out) or atmospheric intake (in)
      if (port.d[1] > 0.7) pts = [port.p, add(port.p, [0, 1, 0], 2.6)];
      else pts = [...e.pts, [e.E[0], Math.max(g.h + 1.5, e.E[1] + 2.5), e.E[2]]];
      terminal = { type: src ? 'vent' : 'intake', at: pts[pts.length - 1], dir: [0, flow, 0] };
    } else {
      // battery-limit flag at the edge of the unit's pipe way
      const ch = chById.get(lu.channel);
      const zEdge = ch.c - lu.front * (ch.half + 0.55);
      const T = [e.cx, Y_NS, zEdge];
      pts = [...e.pts, e.S, T];
      use(ch.id, e.cx, e.cx);
      terminal = { type: 'flag', at: T, dir: [0, 0, lu.front * flow] };
    }
    terminal.end = end;
    const points = cleanPolyline(pts);
    routes.set(s.id, { id: s.id, mode: 'terminal', terminal, points: src ? points : points.reverse() });
  }

  // ------------------------------------------------- lane assignment
  for (const [chId, legs] of legsByChannel) {
    const ch = chById.get(chId);
    const n = Math.max(1, Math.floor((2 * ch.half) / LANE_PITCH) + 1);
    for (const leg of legs) { leg.lo = Math.min(leg.from, leg.to) - 0.7; leg.hi = Math.max(leg.from, leg.to) + 0.7; use(chId, leg.from, leg.to); }
    // long runs first: they take the preferred slots and stay straight
    legs.sort((a, b) => (b.hi - b.lo) - (a.hi - a.lo) || a.lo - b.lo);
    const used = [];                                  // lane -> [intervals]
    for (const leg of legs) {
      const order = slotOrder(ch, leg.affinity);
      let lane = -1;
      for (let tier = 0; tier < 8 && lane < 0; tier++) {
        for (const slot of order) {
          const k = tier * n + slot;
          if (!(used[k] ?? []).some((iv) => iv.lo < leg.hi && iv.hi > leg.lo)) { lane = k; break; }
        }
      }
      if (lane < 0) lane = 0;
      (used[lane] ??= []).push(leg);
      leg.lane = lane;
      Object.assign(leg, laneGeometry(ch, lane));    // leg.c (z or x of the lane), leg.y
    }
  }

  // ------------------------------------------------------ assemble
  for (const { s, eS, eD, legs } of pending) {
    const pts = [...eS.pts, eS.S];
    let x = eS.cx;
    legs.forEach((leg, i) => {
      if (leg.ch.axis === 'x') {
        const xEnd = i === legs.length - 1 ? eD.cx : legs[i + 1].c;
        const z = leg.c;
        if (i === 0) pts.push([x, Y_NS, z]);
        pts.push([x, leg.y, z], [xEnd, leg.y, z]);
        x = xEnd;
        if (i === legs.length - 1) pts.push([x, Y_NS, z]);
      } else {
        const zFrom = legs[i - 1].c, zTo = legs[i + 1].c;
        pts.push([leg.c, leg.y, zFrom], [leg.c, leg.y, zTo]);
      }
    });
    pts.push(eD.S, ...[...eD.pts].reverse());
    routes.set(s.id, { id: s.id, mode: 'rack', terminal: null, points: cleanPolyline(pts) });
  }
  return routes;
}

/**
 * Quality check: segments that pass through equipment other than the two
 * units the pipe connects (and, past the nozzle stubs, through those too).
 * @returns {Array<{stream, unit}>}
 */
export function findPipeClashes(routes, geo, streams) {
  const out = [];
  const sById = new Map(streams.map((s) => [s.id, s]));
  for (const r of routes.values()) {
    const s = sById.get(r.id);
    const pts = r.points;
    for (const [id, g] of geo) {
      const own = id === s.source || id === s.sink;
      const rect = rectOf(g, -0.25);
      if (rect.x1 <= rect.x0 || rect.z1 <= rect.z0) continue;
      for (let i = 0; i + 1 < pts.length; i++) {
        // the first / last two segments are the nozzle stub and its way out of the unit's own outline
        if (own && (i < 2 || i > pts.length - 4)) continue;
        const a = pts[i], b = pts[i + 1];
        if (Math.min(a[1], b[1]) > g.h - 0.2) continue;
        if (segHitsRect(a, b, rect)) { out.push({ stream: r.id, unit: id, segment: i }); break; }
      }
    }
  }
  return out;
}
