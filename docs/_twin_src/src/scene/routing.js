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
//   * a pipe way is divided into lanes on tiers;
//   * NO TWO PIPES TOUCH. Every pipe is placed against everything placed
//     before it (`Space`: other pipes with their radii, equipment outlines,
//     every post and beam of the pipe ways). A candidate that touches
//     something is not used: the router moves the drop sideways, takes the
//     next lane or tier, or another shape of a direct run, until the pipe
//     runs free;
//   * boundary streams: utilities, feeds and effluents run on the main rack
//     to the battery limit at its nearer end; small chemical feeds come from
//     a tote next to their unit; vents and air intakes go up at the unit;
//     liquid products go to the truck loading rack, solids load at their unit.
import {
  Y_NS, LANE_PITCH, PORT_CLEAR, PORT_PITCH, STUB, Y_MIN, DIRECT_MAX,
} from './constants.js';
import { steelMembers, memberBounds, tierY, MAX_TIERS } from './steel.js';

const EPS = 1e-4;
const CLEARANCE = 0.03;          // free space between two pipe surfaces, m
const ROOM = 0.14;                // free space between two risers side by side at one unit, m
const SHIFT = 0.3;               // step by which a drop is moved sideways to find free space
// Ways out of a unit, tidiest first: [steps sideways, index of LIFTS]
const LIFTS = [0, 0.5, -0.5, 1.0, 1.5, 'drop'];      // 'drop': straight up at the nozzle to the level of the drops
const WAYS = [];
for (let a = 0; a < 12; a++) for (let b = 0; b < LIFTS.length; b++) WAYS.push([a, b]);
WAYS.sort((p, q) => (p[0] + 2.5 * p[1]) - (q[0] + 2.5 * q[1]) || p[0] - q[0]);
const SHIFTS = WAYS.length;
// steps sideways (in SHIFT) between a riser and its drop onto a lane, where straight across is blocked
const EDGES = [0.22, 0.5, 0.8];   // distance of a riser to an upper tier from the outermost lane
const LEVELS = [Y_NS, Y_NS - 0.6, Y_NS - 1.2];   // levels a pipe may cross on between its riser and its lane
const JOGS = [0, 2, -2, 4, -4, 6, -6, 8, -8, 10, -10, 12, -12, 14, -14];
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

/** Shortest distance between the segments p1-q1 and p2-q2. */
export function segmentDistance(p1, q1, p2, q2) {
  const d1x = q1[0] - p1[0], d1y = q1[1] - p1[1], d1z = q1[2] - p1[2];
  const d2x = q2[0] - p2[0], d2y = q2[1] - p2[1], d2z = q2[2] - p2[2];
  const rx = p1[0] - p2[0], ry = p1[1] - p2[1], rz = p1[2] - p2[2];
  const a = d1x * d1x + d1y * d1y + d1z * d1z, e = d2x * d2x + d2y * d2y + d2z * d2z;
  const f = d2x * rx + d2y * ry + d2z * rz, c = d1x * rx + d1y * ry + d1z * rz;
  let s, t;
  if (a < 1e-12 && e < 1e-12) return Math.hypot(rx, ry, rz);
  if (a < 1e-12) { s = 0; t = Math.min(1, Math.max(0, f / e)); }
  else if (e < 1e-12) { t = 0; s = Math.min(1, Math.max(0, -c / a)); }
  else {
    const b = d1x * d2x + d1y * d2y + d1z * d2z, den = a * e - b * b;
    s = den > 1e-9 ? Math.min(1, Math.max(0, (b * f - c * e) / den)) : 0;
    t = (b * s + f) / e;
    if (t < 0) { t = 0; s = Math.min(1, Math.max(0, -c / a)); } else if (t > 1) { t = 1; s = Math.min(1, Math.max(0, (b - c) / a)); }
  }
  return Math.hypot(rx + d1x * s - d2x * t, ry + d1y * s - d2y * t, rz + d1z * s - d2z * t);
}

// ------------------------------------------------------------------- space
/** What is already there: pipe segments and boxes, on a plan grid. */
class Space {
  constructor(cell = 4) { this.cell = cell; this.cells = new Map(); this.stamp = 0; this.paths = new Map(); }

  register(item, x0, x1, z0, z1) {
    const c = this.cell;
    for (let ix = Math.floor(x0 / c); ix <= Math.floor(x1 / c); ix++) {
      for (let iz = Math.floor(z0 / c); iz <= Math.floor(z1 / c); iz++) {
        const key = ix * 100003 + iz;
        let list = this.cells.get(key);
        if (!list) this.cells.set(key, list = []);
        list.push(item);
      }
    }
  }

  addSegment(id, a, b, r, stub = null) {
    const item = { seg: true, id, a, b, r, stub, mark: 0, dead: false };
    this.register(item, Math.min(a[0], b[0]) - r, Math.max(a[0], b[0]) + r, Math.min(a[2], b[2]) - r, Math.max(a[2], b[2]) + r);
    return item;
  }

  addPath(id, pts, r, stubs = null) {
    const items = [];
    for (let i = 0; i + 1 < pts.length; i++) {
      const stub = stubs && i === 0 ? stubs[0] : stubs && i === pts.length - 2 ? stubs[1] : null;
      items.push(this.addSegment(id, pts[i], pts[i + 1], r, stub));
    }
    this.paths.set(id, items);
  }

  /** Take the pipe of a stream out again (its nozzle stubs stay reserved). */
  removePath(id) {
    for (const item of this.paths.get(id) ?? []) item.dead = true;
    this.paths.delete(id);
  }

  /** @param {object} b {x0, x1, y0, y1, z0, z1}  @param {string|null} unit  equipment the box belongs to */
  addBox(b, unit = null) { this.register({ seg: false, ...b, unit, mark: 0 }, b.x0, b.x1, b.z0, b.z1); }

  /**
   * What the segment a-b (radius r) of stream `id` touches: the first item
   * found, or null. `own`: unit ids whose outline this segment may enter
   * (the way out of the unit the pipe starts at).
   */
  hit(id, a, b, r, own = null, stub = null, all = null) {
    const c = this.cell, stamp = ++this.stamp;
    const x0 = Math.min(a[0], b[0]), x1 = Math.max(a[0], b[0]), y0 = Math.min(a[1], b[1]), y1 = Math.max(a[1], b[1]);
    const z0 = Math.min(a[2], b[2]), z1 = Math.max(a[2], b[2]);
    const m = r + 0.6;
    for (let ix = Math.floor((x0 - m) / c); ix <= Math.floor((x1 + m) / c); ix++) {
      for (let iz = Math.floor((z0 - m) / c); iz <= Math.floor((z1 + m) / c); iz++) {
        const list = this.cells.get(ix * 100003 + iz);
        if (!list) continue;
        for (const it of list) {
          if (it.mark === stamp || it.dead) continue;
          it.mark = stamp;
          if (it.seg) {
            if (it.id === id || (stub && it.stub === stub)) continue;
            const need = r + it.r + CLEARANCE;
            if (Math.min(it.a[0], it.b[0]) - need > x1 || Math.max(it.a[0], it.b[0]) + need < x0
              || Math.min(it.a[1], it.b[1]) - need > y1 || Math.max(it.a[1], it.b[1]) + need < y0
              || Math.min(it.a[2], it.b[2]) - need > z1 || Math.max(it.a[2], it.b[2]) + need < z0) continue;
            if (segmentDistance(a, b, it.a, it.b) < need) { if (all) all.push(it); else return it; }
          } else {
            if (it.unit && own?.has(it.unit)) continue;
            if (x1 + r > it.x0 && x0 - r < it.x1 && y1 + r > it.y0 && y0 - r < it.y1 && z1 + r > it.z0 && z0 - r < it.z1) { if (all) all.push(it); else return it; }
          }
        }
      }
    }
    return all && all.length ? all[0] : null;
  }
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
 * The nozzles of one unit and on which side each pipe leaves it.
 * @returns {Map<string, object>} keyed "in:<i>" / "out:<i>"; turn an entry
 *   into a path with `escapePath`.
 */
function unitEscapes(unit, g, lu, radiusOf) {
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
      list.push({ key: `${type}:${i}`, unit: unit.id, port, pS, side: exitSide(port, R, f), R, f, frontEdge, backEdge, gx: g.x, r: radiusOf(sid) });
    });
  }
  // a nozzle on the back goes round the nearer end of the unit
  for (const e of list) e.lane = e.side === 'back' ? (e.pS[0] < g.x ? 'left' : 'right') : e.side;
  // risers along one side: the nozzle nearest to the pipe way takes the inner position
  for (const lane of ['left', 'right']) {
    const group = list.filter((e) => e.lane === lane)
      .sort((a, b) => Math.abs(frontEdge - a.pS[2]) - Math.abs(frontEdge - b.pS[2]) || a.pS[1] - b.pS[1]);
    group.forEach((e, k) => { e.off = k === 0 ? PORT_CLEAR : group[k - 1].off + Math.max(PORT_PITCH, group[k - 1].r + e.r + ROOM); });
  }
  const backs = list.filter((e) => e.side === 'back').sort((a, b) => Math.abs(a.pS[0] - g.x) - Math.abs(b.pS[0] - g.x));
  backs.forEach((e, k) => { e.backOff = k === 0 ? PORT_CLEAR : backs[k - 1].backOff + Math.max(PORT_PITCH, backs[k - 1].r + e.r + ROOM); });
  const fronts = list.filter((e) => e.side === 'front').sort((a, b) => a.pS[0] - b.pS[0]);
  fronts.forEach((e, k) => {
    e.cx = e.pS[0];
    const pitch = k > 0 ? Math.max(PORT_PITCH, fronts[k - 1].r + e.r + ROOM) : 0;
    if (k > 0 && e.cx < fronts[k - 1].cx + pitch) e.cx = fronts[k - 1].cx + pitch;
  });
  return new Map(list.map((e) => [e.key, e]));
}

/**
 * The way out of the unit for one nozzle: nozzle ... E, the point clear of
 * the footprint. `way` = 0 is the tidy default (straight out at nozzle
 * height); further ways move E sideways in steps (alternating for a front
 * exit, outwards for a side exit) and step the pipe up or down right at the
 * nozzle, to find free space.
 * @returns {{pts: number[][], E: number[], cx: number}}
 */
function escapePath(e, way = 0) {
  const [k, lift] = WAYS[way] ?? WAYS[0];
  const y0 = e.pS[1], y = LIFTS[lift] === 'drop' ? Math.max(y0, Y_NS) : Math.max(Y_MIN, y0 + LIFTS[lift]);
  const start = Math.abs(y - y0) > 1e-6 ? [e.port.p, e.pS, [e.pS[0], y, e.pS[2]]] : [e.port.p, e.pS];
  if (e.side === 'front') {
    const zE = e.frontEdge + e.f * PORT_CLEAR;
    const cx = e.cx + (k % 2 ? 1 : -1) * Math.ceil(k / 2) * SHIFT;
    const E = [cx, y, zE];
    return { pts: [...start, [e.pS[0], y, zE], E], E, cx };
  }
  const xE = e.lane === 'left' ? Math.min(e.R.x0 - e.off - k * SHIFT, e.pS[0]) : Math.max(e.R.x1 + e.off + k * SHIFT, e.pS[0]);
  if (e.side === 'back') {
    const zB = e.backEdge - e.f * e.backOff;
    const E = [xE, y, zB];
    return { pts: [...start, [e.pS[0], y, zB], E], E, cx: xE };
  }
  const E = [xE, y, e.pS[2]];
  if (e.turn) {
    // round the corner of the unit: the riser stands on the line of the front (or back) exits
    const T = [xE, y, e.turn > 0 ? e.frontEdge + e.f * PORT_CLEAR : e.backEdge - e.f * PORT_CLEAR];
    return { pts: [...start, E, T], E: T, cx: xE };
  }
  return { pts: [...start, E], E, cx: xE };
}

/**
 * Other ways out for a nozzle whose own side is blocked: a vertical nozzle
 * may leave over any free side, a side nozzle may turn the corner of its
 * unit, a back nozzle may go round the other end.
 */
function variantsOf(e) {
  const out = [e];
  if (Math.abs(e.port.d[1]) > 0.7) {
    for (const side of ['front', 'left', 'right']) {
      if (side !== e.side) out.push({ ...e, side, lane: side, off: PORT_CLEAR, cx: e.pS[0] });
    }
  } else if (e.side === 'left' || e.side === 'right') out.push({ ...e, turn: 1 }, { ...e, turn: -1 });
  else if (e.side === 'back') out.push({ ...e, lane: e.lane === 'left' ? 'right' : 'left', off: PORT_CLEAR });
  return out;
}

// ------------------------------------------------------------------ lanes
const slotsOf = (ch) => Math.max(1, Math.floor((2 * ch.half - LANE_PITCH / 2) / LANE_PITCH) + 1);

/** Centreline of a lane: tiers are staggered by half a pitch, so a riser to an upper tier passes between the pipes below. */
function laneGeometry(ch, lane) {
  const n = slotsOf(ch);
  const tier = Math.floor(lane / n), slot = lane % n;
  const c = ch.c + (slot - (n - 1) / 2) * LANE_PITCH + (tier % 2 ? LANE_PITCH / 4 : -LANE_PITCH / 4);
  return { c, y: tierY(ch.axis, tier), tier };
}

/**
 * Lanes of a pipe way in the order they are tried: tier by tier, and within
 * a tier from the middle outwards. On the main rack a pipe between two north
 * blocks keeps to the north half (and south to south), so drops do not
 * criss-cross under the rack.
 */
function laneOrder(ch, affinity) {
  const n = slotsOf(ch);
  let idx = [...Array(n).keys()];
  if (ch.kind !== 'rack' || !affinity) {
    const mid = (n - 1) / 2;
    idx.sort((a, b) => Math.abs(a - mid) - Math.abs(b - mid));
  } else if (affinity > 0) idx = idx.reverse();
  const out = [];
  for (let tier = 0; tier < MAX_TIERS; tier++) for (const slot of idx) out.push(tier * n + slot);
  return out;
}

// ------------------------------------------------------------------- main
/**
 * @param {object} args
 * @param {object[]} args.units      data.units
 * @param {object[]} args.streams    data.streams
 * @param {object} args.layout       result of computeLayout
 * @param {Map} args.geo             unit id -> {x, z, w, d, h, ports: {ins: [{p, d}], outs: [...]}} (world, this scenario)
 * @param {(id: string) => number} [args.radiusOf]  drawn radius of a stream's pipe (the largest it takes under any overlay)
 * @param {Set<string>} [args.gas]      streams that are a gas wherever they flow (vents)
 * @param {Set<string>} [args.intakes]  boundary feeds that are atmospheric air
 * @param {Set<string>} [args.small]    boundary streams small enough for a tote or drum next to the unit
 * @param {Set<string>} [args.solids]   streams of conveyed solids
 * @param {Map} [args.channelUse] filled with channel id -> {spans: [[lo, hi], ...], tiers}: the stretches of each pipe way
 *                               that carry pipe in this scenario (the scene only builds steel there)
 * @param {{has(key: string): boolean, log(text: string): void}} [args.trace]  developer aid for a Node run of the
 *   router: says why a stream (key = stream id, `id:ways`, `id:<lane>`) found no free run. Never set by the scene.
 * @returns {Map<string, {id, points, mode, terminal}>}
 */
export function routePipes({ units, streams, layout, geo, radiusOf = () => 0.08, gas = new Set(), intakes = new Set(), small = new Set(),
  solids = new Set(), channelUse = null, trace = null }) {
  const unitById = new Map(units.map((u) => [u.id, u]));
  const chById = new Map(layout.channels.map((c) => [c.id, c]));
  const blockById = new Map(layout.blocks.map((b) => [b.id, b]));
  const trucks = new Set(layout.plan?.trucks ?? []);
  const rack = chById.get('rack');
  const zChannels = layout.channels.filter((c) => c.axis === 'z');
  const crosses = (e, a) => a.c >= e.lo - EPS && a.c <= e.hi + EPS && e.c >= a.lo - EPS && e.c <= a.hi + EPS;

  // ---- what the pipes must keep clear of
  const space = new Space();
  // low equipment (pumps, tees) keeps the room above its top nozzles: nothing else runs low over it
  for (const [id, g] of geo) space.addBox({ ...rectOf(g), y0: -1, y1: g.h + (g.h < 2.6 ? 1.0 : 0.25) }, id);
  for (const m of steelMembers(layout, null)) space.addBox(memberBounds(m), null);
  const escapes = new Map();
  for (const u of units) {
    const g = geo.get(u.id), lu = layout.units.get(u.id);
    if (g && lu) escapes.set(u.id, unitEscapes(u, g, lu, radiusOf));
  }

  // every nozzle keeps its stub free: no other pipe may pass right in front of it
  for (const [uid, map] of escapes) {
    const u = unitById.get(uid);
    for (const [key, e] of map) {
      const [type, i] = key.split(':');
      space.addSegment((type === 'in' ? u.ins : u.outs)[Number(i)], e.port.p, e.pS, radiusOf((type === 'in' ? u.ins : u.outs)[Number(i)]), uid);
    }
  }

  const routes = new Map();
  const describe = (it) => (it ? (it.seg ? `pipe ${it.id}` : it.unit ? `unit ${it.unit}` : 'steel') : '');

  /**
   * Test a path given as [{p, own}] (own: Set of unit ids whose outline the
   * segment ending at p may enter). Returns the index of the first segment
   * that touches something, or -1.
   */
  // `stubs` = [unit at the first point, unit at the last point] (null: none). The nozzle stubs of two streams
  // at the same unit may sit closer together than two pipes can: the equipment decides where its nozzles are.
  const firstHit = (id, r, path, stubs = [null, null]) => {
    for (let i = 1; i < path.length; i++) {
      const a = path[i - 1].p, b = path[i].p;
      if (Math.abs(a[0] - b[0]) + Math.abs(a[1] - b[1]) + Math.abs(a[2] - b[2]) < 1e-6) continue;
      if (space.hit(id, a, b, r, path[i].own, i === 1 ? stubs[0] : i === path.length - 1 ? stubs[1] : null)) return i;
    }
    return -1;
  };
  const countHits = (id, r, path, stubs = [null, null]) => {
    let n = 0;
    for (let i = 1; i < path.length; i++) {
      const a = path[i - 1].p, b = path[i].p;
      if (Math.abs(a[0] - b[0]) + Math.abs(a[1] - b[1]) + Math.abs(a[2] - b[2]) < 1e-6) continue;
      if (space.hit(id, a, b, r, path[i].own, i === 1 ? stubs[0] : i === path.length - 1 ? stubs[1] : null)) n += 1;
    }
    return n;
  };
  // `uses`: stretches of pipe ways the pipe runs on [{id, lo, hi, tier}]; `problem`: set when no free run was found
  const commit = (s, mode, terminal, path, stubs, reversed = false, uses = null, problem = null) => {
    const pts = cleanPolyline(path.map((q) => q.p));
    space.addPath(s.id, pts, radiusOf(s.id), stubs);
    routes.set(s.id, { id: s.id, mode, terminal, points: reversed ? pts.reverse() : pts, uses, problem });
  };
  const tagAll = (pts, tag, own) => pts.map((p) => ({ p, tag, own }));

  // ---- classify
  const direct = [], pending = [], locals = [];
  let nextBay = 0;
  for (const s of streams) {
    const src = s.source && unitById.get(s.source), dst = s.sink && unitById.get(s.sink);
    const eS = src ? escapes.get(src.id)?.get(`out:${src.outs.indexOf(s.id)}`) : null;
    const eD = dst ? escapes.get(dst.id)?.get(`in:${dst.ins.indexOf(s.id)}`) : null;
    if (src && dst) {
      if (!eS || !eD) continue;
      const lS = layout.units.get(src.id), lD = layout.units.get(dst.id);
      const job = { s, eS, eD, chA: chById.get(lS.channel), chB: chById.get(lD.channel), affinity: lS.side === lD.side ? lS.side : 0 };
      if (lS.block === lD.block) direct.push(job); else pending.push(job);
      continue;
    }
    const unit = src ?? dst, e = src ? eS : eD;
    if (!unit || !e) continue;
    const lu = layout.units.get(unit.id);
    const job = { s, e, unit, lu, out: !!src, ch: chById.get(lu.channel) };
    const isVent = gas.has(s.id) && src && (s.role === 'waste' || s.role === 'product');
    if (trucks.has(s.id) && src && !solids.has(s.id) && layout.loading && nextBay < layout.loading.bays.length) {
      job.bay = layout.loading.bays[nextBay++];
      pending.push(job);
    } else if (trucks.has(s.id) || isVent || (!src && intakes.has(s.id)) || small.has(s.id)) {
      job.kind = trucks.has(s.id) ? 'truck' : isVent ? 'vent' : !src && intakes.has(s.id) ? 'intake' : 'tote';
      locals.push(job);
    } else pending.push(job);
  }

  // ---- terminals at the unit: vents, air intakes, totes, solids load-out
  for (const job of locals) {
    const { s, e, unit, lu, out } = job;
    const g = geo.get(unit.id);
    const r = radiusOf(s.id);
    const own = new Set([unit.id]);
    const flow = out ? 1 : -1;                        // +1: the pipe leaves the plant at its far end
    const port = e.port;
    let best = null;
    const consider = (pts, terminal) => {
      const path = tagAll(pts, 'S', own);
      const n = countHits(s.id, r, path, [unit.id, null]);
      if (!best || n < best.n) best = { n, path, terminal };
      return n === 0;
    };
    if (job.kind === 'vent' || job.kind === 'intake') {
      for (let k = 0; k < SHIFTS; k++) {
        const esc = escapePath(e, k);
        const pts = port.d[1] > 0.7 && k === 0 ? [port.p, add(port.p, [0, 1, 0], 2.6)] : [...esc.pts, [esc.E[0], Math.max(g.h + 1.5, esc.E[1] + 2.5), esc.E[2]]];
        if (consider(pts, { type: job.kind, at: pts[pts.length - 1], dir: [0, flow, 0] })) break;
      }
    } else if (job.kind === 'tote') {
      // a tote or drum at grade next to the unit
      search: for (let k = 0; k < SHIFTS; k++) {
        const esc = escapePath(e, k);
        const outDir = e.lane === 'left' ? [-1, 0, 0] : e.lane === 'right' ? [1, 0, 0] : [0, 0, lu.front];
        for (const d of [1.3, 1.9, 2.6]) {
          const T = add(esc.E, outDir, d);
          const top = [T[0], 1.3, T[2]];
          // room for the tote itself
          if (space.hit(s.id, [T[0], 0.2, T[2]], [T[0], 1.1, T[2]], 0.75, null)) continue;
          if (consider([...esc.pts, [T[0], esc.E[1], T[2]], top], { type: 'tote', at: top, dir: [0, -1, 0], noArrow: true, tote: { x: T[0], z: T[2] } })) break search;
        }
      }
      if (best?.terminal.tote) space.addBox({ x0: best.terminal.tote.x - 0.65, x1: best.terminal.tote.x + 0.65, z0: best.terminal.tote.z - 0.65, z1: best.terminal.tote.z + 0.65, y0: 0, y1: 1.25 }, null);
    } else {
      // road vehicle at the unit (grain receiving, DDGS load-out)
      const solid = solids.has(s.id);
      const block = blockById.get(lu.block);
      if (port.d[1] < -0.7) {
        // loading spout. Under a roof or inside a building outline the spout is led outside first.
        const R = e.R;
        const inside = port.p[0] > R.x0 + 0.3 && port.p[0] < R.x1 - 0.3 && port.p[2] > R.z0 + 0.3 && port.p[2] < R.z1 - 0.3;
        const yEnd = Math.max(solid ? 4.2 : 2.9, Math.min(port.p[1] - 1.0, 5.2));
        if (inside) {
          // to the outer side of the row when there is a road behind it, else to the nearer end
          const back = lu.lastRow ? [0, 0, -lu.front] : port.p[0] - R.x0 < R.x1 - port.p[0] ? [-1, 0, 0] : [1, 0, 0];
          const edge = back[2] ? (back[2] > 0 ? R.z1 : R.z0) : (back[0] > 0 ? R.x1 : R.x0);
          const reach = Math.abs((back[2] ? port.p[2] : port.p[0]) - edge) + 3.4;
          const y1 = Math.max(yEnd + 0.6, port.p[1] - 0.4);
          const P1 = [port.p[0], y1, port.p[2]], P2 = add(P1, back, reach), P3 = [P2[0], yEnd, P2[2]];
          consider([port.p, P1, P2, P3], { type: 'truck', at: P3, dir: [0, -flow, 0], truck: { x: P2[0], z: P2[2], yaw: back[2] ? 0 : 1, solid } });
        } else {
          const P1 = [port.p[0], Math.min(port.p[1] - 0.2, yEnd), port.p[2]];
          consider([port.p, P1], { type: 'truck', at: P1, dir: [0, -flow, 0], truck: { x: port.p[0], z: port.p[2], yaw: 0, solid } });
        }
      } else {
        const esc = escapePath(e, 0);
        if ((e.lane === 'left' && (lu.rowEnd === -1 || lu.rowEnd === 2)) || (e.lane === 'right' && lu.rowEnd >= 1)) {
          // end of a row: load / unload in the aisle
          const sx = e.lane === 'left' ? -1 : 1;
          const T = [esc.E[0] + sx * 3.2, esc.E[1], esc.E[2]];
          consider([...esc.pts, T], { type: 'truck', at: T, dir: [sx * flow, 0, 0], truck: { x: T[0] + sx * 2.4, z: T[2], yaw: 1, solid } });
        } else if (lu.lastRow && e.side !== 'front') {
          // last row: on the road behind the block
          const zT = lu.side * (block.u1 + 1.5);
          const T = [esc.E[0], esc.E[1], zT];
          consider([...esc.pts, T], { type: 'truck', at: T, dir: [0, 0, lu.side * flow], truck: { x: T[0], z: zT + lu.side * 2.6, yaw: 0, solid } });
        } else {
          const o = e.lane === 'left' ? [-1, 0, 0] : e.lane === 'right' ? [1, 0, 0] : [0, 0, lu.front];
          const T = add(esc.E, o, 1.4);
          consider([...esc.pts, T], { type: 'flag', at: T, dir: [o[0] * flow, 0, o[2] * flow] });
        }
      }
    }
    if (!best) continue;
    best.terminal.end = out ? 'source' : 'sink';
    commit(s, 'terminal', best.terminal, best.path, [unit.id, null], !out, null, best.n ? { stream: s.id, kind: job.kind, hits: best.n } : null);
  }

  // ---- neighbours of one block: straight across at grade, where that runs free
  const levels = (y0) => [...new Set([y0, y0 + 0.5, y0 - 0.5, y0 + 1, y0 - 1, y0 + 1.5, 0.6, 1.2, 1.8, 2.4, 3.0, 3.6]
    .map((y) => Math.round(Math.min(3.9, Math.max(Y_MIN, y)) * 100) / 100))];
  for (const job of direct) {
    const { s, eS, eD } = job;
    const r = radiusOf(s.id);
    const ownS = new Set([s.source]), ownD = new Set([s.sink]);
    let done = false;
    search: for (const [kS, kD] of [[0, 0], [1, 0], [0, 1], [1, 1], [2, 0], [0, 2], [2, 2], [3, 1], [1, 3], [3, 3], [4, 4]]) {
      const A = escapePath(eS, kS), B = escapePath(eD, kD);
      if (Math.abs(A.E[0] - B.E[0]) + Math.abs(A.E[2] - B.E[2]) > DIRECT_MAX) break;
      const head = tagAll(A.pts, 'S', ownS), tail = tagAll([...B.pts].reverse(), 'D', ownD);
      // the way out of each unit must run free before any run between them can
      if (firstHit(s.id, r, head, [s.source, null]) >= 0 || firstHit(s.id, r, tail, [null, s.sink]) >= 0) continue;
      for (const y of levels(Math.min(A.E[1], B.E[1]))) {
        const a = [A.E[0], y, A.E[2]], b = [B.E[0], y, B.E[2]];
        const zm = (a[2] + b[2]) / 2, xm = (a[0] + b[0]) / 2;
        const shapes = [[a, [b[0], y, a[2]], b], [a, [a[0], y, b[2]], b]];
        for (const j of [0, 1, -1, 2, -2, 3, -3]) {
          shapes.push([a, [a[0], y, zm + j * 0.5], [b[0], y, zm + j * 0.5], b], [a, [xm + j * 0.5, y, a[2]], [xm + j * 0.5, y, b[2]], b]);
        }
        for (const shape of shapes) {
          const mid = [{ p: A.E, own: ownS }, ...tagAll(shape, 'M', null), { p: B.E, own: null }];
          if (firstHit(s.id, r, mid) >= 0) continue;
          commit(s, 'direct', null, [...head, ...tagAll(shape, 'M', null), ...tail], [s.source, s.sink]);
          done = true;
          break search;
        }
      }
    }
    if (!done) pending.push(job);
  }

  // ---- through the pipe ways
  /** Legs from pipe way chA at xA to pipe way chB at xB: [{ch, from, to}], or null. */
  function legsBetween(chA, xA, chB, xB) {
    if (chA === chB) return [{ ch: chA, from: xA, to: xB }];
    let best = null;
    const consider = (cost, l) => { if (!best || cost < best.cost) best = { cost, legs: l }; };
    const turn = 4;
    for (const a of zChannels) {
      if (crosses(chA, a) && crosses(chB, a)) {
        consider(Math.abs(xA - a.c) + Math.abs(chA.c - chB.c) + Math.abs(a.c - xB) + 2 * turn,
          [{ ch: chA, from: xA, to: a.c }, { ch: a, from: chA.c, to: chB.c }, { ch: chB, from: a.c, to: xB }]);
      }
    }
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
    return best?.legs ?? null;
  }

  for (const job of pending) {
    if (job.eS) {                                     // unit to unit
      job.legs = legsBetween(job.chA, escapePath(job.eS).cx, job.chB, escapePath(job.eD).cx);
    } else if (job.bay) {                             // product to the loading rack
      job.eS = job.e; job.affinity = job.lu.side === layout.loading.side ? job.lu.side : 0;
      job.legs = legsBetween(job.ch, escapePath(job.e).cx, rack, job.bay.x);
    } else {                                          // to or from the battery limit at the nearer end of the main rack
      const x = escapePath(job.e).cx;
      job.xEnd = x - rack.lo < rack.hi - x ? rack.lo + 0.4 : rack.hi - 0.4;
      job.affinity = job.lu.side;
      job.legs = legsBetween(job.ch, x, rack, job.xEnd);
      // the pipe is assembled from the unit outwards, whatever the flow direction
      if (job.out) job.eS = job.e; else { job.eS = job.e; job.inward = true; }
    }
    job.length = (job.legs ?? []).reduce((sum, l) => sum + Math.abs(l.to - l.from), 0);
  }
  // long runs first: they take the preferred lanes and stay straight
  pending.sort((a, b) => b.length - a.length);

  const jobOf = new Map([...direct, ...pending].map((job) => [job.s.id, job]));
  /** Find the run of one stream through the pipe ways and lay it. Returns the streams in its way when there is none. */
  const place = (job, final) => {
    const { s } = job;
    if (job.legs === undefined) job.legs = legsBetween(job.chA, escapePath(job.eS).cx, job.chB, escapePath(job.eD).cx);
    const legs = job.legs;
    if (!legs) return null;
    const r = radiusOf(s.id);
    const eS = job.eS, eD = job.bay || job.xEnd != null ? null : job.eD;
    const ownS = new Set([eS.unit]), ownD = eD ? new Set([eD.unit]) : null;
    const laneLists = legs.map((leg) => laneOrder(leg.ch, job.affinity));
    const last = legs.length - 1;
    const free = (path, stubs) => firstHit(s.id, r, path, stubs) < 0;
    const headOf = (w) => [...tagAll(w.esc, 'S', ownS), { p: w.top, tag: 'C', own: null }];
    const tailOf = (w) => {
      const back = [...w.esc].reverse();
      return [{ p: w.top, tag: 'E', own: null }, { p: back[0], tag: 'E', own: null }, ...tagAll(back.slice(1), 'D', ownD)];
    };
    // Between a drop at x and a lane: the first tier is entered from below.
    // An upper tier is entered from the side of the pipe way: up outside
    // the outermost lane, across half way between two tiers (clear of
    // both), then onto the lane, so a drop never passes through the pipes below.
    // `v` picks how far outside the outermost lane the pipe goes up (a thick pipe on that lane needs more room).
    // `yT`: the level the pipe comes across on (the level of the drops, or one below it where that is full).
    const entry = (x, zUnit, g, ch, v = 0, yT = Y_NS) => {
      if (g.tier === 0) return [[x, yT, g.c]];
      const zEdge = ch.c + (zUnit >= ch.c ? 1 : -1) * (ch.half + EDGES[v]), yIn = g.y - 0.6;
      return [[x, yT, zEdge], [x, yIn, zEdge], [x, yIn, g.c]];
    };
    // The ways out of a unit that run free up to the level of the drops: one
    // for every place of the riser, tidiest first. `rank`: 0 the nozzle's own
    // place, 1 a little to the side, 2 anything else (far to the side, or
    // over another side of the unit).
    const waysOf = (e, own, all = false) => {
      const out = [], seen = new Set();
      variantsOf(e).forEach((ev, vi) => {
        for (let k = 0; k < SHIFTS; k++) {
          const esc = escapePath(ev, k);
          const key = `${vi}|${esc.cx.toFixed(3)}|${esc.E[2].toFixed(3)}`;
          if (seen.has(key)) continue;
          const w = { esc: esc.pts, top: [esc.cx, Y_NS, esc.E[2]], cx: esc.cx, z: esc.E[2], rank: vi ? 2 : WAYS[k][0] === 0 ? 0 : WAYS[k][0] <= 3 ? 1 : 2 };
          const path = [...tagAll(w.esc, 'S', own), { p: w.top, tag: 'C', own: null }];
          if (!all && !free(path, [e.unit, null])) {
            if (trace?.has(`${s.id}:ways`)) {
              const i = firstHit(s.id, r, path, [e.unit, null]);
              trace.log(`  way ${vi}/${k} of ${e.unit}: ${path[i - 1].p.map((q) => q.toFixed(2))} -> ${path[i].p.map((q) => q.toFixed(2))} hits ${describe(space.hit(s.id, path[i - 1].p, path[i].p, r, path[i].own, i === 1 ? e.unit : null))}`);
            }
            continue;
          }
          seen.add(key);
          out.push(w);
        }
      });
      return out;
    };
    // From the top of a riser onto a lane: straight across, or with a step
    // sideways first where that is blocked. `pass` 0: only the nozzle's own
    // riser, straight across; 1: small steps; 2: everything.
    let work = 0;
    const connect = (ways, cache, lane, ch, pass, force = false) => {
      const key = lane * 4 + pass;
      if (!force && cache.has(key)) return cache.get(key);
      const g = laneGeometry(ch, lane);
      let found = null;
      const jogs = pass === 0 ? JOGS.slice(0, 1) : pass === 1 ? JOGS.slice(0, 5) : JOGS;
      // a lane that is taken right where the pipe would step onto it needs no further look
      const x0 = ways[0]?.cx ?? 0;
      const taken = !force && pass < 2 && space.hit(s.id, [x0 - 0.3, g.y, g.c], [x0 + 0.3, g.y, g.c], r, null)?.seg;
      if (!taken) {
        search: for (const w of ways) {
          if (w.rank > pass) continue;
          for (const yT of LEVELS.slice(0, pass + 1)) {
            for (const j of jogs) {
              const x = w.cx + j * SHIFT;
              for (let v = 0; v < (g.tier ? EDGES.length : 1); v++) {
                const pts = [w.top];
                if (yT !== Y_NS) pts.push([w.cx, yT, w.z]);
                if (j) pts.push([x, yT, w.z]);
                pts.push(...entry(x, w.z, g, ch, v, yT), [x, g.y, g.c]);
                work += 1;
                if (force || free(tagAll(pts, 'C', null))) { found = { w, x, pts: pts.slice(1) }; break search; }
                if (trace?.has(`${s.id}:${lane}`)) {
                  const path = tagAll(pts, 'C', null), i = firstHit(s.id, r, path);
                  trace.log(`  j ${j} cx ${w.cx.toFixed(2)}: ${path[i - 1].p.map((q) => q.toFixed(2))} -> ${path[i].p.map((q) => q.toFixed(2))} hits ${describe(space.hit(s.id, path[i - 1].p, path[i].p, r, null))}`);
                }
              }
            }
          }
        }
      }
      if (!force) cache.set(key, found);
      return found;
    };
    /** The whole pipe for a choice of lanes, a way out (head) and a way in (tail). */
    const assemble = (geoms, head, tail) => {
      const out = [...headOf(head.w), ...tagAll(head.pts, 'C', null)];
      for (let i = 1; i <= last; i++) {
        const [P, Q] = corner(i, geoms[i - 1], geoms[i]);
        out.push({ p: P, tag: `L${i - 1}`, own: null }, { p: Q, tag: `L${i}`, own: null });
      }
      const g = geoms[last];
      if (tail) {
        out.push({ p: [tail.x, g.y, g.c], tag: `L${last}`, own: null });
        out.push(...tagAll([...tail.pts].reverse().slice(1), 'E', null));
        // down to the unit, or to the loading arm of the bay
        out.push(...(tail.w.esc ? tailOf(tail.w) : tagAll([tail.w.top, [job.bay.x, 4.05, job.bay.z]], 'E', null)));
      } else out.push({ p: [job.xEnd, g.y, g.c], tag: `L${last}`, own: null });
      return out;
    };
    // where leg i - 1 hands over to leg i: the end of the run on the one lane and the step up or down to the other
    const corner = (i, gA, gB) => (legs[i - 1].ch.axis === 'x'
      ? [[gB.c, gA.y, gA.c], [gB.c, gB.y, gA.c]] : [[gA.c, gA.y, gB.c], [gA.c, gB.y, gB.c]]);

    // Search: lanes leg by leg, tidiest first; a lane is taken when the way
    // from the unit onto it (first leg), the run from the previous lane and
    // the step between the two, and the way down to the unit (last leg) all
    // run free. Dead ends are backed out of.
    const waysS = waysOf(eS, ownS);
    const waysD = eD ? waysOf(eD, ownD) : job.bay ? [{ esc: null, top: [job.bay.x, Y_NS, job.bay.z], cx: job.bay.x, z: job.bay.z, rank: 0 }] : null;
    const headCache = new Map(), tailCache = new Map();
    const geoms = [];
    let budget = 0, found = null, pass = 0;
    const rec = (i, start, head) => {
      for (const lane of laneLists[i]) {
        if (budget-- <= 0 || work > 40000) return false;
        const g = laneGeometry(legs[i].ch, lane);
        let from = start, h = head;
        if (i === 0) {
          h = connect(waysS, headCache, lane, legs[0].ch, pass);
          if (!h) { if (trace?.has(s.id)) trace.log(`${s.id} lane ${lane} (y ${g.y}, c ${g.c.toFixed(2)}): no way onto it`); continue; }
          from = [h.x, g.y, g.c];
        } else {
          const [P, Q] = corner(i, geoms[i - 1], g);
          if (!free([{ p: start }, { p: P, own: null }, { p: Q, own: null }])) continue;
          from = Q;
        }
        geoms[i] = g;
        if (i < last) { if (rec(i + 1, from, h)) return true; continue; }
        let t = null, end;
        if (waysD) {
          t = connect(waysD, tailCache, lane, legs[i].ch, pass);
          if (!t) continue;
          end = [t.x, g.y, g.c];
        } else end = [job.xEnd, g.y, g.c];
        if (!free([{ p: from }, { p: end, own: null }])) {
          if (trace?.has(s.id)) trace.log(`${s.id} lane ${lane} (y ${g.y}, c ${g.c.toFixed(2)}): run ${from.map((v) => v.toFixed(1))} -> ${end.map((v) => v.toFixed(1))} hits ${describe(space.hit(s.id, from, end, r, null))}`);
          continue;
        }
        const path = assemble(geoms.slice(0, last + 1), h, t);
        if (firstHit(s.id, r, path, stubs) >= 0) continue;
        found = { n: 0, path, geoms: geoms.slice(0, last + 1) };
        return true;
      }
      return false;
    };
    const stubs = [eS.unit, eD ? eD.unit : null];
    if (waysS.length && (!waysD || waysD.length)) {
      for (pass = 0; pass < 3 && !found; pass++) {
        budget = pass < 2 ? 800 : 2500;
        // a pipe that cannot get down to its unit from any lane needs no search
        if (waysD && legs.length > 1 && !laneLists[last].some((lane) => connect(waysD, tailCache, lane, legs[last].ch, pass))) continue;
        rec(0, null, null);
      }
    }
    let best = found;
    if (!best) {
      // no free run: the tidiest one, reported
      const gs = legs.map((leg, i) => laneGeometry(leg.ch, laneLists[i][0]));
      const h = connect(waysS.length ? waysS : waysOf(eS, ownS, true), null, laneLists[0][0], legs[0].ch, 2, true);
      const t = waysD ? connect(waysD.length ? waysD : waysOf(eD, ownD, true), null, laneLists[last][0], legs[last].ch, 2, true) : null;
      const path = assemble(gs, h, t);
      const i = firstHit(s.id, r, path, stubs);
      const it = i < 0 ? null : space.hit(s.id, path[i - 1].p, path[i].p, r, path[i].own, i === 1 ? stubs[0] : i === path.length - 1 ? stubs[1] : null);
      best = { n: countHits(s.id, r, path, stubs), path, geoms: gs, tag: i < 0 ? '' : path[i].tag, against: describe(it), at: i < 0 ? null : path[i].p };
      if (trace?.has(s.id)) trace.log(`${s.id}: no free run. ways out ${waysS.length}, ways in ${waysD?.length ?? '-'}, budget left ${budget}, legs ${legs.map((l) => l.ch.id)}`);
      if (!final) {
        // Pipes laid earlier that stand in the nozzle's own way out (or in): they are taken up and laid again after this one.
        const inWay = new Set();
        const look = (pts, unit) => {
          for (let k = 1; k < pts.length; k++) {
            const all = [];
            space.hit(s.id, pts[k - 1].p, pts[k].p, r, pts[k].own, k === 1 ? unit : null, all);
            for (const item of all) if (item.seg && space.paths.has(item.id) && jobOf.has(item.id)) inWay.add(item.id);
          }
        };
        look(headOf(waysOf(eS, ownS, true)[0]), eS.unit);
        if (eD) look(headOf(waysOf(eD, ownD, true)[0]).map((q) => ({ ...q, own: q.own ? ownD : null })), eD.unit);
        if (inWay.size) return [...inWay];
      }
    }
    const uses = [];
    const use = (id, lo, hi, tier) => uses.push({ id, lo, hi, tier });
    legs.forEach((leg, i) => {
      const g = best.geoms[i], pts = best.path;
      // the stretch of the pipe way this leg really uses
      const along = pts.filter((q) => q.tag === `L${i}` || (i === 0 && q.tag === 'C') || (i === last && q.tag === 'E'))
        .filter((q) => Math.abs(q.p[leg.ch.axis === 'x' ? 2 : 0] - g.c) < 1e-6 && Math.abs(q.p[1] - g.y) < 1e-6).map((q) => q.p[leg.ch.axis === 'x' ? 0 : 2]);
      if (along.length) use(leg.ch.id, Math.min(...along), Math.max(...along), g.tier);
    });
    let terminal = null;
    if (job.bay) {
      const at = best.path[best.path.length - 1].p;
      terminal = { type: 'truck', at, dir: [0, -1, 0], end: 'source', truck: { x: job.bay.x, z: job.bay.z, yaw: 1, solid: false, bay: true } };
    } else if (job.xEnd != null) {
      const at = best.path[best.path.length - 1].p;
      const sx = job.xEnd < (rack.lo + rack.hi) / 2 ? -1 : 1;
      terminal = { type: 'flag', at, dir: [sx * (job.out ? 1 : -1), 0, 0], end: job.out ? 'source' : 'sink', limit: true };
    }
    commit(s, terminal ? 'terminal' : 'rack', terminal, best.path, stubs, !!job.inward, uses,
      best.n ? { stream: s.id, kind: 'rack', hits: best.n, tag: best.tag, against: best.against, at: best.at } : null);
    return null;
  };

  const queue = [...pending];
  const taken = new Map();
  let rips = 0;
  while (queue.length) {
    const job = queue.shift();
    const n = taken.get(job.s.id) ?? 0;
    const inWay = place(job, n >= 2 || rips >= 60);
    if (!inWay) continue;
    // take up what blocks this nozzle, lay this pipe, then the others again
    taken.set(job.s.id, n + 1);
    rips += 1;
    if (trace?.has(job.s.id)) trace.log(`${job.s.id}: taking up ${inWay}`);
    for (const id of inWay) { space.removePath(id); routes.delete(id); }
    queue.unshift(job, ...inWay.map((id) => jobOf.get(id)));
  }

  // pipes for which no free run was found: {stream, kind, hits, tag, against, at}
  routes.unresolved = [...routes.values()].filter((q) => q.problem).map((q) => q.problem);
  if (channelUse) {
    for (const q of routes.values()) {
      for (const u of q.uses ?? []) {
        if (!channelUse.has(u.id)) channelUse.set(u.id, { spans: [], tiers: 0 });
        const c = channelUse.get(u.id);
        c.spans.push([u.lo, u.hi]);
        c.tiers = Math.max(c.tiers, u.tier + 1);
      }
    }
  }
  routes.use = channelUse;
  return routes;
}

/**
 * Quality check of a set of routes, in true 3D:
 *   pipe-pipe   two different streams whose centrelines come closer than the
 *               sum of their radii (only the nozzle stubs of two streams at
 *               the SAME unit are exempt: the equipment places its nozzles);
 *   pipe-unit   a segment through equipment other than the two units the pipe
 *               connects (and, past the way out, through those too);
 *   pipe-steel  a segment through a post or beam of a pipe way.
 * @param {Map} routes  result of routePipes
 * @param {Map} geo     unit id -> outline
 * @param {object[]} streams  data.streams
 * @param {(id: string) => number} [radiusOf]  drawn radius of a pipe
 * @param {object} [layout]  for the steel
 * @returns {Array<{type, stream, other?, unit?, distance?, need?, at}>}
 */
export function findPipeClashes(routes, geo, streams, radiusOf = () => 0.05, layout = null) {
  const out = [];
  const sById = new Map(streams.map((s) => [s.id, s]));
  const space = new Space();
  const seen = new Set();
  for (const r of routes.values()) {
    const s = sById.get(r.id), pts = r.points, rad = radiusOf(r.id);
    for (let i = 0; i + 1 < pts.length; i++) {
      const stub = i === 0 ? s?.source ?? null : i === pts.length - 2 ? s?.sink ?? null : null;
      const it = space.hit(r.id, pts[i], pts[i + 1], rad - CLEARANCE, null);
      // report every partner once: walk on while there are hits not yet seen
      if (it && !(stub && it.stub === stub)) {
        const key = [r.id, it.id].sort().join('|');
        if (!seen.has(key)) {
          seen.add(key);
          out.push({ type: 'pipe-pipe', stream: r.id, other: it.id, distance: segmentDistance(pts[i], pts[i + 1], it.a, it.b), need: rad + it.r, at: pts[i] });
        }
      }
    }
    space.addPath(r.id, pts, rad, [s?.source ?? null, s?.sink ?? null]);
  }
  const steel = layout ? steelMembers(layout, null).map(memberBounds) : [];
  for (const r of routes.values()) {
    const s = sById.get(r.id), pts = r.points, rad = radiusOf(r.id);
    for (const [id, g] of geo) {
      const own = id === s.source || id === s.sink;
      const rect = rectOf(g, -0.25);
      if (rect.x1 <= rect.x0 || rect.z1 <= rect.z0) continue;
      for (let i = 0; i + 1 < pts.length; i++) {
        // the first / last segments are the nozzle stub and its way out of the unit's own outline
        if (own && (i < 3 || i > pts.length - 5)) continue;
        const a = pts[i], b = pts[i + 1];
        if (Math.min(a[1], b[1]) > g.h - 0.2) continue;
        if (segHitsRect(a, b, rect)) { out.push({ type: 'pipe-unit', stream: r.id, unit: id, segment: i, at: a }); break; }
      }
    }
    const t = rad * 0.9;
    steelLoop: for (const m of steel) {
      for (let i = 0; i + 1 < pts.length; i++) {
        const a = pts[i], b = pts[i + 1];
        if (Math.max(a[0], b[0]) + t > m.x0 && Math.min(a[0], b[0]) - t < m.x1 && Math.max(a[1], b[1]) + t > m.y0 && Math.min(a[1], b[1]) - t < m.y1
          && Math.max(a[2], b[2]) + t > m.z0 && Math.min(a[2], b[2]) - t < m.z1) { out.push({ type: 'pipe-steel', stream: r.id, at: a }); break steelLoop; }
      }
    }
  }
  return out;
}
