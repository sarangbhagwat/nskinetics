// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Structural steel of the pipe ways. Pure (plain numbers), because two
// parties need the same answer: the pipe router keeps every pipe clear of
// every member that MAY be built, and the scene builds the members along the
// stretches that carry pipe.
//
//   main rack   bents on a fixed grid along x: two posts, a cross beam under
//               every tier of pipes, knee braces; a longitudinal beam on top
//   sub-rack    portal frames on the same grid, one beam per tier
//   aisle       pipe bridge over the access road: portals wide enough for a
//               truck, one beam per tier
//
// A member is [cx, cy, cz, sx, sy, sz, kind, rotX]: an axis-aligned box
// (kind 0 steel), optionally turned about the x axis (knee braces).
import { RACK_HALF, RACK_BAY, SUB_WIDTH, Y_NS, Y_EW, TIER_STEP } from './constants.js';

export const MAX_TIERS = 6;
const POST = 0.26, SUB_POST = 0.18;

/** y of the pipe centrelines of a tier of a pipe way. */
export function tierY(axis, tier) {
  return axis === 'x' ? Y_EW + tier * TIER_STEP : (tier === 0 ? Y_NS : Y_EW + (tier - 0.5) * TIER_STEP);
}

const gridX = (layout) => {
  const xs = [];
  for (let x = layout.site.x0 + 3; x <= layout.site.x1 - 3 + 1e-6; x += RACK_BAY) xs.push(x);
  return xs;
};

/** Merge used stretches [[lo, hi], ...] that are less than `gap` apart. */
function merge(list, gap) {
  const sorted = [...list].sort((p, q) => p[0] - q[0]);
  const out = [];
  for (const [lo, hi] of sorted) {
    const last = out[out.length - 1];
    if (last && lo - last[1] < gap) last[1] = Math.max(last[1], hi); else out.push([lo, hi]);
  }
  return out;
}

/**
 * @param {object} layout  result of computeLayout
 * @param {Map<string, {spans: Array<[number, number]>, tiers: number}>|null} use
 *   per pipe way the stretches that carry pipe and the number of tiers in use
 *   (from the router). `null`: every member that may ever be built, with all
 *   tiers (what the router keeps clear of).
 * @returns {number[][]} members
 */
export function steelMembers(layout, use = null) {
  const out = [];
  const box = (cx, cy, cz, sx, sy, sz, rotX = 0) => out.push([cx, cy, cz, sx, sy, sz, 0, rotX]);
  const all = use === null;
  const xs = gridX(layout);
  const spansOf = (ch) => (all ? [[ch.lo, ch.hi]] : merge(use.get(ch.id)?.spans ?? [], 2 * RACK_BAY));
  const tiersOf = (ch, least) => (all ? MAX_TIERS : Math.max(least, use.get(ch.id)?.tiers ?? 0));
  for (const ch of layout.channels) {
    const spans = spansOf(ch);
    if (!spans.length) continue;
    if (ch.kind === 'rack') {
      const tiers = tiersOf(ch, 2);
      const zc = RACK_HALF - 0.15;
      const top = tierY('x', tiers - 1) + 0.5;
      for (const [lo, hi] of spans) {
        const bents = xs.filter((x) => x >= lo - RACK_BAY && x <= hi + RACK_BAY);
        if (!bents.length) continue;
        for (const x of bents) {
          box(x, top / 2, -zc, POST, top, POST); box(x, top / 2, zc, POST, top, POST);
          for (let t = 0; t < tiers; t++) box(x, tierY('x', t) - 0.42, 0, 0.2, 0.26, 2 * zc);
          // knee braces under the first beam
          const yb = tierY('x', 0) - 0.55;
          for (const s of [-1, 1]) box(x, yb - 0.45, s * (zc - 0.5), 0.12, 0.12, 1.35, s * Math.PI / 4);
        }
        const x0 = bents[0], x1 = bents[bents.length - 1];
        if (x1 > x0) for (const z of [-zc, zc]) box((x0 + x1) / 2, top, z, x1 - x0 + POST, 0.2, 0.2);
      }
    } else if (ch.axis === 'x') {
      const tiers = tiersOf(ch, 1);
      const zs = SUB_WIDTH / 2 - 0.1, h = tierY('x', tiers - 1) + 0.3;
      for (const [lo, hi] of spans) {
        const x0 = Math.max(ch.lo, lo - 1), x1 = Math.min(ch.hi, hi + 1);
        let frames = xs.filter((x) => x >= x0 - 0.5 * RACK_BAY && x <= x1 + 0.5 * RACK_BAY && x >= ch.lo && x <= ch.hi);
        if (!frames.length) frames = [xs.reduce((b, x) => (Math.abs(x - (x0 + x1) / 2) < Math.abs(b - (x0 + x1) / 2) ? x : b), xs[0])];
        for (const x of frames) {
          box(x, h / 2, ch.c - zs, SUB_POST, h, SUB_POST); box(x, h / 2, ch.c + zs, SUB_POST, h, SUB_POST);
          for (let t = 0; t < tiers; t++) box(x, tierY('x', t) - 0.4, ch.c, 0.16, 0.2, 2 * zs);
        }
        if (frames.length > 1) for (const z of [ch.c - zs, ch.c + zs]) box((frames[0] + frames[frames.length - 1]) / 2, h, z, frames[frames.length - 1] - frames[0] + SUB_POST, 0.14, 0.14);
      }
    } else {
      // pipe bridge over the aisle road, from the edge of the main rack outwards
      const tiers = tiersOf(ch, 1);
      const half = 3.4, h = tierY('z', tiers - 1) + 0.45;
      const side = ch.hi > 0.5 ? 1 : -1;
      const clear = RACK_HALF + 1.2, reach = Math.max(Math.abs(ch.lo), Math.abs(ch.hi));
      const zsAll = [];
      for (let u = clear; u <= reach + 1e-6; u += 10) zsAll.push(side * u);
      for (const [lo, hi] of spans) {
        const a = Math.min(Math.abs(lo), Math.abs(hi)), b = Math.max(Math.abs(lo), Math.abs(hi));
        const frames = zsAll.filter((z) => Math.abs(z) >= a - 10 && Math.abs(z) <= b + 10);
        for (const z of frames) {
          box(ch.c - half, h / 2, z, SUB_POST, h, SUB_POST); box(ch.c + half, h / 2, z, SUB_POST, h, SUB_POST);
          for (let t = 0; t < tiers; t++) box(ch.c, tierY('z', t) - 0.38, z, 2 * half, 0.2, 0.16);
        }
      }
    }
  }
  return out;
}

/** Axis-aligned bounds of a member: {x0, x1, y0, y1, z0, z1}. */
export function memberBounds(m) {
  const [cx, cy, cz, sx, sy, sz, , rotX] = m;
  if (rotX) {
    // a brace turned about x: its bounds in y and z
    const c = Math.abs(Math.cos(rotX)), s = Math.abs(Math.sin(rotX));
    const hy = (sy * c + sz * s) / 2, hz = (sy * s + sz * c) / 2;
    return { x0: cx - sx / 2, x1: cx + sx / 2, y0: cy - hy, y1: cy + hy, z0: cz - hz, z1: cz + hz };
  }
  return { x0: cx - sx / 2, x1: cx + sx / 2, y0: cy - sy / 2, y1: cy + sy / 2, z0: cz - sz / 2, z1: cz + sz / 2 };
}
