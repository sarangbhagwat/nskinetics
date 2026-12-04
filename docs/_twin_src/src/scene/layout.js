// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Plot plan generator. Pure (no three.js, no DOM): data + footprints in,
// positions and pipe ways out, so it also runs under node for tests.
//
// The site is organised like a real grass-roots plant:
//
//                      N
//     +---------+ +-------------+ +------+
//     | row 2   | | row 2       | |      |      equipment rows, parallel to the rack
//     |=sub-rack| |==sub-rack===| |      |      one sub-rack in front of every further row
//     | row 1   | | row 1       | |row 1 |
//     | pumps   | | pumps       | |pumps |      pump strip: pumps, tees, low exchangers
//   ==+=========+=+=============+=+======+==    main pipe rack (z = 0), west -> east
//     | pumps   |a| ...                         a = aisle: access road + north-south pipe way
//     | row 1   |i|
//     +---------+s+
//
// Slots are sized from the ENVELOPE of every scenario's footprint, so the
// layout is the same in all scenarios and nothing ever overlaps when a
// scenario makes a unit bigger (more fermentors, a longer cooling tower).
import {
  RACK_HALF, RACK_EDGE, SUB_WIDTH, ROW_BACK, AUX_GAP, AISLE, BLOCK_PAD, GAP_MAIN, GAP_AUX,
  AUX_MAX_HEIGHT, SITE_MARGIN,
} from './constants.js';
import { PLOT_PLAN } from './plotplan.js';

const AUX_KINDS = new Set(['pump', 'mixer', 'splitter', 'valve']);
const NORTH = -1, SOUTH = 1;

/**
 * Least-squares placement of items on a line: every item wants its centre at
 * `t`, items must not overlap (plus `gap`) and must stay inside [lo, hi].
 * Solved exactly by isotonic regression (pool adjacent violators).
 * @param {Array<{t: number, w: number}>} items  (reordered by target)
 * @returns {Array<{item, x}>}
 */
export function spread(items, lo, hi, gap) {
  const sorted = [...items].sort((a, b) => a.t - b.t);
  if (!sorted.length) return [];
  const off = [];
  let o = 0;
  sorted.forEach((it, i) => {
    o += i === 0 ? it.w / 2 : sorted[i - 1].w / 2 + gap + it.w / 2;
    off.push(o);
  });
  const total = o + sorted[sorted.length - 1].w / 2;
  // pool adjacent violators on y_i = t_i - off_i (must be non-decreasing)
  const blocks = [];
  sorted.forEach((it, i) => {
    blocks.push({ sum: it.t - off[i], n: 1 });
    while (blocks.length > 1) {
      const b = blocks[blocks.length - 1], a = blocks[blocks.length - 2];
      if (a.sum / a.n <= b.sum / b.n) break;
      a.sum += b.sum; a.n += b.n; blocks.pop();
    }
  });
  const ys = [];
  for (const b of blocks) for (let k = 0; k < b.n; k++) ys.push(b.sum / b.n);
  const yMax = hi - total;
  return sorted.map((item, i) => {
    let y = ys[i];
    if (yMax >= lo) y = Math.min(yMax, Math.max(lo, y));
    else y = lo - (total - (hi - lo)) / 2;            // does not fit: centre the overflow
    return { item, x: y + off[i] };
  });
}

/**
 * Largest volume a vessel has in any scenario in which it runs.
 * @param {object} model  plant data: the file itself, or the app's wrapper of it (`raw`)
 * @returns {{volume: number, scenario: string}|null}  m3 and the scenario id; null when the data gives none
 */
export function largestVolume(model, id) {
  let best = null;
  for (const [scenario, s] of Object.entries(model.scenarios ?? model.raw?.scenarios ?? {})) {
    const u = s.units?.[id];
    const volume = u?.design?.['Total volume']?.[0] ?? u?.extra?.volume;
    if (u?.active !== false && Number.isFinite(volume) && (!best || volume > best.volume)) best = { volume, scenario };
  }
  return best;
}

/**
 * What a bund holds, in m3: its plan inside the wall, less the ground its
 * tanks stand on (the whole rectangle of each outline, which errs on the
 * safe side for a round tank), times the height of the wall.
 * @param {{units: string[], x0, x1, z0, z1, h, t}} bund  x0..z1 are the centre lines of the wall
 * @param {Map<string, {w: number, d: number}>} outlines  unit id -> outline (layout.units, or plant.geo() of a scenario)
 */
export function bundCapacity(bund, outlines) {
  const plan = (bund.x1 - bund.x0 - bund.t) * (bund.z1 - bund.z0 - bund.t);
  const ground = bund.units.reduce((sum, id) => { const g = outlines.get(id); return sum + (g ? g.w * g.d : 0); }, 0);
  return Math.max(0, plan - ground) * bund.h;
}

/**
 * @param {{units: object[], areas: object[], streams: object[]}} model  plant_data topology
 * @param {Map<string, {w: number, d: number, h: number}>} sizes  footprint envelope per unit (library frame)
 * @param {object} [plan]  see plotplan.js
 */
export function computeLayout(model, sizes, plan = PLOT_PLAN) {
  const unitById = new Map(model.units.map((u) => [u.id, u]));
  const streamById = new Map(model.streams.map((s) => [s.id, s]));
  const areaById = new Map(model.areas.map((a) => [a.id, a]));
  const yawOf = (id) => (((plan.yaw?.[id] ?? 0) % 4) + 4) % 4;
  const dims = (id) => {
    const s = sizes.get(id) ?? { w: 2, d: 2, h: 2 };
    return yawOf(id) % 2 ? { w: s.d, d: s.w, h: s.h } : { w: s.w, d: s.d, h: s.h };
  };
  const forcedAux = new Set(plan.aux ?? []);
  const listed = new Set();
  for (const b of Object.values(plan.blocks)) for (const row of b.rows ?? []) for (const id of row) listed.add(id);
  const isAux = (u) => !listed.has(u.id) && (AUX_KINDS.has(u.kind) || forcedAux.has(u.id))
    && dims(u.id).h <= AUX_MAX_HEIGHT;

  // ------------------------------------------------------------- blocks
  const blocks = [];
  const blockOfArea = new Map();
  for (const [sideName, side] of [['north', NORTH], ['south', SOUTH]]) {
    for (const key of plan.sides[sideName] ?? []) {
      const def = plan.blocks[key];
      if (!def) continue;
      const areas = (def.areas ?? []).filter((a) => areaById.has(a));
      const block = {
        id: key, side, areas, fixed: def.fixed ?? null, kind: def.kind ?? 'process', align: def.align ?? [],
        title: def.title ?? areas.map((a) => areaById.get(a).name).join(' · '),
        code: areas.map((a) => areaById.get(a).code).filter(Boolean).join(' · '),
        rows: (def.rows ?? []).map((row) => ({ main: row.filter((id) => unitById.has(id) && !isAux(unitById.get(id))), aux: [] })),
      };
      blocks.push(block);
      for (const a of areas) if (!blockOfArea.has(a)) blockOfArea.set(a, block);
    }
  }
  // units of the data that the plan does not name
  const placed = new Map();     // unit id -> {block, row}
  blocks.forEach((b) => b.rows.forEach((row, r) => row.main.forEach((id) => placed.set(id, { block: b, row: r }))));
  for (const u of model.units) {
    if (placed.has(u.id) || isAux(u)) continue;
    let b = blockOfArea.get(u.area);
    if (b?.fixed) b = null;
    if (!b) {
      const north = blocks.filter((x) => x.side === NORTH).length;
      const area = areaById.get(u.area);
      b = { id: `auto:${u.area}`, side: north <= blocks.length - north ? NORTH : SOUTH, areas: [u.area],
        title: area?.name ?? u.area, code: area?.code ?? '', rows: [{ main: [], aux: [] }] };
      blocks.push(b);
      blockOfArea.set(u.area, b);
    }
    const r = b.rows.length - 1;
    b.rows[r].main.push(u.id);
    placed.set(u.id, { block: b, row: r });
  }
  for (const b of blocks) {
    b.rows.forEach((row, r) => { row.align = b.align[r] ?? 'center'; });
    b.rows = b.rows.filter((row) => row.main.length);
    if (!b.rows.length) b.rows.push({ main: [], aux: [] });
    b.rows.forEach((row, r) => row.main.forEach((id) => placed.set(id, { block: b, row: r })));
  }

  // ------------------------------------------------------ stream graph
  const upOf = (id) => unitById.get(id).ins.map((s) => streamById.get(s)?.source).filter(Boolean);
  const downOf = (id) => unitById.get(id).outs.map((s) => streamById.get(s)?.sink).filter(Boolean);
  /** Nearest main (row) unit reached through pump-strip items only. */
  function nearestMain(id, next) {
    const seen = new Set([id]);
    let frontier = [id];
    for (let depth = 1; depth <= 8 && frontier.length; depth++) {
      const nxt = [];
      for (const f of frontier) {
        for (const n of next(f)) {
          if (seen.has(n) || !unitById.has(n)) continue;
          seen.add(n);
          if (placed.has(n)) return { id: n, depth };
          nxt.push(n);
        }
      }
      frontier = nxt;
    }
    return null;
  }

  // ---------------------------------------------------- pump strip items
  const auxInfo = new Map();
  for (const u of model.units) {
    if (!isAux(u)) continue;
    const up = nearestMain(u.id, upOf);
    const down = nearestMain(u.id, downOf);
    let anchor = plan.anchor?.[u.id] && placed.has(plan.anchor[u.id]) ? plan.anchor[u.id] : null;
    if (!anchor) {
      if (up && down) {
        // a pump stands at the vessel it draws from (short suction line); a tee nearer to where its stream goes
        const preferUp = u.kind === 'pump' ? true : up.depth < down.depth;
        anchor = preferUp ? up.id : down.id;
      } else anchor = (up ?? down)?.id ?? null;
    }
    let home = anchor ? placed.get(anchor) : null;
    if (!home) {
      const b = [blockOfArea.get(u.area), ...blocks].find((x) => x && !x.fixed);
      home = { block: b, row: 0 };
    }
    auxInfo.set(u.id, { up, down, ...home });
    home.block.rows[home.row].aux.push(u.id);
  }

  // ----------------------------------------------------- block geometry
  const bunded = new Set(plan.bund ?? []);
  const gapBetween = (a, b) => {
    const da = dims(a), db = dims(b);
    // room for the risers of both units, growing with the size of the larger one
    const gap = Math.min(6.5, GAP_MAIN + 0.1 * Math.max(da.w, da.d, db.w, db.d));
    // tanks in a bund: shell to shell at least half the diameter of the larger tank
    return bunded.has(a) && bunded.has(b) ? Math.max(gap, 0.5 * Math.max(da.w, da.d, db.w, db.d) + 0.5) : gap;
  };
  const units = new Map();
  const channels = [];
  const cursor = { [NORTH]: 0, [SOUTH]: 0 };
  for (const b of blocks) {
    // --- depth (u = distance from the rack centreline)
    let u = RACK_HALF + RACK_EDGE;
    b.u0 = RACK_HALF + 0.7;
    b.rows.forEach((row, r) => {
      if (r > 0) {
        row.uCorridor = u + SUB_WIDTH / 2;
        u += SUB_WIDTH + 0.9;
      }
      row.auxDepth = row.aux.reduce((m, id) => Math.max(m, dims(id).d), 0);
      if (row.auxDepth > 0) { row.uAux = u; u += row.auxDepth + AUX_GAP; }
      row.depth = row.main.reduce((m, id) => Math.max(m, dims(id).d), 0);
      row.uMain = u;
      u += row.depth + ROW_BACK;
    });
    b.u1 = u + BLOCK_PAD - ROW_BACK;
    if (b.fixed) b.u1 = RACK_HALF + RACK_EDGE + b.fixed.d;
    // --- width
    for (const row of b.rows) {
      row.gaps = row.main.slice(1).map((id, i) => gapBetween(row.main[i], id));
      row.length = row.main.reduce((s, id) => s + dims(id).w, 0) + row.gaps.reduce((s, g) => s + g, 0);
      row.auxLength = row.aux.reduce((s, id) => s + dims(id).w + GAP_AUX, 0);
    }
    const inner = b.fixed ? b.fixed.w - 2 * BLOCK_PAD : Math.max(8, ...b.rows.map((row) => Math.max(row.length, row.auxLength)));
    b.x0 = cursor[b.side];
    b.ix0 = b.x0 + BLOCK_PAD;
    b.ix1 = b.ix0 + inner;
    b.x1 = b.ix1 + BLOCK_PAD;
    cursor[b.side] = b.x1 + AISLE;
    // --- equipment rows: flush at both ends where that does not open silly gaps
    b.rows.forEach((row, r) => {
      const n = row.main.length;
      if (!n) return;
      const slack = inner - row.length;
      const extra = n > 1 && slack / (n - 1) <= 7 ? slack / (n - 1) : 0;
      let x = b.ix0 + (extra || row.align === 'start' ? 0 : row.align === 'end' ? slack : slack / 2);
      row.main.forEach((id, i) => {
        const dm = dims(id);
        units.set(id, {
          id, x: x + dm.w / 2, z: b.side * (row.uMain + dm.d / 2), yaw: yawOf(id), w: dm.w, d: dm.d, h: dm.h,
          block: b.id, row: r, aux: false, side: b.side,
        });
        x += dm.w + (row.gaps[i] ?? 0) + extra;
      });
    });
  }

  // ---------------------------------------------------- pump strips (x)
  const blockById = new Map(blocks.map((b) => [b.id, b]));
  for (const b of blocks) {
    b.rows.forEach((row, r) => {
      if (!row.aux.length) return;
      const clampX = (x) => Math.min(b.ix1, Math.max(b.ix0, x));
      const items = row.aux.map((id) => {
        const info = auxInfo.get(id);
        // between the outlet nozzle of what feeds it (east face) and the
        // inlet nozzle of what it feeds (west face)
        const upUnit = info.up && units.get(info.up.id);
        // a pump stands in front of its suction vessel; anything else beyond the outlet (east) face of what feeds it
        const xu = upUnit ? clampX(unitById.get(id).kind === 'pump' ? upUnit.x : upUnit.x + upUnit.w / 2 + 1.2) : null;
        const xd = info.down && units.get(info.down.id) ? clampX(units.get(info.down.id).x - units.get(info.down.id).w / 2 - 1.2) : null;
        let t;
        if (xu != null && unitById.get(id).kind === 'pump') t = xu;
        else if (xu != null && xd != null) t = xu + (xd - xu) * (info.up.depth / (info.up.depth + info.down.depth));
        else t = xu ?? xd ?? (b.ix0 + b.ix1) / 2;
        return { id, t, w: dims(id).w };
      });
      for (const { item, x } of spread(items, b.ix0, b.ix1, GAP_AUX)) {
        const dm = dims(item.id);
        units.set(item.id, {
          id: item.id, x, z: b.side * (row.uAux + row.auxDepth / 2), yaw: yawOf(item.id), w: dm.w, d: dm.d, h: dm.h,
          block: b.id, row: r, aux: true, side: b.side,
        });
      }
    });
  }

  // ------------------------------------------------------------- bund
  // A wall (dike) around the flammable product tanks. Its near side runs
  // between the tanks and their pumps. It is as deep as it takes to hold the
  // required share of the largest tank of any scenario behind a wall of the
  // given height, net of the ground the tanks stand on; the pad of the block
  // reaches as far as the wall. Without tank volumes in the data it simply
  // encloses the tanks.
  const bunds = [];
  {
    const inside = [...bunded].map((id) => units.get(id)).filter(Boolean);
    if (inside.length) {
      const rule = plan.bundRule ?? {};
      const share = rule.share ?? 1.1, h = rule.wall ?? 1.2, t = 0.3;
      const side = inside[0].side;
      const near = Math.min(...inside.map((u) => Math.abs(u.z) - u.d / 2)) - 0.9, far = Math.max(...inside.map((u) => Math.abs(u.z) + u.d / 2)) + 2.2;
      const x0 = Math.min(...inside.map((u) => u.x - u.w / 2)) - 2.2, x1 = Math.max(...inside.map((u) => u.x + u.w / 2)) + 2.2;
      let largest = null;
      for (const u of inside) {
        const v = largestVolume(model, u.id);
        if (v && (!largest || v.volume > largest.volume)) largest = { id: u.id, ...v };
      }
      let depth = far - near;
      if (largest) {
        const ground = inside.reduce((sum, u) => sum + u.w * u.d, 0);
        // to the next half metre: the capacity is a little more than asked for, never a little less
        depth = Math.max(depth, Math.ceil(2 * (((share * largest.volume) / h + ground) / (x1 - x0 - t) + t)) / 2);
      }
      const zA = side * near, zB = side * (near + depth);
      bunds.push({ units: inside.map((u) => u.id), x0, x1, z0: Math.min(zA, zB), z1: Math.max(zA, zB), h, t, share, largest });
      const b = blockById.get(inside[0].block);
      b.u1 = Math.max(b.u1, near + depth + 0.3);
    }
  }

  // ------------------------------------------------------------ pipe ways
  const xMax = Math.max(cursor[NORTH], cursor[SOUTH]) - AISLE;
  const site = { x0: -AISLE, x1: xMax + AISLE };
  channels.push({ id: 'rack', axis: 'x', c: 0, lo: site.x0 + 2, hi: site.x1 - 2, half: RACK_HALF - 0.5, kind: 'rack' });
  for (const b of blocks) {
    b.rows.forEach((row, r) => {
      row.channel = 'rack';
      if (r === 0) return;
      row.channel = `${b.id}/sub${r}`;
      channels.push({ id: row.channel, axis: 'x', c: b.side * row.uCorridor, lo: b.x0 - AISLE / 2 - 2.4, hi: b.x1 + AISLE / 2 + 2.4,
        half: SUB_WIDTH / 2 - 0.35, kind: 'sub', block: b.id });
    });
  }
  const aisles = [];
  for (const side of [NORTH, SOUTH]) {
    const list = blocks.filter((b) => b.side === side);
    for (let i = 0; i <= list.length; i++) {
      const west = list[i - 1], east = list[i];
      const x = east ? east.x0 - AISLE / 2 : west.x1 + AISLE / 2;
      const reach = Math.max(0, ...[west, east].filter(Boolean).flatMap((b) => b.rows.map((row) => row.uCorridor ?? 0)));
      const depth = Math.max(...[west, east].filter(Boolean).map((b) => b.u1));
      const aisle = { id: `aisle:${side < 0 ? 'n' : 's'}${i}`, side, x, depth, reach, edge: !west || !east };
      aisles.push(aisle);
      if (reach > 0) {
        channels.push({ id: aisle.id, axis: 'z', c: x, lo: Math.min(0, side * (reach + SUB_WIDTH / 2)), hi: Math.max(0, side * (reach + SUB_WIDTH / 2)),
          half: 2.0, kind: 'aisle' });
      }
    }
  }
  for (const u of units.values()) {
    const b = blockById.get(u.block);
    u.channel = b.rows[u.row].channel;
    u.front = -u.side;                       // z direction from the unit towards its pipe way
    u.lastRow = u.row === b.rows.length - 1 && !u.aux;
    const rowUnits = b.rows[u.row].main;
    u.rowEnd = u.aux ? 0 : (rowUnits[0] === u.id ? -1 : 0) + (rowUnits[rowUnits.length - 1] === u.id ? 1 : 0);
    if (!u.aux && rowUnits.length === 1) u.rowEnd = 2;      // alone: both ends are free
  }

  // ------------------------------------------------------------ extents
  const depthN = Math.max(...blocks.filter((b) => b.side === NORTH).map((b) => b.u1), 20);
  const depthS = Math.max(...blocks.filter((b) => b.side === SOUTH).map((b) => b.u1), 20);
  site.z0 = -depthN; site.z1 = depthS;
  const bounds = { x0: site.x0 - SITE_MARGIN, x1: site.x1 + SITE_MARGIN, z0: site.z0 - SITE_MARGIN, z1: site.z1 + SITE_MARGIN };
  // ---- truck loading rack: bays side by side, the tankers stand north-south under the loading arms
  let loading = null;
  const lb = blocks.find((b) => b.kind === 'loading');
  if (lb) {
    const n = Math.max(1, Math.floor((lb.ix1 - lb.ix0) / 7));
    const z = lb.side * (RACK_HALF + RACK_EDGE + 10);
    loading = { block: lb.id, side: lb.side, z, bays: [...Array(n).keys()].map((i) => ({ x: lb.ix0 + ((lb.ix1 - lb.ix0) * (i + 0.5)) / n, z })) };
  }
  const pads = blocks.map((b) => ({
    id: b.id, title: b.title, code: b.code, areas: b.areas, side: b.side, kind: b.kind,
    x0: b.x0, x1: b.x1, z0: Math.min(b.side * b.u0, b.side * b.u1), z1: Math.max(b.side * b.u0, b.side * b.u1),
    subracks: b.rows.filter((row) => row.uCorridor).map((row) => ({ z: b.side * row.uCorridor, x0: b.x0 - AISLE / 2 - 2.4, x1: b.x1 + AISLE / 2 + 2.4 })),
  }));
  // bounding rectangle of each process area (labels, camera focus)
  const areaRects = new Map();
  for (const a of model.areas) {
    let r = null;
    for (const id of a.units) {
      const u = units.get(id);
      if (!u) continue;
      const q = { x0: u.x - u.w / 2, x1: u.x + u.w / 2, z0: u.z - u.d / 2, z1: u.z + u.d / 2, h: u.h };
      r = r ? { x0: Math.min(r.x0, q.x0), x1: Math.max(r.x1, q.x1), z0: Math.min(r.z0, q.z0), z1: Math.max(r.z1, q.z1), h: Math.max(r.h, q.h) } : q;
    }
    if (r) areaRects.set(a.id, r);
  }
  return { units, blocks, pads, channels, aisles, site, bounds, areaRects, plan, bunds, loading };
}

/**
 * Plot-plan rules a plant engineer checks first (see plotplan.js), for the
 * equipment as it stands in one scenario.
 * @param {object} layout
 * @param {Map<string, {x, z, w, d}>} geo  unit id -> outline in this scenario (plant.geo())
 * @param {Array<{x, z}>} [trucks]  where road vehicles stand
 * @returns {Array<{type, units, distance, need, message}>} violations (should be empty)
 */
export function siteIssues(layout, geo, trucks = []) {
  const out = [];
  const plan = layout.plan ?? {};
  const gap = (a, b) => {
    const dx = Math.max(0, Math.abs(a.x - b.x) - (a.w + b.w) / 2), dz = Math.max(0, Math.abs(a.z - b.z) - (a.d + b.d) / 2);
    return Math.hypot(dx, dz);
  };
  for (const [A, B, need, what] of plan.separation ?? []) {
    for (const a of A) for (const b of B) {
      const ga = geo.get(a), gb = geo.get(b);
      if (!ga || !gb) continue;
      const d = gap(ga, gb);
      if (d < need) out.push({ type: 'separation', units: [a, b], distance: d, need, message: `${a} stands ${d.toFixed(1)} m from ${b}; ${what} needs ${need} m` });
    }
  }
  const tanks = (plan.bund ?? []).filter((id) => geo.has(id));
  for (let i = 0; i < tanks.length; i++) {
    for (let j = i + 1; j < tanks.length; j++) {
      const a = geo.get(tanks[i]), b = geo.get(tanks[j]);
      const need = 0.5 * Math.max(Math.min(a.w, a.d), Math.min(b.w, b.d)), d = gap(a, b);
      if (d < need - 0.05) out.push({ type: 'tank-spacing', units: [tanks[i], tanks[j]], distance: d, need, message: `tanks ${tanks[i]} and ${tanks[j]} are ${d.toFixed(1)} m apart; half the larger diameter is ${need.toFixed(1)} m` });
    }
  }
  for (const bund of layout.bunds ?? []) {
    const own = new Set(bund.units);
    const inside = (x, z, m = 0) => x > bund.x0 - m && x < bund.x1 + m && z > bund.z0 - m && z < bund.z1 + m;
    for (const id of own) {
      const g = geo.get(id);
      if (g && !(g.x - g.w / 2 > bund.x0 && g.x + g.w / 2 < bund.x1 && g.z - g.d / 2 > bund.z0 && g.z + g.d / 2 < bund.z1)) out.push({ type: 'bund', units: [id], message: `${id} is not inside its bund` });
    }
    for (const [id, g] of geo) if (!own.has(id) && inside(g.x, g.z)) out.push({ type: 'bund', units: [id], message: `${id} stands inside the tank bund` });
    if (bund.largest) {
      const holds = bundCapacity(bund, geo), need = bund.share * bund.largest.volume;
      if (holds < need) out.push({ type: 'bund', units: bund.units, distance: holds, need, message: `the tank bund holds ${holds.toFixed(0)} m3; ${Math.round(bund.share * 100)} % of its largest tank (${bund.largest.id}, ${bund.largest.volume.toFixed(0)} m3) is ${need.toFixed(0)} m3` });
    }
    for (const t of trucks) if (inside(t.x, t.z, 3)) out.push({ type: 'bund', units: bund.units, message: 'a road vehicle is parked at the tank bund' });
  }
  if ((plan.bund ?? []).some((id) => geo.has(id)) && !(layout.bunds ?? []).length) out.push({ type: 'bund', units: plan.bund, message: 'the product tanks have no bund' });
  if (!layout.pads.some((p) => p.kind === 'control')) out.push({ type: 'site', units: [], message: 'the plot plan has no control building' });
  if (!layout.loading) out.push({ type: 'site', units: [], message: 'the plot plan has no truck loading rack' });
  return out;
}

/** Pairs of units whose slots overlap in plan (should be empty). */
export function findOverlaps(layout, tolerance = 0.05) {
  const list = [...layout.units.values()];
  const out = [];
  for (let i = 0; i < list.length; i++) {
    for (let j = i + 1; j < list.length; j++) {
      const a = list[i], b = list[j];
      const ox = Math.min(a.x + a.w / 2, b.x + b.w / 2) - Math.max(a.x - a.w / 2, b.x - b.w / 2);
      const oz = Math.min(a.z + a.d / 2, b.z + b.d / 2) - Math.max(a.z - a.d / 2, b.z - b.d / 2);
      if (ox > tolerance && oz > tolerance) out.push([a.id, b.id]);
    }
  }
  return out;
}
