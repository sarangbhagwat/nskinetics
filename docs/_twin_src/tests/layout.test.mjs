// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Plot-plan rules that can be checked without a browser: the plan is computed
// from the plant data and the committed outline table (the scene adds a small
// allowance to every outline, which only makes the bund larger).
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { computeLayout, siteIssues } from '../src/scene/layout.js';
import { PLOT_PLAN } from '../src/scene/plotplan.js';
import { TABLE } from '../tools/gen_envelopes.mjs';

const raw = JSON.parse(await readFile(new URL('../data/plant_data.json', import.meta.url), 'utf8'));
const table = JSON.parse(await readFile(TABLE, 'utf8'));

/** Largest outline of every unit over all its designs: Map id -> {w, d, h}. */
function outlines() {
  const sizes = new Map();
  for (const [key, [w, d, h]] of Object.entries(table.entries)) {
    const [id, kind] = key.split('|');
    if (kind === 'extra') continue;
    const s = sizes.get(id) ?? { w: 0, d: 0, h: 0 };
    sizes.set(id, { w: Math.max(s.w, w), d: Math.max(s.d, d), h: Math.max(s.h, h) });
  }
  return sizes;
}

test('the tank bund holds 110 % of its largest tank of any scenario', () => {
  const layout = computeLayout(raw, outlines());
  assert.equal(layout.bunds.length, 1, 'one bund');
  const bund = layout.bunds[0];
  assert.deepEqual([...bund.units].sort(), [...PLOT_PLAN.bund].sort(), 'every product tank is in it');

  // the largest tank, straight from the data
  let largest = 0;
  for (const scenario of Object.values(raw.scenarios)) {
    for (const id of bund.units) {
      const u = scenario.units[id];
      if (u && u.active !== false) largest = Math.max(largest, u.design?.['Total volume']?.[0] ?? 0);
    }
  }
  assert.ok(largest > 1000, `the data gives the tank volumes (largest ${largest} m3)`);

  // net capacity: plan inside the wall, less the ground the tanks stand on, times the wall height
  const plan = (bund.x1 - bund.x0 - bund.t) * (bund.z1 - bund.z0 - bund.t);
  const ground = bund.units.reduce((sum, id) => sum + layout.units.get(id).w * layout.units.get(id).d, 0);
  const net = (plan - ground) * bund.h;
  assert.ok(net >= 1.1 * largest, `the bund holds ${net.toFixed(0)} m3, 110 % of the largest tank is ${(1.1 * largest).toFixed(0)} m3`);
  assert.ok(net <= 1.25 * largest, `the bund is not oversized (${net.toFixed(0)} m3 for a tank of ${largest.toFixed(0)} m3)`);
  assert.ok(bund.h <= 1.8, `the wall is no higher than 1.8 m (${bund.h} m)`);

  // the tanks stand inside the wall, the wall on the pad of its block, the pad on the site
  for (const id of bund.units) {
    const u = layout.units.get(id);
    assert.ok(u.x - u.w / 2 > bund.x0 && u.x + u.w / 2 < bund.x1 && u.z - u.d / 2 > bund.z0 && u.z + u.d / 2 < bund.z1, `${id} stands inside the bund`);
  }
  const pad = layout.pads.find((p) => p.id === layout.units.get(bund.units[0]).block);
  assert.ok(pad.x0 <= bund.x0 && pad.x1 >= bund.x1 && pad.z0 <= bund.z0 && pad.z1 >= bund.z1, 'the bund stands on its pad');
  assert.ok(pad.z0 >= layout.site.z0 && pad.z1 <= layout.site.z1, 'the pad is on the site');
  // nothing else stands in it
  for (const u of layout.units.values()) {
    if (bund.units.includes(u.id)) continue;
    assert.ok(!(u.x > bund.x0 && u.x < bund.x1 && u.z > bund.z0 && u.z < bund.z1), `${u.id} does not stand in the bund`);
  }
});

test('the plot-plan rules hold for the largest outlines', () => {
  const layout = computeLayout(raw, outlines());
  const issues = siteIssues(layout, layout.units);
  assert.deepEqual(issues.map((i) => i.message), []);
});

test('a bund that is too small is reported', () => {
  const layout = computeLayout(raw, outlines());
  const small = { ...layout, bunds: layout.bunds.map((b) => ({ ...b, h: b.h / 2 })) };
  const issues = siteIssues(small, layout.units).filter((i) => i.type === 'bund');
  assert.equal(issues.length, 1);
  assert.match(issues[0].message, /110 % of its largest tank/);
});
