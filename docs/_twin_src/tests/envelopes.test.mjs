// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// The committed outline table of the equipment (src/scene/generated/envelopes.json)
// must be the one the present plant data and equipment library produce. If this
// fails: run `node tools/gen_envelopes.mjs` (or `npm run build`) and commit the file.
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { isCurrent, inputHash, TABLE } from '../tools/gen_envelopes.mjs';

test('the generated outline table is current', async () => {
  assert.ok(await isCurrent(), `${TABLE} is missing or stale (hash of the inputs is ${await inputHash()}): run "node tools/gen_envelopes.mjs" and commit it`);
});

test('the outline table covers every unit in every scenario', async () => {
  const table = JSON.parse(await readFile(TABLE, 'utf8'));
  const raw = JSON.parse(await readFile(new URL('../data/plant_data.json', import.meta.url), 'utf8'));
  const withOutline = new Set(Object.keys(table.entries).map((k) => k.split('|')[0]));
  const missing = raw.units.map((u) => u.id).filter((id) => !withOutline.has(id));
  assert.deepEqual(missing, [], 'units without an outline in the table');
  for (const [key, v] of Object.entries(table.entries)) {
    assert.ok(Array.isArray(v) && v.length === 3 && v.every((x) => Number.isFinite(x) && x >= 0), `bad outline for ${key}`);
  }
});
