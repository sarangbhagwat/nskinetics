// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Strict timing of the kinetics module: runs tests/kinetics.test.mjs with the strict wall-clock
// budgets (one V406 call under 100 ms, the interactive 500-point batch under 30 ms, ...).
// `npm test` uses ten times these budgets so that it passes on a loaded machine; run this on a
// quiet one:  node tests/kinetics_bench.mjs
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';

const file = fileURLToPath(new URL('./kinetics.test.mjs', import.meta.url));
const out = spawnSync(process.execPath, ['--test', '--test-reporter=spec', file], {
  stdio: 'inherit', env: { ...process.env, NSK_BENCH: '1' },
});
process.exit(out.status ?? 1);
