// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Timing of the kinetics module: runs tests/kinetics.test.mjs with its wall-clock budgets switched
// on (one V406 call under 100 ms, the interactive 500-point batch under 30 ms, ...). `npm test`
// asserts no wall-clock time (it must pass on a loaded machine) and bounds the integrator's work
// instead; run this on a quiet machine:  npm run bench   (node tests/kinetics_bench.mjs)
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';

const file = fileURLToPath(new URL('./kinetics.test.mjs', import.meta.url));
const out = spawnSync(process.execPath, ['--test', '--test-reporter=spec', file], {
  stdio: 'inherit', env: { ...process.env, NSK_BENCH: '1' },
});
process.exit(out.status ?? 1);
