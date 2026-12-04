// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// The committed page (docs/source/_static/digital_twin.html) must be the build
// of the committed source. If this fails: run `npm run build` and commit the
// page. The build needs esbuild (npm install); without it the test is skipped.
import test from 'node:test';
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { execFile } from 'node:child_process';
import { promisify } from 'node:util';
import { mkdtemp, readFile, rm } from 'node:fs/promises';
import { existsSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';

const here = fileURLToPath(new URL('..', import.meta.url));
const committed = fileURLToPath(new URL('../../source/_static/digital_twin.html', import.meta.url));
const hasEsbuild = existsSync(join(here, 'node_modules', 'esbuild'));
const sha = (buf) => createHash('sha256').update(buf).digest('hex');

test('the committed page is the build of the source', { skip: hasEsbuild ? false : 'esbuild is not installed (npm install)' }, async () => {
  const dir = await mkdtemp(join(tmpdir(), 'twin-build-'));
  try {
    const out = join(dir, 'twin.html');
    // --no-generate: the outline table has its own test (envelopes.test.mjs).
    await promisify(execFile)(process.execPath, ['build.mjs', '--no-generate', '--out', out], { cwd: here });
    const [fresh, page] = await Promise.all([readFile(out), readFile(committed)]);
    assert.equal(sha(page), sha(fresh),
      'docs/source/_static/digital_twin.html differs from a fresh build: run "npm run build" and commit the page');
  } finally {
    await rm(dir, { recursive: true, force: true });
  }
});

test('the page is self-contained and keeps the licence notices', async () => {
  const html = await readFile(committed, 'utf8');
  // assert.ok on booleans: a failed assert.match would print the 3 MB page.
  assert.ok(!/<script[^>]+\bsrc=/i.test(html), 'no external script');
  assert.ok(!/<link[^>]+rel=["']?stylesheet/i.test(html), 'no external stylesheet');
  assert.ok(!/__TWIN_(CSS|JS)__/.test(html), 'placeholders are filled');
  assert.ok(html.includes('Three.js Authors'), 'three.js copyright notice is kept');
});
