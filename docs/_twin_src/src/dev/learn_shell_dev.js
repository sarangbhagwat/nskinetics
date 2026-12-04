// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Development entry: the learning UI inside the real shell (and the real 3D
// scene when WebGL is available), without the labs. Used to check how the
// learn card, the three learning workspaces and the tour bar sit in the shell.
//
//   node build.mjs --entry src/dev/learn_shell_dev.js --out <scratch>/learn_shell.html
//
// Like src/main.js, a scene that cannot start (no WebGL) leaves `ctx.scene`
// null and the shell shows its "3D view unavailable" panel.
// Query parameters: ?noscene does the same without trying to create the scene.
import ctx from '../core/app.js';
import { createUI } from '../ui/index.js';
import { registerLearningWorkspaces } from '../ui/learn.js';

async function boot() {
  const root = document.getElementById('app');
  const bootEl = document.getElementById('twin-boot');
  const ui = createUI(root, ctx);
  ctx.ui = ui;
  let scene = null;
  try {
    if (new URLSearchParams(location.search).has('noscene')) throw new Error('the 3D view was switched off with ?noscene');
    const { createScene } = await import('../scene/index.js');
    scene = await createScene(ui.viewport, ctx);
  } catch (err) {
    console.info('[learn_shell_dev] running without the 3D scene:', err.message);
    ui.attachScene(null, { reason: err?.message ?? String(err) });
  }
  ctx.scene = scene;
  if (scene) ui.attachScene(scene);
  const learn = registerLearningWorkspaces(ctx);
  ui.ready();
  bootEl?.remove();
  const events = [];
  for (const name of ['camera:focus', 'scene:highlight', 'ui:layout', 'learn:tour-stop', 'learn:tour-end', 'learn:progress']) {
    ctx.bus.on(name, (payload) => { events.push({ name, payload }); if (events.length > 200) events.shift(); });
  }
  window.__learnDev = { ctx, learn, events };
}

if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', boot);
else boot();
