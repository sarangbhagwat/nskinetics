// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Entry point of the digital twin. Wires the shared context to the 3D scene,
// the UI shell and the labs. See docs/_twin_src/README.md for the contracts.
import ctx from './core/app.js';
import { createScene } from './scene/index.js';
import { createUI } from './ui/index.js';
import { registerLearningWorkspaces } from './ui/learn.js';
import { registerFermentationLab } from './lab/index.js';
import { registerDistillationLab } from './lab/distillation.js';

async function boot() {
  const root = document.getElementById('app');
  const boot = document.getElementById('twin-boot');
  try {
    const ui = createUI(root, ctx);                 // builds the shell, returns {viewport, registerWorkspace, ...}
    ctx.ui = ui;
    // The 3D view needs WebGL. Everything else (labs, exercises, economics,
    // streams, glossary) does not, so a failed scene is not a failed app.
    let scene = null;
    try {
      scene = await createScene(ui.viewport, ctx);
    } catch (err) {
      console.error(err);
      ui.attachScene(null, { reason: err?.message ?? String(err), webgl: err?.code === 'NO_WEBGL' });
    }
    ctx.scene = scene;
    if (scene) ui.attachScene(scene);
    registerLearningWorkspaces(ctx);
    registerFermentationLab(ctx);
    registerDistillationLab(ctx);
    ui.ready();
    boot?.remove();
  } catch (err) {
    console.error(err);
    if (boot) {
      boot.textContent = `The digital twin could not start: ${err.message}.`;
    }
  }
}

if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', boot);
else boot();
