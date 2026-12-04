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
    const scene = await createScene(ui.viewport, ctx);
    ctx.scene = scene;
    ui.attachScene(scene);
    registerLearningWorkspaces(ctx);
    registerFermentationLab(ctx);
    registerDistillationLab(ctx);
    ui.ready();
    boot?.remove();
  } catch (err) {
    console.error(err);
    if (boot) {
      boot.textContent = `The digital twin could not start: ${err.message}. `
        + 'It needs a browser with WebGL enabled.';
    }
  }
}

if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', boot);
else boot();
