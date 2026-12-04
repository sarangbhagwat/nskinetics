// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Distillation lab (README section 8). Placeholder while the lab is built.

export function registerDistillationLab(ctx) {
  ctx?.ui?.registerWorkspace?.({
    id: 'distillation-lab',
    title: 'Distillation lab',
    short: 'Distil',
    order: 40,
    wide: true,
    mount(el) {
      el.textContent = 'The distillation lab is loading.';
    },
  });
}
