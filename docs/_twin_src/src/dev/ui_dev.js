// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Dev harness of the UI shell (src/ui). Uses the real sibling modules when
// they exist at build time (scene, learning UI, labs) and stubs otherwise:
//
//   node build.mjs --entry src/dev/ui_dev.js --out /tmp/ui.html
//
// URL hash (joined by "&"):
//   #ws=economics          open a workspace          #sel=unit:D201  (unit|stream|area:id)
//   #scenario=B #compare=A #overlay=temperature #theme=dark
//   #nowelcome             skip the first-run dialog  #welcome  force it
//   #side=0 #insp=0        start with a panel closed   #stubscene  never use the real scene
//   #fakesens              DEV ONLY: synthetic tea.sensitivity to exercise the panel
//   #dialog=compare|help   open a dialog
// Automation: window.__twinUI (ui API), window.__twinCtx, window.__stubScene.
import ctx from '../core/app.js';
import { createUI } from '../ui/index.js';
import { createStubScene } from './ui_stub_scene.js';

const hash = new URLSearchParams(location.hash.replace(/^#/, ''));
const flag = (k) => hash.has(k);

// glob imports: bundled when the file exists, rejected at run time otherwise
const tryImport = (fn) => Promise.resolve().then(fn).catch((e) => { console.info('[ui_dev] optional module missing:', e?.message ?? e); return null; });
const sceneName = 'index';
const learnName = '';
const labName = 'index';
const distName = 'distillation';

async function boot() {
  const root = document.getElementById('app');
  const bootEl = document.getElementById('twin-boot');
  if (flag('nowelcome')) { try { localStorage.setItem('tw.welcome.dismissed', 'true'); } catch { /* ignore */ } }
  if (flag('welcome')) { try { localStorage.removeItem('tw.welcome.dismissed'); } catch { /* ignore */ } }
  if (flag('fakesens')) addSyntheticSensitivity(ctx.data.raw);
  const st = {};
  if (hash.get('scenario') && ctx.data.scenarioIds.includes(hash.get('scenario'))) st.scenario = hash.get('scenario');
  if (hash.get('compare')) st.compareScenario = hash.get('compare');
  if (hash.get('overlay')) st.overlay = hash.get('overlay');
  if (hash.get('theme')) { try { localStorage.setItem('tw.theme', JSON.stringify(hash.get('theme'))); } catch { /* ignore */ } }
  if (hash.get('ws')) st.workspace = hash.get('ws');
  ctx.setState(st);

  const ui = createUI(root, ctx);
  ctx.ui = ui;
  window.__twinUI = ui;
  window.__twinCtx = ctx;

  const modules = { scene: false, learn: false, lab: false, distillation: false };
  let scene = null;
  if (!flag('stubscene')) {
    const m = await tryImport(() => import(`../scene/${sceneName}.js`));
    if (m?.createScene) {
      try { scene = await m.createScene(ui.viewport, ctx); modules.scene = true; } catch (e) { console.error('[ui_dev] real scene failed, using stub', e); }
    }
  }
  if (!scene) scene = createStubScene(ui.viewport, ctx);
  ctx.scene = scene;
  window.__stubScene = modules.scene ? null : scene;
  ui.attachScene(scene);

  const learn = await tryImport(() => import(`../ui/learn${learnName}.js`));
  if (learn?.registerLearningWorkspaces) { try { learn.registerLearningWorkspaces(ctx); modules.learn = true; } catch (e) { console.error(e); } }
  const lab = await tryImport(() => import(`../lab/${labName}.js`));
  if (lab?.registerFermentationLab) { try { lab.registerFermentationLab(ctx); modules.lab = true; } catch (e) { console.error(e); } }
  const dist = await tryImport(() => import(`../lab/${distName}.js`));
  if (dist?.registerDistillationLab) { try { dist.registerDistillationLab(ctx); modules.distillation = true; } catch (e) { console.error(e); } }
  window.__twinModules = modules;
  console.info('[ui_dev] real sibling modules:', JSON.stringify(modules));

  ui.ready();
  bootEl?.remove();
  if (hash.get('ws')) ui.openWorkspace(hash.get('ws'));
  if (flag('side') && hash.get('side') === '0') ui.setPanel('side', false);
  if (flag('insp') && hash.get('insp') === '0') ui.setPanel('insp', false);
  const sel = hash.get('sel');
  if (sel) { const [type, ...id] = sel.split(':'); ui.select({ type, id: id.join(':') }, { focus: true }); }
  if (hash.get('dialog') === 'compare') ui.openCompare();
  if (hash.get('dialog') === 'help') ui.openHelp();
}

// DEV ONLY: a made-up, clearly synthetic sensitivity so the panel can be seen.
function addSyntheticSensitivity(raw) {
  for (const sc of Object.values(raw.scenarios)) {
    const t = sc.tea;
    if (t.sensitivity?.length || !Number.isFinite(t.MPSP?.ethanol)) continue;
    const base = t.MPSP.ethanol;
    const mk = (parameter, label, units, b, slopes) => {
      const values = [0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.3].map((f) => b * f);
      return { parameter, label: `${label} (DEV synthetic)`, units, baseline: b, values,
        MPSP_ethanol: values.map((v) => base * (1 + slopes[0] * (v / b - 1))),
        IRR: values.map((v) => t.IRR * (1 - slopes[1] * (v / b - 1))) };
    };
    t.sensitivity = [
      mk('corn_price', 'Corn price', '$/kg', t.prices?.corn ?? 0.17, [0.9, 1.6]),
      mk('TCI', 'Capital cost', 'M$', t.TCI / 1e6, [0.25, 0.6]),
      mk('DDGS_price', 'DDGS price', '$/kg', t.prices?.DDGS ?? 0.14, [-0.3, -0.5]),
      mk('electricity_price', 'Electricity price', '$/kWh', t.prices?.electricity ?? 0.09, [0.02, 0.05]),
    ];
  }
}

if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', boot);
else boot();
