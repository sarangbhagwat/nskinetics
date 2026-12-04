# Isobutanol plant digital twin — source

Source of the interactive **3D digital twin** of the isobutanol biorefinery
(`nskinetics.biorefineries.isobutanol`), an educational tool for chemical
engineering courses. The built page is one self-contained HTML file,
`docs/source/_static/digital_twin.html`, embedded in the documentation
(`docs/source/case_studies/isobutanol/digital_twin.rst`). It also runs from
`file://` (double-click) and as a published Artifact: it makes no network
request at run time.

Nothing here is imported by the `nskinetics` package; these are authoring
tools, like `docs/_demo_src`.

## Layout

| Path | Role |
| --- | --- |
| `export_plant_data.py` | Runs the real BioSTEAM flowsheet and writes `data/plant_data.json` (needs the `isobutanol` extra). |
| `data/plant_data.json` | Everything the twin shows: topology, per-scenario stream and unit results, fermentation trajectories, TEA, phase-equilibrium curves. Committed, so the twin rebuilds without the simulation stack. |
| `data/kinetics_reference.json`, `data/kinetics_range_audit.json`, `data/fermentation_reference.json` | Test fixtures: RoadRunner output for reference cases, for every end of every lab input range, and for the ten plant scenarios. They hold sampled rows plus column ranges; `tests/reference_io.mjs` reads them. Not bundled into the page. |
| `tools/gen_envelopes.mjs` | Writes `src/scene/generated/envelopes.json`, the outline of every unit in every scenario (run by the build). |
| `tests/e2e/` | Browser checks, run by hand with Playwright: `scene_check.mjs` (3D scene), `app_check.mjs` (whole page, all workspaces and scenarios, deep links, no WebGL), `lab_check.mjs` (fermentation lab with and without WebGL, including the not-well-defined batch time and Present mode). |
| `src/core/app.js` | Shared context: event bus, state, data access. |
| `src/kinetics/` | JavaScript port of the *S. cerevisiae* fed-batch model and of the `V406` feeding and aeration logic. Pure functions, no DOM. |
| `src/equipment/` | Procedural 3D equipment library (one builder per equipment kind). |
| `src/scene/` | three.js scene: plot plan, piping, flow animation, picking, overlays, camera. |
| `src/ui/` | Application shell, inspector, overlays legend, scenario comparison, economics, stream tables, tours and exercises players. |
| `src/content/` | Educational content as data: unit explanations, guided tours, exercises, glossary. |
| `src/lab/` | Fermentation lab (live kinetics) and distillation lab (McCabe–Thiele). |
| `src/dev/` | Stand-alone harness entries used while developing one module. |
| `tests/` | `node --test` suites (kinetics port against RoadRunner, data integrity, content integrity). |
| `build.mjs`, `template.html` | Bundle everything into one HTML file with esbuild. |

## Build and test

```bash
cd docs/_twin_src
npm install            # three + esbuild (dev only; node_modules is gitignored)
npm test               # node --test tests/*.test.mjs
npm run bench          # strict kinetics timing budgets (opt-in)
npm run build          # -> ../source/_static/digital_twin.html
node tests/e2e/scene_check.mjs ../source/_static/digital_twin.html   # needs Playwright
node tests/e2e/app_check.mjs                                         # needs Playwright
```

`npm test` asserts no wall-clock time (it bounds the integrator's work
instead), so it passes on a loaded machine; `npm run bench` asserts the timing
budgets. `tests/build.test.mjs` fails when the committed page is not the build
of the source: rebuild and commit the page with every source change. The
kinetics fixtures are regenerated with `tests/make_kinetics_reference.py`
(reference cases) and `tests/make_range_audit_cases.mjs` followed by
`tests/make_kinetics_reference.py --audit` (range audit); set
`NSK_REFERENCE_DIR` to validate freshly generated files before they replace
the stored ones. A negative-control test shows the fixtures still reject a
0.1 % change in a rate constant.

Regenerate the data (a few minutes per scenario; one simulating process at a
time, see `docs/source/case_studies/isobutanol/running_analyses.rst`):

```bash
pip install -e ".[isobutanol]" simplesbml
python docs/_twin_src/export_plant_data.py
```

The kinetic model imports `simplesbml`, which the `isobutanol` extra does not
list. The export was made with `biosteam` 2.54.0 and `thermosteam` 0.54.2
(`biosteam` 2.54.0 does not import with `thermosteam` 0.55); `meta.versions`
in the data file records the versions used.

## Conventions

- **Units of length:** 1 scene unit = 1 m. Scene axes: +X east, +Y up, +Z south.
- **Truth comes from the simulation.** Every number shown is read from
  `plant_data.json` or computed live by the JavaScript kinetics from the same
  parameters. Text never hard-codes a simulated number; it interpolates it
  from the data.
- **No network at run time**, no CDN, no web fonts. System font stacks only.
- **No `alert`/`confirm`/`prompt`, no forced downloads** (they fail inside an
  Artifact frame). Offer *Copy* for exports; a download link may be offered in
  addition, wrapped in `try/catch`.
- `localStorage` only for conveniences (theme, exercise progress), always in
  `try/catch`; the page must work without it.
- Both a light and a dark theme, switchable (`state.theme`), default `auto`.
- Respect `prefers-reduced-motion` (`state.reducedMotion`): no camera
  fly-throughs or looping animation; cut instead of tween.
- Keyboard reachable: every control is a real `<button>`/`<input>` with a
  visible focus state; `Esc` closes overlays.
- Plain ES modules, no framework, no TypeScript. Dependencies: `three` only.

---

# Contracts

The modules are developed independently. They meet only at the interfaces
below; change an interface only together with this section.

## 1. Data: `data/plant_data.json`

Written by `export_plant_data.py`. All quantities are SI-based engineering
units as named; `null` where a value does not exist. Non-finite numbers are
never written (`NaN` becomes `null`).

```jsonc
{
  "meta": {
    "generated": "2026-12-04",
    "versions": {"nskinetics": "...", "biosteam": "...", "thermosteam": "...", "biorefineries": "...", "hensmith": "..."},
    "operating_hours": 7920,
    "cepci": 797.9, "price_year": 2023,
    "notes": ["..."]                       // caveats worth showing in an About dialog
  },
  "defaultScenario": "A",

  "chemicals": [                           // every chemical that appears in any stream
    {"id": "Ethanol", "name": "Ethanol", "formula": "C2H6O", "MW": 46.07,
     "group": "product"}                   // group: water | sugar | product | solid | gas | nutrient | other
  ],

  "areas": [                               // process areas = BioSTEAM unit groups, in process order
    {"id": "fermentation", "name": "Fermentation", "code": "400",
     "description": "one sentence", "units": ["V406", "K330", "..."]}
  ],

  "units": [                               // static topology (scenario independent)
    {"id": "V406",                         // unique key (duplicate BioSTEAM IDs are disambiguated, e.g. "MX6" / "MX6_2")
     "label": "V406",                      // the BioSTEAM ID as shown to users
     "cls": "FermentationSaccharomycesEthanolIsobutanol",   // Python class name
     "line": "Fermentation",               // BioSTEAM `line`
     "name": "Fed-batch fermentors",       // short human name
     "area": "fermentation",
     "kind": "fermentor",                  // equipment kind, see section 3
     "ins": ["glucose_initial_feed", "s35", "glucose_spike_feed", "s84"],   // stream ids, null for an empty port
     "outs": ["fermentation_vent", "fermentation_effluent"],
     "facility": false}                    // true for utilities/facilities without process piping
  ],

  "streams": [                             // static
    {"id": "fermentation_effluent", "source": "V406", "sink": "P406",   // unit ids or null
     "role": "internal"}                   // feed | product | waste | internal | utility
  ],

  "scenarios": {
    "A": {
      "id": "A", "label": "A · wild-type ethanol, fed-batch", "description": "...",
      "feeding": {"threshold_conc": 0, "target_conc": 0, "max_n_spikes": 0, "tau_max": 0, "...": 0},
      "kinetics": {                        // everything the JS kinetics needs to reproduce V406
        "parameters": {"k1": 0.0},         // every Antimony parameter value used
        "initial": {"s_glu": 0.0},         // initial species amounts/concentrations
        "aeration": {"...": 0},            // two-stage aeration settings
        "notes": "..."
      },
      "streams": {
        "fermentation_effluent": {
          "F_mass": 0.0,                   // kg/h
          "F_mol": 0.0,                    // kmol/h
          "F_vol": 0.0,                    // m3/h
          "T": 305.15, "P": 101325.0,      // K, Pa
          "phase": "l",                    // l | g | s | mixed
          "H": 0.0,                        // kJ/h (thermosteam reference state)
          "price": 0.0,                    // $/kg, 0 if none
          "cost": 0.0,                     // $/h (+ = purchase cost of a feed, revenue of a product)
          "comp": {"Water": 0.0}           // kg/h by chemical; flows below 1e-6 kg/h omitted
        }
      },
      "units": {
        "V406": {
          "active": true,                  // false: placeholder/bypassed in this scenario (zero flow, zero cost)
          "design": {"Reactor volume": [3671.9, "m3"]},
          "purchase_costs": {"Reactors": 0.0},     // $ by item
          "purchase_cost": 0.0, "installed_cost": 0.0,   // $
          "utility_cost": 0.0,             // $/h
          "power": 0.0,                    // kW, + consumed, - produced
          "heat_utilities": [{"agent": "cooling_water", "duty": -1.0e6, "flow": 0.0, "cost": 0.0}],  // kJ/h, kmol/h, $/h
          "duty": 0.0,                     // net kJ/h (+ heating, - cooling)
          "extra": {}                      // class-specific results: tau, N, titers, reflux ratio, stage count, ...
        }
      },
      "fermentation": {                    // V406 trajectory of this scenario (kinetic model output)
        "t": [0.0],                        // h
        "series": {"glucose": [0.0]},      // g/L of water unless the key says otherwise; see "seriesMeta"
        "seriesMeta": {"glucose": {"label": "Glucose", "units": "g/L"}},
        "events": {"spikes": [9.1], "aeration_end": 12.1, "tau": 61.6},
        "results": {"ethanol_titer": 0.0, "ethanol_yield": 0.0, "ethanol_productivity": 0.0,
                    "isobutanol_titer": 0.0, "isobutanol_yield": 0.0, "isobutanol_productivity": 0.0,
                    "n_spikes": 7, "tau": 61.6}
      },
      "tea": {
        "IRR": 0.0, "MPSP": {"ethanol": 0.0, "isobutanol": null}, "MESP_per_GGE": 0.0,
        "TCI": 0.0, "installed_equipment_cost": 0.0, "AOC": 0.0, "FOC": 0.0, "VOC": 0.0,
        "material_cost": 0.0, "utility_cost": 0.0, "sales": 0.0, "NPV": 0.0,   // $ or $/y
        "production": {"ethanol": 0.0, "isobutanol": 0.0, "DDGS": 0.0, "crude_oil": 0.0},  // kg/h
        "prices": {"ethanol": 0.835, "isobutanol": 1.5, "corn": 0.0, "...": 0.0},          // $/kg
        "by_area": [{"area": "fermentation", "installed_cost": 0.0, "heating_duty": 0.0,
                     "cooling_duty": 0.0, "power": 0.0, "material_cost": 0.0}],
        "cost_breakdown": [{"item": "Corn", "kind": "material", "cost_per_year": 0.0}],
        "sensitivity": [                   // one-at-a-time TEA re-solves (no re-simulation)
          {"parameter": "corn_price", "label": "Corn price", "units": "$/kg", "baseline": 0.0,
           "values": [0.0], "MPSP_ethanol": [0.0], "IRR": [0.0]}
        ]
      }
    }
  },

  "thermo": {                              // phase equilibrium from thermosteam, for the distillation lab
    "ethanol_water": {"P": 101325, "x": [0.0], "y": [0.0], "T": [0.0]},     // mole fraction of the first-named species
    "isobutanol_water": {"P": 101325, "x": [0.0], "y": [0.0], "T": [0.0],
                         "lle": {"x_aqueous": 0.0, "x_organic": 0.0, "T": 0.0, "y_azeotrope": 0.0}}
  },

  "feeding_surface": null                  // optional precomputed plant response to the feeding strategy (see exporter)
}
```

The exporter documents every additional key it writes in its module docstring.
Keys not listed here are allowed; listed keys must be present.

## 2. Shared context: `src/core/app.js`

```js
import ctx, { bus, state, setState, data, resolvedTheme } from '../core/app.js';
```

- `state` keys: `scenario`, `compareScenario`, `selection`, `hover`,
  `overlay`, `flowAnimation`, `labels`, `theme`, `workspace`, `cutaway`,
  `reducedMotion`. Change them only with `setState({...})`.
- Events: `state:<key>` → `{value, previous}`; `state` → `{changed: [keys]}`.
- `selection` / `hover`: `{type: 'unit' | 'stream' | 'area', id}` or `null`.
- `overlay` values: `none`, `temperature`, `pressure`, `mass_flow`, `phase`,
  `ethanol`, `isobutanol`, `water`, `glucose`, `installed_cost`, `heat_duty`,
  `power`.
- Other bus events (payloads are plain objects):
  - `camera:focus` `{type: 'unit'|'stream'|'area'|'pose'|'home', id?, pose?, duration?, closeUp?, isolate?}` — ask the scene to move the camera. `closeUp` asks for an oblique close view of one unit with a clear line of sight; `isolate` de-emphasises its surroundings until the next focus without it.
  - `scene:highlight` `{units: [ids], streams: [ids]}` — emphasise a set (tours, exercises); empty arrays clear it.
  - `fermentor:frame` `{t, tau, volumeFraction, glucose, ethanol, isobutanol, cells, aerated, spike, progress?, glucoseFraction?, ethanolFraction?, isobutanolFraction?, cellsFraction?, label?}` — emitted by the fermentation lab while a batch plays; the scene animates `V406` from it. `null` payload ends playback.
  - `ui:toast` `{message, kind?}`.
- `data.unit(id)`, `data.stream(id)`, `data.area(id)`, `data.scenario(id?)`,
  `data.unitState(unitId, scenarioId?)`, `data.streamState(streamId, scenarioId?)`,
  plus `data.units`, `data.streams`, `data.areas`, `data.chemicals`,
  `data.scenarioIds`, `data.meta`, `data.raw`.
- `ctx.ui` and `ctx.scene` are attached by `main.js` after creation.

## 3. Equipment library: `src/equipment/index.js`

```js
export const KINDS;                       // array of every kind string
export function buildEquipment(unit, unitState, options) // -> THREE.Group
```

- `unit` is a record of `data.units`, `unitState` a record of
  `data.unitState(...)` (may be `undefined`/inactive: build a sensible default
  size). `options`: `{theme: 'light'|'dark', detail: 'high'|'low'}`.
- The group is built around its own origin: footprint centred on X/Z, base at
  Y = 0, in metres, sized from the design results where they exist (column
  diameter and height, vessel volume, number of parallel reactors, heat
  transfer area, …) and from flow otherwise, with a floor so small equipment
  stays visible (pumps are drawn larger than life).
- `group.userData` carries:
  - `unitId`, `kind`
  - `footprint: {w, d}` and `height` (m)
  - `ports: {ins: [{position: Vector3, direction: Vector3}], outs: [...]}` in
    group-local coordinates, one per entry of `unit.ins` / `unit.outs`, in
    order; `direction` is the outward unit vector a pipe leaves along.
  - `labelAnchor: Vector3` (where a floating label sits)
  - `setCutaway(on)` — reveal internals (trays, impeller, tube bundle, packing, …) where the kind has any.
  - `update(dt, t, flowing)` — optional per-frame animation (agitator, rotating drum, fan); must be cheap.
  - `setFermentorFrame(frame)` — only on `fermentor`: liquid level, broth colour, bubbles, spike pulse.
- Every mesh is pickable through its ancestor group; materials are created
  through `src/equipment/materials.js` so the scene can recolour for overlays
  (`mesh.userData.baseColor` is kept) and for themes.
- Kinds (map from `unit.kind`): `grain_handling`, `silo`, `hammer_mill`,
  `conveyor`, `hopper`, `tank`, `mix_tank`, `storage_tank`, `jet_cooker`,
  `pump`, `compressor`, `valve`, `heat_exchanger`, `evaporator`, `fermentor`,
  `scrubber`, `distillation_column`, `molecular_sieve`, `decanter`,
  `centrifuge`, `drum_dryer`, `thermal_oxidizer`, `mixer`, `splitter`,
  `anaerobic_reactor`, `membrane_bioreactor`, `filter`, `belt_thickener`,
  `reverse_osmosis`, `boiler_turbogenerator`, `cooling_tower`, `chiller`,
  `heat_exchanger_network`, `process_water_center`, `cip_package`,
  `air_package`, `fire_water_tank`, `biogas_upgrading`, `generic`.

## 4. Scene: `src/scene/index.js`

```js
export async function createScene(container, ctx) // -> scene API
```

The scene owns the renderer, camera, controls, plot plan, piping, labels and
picking. It reacts to `state:*` and bus events by itself, and writes
`selection`/`hover` through `setState`. API returned:

```js
{
  focus({type, id}, {duration}),      // fly to a unit, stream or area
  home({duration}),
  getPose(), setPose(pose, {duration}),   // pose = {position: [x,y,z], target: [x,y,z]}
  unitPosition(id),                    // world Vector3 of a unit's label anchor, or null
  screenToUnit(x, y),                  // id under a client coordinate, or null
  resize(), dispose(),
  renderOnce(),                        // force a frame (used by tests)
  stats()                              // {drawCalls, triangles, fps}
}
```

For tests the scene also sets `window.__twinScene = api`.

## 5. UI shell: `src/ui/index.js`

```js
export function createUI(root, ctx) // -> ui API
```

```js
{
  viewport,                            // the element the scene renders into
  attachScene(scene), ready(),
  registerWorkspace({id, title, icon?, order?, mount(el, ctx), onShow?(), onHide?()}),
  openWorkspace(id),
  toast(message, kind?),
  openDialog({title, body: Node, wide?, onClose?}) // -> {close()}; onClose() runs once, however the dialog closes, after it has left the DOM and focus has returned to the opener
}
```

- A *workspace* is a tab of the main side panel (Explore, Tours, Fermentation
  lab, Distillation lab, Economics, Exercises, Glossary, About).
  `mount` is called once, lazily, with an empty container element.
- Shared chart helpers live in `src/ui/charts.js` (SVG line and bar charts
  with labelled axes); labs may use them.
- Design tokens (CSS custom properties, defined for both themes in
  `src/ui/styles.css`); every module styles through them:
  `--bg`, `--surface`, `--surface-2`, `--border`, `--text`, `--muted`,
  `--accent`, `--accent-contrast`, `--good`, `--warn`, `--bad`,
  `--font-ui`, `--font-mono`, `--radius`, `--shadow`, and the series palette
  `--c-glucose`, `--c-ethanol`, `--c-isobutanol`, `--c-cells`, `--c-acetate`,
  `--c-water`, `--c-oxygen`, `--c-solids`, `--c-gas`.
- Class prefix per module to avoid collisions: `tw-` (shell), `lab-`
  (fermentation lab), `dl-` (distillation lab).

## 6. Content: `src/content/*.js`

Plain data, no DOM. Text may contain `{{path}}` placeholders that the UI
resolves against the active scenario (`{{unit.V406.design.Reactor volume}}`,
`{{stream.ethanol.F_mass}}`, `{{tea.MPSP.ethanol}}`, optional format after a
pipe: `{{... | 0.1f}}`).

```js
// units.js — keyed by equipment kind, with optional per-unit overrides
export const KIND_INFO = { distillation_column: {title, what, how, principles: [..], equations: [{label, tex, plain}], lookFor: [..], courses: [..]} };
export const UNIT_INFO = { V406: {role, notes: [..]} };
// tours.js
export const TOURS = [{id, title, summary, level, minutes, stops: [{title, focus: {type, id}, pose?, highlight?: {units, streams}, overlay?, scenario?, cutaway?, compare?, closeUp?, isolate?, keep?, text, question?: {prompt, answer}}]}];
// Each stop's overlay, cutaway, comparison, highlight and isolation follow from that stop alone: a stop
// without `overlay` shows 'none' unless it says overlay: 'keep' or keep: ['overlay']. A scenario set by a
// stop stays for the following stops. Low units (drawn height under 4.5 m) get an isolated close-up unless
// the stop sets closeUp / isolate itself.
// exercises.js
export const EXERCISES = [{id, title, course, level, prompt, data: [{label, path}], answer: {path | compute(data, scenario), units, tolerance}, hints: [..], solution}];
// glossary.js
export const GLOSSARY = [{term, definition, see?: [..]}];
```

## 7. Kinetics: `src/kinetics/index.js`

```js
export function simulateBatch({parameters, initial, feeding, aeration, options}) // -> {t, series, events, results}
```

Pure and synchronous (a batch must integrate in well under a second), same
output shape as `scenarios[id].fermentation`. Validated in
`tests/kinetics.test.mjs` against RoadRunner.

## 8. Labs: `src/lab/index.js`, `src/lab/distillation.js`

```js
export function registerFermentationLab(ctx)   // calls ctx.ui.registerWorkspace(...)
export function registerDistillationLab(ctx)
```

## 9. Addenda (binding, same status as the sections above)

- **JSON import.** `src/core/app.js` imports the data with
  `import ... with { type: 'json' }`, so node tests can import the same
  modules the bundle uses.
- **Data additions.** The exporter's module docstring (`export_plant_data.py`,
  *Schema additions*) is the authoritative list of keys beyond section 1.
  Useful ones: `units[].aux`, `streams[].label/name`, per-unit
  `F_mass_in/F_mass_out`, column `extra.stages` profiles, `meta.utility_agents`,
  per-scenario `mass_balance` and `validation`. Design results keep BioSTEAM's
  own units (often ft, lb, hp); `extra` carries SI values for the quantities
  that matter (`extra.height`, `extra.diameter` in m).
- **Overlays.** `src/core/overlays.js` (pure) exports `OVERLAYS`, `PHASES` and
  `overlayScale(mode?, scenarioId?)` → `{id, label, units, type, target,
  description, min, max, log, transform, categories, ticks: [{value, label,
  color}], unitValue(id), streamValue(id), colorOf(value), format(value)}` or
  `null` for `none`. The scene colours equipment and pipes with it and the UI
  draws the legend from it; neither defines its own colour mapping.
  `transform` is `linear`, `log`, `sqrt` (ethanol, isobutanol and glucose
  fractions) or `signed-sqrt` (heat duty); ticks are spaced on that scale.
  `heat_duty` covers process units only: utility facilities (`units[].facility`)
  return `null`, and a duty flagged `extra.heat_utilities_counted_twice` is
  counted once. Log scales span at most four decades: `clippedBelow` counts
  the values under `min`, which take the minimum's colour, and the first tick
  label then starts with "≤". A `null` value means "not applicable" and is drawn in the
  scene's neutral colour.
- **Tokens.** `src/ui/tokens.css` defines every design token of section 5 for
  both themes (light in bare `:root`, dark under
  `@media (prefers-color-scheme: dark) :root:not([data-theme="light"])` and
  under `:root[data-theme="dark"]`). `src/ui/styles.css` imports it. To force
  a theme the UI sets `data-theme` on `<html>`; `theme: 'auto'` restores the
  attribute the page was loaded with (an Artifact viewer may set it).
- **Content.** `src/content/placeholders.js` holds the `{{...}}` grammar and
  the one resolver (`renderText`, `resolvePath`, `getter`, `fmt`) used by both
  UI and tests. Extensions to section 6 are documented at the top of each
  content file: exercises have `type: 'numeric' | 'choice'`, `scenario` /
  `scenarios`, `focus`, `given`, `answer.compute(data, sc)`, `solve(data, sc)`
  → `{steps, answer}`, `solution` (function for numeric, string for choice),
  `choices: [{id, text, feedback}]`; tours have `courses` and sticky
  `stop.scenario`; unit notes are strings or `{when, text}` (predicates in
  `CONDITIONS`, test with `noteApplies`), `UNIT_INFO[id].inactive`,
  `getUnitInfo(unit)`; `KIND_INFO` adds `misconceptions` and `model`.
- **Learning UI.** `src/ui/learn.js` (styles in `src/ui/learn.css`, class
  prefix `lrn-`) exports `createLearnCard(unitId, ctx)` → `HTMLElement` (the
  "how it works" card the inspector embeds; re-create on selection or scenario
  change) and `registerLearningWorkspaces(ctx)` (Tours, Exercises, Glossary
  workspaces). The shell's inspector embeds the card; `main.js` registers the
  workspaces after `createUI`.
- **Kinetics.** `simulateBatch` returns `{t, series, seriesMeta, events,
  results, status, ok, message, warnings, stats, inputs}`; it never throws on
  odd inputs (see `STATUS`). `src/kinetics/index.js` also exports
  `inputsFromScenario(scenario, {replay})` (use `replay: false` as the
  starting point of interactive runs; the default replays the accepted plant
  run exactly), `normalizeInputs`, `V406_DEFAULTS`, `STATUS`, and the model
  metadata `PARAMETERS`, `OPERATING_VARIABLES`, `SPECIES`, `REACTIONS`,
  `SERIES`, `ROLES`, `MODULES`. `harvestConditioning(out)` re-applies the
  model's harvest rule with glucose shifted by up to ±0.01 g/L and reports
  the candidate harvest times; when they spread over more than 10 % of τ the
  batch time is "not well defined" and the lab shows τ, productivity and the
  fermentor battery as ranges. Fixture-dependent tests fail, not skip, when
  a committed fixture is missing. Reference trajectories:
  `data/kinetics_reference.json`, regenerated by
  `tests/make_kinetics_reference.py` (drives the real `V406.simulate_kinetics`
  without building the flowsheet).
- **Shared helpers and the no-WebGL case.** There is one clipboard helper,
  `copyText(text, {manual = true, title}) → Promise<boolean>` in
  `src/ui/dom.js` (checks the permissions policy, falls back to
  `execCommand`, then opens the shell's copy-by-hand dialog; resolves true
  only when the text is on the clipboard), and one scientific-notation
  formatter, `sci(value, digits = 2)` → `1.0×10⁻⁴` in `src/ui/format.js`.
  Labs, learning UI and content use these and do not keep their own.
  `canDownload()` (same file) is false in a sandboxed viewer. If the scene
  cannot be created, `src/main.js` calls `ui.attachScene(null, {reason, webgl})`
  (`webgl` is true only when the scene reported that WebGL is missing; any
  other failure is described as "could not start"; `ui.no3dWhy` is the short
  cause, and `attachScene` emits `ui:scene {has3D}` so a workspace mounted
  earlier can re-render) and `ctx.scene` stays `null`: the shell shows a "3D view unavailable"
  panel, `ui.has3D` is false and `ui.refuse3D()` explains it in a toast.
  Every workspace must keep working with `ctx.scene === null`. A product
  listed in `validation.trace_products` has no meaningful selling price:
  read prices through `mpspOf(sc, product)` / `mespOf(sc)` in
  `src/ui/metrics.js`, which return `null` for it.
- **Equipment, round 1.** `src/equipment/index.js` also exports
  `CUTAWAY_KINDS` and `supportsCutaway(kindOrUnit)` (the one list of kinds
  with a cutaway) and `measureEquipment(unit, unitState)` →
  `{kind, footprint, height, ports, labelAnchor, anchors, hasCutaway, notes,
  info, designActive}`, which builds and disposes the model and runs in plain
  Node. Ports are `{position, direction, radius, medium, shape}` with `medium`
  `fluid | solids | gas` and `shape` `nozzle | chute | opening`. Every drawn
  count is the simulated one unless a note in `userData.notes` says
  "N of M drawn"; builders use `b.fit(value, lo, hi, what, fmt)` to clamp a
  size, which writes the note itself. `userData.designActive` is false for
  an inactive or bypassed unit (an empty design alone is not inactive); a
  ghosted unit has no internals, liquid or motion. On the fermentor,
  `setFermentorFrame` fills to the working-volume fraction at
  `volumeFraction` 1, uses the optional frame fields `progress`,
  `glucoseFraction`, `ethanolFraction`, `isobutanolFraction` and `label`, and
  moves only the collared "lab batch" tank; `userData.anchors.labBatch` is
  where the scene puts the readout. A low-detail build shares the
  high-detail envelope.
  `setEquipmentTheme(group, theme)` repaints every theme-dependent colour in
  place and equals a fresh build in that theme, so a theme change never
  rebuilds geometry: draw a composition colour with a key from
  `mixKey(keyA, keyB, w)` (not a literal hex), pass instance colours as a
  function `theme → colours`, and register anything else with
  `b.onTheme(fn)`. `colorOf(key, theme)` resolves a key.
- **Equipment.** Beyond section 3, `group.userData` carries `hasCutaway`,
  `cutaway` (current state), `info` (the numbers actually drawn), `notes`
  (honesty notes such as "drawn 1.46x larger") and each port has a `radius`.
  `src/equipment/index.js` also exports `tintEquipment(group, color | null,
  strength?)`, `setGhost(group, on, opacity?)`, `setEquipmentTheme(group,
  theme)`, `disposeEquipment(group)`, `paletteColor(key, theme)`,
  `kindOf(unit)` and `bestUnitState(plantData, unitId, preferredScenario)`
  (sizes a unit from the first scenario in which it is active).
  `buildEquipment` accepts `cutawayFollow: false` to stop the section wedge
  turning towards the camera. Colours are vertex attributes on merged meshes,
  so overlays must go through `tintEquipment`, never per-mesh colours.
- **UI shell.** `registerWorkspace` also accepts `short` (rail label) and
  `wide` (workspace may use the expanded panel width); `icon` is an icon-set
  name from `src/ui/dom.js`, an SVG string or a Node. The `ui` object also
  has `select(sel, {focus, open})`, `openCompare()`, `openHelp()`,
  `layout()`, `setPanel(...)`, `mode` and `showWelcome()`. The shell emits
  `ui:layout` `{left, right, top, bottom, legend, mode}` (CSS pixels of the viewport
  covered by chrome) and calls `scene.setInsets(...)` then `scene.resize()`
  on every layout change; `legend` is the legend card's rectangle
  `{x, y, width, height, collapsed}` in CSS px from the viewport's top-left
  corner, or `null`. `scene.pipeLegend()` returns
  `[{key, label, color, description?, cue?}]`, where `cue` names the
  non-colour line style the scene draws for that class (`solid`, `dashed`,
  `dotted`, `double`, `thick`, `thin`, `banded`, `thin-dashed`). The inspector
  shows `scene.drawingNotes(unitId)` and About shows
  `scene.globalDrawingNotes()` (both `string[]`): what is exaggerated, capped
  or ghosted in the drawing.
- **Data, stage 2.** `thermo` (ethanol–water and isobutanol–water phase
  equilibria from the flowsheet's property package, including the
  heteroazeotrope, the binodal and the single-liquid `homogeneous` curve
  BioSTEAM steps stages on), each column's `extra.mccabe_thiele` /
  `mccabe_thiele_valid` / `mccabe_thiele_reason`, `tea.sensitivity` (twelve
  one-at-a-time TEA re-solves per scenario) and `feeding_surface` (full
  flowsheet re-simulations over target concentration × spike cap for
  scenarios `A` and `opt_PI_TRY_informed`) are documented field by field in
  the exporter's module docstring. Read y between grid points by
  interpolating `relative_volatility`, not y. Each `feeding_surface` node also
  carries `metrics.number_of_reactors`, `metrics.reactor_volume` and
  `changed_units` (units whose active/bypassed flag differs from the baseline
  strategy); `discrete` lists the node fields that step (`n_spikes`,
  `number_of_reactors`, `changed_units`), and values may be interpolated only
  between nodes where all of them are equal. `repeatability.relative_spread`
  is the measured simulation noise per metric (about 0.1 % for the flagship's
  ethanol MPSP); `passes` records how the grid was refined.
  `scenarios[id].fermentation` is a downsampled view (`downsampling.rows` are
  row numbers of the 1000-row kinetic output);
  `data/fermentation_reference.json`, a test fixture, keeps every row for A,
  B and opt_PI_TRY_informed (`scenarios`) and a sample of rows with column
  ranges for the others (`sparse_scenarios`). `src/scene/generated/envelopes.json`
  is keyed by a hash of the data: after any change to `plant_data.json` run
  `node tools/gen_envelopes.mjs` (the build does it too).
- **Scene, round 1.** `focus(target, {duration, closeUp, isolate})`,
  `closeUp(unitId, opts)` and `isolate(unitId | null)`; `setInsets({left,
  right, top, bottom, legend})` and `setKeepClear(rects)` keep the plant clear
  of panels and the legend; `drawingNotes(unitId)` and `globalDrawingNotes()`;
  `unitScreenPosition` / `streamScreenPosition` return whole pixels that
  really pick the object (`fine: true` when only that pixel does);
  `listUnits()` entries add `bypassed, ghost, cx, cz`. The scene emits
  `scene:theme-applied {theme}` once pipes and equipment show the new theme,
  and `createScene` throws an Error with `code: 'NO_WEBGL'` before touching
  the container when WebGL is missing. Pipe-class colours and cues live in
  `src/scene/theme.js` and reach the UI through `pipeLegend()`. When a frame
  costs so much that the flow animation could draw less often than every
  0.5 s (or with reduced motion) the scene does not animate: dashes stand
  still and arrowheads show the direction. `scene.flowStatus()` returns
  `{on, animated, reason: null|'slow-renderer'|'reduced-motion', message}`
  and the scene emits `scene:flow-status` with the same object when it
  changes; the flow toggle and the legend follow it. The tank-farm bund holds
  at least 110 % of the largest tank over all scenarios
  (`tests/layout.test.mjs`). A bypassed or
  inactive unit is always ghosted. Every plot-plan slot holds the unit's
  largest envelope over all ten scenarios, so units keep their place when
  the scenario changes. Envelopes come from
  `src/scene/generated/envelopes.json`, written by `tools/gen_envelopes.mjs`
  (run by the build; `--check` tells whether it is current). Pipe bores are
  sized from mass flow at 1.8 m/s (liquid) or 18 m/s (gas) and drawn 1.5 times
  larger. `debug` has `clashes()`, `issues()`, `unresolved()`, `routes()`;
  `tests/e2e/scene_check.mjs <built.html>` asserts no overlap, no clash, the
  plot-plan separation rules and a pickable point for every unit and stream
  in all ten scenarios. Canvas keys: arrows orbit, + and - zoom, F frames the
  selection, H or Home goes home, Esc ends isolation and then clears the
  selection.
- **Scene.** Beyond section 4 the API has `setInsets({left, right, top,
  bottom})`, `pipeLegend()`, `pick(x, y)` → `{type, id} | null`,
  `unitScreenPosition(id)` / `streamScreenPosition(id)` → `{x, y, visible}`
  (a client point where a real click selects it), `listUnits()`,
  `listStreams()` and `debug` (layout, overlaps, clashes, issues). The plot
  plan lives in `src/scene/plotplan.js`; slot sizes are the footprint
  envelope over all scenarios, so the layout is identical in every scenario.
  `tests/e2e/scene_check.mjs <built.html>` checks overlaps, pipe-to-nozzle
  connections, picking, overlays and GPU memory in headless Chromium.
