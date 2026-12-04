// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Educational content: what each kind of equipment is, and what each unit of
// this flowsheet does. Plain data, no DOM.
//
// Text may contain placeholders `{{path | filters}}`; the grammar is
// documented in ./placeholders.js (resolvePath, renderText). Kind texts never
// contain placeholders (they are general). Unit `role` lines never contain
// placeholders either; unit `notes` do, and are shown only when the unit is
// active in the scenario and the note's `when` condition (if any) holds.
//
// KIND_INFO[kind] = {
//   title, what, how,                     strings
//   principles: [string],                 governing ideas to connect it to
//   equations: [{label, plain, tex?, symbols: {symbol: meaning}, note?}],
//   lookFor: [string],                    what to notice in the 3D model and the numbers
//   courses: [courseId],                  keys of COURSES
//   misconceptions?: [string],
//   model?: string                        how BioSTEAM models it (idealisations)
// }
//
// UNIT_INFO[unitId] = {
//   role: string,                         one line, specific to this flowsheet
//   notes?: [string | {text, when}],      richer notes; `when` is a key of CONDITIONS
//   inactive?: string                     shown instead of notes when the unit is inactive
// }
//
// Use getUnitInfo(unit) to look a unit up: it also resolves the duplicate
// BioSTEAM ID "MX6" (two different mixers) by the unit's outlet stream.

import { resolvePath } from './placeholders.js';

/** Course topics used by kinds, tours and exercises. */
export const COURSES = {
  balances: 'Material and energy balances',
  thermo: 'Thermodynamics',
  transport: 'Transport phenomena and unit operations',
  separations: 'Separations',
  reaction: 'Reaction and biochemical engineering',
  control: 'Process control and safety',
  design: 'Process design and economics',
};

const num = (data, s, path) => {
  const v = resolvePath(data, s, path);
  return typeof v === 'number' ? v : 0;
};

/**
 * Named conditions for notes (`when`), tours and exercises. Each is a pure
 * predicate (data, scenarioId) -> boolean over plant_data.json.
 */
export const CONDITIONS = {
  /** The scenario sells isobutanol. */
  isobutanol: (d, s) => num(d, s, 'stream.isobutanol.F_mass') > 1,
  /** The scenario makes no isobutanol (ethanol-only strain). */
  ethanolOnly: (d, s) => num(d, s, 'stream.isobutanol.F_mass') <= 1,
  /** At least one glucose spike was fed. */
  fedBatch: (d, s) => num(d, s, 'fermentation.results.n_spikes') > 0,
  /** Plain batch (no spikes). */
  batch: (d, s) => num(d, s, 'fermentation.results.n_spikes') === 0,
  /** The spike-feed evaporator F302 boils off water. */
  spikeEvaporation: (d, s) => num(d, s, 'stream.F302_g.F_mass') > 1,
  /** The initial-feed evaporator F301 boils off water. */
  initialEvaporation: (d, s) => num(d, s, 'stream.F301_g.F_mass') > 1,
  /** V406's energy balance needs net cooling (the physical case). */
  fermentorCooled: (d, s) => num(d, s, 'unit.V406.extra.reactor_duty') < 0,
  /** V406's energy balance comes out as net heating (a model artifact, see the note). */
  fermentorHeated: (d, s) => num(d, s, 'unit.V406.extra.reactor_duty') > 0,
  /** The rectifier feed s87 is labelled liquid above 100 °C at about 1 atm (unflashed mixer outlet). */
  /** The dryer air feed carries a pressure well above atmospheric (model default). */
  dryerAirPressurized: (d, s) => num(d, s, 'stream.dryer_air.P') > 2e5,
  rectifierFeedUnflashed: (d, s) => num(d, s, 'stream.s87.T') > 373.15 && num(d, s, 'stream.s87.P') < 1.5e5,
};

/** True when a note (string or {text, when}) is to be shown. */
export function noteApplies(note, data, scenarioId) {
  if (typeof note === 'string' || !note.when) return true;
  const f = CONDITIONS[note.when];
  return f ? !!f(data, scenarioId) : false;
}

// ---------------------------------------------------------------- kinds
export const KIND_INFO = {
  grain_handling: {
    title: 'Grain receiving, cleaning and handling',
    what: 'Truck and rail receiving pits, elevators and cleaning screens that take shelled corn into the plant, and the conveyors that move dried product out. Every downstream flow is set by the corn rate this equipment admits.',
    how: 'Bucket elevators and drag conveyors lift and move the grain; vibrating screens and aspirators remove broken kernels, cobs, stones and dust before milling. At the product end, conveyors and loadout spouts move DDGS to rail cars and trucks.',
    principles: ['The plant feed rate is the basis of every balance and of the economy of scale.', 'Solids handling is costed by throughput (kg/h), not by volume or area.', 'Removing tramp material protects the hammer mills and lowers ash in the boiler.'],
    equations: [
      { label: 'Capacity cost scaling', plain: 'C = C₀ · (S/S₀)ⁿ · (CEPCI/CEPCI₀)', tex: 'C = C_0 (S/S_0)^n \\, \\mathrm{CEPCI}/\\mathrm{CEPCI}_0', symbols: { C: 'purchase cost ($)', 'C₀': 'cost of the reference unit', S: 'capacity (kg/h)', 'S₀': 'reference capacity', n: 'scaling exponent (0.6 here)', CEPCI: 'Chemical Engineering Plant Cost Index' } },
    ],
    lookFor: ['The design result "Flow rate" equals the corn (or DDGS) mass flow.', 'Installed cost is a fixed multiple (bare-module factor 4) of purchase cost for these corn-package units.'],
    courses: ['balances', 'design'],
    misconceptions: ["Material handling is not negligible in cost: receiving, storage and loadout of a large corn plant are significant capital items."],
    model: 'Costed from a throughput correlation with a fixed electricity use per unit of flow; no particle mechanics are simulated.',
  },
  silo: {
    title: 'Grain storage silo',
    what: 'Bulk storage that decouples grain deliveries (by truck or rail, by day) from a plant that runs continuously.',
    how: 'Grain is held in concrete or steel bins with aeration fans to keep it cool and dry. The design variable is the hold-up time: volume = volumetric flow × residence time / working-volume fraction.',
    principles: ['Inventory buffers a batch or intermittent supply against continuous demand.', 'Storage size scales linearly with hold-up time, so days of storage are an economic choice.'],
    equations: [
      { label: 'Storage volume', plain: 'V = Q · τ / f', tex: 'V = Q\\,\\tau / f', symbols: { V: 'total volume (m³)', Q: 'volumetric flow (m³/h)', 'τ': 'hold-up time (h)', f: 'working-volume fraction' } },
    ],
    lookFor: ['The residence time (hours) and the total volume in the design results.', 'Compare the silo volume with the fermentor volume: grain is dense and stored for days, broth for hours.'],
    courses: ['balances', 'design'],
    misconceptions: ["A silo is not only storage: it decouples the plant from truck and rail arrivals, which is a control function."],
  },
  hammer_mill: {
    title: 'Hammer mill',
    what: 'Grinds corn kernels to a meal so that water and enzymes can reach the starch. Particle size trades enzyme access against stillage separation downstream.',
    how: 'Swinging hammers on a fast rotor shatter kernels against a breaker plate; a screen of fixed hole size sets the largest particle that leaves.',
    principles: ['Size reduction energy grows as particles get finer (Bond, Rittinger and Kick laws).', 'Finer grind: faster liquefaction, but harder solid-liquid separation of the stillage.'],
    equations: [
      { label: 'Bond\'s law', plain: 'W = 10 · Wᵢ · (1/√P₈₀ − 1/√F₈₀)', tex: 'W = 10\\,W_i\\left(\\frac{1}{\\sqrt{P_{80}}}-\\frac{1}{\\sqrt{F_{80}}}\\right)', symbols: { W: 'specific energy (kWh/t)', 'Wᵢ': 'work index of the material (kWh/t)', 'P₈₀': 'product size passing 80 % (µm)', 'F₈₀': 'feed size passing 80 % (µm)' } },
    ],
    lookFor: ['Electricity use of the mill in the inspector (it is fixed per tonne of corn in the model).'],
    courses: ['transport', 'design'],
    misconceptions: ["Finer is not always better: very fine meal raises starch access but makes stillage solids harder to separate in the centrifuges."],
    model: 'A fixed specific electricity use and a throughput cost correlation; no particle size is tracked.',
  },
  conveyor: {
    title: 'Conveyor',
    what: 'Moves wet or dry solids (here: wet distillers grains, DDGS) between units where they cannot be pumped.',
    how: 'Screw or belt conveyors carry the solids; power scales with throughput and length.',
    principles: ['Solids are moved mechanically; slurries and liquids are pumped.'],
    equations: [],
    lookFor: ['The "Flow rate" design result is the solids throughput.'],
    courses: ['balances'],
    misconceptions: ["Conveying power is small next to grinding, drying or compression, but conveyors are a frequent source of dust explosions."],
  },
  hopper: {
    title: 'Hopper or bin',
    what: 'A small solids vessel with a sloped bottom that feeds a metered flow of a dry material (milled corn, lime) into the process.',
    how: 'Material flows by gravity through the cone to a feeder (screw, rotary valve or weigh belt) that sets the rate.',
    principles: ['Mass-flow versus funnel-flow hopper design depends on wall angle and friction.', 'Sized by hold-up time like any storage vessel.'],
    equations: [{ label: 'Volume', plain: 'V = Q · τ / f', symbols: { V: 'volume (m³)', Q: 'volumetric flow (m³/h)', 'τ': 'hold-up time (h)', f: 'working fraction' } }],
    lookFor: ['Residence time and total volume in the design results.'],
    courses: ['balances'],
    misconceptions: ["Bulk solids do not flow like liquids: arching and rat-holing in hoppers are design problems, not just operating ones."],
  },
  tank: {
    title: 'Process tank',
    what: 'A vessel that holds a liquid for a set time: a surge tank between units, a day tank for a chemical, or a reactor where a slow reaction proceeds.',
    how: 'Size follows from flow and residence time. Surge tanks absorb flow fluctuations so that an upset in one unit does not propagate immediately to the next.',
    principles: ['Residence time τ = V/Q.', 'A surge volume is a first-order lag: it damps flow and composition disturbances (time constant ≈ τ).'],
    equations: [
      { label: 'Residence time', plain: 'τ = V / Q', tex: '\\tau = V/Q', symbols: { 'τ': 'residence time (h)', V: 'liquid volume (m³)', Q: 'volumetric flow (m³/h)' } },
    ],
    lookFor: ['Residence time and volume in the design results; chemical day tanks are sized for days (336 h = 2 weeks), process surge tanks for minutes to hours.'],
    courses: ['balances', 'control'],
    misconceptions: ["A tank's volume is not set by the flow alone: residence time (the flow times the hold-up you need) sets it."],
  },
  mix_tank: {
    title: 'Agitated mix tank',
    what: 'A stirred vessel that blends solids and liquids into a uniform slurry or keeps solids suspended.',
    how: 'An impeller driven by a motor creates circulation; baffles stop the liquid from swirling as a solid body. Power depends strongly on impeller speed and diameter.',
    principles: ['Power number correlation: in turbulent flow P = N_p ρ N³ D⁵ with N_p roughly constant.', 'Blend time and solids suspension (just-suspended speed) set the speed needed.'],
    equations: [
      { label: 'Agitator power (turbulent)', plain: 'P = N_p · ρ · N³ · D⁵', tex: 'P = N_p\\,\\rho\\,N^3 D^5', symbols: { P: 'shaft power (W)', 'N_p': 'power number (≈5 for a Rushton turbine, ≈0.3–1.3 for hydrofoils and pitched blades)', 'ρ': 'liquid density (kg/m³)', N: 'impeller speed (1/s)', D: 'impeller diameter (m)' } },
      { label: 'Impeller Reynolds number', plain: 'Re = ρ · N · D² / μ', tex: '\\mathrm{Re} = \\rho N D^2/\\mu', symbols: { 'μ': 'viscosity (Pa·s)' } },
    ],
    lookFor: ['Electricity use in the inspector: the model charges a fixed power per m³ of tank volume.'],
    courses: ['transport', 'design'],
    misconceptions: ["Agitation does not mix instantly: the mixing time of a large tank can be minutes, which matters when reagents react fast."],
    model: 'Sized by residence time; agitation power is a fixed kW per m³ of volume, not a power-number calculation.',
  },
  storage_tank: {
    title: 'Storage tank',
    what: 'Holds a product, intermediate or purchased chemical for days so that shipping and receiving can be intermittent while the plant runs continuously.',
    how: 'Atmospheric (or low-pressure) vertical tanks; volume = flow × storage time / working fraction. Flammable liquids (ethanol, isobutanol, gasoline denaturant) need floating roofs or inert blanketing, bunding and fire protection.',
    principles: ['Inventory is working capital and a hazard: more days of storage means more money and more flammable liquid on site.'],
    equations: [{ label: 'Volume', plain: 'V = Q · τ / f', symbols: { V: 'volume (m³)', Q: 'volumetric flow (m³/h)', 'τ': 'storage time (h)', f: 'working fraction' } }],
    lookFor: ['Residence time in hours: product tanks hold about a week of production.'],
    courses: ['design', 'control'],
    misconceptions: ['Storage is not free: product tanks are among the larger items of installed cost in many fuel plants.'],
  },
  jet_cooker: {
    title: 'Jet cooker (direct steam injection)',
    what: 'Heats the corn slurry very quickly by injecting live steam into it, so that starch granules swell and gelatinize and become accessible to α-amylase.',
    how: 'Steam enters through a nozzle and condenses in the slurry; its latent heat raises the slurry temperature in seconds. Because the steam condenses into the product, it adds water to the slurry and is consumed, not returned as condensate.',
    principles: ['Energy balance with mixing: the steam\'s enthalpy above the outlet state heats the slurry.', 'Starch gelatinization (roughly 60–75 °C for corn starch) must precede enzymatic liquefaction.', 'Direct injection: no heat-transfer surface, so no fouling of a heat exchanger by sticky starch, but the condensate dilutes the slurry.'],
    equations: [
      { label: 'Steam needed (direct injection)', plain: 'ṁ_s · (h_s − h_L(T_out)) = ṁ_f · c_p · (T_out − T_in)', tex: '\\dot m_s\\,[h_s - h_L(T_{out})] = \\dot m_f\\,c_p\\,(T_{out}-T_{in})', symbols: { 'ṁ_s': 'steam flow (kg/h)', 'h_s': 'specific enthalpy of the steam (kJ/kg)', 'h_L(T_out)': 'enthalpy of liquid water at the outlet temperature', 'ṁ_f': 'slurry flow (kg/h)', 'c_p': 'slurry heat capacity (kJ/kg/K)', 'T_in, T_out': 'slurry inlet and outlet temperatures' } },
    ],
    lookFor: ['The steam flow (stream "steam") next to the slurry flow; the outlet stream is heavier by exactly the steam flow.', 'The outlet temperature the model sets, compared with industrial practice.'],
    courses: ['balances', 'thermo'],
    misconceptions: ["Steam injected directly does not leave as condensate: it becomes part of the mash and must later be removed again."],
    model: 'The model solves the steam flow that brings the mixture to a set temperature, adiabatically. Its set point (inherited from the corn base model) is higher than the 105–150 °C typical of industrial jet cookers, which inflates the purchased steam.',
  },
  pump: {
    title: 'Centrifugal pump',
    what: 'Raises the pressure of a liquid so it can flow through pipes, heat exchangers and columns, and overcome elevation.',
    how: 'A rotating impeller gives the liquid kinetic energy that the volute converts into pressure. The pump curve (head versus flow) meets the system curve at the operating point.',
    principles: ['Hydraulic power = volumetric flow × pressure rise = ρ g Q H.', 'Shaft power = hydraulic power / efficiency; small pumps have low efficiency.', 'Net positive suction head available must exceed NPSH required, or the pump cavitates.'],
    equations: [
      { label: 'Hydraulic (ideal) power', plain: 'P_h = Q · ΔP = ρ · g · Q · H', tex: 'P_h = Q\\,\\Delta P = \\rho g Q H', symbols: { 'P_h': 'hydraulic power (W)', Q: 'volumetric flow (m³/s)', 'ΔP': 'pressure rise (Pa)', 'ρ': 'density (kg/m³)', g: '9.81 m/s²', H: 'head (m of liquid)' } },
      { label: 'Shaft power', plain: 'P = P_h / η', tex: 'P = P_h/\\eta', symbols: { 'η': 'pump efficiency' } },
    ],
    lookFor: ['BioSTEAM reports pump design results in US units (gpm, ft, hp); the inspector converts them to SI (m³/h, m, kW); select a value there to see the original.', 'Efficiency is low (≈0.35) for the tiny chemical-dosing pumps and ≈0.6–0.7 for the slurry and beer pumps.', 'Motor size is the next standard motor above the shaft power.', 'BioSTEAM back-calculates the reported head from the shaft power (it includes the efficiency), so ρ·g·Q·H with that head gives the shaft power; use Q·ΔP for the hydraulic power.'],
    courses: ['transport', 'design'],
    misconceptions: ['Head is not pressure: the same pump gives the same head (m) for water or for a denser slurry, but a higher pressure rise for the denser liquid.'],
  },
  compressor: {
    title: 'Air compressor',
    what: 'Supplies compressed air to sparge the fermentor during the aerobic growth stage.',
    how: 'A centrifugal compressor raises the gas pressure. Compressing a gas heats it; inter-cooling between stages keeps it near isothermal, which needs the least work.',
    principles: ['For an ideal gas, reversible isothermal compression needs the least work; reversible adiabatic (isentropic) compression needs more.', 'Real work = ideal work / (isentropic or isothermal efficiency) / driver efficiency.', 'Heat removed in isothermal compression equals the isothermal work (ideal gas, ΔH = 0).'],
    equations: [
      { label: 'Isothermal work (ideal gas)', plain: 'W = ṅ · R · T · ln(P₂/P₁)', tex: 'W = \\dot n R T \\ln(P_2/P_1)', symbols: { W: 'power (kW when ṅ is in kmol/s)', 'ṅ': 'molar flow', R: '8.314 kJ/kmol/K', T: 'gas temperature (K)', 'P₁, P₂': 'suction and discharge pressure' } },
      { label: 'Isentropic work (ideal gas)', plain: 'W = ṅ · c_p · T₁ · [(P₂/P₁)^((γ−1)/γ) − 1]', tex: 'W = \\dot n c_p T_1\\left[(P_2/P_1)^{(\\gamma-1)/\\gamma}-1\\right]', symbols: { 'γ': 'c_p/c_v (1.4 for air)', 'T₁': 'suction temperature (K)' } },
      { label: 'Electric power', plain: 'P_e = W / (η_c · η_d)', symbols: { 'η_c': 'compressor efficiency', 'η_d': 'driver (motor) efficiency' } },
    ],
    lookFor: ['"Ideal power" versus the electricity the unit actually draws.', 'The discharge pressure of the compressed air: it sets the work through ln(P₂/P₁).', 'The cooling duty that keeps compression isothermal.'],
    courses: ['thermo', 'transport'],
    misconceptions: ['Compressor work is not proportional to the pressure ratio; for isothermal compression it grows with its logarithm.'],
    model: 'BioSTEAM\'s IsothermalCompressor: ideal isothermal work, divided by a compressor efficiency and a motor efficiency; the compression heat is removed by a cooling utility.',
  },
  valve: {
    title: 'Control or let-down valve',
    what: 'Drops the pressure of a stream to the pressure of the receiving unit, and (as a control valve) sets a flow.',
    how: 'Flow through a restriction converts pressure into velocity and then into friction heat. No work is done and, if adiabatic, enthalpy is conserved (throttling).',
    principles: ['Throttling is isenthalpic: h_in = h_out.', 'For an ideal gas the temperature does not change on throttling; real gases cool or warm by the Joule–Thomson effect.', 'Throttling destroys the availability (exergy) that compression put into the gas.'],
    equations: [
      { label: 'Throttling', plain: 'h_out = h_in', tex: 'h_{out}=h_{in}', symbols: { h: 'specific enthalpy' } },
      { label: 'Joule–Thomson coefficient', plain: 'μ_JT = (∂T/∂P)_h', tex: '\\mu_{JT} = (\\partial T/\\partial P)_h', symbols: { 'μ_JT': 'temperature change per unit pressure drop at constant enthalpy' } },
    ],
    lookFor: ['Inlet and outlet pressures of the valve, and the (nearly unchanged) temperature.'],
    courses: ['thermo', 'control'],
    misconceptions: ["Throttling a gas through a valve does not cool it if the gas is ideal: the Joule–Thomson effect needs real-gas behaviour."],
  },
  heat_exchanger: {
    title: 'Shell-and-tube heat exchanger',
    what: 'Heats or cools a process stream with a utility (steam, cooling water, chilled water) across a metal wall.',
    how: 'One fluid flows inside tubes, the other outside them in the shell. The heat flow is proportional to the area, the overall heat-transfer coefficient and the mean temperature difference.',
    principles: ['Design equation Q = U A F_t ΔT_lm.', 'Overall coefficient = series resistances: film, wall, film and fouling.', 'A small approach temperature needs a large area: energy cost versus capital cost.'],
    equations: [
      { label: 'Design equation', plain: 'Q = U · A · F_t · ΔT_lm', tex: 'Q = U A F_t \\Delta T_{lm}', symbols: { Q: 'duty (kW)', U: 'overall heat-transfer coefficient (kW/m²/K)', A: 'area (m²)', 'F_t': 'LMTD correction factor for non-counter-current flow (BioSTEAM lists it as "Fouling correction factor")', 'ΔT_lm': 'log-mean temperature difference (K)' } },
      { label: 'Log-mean temperature difference', plain: 'ΔT_lm = (ΔT₁ − ΔT₂) / ln(ΔT₁/ΔT₂)', tex: '\\Delta T_{lm} = \\frac{\\Delta T_1-\\Delta T_2}{\\ln(\\Delta T_1/\\Delta T_2)}', symbols: { 'ΔT₁, ΔT₂': 'temperature differences at the two ends' } },
      { label: 'Sensible duty', plain: 'Q = ṁ · c_p · ΔT', symbols: { 'ṁ': 'mass flow', 'c_p': 'heat capacity', 'ΔT': 'temperature change' } },
    ],
    lookFor: ['Area: BioSTEAM reports it in ft²; the inspector shows m² (1 ft² = 0.0929 m²); select the value there to see the original.', 'Which utility the unit uses: chilled water is needed only below the cooling-water supply temperature.', 'Units that the heat exchanger network has absorbed keep their duty here, but the steam and cooling water are partly replaced by process-to-process exchange.'],
    courses: ['transport', 'thermo', 'design'],
    misconceptions: ['The arithmetic mean temperature difference overestimates the driving force when the end differences are very unequal; use the log mean.'],
  },
  evaporator: {
    title: 'Multiple-effect evaporator',
    what: 'Removes water from a solution by boiling it, reusing the vapor of one effect to boil the next so that one kilogram of steam evaporates several kilograms of water.',
    how: 'Effects run at successively lower pressure, so each boils at a lower temperature. Live steam heats only the first effect; the vapor from effect i condenses in the heating element of effect i+1. The last vapor is condensed with cooling water under vacuum.',
    principles: ['Steam economy (kg water evaporated per kg steam) is roughly the number of effects, minus losses.', 'The available temperature difference (steam temperature minus last-effect boiling point, less boiling-point elevations) is shared among the effects, so more effects need more total area.', 'Latent heat of vaporization dominates the energy balance.'],
    equations: [
      { label: 'Steam economy', plain: 'E = ṁ_evaporated / ṁ_steam ≈ N_effects', tex: 'E = \\dot m_{evap}/\\dot m_{steam} \\approx N', symbols: { E: 'economy (kg/kg)', N: 'number of effects' } },
      { label: 'Effect duty', plain: 'Q = U · A · ΔT', symbols: { Q: 'heat transferred in one effect', U: 'overall coefficient', A: 'area', 'ΔT': 'temperature difference between condensing vapor and boiling liquid' } },
      { label: 'Water removed (solids balance)', plain: 'ṁ_evap = ṁ_F · (1 − x_F/x_P)', symbols: { 'ṁ_F': 'feed flow', 'x_F, x_P': 'mass fraction of non-volatile solids in feed and product' } },
    ],
    lookFor: ['The vapor (condensate) outlet versus the steam use in the inspector: their ratio is the economy.', 'Five effect pressures from atmospheric down to about 0.2 bar.', 'The condenser duty on cooling water is close to the steam duty: the heat leaves at the cold end.'],
    courses: ['separations', 'transport', 'balances'],
    misconceptions: ["Adding effects does not reduce the area: it saves steam but each effect needs its own heat-transfer area at a smaller temperature difference."],
    model: 'BioSTEAM\'s MultiEffectEvaporator: five effects at fixed pressures; only the first is heated; the overall fraction evaporated (V) is the design variable. Area uses a fixed overall heat-transfer coefficient.',
  },
  fermentor: {
    title: 'Fed-batch fermentor',
    what: 'Large stirred tanks in which yeast turns glucose into ethanol (and, with an engineered pathway, isobutanol), CO₂ and more yeast. Several vessels run out of phase so that the plant around them sees continuous flows.',
    how: 'Each vessel is charged with sugar solution and yeast, aerated for a short growth stage, then run without air. In fed-batch mode concentrated glucose is added in spikes whenever the glucose falls to a threshold, restoring a target concentration; the batch ends when the glucose is used up. Cooling coils or an external loop remove the heat of fermentation; CO₂ leaves through the vent.',
    principles: ['Cell growth and product formation follow rate laws: Monod-type substrate dependence with inhibition by ethanol, acetate and isobutanol, acting on the active part of the biomass (here, Lei et al. 2001 structured yeast model plus an engineered isobutanol pathway: valine-biosynthesis enzymes followed by the Ehrlich steps). There is no substrate (sugar) inhibition.', 'Titer, rate (productivity) and yield are the three performance metrics; downstream cost depends on titer most.', 'Batch sizing: total volume = flow × (reaction + cleaning + loading time).', 'Oxygen transfer: OTR = k_La (C* − C) caps aerobic growth.', 'Heat removal: an exothermic reaction at 32 °C needs chilled water if cooling water is supplied warmer.'],
    equations: [
      { label: 'Growth on glucose with product inhibition (the model\'s rate r7)', plain: 'r₇ = k₇ · S/(K₇ + S) · exp(−(k₇ᵢₑ·E + k₇ᵢₐ·A + k₇ᵢᵢ·I)) · a,  a = x · X_a ;  growth = 0.732 · r₇ (+ growth on acetate when aerobic)', tex: 'r_7 = k_7\\frac{S}{K_7+S}\\,e^{-(k_{7ie}E + k_{7ia}A + k_{7ii}I)}\\,a,\\quad a = x X_a', symbols: { 'r₇': 'glucose used for growth (g/L/h)', S: 'glucose (g/L)', 'K₇': 'half-saturation constant', 'E, A, I': 'ethanol, acetate and isobutanol (g/L)', 'k₇ᵢₑ, k₇ᵢₐ, k₇ᵢᵢ': 'inhibition constants (L/g)', a: 'active cells (g/L): total cells x times the active fraction X_a', '0.732': 'g cells per g glucose in the growth reaction' } },
      { label: 'Ethanol stoichiometry (theoretical yield)', plain: 'C₆H₁₂O₆ → 2 C₂H₅OH + 2 CO₂ ; Y_max = 2·46.07/180.16 = 0.511 g/g', tex: 'Y_{max} = \\frac{2\\cdot 46.07}{180.16} = 0.511', symbols: { 'Y_max': 'maximum ethanol yield on glucose (g/g)' } },
      { label: 'Titer, yield, productivity', plain: 'titer = P_final ; yield = P_final·V / glucose added ; productivity = titer / t_batch', symbols: { P: 'product concentration (g/L)', V: 'broth volume' } },
      { label: 'Fed-batch spike volume', plain: 'ΔV = V · (S_target − S) / (S_feed − S_target)', tex: '\\Delta V = V\\frac{S_{t}-S}{S_{f}-S_{t}}', symbols: { 'ΔV': 'feed volume added', 'S_target': 'target glucose', S: 'glucose at the trigger (the threshold)', 'S_feed': 'glucose in the spike feed' } },
      { label: 'Batch vessel sizing', plain: 'V_i = Q · (τ + τ₀) / ((N − 1) · f)', tex: 'V_i = \\frac{Q(\\tau+\\tau_0)}{(N-1)f}', symbols: { 'V_i': 'volume of one vessel', Q: 'broth flow (m³/h)', 'τ': 'reaction time', 'τ₀': 'cleaning and unloading time (3 h)', N: 'number of vessels', f: 'working-volume fraction (0.9)' } },
      { label: 'Oxygen transfer rate', plain: 'OTR = k_La · (C* − C_L)', tex: '\\mathrm{OTR} = k_La\\,(C^*-C_L)', symbols: { 'k_La': 'volumetric mass-transfer coefficient (1/h)', 'C*': 'O₂ saturation concentration', 'C_L': 'dissolved O₂' } },
    ],
    lookFor: ['Liquid level rising with each glucose spike in the fermentation lab, and the bubbles stopping when aeration ends.', 'Number of vessels and vessel volume in the design results.', 'Which utility the fermentor books: chilled water when its energy balance needs cooling (the physical case); see the unit notes for scenarios where the model books heating instead.', 'How the vent carries CO₂ and some ethanol to the scrubber.'],
    courses: ['reaction', 'balances', 'control', 'design'],
    misconceptions: ['A higher titer is not always better for the plant: if it costs too much time (productivity) or sugar (yield), vessel and feed costs rise.', 'Fed-batch does not raise the theoretical yield; it controls sugar and product concentrations over time.'],
    model: 'The RoadRunner kinetic model is integrated for every simulation; the batch time is the first glucose minimum. The plant sees one continuous-equivalent fermentor: flows are batch amounts divided by batch time.',
  },
  scrubber: {
    title: 'Vent scrubber (gas absorber)',
    what: 'Washes the fermentor off-gas with water to recover the ethanol and isobutanol vapour that the CO₂ strips out of the broth.',
    how: 'Gas rises through a packed column against falling water. Soluble alcohols dissolve in the water; CO₂, O₂ and N₂ pass through. The liquid bottoms, rich in alcohol, return to the beer.',
    principles: ['Absorption factor A = L/(mG); more liquid or a more soluble solute (smaller m) gives better capture.', 'Kremser equation for the fraction absorbed with N equilibrium stages.', 'Henry\'s-law slope m = γ∞ P_sat / P for a dilute solute.'],
    equations: [
      { label: 'Absorption factor', plain: 'A = L / (m · G)', tex: 'A = L/(mG)', symbols: { L: 'liquid molar flow', G: 'gas molar flow (non-condensables)', m: 'equilibrium slope y/x = γ∞·P_sat/P' } },
      { label: 'Kremser (fraction absorbed, solute-free entering liquid)', plain: 'φ = (A^(N+1) − A) / (A^(N+1) − 1)', tex: '\\phi = \\frac{A^{N+1}-A}{A^{N+1}-1}', symbols: { 'φ': 'fraction of the solute absorbed', N: 'number of equilibrium stages' } },
    ],
    lookFor: ['The wash-water flow follows the vent gas flow (molar L/G is fixed at 2).', 'The bottoms join the beer before distillation: what the scrubber captures is product, not waste.'],
    courses: ['separations', 'thermo'],
    misconceptions: ["More wash water does not raise recovery without limit: once the absorption factor is well above 1, more stages help more than more water."],
    model: 'BioSTEAM\'s VentScrubber captures 100 % of everything except the named gases; the wash ratio L/G = 2 was chosen so that a Kremser estimate gives > 99 % capture of isobutanol (A = 2, 6 stages), which makes the idealisation defensible.',
  },
  distillation_column: {
    title: 'Distillation column',
    what: 'Separates a liquid mixture by repeated partial vaporization and condensation on trays, using the difference in volatility between components.',
    how: 'Feed enters part way up. Vapor from the reboiler rises and contacts liquid falling from the condenser (reflux) on each tray; the more volatile components concentrate at the top (distillate) and the less volatile at the bottom.',
    principles: ['Vapor–liquid equilibrium and relative volatility set how hard a separation is.', 'McCabe–Thiele: operating lines and equilibrium curve give the number of ideal stages for a binary or pseudo-binary system.', 'Minimum reflux (pinch) and minimum stages (total reflux) bound the design; the optimum reflux is about 1.1–1.5 × minimum.', 'Reboiler and condenser duties scale with the vapor flow, (R + 1)·D.', 'An azeotrope cannot be crossed by ordinary distillation.'],
    equations: [
      { label: 'Relative volatility', plain: 'α = (y_L/x_L) / (y_H/x_H)', tex: '\\alpha = \\frac{y_L/x_L}{y_H/x_H}', symbols: { 'y, x': 'vapor and liquid mole fractions of the light (L) and heavy (H) keys' } },
      { label: 'Rectifying operating line', plain: 'y = R/(R+1) · x + x_D/(R+1)', tex: 'y = \\frac{R}{R+1}x + \\frac{x_D}{R+1}', symbols: { R: 'reflux ratio L/D', 'x_D': 'distillate composition' } },
      { label: 'Fenske minimum stages', plain: 'N_min = ln[(x_D/(1−x_D))·((1−x_B)/x_B)] / ln α', tex: 'N_{min} = \\frac{\\ln\\left[\\frac{x_D}{1-x_D}\\frac{1-x_B}{x_B}\\right]}{\\ln\\alpha}', symbols: { 'x_B': 'bottoms composition', 'α': 'average relative volatility' } },
      { label: 'Condenser duty (total condenser, saturated reflux)', plain: 'Q_c ≈ (R + 1) · D · λ', tex: 'Q_c \\approx (R+1)D\\lambda', symbols: { D: 'distillate molar flow', 'λ': 'molar latent heat of the overhead' }, note: 'With a partial condenser that sends vapor distillate on, only the reflux is condensed: Q_c ≈ R·D·λ.' },
      { label: 'Actual trays', plain: 'N_actual = N_ideal / E_o', symbols: { 'E_o': 'overall tray efficiency' } },
    ],
    lookFor: ['Theoretical and actual stages, reflux ratio and minimum reflux in the design results.', 'Height and diameter (the inspector shows m; BioSTEAM reports ft, which you see by selecting the value): diameter is set by the vapor flow, height by the number of trays.', 'The reboiler steam and condenser cooling-water duties; use the heat_duty overlay.', 'Use the cutaway to see the trays.'],
    courses: ['separations', 'thermo', 'design'],
    misconceptions: ['More reflux does not always mean better product: above a point it only costs energy; below minimum reflux no number of trays reaches the specification.', 'Pure ethanol cannot be distilled from water at 1 atm: the azeotrope (≈ 0.89 mole fraction ethanol) stops it.'],
    model: 'BioSTEAM\'s BinaryDistillation: a McCabe–Thiele design on two key components with the reflux set at 1.2 × minimum; non-key components go entirely to the distillate or bottoms by boiling point (a sharp-split idealisation). Tray efficiency comes from the O\'Connell correlation.',
  },
  molecular_sieve: {
    title: 'Molecular sieve dehydration',
    what: 'Removes the last water from near-azeotropic ethanol vapor to make fuel-grade ethanol (> 99 wt%), which distillation alone cannot do.',
    how: 'Superheated vapor passes through a bed of 3A zeolite beads. Water molecules (≈ 0.28 nm) enter the 0.3 nm pores and adsorb; ethanol molecules (≈ 0.44 nm) are excluded. Two beds alternate: while one adsorbs, the other is regenerated by vacuum and a slip-stream of dry product (pressure-swing adsorption). The water-rich regeneration stream is recycled to the rectifier.',
    principles: ['Adsorption equilibrium (isotherms) and size exclusion.', 'Pressure-swing regeneration: lowering the pressure releases the adsorbed water.', 'Breaking an azeotrope with a non-distillation step.'],
    equations: [
      { label: 'Component split', plain: 'ṁ_i,product = s_i · ṁ_i,feed', symbols: { 's_i': 'fraction of component i leaving with the dry product' } },
    ],
    lookFor: ['The recycle of the water-rich regenerate back to the rectifier feed.', 'Product ethanol purity in the ethanol stream composition.'],
    courses: ['separations', 'thermo'],
    misconceptions: ["The sieve does not distil anything: it adsorbs water selectively by molecular size, which is why it can pass the azeotrope."],
    model: 'A fixed-split model taken from the standard corn-ethanol flowsheet (≈ 99.2 wt% product); no adsorption dynamics.',
  },
  decanter: {
    title: 'Decanter (liquid–liquid settler)',
    what: 'Lets a two-liquid-phase mixture separate by density: here the condensed isobutanol–water overhead splits into an isobutanol-rich organic layer and a water-rich aqueous layer.',
    how: 'The condensed liquid is cooled and flows slowly through a horizontal vessel; droplets settle and coalesce, the lighter organic phase floats on top, and each layer is drawn off separately.',
    principles: ['Liquid–liquid equilibrium: within a miscibility gap, any overall composition splits into the same two phase compositions at a given temperature.', 'Lever rule for the phase amounts.', 'A heteroazeotrope is a minimum-boiling azeotrope whose vapor condenses into two liquid phases; decanting crosses it.'],
    equations: [
      { label: 'Lever rule (binary)', plain: 'n_org / n_feed = (z − x_aq) / (x_org − x_aq)', tex: '\\frac{n_{org}}{n_F} = \\frac{z - x_{aq}}{x_{org}-x_{aq}}', symbols: { z: 'overall mole fraction of isobutanol in the feed', 'x_aq, x_org': 'isobutanol mole fraction in the aqueous and organic phases' } },
      { label: 'Settling (Stokes) velocity of a droplet', plain: 'v = (ρ_c − ρ_d) · g · d² / (18 · μ_c)', tex: 'v = \\frac{(\\rho_c-\\rho_d) g d^2}{18\\mu_c}', symbols: { d: 'droplet diameter', 'ρ_c, ρ_d': 'continuous and dispersed phase densities', 'μ_c': 'continuous-phase viscosity' } },
    ],
    lookFor: ['The two outlet compositions: they do not change with feed composition, only the split does.', 'The aqueous phase goes back to the rectifier feed and the organic phase to the drying column.'],
    courses: ['separations', 'thermo'],
    misconceptions: ["The two layers of a heteroazeotrope are not pure: each is saturated with the other liquid, so both outlets need further processing or recycling."],
    model: 'BioSTEAM\'s LLESettler with a rigorous liquid–liquid equilibrium (Dortmund UNIFAC) at 40 °C.',
  },
  centrifuge: {
    title: 'Decanter centrifuge',
    what: 'Separates suspended solids (or a second liquid) from a liquid by spinning, much faster than gravity settling.',
    how: 'A rotating bowl creates a centrifugal field hundreds to thousands of times gravity; solids settle against the bowl wall and a scroll conveys them out as a cake while the clarified liquid overflows. A three-phase or disc-stack machine also separates a light oil phase.',
    principles: ['Settling velocity scales with ω²r instead of g (Stokes\' law in a centrifugal field).', 'Sigma theory: capacity Q = v_g · Σ, with Σ the equivalent settling area of the machine.', 'Moisture of the cake sets how much water the dryer must evaporate.'],
    equations: [
      { label: 'Centrifugal settling velocity', plain: 'v = (Δρ · d² / (18 μ)) · ω² r', tex: 'v = \\frac{\\Delta\\rho\\,d^2}{18\\mu}\\,\\omega^2 r', symbols: { 'Δρ': 'density difference', d: 'particle size', 'μ': 'liquid viscosity', 'ω': 'angular speed (rad/s)', r: 'radius' } },
      { label: 'Sigma theory', plain: 'Q = v_g · Σ', symbols: { 'v_g': 'gravity settling velocity of the cut-size particle', 'Σ': 'equivalent area of the machine (m²)' } },
    ],
    lookFor: ['Solids go to the wet-cake outlet; the liquid (thin stillage or syrup) goes on.', 'The cake moisture fixes the dryer load.'],
    courses: ['separations', 'transport'],
    misconceptions: ["A centrifuge does not dry: it removes free liquid; the water bound in the cake still needs a dryer."],
    model: 'Fixed component splits and cake moisture; costed by volumetric flow.',
  },
  drum_dryer: {
    title: 'Rotary drum dryer',
    what: 'Dries the blend of wet distillers grains and syrup to DDGS (about 10 % moisture) so it can be stored and shipped as animal feed.',
    how: 'Hot gas from natural-gas combustion flows through a rotating, inclined drum in which flights lift and shower the solids. Water (and volatiles such as residual ethanol and acids) evaporates into the gas, which goes to the thermal oxidizer.',
    principles: ['Drying energy is dominated by the latent heat of the water evaporated.', 'Moisture content: wet basis (kg water / kg wet solid) versus dry basis (kg water / kg dry solid).', 'Psychrometry: the gas flow is set so the exhaust stays below saturation.'],
    equations: [
      { label: 'Water to evaporate (wet basis)', plain: 'ṁ_w = ṁ_s · (w_in/(1−w_in) − w_out/(1−w_out))', symbols: { 'ṁ_s': 'bone-dry solids flow', 'w_in, w_out': 'wet-basis moisture of feed and product' } },
      { label: 'Heat demand (approximate)', plain: 'Q ≈ ṁ_w · λ + sensible heats', symbols: { 'λ': 'latent heat of water (≈ 2,260 kJ/kg at 100 °C)' } },
    ],
    lookFor: ['The design "Evaporation" (kg/h of water) versus the natural gas burned.', 'The large air flow and the exhaust sent to the thermal oxidizer.'],
    courses: ['transport', 'balances', 'thermo'],
    misconceptions: ["Drying cost is not set by the product rate but by the water evaporated; dewatering before the dryer is the main lever."],
    model: 'BioSTEAM\'s DrumDryer: dries to a set moisture content, sizes the gas flow for a relative-humidity limit and burns natural gas for the heat; volatile organics are sent to the exhaust by fixed splits.',
  },
  thermal_oxidizer: {
    title: 'Thermal oxidizer',
    what: 'Burns the volatile organic compounds (ethanol, acids, odours) in the dryer exhaust before it is released, to meet air-emission permits.',
    how: 'The exhaust is held at high temperature (typically 760–980 °C) for about a second with excess air; supplemental natural gas keeps the flame temperature up. Regenerative units recover most of the heat in ceramic beds.',
    principles: ['Combustion stoichiometry and adiabatic flame temperature.', 'The "three Ts" of incineration: temperature, time, turbulence.'],
    equations: [
      { label: 'Combustion of ethanol', plain: 'C₂H₅OH + 3 O₂ → 2 CO₂ + 3 H₂O', symbols: {} },
    ],
    lookFor: ['The natural gas the oxidizer burns, and the exhaust flow (almost all of it the dryer gas).'],
    courses: ['balances', 'control'],
    misconceptions: ["A thermal oxidizer does not recover energy by default: without a heat-recovery section its fuel is a pure operating cost."],
    model: 'Adiabatic combustion with a fixed natural-gas use per kg of gas treated.',
  },
  mixer: {
    title: 'Mixing point',
    what: 'A pipe junction or small vessel where streams combine. It has no cost in the model, but it is where a balance closes: everything that enters leaves.',
    how: 'Streams mix adiabatically; the outlet temperature follows from the enthalpy balance.',
    principles: ['Mass balance: ṁ_out = Σ ṁ_in for every component.', 'Adiabatic mixing: H_out = Σ H_in.'],
    equations: [
      { label: 'Mass and energy balance', plain: 'ṁ_out = Σ ṁ_in ;  H_out = Σ H_in', symbols: { H: 'enthalpy flow (kJ/h)' } },
    ],
    lookFor: ['Sum the inlet mass flows and compare with the outlet.'],
    courses: ['balances'],
    misconceptions: ["Mixing streams at different temperatures does not average temperatures: it conserves enthalpy, so heat capacities and phase changes matter."],
  },
  splitter: {
    title: 'Stream splitter',
    what: 'Divides one stream into two with the same composition, temperature and pressure.',
    how: 'A tee with flow control. Only one degree of freedom: the split fraction.',
    principles: ['All outlets have the feed composition; only the flows differ.', 'One split fraction specifies the unit.'],
    equations: [{ label: 'Split', plain: 'ṁ₁ = s · ṁ_F ;  ṁ₂ = (1 − s) · ṁ_F', symbols: { s: 'split fraction to outlet 1' } }],
    lookFor: ['Compositions of both outlets are identical.'],
    courses: ['balances'],
    misconceptions: ['A splitter separates nothing; a separator changes compositions.'],
  },
  anaerobic_reactor: {
    title: 'Anaerobic reactor (internal-circulation, IC)',
    what: 'Converts dissolved organic matter (COD) in the wastewater into biogas (methane and CO₂) using anaerobic granular sludge.',
    how: 'Wastewater flows upward through a dense bed of microbial granules. Gas bubbles lift liquid to a top separator, and the liquid returns down an internal pipe (internal circulation), which mixes the bed without pumps.',
    principles: ['COD balance: COD removed = COD to methane + COD to new biomass.', 'Methane yield: 0.35 m³ CH₄ (STP) per kg COD removed, or 0.25 kg CH₄/kg COD.', 'Hydraulic residence time (HRT) versus solids residence time (SRT): granules keep SRT long.'],
    equations: [
      { label: 'Methane from COD', plain: 'ṁ_CH₄ ≈ 0.25 · (COD removed) (kg/kg)', symbols: { COD: 'chemical oxygen demand removed (kg O₂)' } },
      { label: 'Hydraulic residence time', plain: 'HRT = V / Q', symbols: { V: 'liquid volume', Q: 'wastewater flow' } },
    ],
    lookFor: ['HRT and SRT in the design results.', 'The biogas goes to the boiler as fuel.'],
    courses: ['reaction', 'balances'],
    misconceptions: ["Anaerobic treatment does not remove nutrients well: it converts organics to biogas, while nitrogen and phosphorus need other steps."],
    model: 'BioSTEAM high-rate wastewater treatment model (Li et al.): stoichiometric conversion of organics to biogas and sludge.',
  },
  membrane_bioreactor: {
    title: 'Anaerobic membrane bioreactor (AnMBR)',
    what: 'Continues the anaerobic digestion of the IC effluent and uses membranes to keep all the biomass in the reactor, giving a clear, solids-free permeate.',
    how: 'Submerged membrane modules filter the mixed liquor; the permeate is drawn through the membranes while biomass is retained. Membranes are cleaned periodically with hypochlorite and citric acid.',
    principles: ['Membrane flux J = Q/A; fouling raises the transmembrane pressure.', 'Biomass retention decouples SRT from HRT.'],
    equations: [{ label: 'Membrane flux', plain: 'J = Q_permeate / A_membrane', symbols: { J: 'flux (L/m²/h)', A: 'membrane area' } }],
    lookFor: ['Number of membrane modules and the cleaning chemicals among its feeds.'],
    courses: ['separations', 'reaction'],
    misconceptions: ["The membrane does not degrade anything: it retains the biomass so that the microbes, given time, can."],
    model: 'BioSTEAM high-rate WWT model (Li et al.).',
  },
  filter: {
    title: 'Aerobic polishing filter',
    what: 'A packed aerobic biofilter that removes the remaining organics from the anaerobic effluent before reverse osmosis.',
    how: 'Air and water flow through plastic packing covered by a biofilm of aerobic bacteria that oxidize the residual organics to CO₂ and biomass.',
    principles: ['Aerobic oxidation needs oxygen roughly equal to the COD removed (minus the COD of new biomass).', 'Biofilm processes retain biomass on a support.'],
    equations: [],
    lookFor: ['The air feed and the small biogas and vent flows.'],
    courses: ['reaction'],
    misconceptions: ["A biological filter is not a sieve: microbes on the media consume the dissolved organics."],
    model: 'BioSTEAM high-rate WWT model (Li et al.).',
  },
  belt_thickener: {
    title: 'Belt thickener and sludge centrifuge',
    what: 'Concentrates the wasted biological sludge so less water leaves with it.',
    how: 'Polymer-conditioned sludge drains by gravity on a moving porous belt (or is spun in a centrifuge); the filtrate returns to treatment.',
    principles: ['Solids balance: the solids that leave in the cake equal the solids fed minus those in the filtrate.'],
    equations: [{ label: 'Solids balance', plain: 'ṁ_F · x_F = ṁ_cake · x_cake + ṁ_filtrate · x_filtrate', symbols: { x: 'solids mass fraction' } }],
    lookFor: ['The sludge outlet and the recycle of the liquid back to the polishing filter.'],
    courses: ['balances', 'separations'],
    misconceptions: ["Thickening is not drying: it lifts sludge from about 1 % to a few percent solids before the centrifuge."],
  },
  reverse_osmosis: {
    title: 'Reverse osmosis',
    what: 'Pushes treated wastewater through a semipermeable membrane to produce clean water for reuse as process water, leaving a small brine stream.',
    how: 'A high-pressure pump raises the feed above its osmotic pressure; water permeates the polymer membrane while dissolved salts and organics are rejected into the concentrate (brine).',
    principles: ['Water flux is proportional to the net driving pressure, ΔP − Δπ.', 'Osmotic pressure of a dilute solution (van \'t Hoff).', 'Recovery = permeate / feed; higher recovery concentrates the brine and raises its osmotic pressure.'],
    equations: [
      { label: 'Water flux', plain: 'J_w = A_w · (ΔP − Δπ)', tex: 'J_w = A_w(\\Delta P - \\Delta\\pi)', symbols: { 'J_w': 'water flux', 'A_w': 'water permeability', 'ΔP': 'transmembrane pressure', 'Δπ': 'osmotic pressure difference' } },
      { label: 'van \'t Hoff osmotic pressure', plain: 'π = i · c · R · T', tex: '\\pi = i c R T', symbols: { i: 'number of ions per formula unit', c: 'molar concentration', R: 'gas constant', T: 'temperature' } },
      { label: 'Recovery', plain: 'r = Q_permeate / Q_feed', symbols: {} },
    ],
    lookFor: ['Permeate (RO_treated_water) versus brine flows: the water recovery is about 98.7 %.', 'Its electricity use and installed cost.'],
    courses: ['separations', 'transport'],
    misconceptions: ["Reverse osmosis is not filtration through pores: water dissolves into and diffuses through a dense membrane, driven by pressure above the osmotic pressure."],
    model: 'A fixed water recovery (98.7 %, from the NREL cellulosic-ethanol design) with a flow-based cost correlation; no membrane transport is computed.',
  },
  boiler_turbogenerator: {
    title: 'Boiler and turbogenerator (combined heat and power)',
    what: 'Burns fuels to raise high-pressure steam, expands it through a turbine to generate electricity, and supplies lower-pressure steam to the process heaters.',
    how: 'Fuel (wastewater biogas, cleaning residues and purchased natural gas) burns in the boiler; the steam drives a back-pressure or extraction turbine coupled to a generator, and part of it may be condensed after the turbine. Flue gas is cleaned (baghouse, lime for SO₂) and ash is disposed of.',
    principles: ['First-law efficiency: steam heat delivered = boiler efficiency × fuel heating value.', 'Rankine cycle: a turbine converts part of the steam\'s enthalpy drop into work.', 'Combined heat and power: generating electricity on the way down from boiler pressure to process-steam pressure is much more efficient than a condensing power plant.'],
    equations: [
      { label: 'Boiler energy balance', plain: 'Q_boiler = η_B · Σ ṁ_fuel · LHV', tex: 'Q_{boiler} = \\eta_B\\sum \\dot m_{fuel}\\,\\mathrm{LHV}', symbols: { 'η_B': 'boiler efficiency (0.80 in the model)', LHV: 'lower heating value of each fuel' } },
      { label: 'Electricity, as the model computes it', plain: 'W = η_TG · (Q_boiler − Q_process steam) ; turbine condenser duty = (1 − η_TG) · (Q_boiler − Q_process steam)', tex: 'W = \\eta_{TG}\\,(Q_{boiler} - Q_{steam})', symbols: { 'η_TG': 'turbogenerator efficiency (0.85 in the model)', 'Q_process steam': 'heat of all the steam the process heaters use' } },
      { label: 'Turbine work in a real CHP unit (not computed by the model)', plain: 'W = η_s · ṁ_steam · (h_in − h_out,s)', tex: 'W = \\eta_s\\,\\dot m\\,(h_{in}-h_{out,s})', symbols: { 'η_s': 'isentropic efficiency of the turbine', 'h_out,s': 'outlet enthalpy after an isentropic expansion to the extraction or exhaust pressure' } },
    ],
    lookFor: ['Negative power: the turbogenerator produces electricity (power overlay).', 'Net electricity of the plant is zero in every scenario: the model burns extra natural gas until the generator just covers the plant\'s demand.', 'It is the single most expensive item of installed equipment.'],
    courses: ['thermo', 'design'],
    misconceptions: ['Electricity from a back-pressure turbine is not free: extracting more power leaves less enthalpy in the process steam, so more fuel is burnt.', 'Zero net electricity here is not a design result: it is a modelling rule (the generator is forced to match the demand).'],
    model: 'BioSTEAM\'s BoilerTurbogenerator, with the rule "satisfy the system electricity demand": heat available to the turbine = 0.80 × Σ(fuel LHV) − heat of the process steam; electricity = 0.85 × that heat, and the other 15 % goes to a turbine condenser on cooling water. If the plant\'s own fuels give too little electricity, natural gas is added until electricity produced equals electricity consumed, so net electricity is zero by construction. Steam flow is the boiler heat divided by a fixed 39 kJ/mol. A real CHP plant is designed from steam conditions and turbine isentropic efficiency, and would usually import or export some power.',
  },
  cooling_tower: {
    title: 'Cooling tower',
    what: 'Rejects the plant\'s low-temperature heat to the atmosphere by evaporating a small fraction of the circulating cooling water.',
    how: 'Warm return water is sprayed over fill while fans draw air through; some water evaporates and cools the rest. Make-up water replaces evaporation, drift and blowdown (bled to keep dissolved solids in check).',
    principles: ['Evaporative cooling: latent heat of the evaporated water ≈ heat rejected.', 'Water balance: make-up = evaporation + blowdown + drift.', 'Cycles of concentration = make-up / blowdown (approximately).', 'The approach to wet-bulb temperature limits the cold-water temperature.'],
    equations: [
      { label: 'Evaporation (energy balance)', plain: 'ṁ_evap ≈ Q / λ', symbols: { Q: 'heat rejected (kJ/h)', 'λ': 'latent heat of water (≈ 2,400 kJ/kg near 35 °C)' } },
      { label: 'Rule of thumb', plain: 'evaporation ≈ 0.00085 · circulation · range(°F)  (≈ 1 % of circulation per 5.6 K of range)', symbols: {} },
      { label: 'Water balance', plain: 'make-up = evaporation + blowdown', symbols: {} },
    ],
    lookFor: ['Circulating flow (kmol/h) and the make-up, evaporation and blowdown streams.', 'Compare the evaporation with Q/λ.'],
    courses: ['balances', 'thermo', 'transport'],
    misconceptions: ["A cooling tower does not cool water below the air's wet-bulb temperature; that limits the supply temperature of cooling water."],
    model: 'BioSTEAM\'s CoolingTower sets evaporation to 1 % and blowdown to 0.1 % of the circulating water, independent of the temperature range. With BioSTEAM\'s cooling water (32 → 52 °C, a 19 K range) an energy balance gives about three times more evaporation, so the model understates make-up water.',
  },
  chiller: {
    title: 'Chilled-water package',
    what: 'A refrigeration plant that produces chilled water (about 7 °C) for duties below the cooling-water temperature: here the mash cooler before fermentation, the fermentors, the air compressor, the anaerobic digester and the ethanol product condenser, among others.',
    how: 'A vapor-compression refrigeration cycle: the evaporator chills the water, the compressor lifts the refrigerant, and the condenser rejects the heat plus the compressor work to cooling water.',
    principles: ['Coefficient of performance COP = Q_cold / W.', 'Carnot limit COP_max = T_cold / (T_hot − T_cold).', 'Heat rejected to cooling water = Q_cold + W.'],
    equations: [
      { label: 'Coefficient of performance', plain: 'COP = Q_cold / W', symbols: { 'Q_cold': 'chilled-water duty', W: 'compressor power' } },
      { label: 'Carnot COP', plain: 'COP_Carnot = T_L / (T_H − T_L)', symbols: { 'T_L, T_H': 'absolute temperatures of the cold and hot reservoirs (K)' } },
    ],
    lookFor: ['Its electricity use relative to its duty (the COP).', 'Which units need chilled water and why.'],
    courses: ['thermo', 'design'],
    misconceptions: ["A chiller does not destroy heat: it pumps heat to the cooling tower and adds its compressor work to it."],
  },
  heat_exchanger_network: {
    title: 'Heat exchanger network',
    what: 'Process-to-process heat exchangers that recover heat from hot streams (column condensers, hot stillage) into cold streams (column reboilers, feeds), cutting steam and cooling-water use.',
    how: 'Pinch analysis builds hot and cold composite curves of all streams; their closest approach (ΔT_min) is the pinch. Heat is never transferred across the pinch; matches are designed outward from it to reach the minimum utility targets.',
    principles: ['Minimum utility targets from the problem table or composite curves.', 'The three pinch rules: no heat transfer across the pinch, no cold utility above it, no hot utility below it.', 'A smaller ΔT_min saves energy but needs more area.'],
    equations: [
      { label: 'Energy targets', plain: 'Q_H,min − Q_C,min = Σ Q_cold streams − Σ Q_hot streams', symbols: { 'Q_H,min, Q_C,min': 'minimum hot and cold utility' } },
    ],
    lookFor: ['Its heat-utility entries carry the opposite sign to normal use (negative steam, positive cooling water): they are the savings credited to the rest of the plant.', 'Installed cost of the recovered-heat exchangers.'],
    courses: ['thermo', 'design'],
    misconceptions: ["Recovering all of the heat is not the economic optimum: a smaller minimum approach saves utilities but needs more exchanger area."],
    model: 'hensmith HeatExchangerNetwork: pinch analysis on the heat utilities of the whole system at ΔT_min = 5 K, synthesis at the minimum energy requirement; a few units (the molecular-sieve superheater and the product condensers among them) are excluded.',
  },
  process_water_center: {
    title: 'Process water center',
    what: 'Collects recycled water (RO permeate, recovered column bottoms) and fresh make-up water and distributes process water to the users.',
    how: 'Tanks and pumps; make-up water is bought only for the shortfall between demand and recycled supply.',
    principles: ['Plant water balance: make-up = demand − recycle.'],
    equations: [{ label: 'Make-up', plain: 'ṁ_makeup = Σ ṁ_demand − Σ ṁ_recycled', symbols: {} }],
    lookFor: ['How small the fresh make-up is compared with the process water recycled.'],
    courses: ['balances'],
    misconceptions: ["Recycled water is not free: treating it costs energy and chemicals, and dissolved solids build up unless some is purged."],
  },
  cip_package: {
    title: 'Clean-in-place (CIP) system',
    what: 'Tanks, pumps and spray devices that clean fermentors and piping between batches with hot caustic, acid and rinse water, without dismantling equipment.',
    how: 'Cleaning solutions circulate through spray balls in each vessel in a programmed sequence. Batch fermentors need cleaning every cycle to limit bacterial contamination.',
    principles: ['Contamination control is part of fermentation design: dead time for cleaning is included in the batch cycle.'],
    equations: [],
    lookFor: ['It is costed as a facility scaled to plant size.'],
    courses: ['control', 'design'],
    misconceptions: ["Cleaning time is not dead time to ignore: it lengthens every batch cycle and so enlarges the fermentors."],
  },
  air_package: {
    title: 'Plant and instrument air',
    what: 'Compressors, dryers and receivers that supply dry compressed air to pneumatic valves and instruments and for general plant use.',
    how: 'Air is compressed, cooled, dried to a low dew point and stored in a receiver that buffers demand.',
    principles: ['Instrument air must be dry and oil-free; loss of instrument air drives valves to their fail-safe positions.'],
    equations: [],
    lookFor: ['A facility scaled to plant size; separate from the fermentor aeration compressor.'],
    courses: ['control'],
    misconceptions: ["Instrument air is not the fermentation air: it is a small, dry, oil-free supply for valves and instruments."],
  },
  fire_water_tank: {
    title: 'Fire-water tank',
    what: 'A dedicated reserve of water and pumps for firefighting; required in any plant storing flammable liquids such as ethanol and isobutanol.',
    how: 'Kept full and isolated from process use; sized for a design fire flow over a set duration.',
    principles: ['Safety systems are part of capital cost even though they never run in normal operation.'],
    equations: [],
    lookFor: ['Sized from the corn feed rate in this model.'],
    courses: ['control', 'design'],
    misconceptions: ["Safety equipment is not optional cost: codes set its size whatever the process economics."],
  },
  biogas_upgrading: {
    title: 'Biogas upgrading',
    what: 'Can purify biogas to renewable natural gas (removing CO₂ and H₂S) for sale; otherwise the biogas is burned on site.',
    how: 'Membranes, water scrubbing or pressure-swing adsorption remove CO₂.',
    principles: ['Selling RNG versus burning biogas for steam is an economic choice.'],
    equations: [],
    lookFor: ['In this model the upgraded fraction is zero: all biogas goes to the boiler.'],
    courses: ['design'],
    misconceptions: ["Upgrading biogas is not always better: burning it on site avoids the upgrading cost and displaces purchased natural gas."],
  },
  generic: {
    title: 'Process unit',
    what: 'A unit of the flowsheet without a dedicated 3D model.',
    how: 'See the unit\'s role and its design results.',
    principles: ['Every unit obeys a mass balance and an energy balance.'],
    equations: [],
    lookFor: ['Inlet and outlet flows in the stream table.'],
    courses: ['balances'],
    misconceptions: ["A unit drawn as a simple box is not unimportant: it is costed and balanced like any other unit."],
  },
};

// ---------------------------------------------------------------- units
export const UNIT_INFO = {
  // ---- feedstock acquisition and handling -------------------------------
  MH101: {
    role: 'Receives shelled corn, the only feedstock, and sets the plant throughput.',
    notes: [
      'The plant processes {{stream.corn.F_mass | t/h | 1f}} t/h of corn ({{stream.corn.F_mass | kt/y | 0f}} kt per year at {{meta.operating_hours | 0f}} operating hours). Every other flow scales with this number.',
      'At {{stream.corn.price | 0.3f}} $/kg the corn costs {{stream.corn.cost | M$/y | 1f}} M$ per year, the largest single operating cost of the plant.',
      'Corn as fed is {{stream.corn.massfrac.Starch | %}} starch and {{stream.corn.massfrac.Water | %}} water by mass; the starch is what the yeast eventually ferments.',
    ],
  },
  V102: {
    role: 'Corn storage silos: about ten days of corn between deliveries and the continuous mill.',
    notes: ['Hold-up {{unit.V102.design.Residence time | 0f}} h ({{unit.V102.design.Total volume | 0f}} m³ in total).'],
  },
  MH103: {
    role: 'Cleans the corn; the small reject stream (s4) goes to the boiler as fuel through M510.',
    notes: ['Rejects {{stream.s4.F_mass | 0f}} kg/h (0.3 % of the corn) to the boiler.'],
  },
  M104: {
    role: 'Hammer mill: grinds the cleaned corn to meal.',
    notes: ['Draws {{unit.M104.power | 0f}} kW of electricity, a fixed amount per tonne in the model.'],
  },
  V105: { role: 'Surge bin for milled corn between the mill and the hopper.' },
  W106: { role: 'Hopper that feeds milled corn to the weigh tank.' },
  V107: { role: 'Weigh tank that meters milled corn into the slurry mix tank.' },
  V303: { role: 'Ammonia storage; ammonia supplies nitrogen for yeast growth.' },
  P304: { role: 'Doses ammonia from V303.' },
  V301: { role: 'α-amylase storage tank (two weeks of supply).' },
  P302: { role: 'Doses α-amylase into the slurry mix tank.' },
  V305: { role: 'Lime hopper: lime adjusts slurry pH for α-amylase.' },
  V307: {
    role: 'Slurry mix tank: milled corn, recycled process water, α-amylase, ammonia and lime are blended to a pumpable slurry of fixed solids content.',
    notes: [
      'Recycled process water ({{stream.recycled_process_water.F_mass | t/h | 1f}} t/h) is set so that dry corn solids are about 31 % of the slurry mass; the slurry leaves at {{stream.s14.F_mass | t/h | 1f}} t/h.',
      'In the standard dry-grind design part of the thin stillage (backset) is also returned here; in this flowsheet that "backwater" goes to wastewater treatment instead, so the slurry water is all process water.',
    ],
  },
  P311: {
    role: 'Slurry pump: raises the slurry to 20 bar ahead of the jet cooker.',
    notes: ['It raises the slurry from {{unit.P311.extra.P_in | bar | 2f}} to {{unit.P311.extra.P_out | bar | 0f}} bar at {{unit.P311.design.Flow rate | m3h_from_gpm | 0f}} m³/h: an ideal power of {{unit.P311.design.Ideal power | kW_from_hp | 0f}} kW, and {{unit.P311.power | 0f}} kW of electricity at a pump efficiency of {{unit.P311.design.Efficiency | %0}}.'],
  },
  E313: {
    role: 'Jet cooker: live steam is injected into the slurry to gelatinize the starch.',
    notes: [
      'The cooker condenses {{stream.steam.F_mass | t/h | 1f}} t/h of purchased high-pressure steam into {{stream.s15.F_mass | t/h | 1f}} t/h of slurry, heating it from {{stream.s15.T | C | 0f}} °C to {{stream.s18.T | C | 0f}} °C. The steam becomes part of the mash: the outlet is heavier by exactly the steam flow.',
      'This set point is inherited from the corn base model and is hotter than the 105–150 °C of industrial jet cookers; the steam (bought at {{stream.steam.price | 0.4f}} $/kg) costs {{stream.steam.cost | M$/y | 1f}} M$ per year. It is a good example of how one default parameter can carry a large operating cost.',
      'The steam is a purchased stream, not a boiler utility, so this duty does not appear in the boiler or the heat exchanger network.',
      'Model artefact: the outlet is set to half the steam pressure ({{stream.s18.P | bar | 2f}} bar) and kept liquid at {{stream.s18.T | C | 0f}} °C, but water boils at about 19 bar at 210 °C. A real cooker holds the mash above its saturation pressure (in a hold tube) and flashes it afterwards; this outlet would partly flash at the model\'s pressure.',
    ],
  },
  V314: { role: 'Cooked-slurry surge tank: a few minutes of hold-up after the jet cooker.' },
  P308: { role: 'Pumps the cooked slurry to the liquefaction cooler HX101.' },
  HX101: {
    role: 'Cools the cooked slurry to 87 °C, the liquefaction temperature.',
    notes: ['Removes {{unit.HX101.duty | abs | MW | 1f}} MW. In the corn base design this heat went to the incoming slurry through a process-to-process exchanger (E312); here those exchangers were removed and the heat exchanger network decides what to recover.'],
  },
  V310: {
    role: 'Liquefaction tank: α-amylase breaks gelatinized starch into dextrins at 87 °C.',
    notes: [
      'Residence time {{unit.V310.design.Residence time | 1f}} h in {{unit.V310.design.Total volume | 0f}} m³.',
      'Model idealisation: the corn model converts the starch straight to glucose here (Starch + H₂O → Glucose, at a set yield), lumping liquefaction and saccharification; the saccharification tank V321 only adds residence time. In reality α-amylase makes dextrins and glucoamylase makes the glucose.',
      'Glucose leaving liquefaction: {{stream.s22.comp.Glucose | t/h | 1f}} t/h.',
    ],
  },
  V317: { role: 'Glucoamylase storage tank.' },
  P318: { role: 'Doses glucoamylase into the saccharification tank.' },
  V319: { role: 'Sulfuric acid storage tank.' },
  P320: { role: 'Doses sulfuric acid to lower the pH for glucoamylase.' },
  V321: {
    role: 'Saccharification tank: glucoamylase and acid are added to the liquefied mash before it is cooled for fermentation.',
    notes: ['Short residence time ({{unit.V321.design.Residence time | 2f}} h): in the model the glucose is already formed in V310, so this tank adds volume and cost but no conversion.'],
  },
  P322: { role: 'Pumps the saccharified mash to the fermentation cooler E402.' },
  E402: {
    role: 'Cools the saccharified mash to 32.2 °C, the fermentation temperature.',
    notes: ['Duty {{unit.E402.duty | abs | MW | 1f}} MW on area {{unit.E402.design.Area | m2_from_ft2 | 0f}} m² (U = {{unit.E402.design.Overall heat transfer coefficient | 2f}} kW/m²/K, ΔT_lm = {{unit.E402.design.Log-mean temperature difference | 1f}} K).'],
  },

  // ---- sugar solution preparation ---------------------------------------
  S301: {
    role: 'Splits the saccharified mash between the initial-feed train (F301) and the spike-feed train (F302) of the fed-batch fermentor.',
    notes: [
      'In this scenario {{stream.fermentation_initial_feed.F_mass | t/h | 1f}} t/h go to the initial charge and {{stream.fermentation_spike.F_mass | t/h | 1f}} t/h to the spike feed.',
      'The split is not a free design choice: the fed-batch specification re-solves it on every simulation so that the spike train delivers exactly the glucose the kinetic model added in spikes.',
    ],
  },
  F301: {
    role: 'Initial-feed multiple-effect evaporator: concentrates the initial charge when the strategy needs more glucose than the mash contains.',
    notes: [
      'It evaporates {{stream.F301_g.F_mass | 0f}} kg/h of water in this scenario.',
      { when: 'batch', text: 'In a batch strategy whose target exceeds the mash glucose concentration, this evaporator does the concentrating.' },
    ],
  },
  F301_P0: { role: 'Pumps the concentrated initial feed to the dilution mixer M301.' },
  F301_P1: { role: 'Pumps the initial-feed evaporator condensate out; this outlet is not routed to treatment in the flowsheet (it is zero when F301 does not evaporate).' },
  M301: {
    role: 'Adds dilution water to the initial feed so the fermentor starts at the target glucose concentration.',
    notes: ['Adds {{stream.dilution_water_1.F_mass | 0f}} kg/h of water. Evaporate-then-dilute lets one specification hit any target: F301 removes water if the mash is too dilute, M301 adds it if too concentrated.'],
  },
  H301: { role: 'Brings the initial feed to 32 °C before it enters the fermentor.' },
  F302: {
    role: 'Spike-feed multiple-effect evaporator: concentrates the glucose that is fed in spikes toward the spike concentration.',
    notes: [
      { when: 'spikeEvaporation', text: 'Evaporates {{stream.F302_g.F_mass | t/h | 1f}} t/h of water using {{unit.F302.extra.steam_duty | MW | 1f}} MW of low-pressure steam ({{unit.F302.hu.low_pressure_steam.flow | 0f}} kmol/h).' },
      'The evaporator exists because a concentrated spike adds little volume: each spike raises the broth volume by ΔV/V = (S_target − S)/(S_feed − S_target), so the richer the feed, the smaller the vessel.',
    ],
  },
  F302_P0: { role: 'Pumps the concentrated spike feed to the dilution mixer M302.' },
  F302_P1: { role: 'Pumps the spike-feed evaporator condensate to the wastewater mixer M501.' },
  M302: { role: 'Dilutes the spike feed to the spike concentration when the evaporator overshoots.' },
  H302: { role: 'Brings the spike feed to 32 °C before it enters the fermentor.' },

  // ---- fermentation -------------------------------------------------------
  K330: {
    role: 'Air compressor for the aerobic stage of the fermentation.',
    notes: [
      'It compresses {{stream.atmospheric_air.F_mol | 2f}} kmol/h of air (twice the stoichiometric oxygen demand of the aerobic stage, a safety factor of 2) to {{stream.pressurized_air.P | bar | 0f}} bar.',
      'Ideal isothermal work {{unit.K330.design.Ideal power | 0f}} kW; with a compressor efficiency of 0.6 and a motor efficiency of {{unit.K330.design.Driver efficiency | 2f}} it draws {{unit.K330.power | 0f}} kW. The compression heat is removed with chilled water.',
      'Teaching point: the discharge pressure is a default of the fermentation-section factory and is far above what a sparger needs (the hydrostatic head of a 10–15 m broth column is about 1–1.5 bar); the valve V330 then throttles the air back to 1 atm. Work grows with ln(P₂/P₁), so a realistic 2–3 bar discharge would need roughly a fifth of this power.',
    ],
  },
  V330: {
    role: 'Let-down valve: throttles the compressed air to fermentor pressure.',
    notes: ['Pressure drops from {{stream.pressurized_air.P | bar | 0f}} bar to {{stream.s84.P | bar | 2f}} bar at constant enthalpy. The model treats air as an ideal gas, whose enthalpy does not depend on pressure, so the temperature is unchanged ({{stream.pressurized_air.T | C | 1f}} → {{stream.s84.T | C | 1f}} °C). Real air throttled over such a drop would cool by tens of kelvin (Joule–Thomson effect).'],
  },
  V403: { role: 'Yeast tank: holds the yeast inoculum.' },
  P404: { role: 'Pumps the yeast inoculum to the fermentors.' },
  V406: {
    role: 'Fed-batch fermentors: yeast converts glucose into ethanol (and isobutanol, if engineered), CO₂ and biomass; the heart of the plant and the only unit driven by a kinetic model.',
    notes: [
      '{{unit.V406.design.Number of reactors | 0f}} vessels of {{unit.V406.design.Reactor volume | 0f}} m³ each, cycling every {{unit.V406.design.Batch time | 1f}} h (reaction, 3 h cleaning, and loading).',
      'This batch reaches {{fermentation.results.ethanol_titer | 1f}} g/L ethanol and {{fermentation.results.isobutanol_titer | 1f}} g/L isobutanol (per litre of water) in τ = {{fermentation.results.tau | 1f}} h. Ethanol yield: {{fermentation.results.ethanol_yield | 3f}} g per g of glucose added, against the theoretical 0.511 g/g.',
      'Titer, rate and yield are outputs here, not inputs: they come from the strain\'s kinetics and the feeding policy, and they size everything downstream. The beer column boils the whole broth, so a lower titer means more water to heat per kilogram of product.',
      'Two-stage aeration: air is supplied only until the yeast reaches 5 g/L (or 25 h), ending at {{fermentation.events.aeration_end | 1f}} h. The short aerobic stage builds biomass quickly by respiration; the long anaerobic stage turns sugar into alcohol instead of CO₂ and more cells.',
      { when: 'fedBatch', text: 'Fed-batch: the batch {{fermentation.spike_summary}}. A spike restores the glucose to {{feeding.target_conc | 0f}} g/L when it falls to {{feeding.threshold_conc | 0f}} g/L. In this model the spikes are about sugar and volume: a {{kinetics.spike.feed_conc | 0f}} g/L feed adds sugar after the yeast has grown with little extra volume, so more sugar is fermented per litre of vessel. The kinetic model has no substrate or osmotic inhibition (glycolysis does not slow at high sugar), so it does not capture the real-world reason plants stage sugar: very high initial sugar stresses yeast osmotically.' },
      { when: 'batch', text: 'This scenario runs as a plain batch: all glucose is charged at the start ({{feeding.target_conc | 0f}} g/L).' },
      { when: 'fermentorCooled', text: 'Heat: the fermentation releases {{unit.V406.design.Reactor duty | abs | MW | 1f}} MW. Because the broth is at 32 °C, below BioSTEAM\'s cooling-water supply temperature (32.2 °C), chilled water is used, and the chiller\'s electricity is part of the fermentation cost.' },
      { when: 'fermentorHeated', text: 'Heat: in this scenario V406 books a net heating duty of {{unit.V406.design.Reactor duty | MW | 1f}} MW, as low-pressure steam. Real fermentation releases heat. The sign is a model artifact: {{scenario.mass_balance.unit_residuals.V406 | t/h | 1f}} t/h of the mass fed (consumed sugar) is not mapped to any outlet chemical, so its large negative heat of formation drops out of the energy balance. Read this duty with care.' },
    ],
  },
  P406: { role: 'Pumps the fermentation effluent (beer) out of the fermentors.' },
  MX: { role: 'Pass-through mixer kept from the corn base flowsheet (beer path).' },
  P407: { role: 'Pumps the beer to the beer well V412.' },
  V412: {
    role: 'Beer well: a 4-hour buffer between the batch fermentors and the continuous distillation.',
    notes: ['Volume {{unit.V412.design.Total volume | 0f}} m³. Without it, emptying one fermentor would surge the beer column.'],
  },
  PX: { role: 'Pumps beer from the beer well.' },
  P301: { role: 'Beer feed pump to the separation train (via MX8).' },
  V409: {
    role: 'Vent scrubber: washes ethanol and isobutanol out of the fermentation CO₂ with water; the bottoms are recycled to the beer.',
    notes: [
      'It treats {{stream.fermentation_vent.F_mass | t/h | 1f}} t/h of vent gas with {{stream.scrubber_water.F_mass | t/h | 1f}} t/h of water and recovers {{stream.s42.comp.Ethanol | 0f}} kg/h of ethanol and {{stream.s42.comp.Isobutanol | 0f}} kg/h of isobutanol.',
      'Wash water is set at a molar liquid-to-gas ratio of 2 on the non-condensable gas. Derivation (from the flowsheet comments): for isobutanol, the harder alcohol to absorb, m = γ∞·P_sat/P ≈ 42.4 × 2.39 kPa / 101.3 kPa ≈ 1.0, so L/G = 2 gives an absorption factor A = 2; the Kremser equation then gives 99.2 % capture with 6 equilibrium stages.',
      'The model captures 100 % of the alcohols (an idealisation that the Kremser estimate makes defensible). The corn base model used about 50 % more water; every extra kilogram of wash water is later boiled in the beer column.',
    ],
  },
  P410: { role: 'Pumps the scrubber bottoms to MX8, where they rejoin the beer.' },
  MX8: {
    role: 'Joins the beer and the vent-scrubber bottoms into the separation feed.',
    notes: ['Separation feed: {{stream.broth_with_scrubber_recycle.F_mass | t/h | 1f}} t/h containing {{stream.broth_with_scrubber_recycle.massfrac.Ethanol | %}} ethanol and {{stream.broth_with_scrubber_recycle.massfrac.Isobutanol | %2}} isobutanol by mass.'],
  },

  // ---- separations: gate and integrated train ---------------------------
  S201: {
    role: 'Gating splitter between the two separation trains; in every shipped scenario it sends all broth to the integrated ethanol–isobutanol train.',
  },
  D201: {
    role: 'Beer column: strips both alcohols out of the whole broth; the solids, protein, oil and most of the water leave at the bottom as whole stillage.',
    notes: [
      'Feed {{stream.S201_to_IBO_EtOH.F_mass | t/h | 1f}} t/h at {{stream.S201_to_IBO_EtOH.massfrac.Ethanol | %}} ethanol. Distillate {{stream.D101_distillate.F_mass | t/h | 1f}} t/h at {{stream.D101_distillate.massfrac.Ethanol | %}} ethanol.',
      'Reboiler: {{unit.D201.extra.reboiler_duty | MW | 1f}} MW of low-pressure steam for {{stream.D101_distillate.comp.Ethanol | t/h | 1f}} t/h of ethanol taken overhead. The column boils water out of the whole broth, so the duty per kilogram of product falls roughly as 1/titer: titer, set in the fermentor, sets the biggest steam bill of the plant.',
      '{{unit.D201.design.Theoretical stages | 0f}} theoretical stages ({{unit.D201.design.Actual stages | 0f}} actual trays), reflux ratio {{unit.D201.design.Reflux | 2f}} (minimum {{unit.D201.design.Minimum reflux | 2f}}), diameter {{unit.D201.design.Diameter | m_from_ft | 2f}} m, height {{unit.D201.design.Height | m_from_ft | 1f}} m.',
      { when: 'isobutanol', text: 'With isobutanol in the beer the keys are isobutanol and water: dilute isobutanol is even more volatile than ethanol (relative volatility to water ≈ 26 versus ≈ 13, because its activity coefficient in water is ≈ 50), so both alcohols go overhead. The distillate is held at 25 mol % isobutanol on a key basis, below the 32.6 mol % heteroazeotrope, so the column works on one side of it.' },
      { when: 'ethanolOnly', text: 'With no isobutanol the column runs as a plain ethanol–water beer column. The distillate carries enough water that the rectifier feed stays at or below 55 mol % ethanol on a key basis.' },
    ],
  },
  M201: {
    role: 'Rectifier feed mixer: beer-column distillate + molecular-sieve regenerate + decanter aqueous phase.',
    notes: [
      { when: 'isobutanol', text: 'Two recycles return here, the sieve regenerate and the decanter aqueous layer; the rectifier bottoms are their only water exit.' },
      { when: 'ethanolOnly', text: 'One recycle returns here, the sieve regenerate; the decanter is idle. The rectifier bottoms are its water exit.' },
      { when: 'rectifierFeedUnflashed', text: 'Simulation artefact: the mixed stream (s87) is reported as liquid at {{stream.s87.T | C | 1f}} °C and {{stream.s87.P | bar | 2f}} bar, above the bubble point of this water–alcohol mixture at that pressure (water alone boils at 100 °C). The mixer conserves enthalpy but does not flash its outlet, so the stream keeps a liquid label and gets the temperature a liquid with that enthalpy would have. Physically it would be partly vapour; in a real plant the recycles would be condensed, or the mixture fed to the rectifier as a two-phase feed.' },
    ],
  },
  D202: {
    role: 'Ethanol rectifier: concentrates ethanol overhead to below the ethanol–water azeotrope; water (and, in the model, all isobutanol) leave at the bottom.',
    notes: [
      'Distillate vapor {{stream.D102_distillate.F_mass | t/h | 1f}} t/h at {{stream.D102_distillate.molfrac.Ethanol | %}} ethanol (mole basis) — deliberately below the ethanol–water azeotrope (about 89 mol % at 1 atm), which distillation cannot pass.',
      'Reflux {{unit.D202.design.Reflux | 2f}} = 1.2 × {{unit.D202.design.Minimum reflux | 2f}}. BioSTEAM takes the minimum reflux where the q-line meets the equilibrium curve and raises it to an enforced floor of 1.2 set in the flowsheet; that floor is a modelling rule. The ethanol–water curve has a tangent pinch near the top: the distillation lab\'s pinch check computes the true minimum reflux from it, and it lies below the floor, so the column actually runs further above its true minimum than the factor 1.2 suggests.',
      '{{unit.D202.design.Theoretical stages | 0f}} theoretical stages, {{unit.D202.design.Actual stages | 0f}} trays; steam {{unit.D202.extra.reboiler_duty | MW | 1f}} MW, condenser {{unit.D202.extra.condenser_duty | abs | MW | 1f}} MW (partial condenser: only the reflux is condensed).',
      { when: 'isobutanol', text: 'Model idealisation: isobutanol is a non-key here, and BioSTEAM sends non-keys entirely to the distillate or the bottoms by boiling point, so all of it ({{stream.D102_bottoms.comp.Isobutanol | t/h | 2f}} t/h) leaves in the bottoms. In a real rectifier it would not: in water-rich liquid isobutanol is far more volatile than water (α ≈ 26–30), while near the ethanol-rich top it is less volatile than ethanol. It therefore accumulates on the middle trays, which is why real beer stills take fusel-oil side draws, decant them and return the water.' },
    ],
  },
  H201: {
    role: 'Superheats the rectifier vapor before the molecular sieves (heat only, outside the heat exchanger network).',
  },
  U201: {
    role: 'Molecular sieves: adsorb the remaining water from the ethanol vapor to make fuel-grade ethanol; the water-rich regenerate returns to the rectifier.',
    notes: [
      'Feed {{stream.s88.F_mass | t/h | 1f}} t/h; dry product {{stream.MS201_ethanol_rich.F_mass | t/h | 1f}} t/h at {{stream.MS201_ethanol_rich.massfrac.Ethanol | %}} ethanol; regenerate {{stream.MS201_water_rich.F_mass | t/h | 1f}} t/h recycled to M201.',
      'The sieve is needed because the rectifier cannot pass the azeotrope. A large regenerate recycle (here {{stream.MS201_water_rich.massfrac.Ethanol | %0}} ethanol) is the price of pressure-swing regeneration with product vapor.',
      'Installed cost {{unit.U201.installed_cost | M$ | 1f}} M$: one of the most expensive items of the recovery train.',
    ],
  },
  H202: {
    role: 'Condenses and cools the dry ethanol vapor to 32 °C (kept out of the heat exchanger network).',
  },
  D203: {
    role: 'Isobutanol stripper: re-concentrates isobutanol from the rectifier bottoms toward the heteroazeotrope; its bottoms are nearly pure water, reused as process water.',
    notes: [
      { when: 'isobutanol', text: 'Feed {{stream.D102_bottoms.F_mass | t/h | 1f}} t/h at {{stream.D102_bottoms.massfrac.Isobutanol | %}} isobutanol; distillate {{stream.D103_distillate.F_mass | t/h | 2f}} t/h at {{stream.D103_distillate.molfrac.Isobutanol | %}} isobutanol (mole basis), held below the 32.6 mol % azeotrope; steam {{unit.D203.extra.reboiler_duty | MW | 1f}} MW.' },
      { when: 'isobutanol', text: 'Bottoms ({{stream.D103_bottoms.F_mass | t/h | 1f}} t/h) go to the process water center, not to wastewater treatment.' },
    ],
    inactive: 'No isobutanol in this scenario: the stripper is bypassed (no duty, no cost) and the rectifier bottoms pass straight to the process water center.',
  },
  M202: {
    role: 'Decanter feed mixer: stripper overhead + drying-column overhead (both near the heteroazeotrope).',
    inactive: 'No isobutanol in this scenario.',
  },
  H203: {
    role: 'Cools the combined overheads to 40 °C for decanting; liquid–liquid solubility depends on temperature.',
    inactive: 'No isobutanol in this scenario.',
  },
  U202: {
    role: 'Decanter: the condensed heteroazeotrope splits into an isobutanol-rich organic layer (to the drying column) and a water-rich layer (back to the rectifier).',
    notes: [
      { when: 'isobutanol', text: 'Organic layer {{stream.S301_organic.F_mass | 0f}} kg/h at {{stream.S301_organic.massfrac.Isobutanol | %}} isobutanol; aqueous layer {{stream.S301_aqueous.F_mass | 0f}} kg/h at {{stream.S301_aqueous.massfrac.Isobutanol | %}} isobutanol.' },
      'Why it works: isobutanol and water are only partly miscible. Their minimum-boiling azeotrope (about 90 °C, 32.6 mol % isobutanol) condenses into two liquids, so the decanter jumps across the azeotrope that no column can cross. Each layer then lies on a different side of it, and each is distilled toward the pure component on its side.',
    ],
    inactive: 'No isobutanol in this scenario.',
  },
  D204: {
    role: 'Drying column: on the isobutanol-rich side of the azeotrope water is the light key, so dry isobutanol leaves at the bottom and the azeotropic overhead returns to the decanter.',
    notes: [
      { when: 'isobutanol', text: 'Product (bottoms) {{stream.D104_bottoms.F_mass | 0f}} kg/h at {{stream.D104_bottoms.massfrac.Isobutanol | %2}} isobutanol; overhead {{stream.D104_distillate.F_mass | 0f}} kg/h recycled; steam {{unit.D204.extra.reboiler_duty | MW | 2f}} MW.' },
      'The decanter plus the two columns form the classic heterogeneous-azeotropic scheme (the same one used to dry n-butanol): no entrainer or solvent is added.',
    ],
    inactive: 'No isobutanol in this scenario.',
  },
  H204: {
    role: 'Cools the dry isobutanol product to 32 °C before storage.',
    inactive: 'No isobutanol in this scenario.',
  },
  V514: {
    role: 'Isobutanol product tank (one week of storage).',
    notes: [{ when: 'isobutanol', text: 'Product {{stream.isobutanol.F_mass | t/h | 2f}} t/h at {{stream.isobutanol.massfrac.Isobutanol | %2}} isobutanol, sold at a purity-adjusted price based on {{tea.prices.isobutanol | 2f}} $/kg.' }],
    inactive: 'Empty: no isobutanol in this scenario (zero size and cost).',
  },
  MX7: { role: 'Joins the stillage of both separation trains for the DDGS train.' },

  // ---- ethanol-primary train (idle in every shipped scenario) -----------
  P201: { role: 'Feed pump of the alternative ethanol-primary train (idle: S201 sends all broth to the integrated train).' },
  D205: { role: 'Beer column of the alternative ethanol-primary train (stock corn-ethanol design; idle in every shipped scenario).' },
  P202: { role: 'Stillage pump of the alternative ethanol-primary train (idle).' },
  M203: { role: 'Rectifier feed mixer of the alternative ethanol-primary train (idle).' },
  D206: { role: 'Rectifier of the alternative ethanol-primary train (idle). In that train isobutanol would be lost with the rectifier bottoms, too dilute to decant.' },
  H205: { role: 'Sieve superheater of the alternative ethanol-primary train (idle).' },
  U203: { role: 'Molecular sieve of the alternative ethanol-primary train (idle).' },
  P203: { role: 'Rectifier-bottoms pump of the alternative ethanol-primary train; that stream would go to wastewater treatment (idle).' },
  H206: { role: 'Ethanol condenser of the alternative ethanol-primary train (idle).' },

  // ---- ethanol product ---------------------------------------------------
  V511: { role: 'Ethanol day tank (12 h).' },
  P512: { role: 'Pumps ethanol from the day tank to the denaturant blender.' },
  V509: { role: 'Denaturant (gasoline-like octane) storage.' },
  P510: { role: 'Doses denaturant.' },
  MX4: {
    role: 'Blends 4.345 wt % denaturant into the ethanol, as fuel-ethanol rules require (denatured ethanol is not drinkable and is taxed as fuel).',
  },
  V513: {
    role: 'Fuel-ethanol product tank (about a week of production).',
    notes: [
      'Product {{stream.ethanol.F_mass | t/h | 2f}} t/h ({{stream.ethanol.F_mass | kt/y | 0f}} kt per year) at {{stream.ethanol.massfrac.Ethanol | %}} ethanol; the rest is denaturant and a little water.',
      'Installed cost {{unit.V513.installed_cost | M$ | 2f}} M$.',
    ],
  },

  // ---- DDGS recovery ------------------------------------------------------
  H601: {
    role: 'Cools the whole stillage to 87 °C before the centrifuges.',
    notes: ['Duty {{unit.H601.duty | abs | MW | 1f}} MW: hot stillage is one of the heat sources the heat exchanger network can use.'],
  },
  V601: { role: 'Whole-stillage tank ahead of the centrifuges.' },
  P602: { role: 'Pumps whole stillage to the decanter centrifuges.' },
  C603: {
    role: 'Decanter centrifuges: split whole stillage into wet cake (wet distillers grains, to the dryer) and thin stillage.',
    notes: [
      'Wet cake {{stream.s63.F_mass | t/h | 1f}} t/h; thin stillage {{stream.s64.F_mass | t/h | 1f}} t/h.',
      'Installed cost {{unit.C603.installed_cost | M$ | 1f}} M$: separating fine solids from a large liquid flow is expensive.',
    ],
  },
  S1: {
    role: 'Splits thin stillage: 20.8 % as "backwater" to wastewater treatment, the rest to the syrup evaporator.',
    notes: ['Backwater {{stream.backwater.F_mass | t/h | 1f}} t/h. (In a conventional plant this stream is the backset recycled to the slurry tank.)'],
  },
  V605: { role: 'Thin-stillage tank ahead of the evaporator.' },
  P606: { role: 'Pumps thin stillage to the evaporator.' },
  Ev607: {
    role: 'Five-effect evaporator: concentrates thin stillage to syrup; the condensate goes to wastewater treatment.',
    notes: [
      'Evaporates {{stream.s70.F_mass | t/h | 1f}} t/h of water with {{unit.Ev607.extra.steam_duty | MW | 1f}} MW of steam; the syrup leaves at {{stream.s69.F_mass | t/h | 1f}} t/h.',
      'Steam use is {{unit.Ev607.hu.low_pressure_steam.flow | 0f}} kmol/h (multiply by 18.02 kg/kmol for kg/h): divide the water evaporated by it to get the steam economy of the five effects.',
      'Area {{unit.Ev607.design.Area | 0f}} m². The condenser rejects about as much heat to cooling water ({{unit.Ev607.extra.condenser_duty | abs | MW | 1f}} MW) as the steam supplies: in an evaporator the heat enters hot and leaves cold.',
    ],
  },
  MX5: { role: 'Collects the evaporator condensate for wastewater treatment (renamed stream evap_vapor_and_vent_scrubber_effluent).' },
  C603_2: {
    role: 'Oil centrifuge: skims corn oil (sold as distillers corn oil) from the syrup.',
    notes: ['Corn oil {{stream.crude_oil.F_mass | 0f}} kg/h, sold at {{stream.crude_oil.price | 2f}} $/kg ({{stream.crude_oil.cost | M$/y | 1f}} M$ per year).'],
  },
  MH604: { role: 'Conveys the wet cake to the dryer feed mixer.' },
  MX6: { role: 'Blends syrup with wet cake ahead of the dryer (the DDGS-train MX6).' },
  MX6_2: { role: 'Joins the ethanol product of both separation trains toward the day tank (the ethanol-train MX6).' },
  D610: {
    role: 'Natural-gas-fired drum dryer: dries wet cake plus syrup to DDGS at 10 % moisture; the exhaust goes to the thermal oxidizer.',
    notes: [
      'Evaporates {{unit.D610.design.Evaporation | t/h | 1f}} t/h of water. At roughly 2,300 kJ/kg of latent heat, estimate the heat this needs: it is met by burning natural gas, the second purchased fuel of the plant.',
      'Ethanol and acetic acid in the feed go to the exhaust (burned in X611) rather than staying in the feed product.',
      'Installed cost {{unit.D610.installed_cost | M$ | 1f}} M$, electricity {{unit.D610.power | 0f}} kW.',
      { when: 'dryerAirPressurized', text: 'Simulation artefact: the dryer air (and the thermal oxidizer\'s air and gas) enter at {{stream.dryer_air.P | bar | 1f}} bar. That pressure is a model default of these feed streams, not a design choice; a real drum dryer runs near atmospheric pressure (slightly below, so that dust and vapours do not leak out), with fans moving the air.' },
    ],
  },
  MH612: {
    role: 'DDGS handling and loadout.',
    notes: ['DDGS {{stream.DDGS.F_mass | t/h | 1f}} t/h, sold at {{stream.DDGS.price | 3f}} $/kg ({{stream.DDGS.cost | M$/y | 1f}} M$ per year): the second revenue of the plant.'],
  },
  X611: {
    role: 'Thermal oxidizer: burns the volatile organics in the dryer exhaust before release.',
    notes: ['Treats {{stream.s75.F_mass | t/h | 0f}} t/h of exhaust gas — the dryer moves a lot of air.'],
  },

  // ---- wastewater treatment ---------------------------------------------
  M501: {
    role: 'Collects the aqueous wastes: backwater, spike-feed condensate, stillage-evaporator condensate (and the idle train\'s rectifier bottoms).',
    notes: ['Wastewater to treatment: {{stream.mixed_wastewater_to_WWT.F_mass | t/h | 1f}} t/h.'],
  },
  M701: { role: 'Inlet mixer of the high-rate wastewater treatment system.' },
  R701: {
    role: 'Internal-circulation anaerobic reactor: converts most of the dissolved organics to biogas.',
    notes: ['HRT {{unit.R701.design.HRT | 1f}} h; biogas {{stream.biogas_R701.F_mass | 0f}} kg/h. The reactor is cooled with chilled water to its operating temperature.'],
  },
  R702: { role: 'Anaerobic membrane bioreactor: further digestion with membranes retaining the biomass; produces more biogas and a solids-free permeate.' },
  R703: { role: 'Aerobic polishing filter: oxidizes the remaining organics before reverse osmosis.' },
  S701: { role: 'Splits polishing-filter sludge between recycle and waste.' },
  S702: { role: 'Belt thickener: thickens the wasted sludge.' },
  S703: { role: 'Sludge centrifuge: dewaters the thickened sludge; the sludge leaves the plant.' },
  M703: { role: 'Returns sludge-handling liquids to the polishing filter.' },
  M702: { role: 'Collects biogas from the three biological reactors.' },
  Upgrading: { role: 'Biogas upgrading to renewable natural gas; set to upgrade nothing, so all biogas fuels the boiler.' },
  S704: {
    role: 'Reverse osmosis: turns treated wastewater into clean water for the process water center; a small brine stream leaves.',
    notes: [
      'Permeate {{stream.RO_treated_water.F_mass | t/h | 1f}} t/h, brine {{stream.brine.F_mass | t/h | 2f}} t/h: a water recovery of 98.7 %, fixed in the model.',
      'Installed cost {{unit.S704.installed_cost | M$ | 1f}} M$ and {{unit.S704.power | 0f}} kW: water reuse is not free.',
    ],
  },

  // ---- facilities --------------------------------------------------------
  M510: { role: 'Sends the corn-cleaning reject solids to the boiler as fuel.' },
  BT801: {
    role: 'Boiler and turbogenerator: burns purchased natural gas, wastewater biogas and cleaning residues to raise the utility steam and generate the plant\'s electricity.',
    notes: [
      'Generates {{unit.BT801.extra.electricity_produced | 0f}} kW; the plant (including the boiler\'s own fans and pumps, {{unit.BT801.extra.electricity_consumed | 0f}} kW) consumes {{tea.electricity.consumed | 0f}} kW. Production equals consumption by construction: the model adds natural gas until it does (a modelling rule, not a design optimum).',
      'Fuel: {{unit.BT801.extra.natural_gas | t/h | 2f}} t/h of natural gas and {{unit.BT801.extra.biogas | t/h | 2f}} t/h of biogas. Electricity = 0.85 × (0.80 × fuel heat − process-steam heat); the remaining 15 % of that heat, {{unit.BT801.extra.turbine_condenser_duty | abs | GJ/h | 1f}} GJ/h, goes to a turbine condenser on cooling water. See the electricity-balance exercise for how much gas is burned only for power.',
      'Steam raised: {{unit.BT801.design.Flow rate | t/h | 1f}} t/h (boiler heat divided by a fixed 39 kJ/mol).',
      'Installed cost {{unit.BT801.installed_cost | M$ | 1f}} M$, the largest single item in the plant.',
    ],
  },
  CT901: {
    role: 'Cooling tower: rejects low-temperature heat from condensers and coolers to the air.',
    notes: [
      'Circulates {{unit.CT901.design.Flow rate | sig3}} kmol/h of water and removes {{unit.CT901.extra.duty | abs | MW | 0f}} MW. Evaporation {{stream.cooling_tower_evaporation.F_mass | t/h | 1f}} t/h, blowdown {{stream.cooling_tower_blowdown.F_mass | t/h | 1f}} t/h.',
      'Check it: Q/λ with λ ≈ 2,400 kJ/kg gives several times the evaporation shown, because the model fixes evaporation at 1 % of circulation regardless of the temperature range.',
    ],
  },
  CWP901: {
    role: 'Chilled-water package: refrigeration for the mash cooler, the fermentors, the air compressor, the anaerobic reactor and the ethanol product condenser.',
    notes: [
      'Duty {{unit.CWP901.design.Duty | abs | kW | 0f}} kW of cooling for {{unit.CWP901.power | 0f}} kW of electricity; their ratio is the coefficient of performance (COP) of the refrigeration plant.',
      'Bookkeeping caveat: in this BioSTEAM version the air compressor lists its chilled-water duty twice (two identical entries, {{unit.K330.hu.chilled_water.duty | abs | MW | 2f}} MW in total), and the chiller duty above includes both entries.',
      { when: 'fermentorCooled', text: 'The fermentor V406 also lists its chilled-water duty twice ({{unit.V406.hu.chilled_water.duty | abs | MW | 1f}} MW booked for a {{unit.V406.design.Reactor duty | abs | MW | 1f}} MW heat release), so the chiller duty and electricity are overstated by that second entry.' },
    ],
  },
  PWC901: {
    role: 'Process water center: recycles RO permeate and stripper bottoms and buys make-up water for the shortfall.',
    notes: ['Process water {{unit.PWC901.design.Process water flow rate | t/h | 1f}} t/h, of which only {{unit.PWC901.design.Makeup water flow rate | t/h | 1f}} t/h is fresh make-up.'],
  },
  CIP901: { role: 'Clean-in-place package for the fermentors and process lines.' },
  ADP901: { role: 'Plant and instrument air package.' },
  FWT901: { role: 'Fire-water tank and pumps.' },
  HXN1001: {
    role: 'Heat exchanger network: process-to-process heat recovery designed by pinch analysis across the whole plant.',
    notes: [
      'It cuts the plant\'s heating-utility load by {{unit.HXN1001.extra.heating_saved | MW | 1f}} MW and its cooling-utility load by {{unit.HXN1001.extra.cooling_saved | abs | MW | 1f}} MW, for {{unit.HXN1001.installed_cost | M$ | 2f}} M$ of exchangers. Its own utility entries carry the opposite sign to normal use: they are credits against the units whose duties it took over.',
    ],
  },
};

const MX6_DDGS_OUTLET = 's73';

// Pumps without a hand-written note get one built from their own results.
const PUMP_IDS = ['P304', 'P302', 'P311', 'P308', 'P318', 'P320', 'P322', 'F301_P0', 'P404', 'F302_P0',
  'P406', 'P407', 'PX', 'P301', 'P410', 'P602', 'P606', 'F302_P1', 'P512', 'P510', 'F301_P1'];
for (const id of PUMP_IDS) {
  const info = UNIT_INFO[id];
  if (!info || info.notes?.length) continue;
  info.notes = [
    `Moves {{unit.${id}.extra.flow | sig3}} m³/h, inlet {{unit.${id}.extra.P_in | bar | 2f}} bar, outlet {{unit.${id}.extra.P_out | bar | 2f}} bar. Hydraulic power Q·Δp = {{unit.${id}.design.Ideal power | kW_from_hp | sig3}} kW; at a pump efficiency of {{unit.${id}.design.Efficiency | %0}} it draws {{unit.${id}.power | sig3}} kW. Modelling rule: when no pressure rise is specified (outlet pressure equal to inlet), BioSTEAM sizes the pump for a default rise of 1 atm; a real transfer pump is sized from the piping system curve (friction, elevation, control-valve drop).`,
  ];
}

/**
 * Look up the content of a unit record of plant_data.json (`data.units[i]`).
 * Returns {kind: KIND_INFO entry, info: UNIT_INFO entry} (either may be
 * undefined). Resolves the two BioSTEAM units labelled "MX6" by outlet.
 */
export function getUnitInfo(unit) {
  if (!unit) return { kind: undefined, info: undefined };
  let info = UNIT_INFO[unit.id];
  if (unit.label === 'MX6' || /^MX6(_\d+)?$/.test(unit.id)) {
    const isDDGS = (unit.outs || []).includes(MX6_DDGS_OUTLET);
    info = isDDGS ? UNIT_INFO.MX6 : UNIT_INFO.MX6_2;
  }
  return { kind: KIND_INFO[unit.kind] ?? KIND_INFO.generic, info };
}

/** All placeholder-bearing texts of a unit entry: [{text, when?}]. */
export function unitNoteTexts(info) {
  return (info?.notes || []).map((n) => (typeof n === 'string' ? { text: n } : n));
}
