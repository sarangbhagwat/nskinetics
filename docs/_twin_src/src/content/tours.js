// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Guided tours of the plant. Plain data, no DOM.
//
// TOURS = [{
//   id, title, summary, level (1 intro | 2 intermediate | 3 advanced), minutes,
//   courses: [courseId],                 keys of COURSES in units.js
//   scenario: scenarioId,                scenario the tour switches to when it starts
//   stops: [{
//     title,
//     focus: {type: 'unit' | 'stream' | 'area', id},   camera target
//     highlight?: {units: [ids], streams: [ids]},       emphasised set (cleared at the next stop)
//     overlay?: one of the README overlay values         ('none' resets)
//     scenario?: scenarioId,             switch scenario at this stop; it stays switched
//                                        for the following stops of the tour
//     text,                              2-5 sentences; may contain {{placeholders}}
//     question?: {prompt, answer}        a short check; the answer is revealed on demand
//   }]
// }]
//
// Placeholders in a stop resolve in the stop's effective scenario: the last
// `scenario` set by this or an earlier stop, else the tour's `scenario`.
// `@<id>:` paths pin another scenario for comparisons.

export const TOURS = [
  // ---------------------------------------------------------------- (a)
  {
    id: 'corn-to-ethanol',
    title: 'Corn to ethanol: the whole plant in ten stops',
    summary: 'Follow a kernel of corn from the truck to fuel ethanol, DDGS and corn oil, and see what each section is for.',
    level: 1,
    minutes: 12,
    courses: ['balances', 'design'],
    scenario: 'A',
    stops: [
      {
        title: 'Corn arrives',
        focus: { type: 'unit', id: 'MH101' },
        highlight: { units: ['MH101', 'V102', 'MH103'], streams: ['corn'] },
        overlay: 'mass_flow',
        text: 'The plant takes in {{stream.corn.F_mass | t/h | 1f}} t/h of shelled corn, around the clock for {{meta.operating_hours | 0f}} h a year. About {{stream.corn.massfrac.Starch | %0}} of it is starch: that starch is the only part that becomes alcohol. The protein, fiber, oil and the unconverted material leave as co-products. The mass-flow overlay colours every pipe by its flow.',
        question: { prompt: 'Roughly how many tonnes of starch enter per hour?', answer: '{{stream.corn.comp.Starch | t/h | 1f}} t/h (corn flow × starch fraction).' },
      },
      {
        title: 'Milling and slurry',
        focus: { type: 'unit', id: 'V307' },
        highlight: { units: ['M104', 'V105', 'W106', 'V107', 'V307', 'V301', 'V303', 'V305'], streams: ['recycled_process_water', 's14'] },
        overlay: 'mass_flow',
        text: 'The hammer mill grinds the corn to meal so that water and enzymes can reach the starch. In the slurry tank the meal is mixed with recycled process water, α-amylase, ammonia (a nitrogen source for the yeast) and lime (for pH). The slurry leaves at {{stream.s14.F_mass | t/h | 1f}} t/h: roughly two parts water to one part corn.',
      },
      {
        title: 'Cooking and liquefaction',
        focus: { type: 'unit', id: 'E313' },
        highlight: { units: ['P311', 'E313', 'V314', 'HX101', 'V310'], streams: ['steam', 's18'] },
        overlay: 'temperature',
        text: 'The jet cooker injects {{stream.steam.F_mass | t/h | 1f}} t/h of live steam into the slurry. Heat makes the starch granules swell and burst (gelatinize) so that α-amylase can cut the long starch chains. After cooling to 87 °C the mash spends {{unit.V310.design.Residence time | 1f}} h in the liquefaction tank. The temperature overlay shows this hot section clearly.',
        question: { prompt: 'Why is the outlet of the jet cooker heavier than its slurry inlet?', answer: 'The steam condenses into the slurry: direct injection adds the steam\'s mass to the mash ({{stream.s18.F_mass | t/h | 1f}} t/h out = {{stream.s15.F_mass | t/h | 1f}} t/h slurry + {{stream.steam.F_mass | t/h | 1f}} t/h steam).' },
      },
      {
        title: 'Saccharification and cooling',
        focus: { type: 'unit', id: 'E402' },
        highlight: { units: ['V321', 'P322', 'E402', 'V317', 'V319'], streams: ['s30', 's33'] },
        overlay: 'temperature',
        text: 'Glucoamylase and a little sulfuric acid are added, and the mash is cooled to 32 °C, a temperature the yeast tolerates. The mash now carries {{stream.s33.comp.Glucose | t/h | 1f}} t/h of glucose. (In this model the starch was already converted to glucose in the liquefaction tank; the saccharification tank adds time but no conversion.)',
      },
      {
        title: 'Fermentation',
        focus: { type: 'unit', id: 'V406' },
        highlight: { units: ['S301', 'F301', 'F302', 'M301', 'M302', 'V406', 'K330', 'V403'], streams: ['glucose_initial_feed', 'glucose_spike_feed'] },
        overlay: 'ethanol',
        text: '{{unit.V406.design.Number of reactors | 0f}} fermentors of {{unit.V406.design.Reactor volume | 0f}} m³ each turn glucose into ethanol and CO₂. Each batch runs {{fermentation.results.tau | 0f}} h and reaches {{fermentation.results.ethanol_titer | 0f}} g/L of ethanol. The ethanol overlay shows where ethanol first appears in the plant: in the fermentor effluent and its vent.',
        question: { prompt: 'What are the two gases leaving the fermentor in the largest amounts?', answer: 'CO₂ from fermentation and N₂ from the air used in the short aerobic stage; the vent also carries some ethanol vapour.' },
      },
      {
        title: 'Recovering alcohol from the vent',
        focus: { type: 'unit', id: 'V409' },
        highlight: { units: ['V409', 'P410', 'MX8'], streams: ['fermentation_vent', 'scrubber_water', 's42'] },
        overlay: 'ethanol',
        text: 'The CO₂ leaving the fermentors is saturated with ethanol vapour. The scrubber washes it with water and recovers {{stream.s42.comp.Ethanol | 0f}} kg/h of ethanol, which rejoins the beer. Without it this ethanol would be lost to the air.',
      },
      {
        title: 'The beer column',
        focus: { type: 'unit', id: 'D201' },
        highlight: { units: ['V412', 'D201'], streams: ['S201_to_IBO_EtOH', 'D101_distillate', 'sep_stillage'] },
        overlay: 'heat_duty',
        text: 'The fermented broth ("beer") is only {{stream.S201_to_IBO_EtOH.massfrac.Ethanol | %0}} ethanol by mass. The beer column boils the alcohol off the top and sends everything else (water, solids, protein, oil) to the bottom as whole stillage. Its reboiler duty is {{unit.D201.extra.reboiler_duty | MW | 0f}} MW of steam heat, the largest steam demand in the plant; its condenser rejects {{unit.D201.extra.condenser_duty | abs | MW | 0f}} MW (the inspector shows the two duties separately; their difference is the column\'s net heat duty).',
      },
      {
        title: 'Rectifier and molecular sieves',
        focus: { type: 'unit', id: 'D202' },
        highlight: { units: ['M201', 'D202', 'H201', 'U201', 'H202'], streams: ['D102_distillate', 'MS201_ethanol_rich', 'MS201_water_rich'] },
        overlay: 'ethanol',
        text: 'The rectifier concentrates the ethanol toward the ethanol–water azeotrope, which ordinary distillation cannot pass. The molecular sieves then adsorb the remaining water, giving {{stream.MS201_ethanol_rich.massfrac.Ethanol | %1}} ethanol.',
      },
      {
        title: 'Fuel ethanol',
        focus: { type: 'unit', id: 'V513' },
        highlight: { units: ['V511', 'V509', 'MX4', 'V513'], streams: ['denaturant', 'ethanol'] },
        overlay: 'ethanol',
        text: 'A small amount of gasoline-like denaturant is blended in, and the plant ships {{stream.ethanol.F_mass | t/h | 1f}} t/h of fuel ethanol, of which {{stream.ethanol.comp.Ethanol | t/h | 1f}} t/h is ethanol (the inspector\'s per-kg-alcohol ratios use that contained ethanol). That is {{stream.ethanol.F_mass | kt/y | 0f}} kt per year from {{stream.corn.F_mass | kt/y | 0f}} kt of corn.',
        question: { prompt: 'How many kilograms of ethanol (contained in the fuel-ethanol product, excluding the denaturant) does the plant make per tonne of corn?', answer: 'About {{stream.ethanol.comp.Ethanol | sig3}} kg/h ÷ {{stream.corn.F_mass | t/h | sig3}} t/h. Work it out; the ethanol-per-tonne exercise gives the check.' },
      },
      {
        title: 'Co-products: DDGS and corn oil',
        focus: { type: 'unit', id: 'D610' },
        highlight: { units: ['C603', 'Ev607', 'C603_2', 'D610', 'MH612'], streams: ['DDGS', 'crude_oil'] },
        overlay: 'none',
        text: 'Nothing from the corn is wasted. Centrifuges, an evaporator and a drum dryer turn the stillage into {{stream.DDGS.F_mass | t/h | 1f}} t/h of DDGS (distillers dried grains with solubles, an animal feed), and a centrifuge skims {{stream.crude_oil.F_mass | 0f}} kg/h of corn oil. Their sales help pay for the corn.',
      },
    ],
  },

  // ---------------------------------------------------------------- (b)
  {
    id: 'inside-the-fermentor',
    title: 'Inside the fed-batch fermentor',
    summary: 'How a kinetic model of yeast sets titer, rate and yield; how glucose spikes and two-stage aeration are used; and why these numbers drive the whole plant.',
    level: 2,
    minutes: 15,
    courses: ['reaction', 'control', 'balances'],
    scenario: 'A',
    stops: [
      {
        title: 'Vessels on a cycle',
        focus: { type: 'unit', id: 'V406' },
        highlight: { units: ['V406'], streams: [] },
        overlay: 'none',
        text: 'V406 stands for {{unit.V406.design.Number of reactors | 0f}} vessels of {{unit.V406.design.Reactor volume | 0f}} m³. Each one is filled, fermented for τ = {{fermentation.results.tau | 1f}} h, emptied and cleaned (3 h), so the cycle is {{unit.V406.design.Batch time | 1f}} h. Staggering the vessels makes the flows to and from the section continuous. Open the fermentation lab to watch one batch play in this vessel.',
        question: { prompt: 'If the batch time grew by 20 % at the same plant throughput, what would happen to the total fermentor volume?', answer: 'It would grow by about 20 %: total volume ≈ broth flow × cycle time. Productivity (titer per hour) is what sizes the fermentors.' },
      },
      {
        title: 'Two feeds from one mash',
        focus: { type: 'unit', id: 'S301' },
        highlight: { units: ['S301', 'F301', 'M301', 'H301', 'F302', 'M302', 'H302'], streams: ['glucose_initial_feed', 'glucose_spike_feed'] },
        overlay: 'glucose',
        text: 'The splitter sends {{stream.fermentation_initial_feed.F_mass | t/h | 1f}} t/h of mash to the initial charge and {{stream.fermentation_spike.F_mass | t/h | 1f}} t/h to the spike feed. Each train has an evaporator (to concentrate) and a dilution mixer (to dilute), so it can deliver any glucose concentration the feeding strategy asks for. The initial charge starts at {{feeding.target_conc | 0f}} g/L of glucose.',
      },
      {
        title: 'Glucose spikes',
        focus: { type: 'unit', id: 'V406' },
        highlight: { units: ['F302', 'M302', 'H302', 'V406'], streams: ['glucose_spike_feed'] },
        overlay: 'glucose',
        text: 'Whenever the glucose falls to the threshold ({{feeding.threshold_conc | 1f}} g/L), a spike of concentrated feed restores it to the target ({{feeding.target_conc | 1f}} g/L). This batch {{fermentation.spike_summary}}. Each spike adds volume: ΔV/V = (S_target − S_threshold)/(S_feed − S_target), so a rich spike feed keeps the vessels small.',
        question: { prompt: 'Why is the threshold set only a few g/L below the target here?', answer: 'Small, frequent spikes keep the glucose almost constant near the target, so each spike adds only a little volume of a concentrated feed and the total sugar per batch rises without diluting the broth. The model has no sugar (substrate or osmotic) inhibition, so in the model the choice is about sugar and volume management. In real yeast, very high sugar causes osmotic stress, a further reason to stage it that the model leaves out.' },
      },
      {
        title: 'Two-stage aeration',
        focus: { type: 'unit', id: 'K330' },
        highlight: { units: ['K330', 'V330', 'V406'], streams: ['atmospheric_air', 'pressurized_air', 's84'] },
        overlay: 'none',
        text: 'Air is supplied only at the start, until the yeast reaches 5 g/L (or 25 h): here aeration ended at {{fermentation.events.aeration_end | 1f}} h. With oxygen, yeast grows fast by respiration. Without it, they make ethanol. Even when aerated, yeast at high glucose ferments (the Crabtree effect), so the short aerobic stage mostly builds biomass while the long anaerobic stage makes the product.',
        question: { prompt: 'Why not aerate for the whole batch?', answer: 'Oxygen would let the yeast respire sugar to CO₂ and more cells instead of ethanol, lowering the yield; compressing air also costs electricity ({{unit.K330.power | 0f}} kW here).' },
      },
      {
        title: 'The kinetic model',
        focus: { type: 'unit', id: 'V406' },
        highlight: { units: ['V406'], streams: [] },
        overlay: 'ethanol',
        text: 'Inside V406 a structured kinetic model of S. cerevisiae (Lei et al. 2001, extended with an engineered isobutanol pathway) is integrated: glycolysis, the ethanol branch, respiration, growth and cell death, each with its own rate law. Ethanol, acetate and isobutanol inhibit growth and glycolysis through exponential factors such as exp(−k·[EtOH]). Strain changes enter the model as changes of rate constants.',
      },
      {
        title: 'When does the batch end?',
        focus: { type: 'unit', id: 'V406' },
        highlight: { units: ['V406', 'P406'], streams: ['fermentation_effluent'] },
        overlay: 'glucose',
        text: 'The batch is harvested at the first minimum of glucose: here τ = {{fermentation.results.tau | 1f}} h. Late in the batch, ethanol near {{fermentation.results.ethanol_titer | 0f}} g/L slows glycolysis and, above 100 g/L, accelerates cell death. So the last grams of glucose are consumed slowly.',
        question: { prompt: 'Titer {{fermentation.results.ethanol_titer | 1f}} g/L in {{fermentation.results.tau | 1f}} h: what is the volumetric productivity?', answer: '{{fermentation.results.ethanol_productivity | 2f}} g/L/h (titer ÷ batch time).' },
      },
      {
        title: 'Titer, rate and yield are outputs',
        focus: { type: 'unit', id: 'V406' },
        overlay: 'ethanol',
        text: 'In a simple plant model you would set the titer, yield and fermentation time and let the flowsheet follow. Here they come out of the kinetics: titer {{fermentation.results.ethanol_titer | 1f}} g/L, productivity {{fermentation.results.ethanol_productivity | 2f}} g/L/h, yield {{fermentation.results.ethanol_yield | 3f}} g/g of glucose added (the maximum is 0.511). Change the strain or the feeding and the whole plant re-sizes: fermentor volume follows the rate, the beer column follows the titer, and corn per kilogram of product follows the yield.',
      },
      {
        title: 'Heat and gas out',
        focus: { type: 'unit', id: 'V409' },
        highlight: { units: ['V406', 'V409', 'CWP901'], streams: ['fermentation_vent'] },
        overlay: 'heat_duty',
        text: 'The simulated fermentor duty is {{unit.V406.design.Reactor duty | abs | MW | 1f}} MW of heat to remove, by chilled water because the broth (32 °C) is cooler than the cooling-water supply. The textbook estimate in the exercise "Heat released by fermentation" (ethanol made × ΔH_r of glucose → ethanol + CO₂) comes out lower, because the simulated duty is a full energy balance on the vessel: it also carries cell growth and by-product reactions, heats of solution, and the fed mass the kinetic model maps to no outlet chemical. Bookkeeping caveat: BioSTEAM books this chilled-water duty twice on the utility ledger, so the inspector\'s Energy section carries a caveat and the chilled-water totals are overstated by that second entry. The CO₂ ({{stream.fermentation_vent.comp.CO2 | t/h | 1f}} t/h) leaves through the vent and the scrubber.',
      },
      {
        title: 'A batch co-producer (scenario B)',
        focus: { type: 'unit', id: 'V406' },
        scenario: 'B',
        overlay: 'isobutanol',
        text: 'Scenario B is an engineered strain that makes ethanol and isobutanol, run as a plain batch (no spikes) from {{feeding.target_conc | 0f}} g/L glucose. It reaches {{fermentation.results.ethanol_titer | 1f}} g/L ethanol and {{fermentation.results.isobutanol_titer | 1f}} g/L isobutanol in {{fermentation.results.tau | 1f}} h. Treat B as a provisional reference build: one of its rate constants is known to be too high.',
        question: { prompt: 'Compared with scenario A, did the batch get shorter or longer, and why might that matter for the plant?', answer: 'Compare τ = {{fermentation.results.tau | 1f}} h with {{@A:fermentation.results.tau | 1f}} h in A. Batch time sets fermentor volume; total alcohol titer sets the beer-column steam.' },
      },
      {
        title: 'What the optimizer chose',
        focus: { type: 'unit', id: 'V406' },
        overlay: 'none',
        scenario: 'opt_PI_TRY_informed',
        text: 'This scenario, labelled "PI optimum · TRY-informed", freezes the most profitable strain-and-feeding design found by Bayesian optimization: PI is the profitability index (NPV per dollar of capital) it maximised, and TRY-informed means the search started from the best titer, rate and yield (TRY) designs. It holds glucose between {{feeding.threshold_conc | 0f}} and {{feeding.target_conc | 0f}} g/L, and its batch {{fermentation.spike_summary}}. It reaches {{fermentation.results.ethanol_titer | 1f}} g/L ethanol plus {{fermentation.results.isobutanol_titer | 1f}} g/L isobutanol in {{fermentation.results.tau | 1f}} h. Its MPSP of ethanol is {{tea.MPSP.ethanol | 3f}} $/kg against {{@A:tea.MPSP.ethanol | 3f}} $/kg for scenario A.',
      },
    ],
  },

  // ---------------------------------------------------------------- (c)
  {
    id: 'ethanol-train',
    title: 'Getting alcohol out of water: the ethanol train',
    summary: 'Beer column, rectifier and molecular sieves: why three steps, why so much steam, and why distillation stops at the azeotrope.',
    level: 2,
    minutes: 12,
    courses: ['separations', 'thermo'],
    scenario: 'A',
    stops: [
      {
        title: 'A dilute, dirty feed',
        focus: { type: 'stream', id: 'broth_with_scrubber_recycle' },
        highlight: { units: ['MX8', 'S201'], streams: ['broth_with_scrubber_recycle'] },
        overlay: 'ethanol',
        text: 'The beer is {{stream.broth_with_scrubber_recycle.F_mass | t/h | 0f}} t/h, of which {{stream.broth_with_scrubber_recycle.massfrac.Ethanol | %1}} is ethanol and {{stream.broth_with_scrubber_recycle.massfrac.Water | %0}} water; the rest is suspended solids, protein, oil and yeast. Solids would foul a high-efficiency column, so the first column only strips.',
      },
      {
        title: 'Beer column: stripping',
        focus: { type: 'unit', id: 'D201' },
        highlight: { units: ['D201'], streams: ['D101_distillate', 'sep_stillage'] },
        overlay: 'heat_duty',
        text: 'Dilute ethanol is very volatile relative to water (α ≈ 13 at infinite dilution), so a modest number of stages removes nearly all of it: {{unit.D201.design.Theoretical stages | 0f}} theoretical stages at a reflux ratio of {{unit.D201.design.Reflux | 2f}}. The distillate is {{stream.D101_distillate.massfrac.Ethanol | %0}} ethanol. The reboiler duty, {{unit.D201.extra.reboiler_duty | MW | 0f}} MW, is set by the whole broth flow it must boil through; the condenser rejects {{unit.D201.extra.condenser_duty | abs | MW | 0f}} MW, so the column\'s net heat duty (what the inspector\'s headline nets) is the difference.',
        question: { prompt: 'If the fermentation titer doubled at the same ethanol output, roughly what would happen to the beer-column steam per kilogram of ethanol?', answer: 'It would roughly halve: the broth flow (and the water boiled up) per kilogram of ethanol halves. That is why titer matters so much for energy.' },
      },
      {
        title: 'Look inside',
        focus: { type: 'unit', id: 'D201' },
        overlay: 'none',
        text: 'Turn on the cutaway to see the trays. The column is {{unit.D201.design.Diameter | m_from_ft | 1f}} m wide and {{unit.D201.design.Height | m_from_ft | 0f}} m tall with {{unit.D201.design.Actual stages | 0f}} actual trays. There are more actual trays than theoretical stages because real trays do not reach equilibrium: the model divides the theoretical stages by an overall tray efficiency.',
      },
      {
        title: 'Rectifier: up to the pinch',
        focus: { type: 'unit', id: 'D202' },
        highlight: { units: ['M201', 'D202'], streams: ['s87', 'D102_distillate', 'D102_bottoms'] },
        overlay: 'ethanol',
        text: 'The rectifier lifts the ethanol to {{stream.D102_distillate.molfrac.Ethanol | %1}} (mole basis). BioSTEAM takes the minimum reflux where the q-line meets the equilibrium curve and raises it to an enforced floor of {{unit.D202.design.Minimum reflux | 2f}}; it runs at 1.2 times that: R = {{unit.D202.design.Reflux | 2f}}, with {{unit.D202.design.Theoretical stages | 0f}} stages. Near the top the ethanol–water curve bends toward the diagonal and has a tangent pinch. The distillation lab\'s pinch check computes the true minimum from it: it lies below the floor, so the column runs further above its true minimum than the factor 1.2 suggests.',
        question: { prompt: 'Why not set the rectifier distillate at 95 mol % ethanol?', answer: 'At 1 atm ethanol and water form a minimum-boiling azeotrope near 89 mol % (about 95.6 wt %) ethanol. Ordinary distillation cannot pass it, and the stages needed grow without bound as the azeotrope is approached.' },
      },
      {
        title: 'The azeotrope in the data',
        focus: { type: 'unit', id: 'D202' },
        overlay: 'ethanol',
        text: 'Open the distillation lab: its ethanol–water curve, computed by thermosteam at 1 atm, crosses the diagonal where vapor and liquid have the same composition. Above that point the light component reverses. The rectifier spec stays well below it.',
      },
      {
        title: 'Molecular sieves break the azeotrope',
        focus: { type: 'unit', id: 'U201' },
        highlight: { units: ['H201', 'U201', 'H202'], streams: ['s88', 'MS201_ethanol_rich', 'MS201_water_rich'] },
        overlay: 'ethanol',
        text: 'Superheated vapor passes over 3A zeolite, whose pores admit water but not ethanol. The product is {{stream.MS201_ethanol_rich.massfrac.Ethanol | %1}} ethanol. Regenerating the beds releases a water-rich stream ({{stream.MS201_water_rich.F_mass | t/h | 1f}} t/h, still {{stream.MS201_water_rich.massfrac.Ethanol | %0}} ethanol) that is recycled to the rectifier.',
      },
      {
        title: 'A recycle loop',
        focus: { type: 'unit', id: 'M201' },
        highlight: { units: ['M201', 'D202', 'U201'], streams: ['MS201_water_rich', 'D101_distillate', 's87'] },
        overlay: 'mass_flow',
        text: 'The rectifier feed ({{stream.s87.F_mass | t/h | 1f}} t/h) is larger than the beer-column distillate ({{stream.D101_distillate.F_mass | t/h | 1f}} t/h) because the sieve regenerate returns to it. In this ethanol-only scenario that is the only recycle into the rectifier; with isobutanol the decanter\'s aqueous layer returns here too. Recycles raise internal flows and therefore column size and duty; the simulator converges them iteratively.',
        question: { prompt: 'Where does the water that enters the rectifier finally leave the plant?', answer: 'In the rectifier bottoms ({{stream.D102_bottoms.F_mass | t/h | 1f}} t/h), which pass through the idle isobutanol stripper to the process water center for reuse.' },
      },
      {
        title: 'Product',
        focus: { type: 'unit', id: 'V513' },
        highlight: { units: ['V511', 'MX4', 'V513'], streams: ['ethanol'] },
        overlay: 'none',
        text: 'After denaturing, the plant sells {{stream.ethanol.F_mass | t/h | 2f}} t/h of fuel ethanol. Total steam for the train (beer column and rectifier reboilers) is {{unit.D201.extra.reboiler_duty | MW | 0f}} + {{unit.D202.extra.reboiler_duty | MW | 0f}} MW, before the heat exchanger network recovers part of it.',
      },
    ],
  },

  // ---------------------------------------------------------------- (d)
  {
    id: 'isobutanol-recovery',
    title: 'Isobutanol recovery: decanting across a heteroazeotrope',
    summary: 'How a solvent-free train of two columns and a decanter turns a dilute isobutanol broth into a dry product.',
    level: 3,
    minutes: 14,
    courses: ['separations', 'thermo'],
    scenario: 'opt_PI_TRY_informed',
    stops: [
      {
        title: 'A co-producing strain',
        focus: { type: 'unit', id: 'V406' },
        overlay: 'isobutanol',
        text: 'This scenario ("PI optimum · TRY-informed": the design with the best profitability index, PI, from a search seeded with the best titer, rate and yield, TRY, designs) uses a strain that makes {{fermentation.results.isobutanol_titer | 1f}} g/L isobutanol and {{fermentation.results.ethanol_titer | 1f}} g/L ethanol. The broth sent to separation carries {{stream.broth_with_scrubber_recycle.comp.Isobutanol | t/h | 2f}} t/h of isobutanol. The isobutanol overlay shows its path.',
      },
      {
        title: 'Both alcohols go up the beer column',
        focus: { type: 'unit', id: 'D201' },
        highlight: { units: ['D201'], streams: ['D101_distillate'] },
        overlay: 'isobutanol',
        text: 'Isobutanol boils at 108 °C, above water, yet dilute isobutanol is more volatile than water: its activity coefficient in water is about 50, so its partial pressure is far above what its vapor pressure alone suggests (α ≈ 26). The beer column therefore takes it overhead with the ethanol. The distillate is kept below the heteroazeotrope (25 mol % isobutanol on a water–isobutanol basis).',
        question: { prompt: 'Which property of the mixture, not of pure isobutanol, decides whether isobutanol leaves at the top or the bottom?', answer: 'Its relative volatility in the mixture, α = γ·P_sat(IBO) / (γ_w·P_sat(water)): the large infinite-dilution activity coefficient makes dilute isobutanol volatile.' },
      },
      {
        title: 'Rectifier: where does isobutanol go?',
        focus: { type: 'unit', id: 'D202' },
        highlight: { units: ['M201', 'D202'], streams: ['D102_distillate', 'D102_bottoms'] },
        overlay: 'isobutanol',
        text: 'In the model all of the isobutanol leaves with the water in the rectifier bottoms ({{stream.D102_bottoms.massfrac.Isobutanol | %1}} isobutanol by mass), while ethanol goes overhead to the sieves. That is a model idealisation: isobutanol is a non-key, and the column rule routes non-keys wholly by boiling point. In a real rectifier isobutanol is very volatile in the water-rich lower trays (α ≈ 26–30 to water) but less volatile than ethanol near the top, so it accumulates on the middle trays. Real plants therefore take a fusel-oil side draw there, decant it and return the water.',
      },
      {
        title: 'Stripper: back toward the azeotrope',
        focus: { type: 'unit', id: 'D203' },
        highlight: { units: ['D203'], streams: ['D102_bottoms', 'D103_distillate', 'D103_bottoms'] },
        overlay: 'heat_duty',
        text: 'The stripper concentrates isobutanol overhead to {{stream.D103_distillate.molfrac.Isobutanol | %0}} (mole basis), just below the 32.6 mol % azeotrope, and sends nearly pure water ({{stream.D103_bottoms.F_mass | t/h | 1f}} t/h) to the process water center. Its reboiler uses {{unit.D203.extra.reboiler_duty | MW | 1f}} MW.',
      },
      {
        title: 'The heteroazeotrope',
        focus: { type: 'unit', id: 'U202' },
        highlight: { units: ['U202'], streams: [] },
        overlay: 'isobutanol',
        text: 'Isobutanol and water form a minimum-boiling azeotrope at about 90 °C and 1 atm, 32.6 mol % (66.6 wt %) isobutanol. It is heterogeneous: its vapor condenses into two liquids. At the decanter temperature the model\'s liquid–liquid equilibrium gives an aqueous layer at {{unit.U202.extra.aqueous_x_Isobutanol | %1}} and an organic layer at {{unit.U202.extra.organic_x_Isobutanol | %1}} isobutanol (mole fractions).',
        question: { prompt: 'Convert the azeotrope composition, 32.6 mol % isobutanol, to mass percent (M = 74.12 and 18.02 g/mol).', answer: '0.326·74.12 / (0.326·74.12 + 0.674·18.02) = 24.2/36.3 = 66.6 wt %.' },
      },
      {
        title: 'The decanter jumps the azeotrope',
        focus: { type: 'unit', id: 'U202' },
        highlight: { units: ['M202', 'H203', 'U202'], streams: ['s91', 'S301_organic', 'S301_aqueous'] },
        overlay: 'isobutanol',
        text: 'Overheads from the stripper and the drying column are cooled to 40 °C and settle. The organic layer ({{stream.S301_organic.massfrac.Isobutanol | %0}} isobutanol by mass) and the aqueous layer ({{stream.S301_aqueous.massfrac.Isobutanol | %0}}) lie on opposite sides of the azeotrope. No column could make that jump; a decanter does it for free.',
        question: { prompt: 'Use the lever rule: what fraction of the decanter feed (mole basis) goes to the organic layer?', answer: '(z − x_aq)/(x_org − x_aq) with z the feed mole fraction ({{stream.s91.molfrac.Isobutanol | 3f}}); the decanter exercise works it through. The model gives {{stream.S301_organic.F_mol | 2f}} of {{stream.s91.F_mol | 2f}} kmol/h.' },
      },
      {
        title: 'Drying column: water is now the light key',
        focus: { type: 'unit', id: 'D204' },
        highlight: { units: ['D204', 'H204', 'V514'], streams: ['S301_organic', 'D104_bottoms', 'D104_distillate'] },
        overlay: 'isobutanol',
        text: 'On the isobutanol-rich side of the azeotrope, water is the more volatile component. The drying column boils the water-rich azeotrope overhead (recycled to the decanter) and leaves dry isobutanol at the bottom: {{stream.D104_bottoms.massfrac.Isobutanol | %1}} pure, {{stream.D104_bottoms.F_mass | 0f}} kg/h.',
      },
      {
        title: 'Where the water exits',
        focus: { type: 'unit', id: 'M201' },
        highlight: { units: ['U202', 'M201', 'D202', 'D203'], streams: ['S301_aqueous', 'D103_bottoms'] },
        overlay: 'water',
        text: 'The aqueous layer ({{stream.S301_aqueous.F_mass | 0f}} kg/h) is not wasted: it returns to the rectifier feed, carrying its dissolved isobutanol back around the loop, and its water finally leaves in the stripper bottoms. This loop is also the exit for any ethanol that reaches the decanter.',
      },
      {
        title: 'What it costs',
        focus: { type: 'unit', id: 'V514' },
        overlay: 'installed_cost',
        text: 'The stripper and the drying column cost {{unit.D203.installed_cost | M$ | 2f}} and {{unit.D204.installed_cost | M$ | 2f}} M$ installed, little next to the beer column ({{unit.D201.installed_cost | M$ | 2f}} M$). In return the plant sells {{stream.isobutanol.F_mass | t/h | 2f}} t/h of isobutanol; its MPSP is {{tea.MPSP.isobutanol | 2f}} $/kg against a market price of {{tea.prices.isobutanol | 2f}} $/kg.',
      },
    ],
  },

  // ---------------------------------------------------------------- (e)
  {
    id: 'follow-the-energy',
    title: 'Follow the energy',
    summary: 'Steam, cooling water, chilled water, fuel and electricity: where heat enters, where it leaves, and how the plant recovers and generates it.',
    level: 2,
    minutes: 14,
    courses: ['thermo', 'balances', 'design'],
    scenario: 'A',
    stops: [
      {
        title: 'A map of heat duties',
        focus: { type: 'unit', id: 'D201' },
        overlay: 'heat_duty',
        text: 'The heat-duty overlay colours each unit by its net duty: heaters one way, coolers the other. The big heat users are the beer column ({{unit.D201.extra.reboiler_duty | MW | 0f}} MW), the stillage evaporator ({{unit.Ev607.extra.steam_duty | MW | 0f}} MW) and the rectifier ({{unit.D202.extra.reboiler_duty | MW | 0f}} MW). Almost all of this heat leaves again through condensers to cooling water.',
      },
      {
        title: 'Purchased steam in the cooker',
        focus: { type: 'unit', id: 'E313' },
        highlight: { units: ['E313'], streams: ['steam'] },
        overlay: 'temperature',
        text: 'The jet cooker uses {{stream.steam.F_mass | t/h | 1f}} t/h of high-pressure steam that the model buys as a stream rather than taking from the boiler. Its cost, {{stream.steam.cost | M$/y | 1f}} M$ per year, is a material cost, not a utility cost. The cooker heats the slurry to {{stream.s18.T | C | 0f}} °C, a hotter set point than industrial practice.',
        question: { prompt: 'How much heat does the slurry absorb, in MW?', answer: 'With a composition-weighted heat capacity of about 3.4 kJ/(kg K): {{stream.s15.F_mass | sig3}} kg/h × 3.4 × ({{stream.s18.T | C | 0f}} − {{stream.s15.T | C | 0f}}) K, divided by 3.6 × 10⁶ kJ/h per MW. The jet-cooker exercise closes the balance against the steam flow.' },
      },
      {
        title: 'Evaporators reuse their steam',
        focus: { type: 'unit', id: 'Ev607' },
        highlight: { units: ['Ev607'], streams: ['s68', 's69', 's70'] },
        overlay: 'heat_duty',
        text: 'The five-effect evaporator removes {{stream.s70.F_mass | t/h | 0f}} t/h of water from thin stillage with only {{unit.Ev607.hu.low_pressure_steam.flow | 0f}} kmol/h of steam. Each kilogram of steam boils water in the first effect, and that vapor boils water in the next, at lower pressure, five times over.',
        question: { prompt: 'What is the steam economy (kg water evaporated per kg steam)?', answer: '{{stream.s70.F_mass | sig3}} ÷ ({{unit.Ev607.hu.low_pressure_steam.flow | sig3}} × 18.02) ≈ the number of effects minus losses.' },
      },
      {
        title: 'Cold below cooling water: chilled water',
        focus: { type: 'unit', id: 'CWP901' },
        highlight: { units: ['V406', 'K330', 'R701', 'CWP901'], streams: [] },
        overlay: 'power',
        text: 'Cooling water arrives at about 32 °C, so it can neither cool the mash to 32 °C nor hold the fermentors there. The chilled-water package refrigerates {{unit.CWP901.design.Duty | abs | MW | 1f}} MW for {{unit.CWP901.power | 0f}} kW of electricity, one of the largest electricity users. Bookkeeping caveat: BioSTEAM lists the air compressor\'s chilled-water duty twice (and, where the fermentors are cooled, theirs too), so this duty and its electricity are overstated by those second entries.',
      },
      {
        title: 'All cold ends at the cooling tower',
        focus: { type: 'unit', id: 'CT901' },
        highlight: { units: ['CT901'], streams: ['cooling_tower_evaporation', 'cooling_tower_makeup_water'] },
        overlay: 'heat_duty',
        text: 'Condensers, coolers and the chiller reject {{unit.CT901.extra.duty | abs | MW | 0f}} MW to the cooling tower, which evaporates water into the air. The model evaporates {{stream.cooling_tower_evaporation.F_mass | t/h | 1f}} t/h. Check that number against Q/λ in the cooling-tower exercise: the model uses a fixed 1 % of circulation.',
      },
      {
        title: 'Heat recovery: the network',
        focus: { type: 'unit', id: 'HXN1001' },
        overlay: 'heat_duty',
        text: 'Pinch analysis matches hot streams with cold ones across the whole plant at a minimum approach of 5 K. The resulting exchangers save {{unit.HXN1001.extra.heating_saved | MW | 1f}} MW of heating utility for {{unit.HXN1001.installed_cost | M$ | 2f}} M$ of installed exchangers. In the twin the network is a black box: it is one unit with a cost and utility credits, and its individual matches are not drawn.',
        question: { prompt: 'Why can\'t the network recover all the heat that the condensers reject to cooling water?', answer: 'The big heat sinks are reboilers whose process side boils at about 100 °C or more (the beer column and rectifier bottoms), while most condenser heat is released at lower temperature (the beer-column and rectifier condensers near 80–95 °C, the evaporator\'s last-effect condenser well below that). With a 5 K minimum approach a hot stream can only heat a cold stream that is at least 5 K colder, so heat rejected below the pinch cannot serve the reboilers. Real plants raise the condensing temperature (pressure-staged or heat-pump columns) to recover more.' },
      },
      {
        title: 'Drying burns gas',
        focus: { type: 'unit', id: 'D610' },
        highlight: { units: ['D610', 'X611'], streams: ['s73', 's74', 's75'] },
        overlay: 'heat_duty',
        text: 'The drum dryer evaporates {{unit.D610.design.Evaporation | t/h | 1f}} t/h of water with hot gas from burning natural gas, and the thermal oxidizer burns more gas to clean the exhaust. Water removed mechanically by the centrifuges is far cheaper than water removed thermally.',
      },
      {
        title: 'Boiler and turbogenerator',
        focus: { type: 'unit', id: 'BT801' },
        highlight: { units: ['BT801', 'M510', 'Upgrading'], streams: ['biogas', 'solids_to_boiler_turbogenerator'] },
        overlay: 'power',
        text: 'The boiler raises {{unit.BT801.design.Flow rate | t/h | 0f}} t/h of steam. Its fuel is mostly purchased natural gas ({{unit.BT801.extra.natural_gas | t/h | 2f}} t/h), with biogas from wastewater treatment ({{unit.BT801.extra.biogas | t/h | 2f}} t/h) and a little corn-cleaning residue. The turbogenerator makes {{unit.BT801.extra.electricity_produced | 0f}} kW. Model rule: electricity = 0.85 × (0.80 × fuel heat − process-steam heat), and natural gas is added until that electricity exactly meets the plant\'s demand. Net electricity is therefore zero by construction, and part of the gas is burned only to make power (see the electricity-balance exercise). A real combined-heat-and-power plant is designed from steam conditions and turbine efficiency and usually imports or exports some power.',
      },
      {
        title: 'Electricity balance',
        focus: { type: 'unit', id: 'BT801' },
        overlay: 'power',
        text: 'The turbogenerator makes {{tea.electricity.produced | 0f}} kW and the plant consumes {{tea.electricity.consumed | 0f}} kW. The biggest consumers are the chiller ({{unit.CWP901.power | 0f}} kW), the cooling tower ({{unit.CT901.power | 0f}} kW), the dryer ({{unit.D610.power | 0f}} kW) and the air compressor ({{unit.K330.power | 0f}} kW). Production equals consumption in every scenario: that is the boiler model\'s rule (it buys natural gas until it does), not a design result.',
        question: { prompt: 'Why might buying natural gas to make your own electricity still make sense?', answer: 'Steam must be raised anyway for the process; passing it through a back-pressure turbine first turns part of its enthalpy into power at high efficiency (combined heat and power), usually cheaper than buying grid electricity.' },
      },
    ],
  },

  // ---------------------------------------------------------------- (f)
  {
    id: 'water-and-coproducts',
    title: 'Follow the water and the co-products',
    summary: 'Stillage to DDGS and corn oil, condensates to wastewater treatment, and treated water back to the process.',
    level: 2,
    minutes: 14,
    courses: ['balances', 'separations', 'reaction'],
    scenario: 'A',
    stops: [
      {
        title: 'Whole stillage',
        focus: { type: 'unit', id: 'H601' },
        highlight: { units: ['D201', 'MX7', 'H601', 'V601'], streams: ['sep_stillage', 's109'] },
        overlay: 'water',
        text: 'The beer-column bottoms ({{stream.sep_stillage.F_mass | t/h | 0f}} t/h) hold all the non-volatile corn material in a lot of water: {{stream.sep_stillage.massfrac.Water | %0}} water by mass. It is cooled to 87 °C and sent to the centrifuges. The water overlay shows how much water moves through this part of the plant.',
      },
      {
        title: 'Centrifuges: cake and thin stillage',
        focus: { type: 'unit', id: 'C603' },
        highlight: { units: ['C603', 'MH604'], streams: ['s63', 's64'] },
        overlay: 'mass_flow',
        text: 'Decanter centrifuges separate {{stream.s63.F_mass | t/h | 1f}} t/h of wet cake (wet distillers grains, {{stream.s63.massfrac.Water | %0}} water) from {{stream.s64.F_mass | t/h | 0f}} t/h of thin stillage. Mechanical dewatering is much cheaper than evaporation, so the cake moisture matters.',
      },
      {
        title: 'Backwater',
        focus: { type: 'unit', id: 'S1' },
        highlight: { units: ['S1', 'M501'], streams: ['backwater'] },
        overlay: 'water',
        text: '20.8 % of the thin stillage ({{stream.backwater.F_mass | t/h | 1f}} t/h) is split off. In a conventional dry-grind plant this backset returns to the slurry tank and saves fresh water; in this flowsheet it goes to wastewater treatment.',
        question: { prompt: 'What would recycling the backset to the slurry change?', answer: 'Less process water and less wastewater; but the dissolved solids, acids and salts would build up in the fermentor feed, which is why plants limit the backset fraction.' },
      },
      {
        title: 'Syrup and corn oil',
        focus: { type: 'unit', id: 'Ev607' },
        highlight: { units: ['V605', 'Ev607', 'C603_2'], streams: ['s69', 's70', 'crude_oil'] },
        overlay: 'mass_flow',
        text: 'The evaporator concentrates the remaining thin stillage to {{stream.s69.F_mass | t/h | 1f}} t/h of syrup and condenses {{stream.s70.F_mass | t/h | 0f}} t/h of water. A centrifuge skims {{stream.crude_oil.F_mass | 0f}} kg/h of corn oil from the syrup, a product worth {{stream.crude_oil.price | 2f}} $/kg.',
      },
      {
        title: 'DDGS',
        focus: { type: 'unit', id: 'D610' },
        highlight: { units: ['D610', 'MH612'], streams: ['s73', 'DDGS'] },
        overlay: 'mass_flow',
        text: 'Syrup and wet cake are blended and dried to 10 % moisture: {{stream.DDGS.F_mass | t/h | 1f}} t/h of DDGS, sold as animal feed at {{stream.DDGS.price | 3f}} $/kg. DDGS keeps the corn protein, fiber and fat, concentrated about three-fold because the starch is gone.',
        question: { prompt: 'Check the moisture: what is the water mass fraction of the DDGS stream?', answer: '{{stream.DDGS.massfrac.Water | %1}}, the dryer specification.' },
      },
      {
        title: 'Wastewater collection',
        focus: { type: 'unit', id: 'M501' },
        highlight: { units: ['M501', 'F302_P1', 'MX5', 'S1'], streams: ['mixed_wastewater_to_WWT', 'backwater', 'evap_vapor_and_vent_scrubber_effluent', 'spike_feed_condensate'] },
        overlay: 'water',
        text: 'Backwater, evaporator condensate and the spike-feed evaporator condensate combine into {{stream.mixed_wastewater_to_WWT.F_mass | t/h | 0f}} t/h of wastewater. It carries dissolved organics (residual sugar, acids, a little alcohol) that must be removed before the water can be reused.',
      },
      {
        title: 'Anaerobic treatment makes fuel',
        focus: { type: 'unit', id: 'R701' },
        highlight: { units: ['M701', 'R701', 'R702', 'M702', 'Upgrading'], streams: ['biogas_R701', 'biogas_R702', 'biogas'] },
        overlay: 'mass_flow',
        text: 'An internal-circulation reactor and an anaerobic membrane bioreactor turn most of the organics into biogas ({{stream.biogas.F_mass | 0f}} kg/h, methane and CO₂), which fuels the boiler. Each kilogram of COD removed can make about 0.25 kg of methane.',
      },
      {
        title: 'Aerobic polishing and sludge',
        focus: { type: 'unit', id: 'R703' },
        highlight: { units: ['R703', 'S701', 'S702', 'S703', 'M703'], streams: ['sludge'] },
        overlay: 'mass_flow',
        text: 'An aerobic filter removes the remaining organics. The biological sludge is thickened and centrifuged and leaves the plant ({{stream.sludge.F_mass | t/h | 2f}} t/h).',
      },
      {
        title: 'Reverse osmosis',
        focus: { type: 'unit', id: 'S704' },
        highlight: { units: ['S704'], streams: ['treated_R703', 'RO_treated_water', 'brine'] },
        overlay: 'water',
        text: 'Reverse osmosis recovers {{stream.RO_treated_water.F_mass | t/h | 0f}} t/h of clean water and rejects {{stream.brine.F_mass | t/h | 1f}} t/h of brine. The model fixes the water recovery at 98.7 %.',
      },
      {
        title: 'Water back to the process',
        focus: { type: 'unit', id: 'PWC901' },
        highlight: { units: ['PWC901', 'V307', 'V409', 'M302'], streams: ['RO_treated_water', 'D103_bottoms', 'recycled_process_water'] },
        overlay: 'none',
        text: 'The process water center combines RO permeate with the clean stripper bottoms and supplies {{unit.PWC901.design.Process water flow rate | t/h | 0f}} t/h of process water to the slurry tank, the scrubber and the dilution mixers. Fresh make-up is only {{unit.PWC901.design.Makeup water flow rate | t/h | 1f}} t/h.',
        question: { prompt: 'The cooling tower also needs make-up water. Which is larger, the process make-up or the cooling-tower make-up?', answer: 'Compare {{unit.PWC901.design.Makeup water flow rate | t/h | 1f}} t/h with {{stream.cooling_tower_makeup_water.F_mass | t/h | 1f}} t/h: in this model the cooling tower dominates fresh water use (and its 1 % evaporation rule probably underestimates it).' },
      },
    ],
  },

  // ---------------------------------------------------------------- (g)
  {
    id: 'where-the-money-goes',
    title: 'Where the money goes',
    summary: 'Capital and operating costs, revenues and the minimum selling price, and what a better strain changes.',
    level: 2,
    minutes: 12,
    courses: ['design'],
    scenario: 'A',
    stops: [
      {
        title: 'Installed cost at a glance',
        focus: { type: 'unit', id: 'BT801' },
        overlay: 'installed_cost',
        text: 'The installed-cost overlay colours each unit by its bare-module installed cost. The plant\'s installed equipment totals {{tea.installed_equipment_cost | M$ | 0f}} M$ and its total capital investment {{tea.TCI | M$ | 0f}} M$. The boiler and turbogenerator alone is {{unit.BT801.installed_cost | M$ | 0f}} M$.',
        question: { prompt: 'Is the installed cost here larger or smaller than a Lang-factor estimate would give?', answer: 'This model applies each unit\'s own bare-module factor and no Lang factor, so it carries no separate indirect, field, contingency or site costs. A Lang factor (≈ 4–5 for fluid plants) applied to the purchase cost would typically give a higher total.' },
      },
      {
        title: 'The fermentors',
        focus: { type: 'unit', id: 'V406' },
        overlay: 'installed_cost',
        text: 'The {{unit.V406.design.Number of reactors | 0f}} fermentors cost {{unit.V406.installed_cost | M$ | 1f}} M$ installed. Their size is set by productivity: a faster strain or a shorter batch shrinks them.',
      },
      {
        title: 'Separation equipment',
        focus: { type: 'unit', id: 'U201' },
        overlay: 'installed_cost',
        text: 'The molecular sieves ({{unit.U201.installed_cost | M$ | 1f}} M$), the beer column ({{unit.D201.installed_cost | M$ | 1f}} M$) and the rectifier ({{unit.D202.installed_cost | M$ | 1f}} M$) make up the ethanol train. The DDGS train is also expensive: centrifuges {{unit.C603.installed_cost | M$ | 1f}} M$, dryer {{unit.D610.installed_cost | M$ | 1f}} M$.',
      },
      {
        title: 'Corn dominates operating cost',
        focus: { type: 'unit', id: 'MH101' },
        overlay: 'none',
        text: 'Corn costs {{stream.corn.cost | M$/y | 0f}} M$ per year of {{tea.material_cost | M$ | 0f}} M$ of materials. The annual operating cost is {{tea.AOC | M$ | 0f}} M$. In a corn ethanol plant the feedstock, not the equipment, sets most of the product cost.',
        question: { prompt: 'What fraction of the material cost is corn?', answer: '{{stream.corn.cost | M$/y | 1f}} ÷ {{tea.material_cost | M$ | 1f}} M$ per year.' },
      },
      {
        title: 'Revenues',
        focus: { type: 'unit', id: 'V513' },
        highlight: { units: ['V513', 'MH612', 'C603_2'], streams: ['ethanol', 'DDGS', 'crude_oil'] },
        overlay: 'none',
        text: 'Sales are {{tea.sales | M$ | 0f}} M$ per year: ethanol {{stream.ethanol.cost | M$/y | 0f}} M$, DDGS {{stream.DDGS.cost | M$/y | 0f}} M$, corn oil {{stream.crude_oil.cost | M$/y | 1f}} M$. Electricity sold to the grid, if any, appears as a negative utility cost rather than as a sale.',
      },
      {
        title: 'MPSP and IRR',
        focus: { type: 'unit', id: 'V513' },
        overlay: 'none',
        text: 'The minimum product selling price (MPSP) is the ethanol price at which the plant just earns a 15 % internal rate of return: {{tea.MPSP.ethanol | 3f}} $/kg, or {{tea.MESP_per_GGE | 2f}} $ per gallon of gasoline equivalent. At the market price of {{tea.prices.ethanol | 3f}} $/kg the IRR is {{tea.IRR | %1}}.',
        question: { prompt: 'The IRR is below 15 %. Is the MPSP above or below the market price?', answer: 'Above: the plant would need a higher price than the market\'s to reach the 15 % hurdle.' },
      },
      {
        title: 'A better strain',
        focus: { type: 'unit', id: 'V406' },
        scenario: 'opt_PI_TRY_informed',
        overlay: 'installed_cost',
        text: 'Switch to the optimized co-producing strain. Installed equipment is {{tea.installed_equipment_cost | M$ | 0f}} M$ (scenario A: {{@A:tea.installed_equipment_cost | M$ | 0f}} M$); sales rise to {{tea.sales | M$ | 0f}} M$ (A: {{@A:tea.sales | M$ | 0f}} M$) because isobutanol sells for more per kilogram than ethanol.',
      },
      {
        title: 'The verdict',
        focus: { type: 'unit', id: 'V514' },
        overlay: 'installed_cost',
        text: 'Ethanol MPSP falls to {{tea.MPSP.ethanol | 3f}} $/kg (A: {{@A:tea.MPSP.ethanol | 3f}}) and the IRR is {{tea.IRR | %1}} (A: {{@A:tea.IRR | %1}}). The gain comes mostly from revenue, not from cheaper equipment: the strain changes what the plant sells.',
        question: { prompt: 'Why is the ethanol MPSP lower for the co-producer even though it makes less ethanol?', answer: 'MPSP is solved with the other products at their market prices. Isobutanol revenue covers part of the costs, so ethanol needs a lower price to reach the same IRR.' },
      },
    ],
  },

  // ---------------------------------------------------------------- (h)
  {
    id: 'control-and-safety',
    title: 'Process control and safety of feeding and aeration',
    summary: 'What is measured, what is manipulated, and which hazards the fermentation section must manage.',
    level: 3,
    minutes: 10,
    courses: ['control'],
    scenario: 'A',
    stops: [
      {
        title: 'The control problem',
        focus: { type: 'unit', id: 'V406' },
        highlight: { units: ['S301', 'F301', 'M301', 'F302', 'M302', 'V406', 'K330', 'V330'], streams: [] },
        overlay: 'none',
        text: 'The fermentation section has four kinds of handles: the split of mash between the two feed trains, the evaporation in each train, the dilution water in each train, and the air flow. The controlled variables are the glucose concentration of each feed, the glucose in the broth, the aeration end and the broth temperature.',
      },
      {
        title: 'Feed concentration: ratio control',
        focus: { type: 'unit', id: 'M301' },
        highlight: { units: ['F301', 'M301'], streams: ['dilution_water_1', 'glucose_initial_feed'] },
        overlay: 'glucose',
        text: 'Each train sets its glucose concentration with two actuators acting in opposite directions: the evaporator removes water, the mixer adds it in a set ratio to the sugar. In the plant this is ratio control (dilution water proportional to the measured sugar flow) trimmed by a concentration measurement (refractometer or density).',
        question: { prompt: 'Why use a ratio to the sugar flow rather than a fixed water flow?', answer: 'A ratio controller rejects changes in mash flow immediately (feed-forward), keeping the concentration constant without waiting for a measurement to drift.' },
      },
      {
        title: 'Spikes: on-off control of glucose',
        focus: { type: 'unit', id: 'V406' },
        overlay: 'glucose',
        text: 'The spike rule is an on-off (bang-bang) controller with a dead band: no feed while glucose is above {{feeding.threshold_conc | 1f}} g/L, a dose that restores {{feeding.target_conc | 1f}} g/L when it reaches the threshold. A real plant would measure glucose online (or infer it from CO₂ evolution) and feed continuously or in pulses.',
      },
      {
        title: 'Limits: spike cap and volume',
        focus: { type: 'unit', id: 'V406' },
        overlay: 'glucose',
        text: 'Every spike adds volume, so the strategy caps the number of spikes ({{feeding.max_n_spikes | 0f}} here) and the model refuses any policy whose final volume exceeds 20 times the initial charge. A vessel that overfills foams over into the vent: in practice, level and foam detection with antifoam dosing are standard on fermentors.',
      },
      {
        title: 'Ending aeration',
        focus: { type: 'unit', id: 'K330' },
        highlight: { units: ['K330', 'V330'], streams: ['pressurized_air', 's84'] },
        overlay: 'none',
        text: 'Aeration stops when the biomass reaches 5 g/L or after 25 h, whichever comes first; here at {{fermentation.events.aeration_end | 1f}} h. The air flow is sized at twice the oxygen the yeast consume while aerated. In the kinetic model a vessel oxygen-transfer capacity k_La·C* (40 mmol/L/h) caps the respiration rate.',
        question: { prompt: 'What could go wrong if the air supply failed during the aerobic stage?', answer: 'Less biomass would be grown before the anaerobic stage; the batch would then be slower (lower productivity) and might not finish its glucose, lowering yield. Ethanol production itself does not need oxygen.' },
      },
      {
        title: 'Temperature: loss of cooling',
        focus: { type: 'unit', id: 'CWP901' },
        highlight: { units: ['V406', 'CWP901'], streams: [] },
        overlay: 'heat_duty',
        text: 'Fermentation releases {{unit.V406.design.Reactor duty | abs | MW | 1f}} MW. If the chilled water fails, the broth warms; above about 35–38 °C yeast slows and dies, and the batch can stall with sugar left. Temperature control (chilled-water flow to the coils or external exchanger) is the fermentor\'s most important loop.',
      },
      {
        title: 'CO₂ and alcohol vapour',
        focus: { type: 'unit', id: 'V409' },
        highlight: { units: ['V406', 'V409'], streams: ['fermentation_vent', 's41'] },
        overlay: 'none',
        text: 'The vent carries {{stream.fermentation_vent.comp.CO2 | t/h | 1f}} t/h of CO₂. CO₂ is denser than air and collects in pits and closed vessels: confined-space entry into a fermentor needs ventilation and gas testing. The vent also carries ethanol vapour, flammable between about 3.3 and 19 vol % in air, which the scrubber removes.',
      },
      {
        title: 'Contamination and cleaning',
        focus: { type: 'unit', id: 'CIP901' },
        highlight: { units: ['CIP901', 'V406'], streams: [] },
        overlay: 'none',
        text: 'Lactic-acid bacteria compete with yeast for sugar. Each batch cycle includes 3 h for emptying and clean-in-place, and the CIP package is a dedicated facility. Fed-batch operation with long batches makes contamination control more demanding than a short batch.',
      },
    ],
  },
];
