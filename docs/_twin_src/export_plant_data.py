# -*- coding: utf-8 -*-
# NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
# Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
#
# This module is under the MIT open-source license. See
# https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
# for license details.
"""Export the isobutanol biorefinery to ``data/plant_data.json``.

Runs the real BioSTEAM flowsheet of ``nskinetics.biorefineries.isobutanol``
once per scenario and writes everything the 3D digital twin shows: topology,
per-scenario stream and unit results, the ``V406`` fermentation trajectory,
the kinetic parameters behind it and the techno-economic analysis. The schema
is section 1 of the contracts in ``README.md`` (this directory); the keys this
exporter adds beyond it are listed under *Schema additions* below.

Usage
-----
::

    python docs/_twin_src/export_plant_data.py                      # everything
    python docs/_twin_src/export_plant_data.py --scenarios A B opt_PI_TRY_informed
    python docs/_twin_src/export_plant_data.py --scenarios opt_IBO_titer \\
        --parts-dir /tmp/twin_parts --reuse-parts                   # add one, keep the rest
    python docs/_twin_src/export_plant_data.py --parts-dir /tmp/twin_parts \\
        --reuse-parts --feeding-surface A                           # redo nothing but merge

Needs NSKinetics with the ``isobutanol`` extra. About one minute per scenario
once the numba caches are warm (several minutes the first time); the full
export (ten scenarios, the phase-equilibrium curves and the two
feeding-strategy surfaces of ``SURFACE_GRIDS``) takes about an hour on an
idle machine.
``--scenarios`` alone leaves the surfaces out unless ``--feeding-surface``
names them.

How it runs (``running_analyses.rst``: one simulating process at a time, one
``load()`` per process, one scenario per fresh process): the parent process
never imports the flowsheet. For each scenario it starts ONE worker
subprocess (``--worker SCENARIO --part FILE``), waits for it, and only then
starts the next. A worker builds the default both-trains flowsheet
(``isobutanol.load()``), applies the scenario (``scenarios.load_scenario``),
simulates it ``--n-sims`` more times (``model_specification`` +
``solve_TEA``, as ``smoke.py`` does), checks the result and writes a part
file. The parent then merges the parts: static topology from the default
scenario's part (every other part must have the same topology), the union of
the chemicals, and one ``scenarios[id]`` record per part. Names, labels and
descriptions are re-read from the tables of this module at merge time, so
wording changes only need ``--reuse-parts``; ``--refresh-notes`` rewrites
``meta.notes`` alone, from the file itself. Two of the notes are statements
about the export (how close the MPSPs are to the documented pins, which
units are inactive) and are derived from the scenario records
(``make_notes``).

A scenario whose worker fails, does not converge, breaks the fermentor's
spike-feed balance or is unstable between simulations is NOT written: the
parent lists it under ``meta.excluded`` and exits non-zero. An MPSP more
than ``--pin-tolerance`` away from the documented pin is kept but flagged
in ``scenarios[id].validation.issues`` and ``meta.warnings``.

After the scenarios, still one process at a time: a worker that needs no
flowsheet computes the binary phase-equilibrium curves of ``thermo`` with
the flowsheet's property package (``--thermo-worker``), and one worker per
scenario of ``--feeding-surface`` re-simulates the flowsheet over a grid of
feeding strategies (``--surface-worker SCENARIO``), and one more
(``--surface-pass 2``) simulates the spike caps that were added to its grid
later. Each writes a part file (``thermo.json``,
``feeding_surface_<scenario>.json``, ``feeding_surface_<scenario>_pass2.json``)
that ``--reuse-parts`` picks up like the scenario parts. The one-at-a-time TEA sensitivities are
computed at the end of each scenario worker, on the flowsheet it has just
converged. Output files are written to a temporary file and renamed, so a
reader never sees half a file.

Schema additions (beyond README section 1)
-----------------------------------------
Conventions: numbers are rounded to 6 significant digits (trajectories to 5);
magnitudes below 1e-12 are written as 0; non-finite numbers as ``null``.

``meta``
    ``schema_version``, ``python``, ``scenario_order``; ``versions`` also
    carries ``tellurium``, ``libroadrunner``, ``numpy`` and ``numba``;
    ``utility_agents`` (id, kind
    ``heating``/``cooling``, ``T`` K, ``P`` Pa of every heat-utility agent);
    ``unit_conventions`` (text); ``excluded`` (scenarios that failed, with
    reasons) and ``warnings``.
``chemicals[]``
    ``state``: ``l``/``g``/``s`` when thermosteam locks the phase, else null.
``areas[]``
    ``group``: the BioSTEAM unit-group name the area is built from.
``units[]`` (static)
    ``aux``: names of BioSTEAM auxiliary units (condenser, reboiler, ...).
    ``ins`` / ``outs`` hold ``null`` for an inlet port nothing is connected
    to (BioSTEAM docks an anonymous empty stream there; the exporter fails
    the scenario if such a port ever carries flow).
``streams[]`` (static)
    ``label`` (the BioSTEAM ID; empty for an anonymous stream, whose ``id``
    is synthetic: ``<unit>_in<k>`` / ``<unit>_out<k>``), ``name`` (short
    human name, or null) and ``supplied_by`` (``"PWC901"`` for the water
    streams the process water center balances, else absent).
    Duplicate BioSTEAM stream IDs are disambiguated with the unit they
    touch (``natural_gas`` -> ``natural_gas_BT801``).
``scenarios[id]``
    ``validation``: ``ok``, ``issues``, ``pins`` (documented MPSPs),
    ``pin_deviation`` (relative), ``MPSP_stability`` (relative change between
    the last two simulations), ``convergence`` (``last_convergence`` of the
    package), ``spike_feed_residual``, ``trace_products`` (products below
    100 kg/h, whose MPSP is not a meaningful number) and ``n_simulations``.
    ``mass_balance``: ``in`` / ``out`` (kg/h over all boundary streams),
    ``residual`` (= in - out), ``relative_residual`` and ``unit_residuals``
    (kg/h in - out of every unit that does not conserve mass to 1e-3 kg/h:
    combustion air that is not an inlet, the kinetic model's carbon closure,
    the fire-water tank that has no outlet, ...).
``scenarios[id].feeding``
    ``spike_conc`` (g/L), ``n_spikes`` (spikes actually fired),
    ``split_to_initial_feed`` (S301), ``initial_feed_conc`` /
    ``spike_feed_conc`` (g glucose per L water actually delivered),
    ``evaporator_V`` and ``water_to_sugar_mol_ratio`` of the two feed trains.
``scenarios[id].kinetics``
    ``model`` (name, Antimony file, compartment/volume handling),
    ``parameters`` (every constant global parameter AS USED by the accepted
    run, i.e. with ``k_7``/``k_8`` derated by the enzyme burden),
    ``initial`` (state at t = 0), ``spike`` (trigger, target, feed
    concentration, requested and accepted spike cap, retry rule),
    ``aeration``, ``burden`` (on/off, intended and used ``k_7``/``k_8``, the
    burden factor and the proteome terms ``Phi_M``, ``F_flex``, ``phi_T``),
    ``tau_rule``, ``integration`` (grid and tolerances) and ``notes``.
``scenarios[id].streams[sid]``
    ``x_solids`` (mass fraction of solid-state chemicals). ``phase`` is
    ``s`` when that fraction is at least 0.5 even though BioSTEAM carries the
    stream as a liquid (corn, wet cake, DDGS). ``price`` of a stream that a
    unit declares as a stream utility (natural gas, ash disposal, reverse
    osmosis water) is the utility price BioSTEAM charges for it.
``scenarios[id].units[uid]``
    ``F_mass_in`` / ``F_mass_out`` (kg/h) and the class-specific ``extra``
    (SI: m, m2, m3, kW, kJ/h, K, Pa, kg/h; times in h; a ``flow`` copied
    from the design carries ``flow_units``); ``design`` keeps BioSTEAM's own
    units.
    ``active`` is false when no stream of the unit carries flow (for the
    port-less facilities: when it has no installed cost). Two flags in
    ``extra``: ``bypassed`` (the unit passes its feed through without design
    or cost: an evaporator with nothing to evaporate, a column with no light
    key) and ``heat_utilities_counted_twice`` (BioSTEAM lists the same duty
    twice for this unit, see ``meta.notes``; ``duty`` is the booked total).
    ``power`` of the boiler-turbogenerator is net (negative = produces).
    A heat utility with a negative duty on a heating agent, or a positive
    one on a cooling agent, is that agent being PRODUCED (boiler, cooling
    tower, chiller, heat exchanger network savings).
``scenarios[id].units[uid].extra`` of a distillation column
    ``stages``: ``x``, ``y`` (mole fraction of the LIGHT key, binary basis)
    and ``T`` (K) of BioSTEAM's McCabe-Thiele steps, from the reboiler up.
    ``x[0] = y[0] = x_bot``; for ``i >= 1`` the step goes up to the
    equilibrium curve, ``y[i] = y_eq(x[i-1])`` at ``T[i-1]``, then across to
    an operating line, ``x[i] = (y[i] - intercept) / slope``: the stripping
    line while that lands below ``x_m`` and the rectifying line from then on;
    the last ``x`` is ``y_top``.
    ``mccabe_thiele``: ``light_key``, ``heavy_key``, ``P`` (Pa), ``zf``
    (light key in the feed, binary basis), ``q`` (liquid fraction of the
    feed as used; ``q_feed`` before BioSTEAM nudges a saturated liquid to
    0.9999), ``y_top``, ``x_bot``, ``Rmin``, ``R``, ``k`` (= R / Rmin),
    ``rectifying_line``, ``stripping_line`` and ``q_line`` (each ``slope``
    and ``intercept`` of y = slope x + intercept; the q-line of a saturated
    liquid is nearly vertical, so draw it from (zf, zf) to (x_m, y_m)),
    ``x_m`` / ``y_m`` (where the three lines meet) and ``equilibrium``: the
    ``thermo`` ``system`` the
    steps were made on, its ``curve`` (``vle``: ``thermo[system]``;
    ``homogeneous``: ``thermo[system].homogeneous``, the single-liquid curve)
    and ``x_is_first_species`` (false for D204, whose light key is water:
    use 1 - x and 1 - y of the isobutanol-water curve).
    ``mccabe_thiele_valid``: false when the staircase is not a textbook
    construction (``mccabe_thiele_reason`` says why in one line); the steps
    below the last one are still meaningful.
``scenarios[id].fermentation``
    ``t`` and ``series`` are a DOWNSAMPLED view of the simulation output (at
    most ``--fermentation-max-points`` = 400 of its rows, see
    ``downsample_fermentation``): ``n_full`` is the
    number of rows of the full output and ``downsampling`` holds ``rows``
    (the indices kept: row numbers of the kinetic output, as in
    ``fermentation_reference.json``),
    ``n_points``, ``max_points``, ``tolerance``, ``max_error`` and
    ``method``.
    ``definitions`` (text), ``events.tau_max``; ``results`` also has
    ``cell_density``, ``active_cell_density``, ``glucose_residual``, ``acetate``,
    ``combined_yield``, ``volume_ratio``, ``ethanol_yield_consumed``,
    ``isobutanol_yield_consumed``; ``seriesMeta[key].var`` names the model
    selection.
``scenarios[id].tea``
    ``MPSP_stream`` (not purity-adjusted, $/kg of product stream), ``PI``,
    ``FCI``, ``working_capital``, ``purchase_cost``,
    ``annual_depreciation``, ``electricity`` (kW consumed / produced / net
    and $/y), ``purity``, ``recovery``, ``parameters`` (TEA assumptions),
    ``other_groups`` (the unit-less cost groups of the package: turbogenerator,
    natural gas, fixed operating cost, excess electricity; same record shape
    as ``by_area`` with ``area: null`` and a ``group`` name) and ``checks``
    (closure of the cost breakdown against the TEA totals).
    ``by_area`` duties are kJ/h, ``power`` kW, ``installed_cost`` $ and
    ``material_cost`` $/y, read from the package's unit-group metrics;
    ``material_cost`` is its "Operating cost" column (priced feeds and
    stream utilities of the group). ``by_area`` and ``other_groups``
    together add up to ``installed_equipment_cost`` and to ``AOC``: the
    ``boiler`` area carries the boiler share of BT801 and
    ``other_groups.turbogenerator`` the rest. Each ``by_area`` record also
    names its ``group``.
    ``cost_breakdown`` kinds: ``material`` (sums to ``material_cost``),
    ``utility`` (``utility_cost``), ``fixed`` (``FOC``), ``sales``
    (``sales``); items that are one stream carry its ``stream`` id.
    ``prices`` is keyed by stream id for every priced boundary stream
    ($/kg of stream), plus ``ethanol`` / ``isobutanol`` (market price,
    $/kg of the pure chemical; the product STREAM prices are these times
    the purity), ``electricity`` ($/kWh) and BioSTEAM's stream-utility
    names in lower case.

``scenarios[id].tea.sensitivity[]``
    One record per parameter (``extract_sensitivity``): ``parameter``,
    ``label``, ``units``, ``baseline``, ``baseline_index``, ``values`` (nine,
    increasing, the baseline among them), ``applied`` (how the value is
    set), ``applicable`` (false for the isobutanol price when none is sold:
    every response is then null) and the responses ``MPSP_ethanol``,
    ``MPSP_isobutanol`` ($/kg, purity-adjusted, each solved at the hurdle
    IRR with the other product at its market price), ``IRR`` and ``NPV``
    ($, at market prices), one list each, aligned with ``values``. A
    response that is not a function of the parameter is all null (a
    product's MPSP against its own market price, the IRR against the hurdle
    IRR), as is the MPSP of a product that is not made.
``thermo``
    ``model``, ``models``, ``P`` (Pa), ``convention``, ``column_pressures``,
    ``notes`` and two binary systems, both in mole fraction of their FIRST
    species: ``ethanol_water`` (``species``, ``P``, ``x``, ``y``, ``T`` K,
    ``relative_volatility``, ``azeotrope {x, T}``, ``Tb``, ``by_pressure``)
    and ``isobutanol_water`` (the same arrays for the physical diagram, flat
    across the miscibility gap; ``lle {x_aqueous, x_organic, T,
    y_azeotrope}``; ``homogeneous {x, y, T, relative_volatility}``;
    ``binodal {T, x_aqueous, x_organic}``; ``decanter {T, x_aqueous,
    x_organic}``; ``Tb``; ``consistency``; ``by_pressure``). See
    ``run_thermo_worker``.
``feeding_surface[scenario]``
    ``axes {target_conc, max_n_spikes}``, ``axis_units``,
    ``threshold_offset`` and ``threshold_conc`` (the spike threshold of each
    target: target - offset), ``spike_conc``, ``tau_max``, ``tau_step``,
    ``indexing``, ``status`` (``ok`` / ``failed`` / ``not_run`` per grid
    point) and ``messages {"i,j": reason}``.

    The per-node fields, all indexed ``[i][j]`` at ``target_conc[i]``,
    ``max_n_spikes[j]`` and null where the point is not ok:
    ``metrics {name: [[...]]}`` (``units`` and ``definitions`` describe
    them), among them the fermentor design ``number_of_reactors`` (integer,
    V406 "Number of reactors") and ``reactor_volume`` (m3 of one fermentor),
    and ``changed_units[i][j]``: the ids, in the order of the ``units``
    array, of the units whose ``active`` or ``extra.bypassed`` flag at that
    node differs from the baseline strategy's (``[]`` where the same units
    run; e.g. the spike-feed train that switches off at a cap of 0).

    ``discrete`` lists the names of the per-node fields that are not
    continuous: every field with integer, boolean or array values, i.e.
    ``["n_spikes", "number_of_reactors", "changed_units"]``. The plant
    response jumps where one of them changes, so a consumer may interpolate
    the other (continuous) fields only between nodes at which every field of
    ``discrete`` is equal, and must not blend across a pair that differs.
    ``plant_states[]`` are the distinct sets of switched-off units met on the
    grid, each ``{inactive_units, bypassed_units, changed_units, n_nodes}``
    (ids with ``active`` false, with ``extra.bypassed`` true, with either
    flag different from ``plant_states[0]``, which is the state of the
    baseline strategy, and the number of ok nodes in that state); every
    node's ``changed_units`` is that of one of them. The flags are computed
    by the code that writes ``scenarios[id].units[uid]``.

    tau is NOT continuous in the strategy either: it is always a row of the
    kinetic model's 1000-row output (``tau_step`` = ``tau_max`` / 999 =
    0.120 h apart); the model yields no tau in between, so there is no
    un-quantised tau to store.

    ``baseline_point`` (``target_conc``, ``max_n_spikes``,
    ``threshold_conc``, ``index``, ``metrics`` and ``changed_units``: the
    baseline simulated before the grid, and ``metrics_resimulated_last``,
    the continuous metrics of one more simulation after it; with the grid
    point itself that is three simulations of one strategy, alike to the
    convergence of the recycle loops), ``counts``, ``simulation_seconds``,
    ``passes`` and ``notes``.

    ``repeatability {n_groups, n_simulations, relative_spread {metric:
    value}}`` is that agreement, measured: wherever a cap does not bind (the
    nodes of one target that fired the same number of spikes) and at the
    baseline, one strategy was simulated more than once, and
    ``relative_spread[metric]`` is the largest (max - min) / max |value|
    among the simulations of one strategy. In scenario A the MPSP repeats to
    4e-5; in opt_PI_TRY_informed, whose co-product MPSP is a small difference
    of large cash flows, only to 1e-3. A difference between two nodes that is
    not larger than this is noise, not a response of the plant.

    The grid is ``SURFACE_GRIDS``. A node's values depend, at the level of
    the recycle tolerance, on the nodes simulated before it in the same
    process, so a grid is refined without touching what it had: the targets
    of ``refine_target_conc`` are simulated after the other targets (same
    process, the earlier nodes in the order they always had) and the caps of
    ``refine_max_n_spikes`` in a second process (``passes[1]``: every target
    at those caps, the baseline first and last again). ``passes[]`` records
    this: ``{pass, target_conc, later_target_conc, max_n_spikes, n_nodes,
    counts, simulation_seconds, baseline_first, baseline_last}``. See
    ``run_surface_worker`` and ``combine_surface_passes``.

A second file, ``data/fermentation_reference.json`` (``--reference-out``),
holds the RoadRunner state trajectory of ``V406`` (6 significant digits,
22 columns) that the tests check the JavaScript kinetics port and the
downsampling against. It is a test fixture; the application does not load it.

``scenarios[id]``
    every one of the 1000 output rows, for the scenarios of
    ``--reference-full`` (default ``REFERENCE_FULL_SCENARIOS``: A, B and
    opt_PI_TRY_informed): ``kinetics`` and ``feeding`` (the blocks of
    ``plant_data.json``, repeated), ``events``, ``results``, ``columns``,
    ``rows[row][column]``, ``tau_index``, ``tau_index_stop_aeration``.
``sparse_scenarios[id]``
    a sample of the rows, for every other scenario (their inputs are
    ``scenarios[id].kinetics`` and ``.feeding`` of ``plant_data.json``):
    ``events``, ``results``, ``columns``, ``n_rows`` (rows of the whole
    output), ``row_indices`` and ``rows`` (``rows[k]`` is output row
    ``row_indices[k]``), ``column_range {column: [min, max]}`` over the whole
    output, ``downsampling_check_rows {series: row}``, ``tau_index``,
    ``tau_index_stop_aeration``. The sample is every ``sparse_row_step``-th
    row and the last, the rows of tau and of the end of aeration, both rows
    of every step of the spike count and of the aeration flag, and for each
    series of the downsampled view the row at which straight lines between
    the view's rows are furthest from the output
    (``downsampling_check_rows``). See ``sparse_reference``.

Whole numbers are written without a decimal point in both.
"""
import argparse
import datetime
import json
import math
import os
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_OUT = os.path.join(HERE, 'data', 'plant_data.json')
DEFAULT_REFERENCE_OUT = os.path.join(HERE, 'data', 'fermentation_reference.json')

SCHEMA_VERSION = 1
DEFAULT_SCENARIO = 'A'
#: $/GGE per $/kg of ethanol (isobutanol docs, "Conventions").
USD_PER_KG_TO_USD_PER_GGE = 4.45775
#: Flows below this are omitted from ``comp`` [kg/h].
FLOW_TOL = 1e-6
#: A product stream below this is a trace co-product [kg/h]: its MPSP is
#: exported but not held to the documented pin or to the stability check.
TRACE_PRODUCT_FLOW = 100.0

#%% Static tables

#: scenario id -> (label, description). Order = ``scenarios.SCENARIOS``.
SCENARIO_INFO = {
    'A': ('A · wild-type ethanol, fed-batch',
          'Wild-type S. cerevisiae ethanol strain (isobutanol pathway off) '
          'run fed-batch: glucose spikes during the aerobic growth stage, '
          'then anaerobic batch to glucose exhaustion. The baseline of the '
          'case study.'),
    'B': ('B · engineered co-producer, batch',
          'Engineered ethanol + isobutanol co-producing strain run as a '
          'plain batch (no spikes). The reference build of the case study; '
          'its Adh6 constant k_17 is still too high, so the documentation '
          'treats it as provisional.'),
    'opt_PI_uninformed': (
        'PI optimum · uninformed',
        'Best design of the profitability campaign started from scratch. It '
        'never left the ethanol basin: an improved ethanol strain with no '
        'isobutanol.'),
    'opt_PI_TRY_informed': (
        'PI optimum · TRY-informed (flagship)',
        'Best design (trial #1912) of the profitability campaign preloaded '
        'with the titer, rate and yield campaigns: the flagship ethanol + '
        'isobutanol co-producer.'),
    'opt_IBO_titer': (
        'Isobutanol titer optimum',
        'Strain and feeding design that maximizes the isobutanol titer.'),
    'opt_IBO_yield': (
        'Isobutanol yield optimum',
        'Strain and feeding design that maximizes the isobutanol yield on '
        'glucose; its broth is slow and dilute, so it needs far more '
        'capital.'),
    'opt_IBO_productivity': (
        'Isobutanol productivity optimum',
        'Strain and feeding design that maximizes the isobutanol volumetric '
        'productivity.'),
    'opt_EtOH_titer': (
        'Ethanol titer optimum',
        'Strain and feeding design that maximizes the ethanol titer.'),
    'opt_EtOH_yield': (
        'Ethanol yield optimum',
        'Strain and feeding design that maximizes the ethanol yield on '
        'glucose.'),
    'opt_EtOH_productivity': (
        'Ethanol productivity optimum',
        'Strain and feeding design that maximizes the ethanol volumetric '
        'productivity.'),
}

#: BioSTEAM unit-group name -> (area id, name, code, description). The
#: areas are exported in the package's group order; the code follows the
#: numbering of the area's units (V6xx, R7xx, BT801, CT901, HXN1001).
#: Groups without units are reported under tea.other_groups.
AREA_INFO = {
    'feedstock acquisition': (
        'feedstock_acquisition', 'Corn receiving and storage', '100',
        'Corn is received, conveyed and stored in silos before milling.'),
    'feedstock saccharification': (
        'feedstock_saccharification', 'Milling, liquefaction and saccharification', '200',
        'Cleaned corn is hammer-milled, slurried, jet-cooked, liquefied with '
        'alpha-amylase and saccharified with glucoamylase into a glucose mash.'),
    'sugar solution preparation': (
        'sugar_solution_preparation', 'Sugar solution preparation', '300',
        'The mash is split into an initial-feed train and a spike-feed '
        'train; each is concentrated in a multi-effect evaporator or diluted '
        'to the glucose concentration the feeding strategy asks for.'),
    'fermentation': (
        'fermentation', 'Fermentation', '400',
        'Yeast converts glucose to ethanol and isobutanol in fed-batch '
        'fermentors driven by the NSKinetics kinetic model, with compressed '
        'air during the aerobic growth stage.'),
    'alcohol recovery': (
        'alcohol_recovery', 'Alcohol recovery', '500',
        'The beer and the scrubbed vent alcohols go to the beer column, '
        'which takes both alcohols overhead, and to the rectifier that '
        'splits ethanol from isobutanol.'),
    'ethanol purification': (
        'ethanol_purification', 'Ethanol purification', '510',
        'Rectifier overhead is superheated, dried on molecular sieves and '
        'condensed to fuel-grade ethanol; a second, ethanol-only train '
        'stands idle unless the broth is routed to it.'),
    'isobutanol purification': (
        'isobutanol_purification', 'Isobutanol purification', '520',
        'A stripper, a decanter and a drying column cross the '
        'isobutanol-water heteroazeotrope without a solvent to give dry '
        'isobutanol.'),
    'storage and handling': (
        'storage_and_handling', 'Storage and handling', '650',
        'Beer well, ethanol day tank, denaturant blending, product tanks '
        'and DDGS loadout.'),
    'DDGS recovery': (
        'DDGS_recovery', 'DDGS and corn oil recovery', '600',
        'Whole stillage is centrifuged, the thin stillage evaporated to '
        'syrup, corn oil skimmed, and wet cake plus syrup dried to DDGS.'),
    'wastewater treatment': (
        'wastewater_treatment', 'Wastewater treatment', '700',
        'Process condensates are treated anaerobically (biogas to the '
        'boiler) and aerobically, then polished by reverse osmosis for '
        'reuse.'),
    'heat exchanger network': (
        'heat_exchanger_network', 'Heat exchanger network', '1000',
        'Pinch-based heat integration that matches hot and cold process '
        'streams to cut steam and cooling demand.'),
    'boiler': (
        'boiler', 'Boiler and turbogenerator', '800',
        'Natural gas, biogas and corn fines are burned to raise process '
        'steam; the turbogenerator makes the plant\'s electricity.'),
    'cooling utility facilities': (
        'cooling_utility_facilities', 'Cooling utilities', '900',
        'Cooling tower and chilled water package that reject the process '
        'cooling duties.'),
    'other facilities': (
        'other_facilities', 'Other facilities', '950',
        'Process water center, clean-in-place, plant air and fire water.'),
}

#: Python class name -> equipment kind (README section 3).
KIND_BY_CLASS = {
    'GrainHandling': 'grain_handling', 'CleaningSystem': 'grain_handling',
    'DDGSHandling': 'grain_handling', 'CornStorage': 'silo',
    'HammerMill': 'hammer_mill', 'WetDDGSConveyor': 'conveyor',
    'MilledCornSurgeTank': 'hopper', 'MilledCornHopper': 'hopper',
    'MilledCornWeighTank': 'hopper', 'LimeHopper': 'hopper',
    'AmmoniaTank': 'tank', 'AlphaAmylaseTank': 'tank', 'YeastTank': 'tank',
    'CookedSlurrySurgeTank': 'tank',
    'SlurryMixTank': 'mix_tank', 'Liquefaction': 'mix_tank', 'MixTank': 'mix_tank',
    'StorageTank': 'storage_tank', 'JetCooker': 'jet_cooker', 'Pump': 'pump',
    'IsothermalCompressor': 'compressor', 'IsenthalpicValve': 'valve',
    'HXutility': 'heat_exchanger', 'HXprocess': 'heat_exchanger',
    'MultiEffectEvaporator': 'evaporator',
    'FermentationSaccharomycesEthanolIsobutanol': 'fermentor',
    'VentScrubber': 'scrubber',
    'BinaryDistillation': 'distillation_column',
    'ShortcutColumn': 'distillation_column',
    'MolecularSieve': 'molecular_sieve', 'LLESettler': 'decanter',
    'DDGSCentrifuge': 'centrifuge', 'LiquidsSplitCentrifuge': 'centrifuge',
    'SludgeCentrifuge': 'centrifuge', 'DrumDryer': 'drum_dryer',
    'ThermalOxidizer': 'thermal_oxidizer', 'Mixer': 'mixer',
    'Splitter': 'splitter', 'InternalCirculationRx': 'anaerobic_reactor',
    'AnMBR': 'membrane_bioreactor', 'PolishingFilter': 'filter',
    'BeltThickener': 'belt_thickener', 'ReverseOsmosis': 'reverse_osmosis',
    'BoilerTurbogenerator': 'boiler_turbogenerator',
    'CoolingTower': 'cooling_tower', 'ChilledWaterPackage': 'chiller',
    'HeatExchangerNetwork': 'heat_exchanger_network',
    'ProcessWaterCenter': 'process_water_center', 'CIPpackage': 'cip_package',
    'AirDistributionPackage': 'air_package',
    '_FireWaterTank_compat': 'fire_water_tank', 'FireWaterTank': 'fire_water_tank',
    'BiogasUpgrading': 'biogas_upgrading',
}

#: unique unit id -> (short human name, kind override or None). Names say
#: what the unit IS in this flowsheet (several corn-package classes are
#: reused: V319 is an AlphaAmylaseTank that holds sulfuric acid).
UNIT_INFO = {
    'MH101': ('Corn receiving and handling', None),
    'V102': ('Corn storage silos', None),
    'MH103': ('Corn cleaning system', None),
    'M104': ('Hammer mill', None),
    'V105': ('Milled corn surge bin', None),
    'W106': ('Milled corn hopper', None),
    'V107': ('Milled corn weigh tank', None),
    'V303': ('Ammonia tank', None),
    'P304': ('Ammonia pump', None),
    'V301': ('Alpha-amylase tank', None),
    'P302': ('Alpha-amylase pump', None),
    'V305': ('Lime hopper', None),
    'V307': ('Slurry mix tank', None),
    'P311': ('Slurry pump', None),
    'E313': ('Jet cooker', None),
    'V314': ('Cooked slurry surge tank', None),
    'P308': ('Cooked slurry pump', None),
    'HX101': ('Liquefaction cooler', None),
    'V310': ('Liquefaction tank', None),
    'V317': ('Glucoamylase tank', 'tank'),
    'P318': ('Glucoamylase pump', None),
    'V319': ('Sulfuric acid tank', 'tank'),
    'P320': ('Sulfuric acid pump', None),
    'V321': ('Saccharification tank', 'mix_tank'),
    'P322': ('Saccharified mash pump', None),
    'E402': ('Mash cooler', None),
    'S301': ('Feed splitter (initial / spike)', None),
    'F301': ('Initial-feed evaporator', None),
    'F301_P0': ('Initial-feed concentrate pump', None),
    'F301_P1': ('Initial-feed condensate pump', None),
    'M301': ('Initial-feed dilution mixer', None),
    'H301': ('Initial-feed cooler', None),
    'F302': ('Spike-feed evaporator', None),
    'F302_P0': ('Spike-feed concentrate pump', None),
    'F302_P1': ('Spike-feed condensate pump', None),
    'M302': ('Spike-feed dilution mixer', None),
    'H302': ('Spike-feed cooler', None),
    'K330': ('Air compressor', None),
    'V330': ('Air let-down valve', None),
    'V403': ('Yeast tank', None),
    'P404': ('Yeast pump', None),
    'V406': ('Fed-batch fermentors', None),
    'P406': ('Fermentor discharge pump', None),
    'MX': ('Beer header', None),
    'P407': ('Beer transfer pump', None),
    'V412': ('Beer well', None),
    'PX': ('Beer well pump', None),
    'P301': ('Beer column feed pump', None),
    'V409': ('Vent scrubber', None),
    'P410': ('Scrubber bottoms pump', None),
    'MX8': ('Scrubber recycle mixer', None),
    'S201': ('Separation train selector', None),
    'D201': ('Beer column', None),
    'MX7': ('Stillage mixer', None),
    'MX5': ('Process condensate mixer', None),
    'M201': ('Rectifier feed mixer', None),
    'D202': ('Ethanol rectifier', None),
    'H201': ('Sieve feed superheater', None),
    'U201': ('Molecular sieves', None),
    'H202': ('Ethanol condenser', None),
    'P201': ('Feed pump (ethanol-only train)', None),
    'D205': ('Beer column (ethanol-only train)', None),
    'P202': ('Stillage pump (ethanol-only train)', None),
    'M203': ('Rectifier feed mixer (ethanol-only train)', None),
    'D206': ('Ethanol rectifier (ethanol-only train)', None),
    'P203': ('Rectifier bottoms pump (ethanol-only train)', None),
    'H205': ('Sieve feed superheater (ethanol-only train)', None),
    'U203': ('Molecular sieves (ethanol-only train)', None),
    'H206': ('Ethanol condenser (ethanol-only train)', None),
    'MX6_2': ('Ethanol product mixer', None),
    'V511': ('Ethanol day tank', None),
    'P512': ('Ethanol day tank pump', None),
    'V509': ('Denaturant tank', None),
    'P510': ('Denaturant pump', None),
    'MX4': ('Denaturant blender', None),
    'V513': ('Ethanol product tank', None),
    'D203': ('Isobutanol stripper', None),
    'M202': ('Decanter feed mixer', None),
    'H203': ('Decanter feed cooler', None),
    'U202': ('Decanter', None),
    'D204': ('Isobutanol drying column', None),
    'H204': ('Isobutanol product cooler', None),
    'V514': ('Isobutanol product tank', None),
    'H601': ('Stillage heat exchanger', None),
    'V601': ('Whole stillage tank', None),
    'P602': ('Whole stillage pump', None),
    'C603': ('Stillage decanter centrifuge', None),
    'S1': ('Thin stillage splitter', None),
    'V605': ('Thin stillage tank', None),
    'P606': ('Thin stillage pump', None),
    'Ev607': ('Thin stillage evaporator', None),
    'C603_2': ('Corn oil centrifuge', None),
    'MH604': ('Wet cake conveyor', None),
    'MX6': ('Wet cake and syrup mixer', None),
    'D610': ('DDGS drum dryer', None),
    'MH612': ('DDGS handling and loadout', None),
    'X611': ('Thermal oxidizer', None),
    'M501': ('Wastewater collection mixer', None),
    'M701': ('Wastewater feed mixer', None),
    'R701': ('Internal circulation anaerobic reactor', None),
    'R702': ('Anaerobic membrane bioreactor', None),
    'R703': ('Aerobic polishing filter', None),
    'S701': ('Sludge recycle splitter', None),
    'S702': ('Belt thickener', None),
    'S703': ('Sludge centrifuge', None),
    'M703': ('Wastewater recycle mixer', None),
    'M702': ('Biogas mixer', None),
    'Upgrading': ('Biogas upgrading (bypassed)', None),
    'S704': ('Reverse osmosis', None),
    'M510': ('Boiler solids mixer', None),
    'HXN1001': ('Heat exchanger network', None),
    'CWP901': ('Chilled water package', None),
    'ADP901': ('Plant air package', None),
    'CIP901': ('Clean-in-place package', None),
    'FWT901': ('Fire water tank', None),
    'CT901': ('Cooling tower', None),
    'BT801': ('Boiler and turbogenerator', None),
    'PWC901': ('Process water center', None),
}

#: unique unit id -> area id the name table expects (guards the duplicate
#: BioSTEAM IDs: a changed unit order would swap MX6 and MX6_2).
UNIT_AREA_CHECK = {'MX6': 'DDGS_recovery', 'MX6_2': 'ethanol_purification'}

#: stream id -> short human name (boundary and landmark streams).
STREAM_NAMES = {
    'corn': 'Corn', 'ammonia': 'Ammonia', 'alpha_amylase': 'Alpha-amylase',
    'lime': 'Lime', 'gluco_amylase': 'Glucoamylase',
    'sulfuric_acid': 'Sulfuric acid', 'yeast': 'Yeast',
    'steam': 'Jet-cooker steam', 'atmospheric_air': 'Air',
    'recycled_process_water': 'Process water to the slurry tank',
    'dilution_water_1': 'Dilution water (initial feed)',
    'dilution_water_2': 'Dilution water (spike feed)',
    'scrubber_water': 'Scrubber wash water',
    'denaturant': 'Denaturant (gasoline)',
    'ethanol': 'Fuel ethanol (denatured)', 'isobutanol': 'Isobutanol',
    'DDGS': 'DDGS', 'crude_oil': 'Corn oil',
    'glucose_initial_feed': 'Initial glucose feed',
    'glucose_spike_feed': 'Glucose spike feed',
    'fermentation_effluent': 'Beer (fermentation broth)',
    'fermentation_vent': 'Fermentor off-gas',
    's41': 'Scrubbed fermentation off-gas (CO2)',
    's33': 'Saccharified mash',
    'fermentation_initial_feed': 'Mash to the initial-feed train',
    'fermentation_spike': 'Mash to the spike-feed train',
    'broth_with_scrubber_recycle': 'Beer with scrubber recycle',
    'S201_to_IBO_EtOH': 'Beer to the ethanol + isobutanol train',
    'S201_to_EtOH_primary': 'Beer to the ethanol-only train',
    'D101_distillate': 'Beer column distillate',
    'sep_stillage': 'Whole stillage',
    'D102_distillate': 'Rectifier distillate (ethanol-rich vapour)',
    'D102_bottoms': 'Rectifier bottoms (isobutanol + water)',
    'MS201_water_rich': 'Molecular sieve regenerate (water-rich)',
    'MS201_ethanol_rich': 'Dry ethanol vapour',
    'ethanol_product': 'Anhydrous ethanol',
    'D103_distillate': 'Stripper distillate',
    'D103_bottoms': 'Stripper bottoms (water)',
    'S301_organic': 'Decanter organic phase',
    'S301_aqueous': 'Decanter aqueous phase',
    'D104_distillate': 'Drying column distillate (azeotrope)',
    'D104_bottoms': 'Dry isobutanol',
    'isobutanol_product': 'Isobutanol product',
    'backwater': 'Thin stillage to wastewater',
    'mixed_wastewater_to_WWT': 'Combined wastewater',
    'biogas': 'Biogas to the boiler', 'RNG': 'Renewable natural gas',
    'RO_treated_water': 'Reverse-osmosis permeate', 'brine': 'RO brine',
    'sludge': 'Wastewater sludge',
    'natural_gas': 'Natural gas (DDGS dryer)',
    'natural_gas_BT801': 'Natural gas (boiler)',
    's77': 'Natural gas (thermal oxidizer)',
    'dryer_air': 'Dryer air', 'oxidizer_air': 'Oxidizer air',
    's76': 'Dryer burner flue gas',
    's78': 'Dryer exhaust after the thermal oxidizer',
    'emissions': 'Boiler flue gas', 'ash_disposal': 'Boiler ash disposal',
    'naocl_R702': 'Sodium hypochlorite (membrane cleaning)',
    'citric_R702': 'Citric acid (membrane cleaning)',
    'bisulfite_R702': 'Sodium bisulfite (membrane cleaning)',
    'air_R702': 'Sparging air (membrane bioreactor)',
    'air_R703': 'Air (polishing filter)',
    's120': 'Purchased reverse-osmosis water',
    's113': 'Membrane bioreactor recycle port (unused)',
    'vent_R702': 'Membrane bioreactor vent',
    'vent_R703': 'Polishing filter vent',
    'upgrading_placeholder': 'Biogas upgrading auxiliary feed (unused)',
    'initial_feed_condensate': 'Initial-feed evaporator condensate',
    'spike_feed_condensate': 'Spike-feed evaporator condensate',
    's121': 'Reverse-osmosis-grade water header', 's122': 'Process water header',
    's123': 'Excess water discharge',
    's124': 'Clean-in-place chemicals (distributed)',
    's125': 'Plant air (distributed)',
    'BT801_in6': 'Combustion air',
    'boiler_makeup_water': 'Boiler makeup water',
    'rejected_water_and_blowdown': 'Boiler blowdown',
    'solids_to_boiler_turbogenerator': 'Corn fines to the boiler',
    'cooling_tower_makeup_water': 'Cooling tower makeup water',
    'cooling_tower_chemicals': 'Cooling tower chemicals',
    'cooling_tower_blowdown': 'Cooling tower blowdown',
    'cooling_tower_evaporation': 'Cooling tower evaporation',
    'makeup_water': 'Fresh makeup water', 'plant_air': 'Plant air',
    'CIP': 'Clean-in-place chemicals', 'fire_water': 'Fire water',
    'FGD_lime': 'Flue-gas desulfurization lime',
    'boilerchems': 'Boiler chemicals',
}

#: chemical id -> (display name, group); group is one of
#: water | sugar | product | solid | gas | nutrient | other.
CHEMICAL_INFO = {
    'Water': ('Water', 'water'), 'Ethanol': ('Ethanol', 'product'),
    'Isobutanol': ('Isobutanol', 'product'), 'Glucose': ('Glucose', 'sugar'),
    'Sucrose': ('Sucrose', 'sugar'), 'Xylose': ('Xylose', 'sugar'),
    'CO2': ('Carbon dioxide', 'gas'), 'O2': ('Oxygen', 'gas'),
    'N2': ('Nitrogen', 'gas'), 'CH4': ('Methane', 'gas'),
    'SO2': ('Sulfur dioxide', 'gas'), 'NO': ('Nitric oxide', 'gas'),
    'NO2': ('Nitrogen dioxide', 'gas'), 'CO': ('Carbon monoxide', 'gas'),
    'H2S': ('Hydrogen sulfide', 'gas'), 'H2': ('Hydrogen', 'gas'),
    'Starch': ('Starch', 'solid'), 'Fiber': ('Fiber', 'solid'),
    'Cellulose': ('Cellulose', 'solid'), 'Ash': ('Ash', 'solid'),
    'Yeast': ('Yeast', 'solid'),
    'InsolubleProtein': ('Insoluble protein', 'solid'),
    'SolubleProtein': ('Soluble protein', 'solid'),
    'CaO': ('Lime (CaO)', 'solid'), 'CaSO4': ('Gypsum (CaSO4)', 'solid'),
    'WWTsludge': ('Wastewater sludge', 'solid'),
    'Polymer': ('Dewatering polymer', 'solid'),
    'NH3': ('Ammonia', 'nutrient'), 'H3PO4': ('Phosphoric acid', 'nutrient'),
    'TriOlein': ('Corn oil (triolein)', 'other'),
    'Octane': ('Gasoline denaturant (octane)', 'other'),
    'AceticAcid': ('Acetic acid', 'other'),
    'Acetaldehyde': ('Acetaldehyde', 'other'),
    'H2SO4': ('Sulfuric acid', 'other'),
    'P4O10': ('Phosphorus pentoxide', 'other'),
    'NaOCl': ('Sodium hypochlorite', 'other'),
    'CitricAcid': ('Citric acid', 'other'),
    'Bisulfite': ('Sodium bisulfite', 'other'),
}

#: Fermentation series: key -> (model selection, label, units).
FERMENTATION_SERIES = (
    ('glucose', '[s_glu]', 'Glucose', 'g/L'),
    ('ethanol', '[s_EtOH]', 'Ethanol', 'g/L'),
    ('isobutanol', '[s_IBO]', 'Isobutanol', 'g/L'),
    ('cells', '[x]', 'Cell density', 'g/L'),
    ('active_cells', 'curr_a', 'Active cell density', 'g/L'),
    ('acetate', '[s_acetate]', 'Acetate', 'g/L'),
    ('acetaldehyde', '[s_acetald]', 'Acetaldehyde', 'g/L'),
    ('pyruvate', '[s_pyr]', 'Pyruvate', 'g/L'),
    ('volume', 'curr_env', 'Working volume (relative to the initial charge)', '-'),
    ('aerobic', 'is_aerobic', 'Aeration on', '0/1'),
    ('qO2', 'qO2', 'Specific oxygen uptake rate', 'mmol O2/g cells/h'),
    ('f_O2', 'f_O2', 'Oxygen-transfer factor', '-'),
)

#: State columns of the RoadRunner reference trajectory.
REFERENCE_COLUMNS = (
    'time', 'env', 'n_glu_spikes', 'tot_vol_glu_feed_added', 'is_aerobic',
    '[s_glu]', '[x]', 'X_a', 'X_AcDH', '[s_EtOH]', '[s_IBO]', '[s_acetate]',
    '[s_pyr]', '[s_acetald]', '[s_AL]', '[s_DHI]', '[s_KIV]',
    '[s_isobutald]', 'qO2', 'f_O2', 'y_EtOH_glu_added', 'y_IBO_glu_added')

#: Model variables that the events or the reactor change during a run:
#: state, not parameters.
KINETIC_STATE_PARAMETERS = ('is_aerobic', 'n_glu_spikes', 'max_n_glu_spikes',
                            'tot_vol_glu_feed_added', 'last_vol_glu_feed_added')

FT_TO_M = 0.3048
FT2_TO_M2 = 0.09290304
HP_TO_KW = 0.7456998715822702
GPM_TO_M3H = 0.2271247

#%% JSON helpers

def sig(x, n=6):
    """Round a number to `n` significant digits; None for a non-finite one."""
    if x is None:
        return None
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(x):
        return None
    if abs(x) < 1e-12:
        return 0.0
    return float(f'{x:.{n}g}')


def clean(obj, n=6):
    """Recursively convert `obj` to strict-JSON types, rounding floats."""
    if obj is None or isinstance(obj, (str, bool)):
        return obj
    if isinstance(obj, int):
        return obj
    if isinstance(obj, float):
        return sig(obj, n)
    if isinstance(obj, dict):
        return {str(k): clean(v, n) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [clean(v, n) for v in obj]
    try:  # numpy scalars and arrays
        import numpy as np
        if isinstance(obj, np.bool_):
            return bool(obj)
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            return sig(float(obj), n)
        if isinstance(obj, np.ndarray):
            return [clean(v, n) for v in obj.tolist()]
    except ImportError:  # pragma: no cover
        pass
    return str(obj)


def _is_flat(obj):
    if isinstance(obj, dict):
        return all(not isinstance(v, (dict, list)) for v in obj.values())
    if isinstance(obj, list):
        return all(not isinstance(v, (dict, list)) for v in obj)
    return True


def dumps(obj, depth=4, _level=0):
    """Serialize strict JSON, indented down to `depth` levels and compact
    below (one line per unit, stream and series keeps the file diffable
    without one number per line)."""
    compact = lambda o: json.dumps(o, allow_nan=False, ensure_ascii=False,
                                   separators=(',', ':'))
    if not isinstance(obj, (dict, list)) or depth <= 0 or _is_flat(obj) or not obj:
        return compact(obj)
    pad = ' ' * (_level + 1)
    if isinstance(obj, dict):
        items = [f'{pad}{compact(k)}:{dumps(v, depth - 1, _level + 1)}'
                 for k, v in obj.items()]
        return '{\n' + ',\n'.join(items) + '\n' + ' ' * _level + '}'
    items = [f'{pad}{dumps(v, depth - 1, _level + 1)}' for v in obj]
    return '[\n' + ',\n'.join(items) + '\n' + ' ' * _level + ']'


def write_json(path, obj, depth=4):
    """Write `obj` as strict JSON, atomically: the text goes to a temporary
    file in the same directory that then replaces `path`, so a reader never
    sees a partial file. Returns the size in bytes."""
    path = os.path.abspath(path)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    text = dumps(obj, depth=depth) + '\n'
    json.loads(text)  # strictness self-check
    temporary = f'{path}.tmp-{os.getpid()}'
    try:
        with open(temporary, 'w', encoding='utf-8', newline='\n') as f:
            f.write(text)
            f.flush()
            os.fsync(f.fileno())
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.remove(temporary)
    return len(text.encode('utf-8'))

#%% Worker: extraction from the live flowsheet

class Collector:
    """Non-fatal problems met while extracting (reported, never hidden)."""
    def __init__(self):
        self.warnings = []
        self.issues = []

    def warn(self, message):
        if message not in self.warnings:
            self.warnings.append(message)

    def issue(self, message):
        if message not in self.issues:
            self.issues.append(message)


def _is_missing(stream):
    return stream is None or 'Missing' in type(stream).__name__ or not hasattr(stream, 'imass')


def _f_mass(stream):
    return 0.0 if _is_missing(stream) else float(stream.F_mass)


def build_topology(system, unit_groups, col):
    """Assign unique unit and stream ids and return the static topology.

    Returns
    -------
    dict
        ``units`` (static records), ``streams`` (static records), ``areas``,
        ``unit_key`` ({Unit: id}), ``stream_key`` ({id(stream): id}),
        ``stream_objects`` ({id: Stream}) and ``unused_ports``
        ([(unit id, inlet index, Stream)] exported as null ports).
    """
    import biosteam as bst

    units = list(system.units)
    # ---- unit ids
    unit_key, seen = {}, {}
    for u in units:
        base = u.ID or type(u).__name__
        seen[base] = seen.get(base, 0) + 1
        unit_key[u] = base if seen[base] == 1 else f'{base}_{seen[base]}'

    # ---- areas
    area_of, areas = {}, []
    for group in unit_groups:
        if not len(group.units):
            continue
        if group.name not in AREA_INFO:
            col.issue(f'unit group {group.name!r} has no AREA_INFO entry')
            info = (group.name.replace(' ', '_'), group.name.capitalize(), '', '')
        else:
            info = AREA_INFO[group.name]
        members = [u for u in units if u in set(group.units)]
        for u in members:
            if u in area_of:
                col.issue(f'unit {unit_key[u]} is in two unit groups')
            area_of[u] = info[0]
        areas.append({'id': info[0], 'name': info[1], 'code': info[2],
                      'description': info[3], 'group': group.name,
                      'units': [unit_key[u] for u in members]})
    for u in units:
        if u not in area_of:
            col.issue(f'unit {unit_key[u]} is in no unit group')
    for uid, area in UNIT_AREA_CHECK.items():
        actual = {unit_key[u]: a for u, a in area_of.items()}.get(uid)
        if actual != area:
            col.issue(f'unit {uid} is in area {actual!r}, expected {area!r}: '
                      'the duplicate-ID order changed, fix UNIT_INFO')

    # ---- stream ids (by object identity)
    stream_key, stream_objects, ends = {}, {}, {}
    used, unused_ports = set(), []
    for u in units:
        for side, ports in (('in', u.ins), ('out', u.outs)):
            for k, s in enumerate(ports):
                if _is_missing(s):
                    continue
                if (side == 'in' and not s.ID and s.source is None
                        and not isinstance(u, bst.Facility)):
                    # an inlet port nothing was ever connected to (BioSTEAM
                    # docks an anonymous empty stream there): a null port
                    unused_ports.append((unit_key[u], k, s))
                    continue
                if id(s) not in stream_key:
                    base = s.ID or f'{unit_key[u]}_{side}{k}'
                    key = base
                    if key in used:
                        key = f'{base}_{unit_key[u]}'
                    n = 2
                    while key in used:
                        key = f'{base}_{unit_key[u]}_{n}'
                        n += 1
                    used.add(key)
                    stream_key[id(s)] = key
                    stream_objects[key] = s
                    ends[key] = {'source': None, 'sink': None}
                ends[stream_key[id(s)]]['sink' if side == 'in' else 'source'] = unit_key[u]

    # ---- water streams the process water center balances
    pwc_streams = {}
    for u in units:
        if type(u).__name__ == 'ProcessWaterCenter':
            for s in tuple(getattr(u, 'process_water_streams', ()) or ()) \
                    + tuple(getattr(u, 'makeup_water_streams', ()) or ()):
                if id(s) in stream_key:
                    pwc_streams[stream_key[id(s)]] = unit_key[u]

    by_key = {v: k for k, v in unit_key.items()}
    is_facility = {unit_key[u]: isinstance(u, bst.Facility) for u in units}
    products = {'ethanol', 'isobutanol', 'DDGS', 'crude_oil', 'RNG'}
    distribution = ('ProcessWaterCenter', 'CIPpackage', 'AirDistributionPackage')

    def role_of(key):
        source, sink = ends[key]['source'], ends[key]['sink']
        s = stream_objects[key]
        if source is not None and sink is not None:
            return 'internal'
        if source is None:
            unit = by_key[sink]
            if key in pwc_streams or is_facility[sink]:
                return 'utility'
            if list(unit.ins).index(s) in unit._inlet_utility_indices.values():
                return 'utility'
            if key in ('steam', 'dryer_air', 'oxidizer_air'):
                return 'utility'
            return 'feed'
        if key in products:
            return 'product'
        if type(by_key[source]).__name__ in distribution:
            return 'utility'
        return 'waste'

    static_streams = []
    for key, s in stream_objects.items():
        record = {'id': key, 'source': ends[key]['source'],
                  'sink': ends[key]['sink'], 'role': role_of(key),
                  'label': s.ID or '', 'name': STREAM_NAMES.get(key)}
        if key in pwc_streams:
            record['supplied_by'] = pwc_streams[key]
        static_streams.append(record)
    for key in STREAM_NAMES:
        if key not in stream_objects:
            col.warn(f'STREAM_NAMES has no stream {key!r} on the flowsheet')

    static_units = []
    for u in units:
        key = unit_key[u]
        cls = type(u).__name__
        name, kind = UNIT_INFO.get(key, (None, None))
        if name is None:
            col.issue(f'unit {key} ({cls}) has no UNIT_INFO entry')
            name = (getattr(u, 'line', None) or cls).capitalize()
        kind = kind or KIND_BY_CLASS.get(cls)
        if kind is None:
            col.issue(f'unit {key}: class {cls} has no equipment kind')
            kind = 'generic'
        static_units.append({
            'id': key, 'label': u.ID, 'cls': cls,
            'line': getattr(u, 'line', None) or cls,
            'name': name, 'area': area_of.get(u), 'kind': kind,
            'ins': [stream_key.get(id(s)) for s in u.ins],
            'outs': [stream_key.get(id(s)) for s in u.outs],
            'facility': bool(is_facility[key]),
            'aux': list(getattr(u, 'auxiliary_unit_names', ()) or ()),
        })
    for key in UNIT_INFO:
        if key not in by_key:
            col.warn(f'UNIT_INFO has no unit {key!r} on the flowsheet')
    return dict(units=static_units, streams=static_streams, areas=areas,
                unit_key=unit_key, stream_key=stream_key,
                stream_objects=stream_objects, unused_ports=unused_ports)


def stream_utility_prices(system, topo):
    """{stream id: price [$/kg]} of the streams units charge as stream
    utilities (BioSTEAM books them in ``unit.utility_cost`` when the stream
    itself has no price)."""
    import biosteam as bst
    prices = {}
    for u in system.units:
        for name, index in u._inlet_utility_indices.items():
            s = u.ins[index]
            if not _is_missing(s) and not s.price:
                prices[topo['stream_key'][id(s)]] = (name, float(bst.stream_utility_prices[name]), +1)
        for name, index in u._outlet_utility_indices.items():
            s = u.outs[index]
            if not _is_missing(s) and not s.price:
                prices[topo['stream_key'][id(s)]] = (name, float(bst.stream_utility_prices[name]), -1)
    return prices


def extract_streams(topo, utility_prices):
    """Per-scenario stream records and the set of chemicals seen."""
    records, chemicals = {}, {}
    for key, s in topo['stream_objects'].items():
        IDs = s.chemicals.IDs
        mass = [float(m) for m in s.mass]
        comp = {ID: m for ID, m in zip(IDs, mass) if abs(m) >= FLOW_TOL}
        F_mass = float(s.F_mass)
        solids = 0.0
        for ID in comp:
            chem = getattr(s.chemicals, ID)
            if ID not in chemicals:
                chemicals[ID] = chem
            if getattr(chem, 'locked_state', None) == 's':
                solids += comp[ID]
        x_solids = solids / F_mass if F_mass > FLOW_TOL else 0.0
        phases = getattr(s, 'phases', None)
        if phases is not None and len(phases) > 1:  # MultiStream
            present = [p for p in phases if float(s[p].F_mass) > FLOW_TOL]
            phase = 'mixed' if len(present) > 1 else (present[0] if present else 'l')
        else:
            phase = s.phase
        if phase not in ('l', 'g', 's', 'mixed'):
            phase = 'l' if phase in ('L', 'S') else 'mixed'
        if x_solids >= 0.5:
            phase = 's'
        if key in utility_prices:
            price = utility_prices[key][1]
        else:
            price = float(s.price or 0.0)
        empty = F_mass <= FLOW_TOL
        records[key] = {
            'F_mass': F_mass, 'F_mol': float(s.F_mol),
            'F_vol': 0.0 if empty else float(s.F_vol),
            'T': float(s.T), 'P': float(s.P), 'phase': phase,
            'H': 0.0 if empty else float(s.H),
            'price': price, 'cost': price * F_mass,
            'x_solids': x_solids, 'comp': comp,
        }
    return records, chemicals


def chemical_records(chemicals):
    out = []
    for ID, chem in chemicals.items():
        name, group = CHEMICAL_INFO.get(ID, (None, None))
        state = getattr(chem, 'locked_state', None)
        if group is None:
            group = {'g': 'gas', 's': 'solid'}.get(state, 'other')
        out.append({'id': ID, 'name': name or ID,
                    'formula': getattr(chem, 'formula', None),
                    'MW': float(chem.MW), 'group': group, 'state': state})
    return out

# ---- class-specific results

def _design_value(u, key, factor=1.0):
    value = u.design_results.get(key)
    try:
        return float(value) * factor
    except (TypeError, ValueError):
        return None


def _aux_duty(u, name):
    aux = getattr(u, name, None)
    if aux is None:
        return None
    return float(sum(h.duty for h in aux.heat_utilities))


def _split_value(u):
    import numpy as np
    split = np.atleast_1d(np.asarray(u.split, dtype=float))
    return float(split[0]) if np.allclose(split, split[0]) else None


def extra_distillation(u, sk):
    import numpy as np
    dr = u.design_results
    extra = {'LHK': list(u.LHK), 'P': u.P, 'k_reflux_over_minimum': u.k,
             'partial_condenser': bool(getattr(u, '_partial_condenser', False)),
             'is_divided': bool(getattr(u, '_is_divided', False)),
             'y_top': getattr(u, '_y_top', None), 'x_bot': getattr(u, '_x_bot', None)}
    if 'Theoretical stages' not in dr:
        return extra
    extra.update({
        'minimum_reflux': dr.get('Minimum reflux'), 'reflux': dr.get('Reflux'),
        'theoretical_stages': dr.get('Theoretical stages'),
        'theoretical_feed_stage': dr.get('Theoretical feed stage'),
        'actual_stages': dr.get('Actual stages'),
        'tray_spacing': getattr(u, '_TS', 0) / 1000.0 or None,
        'stage_efficiency': (dr.get('Theoretical stages') / dr.get('Actual stages')
                             if dr.get('Actual stages') else None),
    })
    if 'Height' in dr:
        extra['height'] = _design_value(u, 'Height', FT_TO_M)
        extra['diameter'] = _design_value(u, 'Diameter', FT_TO_M)
    else:  # divided column: rectifying and stripping sections sized apart
        heights = [_design_value(u, f'{i} height', FT_TO_M) for i in ('Rectifier', 'Stripper')]
        diameters = [_design_value(u, f'{i} diameter', FT_TO_M) for i in ('Rectifier', 'Stripper')]
        extra['rectifier_height'], extra['stripper_height'] = heights
        extra['rectifier_diameter'], extra['stripper_diameter'] = diameters
        if None not in heights:
            extra['height'] = sum(heights)
            extra['diameter'] = max(diameters)
    args = getattr(u, '_McCabeThiele_args', None)
    if args is not None and len(args) == 6:
        extra['feed_quality_q'] = float(args[4])
        extra['z_feed'] = float(args[5])
    extra['condenser_duty'] = _aux_duty(u, 'condenser')
    extra['reboiler_duty'] = _aux_duty(u, 'reboiler')
    for name in ('F_Mol_distillate', 'F_Mol_condensate', 'F_Mol_boilup'):
        if hasattr(u, name):
            extra[name.replace('F_Mol_', '') + '_kmol_per_h'] = float(getattr(u, name))
    distillate, bottoms = u.outs
    extra['T_distillate'] = float(distillate.T)
    extra['T_bottoms'] = float(bottoms.T)
    LK = u.LHK[0]
    for label, s in (('distillate', distillate), ('bottoms', bottoms)):
        F_mass, F_mol = float(s.F_mass), float(s.F_mol)
        if F_mass > FLOW_TOL:
            extra[f'{label}_w_{LK}'] = float(s.imass[LK]) / F_mass
            extra[f'{label}_x_{LK}'] = float(s.imol[LK]) / F_mol
    if hasattr(u, '_x_stages'):
        # McCabe-Thiele staircase (light-key mole fraction on a keys-only
        # basis), bottom to top, as BioSTEAM stepped it off
        extra['stages'] = {'x': clean(np.asarray(u._x_stages), 5),
                           'y': clean(np.asarray(u._y_stages), 5),
                           'T': clean(np.asarray(u._T_stages), 5)}
        extra.update(mccabe_thiele(u))
    return extra


#: Binary systems of ``thermo`` by key pair: {frozenset(keys): (system key,
#: first-named species)}.
THERMO_SYSTEMS = {
    frozenset(('Ethanol', 'Water')): ('ethanol_water', 'Ethanol'),
    frozenset(('Isobutanol', 'Water')): ('isobutanol_water', 'Isobutanol'),
}


def mccabe_thiele(u):
    """Everything needed to redraw the McCabe-Thiele construction of a
    ``BinaryDistillation`` exactly as BioSTEAM stepped it off
    (``BinaryDistillation._run_McCabeThiele``).

    All compositions are mole fractions of the LIGHT KEY on a keys-only
    basis. The stage arrays themselves are ``extra.stages``: they start on
    the diagonal at ``(x_bot, x_bot)``; from ``(x[i], y[i])`` the staircase
    goes up to the equilibrium curve at ``(x[i], y[i+1])`` (bubble point at
    ``x[i]``, temperature ``T[i]``) and then across to ``(x[i+1], y[i+1])``
    on the stripping line while ``x <= x_m`` and on the rectifying line
    above (the last step stops at ``x = y_top``).
    """
    args = getattr(u, '_McCabeThiele_args', None)
    dr = u.design_results
    if args is None or len(args) != 6 or 'Reflux' not in dr or not hasattr(u, '_x_m'):
        return {}
    P, k, y_top, x_bot, q_feed, zf = (float(i) for i in args)
    q = float(u._q_line_args['q'])   # BioSTEAM nudges q = 1 to 0.9999
    R, Rmin = float(dr['Reflux']), float(dr['Minimum reflux'])
    m1 = R / (R + 1.0)
    b1 = y_top - m1 * y_top
    x_m, y_m = float(u._x_m), float(u._y_m)
    m2 = (x_bot - y_m) / (x_bot - x_m)
    b2 = y_m - m2 * x_m
    x = [float(i) for i in u._x_stages]
    LK, HK = u.LHK
    system, first = THERMO_SYSTEMS.get(frozenset((LK, HK)), (None, None))
    reason = None
    if not isinstance(dr.get('Theoretical stages'), (int, float)):
        reason = 'BioSTEAM could not step off the stages (more than 100)'
    elif any(b <= a for a, b in zip(x, x[1:])):
        reason = 'the steps do not advance monotonically'
    elif max(x) >= 0.99998 and y_top < 0.9999:
        reason = (f'reflux ratio {R:.3g}: the rectifying line is nearly flat, the '
                  'switch to it at the feed stage lands beyond x = 1 and BioSTEAM '
                  'clips it to 0.99999; the column is in effect a reboiled '
                  'stripper, so only the steps below the last one are meaningful')
    elif x[-1] > y_top + 1e-6:
        reason = (f'the step that switches to the rectifying line lands at x = '
                  f'{x[-1]:.3g}, beyond the distillate composition y_top = '
                  f'{y_top:.3g}; the steps below the last one are meaningful')
    construction = {
        'light_key': LK, 'heavy_key': HK, 'P': P,
        'zf': zf, 'q': q, 'q_feed': q_feed, 'y_top': y_top, 'x_bot': x_bot,
        'Rmin': Rmin, 'R': R, 'k': k,
        'rectifying_line': {'slope': m1, 'intercept': b1},
        'stripping_line': {'slope': m2, 'intercept': b2},
        'q_line': {'slope': q / (q - 1.0), 'intercept': -zf / (q - 1.0)},
        'x_m': x_m, 'y_m': y_m,
        'equilibrium': {
            'system': system, 'curve': 'homogeneous' if system == 'isobutanol_water' else 'vle',
            'x_is_first_species': (LK == first) if system else None,
        },
    }
    out = {'mccabe_thiele': construction, 'mccabe_thiele_valid': reason is None}
    if reason is not None:
        out['mccabe_thiele_reason'] = reason
    return out


def extra_fermentor(u, sk):
    dr = u.design_results
    d = u.nsk_results_specific_tau_dict
    extra = {
        'tau': u.tau, 'tau_max': u.tau_max, 'T': u.T, 'P': u.P,
        'number_of_reactors': dr.get('Number of reactors'),
        'reactor_volume': dr.get('Reactor volume'),
        'working_volume_fraction': getattr(u, 'V_wf', None),
        'working_volume': (dr.get('Reactor volume') * u.V_wf
                           if dr.get('Reactor volume') and getattr(u, 'V_wf', None) else None),
        'V_max': getattr(u, 'V_max', None),
        'batch_time': dr.get('Batch time'), 'loading_time': dr.get('Loading time'),
        'cleaning_and_unloading_time': getattr(u, 'tau_0', None),
        'recirculation_flow': dr.get('Recirculation flow rate'),
        'reactor_duty': dr.get('Reactor duty'),
        'n_spikes': int(round(d['curr_n_glu_spikes'])),
        'ethanol_titer': d['[s_EtOH]'], 'isobutanol_titer': d['[s_IBO]'],
        'cell_density': d['[x]'],
        'tau_stop_aeration': getattr(u, 'tau_stop_aeration', None),
        'air_flow_kmol_per_h': float(u.ins[u.aeration.air_index].F_mol),
        'stoichiometric_O2_kmol_per_h': getattr(u, 'stoich_O2_flow_req', None),
        'spike_feed_residual': getattr(u, 'spike_feed_residual', None),
    }
    return extra


def extra_evaporator(u, sk):
    import numpy as np
    V = float(u.V)
    extra = {'V': V, 'P_effects': [float(p) for p in u.P],
             'bypassed': V <= 0.0 or not u.purchase_costs}
    if extra['bypassed']:
        return extra
    extra.update({
        'number_of_effects': int(getattr(u, '_N_evap', len(u.P))),
        'area': _design_value(u, 'Area'), 'volume': _design_value(u, 'Volume'),
        'effect_areas': [float(a) for a in np.atleast_1d(getattr(u, '_As', []))],
        'V_first_effect': getattr(u, '_V_first_effect', None),
        'condenser_duty': _aux_duty(u, 'condenser'),
        'steam_duty': float(sum(h.duty for h in u.heat_utilities if h.duty > 0)),
        'water_evaporated': float(u.outs[1].F_mass),
    })
    return extra


def extra_heat_exchanger(u, sk):
    extra = {'duty': float(u.net_duty),
             'area': _design_value(u, 'Area', FT2_TO_M2),
             'U': _design_value(u, 'Overall heat transfer coefficient'),
             'LMTD': _design_value(u, 'Log-mean temperature difference'),
             'type': next(iter(u.purchase_costs), None),
             'T_in': float(u.ins[0].T), 'T_out': float(u.outs[0].T)}
    return extra


def extra_pump(u, sk):
    return {'power': float(u.power_utility.rate),
            'head': _design_value(u, 'Head', FT_TO_M),
            'flow': _design_value(u, 'Flow rate', GPM_TO_M3H),
            'efficiency': _design_value(u, 'Efficiency'),
            'type': u.design_results.get('Type'),
            'P_in': float(u.ins[0].P), 'P_out': float(u.outs[0].P)}


def extra_tank(u, sk):
    return {'volume': _design_value(u, 'Total volume'),
            'residence_time': _design_value(u, 'Residence time'),
            'working_volume_fraction': getattr(u, 'V_wf', None),
            'vessel_type': getattr(u, 'vessel_type', None),
            'vessel_material': getattr(u, 'vessel_material', None),
            'agitation_kW_per_m3': getattr(u, 'kW_per_m3', None)}


def extra_compressor(u, sk):
    return {'P_in': float(u.ins[0].P), 'P_out': float(u.P), 'eta': u.eta,
            'ideal_power': getattr(u, 'ideal_power', None),
            'power': float(u.power_utility.rate),
            'type': u.design_results.get('Type'),
            'compressors_in_parallel': u.design_results.get('Compressors in parallel'),
            'driver': u.design_results.get('Driver')}


def extra_valve(u, sk):
    return {'P_in': float(u.ins[0].P), 'P_out': float(u.outs[0].P)}


def extra_splitter(u, sk):
    return {'split': _split_value(u)}


def extra_molecular_sieve(u, sk):
    extra = {'flow': _design_value(u, 'Flow rate'),
             'power': float(u.power_utility.rate)}
    feed = u.ins[0]
    if float(feed.F_mass) > FLOW_TOL:
        product = u.outs[1]
        extra['ethanol_recovery'] = (float(product.imass['Ethanol'])
                                     / max(float(feed.imass['Ethanol']), 1e-30))
        extra['product_w_Ethanol'] = float(product.imass['Ethanol']) / float(product.F_mass)
    return extra


def extra_centrifuge(u, sk):
    extra = {'flow': _design_value(u, 'Flow rate'),
             'flow_units': (getattr(u, '_units', {}) or {}).get('Flow rate'),
             'type': getattr(u, '_centrifuge_type', None),
             'moisture_content': getattr(u, 'moisture_content', None)
                                 or getattr(u, 'sludge_moisture', None),
             'power': float(u.power_utility.rate)}
    return extra


def extra_drum_dryer(u, sk):
    return {'evaporation': _design_value(u, 'Evaporation'),
            'diameter': _design_value(u, 'Diameter'),
            'length': _design_value(u, 'Length'),
            'volume': _design_value(u, 'Volume'),
            'peripheral_area': _design_value(u, 'Peripheral drum area'),
            'moisture_content': getattr(u, 'moisture_content', None),
            'T': getattr(u, 'T', None),
            'natural_gas': float(u.ins[2].F_mass),
            'air': float(u.ins[1].F_mass),
            'power': float(u.power_utility.rate)}


def extra_thermal_oxidizer(u, sk):
    return {'vessel_volume': _design_value(u, 'Vessel volume'),
            'number_of_vessels': _design_value(u, 'Number of vessels'),
            'natural_gas': float(u.ins[2].F_mass),
            'air': float(u.ins[1].F_mass),
            'residence_time': getattr(u, 'tau', None)}


def extra_scrubber(u, sk):
    water, gas = u.ins
    return {'gas_flow': float(gas.F_mass), 'wash_water': float(water.F_mass),
            'L_over_G_molar': (float(water.F_mol) / float(gas.F_mol)
                               if float(gas.F_mol) > 0 else None),
            'ethanol_recovered': float(u.outs[1].imass['Ethanol']),
            'isobutanol_recovered': float(u.outs[1].imass['Isobutanol'])}


def extra_settler(u, sk):
    extra = {'T': float(u.ins[0].T),
             'length': _design_value(u, 'Length', FT_TO_M),
             'diameter': _design_value(u, 'Diameter', FT_TO_M)}
    for label, s in (('organic', u.outs[0]), ('aqueous', u.outs[1])):
        if float(s.F_mass) > FLOW_TOL:
            extra[f'{label}_w_Isobutanol'] = float(s.imass['Isobutanol']) / float(s.F_mass)
            extra[f'{label}_x_Isobutanol'] = float(s.imol['Isobutanol']) / float(s.F_mol)
    return extra


def extra_boiler(u, sk):
    steam = [h for h in u.heat_utilities if h.flow < 0]
    return {
        'electricity_produced': float(u.power_utility.production),
        'electricity_consumed': float(u.power_utility.consumption),
        'steam_produced_kmol_per_h': float(-sum(h.flow for h in steam)),
        'steam_duty': float(-sum(h.duty for h in steam)),
        'turbine_condenser_duty': getattr(u, 'cooling_duty', None),
        'boiler_efficiency': getattr(u, 'boiler_efficiency', None),
        'turbogenerator_efficiency': getattr(u, 'turbogenerator_efficiency', None),
        'natural_gas': float(u.natural_gas.F_mass),
        'biogas': float(u.ins[1].F_mass), 'solids': float(u.ins[0].F_mass),
        'combustion_air': float(u.ins[6].F_mass) if len(u.ins) > 6 else None,
        'flue_gas': float(u.outs[0].F_mass),
        'CO2_emitted': float(u.outs[0].imass['CO2']),
        'total_steam_flow': _design_value(u, 'Flow rate'),
        'ash': _design_value(u, 'Ash disposal'),
    }


def extra_cooling_tower(u, sk):
    duty = float(sum(h.duty for h in u.heat_utilities))
    return {'duty': duty, 'cooling_water_kmol_per_h': _design_value(u, 'Flow rate'),
            'makeup_water': float(u.ins[0].F_mass),
            'evaporation': float(u.outs[1].F_mass),
            'blowdown': float(u.outs[0].F_mass),
            'power': float(u.power_utility.rate)}


def extra_chiller(u, sk):
    return {'duty': _design_value(u, 'Duty'), 'power': float(u.power_utility.rate)}


def extra_hxn(u, sk):
    extra = {'T_min_approach': getattr(u, 'T_min_app', None)}
    names = (('original_heat_util_load', 'heating_without_integration'),
             ('actual_heat_util_load', 'heating_with_integration'),
             ('original_cool_util_load', 'cooling_without_integration'),
             ('actual_cool_util_load', 'cooling_with_integration'))
    for attr, key in names:
        value = getattr(u, attr, None)
        extra[key] = None if value is None else float(value)
    if None not in (extra['heating_without_integration'], extra['heating_with_integration']):
        extra['heating_saved'] = extra['heating_without_integration'] - extra['heating_with_integration']
        extra['cooling_saved'] = extra['cooling_without_integration'] - extra['cooling_with_integration']
    extra['new_process_exchangers'] = len(getattr(u, 'new_HXs', ()) or ())
    extra['new_utility_exchangers'] = len(getattr(u, 'new_HX_utils', ()) or ())
    def owner_id(unit):
        while unit not in sk and getattr(unit, 'owner', None) not in (None, unit):
            unit = unit.owner  # condenser / reboiler -> its column
        return sk.get(unit, getattr(unit, 'ID', None))
    extra['integrated_units'] = sorted(
        {owner_id(h.unit) for h in getattr(u, 'original_heat_utils', ()) or ()
         if getattr(h, 'unit', None) is not None} - {None})
    return extra


def extra_process_water(u, sk):
    return {'process_water': _design_value(u, 'Process water flow rate'),
            'makeup_water': _design_value(u, 'Makeup water flow rate')}


def extra_flow(u, sk):
    return {'flow': _design_value(u, 'Flow rate'),
            'flow_units': (getattr(u, '_units', {}) or {}).get('Flow rate')}


def extra_anaerobic(u, sk):
    return {'volume': _design_value(u, 'Total volume'),
            'liquid_volume': _design_value(u, 'Total liquid volume'),
            'HRT': _design_value(u, 'HRT'), 'T': getattr(u, 'T', None),
            'biogas': float(u.outs[0].F_mass),
            'methane': float(u.outs[0].imass['CH4'])}


def extra_membrane(u, sk):
    return {'membrane_modules': _design_value(u, 'Total membrane modules'),
            'treatment_trains': _design_value(u, 'Treatment train'),
            'volume': _design_value(u, 'Total volume [ft3]', FT_TO_M**3),
            'T': getattr(u, 'T', None), 'biogas': float(u.outs[0].F_mass)}


def extra_filter(u, sk):
    return {'volume': _design_value(u, 'Volume [ft3]', FT_TO_M**3),
            'number_of_filters': getattr(u, '_N_filter', None),
            'filter_diameter': (getattr(u, '_d', None) or 0) * FT_TO_M or None,
            'T': getattr(u, 'T', None)}


def extra_reverse_osmosis(u, sk):
    feed = float(u.ins[0].F_mass)
    return {'flow': _design_value(u, 'Volumetric flow'),
            'water_recovery': float(u.outs[0].F_mass) / feed if feed > FLOW_TOL else None,
            'power': float(u.power_utility.rate)}


#: Units of design results that BioSTEAM computes but does not label
#: (read from each class's ``_design``): {class name: {key: units}}.
DESIGN_UNITS_FALLBACK = {
    'DrumDryer': {'Volume': 'm3', 'Length': 'm'},
    'ThermalOxidizer': {'Vessel volume': 'm3', 'Total volume': 'm3'},
    'LLESettler': {'Length': 'ft', 'Diameter': 'ft', 'Weight': 'lb',
                   'Wall thickness': 'in'},
    'InternalCirculationRx': {'Total volume': 'm3', 'Total liquid volume': 'm3',
                              'Residence time': 'hr'},
}

#: Kinds that never have a purchase cost in this flowsheet.
COSTLESS_KINDS = ('mixer', 'splitter', 'valve', 'biogas_upgrading')

EXTRA_BY_KIND = {
    'distillation_column': extra_distillation, 'fermentor': extra_fermentor,
    'evaporator': extra_evaporator, 'heat_exchanger': extra_heat_exchanger,
    'pump': extra_pump, 'tank': extra_tank, 'mix_tank': extra_tank,
    'storage_tank': extra_tank, 'silo': extra_tank, 'hopper': extra_tank,
    'compressor': extra_compressor, 'valve': extra_valve,
    'splitter': extra_splitter, 'molecular_sieve': extra_molecular_sieve,
    'centrifuge': extra_centrifuge, 'drum_dryer': extra_drum_dryer,
    'thermal_oxidizer': extra_thermal_oxidizer, 'scrubber': extra_scrubber,
    'decanter': extra_settler, 'boiler_turbogenerator': extra_boiler,
    'cooling_tower': extra_cooling_tower, 'chiller': extra_chiller,
    'heat_exchanger_network': extra_hxn,
    'process_water_center': extra_process_water,
    'anaerobic_reactor': extra_anaerobic, 'membrane_bioreactor': extra_membrane,
    'filter': extra_filter, 'reverse_osmosis': extra_reverse_osmosis,
    'grain_handling': extra_flow, 'hammer_mill': extra_flow,
    'conveyor': extra_flow, 'jet_cooker': extra_flow,
    'cip_package': extra_flow, 'air_package': extra_flow,
    'fire_water_tank': extra_flow,
}


def extract_units(system, topo, col):
    """Per-scenario unit records and the units that do not conserve mass."""
    static = {r['id']: r for r in topo['units']}
    sk = {u: key for u, key in topo['unit_key'].items()}
    records, residuals = {}, {}
    for u in system.units:
        key = topo['unit_key'][u]
        kind = static[key]['kind']
        F_in = sum(_f_mass(s) for s in u.ins)
        F_out = sum(_f_mass(s) for s in u.outs)
        installed = float(u.installed_cost or 0.0)
        has_ports = bool(len(u.ins) or len(u.outs))
        active = (F_in + F_out > FLOW_TOL) if has_ports else installed > 0.0
        if not active and installed > 0.0:
            col.warn(f'unit {key} carries no flow but costs {installed:,.0f} $ installed')
        units_of = {**DESIGN_UNITS_FALLBACK.get(type(u).__name__, {}),
                    **(getattr(u, '_units', {}) or {})}
        design = {}
        if active:
            for name, value in u.design_results.items():
                if isinstance(value, bool):
                    design[name] = [value, '']
                elif isinstance(value, str):
                    design[name] = [value, '']
                else:
                    try:
                        design[name] = [float(value), units_of.get(name, '')]
                    except (TypeError, ValueError):
                        design[name] = [str(value), '']
        heat_utilities = []
        for h in u.heat_utilities:
            if h.agent is None or not h.duty:
                continue
            heat_utilities.append({'agent': h.agent.ID, 'duty': float(h.duty),
                                   'flow': float(h.flow), 'cost': float(h.cost)})
        extra = {}
        getter = EXTRA_BY_KIND.get(kind)
        if getter is not None and active:
            try:
                extra = getter(u, sk)
            except Exception as e:  # reported, never silently dropped
                col.warn(f'unit {key}: extra results failed '
                         f'({type(e).__name__}: {e})')
        if kind == 'evaporator' and extra.get('bypassed'):
            design = {}  # BioSTEAM leaves the previous design in place
        if active and not u.purchase_costs and kind not in COSTLESS_KINDS:
            # the package ran the unit as a pass-through (nothing to
            # separate or to evaporate): flow, but no design and no cost
            extra['bypassed'] = True
        duplicates = [h for i, h in enumerate(heat_utilities)
                      if any(h == other for other in heat_utilities[:i])]
        if duplicates and not static[key]['aux']:
            extra['heat_utilities_counted_twice'] = True
            col.warn(f'unit {key}: BioSTEAM lists its {duplicates[0]["agent"]} duty '
                     f'({duplicates[0]["duty"]:.4g} kJ/h) twice; exported as booked')
        records[key] = {
            'active': bool(active),
            'design': design,
            'purchase_costs': {k: float(v) for k, v in u.purchase_costs.items()},
            'purchase_cost': float(u.purchase_cost or 0.0),
            'installed_cost': installed,
            'utility_cost': float(u.utility_cost or 0.0),
            'power': float(u.power_utility.rate),
            'heat_utilities': heat_utilities,
            'duty': float(sum(h['duty'] for h in heat_utilities)),
            'F_mass_in': F_in, 'F_mass_out': F_out,
            'extra': {k: v for k, v in extra.items() if v is not None},
        }
        if abs(F_in - F_out) > 1e-3:
            residuals[key] = F_in - F_out
    return records, residuals


def extract_mass_balance(topo, streams, unit_residuals):
    F_in = sum(streams[r['id']]['F_mass'] for r in topo['streams'] if r['source'] is None)
    F_out = sum(streams[r['id']]['F_mass'] for r in topo['streams'] if r['sink'] is None)
    return {'in': F_in, 'out': F_out, 'residual': F_in - F_out,
            'relative_residual': (F_in - F_out) / F_in if F_in else None,
            'unit_residuals': unit_residuals}


def extract_feeding(system_module, V406):
    fbs = system_module.fbs_spec
    import numpy as np
    d = V406.nsk_results_specific_tau_dict
    u = system_module.f.unit
    spec = fbs.current_specifications
    # a feed train that carries nothing keeps its previous settings: null
    on = lambda unit, value: float(value) if _f_mass(unit.ins[0]) > FLOW_TOL else None
    return {
        'threshold_conc': spec['threshold_conc'], 'target_conc': spec['target_conc'],
        'max_n_spikes': spec['max_n_spikes'], 'tau_max': spec['tau_max'],
        'spike_conc': spec['spike_conc'],
        'n_spikes': int(round(d['curr_n_glu_spikes'])),
        'split_to_initial_feed': float(np.atleast_1d(fbs.splitter.split)[0]),
        'initial_feed_conc': float(fbs.get_conc(V406.ins[0])) if V406.ins[0].F_mass else None,
        'spike_feed_conc': (float(fbs.get_conc(V406.ins[V406.spike_feed_index]))
                            if V406.ins[V406.spike_feed_index].F_mass else None),
        'evaporator_V': {'initial': on(u.F301, u.F301.V), 'spike': on(u.F302, u.F302.V)},
        'water_to_sugar_mol_ratio': {
            'initial': on(u.M301, u.M301.water_to_sugar_mol_ratio),
            'spike': on(u.M302, u.M302.water_to_sugar_mol_ratio)},
    }


def extract_kinetics(system_module, V406, burden_on, burden_model=None):
    """Everything a port of the kinetic model needs to reproduce V406."""
    import numpy as np
    nkm = V406.nsk_kinetic_model
    r = nkm._te
    rules = set(r.getAssignmentRuleIds()) | set(r.getRateRuleIds())
    ids = [p for p in r.getGlobalParameterIds()
           if p not in rules and p not in KINETIC_STATE_PARAMETERS]
    intended = {p: float(r[p]) for p in ('k_7', 'k_8')}
    with system_module._apply_enzyme_burden():
        parameters = {p: float(r[p]) for p in ids}
    cols = list(V406.nsk_results_col_names)
    row0 = dict(zip(cols, V406.nsk_results[0]))
    last = dict(zip(cols, V406.nsk_results[-1]))
    species = list(r.getFloatingSpeciesIds())
    initial = {s: float(row0[f'[{s}]']) for s in species if f'[{s}]' in row0}
    initial.update({'X_a': float(row0['X_a']), 'X_AcDH': float(row0['X_AcDH']),
                    'env': float(row0['env']), 'is_aerobic': float(row0['is_aerobic']),
                    'n_glu_spikes': float(row0['n_glu_spikes']),
                    'tot_vol_glu_feed_added': float(row0['tot_vol_glu_feed_added'])})
    burden = {}
    if burden_on and burden_model is not None:
        result = burden_model.evaluate(
            {name: float(getattr(r, name)) for name in burden_model.required_capacities()})
        burden = {'factor': float(result.burden_factor), 'feasible': bool(result.feasible),
                  'Phi_M': float(result.Phi_M), 'F_flex': float(result.F_flex),
                  'phi_T': float(result.phi_T)}
    integrator = r.integrator
    aeration = V406.aeration
    spec = system_module.fbs_spec.current_specifications
    air = V406.ins[aeration.air_index]
    return {
        'model': {
            'name': 'Bhagwat2026_Yeast_Ethanol_Isobutanol',
            'antimony': 'nskinetics/models/s_cerevisiae_ferm_fb_inhib_mod_ibo/'
                        's_cerevisiae_ferm_fb_inhib_mod_ibo_antimony.txt',
            'species': species,
            'rate_rule_variables': list(r.getRateRuleIds()),
            'compartment': 'env',
            'units': {'time': 'h', 'concentration': 'g/L (per litre of water)',
                      'volume': 'relative to the initial charge (env = 1 at t = 0)'},
        },
        'parameters': parameters,
        'initial': initial,
        'spike': {
            'trigger': 's_glu <= threshold_conc_glu_spike && n_glu_spikes < max_n_glu_spikes',
            'threshold_conc': parameters.get('threshold_conc_glu_spike'),
            'target_conc': parameters.get('target_conc_glu_spike'),
            'feed_conc': parameters.get('conc_glu_feed_spike'),
            'volume_added': 'env*(target - s_glu)/(feed_conc - target), s_glu at the trigger',
            'delay': parameters.get('glucose_feed_spikeDelay'),
            'cap_requested': spec['max_n_spikes'],
            'cap_accepted': int(round(last['n_glu_spikes'])),
            'retry_rule': 'full run at cap_requested; while glucose at tau_max '
                          '(rounded to 2 decimals) is not 0 and the cap is > 0: '
                          'rerun with the cap one lower (first retry = spikes '
                          'fired by the full run - 1)',
        },
        'aeration': {
            'stage_1_max_time': float(aeration.stage_1_max_time),
            'stage_1_max_x': float(aeration.stage_1_max_x),
            'events': ['is_aerobic = 0 when time >= stage_1_max_time',
                       'is_aerobic = 0 when x >= stage_1_max_x'],
            'kLa': parameters.get('kLa'), 'C_O2_sat': parameters.get('C_O2_sat'),
            'anaerobic_growth_mult': parameters.get('anaerobic_growth_mult'),
            'safety_factor': float(aeration.safety_factor),
            'stop_when_cell_density_plateaus': bool(aeration.stop_when_cell_density_plateaus),
            'tau_stop_aeration': float(V406.tau_stop_aeration),
            'cumulative_O2': float(V406.cumulative_O2),
            'cumulative_O2_units': 'mmol O2 per L of initial charge (sum of qO2*x*dt until aeration stops)',
            'air_flow_kmol_per_h': float(air.F_mol),
            'stoichiometric_O2_kmol_per_h': float(getattr(V406, 'stoich_O2_flow_req', float('nan'))),
        },
        'burden': {
            'on': bool(burden_on), 'k_7_intended': intended['k_7'],
            'k_8_intended': intended['k_8'], 'k_7_used': parameters['k_7'],
            'k_8_used': parameters['k_8'],
            'derate': parameters['k_7'] / intended['k_7'] if intended['k_7'] else None,
            **burden,
        },
        'tau_rule': {
            'policy': list(V406.tau_update_policy) if V406.tau_update_policy else None,
            'decimals': int(V406.n_decimal_places_for_tau_update_policy),
            'text': 'tau = time of the first output row, at or after the row of '
                    'the last spike, where glucose rounded to `decimals` equals '
                    'the rounded minimum of that part of the run',
            'success': bool(getattr(V406, '_tau_update_success', True)),
        },
        'integration': {
            't_end': float(V406.tau_max), 'n_points': int(V406.n_simulation_steps),
            'integrator': integrator.getName() if hasattr(integrator, 'getName') else 'cvode',
            'relative_tolerance': float(integrator.relative_tolerance),
            'absolute_tolerance': float(integrator.absolute_tolerance),
        },
        'notes': (
            'Species are amounts in the compartment env (their concentration '
            'is amount/env); rate laws are extensive (g/h per litre of initial '
            'charge) and X_a, X_AcDH are intensive fractions. The run starts at '
            'env = 1 with is_aerobic = 1 and the concentrations in `initial` '
            '(initial feed plus seed, per litre of water). A glucose spike adds '
            'spike.volume_added of feed at spike.feed_conc: env grows, every '
            'other species is diluted by env_old/env_new, glucose is set to '
            'the target and n_glu_spikes increases by one. Aeration (is_aerobic '
            '= 1) ends at the first of the two stage-1 events. `parameters` '
            'are the values used by the accepted run (k_7 and k_8 already '
            'derated by the enzyme burden when burden.on). The output grid is '
            'integration.n_points equally spaced rows from 0 to t_end; tau and '
            'the event times are read off that grid. spike.cap_accepted is the '
            'spike count of the accepted run: integrating once with '
            'max_n_glu_spikes = cap_accepted reproduces the trajectory.'),
    }


def extract_fermentation(V406, col):
    """V406 trajectory, events and the package's fermentation metrics."""
    import numpy as np
    d = V406.nsk_results_dict
    tau_row = V406.nsk_results_specific_tau_dict
    t = np.asarray(d['time'], dtype=float)
    series, meta = {}, {}
    for key, var, label, units in FERMENTATION_SERIES:
        if var not in d:
            col.warn(f'fermentation series {key}: model selection {var!r} not recorded')
            continue
        series[key] = clean(np.asarray(d[var], dtype=float), 5)
        meta[key] = {'label': label, 'units': units, 'var': var}
    for key in ('glucose', 'ethanol', 'isobutanol', 'cells', 'active_cells',
                'acetate', 'acetaldehyde', 'pyruvate'):
        if key in meta:
            meta[key]['basis'] = 'per litre of water'
    counts = np.asarray(d['curr_n_glu_spikes'], dtype=float)
    spikes = [float(t[i]) for i in range(1, len(t)) if counts[i] > counts[i - 1] + 0.5
              for _ in range(int(round(counts[i] - counts[i - 1])))]
    tau = float(tau_row['time'])
    results = {
        'ethanol_titer': tau_row['[s_EtOH]'],
        'ethanol_yield': tau_row['y_EtOH_glu_added'],
        'ethanol_productivity': tau_row['[s_EtOH]'] / tau if tau else None,
        'isobutanol_titer': tau_row['[s_IBO]'],
        'isobutanol_yield': tau_row['y_IBO_glu_added'],
        'isobutanol_productivity': tau_row['[s_IBO]'] / tau if tau else None,
        'n_spikes': int(round(tau_row['curr_n_glu_spikes'])),
        'tau': tau,
        'cell_density': tau_row['[x]'],
        'active_cell_density': tau_row['curr_a'],
        'glucose_residual': tau_row['[s_glu]'],
        'acetate': tau_row['[s_acetate]'],
        'combined_yield': tau_row['y_EtOH_IBO_glu_added'],
        'ethanol_yield_consumed': tau_row['y_EtOH_glu_consumed'],
        'isobutanol_yield_consumed': tau_row['y_IBO_glu_consumed'],
        'volume_ratio': tau_row['curr_env'],
    }
    return {
        't': clean(t, 5), 'series': series, 'seriesMeta': meta,
        'events': {'spikes': clean(spikes, 5),
                   'aeration_end': float(V406.tau_stop_aeration),
                   'tau': tau, 'tau_max': float(V406.tau_max)},
        'results': results,
        'definitions': (
            'Titers are the model concentrations at tau, g per litre of water '
            '([s_EtOH], [s_IBO]); yields are g product per g glucose added '
            '(y_EtOH_glu_added, y_IBO_glu_added); productivities are titer / '
            'tau: the definitions of the package metrics '
            '(models_EtOH_IBO_corn). Spike times are the first output row '
            'that shows the new spike count.'),
    }


def extract_reference(V406):
    """Full-precision RoadRunner state trajectory (kinetics test fixture)."""
    import numpy as np
    d = V406.nsk_results_dict
    cols = [c for c in REFERENCE_COLUMNS if c in d]
    return {'columns': cols,
            'rows': [clean(row, 8) for row in
                     np.column_stack([np.asarray(d[c], dtype=float) for c in cols]).tolist()],
            'tau_index': int(V406.tau_index),
            'tau_index_stop_aeration': int(V406.tau_index_stop_aeration)}


def extract_tea(system_module, topo, streams, solution, full_solution, utility_prices, col):
    """TEA summary, area metrics and the annual cost breakdown."""
    import biosteam as bst
    sm = system_module
    tea, system, f = sm.corn_EtOH_IBO_sys_tea, sm.corn_EtOH_IBO_sys, sm.f
    hours = float(tea.operating_hours)
    nan_to_none = lambda x: None if x is None or not math.isfinite(x) else float(x)
    key_of = lambda s: topo['stream_key'][id(s)]

    ethanol, isobutanol = f.stream.ethanol, f.stream.isobutanol
    products = {'ethanol': ethanol, 'isobutanol': isobutanol,
                'DDGS': f.stream.DDGS, 'crude_oil': f.stream.crude_oil}
    MPSP = {k: nan_to_none(v) for k, v in solution['MPSPs'].items()}
    IRR = solution['IRR']
    NPV, TCI = float(tea.NPV), float(tea.TCI)

    # ---- prices
    prices = {'ethanol': float(sm.V513.ethanol_price),
              'isobutanol': float(sm.V514.isobutanol_price)}
    for r in topo['streams']:
        if r['id'] in prices or r['role'] == 'internal':
            continue
        price = streams[r['id']]['price']
        if price:
            prices[r['id']] = price
    prices['electricity'] = float(bst.PowerUtility.price)
    for name, price in bst.stream_utility_prices.items():
        prices.setdefault(name.lower().replace(' ', '_'), float(price))

    # ---- unit groups
    def group_record(group, area_id):
        m = {metric.name: float(metric()) for metric in group.metrics}
        return {'area': area_id, 'group': group.name,
                'installed_cost': m.get('Installed equipment cost', 0.0) * 1e6,
                'heating_duty': m.get('Heating duty', 0.0) * 1e6,
                'cooling_duty': m.get('Cooling duty', 0.0) * 1e6,
                'power': m.get('Electricity consumption', 0.0) * 1e3,
                'material_cost': m.get('Operating cost', 0.0) * hours}
    by_area, other_groups = [], []
    for group in sm.unit_groups:
        if len(group.units):
            by_area.append(group_record(group, AREA_INFO[group.name][0]))
        else:
            other_groups.append(group_record(group, None))

    # ---- annual cost breakdown
    breakdown = []
    def add(item, kind, per_year, **more):
        if per_year:
            breakdown.append({'item': item, 'kind': kind,
                              'cost_per_year': float(per_year), **more})
    for s in system.feeds:
        if s.price and s.F_mass:
            key = key_of(s)
            add(STREAM_NAMES.get(key, key), 'material', s.cost * hours, stream=key)
    for key, (name, price, sign) in utility_prices.items():
        add(STREAM_NAMES.get(key, f'{name} ({key})'), 'utility',
            sign * price * streams[key]['F_mass'] * hours, stream=key)
    heat_cost = sum(h.cost for u in system.units for h in u.heat_utilities)
    add('Purchased heating and cooling utilities', 'utility', heat_cost * hours)
    add('Electricity (net; negative = sold)', 'utility',
        float(system.power_utility.cost) * hours)
    FCI = float(tea.FCI)
    add('Labor, fringe benefits and supplies', 'fixed',
        tea.labor_cost * (1 + tea.fringe_benefits + tea.supplies))
    add('Maintenance', 'fixed', FCI * tea.maintenance)
    add('Property tax, insurance and administration', 'fixed',
        FCI * (tea.property_tax + tea.property_insurance + tea.administration))
    for s in system.products:
        if s.price and s.F_mass:
            key = key_of(s)
            add(STREAM_NAMES.get(key, key), 'sales', s.cost * hours, stream=key)
    total = lambda kind: sum(i['cost_per_year'] for i in breakdown if i['kind'] == kind)
    checks = {
        'material_cost_residual': total('material') - float(tea.material_cost),
        'utility_cost_residual': total('utility') - float(tea.utility_cost),
        'FOC_residual': total('fixed') - float(tea.FOC),
        'sales_residual': total('sales') - float(tea.sales),
        'installed_cost_residual': (sum(g['installed_cost'] for g in by_area + other_groups)
                                    - float(tea.installed_equipment_cost)),
        'operating_cost_residual': (sum(g['material_cost'] for g in by_area + other_groups)
                                    - float(tea.AOC)),
    }
    for name, value in checks.items():
        scale = max(abs(float(tea.AOC)), 1.0) if 'installed' not in name else max(TCI, 1.0)
        if abs(value) > 1e-4 * scale:
            col.warn(f'TEA check {name} = {value:,.0f} (cost breakdown does not close)')

    def purity(stream, ID):
        return float(stream.imass[ID]) / float(stream.F_mass) if stream.F_mass else None
    V406 = sm.V406
    def recovery(stream, ID):
        made = float(V406.outs[0].imol[ID] + V406.outs[1].imol[ID])
        return float(stream.imol[ID]) / made if made > 1e-9 else None
    power = system.power_utility
    return {
        'IRR': nan_to_none(IRR),
        'MPSP': {'ethanol': MPSP.get('ethanol'), 'isobutanol': MPSP.get('isobutanol')},
        'MESP_per_GGE': (MPSP['ethanol'] * USD_PER_KG_TO_USD_PER_GGE
                         if MPSP.get('ethanol') is not None else None),
        'TCI': TCI,
        'installed_equipment_cost': float(tea.installed_equipment_cost),
        'AOC': float(tea.AOC), 'FOC': float(tea.FOC), 'VOC': float(tea.VOC),
        'material_cost': float(tea.material_cost),
        'utility_cost': float(tea.utility_cost),
        'sales': float(tea.sales), 'NPV': NPV,
        'production': {k: float(s.F_mass) for k, s in products.items()},
        'prices': prices,
        'by_area': by_area,
        'cost_breakdown': breakdown,
        'sensitivity': [],
        'MPSP_stream': {k: nan_to_none(v) for k, v in full_solution['MPSPs'].items()},
        'PI': NPV / TCI if TCI else None,
        'FCI': FCI, 'working_capital': float(tea.working_capital),
        'purchase_cost': float(tea.purchase_cost),
        'annual_depreciation': float(tea.annual_depreciation),
        'electricity': {'consumed': float(power.consumption),
                        'produced': float(power.production),
                        'net': float(power.rate),
                        'cost_per_year': float(power.cost) * hours},
        'purity': {'ethanol': purity(ethanol, 'Ethanol'),
                   'isobutanol': purity(isobutanol, 'Isobutanol')},
        'recovery': {'ethanol': recovery(ethanol, 'Ethanol'),
                     'isobutanol': recovery(isobutanol, 'Isobutanol')},
        'parameters': {
            'IRR_hurdle': float(tea.IRR), 'income_tax': float(tea.income_tax),
            'duration': list(tea.duration), 'depreciation': str(tea.depreciation),
            'operating_days': float(tea.operating_days),
            'lang_factor': tea.lang_factor,
            'construction_schedule': [float(i) for i in tea.construction_schedule],
            'WC_over_FCI': float(tea.WC_over_FCI),
            'labor_cost': float(tea.labor_cost),
            'fringe_benefits': float(tea.fringe_benefits),
            'supplies': float(tea.supplies), 'maintenance': float(tea.maintenance),
            'property_tax': float(tea.property_tax),
            'property_insurance': float(tea.property_insurance),
            'administration': float(tea.administration),
        },
        'other_groups': other_groups,
        'checks': checks,
    }


#: Multipliers of the baseline for the relative sensitivity ranges.
SENSITIVITY_FACTORS = (0.5, 0.625, 0.75, 0.875, 1.0, 1.125, 1.25, 1.375, 1.5)
#: Absolute sensitivity ranges (the baseline is inserted when it is missing).
SENSITIVITY_IRR_HURDLE = (0.05, 0.075, 0.10, 0.125, 0.15, 0.175, 0.20, 0.25, 0.30)
SENSITIVITY_OPERATING_DAYS = (270.0, 285.0, 300.0, 315.0, 330.0, 340.0, 350.0, 360.0, 365.0)
SENSITIVITY_INCOME_TAX = (0.0, 0.05, 0.10, 0.15, 0.21, 0.25, 0.30, 0.35, 0.40)
SENSITIVITY_RESPONSES = ('MPSP_ethanol', 'MPSP_isobutanol', 'IRR', 'NPV')


def extract_sensitivity(sm, col):
    """One-at-a-time TEA sensitivities on the CURRENT flowsheet state.

    Every parameter is a price or a TEA setting, so nothing is simulated
    again: the parameter is set, the TEA is re-solved
    (``system.solve_TEA_at_IRR``: both MPSPs at the hurdle IRR, then the IRR
    and the NPV at market prices) and the parameter is put back. After the
    last one the baseline is solved again and must be reproduced.

    Returns
    -------
    list of dict
        ``parameter``, ``label``, ``units``, ``baseline``, ``baseline_index``,
        ``values``, ``applied`` (how the value is set), ``applicable`` and
        one list per response of ``SENSITIVITY_RESPONSES`` (``null`` where
        the response is not a function of the parameter).
    """
    import biosteam as bst
    tea, system, f = sm.corn_EtOH_IBO_sys_tea, sm.corn_EtOH_IBO_sys, sm.f
    stream = f.stream
    prices = bst.stream_utility_prices
    utility_units = [u for u in system.units
                     if u._inlet_utility_indices or u._outlet_utility_indices]
    cost_units = list(system.cost_units)
    installed = {u: dict(u.installed_costs) for u in cost_units}

    def solve():
        solution = sm.solve_TEA_at_IRR()
        MPSPs = solution['purity_adjusted_MPSPs']
        return {'MPSP_ethanol': float(MPSPs['ethanol']),
                'MPSP_isobutanol': float(MPSPs['isobutanol']),
                'IRR': float(solution['IRR']), 'NPV': float(tea.NPV)}

    def reload_utility_costs():
        for u in utility_units:
            u._load_operation_costs()

    def stream_price(*IDs):
        streams = [getattr(stream, ID) for ID in IDs]
        original = [s.price for s in streams]
        def apply(value):
            for s, p in zip(streams, original):
                s.price = p * value / original[0]
        def restore():
            for s, p in zip(streams, original):
                s.price = p
        return original[0], apply, restore

    def attribute(obj, name):
        original = getattr(obj, name)
        return (float(original), lambda value: setattr(obj, name, value),
                lambda: setattr(obj, name, original))

    def natural_gas():
        original = {name: prices[name] for name in ('Natural gas', 'Fuel')}
        def apply(value):
            for name, p in original.items():
                prices[name] = p * value / original['Natural gas']
            reload_utility_costs()
        def restore():
            prices.update(original)
            reload_utility_costs()
        return float(original['Natural gas']), apply, restore

    def installed_cost():
        def apply(value):
            for u, costs in installed.items():
                for name, cost in costs.items():
                    u.installed_costs[name] = cost * value
        return 1.0, apply, lambda: apply(1.0)

    hours = float(tea.operating_hours)
    def operating_days():
        def apply(value):
            tea.operating_hours = 24.0 * value
        def restore():
            tea.operating_hours = hours
        return hours / 24.0, apply, restore

    relative = lambda baseline: [baseline * i for i in SENSITIVITY_FACTORS]
    def absolute(values):
        return lambda baseline: sorted({*values, baseline})

    makes_isobutanol = not stream.isobutanol.isempty()
    enzymes_equal = abs(stream.alpha_amylase.price - stream.gluco_amylase.price) < 1e-12
    #: (parameter, label, units, (baseline, apply, restore), values, responses
    #:  that are NOT functions of it, how it is applied, applicable)
    specifications = [
        ('corn_price', 'Corn price', '$/kg', stream_price('corn'), relative, (),
         'price of the corn feed stream', True),
        ('ethanol_price', 'Ethanol market price', '$/kg ethanol',
         attribute(sm.V513, 'ethanol_price'), relative, ('MPSP_ethanol',),
         'V513.ethanol_price; the ethanol stream is priced at this times its '
         'ethanol mass fraction whenever it is not the product being solved', True),
        ('isobutanol_price', 'Isobutanol market price', '$/kg isobutanol',
         attribute(sm.V514, 'isobutanol_price'), relative, ('MPSP_isobutanol',),
         'V514.isobutanol_price; the isobutanol stream is priced at this times '
         'its isobutanol mass fraction whenever it is not the product being '
         'solved', makes_isobutanol),
        ('DDGS_price', 'DDGS price', '$/kg', stream_price('DDGS'), relative, (),
         'price of the DDGS product stream', True),
        ('corn_oil_price', 'Corn oil price', '$/kg', stream_price('crude_oil'), relative, (),
         'price of the crude corn oil product stream', True),
        ('natural_gas_price', 'Natural gas price', '$/kg', natural_gas(), relative, (),
         "biosteam.stream_utility_prices['Natural gas'] and ['Fuel'] (boiler, "
         'DDGS dryer and thermal oxidizer), then the stream-utility costs of '
         'those units are reloaded', True),
        ('steam_price', 'Purchased jet-cooker steam price', '$/kg',
         stream_price('steam'), relative, (), 'price of the steam feed stream', True),
        ('enzyme_price', 'Enzyme price (alpha-amylase and glucoamylase)',
         '$/kg' if enzymes_equal else '$/kg alpha-amylase',
         stream_price('alpha_amylase', 'gluco_amylase'), relative, (),
         'prices of the alpha_amylase and gluco_amylase feed streams, scaled '
         'together', True),
        ('installed_cost_multiplier', 'Installed equipment cost multiplier', '-',
         installed_cost(), relative, (),
         'every entry of every unit\'s installed_costs is multiplied (FCI, '
         'working capital, depreciation and the FCI-based fixed costs follow)', True),
        ('IRR_hurdle', 'Hurdle rate (IRR at which the MPSP is solved)', '-',
         attribute(tea, 'IRR'), absolute(SENSITIVITY_IRR_HURDLE), ('IRR',),
         'tea.IRR: the MPSPs are solved at this IRR and the NPV is discounted '
         'at it', True),
        ('operating_days', 'Operating days per year', 'd/y', operating_days(),
         absolute(SENSITIVITY_OPERATING_DAYS), (),
         'tea.operating_hours = 24 x days (hourly flows and equipment '
         'unchanged)', True),
        ('income_tax', 'Income tax rate', '-', attribute(tea, 'income_tax'),
         absolute(SENSITIVITY_INCOME_TAX), (), 'tea.income_tax', True),
    ]
    state = lambda: [float(i) for i in (tea.TCI, tea.AOC, tea.sales, tea.IRR,
                                        tea.operating_hours, tea.income_tax)]
    same = lambda a, b, rtol=1e-9: (a == b or (math.isnan(a) and math.isnan(b))
                                    or abs(a - b) <= rtol * max(abs(a), abs(b), 1e-12))
    # the IRR is a root found to the solver's tolerance, not a closed form
    rtol = {'IRR': 1e-6}
    baseline, baseline_state = solve(), state()
    records = []
    for (parameter, label, units, (base, apply, restore), make_values,
         not_functions, applied, applicable) in specifications:
        values = [float(v) for v in make_values(float(base))]
        record = {'parameter': parameter, 'label': label, 'units': units,
                  'baseline': float(base), 'baseline_index': None,
                  'values': values, 'applied': applied, 'applicable': bool(applicable)}
        if base in values:
            record['baseline_index'] = values.index(base)
        responses = {name: [] for name in SENSITIVITY_RESPONSES}
        for value in values:
            if not applicable or (parameter == 'installed_cost_multiplier' and value <= 0):
                point = {}
            else:
                try:
                    apply(value)
                    point = solve()
                except Exception as e:
                    col.warn(f'sensitivity {parameter} = {value:.6g} failed '
                             f'({type(e).__name__}: {e})')
                    point = {}
                finally:
                    restore()
            for name in SENSITIVITY_RESPONSES:
                responses[name].append(None if name in not_functions else point.get(name))
        record.update(responses)
        records.append(record)
        for name in SENSITIVITY_RESPONSES:   # the baseline point is the baseline
            i = record['baseline_index']
            if applicable and i is not None and name not in not_functions:
                if responses[name][i] is None \
                        or not same(float(responses[name][i]), baseline[name],
                                    rtol.get(name, 1e-9)):
                    col.issue(f'sensitivity {parameter}: {name} at the baseline value '
                              f'is {responses[name][i]}, baseline is {baseline[name]}')
    final, final_state = solve(), state()
    if not (all(same(final[k], baseline[k], rtol.get(k, 1e-9)) for k in baseline)
            and all(same(a, b) for a, b in zip(final_state, baseline_state))):
        col.issue(f'TEA not restored after the sensitivities: {baseline} -> {final}; '
                  f'{baseline_state} -> {final_state}')
    return records


def run_worker(scenario, part_path, n_sims=2, pin_tolerance=0.02, sensitivity=True):
    """Simulate one scenario in THIS process and write its part file."""
    import warnings
    warnings.filterwarnings('ignore')
    t0 = time.time()
    from importlib.metadata import version, PackageNotFoundError
    import numpy as np
    import biosteam as bst
    from nskinetics.biorefineries import isobutanol
    from nskinetics.biorefineries.isobutanol import scenarios, system as sm
    from nskinetics.biorefineries.isobutanol import process_settings

    col = Collector()
    isobutanol.load()                       # default build: both trains, S201.split = 1
    bundle = scenarios.load_scenario(scenario)   # workbook + feeding + one simulation
    feeding_kwargs = bundle['feeding_kwargs']
    solutions = []
    for i in range(max(int(n_sims), 1)):
        bundle['model_specification'](**feeding_kwargs)
        solutions.append(bundle['solve_TEA']())
    solution = solutions[-1]
    full_solution = sm.solve_TEA_at_IRR(IRR_for_MPSP=0.15)
    V406 = bundle['V406']
    system = sm.corn_EtOH_IBO_sys
    spec = bundle['spec']

    # ---- validation (a failure here excludes the scenario from the file)
    convergence = dict(sm.last_convergence)
    if not convergence.get('converged'):
        col.issue(f'flowsheet not converged: final drift {convergence.get("final_drift")}')
    residual = getattr(V406, 'spike_feed_residual', None)
    if residual is None or abs(residual) > scenarios.SPIKE_FEED_RESIDUAL_TOL:
        col.issue(f'V406 spike-feed residual {residual} exceeds '
                  f'{scenarios.SPIKE_FEED_RESIDUAL_TOL}')
    pins, deviation, stability = {}, {}, {}
    pin_warnings = []
    for ID, pin in spec.expected.items():
        value = solution['MPSPs'][ID]
        # the MPSP of a trace co-product (hundreds of $/kg on a few kg/h) is
        # reported but neither it nor its noise is a reason to fail
        trace = float(getattr(sm.f.stream, ID).F_mass) < TRACE_PRODUCT_FLOW
        pins[ID] = None if math.isnan(pin) else pin
        if math.isnan(pin) != math.isnan(value):
            col.issue(f'{ID} MPSP {value} vs documented pin {pin} (nan mismatch)')
        elif not math.isnan(pin):
            deviation[ID] = (value - pin) / abs(pin)
            if abs(deviation[ID]) > pin_tolerance and not trace:
                pin_warnings.append(f'{ID} MPSP {value:.5g} is {deviation[ID]:+.2%} '
                                    f'from the documented pin {pin:.5g}')
        if len(solutions) > 1:
            previous = solutions[-2]['MPSPs'][ID]
            if not (math.isnan(previous) and math.isnan(value)):
                stability[ID] = (value - previous) / abs(previous) if previous else None
                if stability[ID] is None or abs(stability[ID]) > 5e-3:
                    (col.warn if trace else col.issue)(
                        f'{ID} MPSP not stable between simulations: '
                        f'{previous} -> {value}')
    if not math.isfinite(solution['IRR']):
        col.warn(f'IRR is {solution["IRR"]} (the cash flows have no real rate of return; none is reported)')

    # ---- extraction
    topo = build_topology(system, sm.unit_groups, col)
    for uid, k, s in topo['unused_ports']:
        if _f_mass(s) > FLOW_TOL:
            col.issue(f'unit {uid}: inlet {k} is exported as an unused (null) '
                      f'port but carries {_f_mass(s):.4g} kg/h')
    utility_prices = stream_utility_prices(system, topo)
    streams, chemicals = extract_streams(topo, utility_prices)
    units, unit_residuals = extract_units(system, topo, col)
    mass_balance = extract_mass_balance(topo, streams, unit_residuals)
    fermentation = extract_fermentation(V406, col)
    label, description = SCENARIO_INFO.get(scenario, (scenario, ''))
    tea_record = extract_tea(sm, topo, streams, solution, full_solution,
                             utility_prices, col)
    if sensitivity:   # last: it re-solves the TEA (and must leave it as it was)
        t_sensitivity = time.time()
        tea_record['sensitivity'] = extract_sensitivity(sm, col)
        check = bundle['solve_TEA']()
        for ID, value in solution['MPSPs'].items():
            other = check['MPSPs'][ID]
            if not (math.isnan(value) and math.isnan(other)) \
                    and abs(other - value) > 1e-9 * abs(value):
                col.issue(f'{ID} MPSP changed across the sensitivities: {value} -> {other}')
        print(f'[{scenario}] sensitivities: {time.time() - t_sensitivity:.1f} s')
    record = {
        'id': scenario, 'label': label, 'description': description,
        'feeding': extract_feeding(sm, V406),
        'kinetics': extract_kinetics(sm, V406, bundle['burden_on'],
                                     bundle.get('burden_model')),
        'streams': streams,
        'units': units,
        'fermentation': fermentation,
        'tea': tea_record,
        'mass_balance': mass_balance,
        'validation': {
            'ok': not col.issues, 'issues': list(col.issues) + pin_warnings,
            'pins': pins, 'pin_deviation': deviation,
            'MPSP_stability': stability,
            'convergence': {k: (list(v) if isinstance(v, tuple) else v)
                            for k, v in convergence.items()},
            'spike_feed_residual': residual,
            'trace_products': [ID for ID in spec.expected
                               if float(getattr(sm.f.stream, ID).F_mass) < TRACE_PRODUCT_FLOW],
            'n_simulations': len(solutions) + 1,
        },
    }

    versions = {}
    for package in ('nskinetics', 'biosteam', 'thermosteam', 'biorefineries',
                    'hensmith', 'tellurium', 'libroadrunner', 'numpy', 'numba'):
        try:
            versions[package] = version(package)
        except PackageNotFoundError:
            versions[package] = None
    agents = []
    for kind, group in (('heating', bst.HeatUtility.heating_agents),
                        ('cooling', bst.HeatUtility.cooling_agents)):
        for agent in group:
            agents.append({'id': agent.ID, 'kind': kind, 'T': float(agent.T),
                           'P': float(agent.P)})
    part = {
        'scenario': scenario, 'ok': not col.issues,
        'issues': list(col.issues), 'warnings': list(col.warnings) + pin_warnings,
        'elapsed_s': round(time.time() - t0, 1),
        'meta': {
            'versions': versions,
            'python': '.'.join(str(i) for i in sys.version_info[:3]),
            'operating_hours': float(sm.corn_EtOH_IBO_sys_tea.operating_hours),
            'cepci': float(bst.CE), 'price_year': int(process_settings.PRICE_YEAR),
            'utility_agents': agents,
        },
        'chemicals': chemical_records(chemicals),
        'areas': topo['areas'], 'units': topo['units'], 'streams': topo['streams'],
        'record': record,
        'reference': extract_reference(V406),
    }
    write_json(part_path, clean(part), depth=5)
    r = fermentation['results']
    print(f'[{scenario}] ok={part["ok"]} tau={r["tau"]:.2f} h, '
          f'EtOH {r["ethanol_titer"]:.1f} g/L, IBO {r["isobutanol_titer"]:.1f} g/L, '
          f'IRR {solution["IRR"]:.4f}, MPSPs {solution["MPSPs"]}, '
          f'{part["elapsed_s"]} s')
    for message in col.issues:
        print(f'[{scenario}] ISSUE: {message}')
    for message in part['warnings']:
        print(f'[{scenario}] warning: {message}')
    return 0 if part['ok'] else 3

#%% Worker: phase equilibrium (no flowsheet)

P_ATM = 101325.0


def run_thermo_worker(part_path):
    """Compute the binary phase-equilibrium data of ``thermo`` with the
    property package of the flowsheet and write it as a part file.

    The chemicals are created exactly as ``isobutanol.system.load`` creates
    them (the corn chemicals plus isobutanol, acetic acid and acetaldehyde,
    default thermosteam ``Thermo``), and the curves come from the same calls
    the units make: ``Stream.get_bubble_point(keys).solve_Ty`` (what
    ``BinaryDistillation`` steps its McCabe-Thiele stages with) and
    ``MultiStream.lle`` (what the decanter ``LLESettler`` runs). No unit and
    no flowsheet is built.
    """
    import warnings
    warnings.filterwarnings('ignore')
    import numpy as np
    import thermosteam as tmo
    from scipy.optimize import brentq
    from biorefineries import corn

    chemicals = [c for c in corn.chemicals.create_chemicals()]
    chemicals += [tmo.Chemical('Isobutanol'), tmo.Chemical('AceticAcid'),
                  tmo.Chemical('Acetaldehyde')]
    tmo.settings.set_thermo(chemicals)
    thermo = tmo.settings.get_thermo()
    P = P_ATM
    probe = tmo.Stream(None, Water=1.0)
    Tb = {ID: float(thermo.chemicals[ID].Tsat(P)) for ID in ('Ethanol', 'Isobutanol', 'Water')}

    def bubble_curve(pair, x):
        """T and y(first species) at the bubble point of each x (one liquid)."""
        solve_Ty = probe.get_bubble_point(pair).solve_Ty
        T, y = [], []
        for xi in x:
            Ti, yi = solve_Ty(np.array((xi, 1.0 - xi)), P)
            T.append(float(Ti))
            y.append(float(yi[0]))
        return np.array(T), np.array(y)

    def relative_volatility(pair, x):
        """(y/x)/((1-y)/(1-x)) of the first species; its limits at the ends."""
        xc = np.clip(x, 1e-7, 1.0 - 1e-7)
        _, y = bubble_curve(pair, xc)
        return (y / xc) / ((1.0 - y) / (1.0 - xc))

    # ---- ethanol - water
    pair = ('Ethanol', 'Water')
    x = np.unique(np.concatenate([np.linspace(0.0, 0.8, 121), np.linspace(0.8, 1.0, 81)]))
    T, y = bubble_curve(pair, x)
    solve_Ty = probe.get_bubble_point(pair).solve_Ty
    x_az = brentq(lambda xi: solve_Ty(np.array((xi, 1.0 - xi)), P)[1][0] - xi, 0.5, 0.999,
                  xtol=1e-10)
    T_az = float(solve_Ty(np.array((x_az, 1.0 - x_az)), P)[0])
    ethanol_water = {
        'species': list(pair), 'P': P,
        'x': clean(x, 6), 'y': clean(y, 6), 'T': clean(T, 6),
        'relative_volatility': clean(relative_volatility(pair, x), 5),
        'azeotrope': {'x': float(x_az), 'T': T_az},
        'Tb': {ID: Tb[ID] for ID in pair},
        'by_pressure': {},
    }

    # ---- isobutanol - water (heteroazeotrope)
    pair = ('Isobutanol', 'Water')
    solve_Ty = probe.get_bubble_point(pair).solve_Ty

    def lle(T, z=0.25):
        """Mutual solubilities (mole fraction isobutanol) at T: aqueous, organic."""
        ms = tmo.MultiStream(None, l=[('Isobutanol', z), ('Water', 1.0 - z)], T=T, P=P)
        ms.lle(T=T, P=P, top_chemical='Isobutanol')
        if ms['L'].F_mol <= 0 or ms['l'].F_mol <= 0:
            raise RuntimeError(f'no liquid-liquid split at {T} K')
        return (float(ms.imol['l', 'Isobutanol'] / ms['l'].F_mol),
                float(ms.imol['L', 'Isobutanol'] / ms['L'].F_mol))

    def bubble_T(xi):
        return float(solve_Ty(np.array((xi, 1.0 - xi)), P)[0])

    # three-phase temperature: the aqueous phase saturated with isobutanol boils
    T_het = brentq(lambda T: bubble_T(lle(T)[0]) - T, 340.0, 372.0, xtol=1e-7)
    x_aq, x_org = lle(T_het)
    y_het = float(solve_Ty(np.array((x_aq, 1.0 - x_aq)), P)[1][0])
    T_org, y_org = solve_Ty(np.array((x_org, 1.0 - x_org)), P)
    consistency = {'T_bubble_organic_minus_T': float(T_org) - T_het,
                   'y_organic_minus_y_aqueous': float(y_org[0]) - y_het}
    x_low = np.linspace(0.0, x_aq, 41)
    x_gap = np.linspace(x_aq, x_org, 7)[1:-1]
    x_high = np.linspace(x_org, 1.0, 101)
    T_low, y_low = bubble_curve(pair, x_low)
    T_high, y_high = bubble_curve(pair, x_high)
    x = np.concatenate([x_low, x_gap, x_high])
    T = np.concatenate([T_low, np.full(len(x_gap), T_het), T_high])
    y = np.concatenate([y_low, np.full(len(x_gap), y_het), y_high])
    xh = np.unique(np.concatenate([np.linspace(0.0, 0.06, 49), np.linspace(0.06, 1.0, 95)]))
    Th, yh = bubble_curve(pair, xh)
    alpha = np.concatenate([relative_volatility(pair, x_low),
                            (y_het / x_gap) / ((1.0 - y_het) / (1.0 - x_gap)),
                            relative_volatility(pair, x_high)])
    T_binodal = sorted({*np.arange(293.15, T_het, 2.5).tolist(), 313.15, float(T_het)})
    binodal = [lle(Ti) for Ti in T_binodal]
    decanter = lle(313.15)
    isobutanol_water = {
        'species': list(pair), 'P': P,
        'x': clean(x, 6), 'y': clean(y, 6), 'T': clean(T, 6),
        'relative_volatility': clean(alpha, 5),
        'lle': {'x_aqueous': x_aq, 'x_organic': x_org, 'T': float(T_het),
                'y_azeotrope': y_het},
        'homogeneous': {'x': clean(xh, 6), 'y': clean(yh, 6), 'T': clean(Th, 6),
                        'relative_volatility': clean(relative_volatility(pair, xh), 5)},
        'binodal': {'T': clean(T_binodal, 6),
                    'x_aqueous': clean([b[0] for b in binodal], 6),
                    'x_organic': clean([b[1] for b in binodal], 6)},
        'decanter': {'T': 313.15, 'x_aqueous': decanter[0], 'x_organic': decanter[1]},
        'Tb': {ID: Tb[ID] for ID in pair},
        'consistency': consistency,
        'by_pressure': {},
    }
    models = {'activity': thermo.Gamma.__name__, 'fugacity': thermo.Phi.__name__,
              'poynting': thermo.PCF.__name__, 'mixture': type(thermo.mixture).__name__}
    C = lambda K: K - 273.15
    part = {
        'ok': True,
        'thermo': {
            'model': ('Modified UNIFAC (Dortmund) liquid activity coefficients '
                      f'({models["activity"]}), ideal vapour phase '
                      f'({models["fugacity"]}), no Poynting correction '
                      f'({models["poynting"]}); thermosteam pure-component vapour '
                      'pressures. The same models give the vapour-liquid and the '
                      'liquid-liquid equilibria.'),
            'models': models,
            'P': P,
            'convention': ('x, y: mole fraction of the FIRST-named species of each '
                           'system (ethanol; isobutanol), binary basis. T in K, P in '
                           'Pa. relative_volatility = (y/x)/((1-y)/(1-x)).'),
            'column_pressures': [P],
            'ethanol_water': ethanol_water,
            'isobutanol_water': isobutanol_water,
            'notes': [
                'Computed with thermosteam and the chemicals of the flowsheet: the '
                'bubble-point solver BinaryDistillation steps its stages with and '
                'the LLE solver of the decanter.',
                'Every distillation column of the flowsheet runs at 101325 Pa, so '
                'by_pressure is empty.',
                'To read y between grid points, interpolate relative_volatility '
                '(alpha) linearly in x and use y = alpha x / (1 + (alpha - 1) x): '
                'it is smooth and finite at both ends (its end values are the '
                'infinite-dilution limits), where interpolating y itself is '
                'several percent off for the very dilute bottoms the columns '
                'make (x of the order of 1e-4).',
                f'Ethanol-water: the model puts the azeotrope at x = {x_az:.4f}, '
                f'{C(T_az):.2f} C (literature: x about 0.89 to 0.90, 78.1 to 78.2 C).',
                f'Isobutanol-water: the model puts the heteroazeotrope at '
                f'{C(T_het):.2f} C with y(isobutanol) = {y_het:.4f} (y(water) = '
                f'{1 - y_het:.4f}) between liquids of x(isobutanol) = {x_aq:.4f} '
                f'and {x_org:.4f} (literature: 89.7 to 90 C, y(water) about 0.67). '
                'The exported data are the model\'s, which is what the flowsheet '
                'uses; its liquid-liquid compositions have not been compared with '
                'measured mutual solubilities.',
                'isobutanol_water.x/y/T is the physical diagram: between '
                'lle.x_aqueous and lle.x_organic two liquids coexist, so T and y '
                'are constant (the tie line). isobutanol_water.homogeneous is the '
                'single-liquid bubble-point curve that ignores the split; BioSTEAM '
                'steps the McCabe-Thiele stages of the isobutanol columns on it, '
                'and inside the miscibility gap it is metastable or unstable.',
                'binodal: mutual solubilities from 20 C to the heteroazeotrope '
                'temperature; decanter repeats the point at 313.15 K, the '
                'temperature of the decanter U202.',
                'No ternary data: the decanter loop of every scenario holds about '
                '2e-5 mole fraction ethanol, so the binary split is the split.',
            ],
        },
    }
    write_json(part_path, clean(part), depth=5)
    print(f'[thermo] ethanol-water azeotrope x = {x_az:.5f}, {C(T_az):.3f} C; '
          f'Tb ethanol {C(Tb["Ethanol"]):.2f}, water {C(Tb["Water"]):.2f}, '
          f'isobutanol {C(Tb["Isobutanol"]):.2f} C')
    print(f'[thermo] isobutanol-water heteroazeotrope {C(T_het):.3f} C, y_IBO = '
          f'{y_het:.5f}, x_aq = {x_aq:.5f}, x_org = {x_org:.5f}; consistency {consistency}')
    print(f'[thermo] decanter 40 C: x_aq = {decanter[0]:.5f}, x_org = {decanter[1]:.5f}')
    return 0

#%% Worker: feeding-strategy response surface

#: Default grids of the feeding-strategy surfaces: glucose target
#: concentrations [g/L] and spike caps. The scenario's own target and cap are
#: inserted so that its baseline is a grid point. ``refine_target_conc`` are
#: targets added later, near the baseline; they are simulated AFTER the nodes
#: of ``target_conc``, in the order those always had, so that refining a grid
#: leaves the values of its earlier nodes as they were (a node's result
#: depends, at the level of the recycle tolerance, on the nodes simulated
#: before it). ``refine_max_n_spikes`` are caps added later still: they are
#: simulated at every target in a second process (``--surface-pass 2``), for
#: the same reason.
SURFACE_GRIDS = {
    'A': {'target_conc': (60, 80, 100, 120, 140, 160, 180, 200, 210, 230, 240, 250,
                          265, 280, 300, 330, 360, 400),
          'refine_target_conc': (190, 205, 215, 226, 235, 245, 255),
          'max_n_spikes': (0, 1, 2, 3, 4, 5, 7, 10, 16),
          'refine_max_n_spikes': (6, 8, 9)},
    'opt_PI_TRY_informed': {
        'target_conc': (100, 120, 140, 160, 170, 180, 205, 220, 240, 260, 290, 320),
        'refine_target_conc': (175, 187, 200, 212),
        'max_n_spikes': (0, 1, 2, 3, 5, 8),
        'refine_max_n_spikes': (4, 6, 7)},
}
#: name -> (units, description) of the metrics a surface worker records.
SURFACE_METRICS = {
    'tau': ('h', 'fermentation time'),
    'n_spikes': ('-', 'glucose spikes actually fired (at most max_n_spikes)'),
    'ethanol_titer': ('g/L', 'ethanol at tau, per litre of water'),
    'isobutanol_titer': ('g/L', 'isobutanol at tau, per litre of water'),
    'ethanol_yield': ('g/g', 'ethanol per glucose added'),
    'isobutanol_yield': ('g/g', 'isobutanol per glucose added'),
    'ethanol_productivity': ('g/L/h', 'ethanol titer / tau'),
    'isobutanol_productivity': ('g/L/h', 'isobutanol titer / tau'),
    'ethanol_production': ('kg/h', 'denatured fuel ethanol product stream'),
    'isobutanol_production': ('kg/h', 'isobutanol product stream'),
    'DDGS_production': ('kg/h', 'DDGS product stream'),
    'MPSP_ethanol': ('$/kg', 'purity-adjusted ethanol MPSP at a 15 % IRR'),
    'MPSP_isobutanol': ('$/kg', 'purity-adjusted isobutanol MPSP at a 15 % IRR'),
    'IRR': ('-', 'IRR at market prices'),
    'NPV': ('$', 'NPV at market prices, 15 % discount rate'),
    'TCI': ('$', 'total capital investment'),
    'installed_equipment_cost': ('$', 'installed equipment cost'),
    'AOC': ('$/y', 'annual operating cost'),
    'reactor_volume': ('m3', 'volume of one fermentor of V406 (it steps when '
                             'number_of_reactors does)'),
}
#: name -> description of the integer outcomes a surface worker records per
#: node besides the metrics (the ``discrete`` grids of its part file;
#: ``combine_surface_passes`` turns them into ``metrics.number_of_reactors``
#: and ``changed_units`` of the output).
SURFACE_DISCRETE = {
    'n_spikes': 'glucose spikes actually fired (metrics.n_spikes as an integer)',
    'number_of_reactors': 'fermentors of V406 (design "Number of reactors")',
    'plant_state': 'index into plant_states: which units are inactive or bypassed',
}
#: (units, description) of metrics.number_of_reactors of the output.
SURFACE_NUMBER_OF_REACTORS = ('-', 'fermentors of V406 (design "Number of reactors")')
#: The per-node fields of the output that are not continuous (``discrete``).
SURFACE_DISCRETE_FIELDS = ('n_spikes', 'number_of_reactors', 'changed_units')
SURFACE_DEFINITIONS = {
    'changed_units': (
        'changed_units[i][j]: ids of the units whose active or extra.bypassed '
        'flag at that node differs from the baseline strategy\'s '
        '(plant_states[0]); [] where the same units run, null where the point '
        'is not ok'),
    'discrete': (
        'names of the per-node fields (metrics and changed_units) that are '
        'not continuous: integer, boolean or array values. The response jumps '
        'where one of them changes: interpolate the other fields only between '
        'nodes at which every one of these is equal'),
    'plant_states': (
        'the distinct sets of switched-off units on the grid. inactive_units: '
        'units that carry no flow (active = false); bypassed_units: units '
        'that pass their feed through without design or cost '
        '(extra.bypassed); changed_units: units whose either flag differs '
        'from plant_states[0], the state of the baseline strategy; n_nodes: '
        'ok nodes in that state'),
    'tau_step': ('tau is a row of the kinetic model\'s output grid: a multiple '
                 'of tau_step [h]; the model yields no tau in between'),
    'repeatability': (
        'the noise of the simulation. A strategy was simulated more than once '
        'wherever a cap does not bind (the nodes of one target that fired the '
        'same number of spikes) and at the baseline (before and after every '
        'pass): n_groups such strategies, n_simulations in all. '
        'relative_spread[metric] is the largest (max - min) / max |value| '
        'among the simulations of one strategy (large where the value itself '
        'is near zero, as an NPV can be): differences between nodes that are '
        'not larger than this are recycle-convergence noise, not a response '
        'of the plant'),
    'passes': (
        'the simulating processes behind the grid, in order. Each simulated '
        'the baseline (baseline_first), then its nodes target_conc x '
        'max_n_spikes outward from the baseline (those of later_target_conc '
        'after the others), then the baseline again (baseline_last). A '
        'node\'s values depend at the level of the recycle tolerance on the '
        'nodes simulated before it in its process'),
}
SURFACE_NOTES = (
    'Each point is a full re-simulation of the flowsheet at that feeding '
    'strategy followed by a TEA solve; everything else is the scenario '
    'baseline. The spike threshold is target_conc - threshold_offset. '
    'max_n_spikes is a cap: once the batch cannot absorb more spikes, larger '
    'caps give the same plant (see the n_spikes metric). Failed and not-run '
    'points are null in every per-node field; messages["i,j"] holds the '
    'reason. The response jumps where an integer outcome changes: do not '
    'interpolate between nodes at which a field listed in discrete '
    '(n_spikes, number_of_reactors, changed_units) differs. Two simulations '
    'of one strategy agree only to the convergence of the recycle loops: '
    'repeatability.relative_spread is how far they were apart on this grid, '
    'metric by metric, and smaller differences between nodes mean nothing.')


def run_surface_worker(scenario, part_path, targets=None, caps=None, budget_min=90.0,
                       refine_targets=None, refine_caps=None, second_pass=False):
    """Re-simulate the whole flowsheet over a grid of feeding strategies of
    one scenario (in THIS process) and write the response surface.

    The axes are the glucose target concentration and the spike cap; the
    spike threshold follows the target at the scenario's own offset
    (threshold = target - (baseline target - baseline threshold)), as the
    registered scenarios have it. Each point is
    ``model_specification(threshold_conc, target_conc, max_n_spikes)`` then
    ``solve_TEA()``, the calls of the package's feeding sweep
    (``analyses/feeding_strategies/evaluate_feeding_strategies.py``), and it
    is kept only if the flowsheet converged and the fermentor's spike-feed
    balance closed. Points are visited outward from the baseline (the nodes
    of `targets` first, then those of `refine_targets`); when `budget_min`
    runs out the rest are left ``not_run``. The baseline is simulated first
    and again last: the three simulations of it (first, as a grid node, last)
    agree to the convergence of the recycle loops (``repeatability`` of the
    output says how closely).

    The first pass covers every target at `caps`. With `second_pass` the
    process simulates every target at the caps of `refine_caps` that the
    first pass does not have (again the baseline first and last, the nodes
    outward from it), so that caps can be added to a grid without changing
    the values of the nodes it had. If there is no such cap the part says so
    (``surface`` null).

    Besides the ``metrics`` every node carries the integer outcomes behind
    the jumps of the response (``discrete`` of the part file): the spikes
    fired, the number of fermentors and the index of its plant state, i.e.
    of the set of units that are inactive or bypassed there (the same flags,
    from the same code, as ``scenarios[id].units[uid].active`` and
    ``extra.bypassed``). Between two nodes with different ``discrete``
    values the response is not continuous. tau is always a row of the
    kinetic model's output grid (``tau_step`` apart), never in between.

    The part file is this worker's own record; ``combine_surface_passes``
    builds ``feeding_surface[scenario]`` of the output from the passes.
    """
    import warnings
    warnings.filterwarnings('ignore')
    t0 = time.time()
    from nskinetics.biorefineries import isobutanol
    from nskinetics.biorefineries.isobutanol import scenarios, system as sm

    isobutanol.load()
    bundle = scenarios.load_scenario(scenario)
    spec = bundle['spec']
    V406, tea, stream = bundle['V406'], sm.corn_EtOH_IBO_sys_tea, sm.f.stream
    system = sm.corn_EtOH_IBO_sys
    topo = build_topology(system, sm.unit_groups, Collector())
    unit_order = [r['id'] for r in topo['units']]
    grid = SURFACE_GRIDS.get(scenario, SURFACE_GRIDS['A'])
    base_target, base_cap = float(spec.target_conc), int(spec.max_n_spikes)
    offset = base_target - float(spec.threshold_conc)
    if targets is None and refine_targets is None:
        refine_targets = grid.get('refine_target_conc', ())
    if caps is None and refine_caps is None:
        refine_caps = grid.get('refine_max_n_spikes', ())
    first_targets = sorted({float(i) for i in (targets or grid['target_conc'])} | {base_target})
    targets = sorted({*first_targets, *(float(i) for i in (refine_targets or ()))})
    later_targets = [t for t in targets if t not in first_targets]
    first_caps = sorted({int(i) for i in (caps or grid['max_n_spikes'])} | {base_cap})
    all_caps = sorted({*first_caps, *(int(i) for i in (refine_caps or ()))})
    caps = [c for c in all_caps if c not in first_caps] if second_pass else first_caps
    if not caps:
        print(f'[surface {scenario}] no spike caps beyond the first pass')
        write_json(part_path, clean({'scenario': scenario, 'ok': True, 'complete': True,
                                     'surface': None}), depth=5)
        return 0
    nT, nC = len(targets), len(caps)
    metrics = {name: [[None] * nC for _ in range(nT)] for name in SURFACE_METRICS}
    discrete = {name: [[None] * nC for _ in range(nT)] for name in SURFACE_DISCRETE}
    status = [['not_run'] * nC for _ in range(nT)]
    messages, seconds = {}, [[None] * nC for _ in range(nT)]
    plant_states, state_keys = [], {}

    def plant_state():
        """Index (into plant_states) of the set of inactive and of bypassed
        units of the flowsheet as it stands, by the rules of extract_units."""
        records, _ = extract_units(system, topo, Collector())
        inactive = [ID for ID in unit_order if not records[ID]['active']]
        bypassed = [ID for ID in unit_order if records[ID]['extra'].get('bypassed')]
        key = (tuple(inactive), tuple(bypassed))
        if key not in state_keys:
            state_keys[key] = len(plant_states)
            if plant_states:
                first = plant_states[0]
                changed = [ID for ID in unit_order
                           if (ID in inactive) != (ID in first['inactive_units'])
                           or (ID in bypassed) != (ID in first['bypassed_units'])]
            else:
                changed = []
            plant_states.append({'inactive_units': inactive, 'bypassed_units': bypassed,
                                 'changed_units': changed})
        return state_keys[key]

    def evaluate(target, cap):
        """Simulate one feeding strategy; return (metrics, failure reason)."""
        try:
            bundle['model_specification'](threshold_conc=target - offset,
                                          target_conc=target, max_n_spikes=cap)
            solution = bundle['solve_TEA']()
        except Exception as e:
            return {}, f'{type(e).__name__}: {str(e)[:160]}'
        convergence = dict(sm.last_convergence)
        residual = getattr(V406, 'spike_feed_residual', None)
        reason = None
        if not convergence.get('converged'):
            reason = f'not converged (final drift {convergence.get("final_drift")})'
        elif residual is None or abs(residual) > scenarios.SPIKE_FEED_RESIDUAL_TOL:
            reason = f'spike-feed residual {residual}'
        d = V406.nsk_results_specific_tau_dict
        tau = float(d['time'])
        point = {
            'tau': tau, 'n_spikes': int(round(d['curr_n_glu_spikes'])),
            'ethanol_titer': d['[s_EtOH]'], 'isobutanol_titer': d['[s_IBO]'],
            'ethanol_yield': d['y_EtOH_glu_added'], 'isobutanol_yield': d['y_IBO_glu_added'],
            'ethanol_productivity': d['[s_EtOH]'] / tau if tau else None,
            'isobutanol_productivity': d['[s_IBO]'] / tau if tau else None,
            'ethanol_production': stream.ethanol.F_mass,
            'isobutanol_production': stream.isobutanol.F_mass,
            'DDGS_production': stream.DDGS.F_mass,
            'MPSP_ethanol': solution['MPSPs']['ethanol'],
            'MPSP_isobutanol': solution['MPSPs']['isobutanol'],
            'IRR': solution['IRR'], 'NPV': tea.NPV, 'TCI': tea.TCI,
            'installed_equipment_cost': tea.installed_equipment_cost, 'AOC': tea.AOC,
            'reactor_volume': V406.design_results.get('Reactor volume'),
        }
        point = {k: (None if v is None else float(v)) for k, v in point.items()}
        if reason is None:
            point['discrete'] = {
                'n_spikes': int(round(d['curr_n_glu_spikes'])),
                'number_of_reactors': int(round(V406.design_results['Number of reactors'])),
                'plant_state': plant_state(),
            }
        return point, reason

    def without_discrete(point):
        return None if point is None else {k: v for k, v in point.items() if k != 'discrete'}

    def part(done, baseline_first, baseline_last=None):
        iT = targets.index(base_target)
        iC = caps.index(base_cap) if base_cap in caps else None
        return {
            'scenario': scenario, 'ok': True, 'complete': done,
            'elapsed_s': round(time.time() - t0, 1),
            'surface': {
                'scenario': scenario,
                'axes': {'target_conc': targets, 'max_n_spikes': caps},
                'axis_units': {'target_conc': 'g/L', 'max_n_spikes': '-'},
                'threshold_offset': offset,
                'threshold_conc': [t - offset for t in targets],
                'spike_conc': float(sm.fbs_spec.current_specifications['spike_conc']),
                'tau_max': float(sm.fbs_spec.current_specifications['tau_max']),
                'tau_step': (float(sm.fbs_spec.current_specifications['tau_max'])
                             / (len(V406.nsk_results) - 1)),
                'indexing': 'metrics[name][i][j] and status[i][j] are at '
                            'target_conc[i], max_n_spikes[j]',
                'status': status, 'messages': messages,
                'metrics': metrics,
                'discrete': discrete,
                'plant_states': plant_states,
                'units': {name: units for name, (units, _) in SURFACE_METRICS.items()},
                'definitions': {
                    **{name: text for name, (_, text) in SURFACE_METRICS.items()},
                    **{f'discrete.{name}': text for name, text in SURFACE_DISCRETE.items()},
                    'plant_states': (
                        'inactive_units: units that carry no flow (active = false); '
                        'bypassed_units: units that pass their feed through without '
                        'design or cost (extra.bypassed); changed_units: units whose '
                        'either flag differs from plant_states[0], the state of the '
                        'baseline strategy'),
                    'tau_step': ('tau is a row of the kinetic model\'s output grid: a '
                                 'multiple of tau_step [h]'),
                },
                'baseline_point': {'target_conc': base_target, 'max_n_spikes': base_cap,
                                   'threshold_conc': float(spec.threshold_conc),
                                   'index': [iT, iC],
                                   'metrics': without_discrete(baseline_first),
                                   'discrete': baseline_first.get('discrete'),
                                   'metrics_resimulated_last': without_discrete(baseline_last)},
                'counts': {s: sum(row.count(s) for row in status)
                           for s in ('ok', 'failed', 'not_run')},
                'simulation_seconds': round(sum(s for row in seconds for s in row if s), 1),
                'notes': (
                    'Each point is a full re-simulation of the flowsheet at that '
                    'feeding strategy followed by a TEA solve; everything else is '
                    'the scenario baseline. The spike threshold is target_conc - '
                    'threshold_offset. max_n_spikes is a cap: once the batch cannot '
                    'absorb more spikes, larger caps give the same plant (see the '
                    'n_spikes metric). Failed and not-run points are null in every '
                    'metric; messages["i,j"] holds the reason. The response jumps '
                    'where an integer outcome changes: do not interpolate between '
                    'nodes whose discrete values (n_spikes, number_of_reactors, '
                    'plant_state) differ.'),
                'pass': 2 if second_pass else 1,
                'later_target_conc': [] if second_pass else later_targets,
            },
        }

    baseline_first, reason = evaluate(base_target, base_cap)
    if reason:
        print(f'[surface {scenario}] baseline failed: {reason}')
        write_json(part_path, clean({'scenario': scenario, 'ok': False,
                                     'issues': [f'baseline failed: {reason}']}), depth=5)
        return 3
    def outward(some_targets):
        """Nodes of `some_targets` x caps, nearest to the baseline first
        (distances in index units of that grid), as indices of the full grid."""
        nearest = min(range(len(some_targets)), key=lambda i: abs(some_targets[i] - base_target))
        n, j0 = len(some_targets), caps.index(base_cap)
        nodes = sorted(((i, j) for i in range(n) for j in range(nC)),
                       key=lambda ij: ((ij[0] - nearest) / n) ** 2 + ((ij[1] - j0) / nC) ** 2)
        return [(targets.index(some_targets[i]), j) for i, j in nodes]

    if second_pass:  # every target at the added caps, nearest to the baseline first
        i0, j0 = targets.index(base_target), all_caps.index(base_cap)
        order = sorted(((i, j) for i in range(nT) for j in range(nC)),
                       key=lambda ij: ((ij[0] - i0) / nT) ** 2
                       + ((all_caps.index(caps[ij[1]]) - j0) / len(all_caps)) ** 2)
    else:
        order = outward(first_targets) + (outward(later_targets) if later_targets else [])
    for n, (i, j) in enumerate(order):
        if (time.time() - t0) / 60.0 > budget_min:
            print(f'[surface {scenario}] budget of {budget_min} min used after {n} points')
            break
        t1 = time.time()
        point, reason = evaluate(targets[i], caps[j])
        seconds[i][j] = round(time.time() - t1, 2)
        if reason is None:
            status[i][j] = 'ok'
            for name in SURFACE_METRICS:
                metrics[name][i][j] = point[name]
            for name in SURFACE_DISCRETE:
                discrete[name][i][j] = point['discrete'][name]
        else:
            status[i][j] = 'failed'
            messages[f'{i},{j}'] = reason
        print(f'[surface {scenario}] {n + 1}/{len(order)} target {targets[i]:g} cap '
              f'{caps[j]} -> {status[i][j]} {reason or ""} '
              f'MPSP {point.get("MPSP_ethanol")} / {point.get("MPSP_isobutanol")} '
              f'({seconds[i][j]} s)', flush=True)
        if (n + 1) % 10 == 0:
            write_json(part_path, clean(part(False, baseline_first)), depth=5)
    baseline_last, reason = evaluate(base_target, base_cap)
    if reason:
        baseline_last = None
    result = part(True, baseline_first, baseline_last)
    write_json(part_path, clean(result), depth=5)
    print(f'[surface {scenario}] done: {result["surface"]["counts"]}, '
          f'{result["elapsed_s"]} s; baseline first {baseline_first.get("MPSP_ethanol")} '
          f'last {(baseline_last or {}).get("MPSP_ethanol")}')
    return 0

#%% Parent: one worker subprocess per scenario, then merge

#: Two of the notes state facts of the export itself and are filled in from
#: the scenario records by ``make_notes``: how far the MPSPs are from the
#: documented pins, and which units are inactive.
PIN_NOTE = (
    'The numbers come from the PyPI builds of BioSTEAM, ThermoSTEAM, '
    'Bioindustrial-Park and hensmith listed under versions. The MPSP pins of '
    'the documentation were computed with git clones of those packages; '
    '{deviation}')
INACTIVE_NOTE = (
    'Units that carry no flow in a scenario are zero-cost placeholders, '
    'flagged scenarios[id].units[uid].active = false. Which units these are '
    'differs from scenario to scenario (the purification and storage of a '
    'product that is not made, the spike-feed evaporation of a batch that '
    'takes no spike, a separation train that receives no broth, a pump with '
    'nothing to move), so read the flag of the scenario shown. {inactive}')
#: A stated bound of the pin deviations is the first of these, in percent,
#: that is not below the largest deviation of the export.
PIN_DEVIATION_BOUNDS = (0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0)

NOTES = (
    'Every number is read from a converged BioSTEAM simulation of '
    'nskinetics.biorefineries.isobutanol (default build: both separation '
    'trains, all broth routed to the ethanol + isobutanol train).',
    PIN_NOTE,
    'MPSP is the purity-adjusted minimum product selling price ($/kg of the '
    'main chemical) at a 15 % IRR with the other product at its market '
    'price; MESP is the ethanol MPSP in $/GGE. IRR and NPV are at market '
    'prices (ethanol 0.835 $/kg, isobutanol 1.500 $/kg, 2023 dollars).',
    'Capital is costed per unit from bare-module factors (no Lang factor) at '
    'CEPCI 797.9; steam, cooling water, chilled water and electricity are '
    'made on site by the boiler-turbogenerator, cooling tower and chiller, '
    'so they appear as natural gas, makeup water and capital, not as '
    'purchased utilities.',
    'Titers and productivities are per litre of water; yields are g per g '
    'of glucose added.',
    INACTIVE_NOTE,
    'Some model units do not conserve mass by construction (combustion '
    'oxygen that is not drawn from an inlet, the kinetic model\'s carbon '
    'closure, the fire-water tank); each scenario lists them under '
    'mass_balance.unit_residuals.',
    'BioSTEAM books the heat-utility duty of the fermentors (V406) and of '
    'the air compressor (K330) twice, because both are simulated inside the '
    'fermentation specification and summarized again by the system; the '
    'chilled-water package, cooling tower and boiler are sized on those '
    'totals. The duties are exported as booked (they are what the TEA '
    'uses) and the units carry extra.heat_utilities_counted_twice; '
    'V406\'s own duty is design["Reactor duty"].',
    'The process water center balances the plant\'s water users: its outlet '
    'headers and the water feeds it supplies (streams with supplied_by) '
    'both cross the plant boundary, so recycled water is counted once in '
    'and once out.',
    'tea.sensitivity: one parameter at a time, the TEA re-solved on the '
    'converged flowsheet (nothing is re-simulated, so the plant does not '
    're-optimize or resize); each record says how its parameter is applied. '
    'An MPSP can be negative there when the co-products at market price pay '
    'for the whole plant, and the IRR is null where the cash flow has no '
    'internal rate of return. Electricity nets to zero in every scenario '
    '(the turbogenerator makes what the plant uses), so its price has no '
    'effect and is not swept.',
    'feeding_surface: every grid point is a full re-simulation of the '
    'flowsheet with another glucose target and spike cap (the spike '
    'threshold follows the target), not an interpolation. The plant response '
    'jumps where an integer outcome changes (spikes fired, number of '
    'fermentors, a unit switching on or off); each node carries those '
    '(n_spikes, number_of_reactors and changed_units, the fields listed '
    'under discrete), so do not interpolate between nodes at which one of '
    'them differs.',
    'fermentation.t and series are a downsampled view of the simulation '
    'output (see fermentation.definitions); data/fermentation_reference.json, '
    'a test fixture, has every row of that output for the scenarios under its '
    'scenarios and a sample of the rows for those under its sparse_scenarios.',
    'The McCabe-Thiele data of the columns (extra.mccabe_thiele, '
    'extra.stages) are BioSTEAM\'s own shortcut design: binary on the two key '
    'components, constant molar overflow, one liquid phase. The isobutanol '
    'columns D203 and D204 run at a reflux ratio of 0.012 and D201, when it '
    'strips isobutanol, ends with a step beyond its distillate composition; '
    'those constructions are flagged extra.mccabe_thiele_valid = false with '
    'the reason.',
)

def make_notes(scenarios, units):
    """Return ``meta.notes``: ``NOTES`` with the two notes that describe the
    export filled in from it.

    Parameters
    ----------
    scenarios : dict
        The scenario records, as under ``scenarios`` of the output.
    units : list of dict
        The static unit records (for the order of the ids).
    """
    deviations = [abs(d) for record in scenarios.values()
                  for d in record['validation']['pin_deviation'].values()
                  if d is not None]
    if deviations:
        worst = 100.0 * max(deviations)
        bound = next((b for b in PIN_DEVIATION_BOUNDS if b >= worst), None)
        deviation = (
            (f'every MPSP of this export is within {bound:g} % of its pin'
             if bound is not None else
             f'the MPSPs of this export are up to {worst:.2g} % from their pins')
            + ' (validation.pin_deviation of each scenario).')
    else:
        deviation = 'this export has no scenario with a documented pin.'
    IDs = [u['id'] for u in units]
    off = {scenario: {ID for ID in IDs if not record['units'][ID]['active']}
           for scenario, record in scenarios.items()}
    always = [ID for ID in IDs if all(ID in s for s in off.values())]
    some = [ID for ID in IDs if ID not in always and any(ID in s for s in off.values())]
    count = lambda IDs: f'{len(IDs)} unit{"" if len(IDs) == 1 else "s"}'
    listed = lambda IDs: f' ({", ".join(IDs)})' if IDs else ''
    if len(scenarios) > 1:
        inactive = (f'In this export {count(always)} {"is" if len(always) == 1 else "are"} '
                    f'inactive in every scenario{listed(always)} and {count(some)} in '
                    f'some of them only{listed(some)}.')
    else:
        inactive = (f'In this export {count(always)} {"is" if len(always) == 1 else "are"} '
                    f'inactive{listed(always)}.')
    fill = {PIN_NOTE: {'deviation': deviation}, INACTIVE_NOTE: {'inactive': inactive}}
    return [note.format(**fill[note]) if note in fill else note for note in NOTES]


def refresh_notes(path):
    """Rewrite ``meta.notes`` of an exported file from the data in it (what
    ``merge`` would write), leaving everything else as it is."""
    with open(path, encoding='utf-8') as f:
        data = json.load(f)
    data['meta']['notes'] = make_notes(data['scenarios'], data['units'])
    return write_json(path, data, depth=4)


UNIT_CONVENTIONS = (
    'Streams: kg/h, kmol/h, m3/h, K, Pa, kJ/h, $/kg, $/h. Units: $ (costs), '
    '$/h (utility_cost), kW (power, + consumed), kJ/h (duties, + heating); '
    'design values keep the BioSTEAM units given next to them; extra is SI '
    '(m, m2, m3, kW, kJ/h, K, Pa, kg/h). TEA: $ and $/y.')


def run_part(tag, arguments, part, log, reuse):
    """Run one worker subprocess of this script to completion (they are run
    strictly one after another) unless its part file can be reused.
    Returns the worker's exit code (0 when reused)."""
    if reuse and os.path.exists(part):
        print(f'[{tag}] reusing {part}')
        return 0
    if os.path.exists(part):
        os.remove(part)
    command = [sys.executable, os.path.abspath(__file__), *arguments, '--part', part]
    t0 = time.time()
    print(f'[{tag}] running ... (log: {log})', flush=True)
    with open(log, 'w', encoding='utf-8') as f:
        code = subprocess.run(command, stdout=f, stderr=subprocess.STDOUT).returncode
    print(f'[{tag}] exit code {code} after {time.time() - t0:.0f} s', flush=True)
    return code


def run_scenarios(scenario_ids, parts_dir, n_sims, pin_tolerance, reuse, sensitivity=True):
    """Run one worker subprocess per scenario, strictly one after another."""
    results = {}
    for scenario in scenario_ids:
        part = os.path.join(parts_dir, f'{scenario}.json')
        log = os.path.join(parts_dir, f'{scenario}.log')
        arguments = ['--worker', scenario, '--n-sims', str(n_sims),
                     '--pin-tolerance', str(pin_tolerance)]
        if not sensitivity:
            arguments.append('--no-sensitivity')
        results[scenario] = (run_part(scenario, arguments, part, log, reuse), part, log)
    return results


def _tail(path, n=12):
    try:
        with open(path, encoding='utf-8', errors='replace') as f:
            return [line.rstrip() for line in f.readlines()[-n:]]
    except OSError:
        return []


def apply_static_tables(part):
    """Refresh the names, labels and descriptions of a part file from the
    tables of this module, so that wording can be edited and re-merged
    (``--reuse-parts``) without simulating again. Ids, kinds and numbers are
    never touched."""
    for area in part['areas']:
        if area.get('group') in AREA_INFO:
            _, area['name'], area['code'], area['description'] = AREA_INFO[area['group']]
    for unit in part['units']:
        if unit['id'] in UNIT_INFO:
            unit['name'] = UNIT_INFO[unit['id']][0]
    for stream in part['streams']:
        stream['name'] = STREAM_NAMES.get(stream['id'])
    for chem in part['chemicals']:
        if chem['id'] in CHEMICAL_INFO:
            chem['name'], chem['group'] = CHEMICAL_INFO[chem['id']]
    record = part['record']
    if record['id'] in SCENARIO_INFO:
        record['label'], record['description'] = SCENARIO_INFO[record['id']]
    for item in record['tea']['cost_breakdown']:
        if item.get('stream') in STREAM_NAMES:
            item['item'] = STREAM_NAMES[item['stream']]
    return part


#: BioSTEAM orders the facilities that do not depend on one another by
#: iterating a set of objects, so their order (and the order of everything
#: listed unit by unit) differs from one process to the next. This is the
#: order of the first export; ``canonical_order`` pins it so that re-exports
#: do not shuffle the ``units`` and ``streams`` arrays.
FACILITY_ORDER = ('HXN1001', 'CWP901', 'FWT901', 'CT901', 'ADP901', 'CIP901',
                  'BT801', 'PWC901')


def canonical_order(part):
    """Put the facilities of a part in ``FACILITY_ORDER`` (in the slots they
    occupy), list the streams in the order the units meet them (inlets, then
    outlets) and make the area lists and the scenario records follow."""
    units = part['units']
    rank = {ID: i for i, ID in enumerate(FACILITY_ORDER)}
    slots = [i for i, u in enumerate(units) if u['id'] in rank]
    for i, u in zip(slots, sorted((units[i] for i in slots), key=lambda u: rank[u['id']])):
        units[i] = u
    order, seen = [], set()
    for u in units:
        for ID in [*u['ins'], *u['outs']]:
            if ID is not None and ID not in seen:
                seen.add(ID)
                order.append(ID)
    order += [s['id'] for s in part['streams'] if s['id'] not in seen]
    by_id = {s['id']: s for s in part['streams']}
    part['streams'] = [by_id[ID] for ID in order]
    position = {u['id']: i for i, u in enumerate(units)}
    for area in part['areas']:
        area['units'].sort(key=lambda ID: position.get(ID, len(position)))
    record = part['record']
    for key, IDs in (('units', [u['id'] for u in units]), ('streams', order)):
        old = record[key]
        record[key] = {**{ID: old[ID] for ID in IDs if ID in old},
                       **{ID: value for ID, value in old.items() if ID not in IDs}}
    return part


#: The plant-data file carries at most this many rows of each trajectory.
FERMENTATION_MAX_POINTS = 400
#: Rows are added until linear interpolation between the kept rows is within
#: this fraction of each series' range of every row of the full output.
FERMENTATION_TOLERANCE = 5e-4


def downsample_fermentation(fermentation, max_points=FERMENTATION_MAX_POINTS,
                            tolerance=FERMENTATION_TOLERANCE, reference_is_full=True):
    """Thin the trajectory of a scenario record in place.

    Kept: the first two and the last rows, the row of every event (glucose spike,
    end of aeration, tau) with the rows on both sides of it, both rows of
    every step of the aeration flag, and then, repeatedly, the row with the
    largest interpolation error of every stretch between kept rows, until
    linear interpolation reproduces every series to `tolerance` (a fraction
    of its range) or `max_points` rows are kept. Kept rows are unchanged
    rows of the simulation output, so events stay exactly where they are.
    `reference_is_full`: whether the reference file keeps every row of this
    scenario's output or a sample (for the text of ``definitions``).
    """
    import numpy as np
    t = np.asarray(fermentation['t'], dtype=float)
    n = len(t)
    keys = list(fermentation['series'])
    Y = np.array([fermentation['series'][k] for k in keys], dtype=float)
    Y = Y / np.maximum(np.ptp(Y, axis=1), 1e-9)[:, None]
    events = fermentation['events']
    if not max_points or max_points >= n:   # the full output
        keep = set(range(n))
    else:
        keep = {0, 1, n - 1}   # (t[1] - t[0] stays the step of the output)
    for time_ in [*events['spikes'], events['aeration_end'], events['tau']]:
        i = int(np.argmin(np.abs(t - time_)))
        keep |= {max(i - 1, 0), i, min(i + 1, n - 1)}
    if 'aerobic' in fermentation['series']:
        for i in np.nonzero(np.diff(np.asarray(fermentation['series']['aerobic'])))[0]:
            keep |= {int(i), int(i) + 1}
    error = 0.0
    while True:
        selected = np.array(sorted(keep))
        approx = np.array([np.interp(t, t[selected], y[selected]) for y in Y])
        errors = np.abs(approx - Y).max(axis=0)
        error = float(errors.max())
        if error <= tolerance or len(keep) >= max_points:
            break
        worst = []   # the worst row of every stretch that is off by more than the tolerance
        for a, b in zip(selected[:-1], selected[1:]):
            if b - a > 1:
                k = a + 1 + int(np.argmax(errors[a + 1:b]))
                if errors[k] > tolerance:
                    worst.append((float(errors[k]), int(k)))
        worst.sort(reverse=True)
        keep |= {k for _, k in worst[:max_points - len(keep)]}
    selected = sorted(keep)
    fermentation['t'] = [fermentation['t'][i] for i in selected]
    for k in keys:
        fermentation['series'][k] = [fermentation['series'][k][i] for i in selected]
    fermentation['n_full'] = n
    fermentation['downsampling'] = {
        'n_points': len(selected), 'n_full': n, 'max_points': max_points,
        'tolerance': tolerance, 'max_error': error,
        'rows': selected,
        'method': 'event rows and their neighbours, then greedy refinement on the '
                  'largest linear-interpolation error (fraction of each series\' '
                  'range)',
    }
    if len(selected) == n:
        fermentation['downsampling']['method'] = 'none: every row of the output'
        return fermentation
    fermentation['definitions'] = (
        fermentation.get('definitions', '') + ' t and series are a downsampled view '
        f'of the simulation output: {len(selected)} of its {n} equally spaced rows '
        '(downsampling.rows are their indices), chosen so that straight lines '
        'between them reproduce every series to within '
        f'{tolerance:.2%} of its range, with the rows on both sides of every '
        'spike, of the end of aeration and of tau kept. '
        + ('The full output is in data/fermentation_reference.json.'
           if reference_is_full else
           'A sample of the rows of the full output, with the rows at which those '
           'lines are furthest from it, is in data/fermentation_reference.json '
           '(sparse_scenarios).')).strip()
    return fermentation


#: The scenarios whose whole kinetic output is kept in the reference file;
#: the others get a sample of its rows (``sparse_reference``).
REFERENCE_FULL_SCENARIOS = ('A', 'B', 'opt_PI_TRY_informed')
#: Every this many rows of the output is in the sample.
REFERENCE_SPARSE_STEP = 40


def whole_numbers_as_int(rows):
    """Rows with 7 for 7.0 (the same JSON number, two bytes shorter)."""
    return [[int(v) if isinstance(v, float) and v.is_integer() else v for v in row]
            for row in rows]


def sparse_reference(reference, fermentation, step=REFERENCE_SPARSE_STEP):
    """A sample of the rows of one scenario's kinetic output, for the
    reference file.

    reference : the worker's ``{columns, rows, tau_index,
        tau_index_stop_aeration}`` with every row of the output.
    fermentation : the scenario's ``fermentation`` record after
        ``downsample_fermentation``.

    Kept: every `step`-th row and the last, the rows of tau and of the end
    of aeration, both rows of every step of the spike count and of the
    aeration flag, and for each series of the downsampled view (matched to
    its column by ``seriesMeta[series].var``) the row at which straight
    lines between the view's rows are furthest from the output, so that a
    test of the view against the sample meets its worst rows. The range of
    every column over the whole output goes with them (``column_range``).
    """
    import numpy as np
    columns, rows = reference['columns'], reference['rows']
    table = np.asarray(rows, dtype=float)
    n = len(rows)
    column = lambda name: table[:, columns.index(name)]
    keep = {*range(0, n, step), n - 1,
            int(reference['tau_index']), int(reference['tau_index_stop_aeration'])}
    for name in ('n_glu_spikes', 'is_aerobic'):
        if name in columns:
            for i in np.nonzero(np.diff(column(name)))[0]:
                keep |= {int(i), int(i) + 1}
    # (interpolated over the row number: the output is equally spaced in time,
    # and row numbers, unlike the rounded times, are exact)
    view_rows = fermentation['downsampling']['rows']
    check_rows = {}
    for key, values in fermentation['series'].items():
        var = fermentation.get('seriesMeta', {}).get(key, {}).get('var')
        if var in columns:
            error = np.abs(np.interp(np.arange(n), view_rows, np.asarray(values, dtype=float))
                           - column(var))
            check_rows[key] = int(np.argmax(error))
    keep |= set(check_rows.values())
    selected = sorted(keep)
    return {
        'columns': columns,
        'n_rows': n,
        'row_indices': selected,
        'rows': [rows[i] for i in selected],
        'column_range': {name: [float(table[:, j].min()), float(table[:, j].max())]
                         for j, name in enumerate(columns)},
        'downsampling_check_rows': check_rows,
        'tau_index': reference['tau_index'],
        'tau_index_stop_aeration': reference['tau_index_stop_aeration'],
    }


def build_reference(generated, versions, scenarios, reference_rows,
                    reference_full=REFERENCE_FULL_SCENARIOS):
    """The reference file from the scenario records (after downsampling) and
    the workers' whole kinetic outputs: every row for the scenarios of
    `reference_full` ('all' for every scenario), a sample for the others."""
    is_full = lambda scenario: reference_full == 'all' or scenario in reference_full
    return {
        'generated': generated, 'versions': versions,
        'description': (
            'RoadRunner trajectories of V406 as simulated inside the flowsheet, '
            'per scenario. scenarios: every row of the output, with its inputs '
            '(scenarios[id].kinetics and .feeding of plant_data.json, repeated '
            'here). sparse_scenarios: a sample of the rows of the other '
            'scenarios (rows[k] is output row row_indices[k] of n_rows): every '
            'sparse_row_step-th row and the last, the rows of tau and of the '
            'end of aeration, both rows of every step of the spike count and '
            'of the aeration flag, and downsampling_check_rows, the row at '
            'which straight lines between the rows of fermentation.t / .series '
            'of plant_data.json are furthest from each series; column_range is '
            '[min, max] of each column over the whole output; their inputs are '
            'in plant_data.json.'),
        'sparse_row_step': REFERENCE_SPARSE_STEP,
        'scenarios': {
            scenario: {'kinetics': record['kinetics'],
                       'feeding': record['feeding'],
                       'events': record['fermentation']['events'],
                       'results': record['fermentation']['results'],
                       **{**reference_rows[scenario],
                          'rows': whole_numbers_as_int(reference_rows[scenario]['rows'])}}
            for scenario, record in scenarios.items() if is_full(scenario)},
        'sparse_scenarios': {
            scenario: {'events': record['fermentation']['events'],
                       'results': record['fermentation']['results'],
                       **(lambda sample: {**sample, 'rows': whole_numbers_as_int(sample['rows'])})(
                           sparse_reference(reference_rows[scenario], record['fermentation']))}
            for scenario, record in scenarios.items() if not is_full(scenario)},
    }


def combine_surface_passes(passes, unit_position=None, warnings=None):
    """``feeding_surface[scenario]`` of the output from the ``surface``
    records of the worker passes of one scenario (first pass first).

    The axes are the union of those of the passes; each node is taken from
    the pass that simulated it (the earlier one if two did). The worker's
    integer grids become ``metrics.number_of_reactors`` and the per-node
    ``changed_units`` (the ids of the node's plant state that differ from
    the baseline's), the plant states of the passes are merged, and
    ``discrete`` names the per-node fields that are not continuous.
    """
    warnings = [] if warnings is None else warnings
    unit_position = unit_position or {}
    first = passes[0]
    scenario = first['scenario']
    by_position = lambda IDs: sorted(IDs, key=lambda ID: unit_position.get(ID, len(unit_position)))
    targets = sorted({t for p in passes for t in p['axes']['target_conc']})
    caps = sorted({c for p in passes for c in p['axes']['max_n_spikes']})
    nT, nC = len(targets), len(caps)
    grid = lambda fill: [[fill] * nC for _ in range(nT)]
    metrics = {name: grid(None) for name in first['metrics']}
    reactors, changed_units, status, messages = grid(None), grid(None), grid('not_run'), {}
    taken = grid(False)
    states, state_index = [], {}
    for p in passes:
        local = []
        for n, state in enumerate(p['plant_states']):
            key = (tuple(by_position(state['inactive_units'])),
                   tuple(by_position(state['bypassed_units'])))
            if key not in state_index:
                if n == 0 and states:
                    warnings.append(f'feeding_surface {scenario}: the baseline of pass '
                                    f'{p.get("pass")} switches other units off than that '
                                    'of the first pass')
                state_index[key] = len(states)
                base = states[0] if states else {'inactive_units': key[0],
                                                 'bypassed_units': key[1]}
                states.append({
                    'inactive_units': list(key[0]), 'bypassed_units': list(key[1]),
                    'changed_units': by_position(
                        (set(key[0]) ^ set(base['inactive_units']))
                        | (set(key[1]) ^ set(base['bypassed_units']))),
                    'n_nodes': 0})
            local.append(state_index[key])
        for a, target in enumerate(p['axes']['target_conc']):
            for b, cap in enumerate(p['axes']['max_n_spikes']):
                i, j = targets.index(target), caps.index(cap)
                if taken[i][j]:
                    continue
                taken[i][j] = True
                status[i][j] = p['status'][a][b]
                if f'{a},{b}' in p['messages']:
                    messages[f'{i},{j}'] = p['messages'][f'{a},{b}']
                if status[i][j] != 'ok':
                    continue
                for name in metrics:
                    metrics[name][i][j] = p['metrics'][name][a][b]
                reactors[i][j] = p['discrete']['number_of_reactors'][a][b]
                state = states[local[p['discrete']['plant_state'][a][b]]]
                state['n_nodes'] += 1
                changed_units[i][j] = list(state['changed_units'])
    if len({tuple(state['changed_units']) for state in states}) < len(states):
        warnings.append(f'feeding_surface {scenario}: two plant states differ from the '
                        'baseline in the same units (by another flag)')
    metrics = {**{k: v for k, v in metrics.items() if k != 'reactor_volume'},
               'number_of_reactors': reactors,
               **({'reactor_volume': metrics['reactor_volume']}
                  if 'reactor_volume' in metrics else {})}
    names = {**SURFACE_METRICS, 'number_of_reactors': SURFACE_NUMBER_OF_REACTORS}
    offset = first['threshold_offset']
    baseline = first['baseline_point']
    # One strategy simulated more than once: the nodes of a target that fired
    # the same number of spikes under different caps, and the baseline before
    # and after every pass. Their spread is the noise of the simulation.
    groups = {}
    for i in range(nT):
        for j in range(nC):
            if status[i][j] == 'ok':
                groups.setdefault((targets[i], metrics['n_spikes'][i][j]), []).append(
                    {name: metrics[name][i][j] for name in metrics})
    for p in passes:
        point = p['baseline_point']
        for again in (point['metrics'], point['metrics_resimulated_last']):
            if again:
                groups.setdefault((point['target_conc'], again['n_spikes']), []).append(again)
    groups = [group for group in groups.values() if len(group) > 1]
    spread = {}
    for name in metrics:
        if name in SURFACE_DISCRETE_FIELDS:
            continue
        worst = 0.0
        for group in groups:
            values = [point[name] for point in group if point.get(name) is not None]
            if len(values) > 1 and max(values) != min(values):
                worst = max(worst, (max(values) - min(values))
                            / max(abs(max(values)), abs(min(values))))
        spread[name] = worst
    count = lambda rows: {s: sum(row.count(s) for row in rows)
                          for s in ('ok', 'failed', 'not_run')}
    return {
        'scenario': scenario,
        'axes': {'target_conc': targets, 'max_n_spikes': caps},
        'axis_units': first['axis_units'],
        'threshold_offset': offset,
        'threshold_conc': [t - offset for t in targets],
        'spike_conc': first['spike_conc'],
        'tau_max': first['tau_max'],
        'tau_step': first['tau_step'],
        'indexing': 'metrics[name][i][j], changed_units[i][j] and status[i][j] are at '
                    'target_conc[i], max_n_spikes[j]',
        'status': status, 'messages': messages,
        'metrics': metrics,
        'changed_units': changed_units,
        'discrete': [name for name in SURFACE_DISCRETE_FIELDS
                     if name in metrics or name == 'changed_units'],
        'plant_states': states,
        'units': {name: names[name][0] for name in metrics},
        'definitions': {**{name: names[name][1] for name in metrics},
                        **SURFACE_DEFINITIONS},
        'baseline_point': {
            'target_conc': baseline['target_conc'],
            'max_n_spikes': baseline['max_n_spikes'],
            'threshold_conc': baseline['threshold_conc'],
            'index': [targets.index(baseline['target_conc']),
                      caps.index(baseline['max_n_spikes'])],
            'metrics': {**{k: v for k, v in baseline['metrics'].items()
                           if k != 'reactor_volume'},
                        'number_of_reactors': baseline['discrete']['number_of_reactors'],
                        **({'reactor_volume': baseline['metrics']['reactor_volume']}
                           if 'reactor_volume' in baseline['metrics'] else {})},
            'changed_units': [],
            'metrics_resimulated_last': baseline['metrics_resimulated_last']},
        'counts': count(status),
        'repeatability': {
            'n_groups': len(groups),
            'n_simulations': sum(len(group) for group in groups),
            'relative_spread': clean(spread)},
        'simulation_seconds': round(sum(p['simulation_seconds'] for p in passes), 1),
        'passes': [{
            'pass': p.get('pass', n + 1),
            'target_conc': p['axes']['target_conc'],
            'later_target_conc': p.get('later_target_conc', []),
            'max_n_spikes': p['axes']['max_n_spikes'],
            'n_nodes': len(p['axes']['target_conc']) * len(p['axes']['max_n_spikes']),
            'counts': p['counts'],
            'simulation_seconds': p['simulation_seconds'],
            'baseline_first': p['baseline_point']['metrics'],
            'baseline_last': p['baseline_point']['metrics_resimulated_last'],
        } for n, p in enumerate(passes)],
        'notes': SURFACE_NOTES,
    }


def load_part(path):
    """Return the JSON of an optional part file, or None."""
    if not path or not os.path.exists(path):
        return None
    with open(path, encoding='utf-8') as f:
        return json.load(f)


def merge(results, scenario_order, default_scenario=DEFAULT_SCENARIO,
          thermo_part=None, surface_parts=None,
          fermentation_max_points=FERMENTATION_MAX_POINTS,
          reference_full=REFERENCE_FULL_SCENARIOS):
    """Merge the part files into the plant-data and reference documents.

    Parameters
    ----------
    results : dict
        {scenario: (exit code, part path, log path)}.
    scenario_order : list of str
        Order of the scenarios in the output.
    default_scenario : str, optional
        ``defaultScenario`` and the source of the static topology.
    thermo_part : str, optional
        Part file of ``run_thermo_worker``.
    surface_parts : dict, optional
        {scenario: [part paths]} of the passes of ``run_surface_worker``,
        first pass first.
    fermentation_max_points : int, optional
        Most rows of each fermentation trajectory (0: all of them).
    reference_full : tuple of str or 'all', optional
        Scenarios whose whole kinetic output goes to the reference file; the
        others get a sample of its rows (``build_reference``).

    Returns
    -------
    data, reference, excluded
    """
    parts, excluded, warnings = {}, [], []
    for scenario in scenario_order:
        code, path, log = results[scenario]
        if not os.path.exists(path):
            excluded.append({'scenario': scenario,
                             'reasons': [f'worker exited with code {code} and wrote no part']
                                        + _tail(log, 4)})
            continue
        with open(path, encoding='utf-8') as f:
            part = apply_static_tables(json.load(f))
        if not part['ok']:
            excluded.append({'scenario': scenario, 'reasons': part['issues']})
            continue
        parts[scenario] = canonical_order(part)
        warnings += [f'{scenario}: {w}' for w in part['warnings']]
    if not parts:
        return None, None, excluded
    base_id = default_scenario if default_scenario in parts else next(iter(parts))
    base = parts[base_id]
    topology = lambda p: json.dumps([p['areas'], p['units'], p['streams']], sort_keys=True)
    for scenario in list(parts):
        if topology(parts[scenario]) != topology(base):
            excluded.append({'scenario': scenario,
                             'reasons': [f'static topology differs from scenario {base_id}']})
            del parts[scenario]
    chemicals, seen = [], set()
    for part in parts.values():
        for chem in part['chemicals']:
            if chem['id'] not in seen:
                seen.add(chem['id'])
                chemicals.append(chem)
    meta = {
        'generated': datetime.date.today().isoformat(),
        'schema_version': SCHEMA_VERSION,
        'versions': base['meta']['versions'],
        'python': base['meta']['python'],
        'operating_hours': base['meta']['operating_hours'],
        'cepci': base['meta']['cepci'], 'price_year': base['meta']['price_year'],
        'notes': [],   # make_notes, once the records are final
        'unit_conventions': UNIT_CONVENTIONS,
        'scenario_order': list(parts),
        'utility_agents': base['meta']['utility_agents'],
        'excluded': excluded,
        'warnings': warnings,
    }
    thermo = load_part(thermo_part)
    if thermo_part and (thermo is None or not thermo.get('ok')):
        warnings.append('thermo: the phase-equilibrium worker failed; thermo is null')
        thermo = None
    surfaces = {}
    position = {u['id']: i for i, u in enumerate(base['units'])}
    for scenario, paths in (surface_parts or {}).items():
        passes = []
        for n, path in enumerate(paths):
            surface = load_part(path)
            if surface is None or not surface.get('ok'):
                warnings.append(f'feeding_surface {scenario}: the worker of pass {n + 1} '
                                'failed' + (f' ({surface["issues"]})' if surface else ''))
                if n == 0:
                    break
                continue
            if not surface.get('complete'):
                warnings.append(f'feeding_surface {scenario}: the worker of pass {n + 1} '
                                'stopped early; the points it did not reach are not_run')
            if surface['surface'] is not None:
                passes.append(surface['surface'])
        if not passes:
            continue
        surfaces[scenario] = combine_surface_passes(passes, position, warnings)
        counts = surfaces[scenario]['counts']
        if counts['failed'] or counts['not_run']:
            warnings.append(f'feeding_surface {scenario}: {counts["failed"]} failed and '
                            f'{counts["not_run"]} not-run grid points (null)')
    reference_rows = {scenario: part['reference'] for scenario, part in parts.items()}
    for scenario, part in parts.items():
        downsample_fermentation(
            part['record']['fermentation'], max_points=fermentation_max_points,
            reference_is_full=reference_full == 'all' or scenario in reference_full)
    data = {
        'meta': meta,
        'defaultScenario': base_id,
        'chemicals': chemicals,
        'areas': base['areas'], 'units': base['units'], 'streams': base['streams'],
        'scenarios': {scenario: part['record'] for scenario, part in parts.items()},
        'thermo': thermo['thermo'] if thermo else None,
        'feeding_surface': surfaces or None,
    }
    meta['notes'] = make_notes(data['scenarios'], data['units'])
    reference = build_reference(meta['generated'], meta['versions'], data['scenarios'],
                                reference_rows, reference_full)
    return data, reference, excluded


def main(argv=None):
    parser = argparse.ArgumentParser(
        description='Export the isobutanol biorefinery to plant_data.json '
                    '(one simulating subprocess per scenario, run one at a time).')
    parser.add_argument('--scenarios', nargs='+', default=None,
                        help='scenario ids (default: every registered scenario)')
    parser.add_argument('--out', default=DEFAULT_OUT, help='output JSON path')
    parser.add_argument('--reference-out', default=DEFAULT_REFERENCE_OUT,
                        help='fermentation reference JSON path ("" to skip)')
    parser.add_argument('--reference-full', nargs='*', default=None, metavar='SCENARIO',
                        help='scenarios whose whole kinetic output is kept in the '
                             'reference file; the others get a sample of its rows '
                             f'(default: {" ".join(REFERENCE_FULL_SCENARIOS)}; "all" '
                             'for every scenario)')
    parser.add_argument('--parts-dir', default=None,
                        help='directory for the per-scenario part files and '
                             'logs (default: a temporary directory)')
    parser.add_argument('--reuse-parts', action='store_true',
                        help='do not re-simulate a scenario whose part file '
                             'already exists in --parts-dir; every part found '
                             'there for a registered scenario is merged')
    parser.add_argument('--n-sims', type=int, default=2,
                        help='simulations after load_scenario (default 2)')
    parser.add_argument('--pin-tolerance', type=float, default=0.02,
                        help='relative MPSP deviation from the documented pin '
                             'that is flagged (default 0.02)')
    parser.add_argument('--no-sensitivity', action='store_true',
                        help='skip the one-at-a-time TEA sensitivities '
                             '(tea.sensitivity is then [])')
    parser.add_argument('--no-thermo', action='store_true',
                        help='skip the phase-equilibrium curves (thermo is then null)')
    parser.add_argument('--feeding-surface', nargs='*', default=None, metavar='SCENARIO',
                        help='scenarios whose feeding-strategy response surface '
                             'is simulated (minutes each). Default: '
                             f'{" ".join(SURFACE_GRIDS)} for a full export, none '
                             'when --scenarios is given; pass the option without '
                             'a value for none')
    parser.add_argument('--fermentation-max-points', type=int,
                        default=FERMENTATION_MAX_POINTS,
                        help='most rows of each fermentation trajectory in the '
                             f'output (default {FERMENTATION_MAX_POINTS}; 0 keeps '
                             'every row of the simulation output). The reference '
                             'file always has every row')
    parser.add_argument('--surface-budget-min', type=float, default=90.0,
                        help='minutes after which a surface pass stops and '
                             'leaves the remaining grid points not_run (default '
                             '90; the longest pass of the default grids took 37 '
                             'minutes on a busy machine)')
    parser.add_argument('--surface-refine-targets', nargs='+', type=float, default=None,
                        help='further targets [g/L], simulated after the grid of '
                             '--surface-targets so that its values stay as they '
                             'were (default: SURFACE_GRIDS, when --surface-targets '
                             'is not given)')
    parser.add_argument('--surface-targets', nargs='+', type=float, default=None,
                        help='glucose target concentrations of the surface grid '
                             '[g/L] (default: SURFACE_GRIDS)')
    parser.add_argument('--surface-caps', nargs='+', type=int, default=None,
                        help='spike caps of the surface grid (default: SURFACE_GRIDS)')
    parser.add_argument('--surface-refine-caps', nargs='+', type=int, default=None,
                        help='further spike caps, simulated at every target in a '
                             'second process so that the nodes of --surface-caps '
                             'stay as they were (default: SURFACE_GRIDS, when '
                             '--surface-caps is not given)')
    parser.add_argument('--refresh-notes', action='store_true',
                        help='only rewrite meta.notes of the existing --out file '
                             'from the data in it (after a wording change; '
                             'nothing is simulated or merged)')
    parser.add_argument('--worker', default=None, help=argparse.SUPPRESS)
    parser.add_argument('--thermo-worker', action='store_true', help=argparse.SUPPRESS)
    parser.add_argument('--surface-worker', default=None, help=argparse.SUPPRESS)
    parser.add_argument('--surface-pass', type=int, default=1, choices=(1, 2),
                        help=argparse.SUPPRESS)
    parser.add_argument('--part', default=None, help=argparse.SUPPRESS)
    args = parser.parse_args(argv)

    if args.refresh_notes:
        size = refresh_notes(args.out)
        print(f'rewrote meta.notes of {args.out} ({size/1e6:.2f} MB)')
        return 0
    if args.worker is not None:
        return run_worker(args.worker, args.part, n_sims=args.n_sims,
                          pin_tolerance=args.pin_tolerance,
                          sensitivity=not args.no_sensitivity)
    if args.thermo_worker:
        return run_thermo_worker(args.part)
    if args.surface_worker is not None:
        return run_surface_worker(args.surface_worker, args.part,
                                  targets=args.surface_targets, caps=args.surface_caps,
                                  budget_min=args.surface_budget_min,
                                  refine_targets=args.surface_refine_targets,
                                  refine_caps=args.surface_refine_caps,
                                  second_pass=args.surface_pass == 2)

    registered = list(SCENARIO_INFO)
    requested = args.scenarios or registered
    unknown = [s for s in requested if s not in registered]
    if unknown:
        parser.error(f'unknown scenario(s) {unknown}; registered: {registered}')
    temporary = None
    parts_dir = args.parts_dir
    if parts_dir is None:
        temporary = tempfile.TemporaryDirectory(prefix='twin_parts_')
        parts_dir = temporary.name
    os.makedirs(parts_dir, exist_ok=True)

    if args.feeding_surface is None:
        surface_ids = [] if args.scenarios else list(SURFACE_GRIDS)
    else:
        surface_ids = [s for s in args.feeding_surface if s != 'none']
    unknown = [s for s in surface_ids if s not in registered]
    if unknown:
        parser.error(f'unknown --feeding-surface scenario(s) {unknown}')

    # every worker below is its own process and they run one after another
    results = run_scenarios(requested, parts_dir, args.n_sims, args.pin_tolerance,
                            args.reuse_parts, sensitivity=not args.no_sensitivity)
    failed = []
    thermo_part = os.path.join(parts_dir, 'thermo.json')
    if not args.no_thermo:
        if run_part('thermo', ['--thermo-worker'], thermo_part,
                    os.path.join(parts_dir, 'thermo.log'), args.reuse_parts):
            failed.append('thermo')
    surface_part = lambda s, n=1: os.path.join(
        parts_dir, f'feeding_surface_{s}' + ('' if n == 1 else f'_pass{n}') + '.json')
    for scenario in surface_ids:
        arguments = ['--surface-worker', scenario,
                     '--surface-budget-min', str(args.surface_budget_min)]
        if args.surface_targets:
            arguments += ['--surface-targets', *map(str, args.surface_targets)]
        if args.surface_caps:
            arguments += ['--surface-caps', *map(str, args.surface_caps)]
        if args.surface_refine_targets:
            arguments += ['--surface-refine-targets', *map(str, args.surface_refine_targets)]
        if args.surface_refine_caps:
            arguments += ['--surface-refine-caps', *map(str, args.surface_refine_caps)]
        if run_part(f'surface {scenario}', arguments, surface_part(scenario),
                    os.path.join(parts_dir, f'feeding_surface_{scenario}.log'),
                    args.reuse_parts):
            failed.append(f'feeding_surface {scenario}')
        # the caps added to the grid later, in a process of their own
        elif ((args.surface_refine_caps or not args.surface_caps)
              and run_part(f'surface {scenario} pass 2', [*arguments, '--surface-pass', '2'],
                           surface_part(scenario, 2),
                           os.path.join(parts_dir, f'feeding_surface_{scenario}_pass2.log'),
                           args.reuse_parts)):
            failed.append(f'feeding_surface {scenario} pass 2')
    if args.reuse_parts:  # merge every part already present, in registry order
        for scenario in registered:
            part = os.path.join(parts_dir, f'{scenario}.json')
            if scenario not in results and os.path.exists(part):
                results[scenario] = (0, part, os.path.join(parts_dir, f'{scenario}.log'))
            if scenario not in surface_ids and os.path.exists(surface_part(scenario)):
                surface_ids.append(scenario)
    order = [s for s in registered if s in results]
    data, reference, excluded = merge(
        results, order,
        thermo_part=None if args.no_thermo else thermo_part,
        fermentation_max_points=args.fermentation_max_points,
        reference_full=(REFERENCE_FULL_SCENARIOS if args.reference_full is None
                        else 'all' if 'all' in args.reference_full
                        else tuple(args.reference_full)),
        surface_parts={s: [path for path in (surface_part(s), surface_part(s, 2))
                           if os.path.exists(path)]
                       for s in registered if s in surface_ids})
    for name in failed:
        print(f'FAILED worker: {name}')
    for entry in excluded:
        print(f'EXCLUDED {entry["scenario"]}:')
        for reason in entry['reasons']:
            print(f'    {reason}')
    if data is None:
        print('no scenario succeeded; nothing written')
        return 1
    size = write_json(args.out, data, depth=4)
    print(f'wrote {args.out} ({size/1e6:.2f} MB, scenarios: '
          f'{", ".join(data["scenarios"])})')
    if args.reference_out:
        size = write_json(args.reference_out, reference, depth=3)
        print(f'wrote {args.reference_out} ({size/1e6:.2f} MB)')
    for warning in data['meta']['warnings']:
        print(f'warning: {warning}')
    if temporary is not None:
        temporary.cleanup()
    return 2 if excluded or failed else 0


if __name__ == '__main__':
    sys.exit(main())
