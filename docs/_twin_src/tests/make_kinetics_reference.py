# -*- coding: utf-8 -*-
# NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
# Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
#
# This module is under the MIT open-source license. See
# https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
# for license details.
"""Generate ``docs/_twin_src/data/kinetics_reference.json``: RoadRunner
reference trajectories for the JavaScript kinetics port of the digital twin
(``docs/_twin_src/src/kinetics``), checked by ``tests/kinetics.test.mjs``.

Every case is run through the REAL fermentor code path, not a re-implementation:
the shipped ``te_r`` kinetic model (Antimony + ``FeedSpike``/``Event``
compiled into RoadRunner, CVODE at rtol 1e-9 / atol 1e-10) is driven by
``V406.simulate_kinetics`` of a
:class:`~nskinetics.units.FermentationSaccharomycesEthanolIsobutanol`
built by ``nskinetics.processes.create_sugar_prep_and_fermentation_system``
with the same keyword arguments as the isobutanol biorefinery
(``nskinetics/biorefineries/isobutanol/system.py``: ``max_n_spikes=16``,
``tau_update_policy=['min', '[s_glu]']``). That call performs the reset, the
initial charge, the spike-count reduce-then-retry loop, the validators, the
tau selection and the aeration bookkeeping. Only the flowsheet around the
fermentor (feed conditioning trains, spike-feed reconciliation, TEA) is left
out: the initial charge is a hand-made stream with 1 m3/h of water, so its
kg/h are the model's g/L, and the feeding strategy is imposed on the model
exactly as ``FedBatchStrategySpecification.load_specifications`` does, minus
the upstream actuator solves.

No biorefinery flowsheet is built or simulated; a run takes about a minute,
most of it imports.

Usage (from the repository root)::

    python docs/_twin_src/tests/make_kinetics_reference.py
    python docs/_twin_src/tests/make_kinetics_reference.py --out /tmp/ref.json --cases A_fed_batch,plain_batch

Output schema (one entry of ``cases``)::

    {"id", "description",
     "inputs": {"parameters": {...},            # every constant of the model
                "initial": {...},               # state at t = 0 (g/L of water; X_a, X_AcDH; env)
                "feeding": {"target_conc", "threshold_conc", "spike_conc",
                            "max_n_spikes", "tau_max", "spike_retry"},
                "aeration": {"stage_1_max_time", "stage_1_max_x"},   # null = never
                "options": {"n_points", "tau_update_policy", "n_decimals", "tau"}},
     "rows": [...],                             # row indices of the stored samples
     "t": [...],                                # h, at "rows"
     "columns": {"[s_glu]": [...], ...},        # RoadRunner selections, at "rows"
     "expected": {"tau", "tau_index", "tau_update_success", "at_tau": {...},
                  "n_spikes", "spike_rows": [...], "spike_counts": [...],
                  "spike_times": [...], "aeration_off_row", "tau_stop_aeration",
                  "cumulative_O2", "n_spikes_end", "model_spike_cap_left",
                  "n_kinetic_runs", "column_range": {...}, "end_state": {...},
                  "error"}}

Stored rows. A run has ``n_points`` output rows (1000 as a rule); the file keeps
the rows a comparison needs, not all of them: the first rows, every 25th row,
the rows around every event (a window around the first and the last glucose
spikes and around the end of aeration, the rows next to the tau row), the rows
where a trajectory turns sharply between events (``turning_rows``: a pool
running out, oxygen ceasing to limit; a constant 0.1 % off shows there and
nowhere else) and the last row. The comparison is made on those rows; ``expected.column_range`` is
[min, max - min] of each stored column over ALL rows of the run and is the
scale of that comparison (the samples need not show a pool's peak).

``n_spikes`` is the count at the tau row, ``n_spikes_end`` the count of the
accepted run (its last row); ``spike_rows`` are the first output rows showing
a new count and ``spike_counts`` how many spikes each of them shows (two can
fall into one output row); ``error`` is the validator exception of the
package, if any (the run is complete either way).

Numbers: every value of a trajectory column is rounded to the same decimal
place, 2e-6 of the column's span over the run (never coarser than 2e-10 of
its largest magnitude): the comparison is relative to that span. The cases
that also store reaction rates keep 9 significant digits per value (the
rate-law test feeds their states back into the port). The span of a range
has 4 digits, expected values 10. A trajectory value below 1e-14 in
magnitude (integration noise around an empty pool) is stored as 0.

The range audit (``--audit``) stores the same information more compactly;
see :func:`run_audit`. ``tests/reference_io.mjs`` reads both.

JSON has no Infinity: ``null`` stands for "no limit" in ``aeration``.
"""
import argparse
import datetime
import json
import math
import os
import re
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_OUT = os.path.join(HERE, '..', 'data', 'kinetics_reference.json')
DEFAULT_AUDIT_OUT = os.path.join(HERE, '..', 'data', 'kinetics_range_audit.json')

# Columns stored for every case: the integrator state, the fed-batch and
# aeration bookkeeping, and the derived quantities the results are read from.
STATE_COLUMNS = ['[s_glu]', '[s_pyr]', '[s_acetate]', '[s_acetald]', '[s_EtOH]',
                 '[x]', '[s_AL]', '[s_DHI]', '[s_KIV]', '[s_isobutald]', '[s_IBO]',
                 'X_a', 'X_AcDH']
BOOKKEEPING_COLUMNS = ['curr_env', 'curr_tot_vol_glu_feed_added',
                       'curr_n_glu_spikes', 'is_aerobic']
DERIVED_COLUMNS = ['curr_a', 'qO2', 'f_O2', 'y_EtOH_glu_added', 'y_EtOH_glu_consumed',
                   'y_IBO_glu_added', 'y_IBO_glu_consumed', 'prod_EtOH']
# Extra diagnostics, stored only for cases flagged ``diagnostics=True``.
REACTIONS = ['r1', 'r2', 'r3', 'r4', 'r5', 'r6', 'r7', 'r8', 'r9', 'r10', 'r11',
             'r13', 'r14', 'r15', 'r16', 'r17']
DIAGNOSTIC_COLUMNS = REACTIONS + ['qCO2', 'OUR_demand', 'OUR_gated',
                                  'OUR_committed', 'qO2_TCA_growth_only']
# The range audit keeps the state, the bookkeeping and the oxygen uptake; the
# yields and the productivity it checks at tau (they follow from the state).
AUDIT_COLUMNS = STATE_COLUMNS + BOOKKEEPING_COLUMNS + ['qO2', 'f_O2']
# Values at the tau row stored for every case (what the results are read from).
AT_TAU_KEYS = ['time', '[s_glu]', '[s_EtOH]', '[s_IBO]', '[s_acetate]', '[x]', 'curr_a',
               'curr_env', 'y_EtOH_glu_added', 'y_IBO_glu_added', 'y_EtOH_IBO_glu_added',
               'y_EtOH_glu_consumed', 'y_IBO_glu_consumed', 'prod_EtOH']

# Model quantities that are state or bookkeeping, not constants.
NOT_CONSTANTS = {'X_a', 'X_AcDH', 'is_aerobic', 'n_glu_spikes',
                 'last_vol_glu_feed_added', 'tot_vol_glu_feed_added',
                 'max_n_glu_spikes', 'threshold_conc_glu_spike',
                 'target_conc_glu_spike', 'conc_glu_feed_spike',
                 'stage_1_max_time', 'stage_1_max_x'}

WORKBOOK_DIR = os.path.join(HERE, '..', '..', '..', 'nskinetics', 'biorefineries',
                            'isobutanol', 'data', 'parameter_distributions')
_LOAD = re.compile(r'V406\.nsk_kinetic_model\._te\.(\w+)\s*=\s*x\s*$')


def workbook_kinetics(scenario):
    """Baseline kinetic parameters of a scenario workbook, {id: value}: the
    rows whose load statement assigns a kinetic-model parameter."""
    import pandas as pd
    path = os.path.join(
        WORKBOOK_DIR, f'parameter-distributions_corn_IBO_EtOH_{scenario}.xlsx')
    df = pd.read_excel(path)
    out = {}
    for _, row in df.iterrows():
        m = _LOAD.match(str(row['Load statement']).strip())
        if m:
            out[m.group(1)] = float(row['Baseline'])
    return out


def build_cases(defaults):
    """The reference cases. ``defaults`` are the shipped model's constants."""
    A = workbook_kinetics('A')
    B = workbook_kinetics('B')
    TRY = workbook_kinetics('opt_PI_TRY_informed')
    IBO_T = workbook_kinetics('opt_IBO_titer')
    ETOH_Y = workbook_kinetics('opt_EtOH_yield')

    def scaled(base, factors):
        """``base`` kinetics with selected parameters multiplied by a factor
        (a parameter the workbook does not list starts from its default)."""
        return {**base, **{k: base.get(k, defaults[k])*f for k, f in factors.items()}}

    base_feed = dict(target_conc=221.25, threshold_conc=217.125, spike_conc=600.0,
                     max_n_spikes=16, tau_max=120.0)
    v406_aeration = dict(stage_1_max_time=25.0, stage_1_max_x=5.0)
    cases = [
        dict(id='A_fed_batch', diagnostics=True,
             description='Scenario A (wild-type ethanol): workbook kinetics, '
                         'baseline feeding strategy 217.125 -> 221.25 g/L, 16 spikes '
                         'allowed, aeration to 5 g/L cells or 25 h.',
             parameters=A, initial=dict(s_glu=220.9, x=0.0035),
             feeding=base_feed, aeration=v406_aeration),
        dict(id='plain_batch',
             description='Plain batch (no spikes) at the shipped model defaults.',
             parameters={}, initial=dict(s_glu=150.0, x=1.0),
             feeding=dict(target_conc=150.0, threshold_conc=10.0, spike_conc=600.0,
                          max_n_spikes=0, tau_max=72.0),
             aeration=v406_aeration),
        dict(id='B_batch', diagnostics=True,
             description='Scenario B (isobutanol co-production): workbook kinetics '
                         '(isobutanol pathway on), baseline strategy = batch at 140 g/L.',
             parameters=B, initial=dict(s_glu=139.8, x=0.0035),
             feeding=dict(target_conc=140.0, threshold_conc=34.25, spike_conc=600.0,
                          max_n_spikes=0, tau_max=120.0),
             aeration=v406_aeration),
        dict(id='B_fed_batch_3_spikes',
             description='Scenario B kinetics, fed-batch 34.25 -> 140 g/L, 3 spikes.',
             parameters=B, initial=dict(s_glu=139.8, x=0.0035),
             feeding=dict(target_conc=140.0, threshold_conc=34.25, spike_conc=600.0,
                          max_n_spikes=3, tau_max=120.0),
             aeration=v406_aeration),
        dict(id='opt_PI_TRY_informed',
             description='Strain-design scenario opt_PI_TRY_informed (co-production), '
                         'its own strategy: 1 spike, 189.19 -> 194.19 g/L.',
             parameters=TRY, initial=dict(s_glu=193.9, x=0.0035),
             feeding=dict(target_conc=194.19244688495075,
                          threshold_conc=189.19244688495075, spike_conc=600.0,
                          max_n_spikes=1, tau_max=120.0),
             aeration=v406_aeration),
        dict(id='opt_PI_TRY_informed_no_ALS',
             description='opt_PI_TRY_informed with the isobutanol branch entry switched off '
                         '(k_13 = 0) and its weak Pdc: pyruvate piles up to ~59 g/L, then '
                         'drains through r3 after the glucose is gone and must stop AT zero. '
                         'r3 is even in pyruvate (pyr^4), so a stepper that jumps over the '
                         'narrow zero keeps draining it to large negative values.',
             parameters={**TRY, 'k_13': 0.0}, initial=dict(s_glu=193.9, x=0.0035),
             feeding=dict(target_conc=194.19244688495075,
                          threshold_conc=189.19244688495075, spike_conc=600.0,
                          max_n_spikes=1, tau_max=120.0),
             aeration=v406_aeration),
        dict(id='opt_IBO_titer_retry',
             description='Strain-design scenario opt_IBO_titer at 295 -> 300 g/L with 46 '
                         'spikes allowed: the culture stalls with sugar left, so the '
                         'reduce-then-retry loop cuts the spike count.',
             parameters=IBO_T, initial=dict(s_glu=299.6, x=0.0035),
             feeding=dict(target_conc=300.0, threshold_conc=295.0, spike_conc=600.0,
                          max_n_spikes=46, tau_max=120.0),
             aeration=v406_aeration),
        dict(id='opt_EtOH_yield',
             description='Strain-design scenario opt_EtOH_yield: wide glucose band '
                         '85.18 -> 107.54 g/L, 8 spikes.',
             parameters=ETOH_Y, initial=dict(s_glu=107.4, x=0.0035),
             feeding=dict(target_conc=107.54474841058254,
                          threshold_conc=85.18036240246147, spike_conc=600.0,
                          max_n_spikes=8, tau_max=120.0),
             aeration=v406_aeration),
        dict(id='A_wide_band_time_limited_aeration',
             description='Scenario A kinetics, wide band 60 -> 180 g/L, 5 spikes, larger '
                         'inoculum, aeration ended by the clock at 6 h (no cell-density '
                         'limit), 500 output points.',
             parameters=A, initial=dict(s_glu=180.0, x=0.5),
             feeding=dict(target_conc=180.0, threshold_conc=60.0, spike_conc=500.0,
                          max_n_spikes=5, tau_max=96.0),
             aeration=dict(stage_1_max_time=6.0, stage_1_max_x=None),
             options=dict(n_points=500)),
        dict(id='perturbed_fast_glycolysis',
             description='Perturbed kinetics: faster glycolysis and ADH, weaker ethanol '
                         'inhibition of growth, stronger acetate inhibition; band '
                         '100 -> 140 g/L, 8 spikes, aeration to 3 g/L cells.',
             parameters=scaled(A, dict(k_1l=1.3, k_1h=1.3, k_6=1.25, k_7ie=0.7,
                                       k_7ia=1.5, k_1ia=1.5, k_10=0.8, K_9i=1.4)),
             initial=dict(s_glu=140.0, x=0.2),
             feeding=dict(target_conc=140.0, threshold_conc=100.0, spike_conc=600.0,
                          max_n_spikes=8, tau_max=120.0),
             aeration=dict(stage_1_max_time=None, stage_1_max_x=3.0)),
        dict(id='perturbed_slow_sensitive',
             description='Perturbed kinetics: slower glycolysis, stronger ethanol '
                         'toxicity and earlier ethanol death onset; the culture dies '
                         'with sugar left and the retry loop reduces the spikes.',
             parameters=scaled(A, dict(k_1l=0.8, k_1e=0.7, k_1ie=1.6, k_7ie=1.5,
                                       k_10ie=1.5, P_10e=0.6, k_4=1.3)),
             initial=dict(s_glu=200.0, x=0.05),
             feeding=dict(target_conc=200.0, threshold_conc=150.0, spike_conc=600.0,
                          max_n_spikes=12, tau_max=120.0),
             aeration=v406_aeration),
        dict(id='B_perturbed_ibo_pathway',
             description='Scenario B kinetics with a retuned isobutanol pathway (slower ALS, '
                         'faster KDC, stronger isobutanol toxicity), 2 spikes '
                         '20 -> 120 g/L, long aeration.',
             parameters=scaled(B, dict(k_13=0.6, k_16=1.5, k_17=0.5, k_7ii=1.4,
                                       k_10ii=1.3, K_13=2.0, K_17e=1.5)),
             initial=dict(s_glu=120.0, x=0.3),
             feeding=dict(target_conc=120.0, threshold_conc=20.0, spike_conc=450.0,
                          max_n_spikes=2, tau_max=100.0),
             aeration=dict(stage_1_max_time=12.0, stage_1_max_x=8.0)),
        dict(id='aerobic_O2_limited', diagnostics=True,
             description='Fully aerobic (no stage switch) glucose-lean fed-batch at the '
                         'shipped defaults (refill 10 -> 100 g/L): the kLa oxygen-transfer '
                         'bound throttles respiration (f_O2 < 1).',
             parameters={}, initial=dict(s_glu=100.0, x=1.0),
             feeding=dict(target_conc=100.0, threshold_conc=10.0, spike_conc=600.0,
                          max_n_spikes=5, tau_max=120.0),
             aeration=dict(stage_1_max_time=None, stage_1_max_x=None)),
        dict(id='low_kLa_long_aeration',
             description='Poorly aerated vessel (kLa 40 /h) kept aerobic for 30 h, '
                         'respiro-fermentative growth at 30 -> 60 g/L, tau by maximum ethanol.',
             parameters=dict(kLa=40.0), initial=dict(s_glu=60.0, x=0.5),
             feeding=dict(target_conc=60.0, threshold_conc=30.0, spike_conc=600.0,
                          max_n_spikes=4, tau_max=90.0),
             aeration=dict(stage_1_max_time=30.0, stage_1_max_x=None),
             options=dict(tau_update_policy=['max', '[s_EtOH]'], n_decimals=0)),
        dict(id='edge_trigger_true_at_start',
             description='Edge: glucose starts AT the threshold, so the spike trigger is '
                         'already true at t = 0 and never fires (SBML events fire on a '
                         'false -> true transition); cells start above stage_1_max_x, so '
                         'the cell-density switch never fires either and only the clock '
                         'ends aeration.',
             parameters=A, initial=dict(s_glu=100.0, x=6.0),
             feeding=dict(target_conc=140.0, threshold_conc=100.0, spike_conc=600.0,
                          max_n_spikes=5, tau_max=48.0),
             aeration=dict(stage_1_max_time=4.0, stage_1_max_x=5.0)),
        dict(id='edge_large_volume_growth',
             description='Edge: dilute spike feed (320 g/L against a 300 g/L target), '
                         'each spike multiplies the volume by 1.25; 9 spikes allowed. '
                         'Near the package guard max_fed_batch_volume_ratio = 20.',
             parameters=ETOH_Y, initial=dict(s_glu=300.0, x=2.0),
             feeding=dict(target_conc=300.0, threshold_conc=295.0, spike_conc=320.0,
                          max_n_spikes=9, tau_max=150.0),
             aeration=v406_aeration),
        dict(id='edge_stalled_no_tau',
             description='Edge: a run too short for a tiny inoculum (6 h): glucose stays '
                         'within 0.5 g/L, the tau rule finds no minimum and reports '
                         'tau = end of run with tau_update_success False.',
             parameters=A, initial=dict(s_glu=221.0, x=1e-5),
             feeding=dict(base_feed, tau_max=6.0),
             aeration=v406_aeration),
        dict(id='edge_unfinished_retry_to_one_spike',
             description='Edge: a 30 h run that ends with sugar left at every spike '
                         'count, so the reduce-then-retry loop walks the cap all the way '
                         'down and keeps the 1-spike run (it never tries 0).',
             parameters=A, initial=dict(s_glu=221.0, x=1e-7),
             feeding=dict(base_feed, tau_max=30.0),
             aeration=v406_aeration),
        dict(id='fixed_tau_no_policy',
             description='tau_update_policy None: tau is the row nearest a fixed 36 h; '
                         'different initial physiological state (X_a 0.25, X_AcDH 0.02) and '
                         'ethanol/acetate present in the initial charge.',
             parameters=A,
             initial=dict(s_glu=120.0, x=0.8, s_EtOH=5.0, s_acetate=0.4,
                          X_a=0.25, X_AcDH=0.02),
             feeding=dict(target_conc=120.0, threshold_conc=40.0, spike_conc=600.0,
                          max_n_spikes=1, tau_max=60.0),
             aeration=dict(stage_1_max_time=5.0, stage_1_max_x=4.0),
             options=dict(tau_update_policy=None, tau=36.0, n_points=601)),
        dict(id='edge_validator_yield_over_theoretical',
             description='Edge: ethanol already in the initial charge (40 g/L against '
                         '50 g/L glucose) pushes the package yield y_EtOH_glu_added '
                         'above 0.511 g/g, so _yield_over_theoretical_validator raises '
                         'MassBalanceError after the run (recorded under expected.error; '
                         'the trajectory is complete).',
             parameters=A, initial=dict(s_glu=50.0, x=0.5, s_EtOH=40.0),
             feeding=dict(target_conc=50.0, threshold_conc=10.0, spike_conc=600.0,
                          max_n_spikes=0, tau_max=36.0),
             aeration=v406_aeration),
        dict(id='continuous_dilution', diagnostics=True,
             description='The dilution terms of the model (never used by the fermentor): '
                         'D = 0.04 /h with 150 g/L glucose in the continuous feed, on top '
                         'of threshold spikes. Glucose climbs back above the threshold '
                         'between spikes, so the spike trigger re-arms.',
             parameters=dict(B, D=0.04, S_f=150.0), initial=dict(s_glu=60.0, x=1.0),
             feeding=dict(target_conc=60.0, threshold_conc=20.0, spike_conc=600.0,
                          max_n_spikes=3, tau_max=100.0),
             aeration=dict(stage_1_max_time=10.0, stage_1_max_x=None),
             options=dict(tau_update_policy=['max', '[s_IBO]'], n_decimals=1)),
    ]
    return cases


# --------------------------------------------------------------------- driver
def build_fermentor():
    """V406 exactly as the isobutanol biorefinery builds it (system.py), with
    the factory's own chemical set and default inlet streams."""
    import biosteam as bst
    import nskinetics as nsk
    from nskinetics.models.s_cerevisiae_ferm_fb_inhib_mod_ibo import te_r
    bst.main_flowsheet.set_flowsheet('twin_kinetics_reference')
    nsk.processes.create_sugar_prep_and_fermentation_system(
        nsk_kinetic_model=te_r,
        max_n_spikes=16,
        tau_update_policy=['min', '[s_glu]'],
        mockup=True,
        set_thermo=True,
    )
    V406 = bst.main_flowsheet.unit.V406
    # Record every stored column on every run.
    for col in STATE_COLUMNS + BOOKKEEPING_COLUMNS + DERIVED_COLUMNS + DIAGNOSTIC_COLUMNS:
        if col not in V406.track_vars:
            V406.track_vars.append(col)
    V406._validate_model_selections()
    return V406, te_r


def model_constants(r):
    """{id: value} of every constant of the model (kinetic and operation
    parameters; no state, no bookkeeping, no assignment-rule output), plus the
    boundary species S_f read by the dilution terms."""
    assigned = set(r.getAssignmentRuleIds())
    out = {p: float(r[p]) for p in r.getGlobalParameterIds()
           if p not in assigned and p not in NOT_CONSTANTS}
    out['S_f'] = float(r['[S_f]'])
    return out


def parameter_categories():
    """The package's own classification of the model constants
    (``parameter_categories.py``), for checking the port's UI metadata."""
    from nskinetics.models.s_cerevisiae_ferm_fb_inhib_mod_ibo import parameter_categories as pc
    return dict(
        roles=list(pc.ROLES), modules=list(pc.MODULES),
        module_labels=dict(pc.MODULE_LABELS),
        reaction_modules=dict(pc.REACTION_MODULES),
        kinetic={k: dict(role=v.role, reactions=list(v.reactions),
                         modules=list(v.modules), effector=v.effector)
                 for k, v in pc.KINETIC_PARAMETERS.items()},
        operation=sorted(pc.OPERATION_PARAMETERS),
    )


def _num(x, digits=10):
    """JSON-safe float: ``digits`` significant digits, None for non-finite."""
    x = float(x)
    if not math.isfinite(x):
        return None
    return float(f'{x:.{digits}g}')


NOISE = 1e-14


def _traj(x, digits):
    """A trajectory value: ``digits`` significant digits, integration noise as 0."""
    x = float(x)
    if not math.isfinite(x):
        return None
    if abs(x) < NOISE:
        return 0.0
    return float(f'{x:.{digits}g}')


def _column(values, lo, hi, digits=None):
    """A stored column. With ``digits``: that many significant digits per value
    (the cases whose states are fed back into the port's rate laws). Otherwise
    every value is rounded to the same decimal place, fine enough for the
    comparison, which is relative to the column's span over the run: 2e-6 of
    that span, and never coarser than 2e-10 of the column's largest magnitude
    (a large value that hardly moves keeps the digits that show it moving)."""
    if digits or lo is None or hi is None:
        return [_traj(v, digits or 9) for v in values]
    resolution = max(2e-6*(hi - lo), 2e-10*max(abs(lo), abs(hi)), 1e-15)
    decimals = -int(math.floor(math.log10(resolution)))
    out = []
    for v in values:
        v = float(v)
        out.append(None if not math.isfinite(v) else 0.0 if abs(v) < NOISE else round(v, decimals))
    return out


def _ints(values):
    """Whole-valued floats as ints (shorter in JSON), anything else unchanged."""
    return [int(v) if isinstance(v, float) and v.is_integer() and abs(v) < 1e15 else v
            for v in values]


def sample_rows(n_rows, tau_index, spike_rows, aeration_off_row, every=None,
                tau_fractions=(), window=(-2, -1, 0, 1, 2, 3), spikes=(4, 2),
                tau_neighbours=True):
    """Row indices stored for a run of ``n_rows`` output rows.

    Always the first and the last row and the tau row (with its two
    neighbours unless ``tau_neighbours`` is off); with ``every``, rows 1-3
    and every ``every``-th row; ``tau_fractions`` of the way to the tau row;
    and the offsets ``window`` around the first ``spikes[0]`` and the last
    ``spikes[1]`` spike rows and around the row where aeration stops."""
    rows = {0, n_rows - 1, tau_index}
    if tau_neighbours:
        rows.update((tau_index - 1, tau_index + 1))
    if every:
        rows.update(range(0, n_rows, every))
        rows.update((1, 2, 3))
    rows.update(int(round(f*tau_index)) for f in tau_fractions)
    events = list(spike_rows[:spikes[0]])
    if spikes[1]:
        events += list(spike_rows[-spikes[1]:])
    if aeration_off_row is not None:
        events.append(aeration_off_row)
    for r in events:
        rows.update(r + o for o in window)
    return sorted(r for r in rows if 0 <= r < n_rows)


def turning_rows(series, top=2, threshold=0.02, offsets=(-2, -1, 0, 1, 2)):
    """Rows where a trajectory turns sharply between events.

    For each series: the (at most ``top``) rows with the largest second
    difference, when it exceeds ``threshold`` of the series' span, at least
    four rows apart, each with the neighbours ``offsets``. These are the
    places where a pool runs out or oxygen stops limiting: a small change
    in a rate constant moves them by a fraction of a row, which shows there
    and nowhere else, so a sample without them would be blind to it."""
    rows = set()
    for x in series:
        x = np.asarray(x, dtype=float)
        ok = np.isfinite(x)
        if not ok.all():
            x = np.where(ok, x, x[ok][0] if ok.any() else 0.0)
        span = float(np.max(x) - np.min(x))
        if not span > 0:
            continue
        bend = np.abs(x[2:] - 2*x[1:-1] + x[:-2])/span
        picked = []
        for i in np.argsort(-bend, kind='stable'):
            if bend[i] < threshold or len(picked) >= top:
                break
            if any(abs(int(i) - j) <= 3 for j in picked):
                continue
            picked.append(int(i))
        rows.update(i + 1 + o for i in picked for o in offsets)
    return rows


def run_case(V406, te_r, case, defaults):
    import biosteam as bst
    from nskinetics.units.batch_reactor import select_tau_index
    r = te_r._te
    opts = dict(n_points=1000, tau_update_policy=['min', '[s_glu]'], n_decimals=0,
                tau=None)
    opts.update(case.get('options') or {})
    feeding = dict(case['feeding'])
    aeration = dict(case['aeration'])
    initial = dict(case['initial'])

    # --- initial physiological state ------------------------------------------
    # te_r's reset restores rate-rule variables to init(X); a V406 run
    # therefore always starts from these. Writing an init() value makes
    # RoadRunner reset EVERY parameter to its SBML value, so this comes first.
    r['init(X_a)'] = initial.get('X_a', 0.1)
    r['init(X_AcDH)'] = initial.get('X_AcDH', 0.0075)

    # --- kinetics: shipped defaults, then the case's values -----------------
    for k, v in defaults.items():
        r['[S_f]' if k == 'S_f' else k] = v
    for k, v in case['parameters'].items():
        r['[S_f]' if k == 'S_f' else k] = v
    parameters = model_constants(r)
    for k, v in case['parameters'].items():
        assert parameters[k] == v, (k, parameters[k], v)

    # --- feeding strategy: the model-side half of -----------------------------
    # FedBatchStrategySpecification.load_specifications
    fbs = V406.fbs_spec
    km = V406.nsk_kinetic_model
    cv = fbs.control_variables
    fbs.load_max_n_spikes(feeding['max_n_spikes'])
    km.set_value(cv.spike_conc_var, feeding['spike_conc'])
    km.set_value(cv.target_conc_var, feeding['target_conc'])
    km.set_value(cv.threshold_conc_var, feeding['threshold_conc'])
    V406.tau_max = feeding['tau_max']

    # --- aeration (property setters mirror onto the model) ------------------
    inf = float('inf')
    V406.stage_1_max_time = inf if aeration['stage_1_max_time'] is None else aeration['stage_1_max_time']
    V406.stage_1_max_x = inf if aeration['stage_1_max_x'] is None else aeration['stage_1_max_x']

    # --- reactor options ----------------------------------------------------
    V406.n_simulation_steps = opts['n_points']
    V406.tau_update_policy = opts['tau_update_policy']
    V406.n_decimal_places_for_tau_update_policy = opts['n_decimals']
    if opts['tau'] is not None:
        V406.tau = opts['tau']

    # --- initial charge: 1 m3/h of water, so kg/h == g/L of water -----------
    feed = bst.Stream(None, Water=1000.0, units='kg/hr', T=V406.T)
    feed.ivol['Water'] = 1.0
    volume = feed.ivol['Water']
    feed.imass['Glucose'] = initial.get('s_glu', 0.0)*volume
    feed.imass['Yeast'] = initial.get('x', 0.0)*volume
    feed.imass['Ethanol'] = initial.get('s_EtOH', 0.0)*volume
    feed.imass['Isobutanol'] = initial.get('s_IBO', 0.0)*volume
    feed.imass['AceticAcid'] = initial.get('s_acetate', 0.0)*volume

    # Count the kinetic runs the reduce-then-retry loop makes.
    n_runs = [0]
    simulate = km.simulate

    def counting_simulate(*args, **kwargs):
        n_runs[0] += 1
        return simulate(*args, **kwargs)

    km.simulate = counting_simulate
    error = None
    try:
        V406.simulate_kinetics(feed, V406._tau)
    except Exception as e:  # validators raise after the run is complete
        error = f'{type(e).__name__}: {e}'
        results, cols = V406.nsk_results, V406.nsk_results_col_names
        offset = (V406._last_spike_row(results, cols)
                  if V406.tau_update_policy is not None else 0)
        tau_index, ok = select_tau_index(
            results[offset:], cols, V406._tau, V406.tau_update_policy,
            V406.n_decimal_places_for_tau_update_policy)
        V406._tau_update_success = ok
        V406._load_specific_tau(tau_index + offset)
        V406.aeration.compute_cumulative_O2(V406, tau_index + offset)
    finally:
        del km.simulate

    res = V406.nsk_results
    cols = V406.nsk_results_col_names
    d = V406.nsk_results_dict
    n_rows = res.shape[0]
    assert n_rows == opts['n_points'], (n_rows, opts['n_points'])
    counts = d['curr_n_glu_spikes']
    spike_rows = [int(i) + 1 for i in np.where(np.diff(counts) > 0)[0]]
    aer_off = np.where(d['is_aerobic'] == 0.0)[0]
    aeration_off_row = int(aer_off[0]) if len(aer_off) else None
    compact = bool(case.get('compact'))
    if compact:
        # range audit: a few rows where the batch is busy
        rows = sample_rows(n_rows, int(V406.tau_index), spike_rows, aeration_off_row,
                           tau_fractions=(0.25, 0.5, 0.75), window=(2,), spikes=(1, 1),
                           tau_neighbours=False)
        wanted = AUDIT_COLUMNS
    else:
        wanted = STATE_COLUMNS + BOOKKEEPING_COLUMNS + DERIVED_COLUMNS
        if case.get('diagnostics'):
            wanted = wanted + DIAGNOSTIC_COLUMNS
        rows = sample_rows(n_rows, int(V406.tau_index), spike_rows, aeration_off_row,
                           every=case.get('every', 25))
        turns = turning_rows(d[c] for c in wanted)
        rows = sorted(set(rows) | {i for i in turns if 0 <= i < n_rows})
    # the scale of the comparison: each stored column over the whole run
    # (a productivity is undefined at t = 0: over the defined rows)
    finite = {c: np.asarray(d[c], dtype=float)[np.isfinite(np.asarray(d[c], dtype=float))]
              for c in wanted}
    lo = {c: float(np.min(v)) if len(v) else None for c, v in finite.items()}
    hi = {c: float(np.max(v)) if len(v) else None for c, v in finite.items()}
    # stored as [min, max - min]: the span keeps its digits when a large value hardly moves
    column_range = {c: _ints([_traj(lo[c], 7), _traj(hi[c] - lo[c], 4)]) if lo[c] is not None
                    else None for c in wanted}
    digits = 9 if case.get('diagnostics') else None
    columns = {c: _ints(_column(d[c][rows], lo[c], hi[c], digits)) for c in wanted}

    row0 = {c: float(d[c][0]) for c in STATE_COLUMNS}
    initial_out = {c.strip('[]'): row0[c] for c in STATE_COLUMNS}
    initial_out['env'] = float(d['curr_env'][0])

    at_tau = {c: _num(v) for c, v in V406.nsk_results_specific_tau_dict.items()
              if c in AT_TAU_KEYS}
    expected = dict(
        tau=float(V406.tau),
        tau_index=int(V406.tau_index),
        tau_update_success=bool(V406._tau_update_success),
        at_tau=at_tau,
        n_spikes=int(round(V406.nsk_results_specific_tau_dict['curr_n_glu_spikes'])),
        n_spikes_end=int(round(counts[-1])),
        spike_rows=spike_rows,
        spike_counts=[int(round(counts[i] - counts[i - 1])) for i in spike_rows],
        spike_times=[_num(d['time'][i]) for i in spike_rows],
        aeration_off_row=aeration_off_row,
        tau_index_stop_aeration=int(V406.tau_index_stop_aeration),
        tau_stop_aeration=float(V406.tau_stop_aeration),
        cumulative_O2=_num(V406.cumulative_O2),
        # model.max_n_glu_spikes as the retry loop leaves it: one below the cap
        # of the accepted run when the loop ran, (spikes fired) - 1 otherwise
        model_spike_cap_left=float(r.max_n_glu_spikes),
        n_kinetic_runs=n_runs[0],
        column_range=column_range,
        end_state={c: _num(d[c][-1]) for c in STATE_COLUMNS},
        error=error,
    )
    if compact:
        # only what differs from the shipped model (the port has the same defaults)
        parameters = {k: v for k, v in parameters.items() if v != defaults[k]}
    return dict(
        id=case['id'],
        description=case['description'],
        inputs=dict(
            parameters=parameters,
            initial=initial_out,
            feeding=dict(feeding, spike_retry=True),
            aeration=aeration,
            options=dict(n_points=opts['n_points'],
                         tau_update_policy=opts['tau_update_policy'],
                         n_decimals=opts['n_decimals'], tau=opts['tau']),
        ),
        rows=rows,
        t=_ints([_num(v) for v in d['time'][rows]]),
        columns=columns,
        expected=expected,
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('--out', default=DEFAULT_OUT)
    parser.add_argument('--cases', default=None,
                        help='comma-separated case ids (default: all)')
    parser.add_argument('--audit', default=None, metavar='CASES.json',
                        help='range audit: run the cases listed by '
                             'make_range_audit_cases.mjs and write '
                             'data/kinetics_range_audit.json (or --out)')
    parser.add_argument('--fresh', action='store_true',
                        help='with --audit: run every case again instead of keeping the '
                             'stored runs whose inputs have not changed')
    args = parser.parse_args(argv)
    warnings.simplefilter('ignore')
    if args.audit:
        return run_audit(args.audit, args.out if args.out != DEFAULT_OUT else DEFAULT_AUDIT_OUT,
                         reuse=not args.fresh)

    V406, te_r = build_fermentor()
    r = te_r._te
    te_r.reset(reset_spike_cap=True)
    defaults = model_constants(r)
    cases = build_cases(defaults)
    if args.cases:
        keep = set(args.cases.split(','))
        cases = [c for c in cases if c['id'] in keep]

    integrator = r.getIntegrator()
    import nskinetics
    import roadrunner
    import tellurium
    out = dict(
        meta=dict(
            generated=datetime.date.today().isoformat(),
            generator='docs/_twin_src/tests/make_kinetics_reference.py',
            model='nskinetics/models/s_cerevisiae_ferm_fb_inhib_mod_ibo/'
                  's_cerevisiae_ferm_fb_inhib_mod_ibo_antimony.txt',
            driver='FermentationSaccharomycesEthanolIsobutanol.simulate_kinetics (V406)',
            integrator=dict(name=integrator.getName(),
                            relative_tolerance=integrator.relative_tolerance,
                            absolute_tolerance=integrator.absolute_tolerance),
            versions=dict(nskinetics=getattr(nskinetics, '__version__', None),
                          roadrunner=roadrunner.__version__,
                          tellurium=tellurium.__version__),
            units=dict(time='h', concentration='g/L of water',
                       volume='relative to the initial charge (env = 1)'),
            notes=['null in inputs.aeration means "never" (the model default, infinity).',
                   'columns are RoadRunner selections at "rows" of the n_points-row output '
                   'grid linspace(0, tau_max, n_points): the first rows, every 25th row, the '
                   'rows around the first four and the last two spikes, around the end of '
                   'aeration and next to the tau row, the rows where a column turns sharply '
                   '(largest second differences) and the last row.',
                   'expected.column_range is [min, max - min] of each column over ALL rows of '
                   'the run: the scale of the comparison.',
                   'Every value of a trajectory column is rounded to the same decimal place, '
                   '2e-6 of the column\'s span over the run (never coarser than 2e-10 of its '
                   'largest magnitude); cases that store reaction rates keep 9 significant '
                   'digits. Expected values have 10 digits; a trajectory value below 1e-14 '
                   'in magnitude is stored as 0.'],
        ),
        defaults=defaults,
        categories=parameter_categories(),
        cases=[],
    )
    for case in cases:
        entry = run_case(V406, te_r, case, defaults)
        e = entry['expected']
        print(f"{case['id']:36s} tau={e['tau']:8.3f} n_spikes={e['n_spikes']:3d} "
              f"runs={e['n_kinetic_runs']:2d} cap_left={e['model_spike_cap_left']:3.0f} "
              f"aer_end={e['tau_stop_aeration']:7.3f} "
              f"EtOH={e['at_tau']['[s_EtOH]']:8.3f} IBO={e['at_tau']['[s_IBO]']:7.3f} "
              f"glu_end={e['end_state']['[s_glu]']:9.3g} ok={e['tau_update_success']} "
              f"err={e['error']}", file=sys.stderr)
        out['cases'].append(entry)

    path = os.path.abspath(args.out)
    _write(path, out)


def _write(path, out):
    """Write a reference file. A regeneration that produces what is stored
    reproduces the stored file byte for byte: ``meta.generated`` is the day
    its content was first produced, so an unchanged content keeps its date."""
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    state = 'wrote'
    if os.path.exists(path):
        try:
            with open(path) as fh:
                stored = json.load(fh)
            fresh = json.loads(json.dumps(out, allow_nan=False))
            if dict(stored, meta=dict(stored['meta'], generated=None)) == \
                    dict(fresh, meta=dict(fresh['meta'], generated=None)):
                out['meta']['generated'] = stored['meta']['generated']
                state = 'unchanged, rewrote'
        except (ValueError, KeyError, TypeError):
            pass
    with open(path, 'w') as fh:
        json.dump(out, fh, separators=(',', ':'), allow_nan=False)
        fh.write('\n')
    print(f'{state} {path} ({os.path.getsize(path)/1e6:.2f} MB, {len(out["cases"])} cases)',
          file=sys.stderr)


AUDIT_FORMAT = 2


def _same(a, b):
    if isinstance(a, list) or isinstance(b, list):
        return list(a or []) == list(b or [])
    if isinstance(a, (int, float)) and not isinstance(a, bool) and isinstance(b, (int, float)) \
            and not isinstance(b, bool):
        return abs(a - b) <= 1e-12 * max(1.0, abs(a), abs(b))
    return a == b


def _filled(block, values, defaults):
    """A block of inputs with what it leaves out: model defaults for parameters,
    zero for the species of the initial state (1 for its volume)."""
    if block == 'parameters':
        return {**defaults, **values}
    if block == 'initial':
        return {**{c.strip('[]'): 0.0 for c in STATE_COLUMNS}, 'env': 1.0, **values}
    return dict(values)


def _delta(block, values, base, defaults):
    """The entries of ``values`` that differ from the scenario's own batch."""
    full, ref = _filled(block, values, defaults), _filled(block, base, defaults)
    return {k: v for k, v in full.items() if not _same(v, ref.get(k))}


def _same_request(item, entry, base, defaults):
    """True when a stored (compact) audit entry is the run of this listed case."""
    got = entry.get('inputs', {})
    for block in ('parameters', 'initial', 'feeding', 'aeration'):
        asked = _delta(block, item[block], base[block], defaults)
        if set(asked) != set(got.get(block, {})):
            return False
        if any(not _same(v, got[block][k]) for k, v in asked.items()):
            return False
    return 'options' not in got


def _compact_entry(entry, item, base, defaults):
    """An audit case as stored: its inputs as the differences from the scenario's
    own batch (``meta.scenarios``), columns and values at tau as plain arrays
    (their names are in ``meta``), no description (the case list writes it) and
    no times (a row's time is row * tau_max / (n_points - 1))."""
    e = dict(entry['expected'])
    for key in ('end_state', 'spike_times', 'model_spike_cap_left', 'tau_index_stop_aeration'):
        e.pop(key, None)
    e['at_tau'] = [e['at_tau'].get(k) for k in AT_TAU_KEYS]
    e['column_range'] = [e['column_range'][c] for c in AUDIT_COLUMNS]
    ran = entry['inputs']
    feeding = {k: v for k, v in ran['feeding'].items() if k != 'spike_retry'}
    blocks = dict(parameters=ran['parameters'], initial=ran['initial'], feeding=feeding,
                  aeration=ran['aeration'])
    inputs = {block: _delta(block, values, base[block], defaults)
              for block, values in blocks.items()}
    return dict(id=entry['id'], group=item['group'], scenario=item['scenario'],
                patch=item['patch'], inputs={k: v for k, v in inputs.items() if v},
                rows=entry['rows'], values=[entry['columns'][c] for c in AUDIT_COLUMNS],
                expected=e)


def run_audit(cases_path, out_path, reuse=True):
    """Range audit of the fermentation lab (``--audit``).

    ``cases_path`` is written by ``tests/make_range_audit_cases.mjs``: one
    batch for every end of every input range the lab offers, the spike
    threshold at the smallest value the port accepts, every preset that goes
    beyond a range, and the hard combinations of the simulation-fidelity
    review, each with the complete fermentor inputs. Every case goes through
    :func:`run_case` (the real V406 code path).

    Stored per case (compact; ``tests/reference_io.mjs`` expands it to the
    schema of ``kinetics_reference.json``): the inputs as the differences
    from the scenario's own batch, the summary a comparison needs (tau
    and its row, spike rows and counts, end of aeration, cumulative O2, the
    values at tau, [min, max - min] of every column over the whole run) and the
    columns ``meta.columns`` at a few rows where the batch is busy: t = 0, a
    quarter, half and three quarters of the way to tau, the tau row, two rows
    after the first and after the last spike and after the end of aeration,
    and the last row.

    Runs already in ``out_path`` whose inputs are those of a listed case are
    kept (``reuse``), so adding a case or moving one range end does not
    repeat the others."""
    with open(cases_path) as fh:
        doc = json.load(fh)
    listed, scenarios = doc['cases'], doc['scenarios']
    shared = dict(options=dict(n_points=1000, tau_update_policy=['min', '[s_glu]'],
                               n_decimals=0, tau=None),
                  feeding=dict(spike_retry=True))
    for item in listed:
        assert {**shared['options'], **item['options']} == shared['options'], item['id']
    previous = {}
    if reuse and os.path.exists(out_path):
        with open(out_path) as fh:
            stored = json.load(fh)
        if stored.get('meta', {}).get('format') == AUDIT_FORMAT \
                and stored['meta'].get('columns') == AUDIT_COLUMNS \
                and stored['meta'].get('at_tau') == AT_TAU_KEYS \
                and stored['meta'].get('shared') == shared \
                and stored['meta'].get('scenarios') == scenarios:
            previous = {c['id']: c for c in stored.get('cases', [])}
    V406, te_r = build_fermentor()
    r = te_r._te
    te_r.reset(reset_spike_cap=True)
    defaults = model_constants(r)
    integrator = r.getIntegrator()
    import roadrunner
    out = dict(
        meta=dict(
            format=AUDIT_FORMAT,
            generated=datetime.date.today().isoformat(),
            generator='docs/_twin_src/tests/make_range_audit_cases.mjs, then '
                      'docs/_twin_src/tests/make_kinetics_reference.py --audit',
            driver='FermentationSaccharomycesEthanolIsobutanol.simulate_kinetics (V406)',
            integrator=dict(name=integrator.getName(),
                            relative_tolerance=integrator.relative_tolerance,
                            absolute_tolerance=integrator.absolute_tolerance),
            versions=dict(roadrunner=roadrunner.__version__),
            columns=AUDIT_COLUMNS,
            at_tau=AT_TAU_KEYS,
            shared=shared,
            scenarios=scenarios,
            notes=['Compact form of the schema of kinetics_reference.json; '
                   'tests/reference_io.mjs expands it. case.values[i] is the column '
                   'meta.columns[i] at case.rows; expected.at_tau[i] is meta.at_tau[i] at the '
                   'tau row; expected.column_range[i] is [min, max - min] of meta.columns[i] over '
                   'ALL rows of the run (the scale of the comparison); expected.spike_counts is the '
                   'number of spikes that first show in each of expected.spike_rows.',
                   'case.inputs holds only what differs from the own batch of the case\'s '
                   'scenario, meta.scenarios[case.scenario] (whose parameters list the constants '
                   'that differ from the shipped model; a species missing from "initial" is '
                   'zero). Every case runs with meta.shared.options and feeding.spike_retry = '
                   'true. The time of a row is row * tau_max / (n_points - 1).',
                   'Rows: t = 0, a quarter, half and three quarters of the way to tau, the tau '
                   'row, two rows after the first and the last spike and after the end of '
                   'aeration, the last row. Every value of a column is rounded to the same '
                   'decimal place, 2e-6 of the column\'s span over the run (never coarser than '
                   '2e-10 of its largest magnitude); below 1e-14 in magnitude it is stored as 0.',
                   'group "range": one end of one input range of the fermentation lab, '
                   'everything else as the scenario ran it; "threshold": the spike threshold '
                   'at the smallest accepted value; "hard": hard combinations; "experiment": '
                   'runs of guided experiments that set an input outside its slider range; '
                   '"surface": corners of the whole-plant map.'],
        ),
        cases=[],
    )
    failed = []
    for item in listed:
        unknown = [k for k in item['parameters'] if k not in defaults]
        assert not unknown, (item['id'], unknown)
        base = scenarios[item['scenario']]
        kept = previous.get(item['id'])
        if kept is not None and kept.get('scenario') == item['scenario'] \
                and _same_request(item, kept, base, defaults):
            kept.update(group=item['group'], scenario=item['scenario'], patch=item['patch'])
            out['cases'].append(kept)
            print(f"{item['id']:52s} kept", file=sys.stderr)
            continue
        case = dict(id=item['id'], description=item['description'], compact=True,
                    parameters=item['parameters'], initial=item['initial'],
                    feeding=item['feeding'], aeration=item['aeration'],
                    options=item['options'])
        try:
            entry = run_case(V406, te_r, case, defaults)
        except Exception as e:  # noqa: BLE001 - recorded, the audit goes on
            failed.append(item['id'])
            print(f"{item['id']:52s} FAILED {type(e).__name__}: {str(e)[:200]}", file=sys.stderr)
            continue
        e = entry['expected']
        print(f"{item['id']:52s} tau={e['tau']:8.3f} n_spikes={e['n_spikes']:3d} "
              f"runs={e['n_kinetic_runs']:2d} EtOH={e['at_tau']['[s_EtOH]']:8.3f} "
              f"IBO={e['at_tau']['[s_IBO]']:7.3f} rows={len(entry['rows'])} "
              f"ok={e['tau_update_success']} err={(e['error'] or '')[:60]}", file=sys.stderr)
        out['cases'].append(_compact_entry(entry, item, base, defaults))
    _write(os.path.abspath(out_path), out)
    print(f'{len(failed)} failed: {failed}', file=sys.stderr)


if __name__ == '__main__':
    main()
