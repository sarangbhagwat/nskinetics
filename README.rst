.. image:: docs/source/_static/images/logo/logo_nskinetics_light_white-circle.png
  :width: 250

===============================================================
The (Non-)Steady state Kinetics simulation package (NSKinetics)
===============================================================

.. image:: https://img.shields.io/pypi/v/nskinetics?style=flat
   :target: https://pypi.org/project/nskinetics/
   :alt: PyPI version
.. image:: https://img.shields.io/badge/docs-latest-brightgreen.svg?style=flat
   :target: https://nskinetics.readthedocs.io/en/latest/
   :alt: Documentation
.. image:: https://img.shields.io/pypi/l/nskinetics.svg?style=flat&color=blue
   :target: https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
   :alt: License
.. image:: https://img.shields.io/pypi/pyversions/nskinetics.svg?style=flat
   :target: https://pypi.org/project/nskinetics/
   :alt: Supported Python versions
.. image:: https://coveralls.io/repos/github/sarangbhagwat/nskinetics/badge.svg?cachebuster=202507072
   :target: https://coveralls.io/github/sarangbhagwat/nskinetics?branch=main

**Contents**

.. contents::
   :local:

What is NSKinetics?
-------------------

NSKinetics is a fast, flexible, and convenient package in Python for simulating steady- and non-steady-state reaction kinetics — including microbial fermentation and enzyme kinetics — and connecting them to techno-economic analysis (TEA) and life-cycle assessment (LCA) under uncertainty. Kinetic models are declared as SBML — most easily authored as `Antimony <https://tellurium.readthedocs.io/en/latest/antimony.html>`__ text, or imported from an existing SBML file — and wrapped in a ``KineticModel``, which adds unit-aware value access and a Python event API on top of a Tellurium RoadRunner engine that performs the actual ODE integration. ``Event`` covers a single trigger/assignment pair (a parameter switch, a control action); the higher-level ``FeedSpike`` builds on it for fed-batch feeding, topping a species back up to a target concentration whenever it drops below a threshold. The same kinetic model can then drive a `BioSTEAM <https://biosteam.readthedocs.io/en/latest/>`__ process unit through the ``NSKBatchReactor`` bridge, coupling kinetics directly to TEA.

Installation
------------

Get the latest version of NSKinetics from `PyPI <https://pypi.org/project/nskinetics/>`__. If you have an installation of Python with pip, simply install it with:

.. code-block:: bash

    $ pip install nskinetics

To get the git version, run:

.. code-block:: bash

    $ git clone https://github.com/sarangbhagwat/nskinetics

For help on common installation issues, please visit the `documentation <https://nskinetics.readthedocs.io/en/latest/>`__.

Documentation
-------------

NSKinetic's `full documentation <https://nskinetics.readthedocs.io/en/latest/>`__ includes a staged tutorial, starting from a minimal model and building up to a full process/TEA-coupled fed-batch fermentation. The interactive quickstart demo below runs that full picture end to end.

One factory call builds a complete, industrially configured process around a real kinetic model: ``nskinetics.processes.create_sugar_prep_and_fermentation_system`` assembles the sugar-solution preparation and fed-batch fermentation section of an actual biorefinery model — a splitter feeding parallel initial-feed and spike-feed conditioning trains (multi-effect evaporator, pumps, dilution-water mixer, heat exchanger), a ``FermentationSaccharomycesEthanolIsobutanol`` fermentor driven by the shipped *S. cerevisiae* kinetic model, and a compressed-air aeration loop. The complete biorefinery built around this section ships with NSKinetics as the `isobutanol biorefinery demonstration <https://nskinetics.readthedocs.io/en/latest/case_studies/isobutanol/index.html>`__. This example runs the section end to end: build, simulate, change the fed-batch strategy, and inspect the reactor. Total simulation time is a few seconds once the imports are loaded; the ~1-minute interactive demo below plays through the whole thing, showing real output at every step:

.. figure:: docs/source/_static/images/examples/quickstart_demo_poster.png
   :width: 700
   :align: center
   :target: https://nskinetics.readthedocs.io/en/latest/_static/quickstart_demo.html
   :alt: Watch the NSKinetics quickstart run — a ~1-minute interactive demo

   ▶ `Watch the quickstart run end to end <https://nskinetics.readthedocs.io/en/latest/_static/quickstart_demo.html>`__ — a ~1-minute interactive demo (build, simulate, re-tune, inspect).

See the `full tutorial <https://nskinetics.readthedocs.io/en/latest/tutorial/index.html>`__ for the full walkthrough — writing and simulating a kinetic model from scratch, the ``Event``/``FeedSpike`` API used inside the fermentor, a tour of the shipped *S. cerevisiae* kinetic model, and the kinetics-to-biosteam bridge behind ``V406``.


Demonstration: isobutanol biorefinery
-------------------------------------

NSKinetics ships a complete corn dry-grind biorefinery as a demonstration, ``nskinetics.biorefineries.isobutanol``: a `BioSTEAM <https://biosteam.readthedocs.io/en/latest/>`__ flowsheet whose fermentor runs the shipped *S. cerevisiae* fed-batch model with an engineered isobutanol pathway, so titer, rate and yield are outputs of the strain kinetics and the feeding policy rather than inputs to the techno-economic analysis. It comes with ten scenarios (the wild-type ethanol plant, an engineered ethanol + isobutanol co-producer and eight strain-design optima), its TEA, and the scripts behind its feeding-strategy and kinetic sweeps, Bayesian strain-design optimization, objective-landscape, enzyme-burden (proteome allocation), global sensitivity and uncertainty analyses.

The demonstration needs NSKinetics 0.9.2 or later, the first release that ships ``nskinetics.biorefineries``. Install it with its optional ``isobutanol`` dependencies and check the installation with a pinned smoke case (a few minutes):

.. code-block:: bash

    $ pip install "nskinetics[isobutanol]>=0.9.2"
    $ python -m nskinetics.biorefineries.isobutanol.smoke 1

`Running the analyses <https://nskinetics.readthedocs.io/en/latest/case_studies/isobutanol/running_analyses.html>`__ has the full installation instructions (including installing from source and the validated dependency versions) and lists every analysis script, its runtime and its outputs; the `demonstration documentation <https://nskinetics.readthedocs.io/en/latest/case_studies/isobutanol/index.html>`__ presents the findings.

3D digital twin
~~~~~~~~~~~~~~~

The demonstration comes with an interactive `3D digital twin <https://nskinetics.readthedocs.io/en/latest/case_studies/isobutanol/digital_twin.html>`__ of the plant, built as a teaching tool for chemical engineering courses: every unit and stream is drawn from the simulation, with guided tours, auto-checked exercises, a fermentation lab that runs the fed-batch kinetic model live in the browser and a distillation lab on the plant's own columns. It is a single offline-capable HTML file (``docs/source/_static/digital_twin.html``); its source and data exporter are in ``docs/_twin_src``.

Figure code and data
~~~~~~~~~~~~~~~~~~~~

The code and data behind the figures of Bhagwat et al., 2026 are in two folders:

- `analyses/results/publication/ <https://github.com/sarangbhagwat/nskinetics/tree/main/nskinetics/biorefineries/isobutanol/analyses/results/publication>`__: one folder per figure (``Fig1``–``Fig6``, ``EDFig1``–``EDFig9``). Each holds the figure's plotting code (``code/``), a snapshot of its data (``data/``; the diagrams in ``Fig1``–``Fig3`` need none) and ``make_figure.py``, which redraws the figure from that snapshot without running any simulation.
- `analyses/ <https://github.com/sarangbhagwat/nskinetics/tree/main/nskinetics/biorefineries/isobutanol/analyses>`__: the scripts that simulate the biorefinery and generate those data, one subfolder per analysis:

  - ``feeding_strategies/``: sweep of the fed-batch glucose-feeding strategy.
  - ``kinetic_sweeps/``: 2-D sweeps of kinetic parameters (e.g. glycolysis capacity × ethanol inhibition) and a one-at-a-time sweep of every kinetic parameter.
  - ``kinetic_optimization/``: the Bayesian-optimization strain-design campaigns.
  - ``objective_landscape/``: 1-D sweeps of each decision variable through the best co-production design.
  - ``sensitivity/``: the Sobol'/Shapley global sensitivity analysis.
  - ``uncertainty/``: the Monte Carlo uncertainty analysis.
  - ``tea_breakdowns/``: per-unit-group equipment-cost, utility and operating-cost breakdowns of the optimized designs.
  - ``opt_scenarios/``: turns campaign optima into the reusable ``opt_*`` scenarios.


Bug reports
-----------

To report bugs, please use NSKinetics's Bug Tracker at:

    https://github.com/sarangbhagwat/nskinetics

Contributing
------------
For guidelines on how to contribute, visit:

    [link to be added]


License information
-------------------

See ``LICENSE.txt`` for information on the terms & conditions for usage
of this software, and a DISCLAIMER OF ALL WARRANTIES.

Although not required by the NSKinetics license, if it is convenient for you,
please cite NSKinetics if used in your work. Please also consider contributing
any changes you make back, and benefit the community.


About the authors
-----------------

NSKinetics was created and developed by `Sarang S. Bhagwat <https://github.com/sarangbhagwat>`__ as part of the `Scown Group <https://cscown.com/>`__ and the `Energy & Biosciences Institute <https://energybiosciencesinstitute.org/>`__ at the `University of California, Berkeley (UC Berkeley) <https://www.berkeley.edu/>`__. 


References
----------
.. [1] ` To be added <link to be added>`__.


