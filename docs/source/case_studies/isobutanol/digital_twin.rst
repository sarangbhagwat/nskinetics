.. _isobutanol-digital-twin:

3D digital twin
===============

An interactive 3D model of the biorefinery for teaching. Every unit and
stream of the flowsheet is drawn to its simulated size and connected as in
the BioSTEAM model, and every number shown is read from a converged
simulation of ``nskinetics.biorefineries.isobutanol``. The fermentation lab
runs the same *S. cerevisiae* fed-batch model live in the browser.

.. raw:: html

   <div style="margin:1.5rem auto;">
     <iframe src="../../_static/digital_twin.html"
             title="Isobutanol plant digital twin"
             loading="lazy" allow="fullscreen"
             style="width:100%;height:820px;border:1px solid rgba(128,128,128,0.25);border-radius:10px;display:block;"></iframe>
     <p style="text-align:center;font-size:0.85rem;margin-top:0.4rem;opacity:0.8;">
       The twin needs room:
       <a href="../../_static/digital_twin.html" target="_blank" rel="noopener">open it in its own tab</a>.
     </p>
   </div>

The page is one self-contained HTML file
(``docs/source/_static/digital_twin.html``). It makes no network request, so
it also runs offline from a downloaded copy, which suits a classroom without
reliable internet.

What it contains
----------------

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Workspace
     - What a student does there
   * - Explore
     - Orbits the plant, clicks any of the 118 units or 192 streams, and
       reads its mass balance, heat and power duties, design results, cost
       and an explanation of how the equipment works. Cutaways show trays,
       packing, tube bundles and the liquid level in the fermentors.
       Overlays colour the plant by temperature, pressure, flow, phase,
       composition, installed cost, heat duty or power.
   * - Tours
     - Follows one of eight guided tours (the whole plant, the fed-batch
       fermentor, the ethanol train, isobutanol recovery across the
       heteroazeotrope, energy, water and co-products, economics, control
       and safety), each stop with live numbers and a check question.
   * - Fermentation lab
     - Changes the feeding strategy, aeration or a strain parameter and
       watches titer, rate and yield respond; plays the batch into the 3D
       fermentor; sees what the batch time does to the fermentor battery
       and, for feeding changes, to the plant's selling price.
   * - Distillation lab
     - Reads the McCabe–Thiele construction BioSTEAM solved for each column,
       then changes reflux ratio, purities or feed condition; sees why
       distillation stops at the ethanol–water azeotrope and how the
       decanter splits the isobutanol–water heteroazeotrope.
   * - Exercises
     - Solves 43 numeric and multiple-choice problems with data read from
       the twin. Answers are checked against the active scenario, with hints
       and worked solutions.
   * - Economics
     - Breaks down installed cost, operating cost and revenue, and tests the
       sensitivity of the minimum selling price to prices and TEA settings.
   * - Streams, Glossary
     - The full stream table (copy as CSV) and definitions of 123 terms
       (searchable).

All ten scenarios (:ref:`isobutanol-demonstration`) are included and can be
compared side by side: the equipment resizes, the isobutanol purification
units switch on, and the indicators in the top bar update.

Using it in a course
--------------------

The content is tagged by course: material and energy balances,
thermodynamics, transport and unit operations, separations, reaction and
biochemical engineering, process control and safety, and process design and
economics.

- **Link to a starting point.** A link ending in ``#tour-<id>``,
  ``#exercise-<id>`` or ``#glossary-<id>`` opens that item directly, for
  example ``digital_twin.html#tour-inside-the-fermentor``. The Exercises
  workspace copies these links.
- **Assign exercises.** The answer to a numeric exercise depends on the
  scenario, so different groups can work on different strains. The
  instructor view in the Exercises workspace lists every answer and worked
  solution for the active scenario and copies them as a table.
- **Demonstrate in class.** Each lab has guided experiments that ask for a
  prediction before they show the result, and a Present mode that fills the
  screen with the charts at a size readable from the back of a room.
- **Offline.** Download ``digital_twin.html`` and open it in a browser.
- **Without 3D.** On a computer whose browser has WebGL disabled, the page
  says so and everything except the 3D view still works: tours run as a
  narrated walkthrough, and the labs, exercises, tables and inspector are
  unchanged.

What the numbers are, and are not
---------------------------------

The twin shows the simulation, with its idealizations. The equipment
explanations, the tours and the About panel point these out where they
matter, because they are teaching points:

- Distillation columns are binary McCabe–Thiele designs and the vent
  scrubber recovers all of the vented alcohol.
- The fermentation trajectories shown for the plant are the kinetic model's
  output. The lab's live runs use a JavaScript port of the same model that
  is tested against RoadRunner. Plant-wide results for a changed feeding
  strategy are read from full flowsheet simulations on a grid of feeding
  settings. Between two grid points with the same plant configuration the
  lab shows a labelled estimate bracketed by the two simulations; it gives
  none across a change in the number of spikes or fermentors, and none when
  a strain parameter is changed.
- The "your design" duties, sizes and actual tray counts in the
  distillation lab are estimates calibrated to the simulated column, and
  are labelled as such.
- Where BioSTEAM books a heat duty twice (the fermentor and the air
  compressor), the twin counts it once and says so.
- The data were exported with the PyPI releases of BioSTEAM, ThermoSTEAM,
  Bioindustrial-Park and hensmith recorded in the About panel.

Rebuilding
----------

The source is in ``docs/_twin_src`` (see its ``README.md``). To regenerate
the data from the flowsheet and rebuild the page:

.. code-block:: bash

   pip install -e ".[isobutanol]" simplesbml      # the kinetic model imports simplesbml, which the extra does not list
   python docs/_twin_src/export_plant_data.py   # about 45 min with the feeding surfaces
   cd docs/_twin_src
   npm install
   npm test
   npm run build                                # writes docs/source/_static/digital_twin.html

The exported data file is committed, so the page can be rebuilt and its
JavaScript tests run with Node.js alone.
