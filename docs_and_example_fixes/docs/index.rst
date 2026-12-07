md_sim: Parallel Dry Active Matter Simulations
==============================================

**md_sim** simulates two-dimensional dry active matter: :math:`N` self-propelled
disks that interact only through a purely repulsive potential. Even without
attraction, such systems can separate into a dense cluster and a dilute gas, a
phenomenon called **motility-induced phase separation (MIPS)**. This project
builds a framework to simulate these systems, observe MIPS and analyze the
structure of the phase-separated state.

.. figure:: _static/images/positions_last.png
   :width: 70%
   :align: center
   :alt: 2500 active particles separated into dense clusters and a dilute gas

   MIPS at :math:`\rho = 0.55`, :math:`F_a = 2` after 200000 steps
   (``examples/mips_rho055_fa2.txt``).

Quick start
-----------

.. code-block:: bash

   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
   cmake --build build -j
   ctest --test-dir build --output-on-failure

   cd examples
   ./example_sim.sh params.txt my_test     # 400 particles, 2000 steps: under a second
   ./check_run.sh runs/my_test
   ./visualize.sh runs/my_test             # images in runs/my_test/png/

.. toctree::
   :maxdepth: 2
   :caption: Contents

   science
   layout
   building
   examples
   visualization
   credits
