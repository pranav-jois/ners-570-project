Building and testing
====================

Requirements
------------

* A C++20 compiler (GCC or Clang) and CMake 3.10 or newer
* Optional, for visualization and its tests: Python 3 with ``numpy`` and
  ``matplotlib``

``environment.yml`` describes a conda environment with all of these (plus
HOOMD-blue and gsd for the reference run). It was exported on macOS (Apple
silicon), so on other platforms install the packages by name instead of using
the pinned file.

Configure and build
-------------------

From the repository root:

.. code-block:: bash

   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
   cmake --build build -j

This builds the ``MD_sims`` library, the ``md_sim`` executable
(``build/MD_sims/app/md_sim``), the ``md_tpcf`` executable
(``build/MD_sims/app/md_tpcf``, see :doc:`examples`), every unit test and the
micro-benchmarks. Use ``Release`` for
production runs; leave out ``CMAKE_BUILD_TYPE`` for a debug-friendly build.

To build only the simulation executable:

.. code-block:: bash

   cmake --build build --target md_sim -j

OpenMP
^^^^^^

``md_sim`` is shared-memory parallel with OpenMP: the cell-list WCA force
loop, the active forces and the Euler--Maruyama position update run on all
threads. The angle update stays serial, since it draws from one random number
generator. Set the thread count with ``OMP_NUM_THREADS``; the scaling scripts
also pin threads to cores:

.. code-block:: bash

   export OMP_NUM_THREADS=36 OMP_PROC_BIND=close OMP_PLACES=cores
   build/MD_sims/app/md_sim params.txt

See :doc:`examples` for the scaling tests.

Test
----

.. code-block:: bash

   ctest --test-dir build --output-on-failure

This runs every C++ unit test in ``MD_sims/tests/``. If CMake finds Python 3
with ``numpy`` and ``matplotlib`` at configure time, it also adds the two
visualization tests (``test_render_frame`` and ``test_visualize_unit_test``)
and the two free-particle MSD tests (``test_free_particle_msd`` and
``test_free_particle_msd_hoomd``); otherwise it prints a message and skips
them. ``test_free_particle_msd_hoomd`` also needs HOOMD-blue (the conda
environment) and is reported as skipped without it.

``ctest`` also runs the micro-benchmarks in ``MD_sims/benchmarks/`` (label
``benchmark``). They check nothing; they time the force loops (naive and cell
list), the cell-list rebuild, the active forces, velocities, Euler--Maruyama
update and a full step, averaged over 20 repetitions for :math:`N` from 100 to
3200. Build in ``Release`` for meaningful numbers. Run only them, or skip
them:

.. code-block:: bash

   ctest --test-dir build -L benchmark -V
   ctest --test-dir build -LE benchmark --output-on-failure

Run a single test with ``-R``:

.. code-block:: bash

   ctest --test-dir build -R forces --output-on-failure

The visualization test can also run on its own:

.. code-block:: bash

   python3 MD_sims/tests/visualize_unit_test.py

Free-particle MSD test
^^^^^^^^^^^^^^^^^^^^^^

Without interactions, an active particle swims at :math:`v_0 = F_a/\gamma`
while its direction diffuses with :math:`D_r`, so in 2D

.. math::

   \mathrm{MSD}(t) = \frac{2 v_0^2}{D_r^2}\left(D_r t - 1 + e^{-D_r t}\right),
   \qquad \langle\cos(\theta(t) - \theta(0))\rangle = e^{-D_r t},

ballistic, :math:`(v_0 t)^2`, for :math:`t \ll 1/D_r` and diffusive,
:math:`4 D_\mathrm{eff} t` with :math:`D_\mathrm{eff} = v_0^2/2D_r`, for
:math:`t \gg 1/D_r`. Three tests use this:

* ``test_free_particle_msd_unit_test`` (C++) steps ``active_forces`` and
  ``evolve_particles`` for 1024 particles and checks both formulas at lags of
  0.1 to 5 persistence times, for two sets of :math:`D_r` and :math:`\gamma`.
* ``test_free_particle_msd`` runs ``md_sim`` with ``epsilon = 0``
  (:math:`v_0 = 2`, :math:`D_r = 1`, 20000 steps) and does the same from its
  GSD file.
* ``test_free_particle_msd_hoomd`` also runs ``hoomd/free_particle.py`` with
  the same parameters and checks HOOMD-blue against the exact MSD and
  against ``md_sim``.

To see the numbers and a plot of both codes (from the repo root, in the conda
environment):

.. code-block:: bash

   python3 tools/free_particle_msd.py build/MD_sims/app/md_sim --hoomd --plot msd.png

Style checks
------------

Pre-commit hooks (trailing whitespace, end of file, YAML, large files) run in
CI. To run and auto-fix them locally:

.. code-block:: bash

   ./run_precommit.sh

Building this documentation
---------------------------

.. code-block:: bash

   python3 -m pip install -r docs/requirements.txt
   sphinx-build -W --keep-going -b html docs docs/_build/html

Then open ``docs/_build/html/index.html``. ``-W`` turns warnings into errors,
the same as CI. You only need this to preview changes: every push to ``main``
publishes the docs at https://pranav-jois.github.io/ners-570-project/.

Continuous integration
----------------------

=================================  ===========================================
Workflow                           What it does
=================================  ===========================================
``.github/workflows/ci.yml``       build, ``ctest``, run and check the quick
                                   example (``examples/params.txt``), render it
``.github/workflows/style.yml``    pre-commit hooks
``.github/workflows/docs.yml``     render ``framework.puml``, build these
                                   docs with warnings as errors; on ``main``,
                                   publish them to GitHub Pages
=================================  ===========================================
