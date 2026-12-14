Repository layout
=================

.. code-block:: text

   .
   ├── CMakeLists.txt          top-level build: C++20, CTest, adds MD_sims/
   ├── cmake/                  CMake helpers
   ├── MD_sims/                the C++ library, executable and tests
   │   ├── include/            headers (one per component, below)
   │   ├── src/                implementations (same names as the headers)
   │   ├── app/                main.cpp -> md_sim, tpcf_main.cpp -> md_tpcf
   │   ├── benchmarks/         micro-benchmarks (ctest -L benchmark)
   │   └── tests/              unit tests and their example data
   ├── tools/                  Python visualization (render_frame.py), MSD test
   ├── examples/               scripts and parameter files for running md_sim
   ├── hoomd/                  HOOMD-blue reference simulation (for validation)
   ├── docs/                   this documentation (Sphinx)
   ├── .github/workflows/      CI: build + test, style, docs
   ├── environment.yml         conda environment (compilers, Python, HOOMD, gsd)
   └── run_precommit.sh        run the pre-commit style checks locally

C++ library (``MD_sims/``)
--------------------------

Each component has a header in ``MD_sims/include/`` and an implementation with
the same name in ``MD_sims/src/``. Everything lives in the ``md`` namespace.

=========================  ===================================================
File                       Contents
=========================  ===================================================
``params``                 ``SimParams``: every input parameter with its
                           default, read from a ``key = value`` file;
                           box length and :math:`F_a` derived from them
``box``                    ``Box``: periodic 2D box, wrapping and
                           minimum-image vectors
``particles.hpp``          ``ParticleData``: per-particle arrays (positions,
                           angle, WCA/active forces, velocity, energy,
                           virial, tag)
``initialize``             places :math:`N` particles on a grid filling the
                           box, with random swimming directions
``wca``                    WCA cutoff, potential and force magnitude
``cell_list``              ``CellList``: bins particles into cells of at
                           least the cutoff size
``forces``                 WCA forces via the cell list (and a naive
                           :math:`O(N^2)` version for testing), active
                           forces and overdamped velocities
``integrate``              one Euler--Maruyama step for positions and angles
``observables``            whole-system values per frame (energies,
                           momentum, net force, polar order, virial pressure)
``simulation``             ``Simulation``: owns everything above; ``run()``
                           is the time loop
``traj_format``            the output format names (``xyz gsd lammps``)
``trajectory_writer``      writes each frame in every requested format
``gsd_file``               dependency-free writer for the GSD 2.0 binary
                           format
``tpcf``                   two-point correlation function: minimum-image
                           distances, bin edges, pair counts,
                           :math:`\xi = DD/RR - 1` and the ``tpcf.txt``
                           writer
``xyz_reader``             reads XYZ trajectory frames (step, box,
                           positions) back in, as written by
                           ``trajectory_writer``
``app/main.cpp``           ``md_sim <parameter file>``
``app/tpcf_main.cpp``      ``md_tpcf <run dir> [--rmax R] [--nbins N]``:
                           :math:`\xi(r)` of every frame of ``traj.xyz``,
                           written to ``tpcf.txt``
``benchmarks/``            micro-benchmarks, averaged over 20 repetitions
                           for :math:`N` from 100 to 3200: naive vs.
                           cell-list WCA forces and cell-list rebuild
                           (``forces_bench``); active forces, velocities,
                           Euler--Maruyama update and a full step
                           (``integrate_bench``)
=========================  ===================================================

``docs/framework.puml`` is a PlantUML class diagram of how these pieces fit
together (``docs/scripts/render_framework.sh`` renders it; the docs workflow
does this on every build):

.. figure:: _static/images/framework.svg
   :width: 100%
   :alt: Class diagram of the md_sim C++ code

   ``Simulation`` owns the parameters, box, particles, cell list and
   trajectory writer; free functions compute forces, integrate and write
   whole-system values.

Tests (``MD_sims/tests/``)
--------------------------

=====================================  =========================================
File                                   Checks
=====================================  =========================================
``wca_unit_test.cpp``                  potential, force and cutoff values
``params_unit_test.cpp``               parameter file parsing and error messages
``box_unit_test.cpp``                  periodic wrapping and minimum image
``cell_list_unit_test.cpp``            cell binning
``forces_unit_test.cpp``               cell-list forces against the naive loop
``initialize_unit_test.cpp``           grid placement and density limits
``simulation_unit_test.cpp``           the full time loop
``trajectory_writer_unit_test.cpp``    the file writers
``output_formats_unit_test.cpp``       :math:`|\mathbf{F}_a| = \mathrm{Pe}\,D_r\,\gamma\,\sigma`
                                       in every frame of the GSD and LAMMPS files
``free_particle_msd_unit_test.cpp``    MSD and :math:`\langle\cos\Delta\theta\rangle`
                                       of free active particles against the
                                       exact results (two parameter sets)
``tpcf_unit_test.cpp``                 minimum-image distances in a non-square
                                       box, bin edges, pair counts (periodic
                                       wrap, edge cases, pairs beyond
                                       :math:`r_{\max}` dropped) and
                                       :math:`\xi(r)` against an ideal gas
                                       (:math:`\xi = 0`), hand-computed values
                                       and empty bins (:math:`\xi = -1`)
``visualize_unit_test.py``             ``render_frame.py`` on the small
                                       trajectories in ``data/visualize/``
``tools/test_render_frame.py``         runs ``md_sim`` and checks the three
                                       output formats agree
``tools/free_particle_msd.py``         free-particle MSD from ``md_sim``'s GSD
                                       file, and with ``--hoomd`` from
                                       HOOMD-blue's, against the exact result
=====================================  =========================================

Examples and tools
------------------

==================================  ===========================================
File                                Purpose
==================================  ===========================================
``examples/example_sim.sh``         set up a run folder and run ``md_sim``
                                    (locally or with ``--slurm``)
``examples/check_run.sh``           sanity-check a finished run
``examples/params.txt``             quick example parameters (about 20 s)
``examples/mips_rho055_fa2.txt``    parameter file for the MIPS validation run
``examples/visualize.sh``           render a standard set of images of a run
``examples/visualize_example.py``   the same from Python
``examples/render_mips.sh``         render the MIPS run (and the HOOMD run)
                                    with identical settings
``examples/density_sweep.sbatch``   Slurm array job: the MIPS run at 11
                                    densities, :math:`\rho` = 0.2--0.9
``examples/scaling_params.txt``     parameter file for the scaling tests
                                    (:math:`N = 40000`, 5000 steps, almost no
                                    output)
``examples/scaling_test.sh``        run the strong and weak scaling tests
``examples/map_profile.sh``         Linaro MAP profile of the 36-thread strong
                                    scaling run (``RelWithDebInfo`` build)
``examples/mips_long.txt``          parameter file for the long MIPS run
                                    (:math:`N = 40000`, to :math:`t = 200`)
``examples/tpcf_run.sh``            the long MIPS run on 36 threads, then
                                    :math:`\xi(r)` of every frame with
                                    ``md_tpcf``
``examples/tpcf.py``                Python :math:`\xi(r)` from a run's GSD
                                    file; the reference ``md_tpcf`` was
                                    checked against
``tools/plot_scaling.py``           strong and weak scaling plots
``tools/render_frame.py``           render frames from ``.xyz``, ``.gsd`` or
                                    ``.lammpstrj`` files
``tools/free_particle_msd.py``      free-particle MSD test, md_sim vs HOOMD
``hoomd/init.py``                   create the signac state points
``hoomd/project.py``                the HOOMD-blue MIPS simulation
``hoomd/free_particle.py``          HOOMD-blue free active particles (for the
                                    MSD test)
``hoomd/workflow.toml``             row workflow / cluster submission settings
==================================  ===========================================

Documentation (``docs/``)
-------------------------

=================================  ============================================
File                               Purpose
=================================  ============================================
``conf.py``                        Sphinx settings (furo theme, MathJax)
``requirements.txt``               Python packages needed to build the docs
``*.rst``                          the pages
``_static/images/``                example images used in the pages
``scripts/make_figures.sh``        regenerate those images from a run
``scripts/render_framework.sh``    render ``framework.puml`` to SVG
``framework.puml``                 class diagram of the C++ code
=================================  ============================================
