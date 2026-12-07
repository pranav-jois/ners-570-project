Running the examples
====================

``md_sim`` takes a single argument, a parameter file:

.. code-block:: bash

   build/MD_sims/app/md_sim params.txt

The scripts in ``examples/`` wrap this so that every run gets its own folder
with a copy of its inputs and a log. Build ``md_sim`` first
(:doc:`building`).

Run a simulation
----------------

``examples/params.txt`` is a quick example: 400 particles for 2000 steps,
11 frames. The simulation takes under a second and rendering a few seconds.
It is too short to form MIPS (see `MIPS validation run`_ for that), and it is
the run CI does on every push. From ``examples/``:

.. code-block:: bash

   cd examples
   ./example_sim.sh params.txt my_test           # 1. run
   ./check_run.sh runs/my_test                   # 2. sanity check
   ./visualize.sh runs/my_test                   # 3. render images
   python3 visualize_example.py runs/my_test     #    or from Python

``example_sim.sh [--slurm] [params file] [run name]``

* creates ``runs/<run name>/`` (it refuses to overwrite an existing folder),
* copies the parameter file in as ``params.txt``,
* runs ``md_sim`` there, logging everything it prints to ``<run name>.out``,
* records host, git commit, wall time and exit code in ``run_info.txt``.

The run name defaults to ``<params file>_<date>_<time>``. Set ``RUNS_DIR`` to
write somewhere other than ``examples/runs/``, and add ``--slurm`` to submit
the same script with ``sbatch`` on a cluster:

.. code-block:: bash

   RUNS_DIR=../production_runs ./example_sim.sh mips_rho055_fa2.txt mips_rho055_fa2
   RUNS_DIR=../production_runs ./example_sim.sh --slurm mips_rho055_fa2.txt mips_rho055_fa2

``check_run.sh <run dir>`` reads the run's ``params.txt`` and checks that every
requested output file exists, that the LAMMPS trajectory has
``num_timesteps / output_freq + 1`` frames of :math:`N` particles, and that no
coordinate is ``nan`` or ``inf``. It exits non-zero on the first failure, so
it can be used in CI.

A finished run folder looks like::

   runs/my_test/
   ├── params.txt                 copy of the inputs
   ├── run_info.txt               host, commit, start/finish, wall time
   ├── my_test.out                parameters, then "step <n>/<total>" lines
   ├── xyz/traj.xyz
   ├── gsd/traj.gsd
   ├── lammps/traj.lammpstrj
   ├── lammps/traj.thermo
   └── png/                       images from visualize.sh

Parameter file
--------------

One ``key = value`` per line; ``#`` starts a comment. Keys left out keep their
default. An unknown key or a non-positive size is an error.

====================  ====================  ================================================
Key                   Default               Meaning
====================  ====================  ================================================
``N``                 1000                  number of particles
``rho``               0.5                   area density; box side :math:`L = \sqrt{N/\rho}`
``sigma``             1.0                   WCA :math:`\sigma` (particle diameter)
``epsilon``           1.0                   WCA :math:`\epsilon`
``Pe``                1.0                   Péclet number
``D_r``               1.0                   rotational diffusion coefficient
``gamma``             1.0                   drag coefficient
``mass``              1.0                   mass (only for momentum, kinetic energy and moment of inertia)
``dt``                0.001                 timestep
``num_timesteps``     1000                  number of steps
``seed``              1                     random number seed
``output_freq``       1000                  write a frame every this many steps
``print_freq``        5000                  progress line every this many steps (0 = none)
``output_dir``        ``.``                 output folder
``output_name``       ``traj``              file name without extension
``output_formats``    ``xyz gsd lammps``    any subset, space- or comma-separated
====================  ====================  ================================================

The active force is :math:`F_a = \mathrm{Pe}\, D_r\, \gamma\, \sigma`.

Output files
------------

Each format goes into its own sub-folder of ``output_dir``, one frame every
``output_freq`` steps plus step 0.

==========================  ==================================================
File                        Contents
==========================  ==================================================
``xyz/traj.xyz``            positions only (extended XYZ; box and step in
                            the comment line)
``gsd/traj.gsd``            HOOMD schema (position, orientation, velocity,
                            mass, diameter, moment of inertia) plus
                            per-particle diagnostics under
                            ``log/particles/*`` and whole-system values
                            under ``log/*``. Opens with
                            ``gsd.hoomd.open(...)`` or OVITO
``lammps/traj.lammpstrj``   one column per quantity: ``id type x y z``,
                            orientation, ``theta``, velocity, momentum,
                            total/WCA/active forces, energies, virial, mass,
                            diameter, inertia
``lammps/traj.thermo``      one row per frame of whole-system values
                            (energies, momentum, net force, polar order,
                            virial pressure)
==========================  ==================================================

Velocities are the overdamped
:math:`\mathbf{v} = (\mathbf{F}_{\mathrm{WCA}} + \mathbf{F}_a)/\gamma`.

MIPS validation run
-------------------

``examples/mips_rho055_fa2.txt`` is the same system as the HOOMD-blue
reference in ``hoomd/``: :math:`N = 2500`, :math:`\rho = 0.55`
(:math:`L = 67.42`), :math:`\mathrm{Pe} = 20`, :math:`D_r = 0.1`, so
:math:`F_a = 2` and a persistence length of :math:`20\sigma`. It runs 200000
steps and takes a few minutes on a laptop.

.. code-block:: bash

   cd examples
   RUNS_DIR=../production_runs ./example_sim.sh mips_rho055_fa2.txt mips_rho055_fa2
   ./check_run.sh ../production_runs/mips_rho055_fa2
   ./render_mips.sh ../production_runs/mips_rho055_fa2   # step 200000 by default

The run writes 41 frames, one every 5000 steps. To render the HOOMD run with
identical settings, pass its ``MIPS.gsd`` as the second argument; a third
argument picks another step (a multiple of 5000; pass ``""`` as the HOOMD file
to set only the step):

.. code-block:: bash

   ./render_mips.sh ../production_runs/mips_rho055_fa2 ../hoomd/workspace/<job id>/MIPS.gsd
   ./render_mips.sh ../production_runs/mips_rho055_fa2 "" 100000

.. list-table:: The system forms MIPS from a uniform start
   :widths: 33 33 33

   * - .. image:: _static/images/positions_first.png
     - .. image:: _static/images/positions_step50000.png
     - .. image:: _static/images/positions_last.png
   * - step 0
     - step 50000
     - step 200000

The two runs start differently (HOOMD starts at :math:`\rho = 0.3` with all
particles along :math:`+x` and compresses to 0.55 over steps 10000--30000) and
use different random number generators, so compare late frames and
statistics, not individual particles.
