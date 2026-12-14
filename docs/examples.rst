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

``examples/params.txt`` is a quick example: 400 particles for 200000 steps
with a frame every 1000 steps (201 frames), the same length and output
frequency as the `MIPS validation run`_ but in a small box. The simulation
takes about 20 s, and it is the run CI does on every push. From
``examples/``:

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

On Great Lakes
^^^^^^^^^^^^^^

The ``#SBATCH`` lines at the top of ``example_sim.sh`` set the account
``YOUR_ACCOUNT`` (replace it with your own), partition ``standard``, 1 core, 4 GB and 1 hour. Override
any of them with ``SBATCH_*`` variables (e.g.
``SBATCH_TIMELIMIT=04:00:00 ./example_sim.sh --slurm ...``). From a login
node:

.. code-block:: bash

   module load gcc cmake                       # every login
   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
   cd examples
   RUNS_DIR=../production_runs ./example_sim.sh --slurm mips_rho055_fa2.txt mips_rho055_fa2
   squeue --me

The parameter file, run name and executable are checked before submitting.
The job is named after the run and Slurm's own log goes to
``<RUNS_DIR>/slurm-<run name>-<job id>.out``. For HOOMD, activate the conda
environment and run ``row submit`` in ``hoomd/``; ``hoomd/workflow.toml`` uses
the same account.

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
``md_tpcf`` reads ``xyz/traj.xyz``, so a run you want :math:`\xi(r)` of needs
``xyz`` in ``output_formats``.

MIPS validation run
-------------------

``examples/mips_rho055_fa2.txt`` is the same system as the HOOMD-blue
reference in ``hoomd/``: :math:`N = 2500`, :math:`\rho = 0.55`
(:math:`L = 67.42`), :math:`\mathrm{Pe} = 20`, :math:`D_r = 0.1`, so
:math:`F_a = 2` and a persistence length of :math:`20\sigma`. Both runs end
at step 200000 (:math:`t = 200`) and write a frame every 1000 steps (201
frames, step 0 included), so every md_sim frame has a HOOMD frame at the same
step. The md_sim run takes a few minutes on a laptop.

.. code-block:: bash

   cd examples
   RUNS_DIR=../production_runs ./example_sim.sh mips_rho055_fa2.txt mips_rho055_fa2
   ./check_run.sh ../production_runs/mips_rho055_fa2       # 201 frames of 2500
   ./render_mips.sh ../production_runs/mips_rho055_fa2

HOOMD-blue reference run
^^^^^^^^^^^^^^^^^^^^^^^^

``hoomd/`` is a `signac <https://signac.io>`_ project with one job. It needs
HOOMD-blue, gsd, signac and `row <https://row.readthedocs.io>`_ (all in
``environment.yml``). From ``hoomd/``:

.. code-block:: bash

   cd hoomd
   python init.py            # creates the job in workspace/<job id>/
   row submit                # or: python project.py --action Run <job id>
   signac find               # prints the job id

The job writes ``workspace/<job id>/MIPS.gsd``. ``hoomd/project.py`` logs the
WCA force and energy and the active force per particle under the same names
md_sim uses (``log/particles/wca_force``, ``wca_energy``, ``active_force``),
so every ``render_frame.py`` option works on both files.

Rendering both runs
^^^^^^^^^^^^^^^^^^^

``render_mips.sh <run dir> [HOOMD MIPS.gsd | none] [step]`` draws the same
pictures, with the same color ranges and arrow scales, from both runs. With no
second argument it finds the HOOMD run by itself (``signac find`` in
``hoomd/``, or the only folder in ``hoomd/workspace/``) and draws md_sim only
if there is none yet. Into ``<run dir>/png/mips/``, for ``md_sim`` and
``hoomd``:

* ``<label>_positions_step0.png``, ``..._step50000.png``, ``..._step200000.png``
* at step 200000: ``<label>_orientation.png``, ``<label>_active_force.png``,
  ``<label>_wca_energy.png`` and ``<label>_speed_velocity.png``
  (see :doc:`visualization`)
* ``<label>_movie/``: every 10th frame, for a movie

The third argument moves the last step (any multiple of 1000).

.. list-table:: md_sim forms MIPS from a uniform start
   :widths: 33 33 33

   * - .. image:: _static/images/positions_first.png
     - .. image:: _static/images/positions_step50000.png
     - .. image:: _static/images/positions_last.png
   * - step 0
     - step 50000
     - step 200000

.. list-table:: md_sim and HOOMD-blue
   :header-rows: 1
   :widths: 22 39 39

   * -
     - md_sim (``mips_rho055_fa2.txt``)
     - HOOMD (``hoomd/``)
   * - :math:`N`, :math:`\rho`, :math:`L`
     - 2500, 0.55, 67.42
     - same
   * - :math:`\sigma`, :math:`\epsilon`, :math:`\gamma`, mass
     - 1
     - same
   * - Pe, :math:`D_r`, :math:`F_a`
     - 20, 0.1, 2
     - same
   * - :math:`\delta t`, seed
     - 0.001, 1
     - same
   * - translational noise
     - none
     - none (``kT`` is not used by ``OverdampedViscous``)
   * - start
     - grid at :math:`\rho = 0.55`, random directions
     - grid at :math:`\rho = 0.3`, all along :math:`+x`; compressed to 0.55
       over steps 10000--30000
   * - last step
     - 200000 (:math:`t = 200`)
     - 200000
   * - output
     - every 1000 steps (201 frames)
     - every 1000 steps (201 frames)

The two runs start differently and use different random number generators,
so compare late frames and statistics, not individual particles.

Two-point correlation function
------------------------------

``md_tpcf`` computes :math:`\xi(r)` (see :doc:`science` for the estimator) for
every frame of a finished run:

.. code-block:: bash

   build/MD_sims/app/md_tpcf <run dir> [--rmax R] [--nbins N]   # defaults: R = 6.0, N = 30

It reads ``<run dir>/xyz/traj.xyz`` and writes ``<run dir>/tpcf.txt``: a
header line with the bin centres, then one line per frame::

   # step  xi at r = 0.1000 0.3000 ...
   0 0.123456 -0.250000 ...

The bins are :math:`N` equal bins over :math:`[0, R]`.
``examples/tpcf.py <run dir>`` is the Python reference ``md_tpcf`` was checked
against: the same output, computed from the GSD file, plus a plot in
``<run dir>/png/tpcf.png``.

``examples/tpcf_run.sh`` is a Slurm job for the long MIPS run
(``examples/mips_long.txt``: :math:`N = 40000`, :math:`\rho = 0.55`,
:math:`F_a = 2`, to :math:`t = 200` like the HOOMD reference, a frame every
5000 steps). It builds ``md_sim`` and ``md_tpcf``, runs the simulation on 36
threads in ``examples/runs/mips_long/`` and then ``md_tpcf`` on it. From
``examples/``:

.. code-block:: bash

   sbatch tpcf_run.sh

Scaling and profiling
---------------------

``examples/scaling_test.sh`` is a Slurm job (one node, 36 cores) that runs
``examples/scaling_params.txt`` (:math:`N = 40000`, 5000 steps, almost no
output) on 1, 2, 4, 8, 12, 16, 18, 24, 32 and 36 threads:

* strong scaling: :math:`N = 40000` on every thread count; speedup
  :math:`T_1/T_p` and efficiency :math:`T_1/(pT_p)` go to
  ``examples/strong_speedup.txt``,
* weak scaling: 2500 particles per thread; efficiency :math:`T_1/T_p` goes to
  ``examples/weak_speedup.txt``.

The raw output is in ``examples/scaling_runs_v2/``. ``tools/plot_scaling.py``
reads the two tables and writes the plots into the same folder. From
``examples/``:

.. code-block:: bash

   sbatch scaling_test.sh
   python3 ../tools/plot_scaling.py

``examples/map_profile.sh`` profiles the 36-thread strong scaling run with
Linaro MAP. It builds ``md_sim`` as ``RelWithDebInfo`` in a separate
``build_prof/`` (the same optimization plus ``-g``, so MAP can attribute time
to source lines, and the ``Release`` build used for timing is untouched) and
writes ``examples/map_p4/md_sim_36threads.map``:

.. code-block:: bash

   sbatch map_profile.sh

Density sweep
-------------

``examples/density_sweep.sbatch`` is a Slurm array job: the MIPS run
(``mips_rho055_fa2.txt``) with only :math:`\rho` changed, at 11 densities
from 0.2 to 0.9, one array task each. Its runs, generated parameter files and
Slurm logs go to ``production_runs/density_sweep/``. Set the ``#SBATCH
--account`` line to your own Slurm account first. From ``examples/``:

.. code-block:: bash

   mkdir -p ../production_runs/density_sweep    # Slurm needs the log folder
   sbatch density_sweep.sbatch                  # all 11 densities
   sbatch --array=1,6 density_sweep.sbatch      # only some
