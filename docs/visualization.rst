Visualization
=============

``tools/render_frame.py`` draws frames from any of the three output files as
black-and-white PNGs: each particle is a disk of its real diameter (with
periodic images across the box edges), optionally **shaded** by a
per-particle quantity and/or with an **arrow** per particle for a vector
quantity. It needs Python 3 with ``numpy`` and ``matplotlib``, and also reads
HOOMD's own GSD files.

Every image on this page comes from the MIPS validation run
(:doc:`examples`) at step 200000.

What can be plotted
-------------------

.. code-block:: console

   $ tools/render_frame.py run/gsd/traj.gsd --list
   run/gsd/traj.gsd: gsd, 201 frames, steps 0..200000, N = 2500, box 67.42 x 67.42
     --color : diameter energy kinetic_energy mass speed tag theta virial wca_energy active_force force momentum orientation velocity wca_force
     --arrows: active_force force momentum orientation velocity wca_force

The ``.xyz`` file has positions only; the ``.gsd`` and ``.lammpstrj`` files
have everything.

Options
-------

=========================  ===================================================
Option                     Effect
=========================  ===================================================
``--frame K``              frame index; negative counts from the end
                           (default ``-1``, the last frame)
``--step S``               frame by timestep
``--all [--every K]``      every (K-th) frame, e.g. for a movie
``--color Q``              shade disks by a scalar (``speed``, ``theta``,
                           ``wca_energy``, ``virial`` ...), a vector's
                           magnitude (``force``) or one component
                           (``force_x``)
``--log``                  log color scale
``--vmin/--vmax``          fix the color range (to compare frames)
``--cmap gray_r|gray``     ``gray_r`` (default) makes high values dark
``--arrows V``             one arrow per particle: ``orientation``,
                           ``velocity``, ``force``, ``wca_force``,
                           ``active_force``, ``momentum``
``--unit-arrows``          all arrows the same length (direction only)
``--arrow-scale X``        fixed arrow length per unit (default: the
                           95th-percentile arrow is 1.5 diameters, longer
                           than 3 are capped)
``--out PNG``              output file; may contain ``{step}`` or
                           ``{frame}``. Default: ``png/`` next to the
                           ``xyz/``, ``gsd/``, ``lammps/`` folders
``--dpi``, ``--width``     image resolution and size
``--title``                title text (``''`` for none)
=========================  ===================================================

Run ``tools/render_frame.py --help`` for the full list.

Examples
--------

Positions only
^^^^^^^^^^^^^^

.. code-block:: bash

   tools/render_frame.py run/xyz/traj.xyz

.. image:: _static/images/positions_last.png
   :width: 70%
   :align: center

Swimming direction
^^^^^^^^^^^^^^^^^^

Shade by angle :math:`\theta`, equal-length arrows along
:math:`\hat{\mathbf{n}}`. Particles on a cluster's edge point into the
cluster.

.. code-block:: bash

   tools/render_frame.py run/gsd/traj.gsd --color theta --arrows orientation --unit-arrows

.. image:: _static/images/orientation.png
   :width: 70%
   :align: center

Active force check
^^^^^^^^^^^^^^^^^^

Every disk should have the same shade and every arrow the same length, since
:math:`|\mathbf{F}_a| = \mathrm{Pe}\, D_r\, \gamma\, \sigma` for all particles.

.. code-block:: bash

   tools/render_frame.py run/gsd/traj.gsd --color active_force --arrows active_force

.. image:: _static/images/active_force.png
   :width: 70%
   :align: center

WCA energy and force
^^^^^^^^^^^^^^^^^^^^

Where particles push on each other. The energy spans many decades, so use a
log scale. Particles in the dense clusters are dark (high energy); isolated
particles in the gas are white.

.. code-block:: bash

   tools/render_frame.py run/gsd/traj.gsd --color wca_energy --log --arrows wca_force

.. image:: _static/images/wca_energy.png
   :width: 70%
   :align: center

Speed and velocity
^^^^^^^^^^^^^^^^^^

From the LAMMPS dump, with ``--cmap gray`` so fast particles are light.
Particles in the gas move at the free swim speed :math:`F_a/\gamma`; those
jammed in a cluster are slowed down.

.. code-block:: bash

   tools/render_frame.py run/lammps/traj.lammpstrj --color speed --arrows velocity --cmap gray

.. image:: _static/images/speed_velocity.png
   :width: 70%
   :align: center

Movies
^^^^^^

Render every 10th frame with a fixed color range and arrow scale, then join
them with ``ffmpeg``:

.. code-block:: bash

   tools/render_frame.py run/gsd/traj.gsd --all --every 10 \
       --color speed --vmin 0 --vmax 5 \
       --arrows active_force --arrow-scale 0.5 --dpi 100 \
       --out movie/frame_{frame:04d}.png
   ffmpeg -framerate 10 -i movie/frame_%04d.png -pix_fmt yuv420p movie.mp4

Scripts
-------

``examples/visualize.sh <run dir> [step]``
   Renders all of the above (and ``--list`` for each file) into
   ``<run dir>/png/``. Each command in it is a stand-alone example to copy.

``examples/render_mips.sh <run dir> [HOOMD MIPS.gsd | none] [step]``
   For the MIPS run and the HOOMD-blue run (found with ``signac find`` if not
   given): positions at steps 0, 50000 and 200000, the four pictures above
   (orientation, active force, WCA energy, speed) at step 200000 with fixed
   color ranges and arrow scales, and movie frames, into
   ``<run dir>/png/mips/`` (see :doc:`examples`).

From Python
-----------

The command-line tool wraps three objects you can use directly, e.g. in a
Jupyter notebook. ``examples/visualize_example.py`` is a complete example.

.. code-block:: python

   import sys
   sys.path.insert(0, "tools")
   from render_frame import Trajectory, render

   traj = Trajectory("run/gsd/traj.gsd")       # .gsd, .lammpstrj or .xyz
   frame = traj.frame(-1)                       # or traj.frame(traj.index_of_step(5000))

   speed, _ = frame.scalar("speed")             # numpy arrays, shape (N,)
   fa = frame.vector("active_force")            # shape (N, 2)

   render(frame, "speed.png", color="speed", arrows="velocity")

   # your own per-particle values work too
   import numpy as np
   frame.scalars["distance_from_center"] = np.hypot(*frame.pos.T)
   render(frame, "custom.png", color="distance_from_center")
