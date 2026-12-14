Science
=======

Systems of active matter consist of many particles that are each self-driven.
They are inherently out of thermal equilibrium. Unlike passively driven
particles, self-driven particles that interact only through repulsive
potentials can separate into phases: **motility-induced phase separation
(MIPS)** [1]_.

Interaction potential
---------------------

Every pair of particles interacts through the purely repulsive
**Weeks--Chandler--Andersen (WCA)** potential [2]_:

.. math::

   U_{\mathrm{WCA}}(r) =
   \begin{cases}
       4\epsilon \left[ \left(\dfrac{\sigma}{r}\right)^{12}
                      - \left(\dfrac{\sigma}{r}\right)^{6} \right] + \epsilon,
           & r \le 2^{1/6}\sigma, \\[8pt]
       0, & r > 2^{1/6}\sigma,
   \end{cases}

where :math:`r` is the distance between two particles, :math:`\sigma` is the
soft-particle diameter and :math:`\epsilon` shifts the potential to zero at the
cutoff. The pair force is its negative gradient:

.. math::

   \mathbf{F}_{ij} = -\nabla U_{\mathrm{WCA}}(r_{ij})
   = \frac{24\epsilon}{r_{ij}} \left[ 2\left(\frac{\sigma}{r_{ij}}\right)^{12}
     - \left(\frac{\sigma}{r_{ij}}\right)^{6} \right] \hat{\mathbf{r}}_{ij},
   \qquad r_{ij} \le 2^{1/6}\sigma .

Because the potential is short-ranged, the box is divided into cells no smaller
than the cutoff, and only particles in the same or neighboring cells are
checked (a **cell list**).

Equations of motion
-------------------

Particles are **active Brownian particles (ABPs)** in the overdamped limit:
inertia is neglected and drag balances the applied forces. The only noise is
rotational diffusion of each particle's swimming direction [3]_:

.. math::

   \gamma \frac{\mathrm{d} \mathbf{r}_i}{\mathrm{d} t}
     = \sum_{j \neq i} \mathbf{F}_{ij} + F_a \hat{\mathbf{n}}_i,
   \qquad \hat{\mathbf{n}}_i = (\cos\theta_i, \sin\theta_i),

.. math::

   \frac{\mathrm{d} \theta_i}{\mathrm{d} t} = \sqrt{2 D_r}\, \eta_i(t).

=====================  ======================================================
Symbol                 Meaning
=====================  ======================================================
:math:`\gamma`         drag coefficient
:math:`F_a`            active force, :math:`F_a = \mathrm{Pe}\, D_r\, \gamma\, \sigma`
:math:`D_r`            rotational diffusion coefficient
:math:`\eta_i(t)`      Gaussian white noise, zero mean and unit variance
=====================  ======================================================

The persistence length :math:`F_a / (\gamma D_r)` sets how far a particle
swims before turning; it must be long compared with :math:`\sigma` for MIPS
to occur.

Time integration
----------------

The equations are integrated with the **Euler--Maruyama** scheme [4]_. Over a
timestep :math:`\delta t`:

.. math::

   \mathbf{r}_i^{n+1} = \mathbf{r}_i^{n} + \frac{\delta t}{\gamma}
     \left( \sum_{j \neq i} \mathbf{F}_{ij}^{n} + F_a \hat{\mathbf{n}}_i^{n} \right),

.. math::

   \theta_i^{n+1} = \theta_i^{n} + \sqrt{2 D_r\, \delta t}\; \zeta_i^{n},

where :math:`\zeta_i^{n}` is drawn from a standard normal distribution every
step.

Structural analysis
-------------------

The phase-separated structure can be characterized with the **two-point
correlation function**, the excess probability of finding two points a
distance :math:`\mathbf{r}` apart:

.. math::

   \xi(\mathbf{r}) = \frac{1}{A} \int \mathrm{d}^2x \,
     \delta(\mathbf{x})\, \delta(\mathbf{x} + \mathbf{r}),

where :math:`\delta(\mathbf{x})` is the unitless overdensity and
:math:`A = L_x L_y` is the box area. ``md_tpcf`` estimates it from pair counts
in shells :math:`[r_1, r_2)`:

.. math::

   \xi(r) = \frac{DD(r)}{RR(r)} - 1, \qquad
   RR(r) = \frac{N(N-1)\,\pi\,(r_2^2 - r_1^2)}{L_x L_y},

where :math:`DD` is the number of ordered particle pairs whose minimum-image
separation falls in the shell and :math:`RR` is the number expected for an
ideal gas. In a periodic box :math:`RR` is exact, so no random catalogue is
needed, and :math:`\xi(r) = g(r) - 1`: :math:`\xi > 0` where particles are
more likely than in an ideal gas to sit a distance :math:`r` apart, as in
the dense clusters of MIPS, and an empty shell gives :math:`\xi = -1`.

Parallelization
---------------

With :math:`N` particles and :math:`k` cells, the serial cell-list force loop
scales as :math:`O(N^2/k)`. The cell decomposition maps naturally onto
distributed processes, with communication between nodes handled by **MPI**.
The current code is shared-memory parallel instead: the cell-list WCA force
loop, the active forces and the Euler--Maruyama position update use
**OpenMP**. The angle update stays serial, since it draws from one random
number generator. MPI is not implemented yet.

References
----------

.. [1] M. E. Cates and J. Tailleur, "Motility-Induced Phase Separation,"
   *Annu. Rev. Condens. Matter Phys.* **6**, 219--244 (2015).
.. [2] J. D. Weeks, D. Chandler, and H. C. Andersen, "Role of Repulsive Forces
   in Determining the Equilibrium Structure of Simple Liquids,"
   *J. Chem. Phys.* **54**, 5237 (1971).
.. [3] HOOMD-blue documentation, active matter tutorial.
.. [4] G. Maruyama, "Continuous Markov processes and stochastic equations,"
   *Rend. Circ. Mat. Palermo* **4**, 48--90 (1955).
