Credits
=======

This project was developed for NERS 570 (Scientific Computing).

AI acknowledgement
------------------

AI was used in a limited, supporting role. The scientific design and core
implementation were done by the team: the active-matter model, the WCA force
and Euler--Maruyama integrator, the cell-list neighbor search, the MPI/OpenMP
parallelization plan, the CMake/CTest build system and the structural
analysis.

Anthropic's Claude helped expand the visualization tool
(``tools/render_frame.py``): support for all three trajectory formats,
shading by any per-particle quantity, arrow overlays, batch rendering for
movies and the ``--list`` option. It fixed a bug caught by a unit test (a
quantity constant up to round-off, such as :math:`|\mathbf{F}_a|` on macOS,
was drawn in more than one shade), helped set up the MIPS validation run
(checking the HOOMD script against ``md_sim`` and drafting
``examples/mips_rho055_fa2.txt``, ``examples/render_mips.sh`` and the MIPS
documentation), and helped write this documentation from the project README.
Later it switched ``examples/tpcf_run.sh`` from the Python ``tpcf.py`` to
``md_tpcf`` and updated the documentation for the two-point correlation
function, OpenMP, micro-benchmark and scaling work.
The team reviewed the generated code, which is covered by the unit tests, and
chose the comparison case and its physical parameters. AI was not used to
produce the simulation physics or the parallel algorithms, and the validation
results come from the team's own simulation code.
