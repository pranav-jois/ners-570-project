Example trajectories for visualize_unit_test.py
===============================================

One small trajectory in each output format, written by the real
TrajectoryWriter so they match what md_sim produces:

    xyz/traj.xyz             positions only
    gsd/traj.gsd             HOOMD schema + log/particles/* diagnostics
    lammps/traj.lammpstrj    per-particle diagnostics as columns
    lammps/traj.thermo       whole-system values per frame

All three hold the SAME frames, so the test can check they agree.

Values the test relies on (keep in sync with make_fixtures.cpp):

    N           64 particles, tags 0..63
    box         10 x 10, centered on 0
    frames      3, at steps 0, 100, 200 (dt = 0.002)
    diameter    1.0     mass 1.0
    |F_active|  2.0 for every particle (Pe = 20, D_r = 0.1, gamma = 1, sigma = 1)
    WCA         some neighbours overlap (closest pair 0.98, 0.96, 0.86 in
                frames 0, 1, 2), so WCA forces and energies are non-zero

Regenerate (only needed if an output format changes):

    cmake --build build --target make_visualize_fixtures
    ./build/MD_sims/tests/make_visualize_fixtures MD_sims/tests/data/visualize

The test copies these files to a temporary folder before drawing, so it
never writes images into the repository.
