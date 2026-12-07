# Full documentation: docs/ (built and published by .github/workflows/docs.yml)

# Quick example (a few seconds), from examples/:
./example_sim.sh params.txt my_test           # run  -> runs/my_test/
./check_run.sh runs/my_test                   # check frames, N, no NaNs

# Run example that forms mips:
./example_sim.sh mips_rho055_fa2.txt mips_rho055_fa2


# Vizualization
./visualize.sh runs/<name> [step] 			# black-and-white PNGs into runs/<name>/png/
python3 visualize_example.py runs/<name>   	# the same from Python

## Visualization options:
tools/render_frame.py run/xyz/traj.xyz                          # positions, last frame
tools/render_frame.py run/gsd/traj.gsd --step 5000 --color speed --arrows active_force
tools/render_frame.py run/lammps/traj.lammpstrj --color wca_energy --log --arrows force
tools/render_frame.py run/gsd/traj.gsd --all --arrows orientation --unit-arrows --out movie/f_{frame:04d}.png
tools/render_frame.py run/gsd/traj.gsd --list                   # what this file can plot

### creds to Claude for expanding visualization code options.

# MIPS run: rho = 0.55, F_a = 2 (comparison with the HOOMD-blue run in hoomd/)
It takes a few minutes on a laptop (2500 particles, 200000 steps).

1. Build md_sim (Release; once, or after code changes), from the repo root
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build --target md_sim -j

2. Run, from examples/. RUNS_DIR picks the folder (default examples/runs/)
    cd examples
    RUNS_DIR=../production_runs ./example_sim.sh mips_rho055_fa2.txt mips_rho055_fa2
    RUNS_DIR=../production_runs ./example_sim.sh --slurm mips_rho055_fa2.txt mips_rho055_fa2   # on a cluster

3. Check it
    ./check_run.sh ../production_runs/mips_rho055_fa2      # expects 41 frames of 2500

4. Render (PNGs into production_runs/mips_rho055_fa2/png/mips/), at step 200000 by default
    ./render_mips.sh ../production_runs/mips_rho055_fa2                                     # md_sim only
    ./render_mips.sh ../production_runs/mips_rho055_fa2 ../hoomd/workspace/<job>/MIPS.gsd   # + HOOMD
    ./render_mips.sh ../production_runs/mips_rho055_fa2 ../hoomd/workspace/<job>/MIPS.gsd 100000   # another step
    ./render_mips.sh ../production_runs/mips_rho055_fa2 "" 100000                           # another step, md_sim only

Each run folder has params.txt, run_info.txt, <run name>.out (parameters and a
progress line every print_freq steps), xyz/, gsd/, lammps/ and png/.

## Parameters (mips_rho055_fa2.txt) vs. hoomd/
Same: N = 2500, rho = 0.55 (L = 67.42), sigma = epsilon = gamma = mass = 1,
      Pe = 20, D_r = 0.1 -> F_a = Pe D_r gamma sigma = 2, dt = 0.001, seed = 1,
      WCA cutoff 2^(1/6) sigma, overdamped with no translational noise
      (HOOMD's kT = 0.2 is in the statepoint but OverdampedViscous does not use it),
      rotational diffusion only.
D_r stays 0.1, not 1: it sets the persistence length F_a / (gamma D_r) = 20 sigma,
      which is what causes MIPS.
Different on purpose (so compare late frames, and statistics, not particle by particle):
      start   md_sim: grid at rho = 0.55, random directions
              HOOMD : grid at rho = 0.3, all pointing +x; 10000 steps, then compressed
                      to rho = 0.55 over steps 10000-30000
      length  md_sim ends at step 200000 (t = 200); HOOMD at 210000, since its loop
              overshoots runtime = 200000 by one 20000-step chunk
      output  md_sim every 5000 steps, HOOMD every 200 (common steps: multiples of 5000)
      noise   different random number generators, so not the same trajectory
