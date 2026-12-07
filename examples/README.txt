# Runs
./submit.sh params.txt            # run locally
./check_run.sh runs/<name>        # check a finished run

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
Runs go into production_runs/<run name>/ in the repo root (made if needed), not examples/.
It takes a few minutes on a laptop (2500 particles, 210000 steps).

All in one (from anywhere): build, run, check, render
    ./run_mips.sh                                  # -> production_runs/mips_rho055_fa2/
    ./run_mips.sh my_rerun                         # another run name (folders are never overwritten)
    ./run_mips.sh mips_rho055_fa2 hoomd/workspace/<job>/MIPS.gsd   # also render HOOMD, same settings

Or step by step:
1. Build md_sim (Release; once, or after code changes), from the repo root
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build --target md_sim -j

2. Run, from examples/. RUNS_DIR picks the folder (default examples/runs/)
    cd examples
    RUNS_DIR=../production_runs ./submit.sh mips_rho055_fa2.txt mips_rho055_fa2
    RUNS_DIR=../production_runs ./submit.sh --slurm mips_rho055_fa2.txt mips_rho055_fa2   # on a cluster

3. Check it
    ./check_run.sh ../production_runs/mips_rho055_fa2      # expects 106 frames of 2500

4. Render (PNGs into production_runs/mips_rho055_fa2/png/mips/)
    ./render_mips.sh ../production_runs/mips_rho055_fa2                                     # md_sim only
    ./render_mips.sh ../production_runs/mips_rho055_fa2 ../hoomd/workspace/<job>/MIPS.gsd   # + HOOMD
    ./render_mips.sh ../production_runs/mips_rho055_fa2 ../hoomd/workspace/<job>/MIPS.gsd 100000   # another step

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
      length  both end at step 210000 (t = 210); HOOMD's loop overshoots its
              runtime = 200000 by one 20000-step chunk
      output  md_sim every 2000 steps, HOOMD every 200 (common steps: multiples of 2000)
      noise   different random number generators, so not the same trajectory
