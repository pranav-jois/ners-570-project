# Full documentation: https://pranav-jois.github.io/ners-570-project/
# (source in docs/, built and published by .github/workflows/docs.yml)

# Build md_sim first (Release; once, or after code changes), from the repo root:
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j

# Quick example (400 particles, 200000 steps, about 20 s), from examples/:
./example_sim.sh params.txt my_test           # run  -> runs/my_test/
./check_run.sh runs/my_test                   # check frames (201), N, no NaNs

# Visualization
./visualize.sh runs/<name> [step]             # black-and-white PNGs into runs/<name>/png/
python3 visualize_example.py runs/<name>      # the same from Python

## Visualization options:
tools/render_frame.py run/xyz/traj.xyz                          # positions, last frame
tools/render_frame.py run/gsd/traj.gsd --step 5000 --color speed --arrows active_force
tools/render_frame.py run/lammps/traj.lammpstrj --color wca_energy --log --arrows force
tools/render_frame.py run/gsd/traj.gsd --all --arrows orientation --unit-arrows --out movie/f_{frame:04d}.png
tools/render_frame.py run/gsd/traj.gsd --list                   # what this file can plot

### creds to Claude for expanding visualization code options.

# MIPS run: rho = 0.55, F_a = 2 (comparison with the HOOMD-blue run in hoomd/)
Both runs: 2500 particles, 200000 steps, a frame every 1000 steps (201 frames).
md_sim takes a few minutes on a laptop.

1. Run md_sim, from examples/. RUNS_DIR picks the folder (default examples/runs/)
    cd examples
    RUNS_DIR=../production_runs ./example_sim.sh mips_rho055_fa2.txt mips_rho055_fa2
    RUNS_DIR=../production_runs ./example_sim.sh --slurm mips_rho055_fa2.txt mips_rho055_fa2   # on a cluster

2. Check it
    ./check_run.sh ../production_runs/mips_rho055_fa2      # expects 201 frames of 2500

3. Run HOOMD-blue (needs hoomd, gsd, signac, row; see environment.yml), from hoomd/
    cd ../hoomd
    python init.py                # one job in workspace/<job id>/
    row submit                    # or: python project.py --action Run <job id>
    signac find                   # prints the job id
    cd ../examples

4. Render both with the same settings (PNGs into production_runs/mips_rho055_fa2/png/mips/)
    ./render_mips.sh ../production_runs/mips_rho055_fa2      # finds the HOOMD job with signac find
    ./render_mips.sh ../production_runs/mips_rho055_fa2 ../hoomd/workspace/<job id>/MIPS.gsd   # explicit
    ./render_mips.sh ../production_runs/mips_rho055_fa2 none                                   # md_sim only
    ./render_mips.sh ../production_runs/mips_rho055_fa2 "" 100000                              # end at another step

   For md_sim_ and hoomd_: positions at steps 0, 50000 and 200000; at step
   200000 orientation, active_force, wca_energy and speed_velocity (fixed color
   ranges and arrow scales, so the two compare); every 10th frame in *_movie/.

# Great Lakes (Slurm; class account ners570f26_class, partition standard)
From a login node, in the repo:
    module load gcc cmake                       # every login (or add to ~/.bashrc)
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
    cd examples
    RUNS_DIR=../production_runs ./example_sim.sh --slurm mips_rho055_fa2.txt mips_rho055_fa2
    squeue --me                                 # watch it; Slurm's log is
                                                # ../production_runs/slurm-mips_rho055_fa2-<job id>.out
The #SBATCH lines at the top of example_sim.sh set the account, partition,
1 core, 4 GB and 1 hour (the MIPS run needs a few minutes). Override any of
them with SBATCH_* variables, e.g. SBATCH_TIMELIMIT=04:00:00 ./example_sim.sh --slurm ...
HOOMD: conda activate ners_project, then `row submit` in hoomd/ uses the same
account (hoomd/workflow.toml). Render with a Python that has numpy and
matplotlib (e.g. the same conda environment).

Each run folder has params.txt, run_info.txt, <run name>.out (parameters and a
progress line every print_freq steps), xyz/, gsd/, lammps/ and png/.

## Parameters (mips_rho055_fa2.txt) vs. hoomd/
Same: N = 2500, rho = 0.55 (L = 67.42), sigma = epsilon = gamma = mass = 1,
      Pe = 20, D_r = 0.1 -> F_a = Pe D_r gamma sigma = 2, dt = 0.001, seed = 1,
      WCA cutoff 2^(1/6) sigma, overdamped with no translational noise
      (HOOMD's kT = 0.2 is in the statepoint but OverdampedViscous does not use it),
      rotational diffusion only, last step 200000 (t = 200), a frame every
      1000 steps (so both have the same steps).
D_r stays 0.1, not 1: it sets the persistence length F_a / (gamma D_r) = 20 sigma,
      which is what causes MIPS.
Different on purpose (so compare late frames, and statistics, not particle by particle):
      start   md_sim: grid at rho = 0.55, random directions
              HOOMD : grid at rho = 0.3, all pointing +x; 10000 steps, then compressed
                      to rho = 0.55 over steps 10000-30000
      noise   different random number generators, so not the same trajectory

# Two-point correlation function xi(r) (md_tpcf; needs xyz in output_formats)
    ../build/MD_sims/app/md_tpcf runs/<name> [--rmax 6.0] [--nbins 30]   # -> runs/<name>/tpcf.txt
    python3 tpcf.py runs/<name>                   # Python reference, from the GSD file, plus png/tpcf.png
Long MIPS run (mips_long.txt: N = 40000, to t = 200) on 36 threads, then md_tpcf on it:
    sbatch tpcf_run.sh                            # -> runs/mips_long/

# Scaling and profiling (Great Lakes, one 36-core node; OpenMP threads)
    sbatch scaling_test.sh                        # strong (N = 40000) and weak (2500 per thread) scaling,
                                                  # 1-36 threads -> strong_speedup.txt, weak_speedup.txt
    python3 ../tools/plot_scaling.py              # plots into scaling_runs_v2/
    sbatch map_profile.sh                         # Linaro MAP profile of the 36-thread run -> map_p4/
scaling_params.txt is the parameter file both use.

# Density sweep: the MIPS run at rho = 0.2 ... 0.9 (11 Slurm array tasks; account sglotzer9)
    mkdir -p ../production_runs/density_sweep
    sbatch density_sweep.sbatch                   # or --array=1,6 for only some
