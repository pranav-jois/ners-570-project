# NERS Project

## Parallel Implementation of Dry Active Matter Simulations

**Documentation:** https://pranav-jois.github.io/ners-570-project/ (built from `docs/` and published by `.github/workflows/docs.yml` on every push to `main`)

The objective of this project is to simulate 2D dry active matter systems and perform structural analysis on the resulting collective behavior. Systems of active matter consist of a large number of particles which are individually self-driven. Such systems are inherently out of thermal equilibrium and exhibit a wide range of counterintuitive phenomena. Unlike passively driven particles, self-driven particles interacting with each other under purely repulsive potentials can separate into phases, a phenomenon known as **motility-induced phase separation (MIPS)** [[1]](#references).

In this project, we will design and implement a parallel framework to simulate active matter systems interacting under purely repulsive potentials in order to observe MIPS. Furthermore, we will classify the structure of the phase-separated system to gain insight into the effect of various parameters on MIPS.

---

## Interaction Potential

The project focuses on a system of $N$ particles where the interaction between every pair of particles is governed by a purely repulsive potential. A classic purely repulsive soft-particle potential commonly used in molecular dynamics (MD) simulations is the **Weeks–Chandler–Andersen (WCA)** potential [[2]](#references):

```math
U_{\mathrm{WCA}}(r) =
\begin{cases}
    4\epsilon \left[ \left(\dfrac{\sigma}{r}\right)^{12} - \left(\dfrac{\sigma}{r}\right)^{6} \right] + \epsilon, & r \le 2^{1/6}\sigma, \\[8pt]
    0, & r > 2^{1/6}\sigma,
\end{cases}
```

where $r$ is the distance between two particles, $\sigma$ is analogous to the soft-particle radius, and $\epsilon$ is an energy shift such that the potential energy is zero for a pair of particles separated by $r > 2^{1/6}\sigma$.

The force from this potential is its negative gradient:

$$
\mathbf{F}_{ij} = -\nabla U_{\mathrm{WCA}}(r_{ij})
= \frac{24\epsilon}{r_{ij}} \left[ 2\left(\frac{\sigma}{r_{ij}}\right)^{12} - \left(\frac{\sigma}{r_{ij}}\right)^{6} \right] \hat{\mathbf{r}}_{ij},
\qquad r_{ij} \le 2^{1/6}\sigma .
$$

Because the WCA potential is short-ranged, the computational domain is divided into fixed-size cells. The total force on each particle is computed by considering only contributions from particles in the same cell or in immediately neighboring cells.

---

## Equations of Motion

The particles are modeled as **active Brownian particles (ABPs)** in the overdamped limit, where inertia is neglected and drag balances the applied forces. The only source of randomness is assumed to be the rotational diffusion of each particle's direction of self-propulsion [[3]](#references). The equations of motion for particle $i$ are

$$
\gamma \frac{\mathrm{d} \mathbf{r}_i}{\mathrm{d} t} = \sum_{j \neq i} \mathbf{F}_{ij} + F_a \hat{\mathbf{n}}_i,
\qquad \hat{\mathbf{n}}_i = (\cos\theta_i, \sin\theta_i),
$$

$$
\frac{\mathrm{d} \theta_i}{\mathrm{d} t} = \sqrt{2 D_r}\, \eta_i(t),
$$

where

| Symbol | Meaning |
|---|---|
| $\gamma$ | drag coefficient |
| $F_a$ | magnitude of the active force |
| $D_r$ | rotational diffusion coefficient |
| $\eta_i(t)$ | Gaussian white noise with zero mean and unit variance |

### Time Integration

These equations are integrated with an **Euler–Maruyama** scheme [[4]](#references). Over a timestep $\delta t$, each particle's position and orientation are updated as

$$
\mathbf{r}_i^{n+1} = \mathbf{r}_i^{n} + \frac{\delta t}{\gamma} \left( \sum_{j \neq i} \mathbf{F}_{ij}^{n} + F_a \hat{\mathbf{n}}_i^{n} \right),
$$

$$
\theta_i^{n+1} = \theta_i^{n} + \sqrt{2 D_r\, \delta t}\; \zeta_i^{n},
$$

where $\zeta_i^{n}$ is drawn independently from a standard normal distribution at every step.

---

## Structural Analysis

The resulting particle distribution can be analyzed using clustering techniques such as the **two-point correlation function**, which measures the excess probability of finding two points separated by a given distance:

$$
\xi(\mathbf{r}) = \frac{1}{A} \int \mathrm{d}^2x \, \delta(\mathbf{x})\, \delta(\mathbf{x} + \mathbf{r}),
$$

where $\delta(\mathbf{x})$ is a unitless measure of overdensity and $A = L_x L_y$ is the box area. In practice it is estimated from pair counts in shells $[r_1, r_2)$:

$$
\xi(r) = \frac{DD(r)}{RR(r)} - 1, \qquad RR(r) = \frac{N(N-1)\,\pi\,(r_2^2 - r_1^2)}{L_x L_y},
$$

where $DD$ is the number of ordered particle pairs whose minimum-image separation falls in the shell and $RR$ is the number expected for an ideal gas. In a periodic box $RR$ is exact, so no random catalogue is needed, and $\xi(r) = g(r) - 1$.

`md_tpcf` computes $\xi(r)$ for every frame of a finished run:

```
build/MD_sims/app/md_tpcf <run dir> [--rmax R] [--nbins N]    # defaults: R = 6.0, N = 30
```

It reads `<run dir>/xyz/traj.xyz` (so the run needs `xyz` in `output_formats`) and writes `<run dir>/tpcf.txt`: a header line with the bin centres, then one line per frame, `step xi(r_1) ... xi(r_n)`. `examples/tpcf.py` is the Python reference it was checked against (same output, from the GSD file, plus a plot). `examples/tpcf_run.sh` submits the long MIPS run (`examples/mips_long.txt`, $N = 40000$ to $t = 200$) on 36 threads and then runs `md_tpcf` on it.

---

## Parallelization

With $N$ particles and $k$ cells, the naive serial implementation scales as $O(N^2/k)$. This approach lends itself well to parallelization: the domain decomposition maps naturally onto distributed processes, and communication between nodes is to be handled with **MPI**. The current code is shared-memory parallel: the cell-list WCA force loop, the active forces and the Euler–Maruyama position update are parallelized with **OpenMP** (the angle update stays serial, since it draws from one random number generator) (set the thread count with `OMP_NUM_THREADS`). `examples/scaling_test.sh` runs the strong and weak scaling tests (`examples/scaling_params.txt`, $N = 40000$), `tools/plot_scaling.py` plots them, and `examples/map_profile.sh` profiles the 36-thread run with Linaro MAP. No MPI yet.

---

## Building and testing

Needs a C++20 compiler and CMake 3.10+; Python 3 with `numpy` and `matplotlib` for the visualization and its tests (`environment.yml` has everything, plus HOOMD-blue, gsd and signac for the reference run). From the repo root:

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

`ctest` also runs the micro-benchmarks in `MD_sims/benchmarks/` (labelled `benchmark`), which time the force loops (naive and cell list), the cell-list rebuild, the active forces, velocities, Euler–Maruyama update and a full step, averaged over 20 repetitions for $N$ from 100 to 3200. Run only them with `ctest --test-dir build -L benchmark -V`, or skip them with `-LE benchmark`.

Besides the unit tests of each component, the **free-particle MSD test** checks the dynamics against an exact result: non-interacting active particles swim at $v_0 = F_a/\gamma$ while their direction diffuses with $D_r$, so $\mathrm{MSD}(t) = \frac{2v_0^2}{D_r^2}\left(D_r t - 1 + e^{-D_r t}\right)$. `test_free_particle_msd_unit_test` checks this (and $\langle\cos\Delta\theta\rangle = e^{-D_r t}$) with md_sim's integrator, `test_free_particle_msd` from md_sim's GSD output, and `test_free_particle_msd_hoomd` runs `hoomd/free_particle.py` with the same parameters and compares HOOMD-blue with the exact MSD and with md_sim (skipped if HOOMD-blue is not installed). To see the numbers and a plot of both codes, in the conda environment:

```
python3 tools/free_particle_msd.py build/MD_sims/app/md_sim --hoomd --plot msd.png
```

## Running the example

From `examples/` (400 particles, 200000 steps, a frame every 1000 steps; about 20 s):

```
./example_sim.sh params.txt my_test         # 1. run the sim -> runs/my_test/
./check_run.sh runs/my_test                 # 2. sanity-check: 201 frames, N, no NaNs
./visualize.sh runs/my_test                 # 3. render it -> runs/my_test/png/
python3 visualize_example.py runs/my_test   #    or from Python
```

`example_sim.sh [--slurm] [params file] [run name]` makes `<RUNS_DIR>/<run name>/` (default `examples/runs/`; it never overwrites a run folder), copies the parameter file in as `params.txt`, runs `md_sim` there and logs everything to `<run name>.out`, and writes host, git commit, wall time and exit code to `run_info.txt`. Add `--slurm` to submit the same script with `sbatch`.

### On Great Lakes (Slurm)

`example_sim.sh --slurm` submits the same script with `sbatch`. Its `#SBATCH` lines use the account `YOUR_ACCOUNT` (set your own), partition `standard`, 1 core, 4 GB and 1 hour; override any of them with `SBATCH_*` variables (e.g. `SBATCH_TIMELIMIT=04:00:00`). From a login node:

```
module load gcc cmake                              # every login
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
cd examples
RUNS_DIR=../production_runs ./example_sim.sh --slurm mips_rho055_fa2.txt mips_rho055_fa2
squeue --me
```

It checks the parameter file, run name and executable before submitting. The job is named after the run, Slurm's log goes to `<RUNS_DIR>/slurm-<run name>-<job id>.out` and `md_sim`'s log is in the run folder as usual. For HOOMD, activate the conda environment and run `row submit` in `hoomd/`; `hoomd/workflow.toml` uses the same account.

## MIPS validation run ($\rho = 0.55$, $F_a = 2$)

`examples/mips_rho055_fa2.txt` is the same system as the HOOMD-blue reference run in `hoomd/`. Both run to step 200000 and write a frame every 1000 steps (201 frames), so every `md_sim` frame has a HOOMD frame at the same step.

```
# md_sim (about 2.5 min on one core), from examples/
RUNS_DIR=../production_runs ./example_sim.sh mips_rho055_fa2.txt mips_rho055_fa2
./check_run.sh ../production_runs/mips_rho055_fa2     # 201 frames of 2500

# HOOMD-blue (needs hoomd, gsd, signac, row), from hoomd/
python init.py          # one job in workspace/<job id>/
row submit              # or: python project.py --action Run <job id>
signac find             # prints the job id

# render both with the same settings, from examples/
./render_mips.sh ../production_runs/mips_rho055_fa2                     # finds the HOOMD job itself
./render_mips.sh ../production_runs/mips_rho055_fa2 ../hoomd/workspace/<job id>/MIPS.gsd
./render_mips.sh ../production_runs/mips_rho055_fa2 none                # md_sim only
```

`production_runs/` is ignored by git (~240 MB per run). `render_mips.sh <run> [HOOMD MIPS.gsd | none] [step]` writes into `<run>/png/mips/`, for `md_sim_` and `hoomd_`: positions at steps 0, 50000 and 200000; at step 200000 `orientation`, `active_force`, `wca_energy` and `speed_velocity`, with fixed color ranges and arrow scales so the two runs compare; and every 10th frame in `<label>_movie/`. With no second argument it finds the HOOMD run with `signac find` in `hoomd/` (or the only folder in `hoomd/workspace/`). `hoomd/project.py` logs the WCA force and energy and the active force per particle under the names `md_sim` uses, so all of `render_frame.py` works on both files.

| | md_sim (`mips_rho055_fa2.txt`) | HOOMD (`hoomd/`) |
|---|---|---|
| $N$, $\rho$, box $L$ | 2500, 0.55, 67.42 | same |
| $\sigma$, $\epsilon$, $\gamma$, mass | 1 | same |
| $\mathrm{Pe}$, $D_r$, $F_a$ | 20, 0.1, 2 | same |
| $\delta t$, seed | 0.001, 1 | same |
| translational noise | none | none (`kT` is not used by `OverdampedViscous`) |
| start | grid at $\rho = 0.55$, random directions | grid at $\rho = 0.3$, all along $+x$; compressed to 0.55 over steps 10000–30000 |
| last step | 200000 ($t = 200$) | 200000 |
| output | every 1000 steps (201 frames) | every 1000 steps (201 frames) |

$D_r$ stays at 0.1 rather than 1 because it sets the persistence length $F_a/(\gamma D_r) = 20\sigma$ that drives MIPS. The two runs start differently and use different random number generators, so compare late frames and statistics, not individual particles.

## Code layout

The C++ library is in `MD_sims/` (headers in `include/`, sources in `src/`, `app/main.cpp` for the `md_sim` executable, `app/tpcf_main.cpp` for `md_tpcf`, unit tests in `tests/`, micro-benchmarks in `benchmarks/`), the visualization in `tools/`, run scripts and parameter files in `examples/`, the HOOMD-blue reference in `hoomd/` and the Sphinx docs in `docs/`. `docs/framework.puml` is a PlantUML class diagram of the C++ code (`docs/scripts/render_framework.sh` renders it to `docs/_static/images/framework.svg`). CI (`.github/workflows/`): `ci.yml` builds, runs `ctest`, runs, checks and renders the quick example; `style.yml` runs the pre-commit hooks; `docs.yml` builds the docs and publishes them to GitHub Pages.

---

## Output

Set in the parameter file (see `examples/params.txt`):

```
output_dir     = .                 # must exist
output_name    = traj
output_formats = xyz gsd lammps    # any subset
```

Each format is written to its own folder, one frame every `output_freq` steps (plus step 0):

| File | Contents |
|---|---|
| `xyz/traj.xyz` | positions only (extended XYZ; box and step in the comment line) |
| `gsd/traj.gsd` | HOOMD schema (position, orientation, velocity, mass, diameter, moment_inertia) plus `log/particles/*`: tag, theta, momentum, force, wca_force, active_force, wca_energy, kinetic_energy, energy, virial; and `log/*`: time, potential/kinetic/total energy, momentum, net_force, net_wca_force, mean_active_force, polar_order, virial_pressure |
| `lammps/traj.lammpstrj` | columns `id type x y z mux muy muz theta vx vy vz px py pz fx fy fz f_wca_x f_wca_y f_act_x f_act_y f_act pe_wca ke etot virial mass diameter inertia` (`fx, fy` = WCA + active) |
| `lammps/traj.thermo` | one row per frame of the whole-system values above |

The active force magnitude is $F_a = \mathrm{Pe}\, D_r\, \gamma\, \sigma$. Velocities are the overdamped $\mathbf{v} = (\mathbf{F}_{\mathrm{WCA}} + \mathbf{F}_a)/\gamma$; momentum and kinetic energy use `mass`; the moment of inertia is that of a disk, $m\sigma^2/8$. The GSD file is written without external libraries and opens with `gsd.hoomd.open(...)` or OVITO.

`test_output_formats_unit_test` runs short simulations at several (Pe, D_r, γ, σ) and checks that every particle in every frame of the GSD and LAMMPS files has $|\mathbf{F}_a| = \mathrm{Pe}\, D_r\, \gamma\, \sigma$ along $(\cos\theta, \sin\theta)$.

### Visualizing a frame

`tools/render_frame.py` draws one frame (or many) from any of the three files as a black-and-white PNG: disks at their real size with periodic images, optionally shaded by a per-particle quantity (greyscale color bar) and/or with an arrow per particle for a vector quantity. It needs `python3` with `numpy` and `matplotlib`.

```
tools/render_frame.py run/xyz/traj.xyz                                   # positions, last frame
tools/render_frame.py run/gsd/traj.gsd --step 5000 --color speed --arrows active_force
tools/render_frame.py run/lammps/traj.lammpstrj --color wca_energy --log --arrows force
tools/render_frame.py run/gsd/traj.gsd --all --arrows orientation --unit-arrows --out movie/f_{frame:04d}.png
tools/render_frame.py run/gsd/traj.gsd --list                            # what can be plotted
```

- Frames: `--frame K` (negative counts from the end; default last), `--step S`, or `--all [--every K]`.
- `--color`: `speed theta energy wca_energy kinetic_energy virial ...`, a vector name for its magnitude (`force`), or `force_x`/`force_y`. Options: `--log`, `--vmin/--vmax`, `--cmap gray_r|gray`.
- `--arrows`: `orientation velocity force wca_force active_force momentum`. By default the 95th-percentile arrow is 1.5 diameters long and arrows longer than 3 diameters are capped (the key says how many). Use `--arrow-scale X` for a fixed scale when comparing frames, or `--unit-arrows` to show direction only.
- Images go to `png/` next to the `xyz/`, `gsd/` and `lammps/` folders unless `--out` is given.

`examples/visualize.sh <run dir>` renders a set of standard images from a run, and `examples/visualize_example.py` shows the same from Python (`Trajectory`, `Frame`, `render`). `test_render_frame` (run by `ctest` when numpy and matplotlib are installed) also reads the GSD file with this separate Python reader and checks it agrees with the LAMMPS and XYZ files.

---

## References

1. M. E. Cates and J. Tailleur, "Motility-Induced Phase Separation," *Annu. Rev. Condens. Matter Phys.* **6**, 219–244 (2015).
2. J. D. Weeks, D. Chandler, and H. C. Andersen, "Role of Repulsive Forces in Determining the Equilibrium Structure of Simple Liquids," *J. Chem. Phys.* **54**, 5237 (1971).
3. HOOMD-blue documentation, active matter tutorial.
4. G. Maruyama, "Continuous Markov processes and stochastic equations," *Rend. Circ. Mat. Palermo* **4**, 48–90 (1955).

---
## AI acknowlegement

AI was used in a limited, supporting role in this project. The scientific design and core implementation were done by the team members. That covers the active-matter model, the WCA force and Euler–Maruyama integrator, the cell-list neighbor search, the MPI/OpenMP parallelization plan, the CMake/CTest build system and the structural analysis. The main documented use of AI was Anthropic's Claude, which helped expand the options in the visualization tooling (`tools/render_frame.py`). That script turns simulation output into PNG frames. With Claude's help it gained support for all three trajectory formats (XYZ, GSD and LAMMPS dump), shading particles by any per-particle quantity (speed, WCA energy, virial and so on), arrow overlays for vector quantities (orientation, active force, total force), batch rendering of frames for movies, and a `--list` option that shows what a file contains. This contribution is credited in `examples/README.txt`. The team reviewed the generated visualization code, and it is covered by the project's unit test (`tools/test_render_frame.py`). Claude also fixed a bug in `render_frame.py` that a unit test caught: a quantity that is constant up to round-off, such as $|\mathbf{F}_a|$ on macOS, was drawn in more than one shade. It also helped set up the MIPS validation run. It checked the HOOMD script against `md_sim` and drafted `examples/mips_rho055_fa2.txt`, `examples/render_mips.sh` and the MIPS sections of this README and `examples/README.txt`. The team chose the comparison case and its physical parameters. In the final edits Claude also set both runs to the same length and output frequency, extended `render_mips.sh` to draw the same figures from both runs, updated `docs/framework.puml` to match the headers, added the docs workflow and brought this README up to date. Later, Claude switched `examples/tpcf_run.sh` from the Python `tpcf.py` to `md_tpcf` and updated this README and the docs for the two-point correlation function, OpenMP, micro-benchmark and scaling work. AI was not used to produce the simulation physics or the parallel algorithms, and the validation results come from the team's own simulation code.
