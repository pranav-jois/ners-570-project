#!/usr/bin/env bash
#
## md_sim density sweep on Great Lakes: one Slurm array task per density.
#
# Every run is mips_rho055_fa2.txt with only rho changed:
#   N = 2500, Pe = 20 (F_a = 2), D_r = 0.1, sigma = epsilon = gamma = 1,
#   dt = 0.001, 200000 steps, a frame every 1000 steps, seed = 1.
#
#   task  rho    phi = pi rho / 4   box side L = sqrt(N / rho)
#     0   0.20   0.157              111.80
#     1   0.30   0.236               91.29
#     2   0.35   0.275               84.52
#     3   0.40   0.314               79.06
#     4   0.45   0.353               74.54
#     5   0.50   0.393               70.71
#     6   0.55   0.432               67.42
#     7   0.60   0.471               64.55
#     8   0.70   0.550               59.76
#     9   0.80   0.628               55.90
#    10   0.90   0.707               52.70
# rho = 0.90 is the top of the sweep: md_sim starts from a square grid, and
# much above ~0.9 that start does not hold up (rho = 0.99 and 1.00 crash).
#
## Submit, from examples/ on a login node (after building md_sim, see README.txt):
#   module load gcc cmake
#   mkdir -p ../production_runs/density_sweep     # Slurm needs the log folder to exist
#   sbatch density_sweep.sbatch                   # all 11 densities
#   sbatch --array=1,6 density_sweep.sbatch       # only some (task numbers above)
#   squeue --me
#
## Output, in production_runs/density_sweep/:
#   params/mips_rho020_fa2.txt ...                the generated parameter files
#   md_sim_rho020/ ... md_sim_rho090/             one run folder each (xyz/, gsd/, lammps/,
#                                                 params.txt, run_info.txt, <run>.out)
#   slurm-md_sim_sweep-<job id>_<task>.out        Slurm's log, ends with check_run.sh's result
# A task stops with an error if its run folder already exists; delete it to rerun.

#SBATCH --job-name=md_sim_sweep
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --array=0-10
#SBATCH --output=../production_runs/density_sweep/slurm-%x-%A_%a.out

set -euo pipefail

RHOS=(0.20 0.30 0.35 0.40 0.45 0.50 0.55 0.60 0.70 0.80 0.90)

# example_sim.sh finds the repo from the folder the job was submitted from
EXAMPLES_DIR="${SLURM_SUBMIT_DIR:?run this with sbatch, from examples/}"
if [[ ! -f "${EXAMPLES_DIR}/example_sim.sh" ]]; then
    echo "error: submit from examples/ (no example_sim.sh in ${EXAMPLES_DIR})" >&2
    exit 1
fi

TASK="${SLURM_ARRAY_TASK_ID:?not an array task}"
if (( TASK < 0 || TASK >= ${#RHOS[@]} )); then
    echo "error: array task ${TASK} has no density (0-$(( ${#RHOS[@]} - 1 )))" >&2
    exit 1
fi
RHO="${RHOS[${TASK}]}"
TAG="rho${RHO/./}"                         # 0.20 -> rho020, 0.90 -> rho090
RUN_NAME="md_sim_${TAG}"

TEMPLATE="${TEMPLATE:-${EXAMPLES_DIR}/mips_rho055_fa2.txt}"
export RUNS_DIR="$(cd "${EXAMPLES_DIR}/.." && pwd)/production_runs/density_sweep"
PARAMS_DIR="${RUNS_DIR}/params"
PARAMS="${PARAMS_DIR}/mips_${TAG}_fa2.txt"
mkdir -p "${PARAMS_DIR}"

# the template with only its rho line replaced
sed -E "s/^rho[[:space:]]*=.*/rho = ${RHO}           # density sweep, array task ${TASK}/" \
    "${TEMPLATE}" > "${PARAMS}"
if ! grep -Eq "^rho = ${RHO}[[:space:]]" "${PARAMS}"; then
    echo "error: could not set rho = ${RHO} in ${PARAMS}" >&2
    exit 1
fi

module load gcc 2>/dev/null || true        # C++ runtime md_sim was built against

echo ">> task ${TASK}: rho = ${RHO}, run ${RUN_NAME}, job ${SLURM_ARRAY_JOB_ID:-?}_${TASK} on $(hostname)"
bash "${EXAMPLES_DIR}/example_sim.sh" "${PARAMS}" "${RUN_NAME}"

echo ">> checking the trajectory"
bash "${EXAMPLES_DIR}/check_run.sh" "${RUNS_DIR}/${RUN_NAME}"
