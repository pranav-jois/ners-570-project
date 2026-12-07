#!/usr/bin/env bash
#
# Slurm settings for --slurm (University of Michigan Great Lakes). sbatch
# reads these; locally they are ordinary comments. Override any of them on
# the command line through SBATCH_* variables, e.g.
#   SBATCH_ACCOUNT=other_account SBATCH_TIMELIMIT=04:00:00 ./example_sim.sh --slurm ...
#SBATCH --account=ners570f26_class
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00

## Set up and run an md_sim simulation from a parameter file.
#
# Locally:     ./example_sim.sh [params file] [run name]
# Slurm:       ./example_sim.sh --slurm [params file] [run name]
#
#   params file   defaults to params.txt
#   run name      defaults to <params file name>_<date>_<time>
#
## Submit example with:
#   ./example_sim.sh mips_rho055_fa2.txt mips_rho055_fa2
#
## On Great Lakes (account ners570f26_class, partition standard), from examples/:
#   module load gcc cmake          # once per login, then build (see README.txt)
#   RUNS_DIR=../production_runs ./example_sim.sh --slurm mips_rho055_fa2.txt mips_rho055_fa2
#   squeue --me                    # watch the job
# The job is named after the run, and Slurm's own log goes to
# <RUNS_DIR>/slurm-<run name>-<job id>.out (md_sim's log is in the run folder).
# The modules loaded when you submit are passed on to the job (--export=ALL).
#
## What it does:
# 1. Creates <RUNS_DIR>/<run name>/
# 2. Copies the parameter file into it (to document every run's inputs)
# 3. Runs md_sim inside that directory, so the trajectory lands there and
#    everything md_sim prints is logged to <run name>.out

set -euo pipefail

# Under sbatch the script runs from a copy in Slurm's spool directory, so
# use the directory the job was submitted from instead of the script's own.
if [[ -n "${SLURM_JOB_ID:-}" ]]; then
    EXAMPLES_DIR="${SLURM_SUBMIT_DIR}"
else
    EXAMPLES_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
fi
REPO_DIR="$(cd "${EXAMPLES_DIR}/.." && pwd)"
BUILD_DIR="${REPO_DIR}/build"
EXE="${BUILD_DIR}/MD_sims/app/md_sim"

# where runs go: RUNS_DIR if set (relative to where you ran the command),
# else examples/runs/. Made absolute here so it survives sbatch and cd.
if [[ -z "${SLURM_JOB_ID:-}" ]]; then
    RUNS_DIR="${RUNS_DIR:-${EXAMPLES_DIR}/runs}"
    [[ "${RUNS_DIR}" == /* ]] || RUNS_DIR="$(pwd)/${RUNS_DIR}"
    export RUNS_DIR
fi

# slurm: hand this same script to sbatch and exit
if [[ "${1:-}" == "--slurm" ]]; then
    shift
    if ! command -v sbatch >/dev/null 2>&1; then
        echo "error: sbatch not found (are you on a cluster login node?)" >&2
        exit 1
    fi
    # check everything now rather than in the queue: params file, run name,
    # run folder, executable
    SUB_PARAMS="${1:-params.txt}"
    [[ "${SUB_PARAMS}" == /* ]] || SUB_PARAMS="$(pwd)/${SUB_PARAMS}"
    if [[ ! -f "${SUB_PARAMS}" ]]; then
        echo "error: parameter file not found: ${SUB_PARAMS}" >&2
        exit 1
    fi
    SUB_NAME="$(basename "${SUB_PARAMS}")"
    SUB_RUN="${2:-${SUB_NAME%.*}_$(date +%Y%m%d_%H%M%S)}"
    if [[ -e "${RUNS_DIR}/${SUB_RUN}" ]]; then
        echo "error: run directory already exists: ${RUNS_DIR}/${SUB_RUN}" >&2
        exit 1
    fi
    if [[ ! -x "${EXE}" ]]; then
        echo "error: md_sim not found in ${BUILD_DIR}; build it first" >&2
        exit 1
    fi
    mkdir -p "${RUNS_DIR}"
    # submit from examples/, so the job finds this folder as SLURM_SUBMIT_DIR
    cd "${EXAMPLES_DIR}"
    sbatch --export=ALL \
        --job-name="${SUB_RUN}" \
        --output="${RUNS_DIR}/slurm-${SUB_RUN}-%j.out" \
        "${EXAMPLES_DIR}/example_sim.sh" "${SUB_PARAMS}" "${SUB_RUN}"   # passes RUNS_DIR on
    exit 0
fi

## Arguments from params.txt
PARAMS="${1:-params.txt}"
# relative paths are taken relative to where you ran the command
if [[ "${PARAMS}" != /* ]]; then
    if [[ -n "${SLURM_JOB_ID:-}" ]]; then
        PARAMS="${SLURM_SUBMIT_DIR}/${PARAMS}"
    else
        PARAMS="$(pwd)/${PARAMS}"
    fi
fi
if [[ ! -f "${PARAMS}" ]]; then
    echo "error: parameter file not found: ${PARAMS}" >&2
    exit 1
fi

PARAMS_NAME="$(basename "${PARAMS}")"
RUN_NAME="${2:-${PARAMS_NAME%.*}_$(date +%Y%m%d_%H%M%S)}"
RUN_DIR="${RUNS_DIR:-${EXAMPLES_DIR}/runs}/${RUN_NAME}"

if [[ -e "${RUN_DIR}" ]]; then
    echo "error: run directory already exists: ${RUN_DIR}" >&2
    echo "       pick a different run name or delete it first" >&2
    exit 1
fi

## Test if built already
if [[ ! -x "${EXE}" ]]; then
	echo "error: md_sim not found in ${BUILD_DIR}"
	echo "run: cmake -S . -B build -DCMAKE_BUILD_TYPE=Release; cmake --build build --target md_sim -j"
	exit 1
fi

## Set up the run directory (and RUNS_DIR itself if it is new)
mkdir -p "${RUN_DIR}"
cp "${PARAMS}" "${RUN_DIR}/params.txt"

{
    echo "run name   : ${RUN_NAME}"
    echo "params     : ${PARAMS}"
    echo "executable : ${EXE}"
    echo "host       : $(hostname)"
    echo "slurm job  : ${SLURM_JOB_ID:-none}"
    echo "git commit : $(git -C "${REPO_DIR}" rev-parse --short HEAD 2>/dev/null || echo unknown)"
    echo "started    : $(date)"
} > "${RUN_DIR}/run_info.txt"

## Run
echo ">> running in ${RUN_DIR}"
cd "${RUN_DIR}"

START=$(date +%s)
set +e
"${EXE}" params.txt 2>&1 | tee "${RUN_NAME}.out"
STATUS=${PIPESTATUS[0]}
set -e
END=$(date +%s)

{
    echo "finished   : $(date)"
    echo "wall time  : $((END - START)) s"
    echo "exit code  : ${STATUS}"
} >> "${RUN_DIR}/run_info.txt"

if [[ ${STATUS} -ne 0 ]]; then
    echo ">> md_sim failed (exit ${STATUS}); see ${RUN_DIR}/${RUN_NAME}.out" >&2
    exit "${STATUS}"
fi

echo ">> done in $((END - START)) s. Output is in ${RUN_DIR}"
