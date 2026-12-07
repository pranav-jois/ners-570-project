#!/usr/bin/env bash
## Build md_sim, run the MIPS validation case (rho = 0.55, F_a = 2), check
## the output and render it. Works from any directory.
#
# Usage:   ./run_mips.sh [run name] [HOOMD MIPS.gsd]
#
#   run name        default mips_rho055_fa2 -> production_runs/<run name>/
#                   (must not exist yet; pick another name to rerun).
#                   production_runs/ is made in the repo root if needed.
#   HOOMD MIPS.gsd  optional: also render the HOOMD run with the same settings
#
# See examples/README.txt, "MIPS run", for the parameters.

set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RUN_NAME="${1:-mips_rho055_fa2}"
HOOMD_GSD="${2:-}"

# make a relative HOOMD path absolute before we change directory
if [[ -n "${HOOMD_GSD}" && "${HOOMD_GSD}" != /* ]]; then
    HOOMD_GSD="$(pwd)/${HOOMD_GSD}"
fi

RUNS_DIR="${REPO_DIR}/production_runs"
RUN_DIR="${RUNS_DIR}/${RUN_NAME}"

cd "${REPO_DIR}"

if [[ -e "${RUN_DIR}" ]]; then
    echo "error: production_runs/${RUN_NAME} already exists;" \
         "delete it or give another run name: ./run_mips.sh <run name>" >&2
    exit 1
fi

echo ">> 1/4 building md_sim (Release)"
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target md_sim -j

if [[ ! -d "${RUNS_DIR}" ]]; then
    echo ">> making ${RUNS_DIR}"
    mkdir -p "${RUNS_DIR}"
fi

cd examples

echo ">> 2/4 running ${RUN_NAME} in production_runs/${RUN_NAME}"
RUNS_DIR="${RUNS_DIR}" ./submit.sh mips_rho055_fa2.txt "${RUN_NAME}"

echo ">> 3/4 checking the output"
./check_run.sh "${RUN_DIR}"

echo ">> 4/4 rendering"
if [[ -n "${HOOMD_GSD}" ]]; then
    ./render_mips.sh "${RUN_DIR}" "${HOOMD_GSD}"
else
    ./render_mips.sh "${RUN_DIR}"
fi

echo ">> done: production_runs/${RUN_NAME}/ (log: ${RUN_NAME}.out, images: png/mips/)"
