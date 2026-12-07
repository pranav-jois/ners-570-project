#!/usr/bin/env bash
## Build md_sim, run the MIPS validation case (rho = 0.55, F_a = 2), check
## the output and render it. Works from any directory.
#
# Usage:   ./run_mips.sh [run name] [HOOMD MIPS.gsd]
#
#   run name        default mips_rho055_fa2 -> examples/runs/<run name>/
#                   (must not exist yet; pick another name to rerun)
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

cd "${REPO_DIR}"

if [[ -e "examples/runs/${RUN_NAME}" ]]; then
    echo "error: examples/runs/${RUN_NAME} already exists;" \
         "delete it or give another run name: ./run_mips.sh <run name>" >&2
    exit 1
fi

echo ">> 1/4 building md_sim (Release)"
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target md_sim -j

cd examples

echo ">> 2/4 running ${RUN_NAME}"
./submit.sh mips_rho055_fa2.txt "${RUN_NAME}"

echo ">> 3/4 checking the output"
./check_run.sh "runs/${RUN_NAME}"

echo ">> 4/4 rendering"
if [[ -n "${HOOMD_GSD}" ]]; then
    ./render_mips.sh "runs/${RUN_NAME}" "${HOOMD_GSD}"
else
    ./render_mips.sh "runs/${RUN_NAME}"
fi

echo ">> done: images in examples/runs/${RUN_NAME}/png/mips/"
