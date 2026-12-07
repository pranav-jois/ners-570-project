#!/usr/bin/env bash
## Render the MIPS validation run (rho = 0.55, F_a = 2) and, if given, the
## HOOMD-blue reference run, with the SAME settings so the pictures compare.
#
# Usage:   ./render_mips.sh <md_sim run directory> [HOOMD MIPS.gsd] [step]
#
#   md_sim run directory   e.g. production_runs/mips_rho055_fa2 (made by
#                          example_sim.sh with RUNS_DIR set)
#   HOOMD MIPS.gsd         optional: hoomd/workspace/<job id>/MIPS.gsd
#   step                   timestep to draw; default 200000 (md_sim's last
#                          frame). md_sim writes every output_freq = 5000
#                          steps and HOOMD every 200, so use a multiple of
#                          5000. Pass "" as the HOOMD file to set only this.
#
# Images go to <run directory>/png/mips/ (md_sim_*.png and hoomd_*.png).
# Needs python3 with numpy and matplotlib.
#
# NOTE: HOOMD reaches rho = 0.55 only at step 30000 (it starts at rho = 0.3,
# equilibrates 10000 steps, then compresses for 20000), while md_sim starts
# at rho = 0.55. Compare late frames, not early ones.

set -euo pipefail

RUN_DIR="${1:?usage: render_mips.sh <md_sim run directory> [HOOMD MIPS.gsd] [step]}"
HOOMD_GSD="${2:-}"
STEP="${3:-200000}"

EXAMPLES_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RENDER="python3 ${EXAMPLES_DIR}/../tools/render_frame.py"
OUT="${RUN_DIR}/png/mips"
mkdir -p "${OUT}"

# draw <label> <gsd file>: the same three pictures from either run
draw() {
    local label="$1" gsd="$2"

    ## 1. Positions only: dense clusters and a dilute gas = MIPS
    ${RENDER} "${gsd}" --step "${STEP}" \
        --out "${OUT}/${label}_positions_${STEP}.png"

    ## 2. Which way each particle swims: shade by angle, equal-length arrows.
    #     In MIPS the particles on a cluster's edge point into the cluster.
    ${RENDER} "${gsd}" --step "${STEP}" --color theta \
        --arrows orientation --unit-arrows \
        --out "${OUT}/${label}_orientation_${STEP}.png"

    ## 3. Every 10th frame of positions for a movie (same size every frame):
    #       ffmpeg -framerate 10 -i ${OUT}/${label}_movie/f_%04d.png \
    #              -pix_fmt yuv420p ${label}_mips.mp4
    ${RENDER} "${gsd}" --all --every 10 --dpi 100 \
        --out "${OUT}/${label}_movie/f_{frame:04d}.png" > /dev/null
    echo "${OUT}/${label}_movie/  (every 10th frame)"
}

draw md_sim "${RUN_DIR}/gsd/traj.gsd"

if [[ -n "${HOOMD_GSD}" ]]; then
    [[ -f "${HOOMD_GSD}" ]] || { echo "error: no file ${HOOMD_GSD}" >&2; exit 1; }
    draw hoomd "${HOOMD_GSD}"
fi
