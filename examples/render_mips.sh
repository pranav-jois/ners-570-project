#!/usr/bin/env bash
## Render the MIPS validation run (rho = 0.55, F_a = 2) and the HOOMD-blue
## reference run with the SAME commands at the SAME steps, so the pictures
## compare one to one.
#
# Usage:   ./render_mips.sh <md_sim run directory> [HOOMD MIPS.gsd | none] [step]
#
#   md_sim run directory   e.g. ../production_runs/mips_rho055_fa2 (made by
#                          example_sim.sh with RUNS_DIR set)
#   HOOMD MIPS.gsd         optional. Left out (or ""), the HOOMD run is found
#                          by itself: `signac find` in hoomd/ gives the job id
#                          (falling back to the only folder in hoomd/workspace/)
#                          and its MIPS.gsd is used if it exists.
#                          "none" draws the md_sim run only.
#   step                   last step to draw; default 200000 (the last frame
#                          of both runs). Both write a frame every 1000 steps,
#                          so any multiple of 1000 works.
#
# Draws, for md_sim (from gsd/traj.gsd) and for HOOMD (from MIPS.gsd):
#   positions at steps 0, 50000 and <step>                  (report Fig. 1)
#     <label>_positions_step<S>.png
#   at <step>, the four pictures of report Fig. 2:
#     <label>_orientation.png     shade theta, unit arrows along the swim direction
#     <label>_active_force.png    shade and arrows of the active force
#     <label>_wca_energy.png      WCA energy (log shade) and WCA force arrows
#     <label>_speed_velocity.png  speed and velocity arrows
#   every 10th frame of positions for a movie: <label>_movie/f_NNNN.png
# with <label> = md_sim or hoomd. Images go to <run directory>/png/mips/.
# The color ranges and arrow scales are fixed (below), so md_sim and HOOMD
# images use the same scale and can be put side by side.
#
# Needs python3 with numpy and matplotlib (signac only for the job lookup).
#
# NOTE: HOOMD starts at rho = 0.3 with every particle along +x, runs 10000
# steps, then compresses to rho = 0.55 over steps 10000-30000; md_sim starts
# at rho = 0.55. Their step-0 pictures differ on purpose; compare late frames.

set -euo pipefail

RUN_DIR="${1:?usage: render_mips.sh <md_sim run directory> [HOOMD MIPS.gsd | none] [step]}"
HOOMD_GSD="${2:-}"
STEP="${3:-200000}"
MID_STEP=50000

EXAMPLES_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "${EXAMPLES_DIR}/.." && pwd)"
TOOLS_DIR="${REPO_DIR}/tools"
RENDER="python3 ${TOOLS_DIR}/render_frame.py --dpi 150"
OUT="${RUN_DIR}/png/mips"

## Fixed scales shared by both runs, set from the md_sim run at step 200000
#  (F_a = 2, gamma = 1: |v| is mostly 0..2.2, |F_wca| 0..2.7,
#  WCA energy per particle 1e-4..0.6)
SPEED_RANGE=(--vmin 0 --vmax 3)
VEL_ARROWS=(--arrow-scale 0.75)       # |v| = 2 -> 1.5 diameters
WCA_RANGE=(--vmin 1e-4 --vmax 1)      # WCA energy per particle, log scale
WCA_ARROWS=(--arrow-scale 0.6)        # |F_wca| = 2.5 -> 1.5 diameters
FA_ARROWS=(--arrow-scale 0.75)        # |F_a| = 2 -> 1.5 diameters

## Find the HOOMD run if it was not given
find_hoomd_gsd() {
    local hdir="${REPO_DIR}/hoomd" ids=""
    if command -v signac >/dev/null 2>&1; then
        # job ids are 32 hex characters; anything else signac prints is noise
        ids=$(cd "${hdir}" && signac find 2>/dev/null | grep -E '^[0-9a-f]{32}$' || true)
    fi
    if [[ -z "${ids}" && -d "${hdir}/workspace" ]]; then
        ids=$(find "${hdir}/workspace" -mindepth 1 -maxdepth 1 -type d \
                   -printf '%f\n' 2>/dev/null || true)
    fi
    local n
    n=$(printf '%s' "${ids}" | grep -c . || true)
    if [[ "${n}" -eq 0 ]]; then
        echo "note: no HOOMD job in ${hdir}/workspace; drawing md_sim only" >&2
        return 0
    fi
    if [[ "${n}" -gt 1 ]]; then
        echo "error: ${n} HOOMD jobs in ${hdir}/workspace; pass the one to use:" >&2
        printf '  %s/workspace/%s/MIPS.gsd\n' "${hdir}" ${ids} >&2
        exit 1
    fi
    local gsd="${hdir}/workspace/${ids}/MIPS.gsd"
    if [[ -f "${gsd}" ]]; then
        echo "HOOMD job ${ids}: ${gsd}" >&2
        echo "${gsd}"
    else
        echo "note: HOOMD job ${ids} has no MIPS.gsd yet (has it been run?);" \
             "drawing md_sim only" >&2
    fi
}

case "${HOOMD_GSD}" in
    none) HOOMD_GSD="" ;;
    "")   HOOMD_GSD="$(find_hoomd_gsd)" ;;
    *)    [[ -f "${HOOMD_GSD}" ]] || { echo "error: no file ${HOOMD_GSD}" >&2; exit 1; } ;;
esac

# does <gsd> have a nonzero <vector> at <step>? (prints yes / no)
has_vector() {
    python3 - "$1" "$2" "$3" "${TOOLS_DIR}" <<'EOF'
import sys
import numpy as np
sys.path.insert(0, sys.argv[4])
from render_frame import Trajectory
t = Trajectory(sys.argv[1])
fr = t.frame(t.index_of_step(int(sys.argv[3])))
v = fr.vectors.get(sys.argv[2])
print("yes" if v is not None and np.any(v != 0) else "no")
EOF
}

# draw <label> <gsd file>: the same pictures from either run
draw() {
    local label="$1" gsd="$2" s
    mkdir -p "${OUT}"

    ## Fig. 1: positions only, at the start, part way and at the end.
    #  Dense clusters next to a dilute gas = MIPS.
    for s in 0 "${MID_STEP}" "${STEP}"; do
        ${RENDER} "${gsd}" --step "${s}" \
            --out "${OUT}/${label}_positions_step${s}.png"
    done

    ## Fig. 2 (a): which way each particle swims: shade by angle, arrows of
    #  equal length. In MIPS the particles on a cluster's edge point inward.
    ${RENDER} "${gsd}" --step "${STEP}" --color theta \
        --arrows orientation --unit-arrows \
        --out "${OUT}/${label}_orientation.png"

    ## Fig. 2 (b): check of the active force: one shade, equal arrows
    #  (|F_a| = Pe D_r gamma sigma = 2 for every particle)
    ${RENDER} "${gsd}" --step "${STEP}" --color active_force \
        --arrows active_force "${FA_ARROWS[@]}" \
        --out "${OUT}/${label}_active_force.png"

    ## Fig. 2 (c): where particles push on each other: WCA energy per
    #  particle (log scale) with WCA force arrows
    ${RENDER} "${gsd}" --step "${STEP}" --color wca_energy --log \
        "${WCA_RANGE[@]}" --arrows wca_force "${WCA_ARROWS[@]}" \
        --out "${OUT}/${label}_wca_energy.png"

    ## Fig. 2 (d): speed with velocity arrows (white = fast). Overdamped,
    #  so v = (F_wca + F_a) / gamma. If a file has no velocity (all zero),
    #  draw the total force instead: the same thing for gamma = 1.
    local v="velocity"
    if [[ "$(has_vector "${gsd}" velocity "${STEP}")" != yes ]]; then
        echo "note: ${gsd} has no velocity at step ${STEP};" \
             "drawing the total force (= gamma v, gamma = 1) instead" >&2
        v="force"
    fi
    local c="speed"
    [[ "${v}" == force ]] && c="force"
    ${RENDER} "${gsd}" --step "${STEP}" --color "${c}" "${SPEED_RANGE[@]}" \
        --cmap gray --arrows "${v}" "${VEL_ARROWS[@]}" \
        --out "${OUT}/${label}_speed_velocity.png"

    ## Every 10th frame of positions for a movie (same size every frame):
    #    ffmpeg -framerate 10 -i <run>/png/mips/<label>_movie/f_%04d.png \
    #           -pix_fmt yuv420p <label>_mips.mp4
    python3 "${TOOLS_DIR}/render_frame.py" "${gsd}" --all --every 10 --dpi 100 \
        --out "${OUT}/${label}_movie/f_{frame:04d}.png" > /dev/null
    echo "${OUT}/${label}_movie/  (every 10th frame)"
}

draw md_sim "${RUN_DIR}/gsd/traj.gsd"

if [[ -n "${HOOMD_GSD}" ]]; then
    draw hoomd "${HOOMD_GSD}"
fi
