#!/usr/bin/env bash
## Example: render black-and-white PNGs of a finished md_sim run.
#
# Usage:   ./visualize.sh <run directory> [step]
#
#   run directory   e.g. runs/ci_example (made by ./example_sim.sh)
#   step            timestep to draw; default = the last frame
#
# Images go to <run directory>/png/. Every command below is a stand-alone
# example of tools/render_frame.py -- copy whichever you need.
# Run  tools/render_frame.py --help  for every option.
#
# Needs python3 with numpy and matplotlib.

set -euo pipefail

RUN_DIR="${1:?usage: visualize.sh <run directory> [step]}"
STEP="${2:-}"

EXAMPLES_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RENDER="python3 ${EXAMPLES_DIR}/../tools/render_frame.py"

XYZ="${RUN_DIR}/xyz/traj.xyz"
GSD="${RUN_DIR}/gsd/traj.gsd"
LMP="${RUN_DIR}/lammps/traj.lammpstrj"

# pick the frame: a given step, or the last frame (--frame -1)
if [[ -n "${STEP}" ]]; then
    WHICH=(--step "${STEP}")
else
    WHICH=(--frame -1)
fi

## 0. What can be plotted from each file?
for f in "${XYZ}" "${GSD}" "${LMP}"; do
    [[ -f "${f}" ]] && ${RENDER} "${f}" --list
done
echo

## 1. Positions only (works from any of the three files; xyz has nothing else)
[[ -f "${XYZ}" ]] && ${RENDER} "${XYZ}" "${WHICH[@]}"

if [[ -f "${GSD}" ]]; then
    ## 2. Which way is each particle swimming? Shade by angle, arrows of equal
    #     length along the active force (direction only)
    ${RENDER} "${GSD}" "${WHICH[@]}" --color theta \
        --arrows orientation --unit-arrows

    ## 3. Sanity check of the active force: every disk should have the same
    #     shade (|F_a| = Pe D_r gamma sigma) and every arrow the same length
    ${RENDER} "${GSD}" "${WHICH[@]}" --color active_force --arrows active_force

    ## 4. Where are particles pushing on each other? WCA energy per particle
    #     (log scale: it spans many decades), arrows of the WCA force
    ${RENDER} "${GSD}" "${WHICH[@]}" --color wca_energy --log \
        --arrows wca_force
fi

if [[ -f "${LMP}" ]]; then
    ## 5. Speed with velocity arrows, from the LAMMPS dump. White = fast with
    #     the reversed map (--cmap gray); default gray_r makes high values dark
    ${RENDER} "${LMP}" "${WHICH[@]}" --color speed --arrows velocity \
        --cmap gray

    ## 6. Total force on each particle (WCA + active)
    ${RENDER} "${LMP}" "${WHICH[@]}" --color force --arrows force
fi

## 7. Every frame for a movie, with a FIXED color range and arrow scale so the
#     frames can be compared. Turn the PNGs into a movie with e.g.
#       ffmpeg -framerate 10 -i movie/frame_%04d.png -pix_fmt yuv420p movie.mp4
if [[ -f "${GSD}" ]]; then
    ${RENDER} "${GSD}" --all --every 10 --color speed --vmin 0 --vmax 5 \
        --arrows active_force --arrow-scale 0.5 --dpi 100 \
        --out "${RUN_DIR}/png/movie/frame_{frame:04d}.png" > /dev/null
    echo "${RUN_DIR}/png/movie/  (every 10th frame)"
fi
