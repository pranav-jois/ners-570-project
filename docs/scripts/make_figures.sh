#!/usr/bin/env bash
## Regenerate the example images used in the documentation.
#
# Usage (from the repo root):
#   docs/scripts/make_figures.sh <md_sim run directory>
#
# The run directory should come from examples/mips_rho055_fa2.txt, e.g.
#   cd examples && RUNS_DIR=../production_runs ./example_sim.sh mips_rho055_fa2.txt mips_rho055_fa2
#   cd .. && docs/scripts/make_figures.sh production_runs/mips_rho055_fa2
#
# Images are written to docs/_static/images/ at a low resolution so they stay
# well under the 500 KB pre-commit limit. Commit them after regenerating.

set -euo pipefail

RUN_DIR="${1:?usage: make_figures.sh <md_sim run directory>}"
DOCS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REPO_DIR="$(cd "${DOCS_DIR}/.." && pwd)"
OUT="${DOCS_DIR}/_static/images"
mkdir -p "${OUT}"

render() {
    python3 "${REPO_DIR}/tools/render_frame.py" --dpi 80 "$@"
}

XYZ="${RUN_DIR}/xyz/traj.xyz"
GSD="${RUN_DIR}/gsd/traj.gsd"
LMP="${RUN_DIR}/lammps/traj.lammpstrj"

# time series of positions: start, middle, end
render "${GSD}" --frame 0 --out "${OUT}/positions_first.png"
render "${GSD}" --step 50000 --out "${OUT}/positions_step50000.png"
render "${XYZ}" --out "${OUT}/positions_last.png"

# options shown on the Visualization page
render "${GSD}" --color theta --arrows orientation --unit-arrows \
    --out "${OUT}/orientation.png"
render "${GSD}" --color active_force --arrows active_force \
    --out "${OUT}/active_force.png"
render "${GSD}" --color wca_energy --log --arrows wca_force \
    --out "${OUT}/wca_energy.png"
render "${LMP}" --color speed --arrows velocity --cmap gray \
    --out "${OUT}/speed_velocity.png"

ls -l "${OUT}"
