#!/usr/bin/env bash
## Check that a finished md_sim run produced a sensible trajectory.
#
# Usage:   ./check_run.sh <run directory>
#
# Reads N, num_timesteps, output_freq, output_dir, output_name and
# output_formats from the run's own params.txt (keys left out fall back to the
# defaults in params.hpp) and checks:
#   0. every requested format's file exists in its own folder and is non-empty
#   1. the LAMMPS trajectory file exists (if lammps output is on)
#   2. it has num_timesteps / output_freq + 1 frames (frame 0 included)
#   3. every frame has N atoms and N coordinate lines
#   4. no coordinate is nan or inf
# Exits non-zero on the first failed check, so it can be used in CI.

set -euo pipefail

RUN_DIR="${1:?usage: check_run.sh <run directory>}"
PARAMS="${RUN_DIR}/params.txt"

fail() {
    echo "FAILED: $*" >&2
    exit 1
}

[[ -f "${PARAMS}" ]] || fail "no params.txt in ${RUN_DIR}"

# value of a key in params.txt (comments stripped), or the default if absent
get() {
    local key="$1" default="$2" val
    val=$(sed 's/#.*//' "${PARAMS}" |
          awk -F= -v k="${key}" '{gsub(/[ \t\r]/, "", $1)} $1 == k {
              v = $2; gsub(/^[ \t]+|[ \t\r]+$/, "", v); print v}' | tail -n 1)
    echo "${val:-${default}}"
}

N=$(get N 1000)
STEPS=$(get num_timesteps 1000)
FREQ=$(get output_freq 1000)
OUT_DIR="${RUN_DIR}/$(get output_dir .)"
NAME=$(get output_name traj)
FORMATS=$(get output_formats "xyz gsd lammps" | tr ',' ' ')

for fmt in ${FORMATS}; do
    case "${fmt}" in
        xyz)              f="${OUT_DIR}/xyz/${NAME}.xyz" ;;
        gsd)              f="${OUT_DIR}/gsd/${NAME}.gsd" ;;
        lammps|lammpstrj) f="${OUT_DIR}/lammps/${NAME}.lammpstrj" ;;
        *)                fail "unknown output format '${fmt}'" ;;
    esac
    [[ -s "${f}" ]] || fail "${fmt} output missing or empty: ${f}"
    echo "OK: ${fmt} output present: ${f}"
done

if [[ " ${FORMATS} " != *" lammps "* && " ${FORMATS} " != *" lammpstrj "* ]]; then
    echo "OK: lammps output not requested; skipping frame checks"
    exit 0
fi

TRAJ="${OUT_DIR}/lammps/${NAME}.lammpstrj"
[[ -s "${TRAJ}" ]] || fail "trajectory missing or empty: ${TRAJ}"

EXPECTED_FRAMES=$((STEPS / FREQ + 1))

# one pass over the trajectory: count frames, atoms per frame, bad numbers
read -r FRAMES BAD_COUNT BAD_LINES BAD_VALUES < <(awk -v n="${N}" '
    /^ITEM: TIMESTEP/        {frames++; next}
    /^ITEM: NUMBER OF ATOMS/ {getline; if ($1 != n) bad_count++; next}
    /^ITEM: ATOMS/           {in_atoms = 1; lines = 0; next}
    /^ITEM:/                 {in_atoms = 0; next}
    in_atoms {
        lines++
        if (tolower($0) ~ /nan|inf/) bad_values++
        if (lines == n) {in_atoms = 0; done_frames++}
    }
    END {print frames+0, bad_count+0, frames - done_frames, bad_values+0}
' "${TRAJ}")

[[ "${FRAMES}" -eq "${EXPECTED_FRAMES}" ]] ||
    fail "expected ${EXPECTED_FRAMES} frames, found ${FRAMES}"
[[ "${BAD_COUNT}" -eq 0 ]] ||
    fail "${BAD_COUNT} frame(s) report a particle count other than N = ${N}"
[[ "${BAD_LINES}" -eq 0 ]] ||
    fail "${BAD_LINES} frame(s) have fewer than N = ${N} coordinate lines"
[[ "${BAD_VALUES}" -eq 0 ]] ||
    fail "${BAD_VALUES} coordinate line(s) contain nan or inf"

echo "OK: ${FRAMES} frames of ${N} particles in ${TRAJ}"
