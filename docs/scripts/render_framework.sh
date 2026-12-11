#!/usr/bin/env bash
## Render docs/framework.puml (class diagram of the C++ code) to
## docs/_static/images/framework.svg, which the Layout page shows.
#
# Usage (from anywhere):   docs/scripts/render_framework.sh
#
# Needs plantuml (e.g. `sudo apt-get install plantuml`, `brew install plantuml`
# or `conda install -c conda-forge plantuml`). The docs workflow runs this
# before building, so the published diagram always matches framework.puml.
# If plantuml is missing or fails, the committed SVG is left as it is, so
# the docs still build. Commit the new SVG after changing framework.puml.

set -euo pipefail

DOCS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT="${DOCS_DIR}/_static/images/framework.svg"

if ! command -v plantuml >/dev/null 2>&1; then
    echo "warning: plantuml not found; keeping ${OUT}" >&2
    exit 0
fi

# render into a temporary folder: on a syntax error plantuml still writes an
# image (of the error), which must not replace the good one
TMP="$(mktemp -d)"
trap 'rm -rf "${TMP}"' EXIT
if plantuml -tsvg -o "${TMP}" "${DOCS_DIR}/framework.puml" &&
   [[ -s "${TMP}/framework.svg" ]]; then
    cp "${TMP}/framework.svg" "${OUT}"
    echo "wrote ${OUT}"
else
    echo "warning: plantuml failed on framework.puml; keeping ${OUT}" >&2
fi
