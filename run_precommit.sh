#!/usr/bin/env bash
# Run all pre-commit checks on the repo and auto-fix what can be fixed.
# Usage (from anywhere inside the repo):  ./run_precommit.sh

set -uo pipefail

# Always run from the repo's top folder
cd "$(git rev-parse --show-toplevel)" || { echo "Error: not inside a git repository."; exit 1; }

# Install pre-commit if it isn't available yet
if ! command -v pre-commit >/dev/null 2>&1; then
    echo "pre-commit not found; installing it with pip..."
    python3 -m pip install --user pre-commit || { echo "Error: could not install pre-commit."; exit 1; }
    export PATH="$(python3 -m site --user-base)/bin:$PATH"
fi

# First pass: hooks fix files where they can (this may report "Failed" if it changed something)
echo "Pass 1: running checks and fixing files"
pre-commit run --all-files

# Second pass: confirm everything passes after the fixes
echo
echo "Pass 2: verifying"
if pre-commit run --all-files; then
    echo
    if [ -n "$(git status --porcelain)" ]; then
        echo "All checks pass. Files were changed; review them and commit:"
        git status --short
        echo
        echo "  git add . && git commit -m \"Apply pre-commit fixes\""
    else
        echo "All checks pass. Nothing to change."
    fi
else
    echo
    echo "Some checks still fail and need a manual fix (see the output above)."
    exit 1
fi
