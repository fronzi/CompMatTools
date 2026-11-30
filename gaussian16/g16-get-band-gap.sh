#!/bin/bash
# Kept for backwards compatibility: the logic now lives in g16_homo_lumo_gap.py
# (same quantities; robust to eigenvalues that run together; optional --json output).
# Usage: g16-get-band-gap.sh <Gaussian log file> [--json out.json]

if [ "$#" -lt 1 ]; then
    echo "Usage: $0 <Gaussian log file> [--json out.json]"
    exit 1
fi

PYTHON="${PYTHON:-python3}"
exec "$PYTHON" "$(dirname "$0")/g16_homo_lumo_gap.py" "$@"
