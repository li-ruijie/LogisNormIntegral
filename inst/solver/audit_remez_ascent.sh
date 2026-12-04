#!/usr/bin/env bash
# Audit every order written by remez_ascent.py with the independent tools.
#
# For each order K in KMIN..KMAX this runs
#   1. mpfr_audit_cert.py at 100 digits on the ascent constants (critical points from a fresh grid,
#      supremum, counts of dominant extrema, alternation), in Python mpmath,
#   2. dual_certificate.py on the ascent constants (the next order is strictly better).
# Run from the root of a checkout of the package, after run_remez_ascent.sh.
#
# Usage: inst/solver/audit_remez_ascent.sh KMIN KMAX [PARALLEL] [OUT]
#
# OUT is the output directory of run_remez_ascent.sh (default remez_ascent). The audits go to
# OUT/audit and the dual certificates to OUT/dual, one log per order. PYTHON (default python3)
# chooses the interpreter.
set -euo pipefail

KMIN=$1
KMAX=$2
PARALLEL=${3:-3}
OUT=${4:-remez_ascent}

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PY=${PYTHON:-python3}
mkdir -p "$OUT/audit" "$OUT/dual"
echo "START $(date -u +%Y-%m-%dT%H:%M:%SZ) audit of orders $KMIN to $KMAX"

audit() {
    local k=$1
    "$PY" "$HERE/mpfr_audit_cert.py" "$OUT/minimax_k${k}_ascent.csv" --dps 100 \
        --out-tag "$OUT/audit/minimax_k${k}_ascent_audit" \
        > "$OUT/audit/minimax_k${k}_ascent_audit.log" 2>&1
    echo "audit K=$k status $?"
    "$PY" "$HERE/dual_certificate.py" "$OUT/minimax_k${k}_ascent.csv" \
        "$OUT/minimax_k${k}_ascent_extrema.csv" 300 "$OUT/dual/minimax_k${k}_dual.csv" \
        > "$OUT/dual/minimax_k${k}_dual.log" 2>&1
    echo "dual K=$k status $?"
}
export -f audit
export PY OUT HERE

seq "$KMIN" "$KMAX" | xargs -P "$PARALLEL" -I{} bash -c 'audit {}'
echo "ALL DONE $(date -u +%Y-%m-%dT%H:%M:%SZ)"
