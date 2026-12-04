#!/usr/bin/env bash
# Climb the strict minimax from order KMIN to order KMAX with remez_ascent.py, then re-solve every
# order independently with the 100-digit generator l2_k_high_precision.py, which was used for the
# certified orders 1 to 11. Run from the root of a checkout of the package.
#
# Usage: inst/solver/run_remez_ascent.sh KMIN KMAX [PARALLEL] [OUT]
#
# PARALLEL is the number of concurrent independent re-solves (default 3). The ascent itself is
# sequential, since each order starts from the three below it. Both stages skip finished orders.
# OUT is the output directory (default remez_ascent), and the re-solves go to OUT/hp. The
# environment variables PYTHON (default python3) and CERTS (default inst/certs) choose the
# interpreter and the directory of the certified orders. Progress is written to standard output.
set -euo pipefail

KMIN=$1
KMAX=$2
PARALLEL=${3:-3}
OUT=${4:-remez_ascent}

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PY=${PYTHON:-python3}
CERTS=${CERTS:-inst/certs}
mkdir -p "$OUT/hp"
echo "START $(date -u +%Y-%m-%dT%H:%M:%SZ) orders $KMIN to $KMAX"

"$PY" "$HERE/remez_ascent.py" --kmin "$KMIN" --kmax "$KMAX" --certs "$CERTS" --out "$OUT"

resolve() {
    local k=$1
    if [ -s "$OUT/hp/minimax_k${k}_hp_delta.txt" ]; then
        echo "hp re-solve K=$k already written, skipped"
        return 0
    fi
    local status=0
    "$PY" "$HERE/l2_k_high_precision.py" "$k" 100 "$OUT/minimax_k${k}_ascent.csv" "$OUT/hp" \
        > "$OUT/hp/minimax_k${k}_hp_run.log" 2>&1 || status=$?
    echo "hp re-solve K=$k finished with status $status"
    return "$status"
}
export -f resolve
export PY OUT HERE

seq "$KMIN" "$KMAX" | xargs -P "$PARALLEL" -I{} bash -c 'resolve {}' \
    || { echo "AT LEAST ONE RE-SOLVE FAILED"; exit 1; }
echo "ALL DONE $(date -u +%Y-%m-%dT%H:%M:%SZ)"
