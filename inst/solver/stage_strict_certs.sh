#!/usr/bin/env bash
# Stage the all-strict certificate set for orders 1 to N and emit its whole-line bounds.
#
# The staged directory has the layout of the package's inst/certs: minimax_k01.csv to
# minimax_kNN.csv and deltas.csv. Each order is taken from the 100-digit re-solves in HP_DIR
# (minimax_k{K}_hp.csv, as written by run_remez_ascent.sh) when that directory holds it, and from
# the shipped CERTS directory otherwise. The deltas.csv is seeded with each order's Delta_K string,
# verify_deltas_csv.py --emit replaces every seed by the supremum over the real line of the staged
# decimals rounded up at the last digit, and a second run without --emit must then print ALL PASS.
# Run from the root of a checkout of the package.
#
# Usage: inst/solver/stage_strict_certs.sh N [HP_DIR] [STAGE]
#
# HP_DIR defaults to remez_ascent/hp and STAGE to staged_certs_1_N. PYTHON (default python3) and
# CERTS (default inst/certs) choose the interpreter and the shipped certificate directory. The two
# verification logs are STAGE/verify_emit.log and STAGE/verify_pass.log. Each staged mixture file can
# then be compared with its shipped counterpart, and each row of the staged deltas.csv with the row of
# the same order in the shipped one. The exit status is that of the second verification.
set -euo pipefail

N=$1
HP_DIR=${2:-remez_ascent/hp}
STAGE=${3:-staged_certs_1_$N}

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PY=${PYTHON:-python3}
CERTS=${CERTS:-inst/certs}
mkdir -p "$STAGE"
echo "START $(date -u +%Y-%m-%dT%H:%M:%SZ) staging orders 1 to $N in $STAGE"

{
    echo "K,Delta,digits,cert_form,source"
    for k in $(seq 1 "$N"); do
        kk=$(printf '%02d' "$k")
        if [ -s "$HP_DIR/minimax_k${k}_hp.csv" ]; then
            cp "$HP_DIR/minimax_k${k}_hp.csv" "$STAGE/minimax_k${kk}.csv"
            grep -q '^Delta_K=' "$HP_DIR/minimax_k${k}_hp_delta.txt" \
                || { echo "K=$k: no Delta_K in $HP_DIR/minimax_k${k}_hp_delta.txt" >&2; exit 1; }
            delta=$(grep '^Delta_K=' "$HP_DIR/minimax_k${k}_hp_delta.txt" | cut -d= -f2)
            digits=$("$PY" -c 'import sys; from decimal import Decimal
print(len(Decimal(sys.argv[1]).as_tuple().digits))' "$delta")
        else
            cp "$CERTS/minimax_k${kk}.csv" "$STAGE/minimax_k${kk}.csv"
            delta=$(awk -F, -v k="$k" '$1 == k { print $2 }' "$CERTS/deltas.csv")
            digits=$(awk -F, -v k="$k" '$1 == k { print $3 }' "$CERTS/deltas.csv")
        fi
        echo "$k,$delta,$digits,STRICT,seed"
    done
} > "$STAGE/deltas.csv"

# The emit pass prints FAIL for every seed that is a rounded value and not yet a ceiling.
"$PY" "$HERE/verify_deltas_csv.py" "$STAGE" 140 40 --emit "$STAGE/deltas_emitted.csv" \
    > "$STAGE/verify_emit.log" 2>&1
mv "$STAGE/deltas_emitted.csv" "$STAGE/deltas.csv"
status=0
"$PY" "$HERE/verify_deltas_csv.py" "$STAGE" 140 40 > "$STAGE/verify_pass.log" 2>&1 || status=$?
tail -n 1 "$STAGE/verify_pass.log"
echo "DONE $(date -u +%Y-%m-%dT%H:%M:%SZ)"
exit "$status"
