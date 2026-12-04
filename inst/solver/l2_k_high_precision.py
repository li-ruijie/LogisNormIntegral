#!/usr/bin/env python3
"""High-precision K-term Monahan-Stefanski minimax by mpmath Newton.

The independent 100-digit generator. Reads initial (w_i, s_i) from a mixture
CSV (columns i, weight, scale, at any precision of at least about 15 digits),
grid-scans and secant-refines the 2K extrema of |e(z)|, then runs mpmath's
multidimensional Newton method on the equioscillation system of 4K equations
in 4K unknowns at the requested precision.

Layout of unknowns x (length 4K):
    x[0:K-1]            free weights w_1..w_{K-1}        (w_K = 1 - sum)
    x[K-1:2K-1]         scales      s_1..s_K
    x[2K-1:4K-1]        extrema     z_1..z_{2K}          (z_1 < z_2 < ...)
    x[4K-1]             magnitude   Delta (signed; +ve if e(z_1) > 0)

System F(x) = 0 (length 4K):
    j-th alternation (j = 1..2K):  e(z_j) - (-1)^(j-1) * Delta = 0
    j-th extremum   (j = 1..2K):   e'(z_j) = 0

Outputs, in OUTPUT_DIR:
    minimax_k{K}_hp.csv         100-digit (i, weight, scale)
    minimax_k{K}_hp_extrema.csv 100-digit (j, z, e_at_z, sign)
    minimax_k{K}_hp_delta.txt   summary (Delta, residual, runtime)

Usage, from the root of a checkout of the package:
    python inst/solver/l2_k_high_precision.py K [DIGITS] [INPUT_CSV] [OUTPUT_DIR] [GUARD]

DIGITS defaults to 100, INPUT_CSV to inst/certs/minimax_kNN.csv (the shipped
constants of order K, with NN the two-digit order), and OUTPUT_DIR to
high_precision.
"""
import csv
import sys
import time
from pathlib import Path

from mpmath import mp, mpf, sqrt, pi, exp, erf, findroot, nstr, linspace


def Phi(x):
    return (1 + erf(x / sqrt(2))) / 2


def phi(x):
    return exp(-x * x / 2) / sqrt(2 * pi)


def Lambda(z):
    return 1 / (1 + exp(-z))


def Lambdap(z):
    e = exp(-z)
    return e / (1 + e) ** 2


def residual(z, w, s):
    return Lambda(z) - sum(wi * Phi(si * z) for wi, si in zip(w, s))


def residual_prime(z, w, s):
    return Lambdap(z) - sum(wi * si * phi(si * z) for wi, si in zip(w, s))


def find_extrema(w_init, s_init, K, n_grid=None, z_max=None):
    # Larger K extends the dominant-extremum range; scale grid accordingly.
    if z_max is None:
        z_max = max(20.0, 4.0 * K)
    if n_grid is None:
        n_grid = max(20000, 2000 * K)
    grid = linspace(mpf("0.05"), mpf(z_max), n_grid)
    abs_e = [abs(residual(z, w_init, s_init)) for z in grid]
    candidates = []
    for i in range(2, n_grid - 2):
        if abs_e[i] > abs_e[i - 1] and abs_e[i] > abs_e[i + 1]:
            candidates.append(grid[i])
    refined = []
    # The secant solver takes its second starting point at z0 + 0.25 unless one is given. From K = 21
    # the first extrema are about 0.26 apart, so that default lands on the neighbouring extremum and
    # the scan returns fewer than 2K distinct roots. Start both points one grid step apart instead.
    dz = grid[1] - grid[0]
    for z0 in candidates:
        try:
            zr = findroot(
                lambda z: residual_prime(z, w_init, s_init),
                (z0, z0 + dz),
                solver="secant",
                tol=mpf("1e-80"),
                maxsteps=100,
            )
            if zr > mpf("0.01") and not any(abs(zr - r) < mpf("1e-5") for r in refined):
                refined.append(zr)
        except Exception:
            continue
    refined.sort()
    if len(refined) < 2 * K:
        return None
    by_mag = sorted(refined, key=lambda z: -abs(residual(z, w_init, s_init)))[: 2 * K]
    return sorted(by_mag)


def make_system(K, sign_first):
    Nfree_w = K - 1
    sign0 = 1 if sign_first else -1

    def system(*x):
        w_free = list(x[:Nfree_w])
        w_K = 1 - sum(w_free)
        w = w_free + [w_K]
        s = list(x[Nfree_w : Nfree_w + K])
        z = list(x[Nfree_w + K : Nfree_w + K + 2 * K])
        D = x[-1]
        eq = []
        for j in range(2 * K):
            sign = sign0 * (1 if j % 2 == 0 else -1)
            eq.append(residual(z[j], w, s) - sign * D)
        for j in range(2 * K):
            eq.append(residual_prime(z[j], w, s))
        return tuple(eq)

    return system


def load_initial(csv_path, K):
    with open(csv_path) as fh:
        reader = csv.DictReader(fh)
        rows = sorted([r for r in reader], key=lambda r: int(r["i"]))
    if len(rows) != K:
        raise SystemExit(f"CSV {csv_path} has {len(rows)} rows, expected K={K}")
    w = [mpf(r["weight"]) for r in rows]
    s = [mpf(r["scale"]) for r in rows]
    return w, s


def detect_alternation(z_extrema, w, s):
    signs = [1 if residual(z, w, s) > 0 else -1 for z in z_extrema]
    for i in range(len(signs) - 1):
        if signs[i] == signs[i + 1]:
            return None
    return signs[0] > 0


def main():
    if len(sys.argv) < 2:
        sys.exit(f"usage: {sys.argv[0]} K [DIGITS] [INPUT_CSV] [OUTPUT_DIR] [GUARD]")
    K = int(sys.argv[1])
    digits = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    input_csv = sys.argv[3] if len(sys.argv) > 3 else f"inst/certs/minimax_k{K:02d}.csv"
    output_dir = Path(sys.argv[4]) if len(sys.argv) > 4 else Path("high_precision")

    # The solve loses digits to the conditioning of the system, 16 at K = 31 and 26 at K = 50
    # (measured against the solution of remez_ascent.py). With 15 guard digits the hundredth
    # digit of some outputs was wrong from K = 28 on. Sixty leave more than thirty to spare.
    guard = int(sys.argv[5]) if len(sys.argv) > 5 else 60
    mp.dps = digits + guard
    print(f"# K = {K}, mp.dps = {mp.dps}, requested = {digits} digits", flush=True)
    print(f"# input  = {input_csv}", flush=True)
    print(f"# output = {output_dir}", flush=True)

    w_init, s_init = load_initial(input_csv, K)
    print(f"# Loaded {K} (w, s) pairs", flush=True)

    print("# Grid-scanning + secant-refining 2K extrema...", flush=True)
    z_top = find_extrema(w_init, s_init, K)
    if z_top is None:
        sys.exit("ERROR: failed to locate 2K extrema in initial grid scan")
    print(f"# Found 2K = {2*K} extrema: {[float(z) for z in z_top]}", flush=True)

    sign_first = detect_alternation(z_top, w_init, s_init)
    if sign_first is None:
        print("# WARN: signs at initial extrema not strictly alternating", flush=True)
        sign_first = True
    print(f"# Sign convention: e(z_1) > 0 ? {sign_first}", flush=True)

    D_init = sum(abs(residual(z, w_init, s_init)) for z in z_top) / (2 * K)
    if not sign_first:
        D_init = -D_init  # signed Delta absorbs convention; we always print abs at end

    x0 = list(w_init[: K - 1]) + list(s_init) + list(z_top) + [D_init]
    print(f"# x0 length = {len(x0)} (expected 4K = {4*K})", flush=True)
    print(f"# Delta_init = {nstr(abs(D_init), 12)}", flush=True)

    sys_fn = make_system(K, sign_first)

    print("# Running mpmath findroot mnewton...", flush=True)
    t0 = time.time()
    try:
        x_star = findroot(
            sys_fn,
            x0,
            solver="mnewton",
            # findroot stops as soon as the residual norm is below tol. A tolerance near the
            # requested digits, 10^-(digits - 5), let the iteration stop one step early at
            # K = 4 and K = 11, with residuals of 4e-96 and 6e-98, and left their last 8 and 11
            # digits wrong. A tolerance ten digits above the working precision is met only by
            # the step that reaches the rounding floor of the residual.
            tol=mpf(10) ** -(mp.dps - 10),
            maxsteps=500,
            verbose=False,
        )
    except Exception as ex:
        print(f"ERROR: mnewton failed after {time.time()-t0:.1f}s: {ex}")
        sys.exit(3)
    elapsed = time.time() - t0
    print(f"# Newton converged in {elapsed:.1f}s", flush=True)

    # mpmath findroot returns an mpmath matrix for vector systems; flatten
    # via positional indexing so slicing/negative indices behave like a list.
    flat = [x_star[i] for i in range(4 * K)]
    F = sys_fn(*flat)
    res_max = max(abs(f) for f in F)
    print(f"# Max F residual: {nstr(res_max, 6)}", flush=True)
    # findroot verifies only that the squared residual norm is below its tolerance, so a stalled
    # iteration can pass it. The requested digits need a residual far below them.
    if res_max > mpf(10) ** -(digits + 40):
        print(f"ERROR: residual {nstr(res_max, 3)} is above 10^-{digits + 40}")
        sys.exit(4)

    w_free_star = flat[: K - 1]
    w_star = w_free_star + [1 - sum(w_free_star)]
    s_star = flat[K - 1 : 2 * K - 1]
    z_star = flat[2 * K - 1 : 4 * K - 1]
    Delta = abs(flat[4 * K - 1])

    output_dir.mkdir(parents=True, exist_ok=True)

    out_csv = output_dir / f"minimax_k{K}_hp.csv"
    with open(out_csv, "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["i", "weight", "scale"])
        for i in range(K):
            wr.writerow([i + 1, nstr(w_star[i], digits), nstr(s_star[i], digits)])
    print(f"# Wrote {out_csv}", flush=True)

    out_ext = output_dir / f"minimax_k{K}_hp_extrema.csv"
    with open(out_ext, "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["j", "z", "e_at_z", "sign"])
        for j, z in enumerate(z_star, 1):
            ez = residual(z, w_star, s_star)
            wr.writerow(
                [j, nstr(z, digits), nstr(ez, digits), "+" if ez > 0 else "-"]
            )
    print(f"# Wrote {out_ext}", flush=True)

    out_delta = output_dir / f"minimax_k{K}_hp_delta.txt"
    with open(out_delta, "w") as fh:
        fh.write(f"K={K}\n")
        # Plain decimals at every size. The default of nstr switches to exponent form below about
        # 10^-(digits / 3), which the staging script once counted as four further digits.
        fixed = nstr(Delta, digits, min_fixed=float("-inf"), max_fixed=float("inf"))
        fh.write(f"Delta_K={fixed}\n")
        fh.write(f"max_F_residual={nstr(res_max, 6)}\n")
        fh.write(f"newton_seconds={elapsed:.2f}\n")
        fh.write(f"mp_dps={mp.dps}\n")
        fh.write(f"requested_digits={digits}\n")
        fh.write(f"sign_first_positive={sign_first}\n")
    print(f"# Wrote {out_delta}", flush=True)
    print(f"# DONE K={K} Delta={nstr(Delta, 16)} elapsed={elapsed:.1f}s", flush=True)


if __name__ == "__main__":
    main()
