#!/usr/bin/env python3
"""Proof of the data properties behind the rounding-error bound of the mixture evaluation.

The package evaluates the mixture with double-double pairs and a table of the normal distribution
function. The bound on its rounding error assumes five properties of the stored numbers, which
this script establishes. The constants are compared in exact rational arithmetic, and every
transcendental quantity is enclosed in Arb ball arithmetic (python-flint), so each inequality is
proved and not estimated. Here u = 2^-53.

D1. For every order K and index i, the pairs (hi, lo) of the weight w, the scale s, and the square
    s^2 of the 100-digit decimals satisfy |hi + lo - exact| <= 2^-105 exact and |lo| <= u hi.
    Every scale lies in (0.13, 2.37), every weight in (2.6e-11, 1], and |sum_i w_i - 1| <= 1e-99.
D2. For k = 0, ..., 576 and x = -k / 64, the pair of Phi(x) satisfies
    |hi + lo - Phi(x)| <= 2^-105 Phi(x) and |lo| <= u hi, and the stored density D satisfies
    |D - phi(x)| <= u phi(x).
D3. The tail cap 1.2e-19, as a double, exceeds Phi(-9).
D4. |He_9(t)| phi(t) <= 262 for -9.02 <= t <= 0.02, with He_9 the Hermite polynomial.
D5. 1.04 * d * D <= hi / 2 at every table row, with d = 2^-7 (1 + 2^-39), so that the tabulated
    value dominates the increment added to it.

It also checks the numerical constants that the proof of the bound uses (the Hermite majorants,
their sums, and the final inequalities), and the orders at which the total bound is below 1e-16.
The proof itself is given in the accompanying paper.

Usage, from the root of a checkout of the package:
    python inst/solver/verify_dd_tables.py [CERTS_DIR]

CERTS_DIR holds minimax_kNN.csv, deltas.csv, dd_constants.csv, and phi_table.csv, and defaults to
inst/certs.
"""
import csv
import sys
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx, fmpq

PREC_BITS = 400
U = Fraction(1, 2 ** 53)
PAIR_TOLERANCE = Fraction(1, 2 ** 105)
STEP = 64
LAST = 576
TAIL_CAP = 1.2e-19
D_MAX = Fraction(1, 2 ** 7) * (1 + Fraction(1, 2 ** 39))
ARITHMETIC_BOUND = Fraction(1, 2 ** 59)


def hex_fraction(text):
    return Fraction(float.fromhex(text))


def to_arb(fraction):
    return arb(fmpq(fraction.numerator, fraction.denominator))


def rows_of(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def pair_ok(hi, lo, exact):
    return abs(hi + lo - exact) <= PAIR_TOLERANCE * abs(exact) and abs(lo) <= U * abs(hi)


def check_constants(certs):
    """D1, in exact rational arithmetic."""
    stored = rows_of(certs / "dd_constants.csv")
    ok = True
    count = 0
    smallest_scale, largest_scale, smallest_weight = None, None, None
    for k in range(1, 31):
        decimals = sorted(rows_of(certs / f"minimax_k{k:02d}.csv"), key=lambda r: int(r["i"]))
        pairs = sorted((r for r in stored if int(r["K"]) == k), key=lambda r: int(r["i"]))
        ok &= len(decimals) == k and len(pairs) == k
        total = Fraction(0)
        for dec, pair in zip(decimals, pairs):
            weight, scale = Fraction(dec["weight"]), Fraction(dec["scale"])
            total += weight
            for name, exact in (("weight", weight), ("scale", scale), ("square", scale * scale)):
                hi, lo = hex_fraction(pair[name + "_hi"]), hex_fraction(pair[name + "_lo"])
                ok &= pair_ok(hi, lo, exact)
                count += 1
            smallest_scale = scale if smallest_scale is None else min(smallest_scale, scale)
            largest_scale = scale if largest_scale is None else max(largest_scale, scale)
            smallest_weight = weight if smallest_weight is None else min(smallest_weight, weight)
            ok &= 0 < weight <= 1
        ok &= abs(total - 1) <= Fraction(1, 10 ** 99)
    ok &= Fraction(13, 100) < smallest_scale and largest_scale < Fraction(237, 100)
    ok &= smallest_weight > Fraction(26, 10 ** 12)
    print(f"D1  {count} pairs, scales in [{float(smallest_scale):.6g}, {float(largest_scale):.6g}], "
          f"smallest weight {float(smallest_weight):.4g}: {'PROVED' if ok else 'FAIL'}")
    return ok


def normal_cdf(x):
    return (-x / arb(2).sqrt()).erfc() / 2


def normal_density(x):
    return (-x * x / 2).exp() / (2 * arb.pi()).sqrt()


def check_table(certs):
    """D2, D3, and D5, with Phi and phi enclosed in balls."""
    table = sorted(rows_of(certs / "phi_table.csv"), key=lambda r: int(r["k"]))
    ok = [int(r["k"]) for r in table] == list(range(LAST + 1))
    dominated = True
    for row in table:
        x = arb(fmpq(-int(row["k"]), STEP))
        hi, lo = hex_fraction(row["cdf_hi"]), hex_fraction(row["cdf_lo"])
        density = hex_fraction(row["density"])
        cdf = normal_cdf(x)
        ok &= bool(abs(to_arb(hi + lo) - cdf) <= cdf * to_arb(PAIR_TOLERANCE))
        ok &= abs(lo) <= U * hi
        phi = normal_density(x)
        ok &= bool(abs(to_arb(density) - phi) <= phi * to_arb(U))
        dominated &= Fraction(104, 100) * D_MAX * density <= hi / 2
    print(f"D2  {len(table)} table rows: {'PROVED' if ok else 'FAIL'}")
    cap_ok = bool(to_arb(Fraction(TAIL_CAP)) > normal_cdf(arb(-9)))
    print(f"D3  tail cap {TAIL_CAP} > Phi(-9) = {normal_cdf(arb(-9)).str(8, radius=False)}: "
          f"{'PROVED' if cap_ok else 'FAIL'}")
    print(f"D5  tabulated value dominates the increment: {'PROVED' if dominated else 'FAIL'}")
    return ok and cap_ok and dominated


def hermite(n, x):
    previous, current = x * 0 + 1, x
    if n == 0:
        return previous
    for m in range(1, n):
        previous, current = current, x * current - m * previous
    return current


def check_remainder():
    """D4, by subdivision of [-9.02, 0.02] into balls."""
    pieces = 8192
    left, right = Fraction(-902, 100), Fraction(2, 100)
    width = (right - left) / pieces
    worst = arb(0)
    for j in range(pieces):
        mid = left + width * (j + Fraction(1, 2))
        ball = to_arb(mid) + to_arb(width / 2) * arb(0, 1)
        worst = worst.max(abs(hermite(9, ball) * normal_density(ball)))
    ok = bool(worst <= 262)
    print(f"D4  sup |He_9 phi| on [-9.02, 0.02] <= {worst.upper().str(8, radius=False)}: "
          f"{'PROVED' if ok else 'FAIL'}")
    return ok


def check_proof_constants(certs):
    """The numbers quoted in the proof, in exact rational arithmetic."""
    majorant = [Fraction(1), Fraction(9)]
    for n in range(2, 10):
        majorant.append(9 * majorant[n - 1] + (n - 1) * majorant[n - 2])
    factorial = [Fraction(1)]
    for n in range(1, 12):
        factorial.append(factorial[-1] * n)
    b = [majorant[n] * D_MAX ** n / factorial[n + 1] for n in range(1, 9)]
    beta = sum(b)
    beta_weighted = sum((n + 1) * term for n, term in enumerate(b))
    ok = majorant[8] == 59339004 and majorant[9] == 582854940
    ok &= beta <= Fraction(3601, 100000) and beta_weighted <= Fraction(3688, 100000)
    phi_zero = Fraction(3989423, 10 ** 7)
    ok &= bool(normal_density(arb(0)) < to_arb(phi_zero))
    ok &= bool(normal_density(arb(1)) < to_arb(Fraction(24198, 10 ** 5)))
    # The three parts of the error of the computed series, in units of u |d|.
    series = Fraction(403, 100) * beta_weighted + 7 * Fraction(3602, 100000) + Fraction(10361, 10000)
    ok &= series <= Fraction(145, 100)
    # The increment, the remainder, and the perturbation of the argument.
    slope = 1 + beta + beta_weighted
    ok &= slope <= Fraction(1073, 1000)
    increment = (Fraction(2085, 1000) + Fraction(145, 100) + Fraction(1073, 1000)) * U * phi_zero * D_MAX
    ok &= increment <= Fraction(9192, 10000) * ARITHMETIC_BOUND
    remainder = 262 * D_MAX ** 10 / factorial[10]
    ok &= remainder <= Fraction(1, 2 ** 83)
    per_term = (increment + remainder + Fraction(253, 100) * U * U + Fraction(1, 2 ** 102)
                + Fraction(1, 2 ** 999))
    ok &= per_term <= Fraction(92, 100) * ARITHMETIC_BOUND
    # Everything before the final rounding, with the bound 0.92 * 2^-59 for each term.
    epsilon_phi = Fraction(92, 100) * ARITHMETIC_BOUND
    # The reduction of the arguments. A variance above 2^500 is scaled into (2^498, 2^500], which
    # lowers each argument of Phi by a relative theta <= 1 / (s^2 2^498). A reduced |eta| above
    # 2^500 is replaced by 2^500, where every argument is beyond 2^249 and every term below
    # 2^-1000. A nonzero |eta| or v below 2^-500 is replaced by zero, which moves the mixture by
    # 2^-499 at most.
    s_least = Fraction(13, 100)
    theta = 1 / (s_least ** 2 * 2 ** 498)
    scaling = theta / (1 - theta) * Fraction(24198, 10 ** 5) * (1 + Fraction(1, 10 ** 99))
    ok &= Fraction(2 ** 1000) >= 2 ** 498 * (1 / s_least ** 2 + 2 ** 500)
    ok &= bool((-(arb(2) ** 498) / 2).exp() < arb(2) ** -1000)
    reduction = scaling + 2 * Fraction(1, 2 ** 1000) * (1 + Fraction(1, 10 ** 99)) + Fraction(1, 2 ** 499)
    ok &= reduction <= Fraction(1, 2 ** 492)
    total = (1 + U) * (epsilon_phi * (1 + Fraction(1, 10 ** 99)) + Fraction(1, 2 ** 95) + 20 * U * U
                       + Fraction(1, 10 ** 99)) + Fraction(1, 2 ** 492) * (1 + U)
    ok &= total + Fraction(1, 10 ** 99) <= Fraction(9201, 10000) * ARITHMETIC_BOUND
    ok &= ARITHMETIC_BOUND < Fraction(174, 10 ** 20)
    # The pair arithmetic of the products and of the accumulation, in units of u^2.
    ok &= Fraction(93, 10) * (1 + Fraction(1, 10 ** 99)) + 1140 <= 2 ** 11
    print(f"    Hermite majorants H_8 = {majorant[8]}, H_9 = {majorant[9]}, "
          f"sum b_n = {float(beta):.7f}, sum n b_n = {float(beta_weighted):.7f}")
    print(f"    increment <= {float(increment):.5e}, remainder <= {float(remainder):.3e}, "
          f"per term <= {float(per_term):.5e}, before rounding <= {float(total):.5e}")
    print(f"P   constants of the proof, total below 2^-59 = {float(ARITHMETIC_BOUND):.5e}: "
          f"{'PROVED' if ok else 'FAIL'}")
    deltas = {int(r["K"]): Fraction(r["Delta"]) for r in rows_of(certs / "deltas.csv")}
    rounding = Fraction(1, 2 ** 54) + ARITHMETIC_BOUND
    below = [k for k in sorted(deltas) if rounding + deltas[k] < Fraction(1, 10 ** 16)]
    orders_ok = below == list(range(20, 31))
    if orders_ok:
        print(f"T   2^-54 + 2^-59 + Delta_K < 1e-16 exactly for K = {below[0]}, ..., {below[-1]} "
              f"(K = 20 gives {float(rounding + deltas[20]):.4e}, K = 24 gives "
              f"{float(rounding + deltas[24]):.4e}): PROVED")
    else:
        print(f"T   2^-54 + 2^-59 + Delta_K < 1e-16 holds for the orders {below}, "
              f"expected 20 to 30: FAIL")
    return ok and orders_ok


def main():
    if len(sys.argv) > 2:
        sys.exit(__doc__)
    certs = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("inst/certs")
    ctx.prec = PREC_BITS
    results = [check_constants(certs), check_table(certs), check_remainder(),
               check_proof_constants(certs)]
    print("ALL PROVED" if all(results) else "FAILURE")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
