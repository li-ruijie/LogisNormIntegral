#!/usr/bin/env python3
"""Check two interlacing properties of the shipped minimax constants.

Both checks are made on the 100-digit files minimax_kNN.csv of the certificate directory.

1. Interlacing across consecutive orders. With the scales of each order in increasing order and
   A_{K,j} the sum of the weights of the j smallest scales, s_{K+1,j} < s_{K,j} < s_{K+1,j+1} for
   j = 1..K, and A_{K+1,j} < A_{K,j} < A_{K+1,j+1} for j = 1..K-1 with A_{K+1,K} < A_{K,K}. The
   comparison is made in exact rational arithmetic on the stored decimals.
2. Interlacing with the mixing law. A_{K,i-1} < G(s_{K,i}) < A_{K,i}, with G the distribution
   function of the mixing measure of the logistic law, G(s) = 2 sum_{k>=1} (-1)^(k-1) exp(-k^2 / (2 s^2)).
   The representation Lambda(z) = int Phi(s z) dG(s) is itself checked by quadrature first.

Usage, from the root of a checkout of the package:
    python inst/solver/check_interlacing.py [CERTS_DIR] [K_MAX]

CERTS_DIR defaults to inst/certs and K_MAX to 30.
"""
import csv
import sys
from fractions import Fraction
from pathlib import Path

import mpmath as mp

mp.mp.dps = 40


def load(root, k):
    """Return the (scale, weight) pairs of order k as decimal strings, sorted by scale."""
    with open(root / f"minimax_k{k:02d}.csv", newline="") as fh:
        rows = [(r["scale"], r["weight"]) for r in csv.DictReader(fh)]
    return sorted(rows, key=lambda r: Fraction(r[0]))


def partial_sums(values):
    out, acc = [], Fraction(0)
    for v in values:
        acc += v
        out.append(acc)
    return out


def mixing_cdf(s):
    return 2 * mp.nsum(lambda k: (-1) ** (int(k) - 1) * mp.exp(-k * k / (2 * s * s)), [1, mp.inf])


def mixing_pdf(s):
    return 2 * mp.nsum(
        lambda k: (-1) ** (int(k) - 1) * (k * k / s ** 3) * mp.exp(-k * k / (2 * s * s)), [1, mp.inf]
    )


def check_consecutive(data, k_max):
    ok_all = True
    for k in range(1, k_max):
        s = [Fraction(r[0]) for r in data[k]]
        t = [Fraction(r[0]) for r in data[k + 1]]
        a = partial_sums(Fraction(r[1]) for r in data[k])
        b = partial_sums(Fraction(r[1]) for r in data[k + 1])
        scales = all(t[j] < s[j] < t[j + 1] for j in range(k))
        sums = all(b[j] < a[j] < b[j + 1] for j in range(k - 1)) and b[k - 1] < a[k - 1]
        gap_s = min(min(s[j] - t[j], t[j + 1] - s[j]) for j in range(k))
        gap_a = min([a[j] - b[j] for j in range(k)] + [b[j + 1] - a[j] for j in range(k - 1)])
        ok_all = ok_all and scales and sums
        print(f"K={k:2d} -> {k + 1:2d}  scales {scales}  cumulative weights {sums}  "
              f"smallest gap, scales {float(gap_s):.3e}, sums {float(gap_a):.3e}")
    return ok_all


def check_mixing(data, k_max):
    for z in (mp.mpf("0.5"), mp.mpf(2)):
        val = mp.quad(lambda s: mp.ncdf(s * z) * mixing_pdf(s), [0, 0.2, 0.5, 1, 2, 5, mp.inf])
        print(f"representation check at z = {z}: residual {mp.nstr(val - 1 / (1 + mp.exp(-z)), 3)}")
    ok_all = True
    for k in range(1, k_max + 1):
        acc, ok, gap = mp.mpf(0), True, mp.inf
        for scale, weight in data[k]:
            lo, hi, mid = acc, acc + mp.mpf(weight), mixing_cdf(mp.mpf(scale))
            ok = ok and lo < mid < hi
            gap = min(gap, mid - lo, hi - mid)
            acc = hi
        ok_all = ok_all and ok
        print(f"K={k:2d}  A_(i-1) < G(s_i) < A_i for every i: {ok}  smallest gap {mp.nstr(gap, 4)}")
    return ok_all


def main():
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("inst/certs")
    k_max = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    data = {k: load(root, k) for k in range(1, k_max + 1)}
    first = check_consecutive(data, k_max)
    second = check_mixing(data, k_max)
    print("ALL PASS" if first and second else "FAILURE")
    return 0 if first and second else 1


if __name__ == "__main__":
    sys.exit(main())
