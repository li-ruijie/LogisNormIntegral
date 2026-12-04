"""Dual certificate of a strict K-term minimax, and the first-order gain of one further atom.

Let f be a K-term mixture with weights of unit sum whose error e = Lambda - f alternates at the 2K
points x_1 < ... < x_2K with |e(x_j)| equal to the supremum Delta. The tangent space V of the family at
f has dimension 2K - 1 and is a Haar space on (0, inf), so the 2K by 2K - 1 collocation matrix of V at
the alternant has a left null vector lam that is unique up to scale and alternates in sign. Normalise
lam_j e(x_j) > 0 and define

    psi(t) = sum_j lam_j Phi(t x_j) - c,    c = sum_j lam_j Phi(s_i x_j) for any optimal scale s_i.

Annihilation of V gives psi(s_i) = psi'(s_i) = 0 at every optimal scale. The derivative psi' is a sum
of 2K Gaussians in t, an exponential sum in t^2 with at most 2K - 1 positive zeros, and Rolle's theorem
already places 2K - 1 zeros of psi' at and between the K double zeros. Hence psi has no further zero
and keeps one sign on (0, inf). The sign is positive, since the Stefanski representation Lambda(z) =
int Phi(t z) g(t) dt with a positive density g gives

    int psi(t) g(t) dt = sum_j lam_j e(x_j) = Delta * sum_j |lam_j| > 0.

Moving weight d from f onto a new atom at any scale t outside the K optimal ones, together with a
tangent move of the old atoms, lowers the error at every alternant point by d * R(t) to first order,
where R(t) = psi(t) / sum_j |lam_j| > 0. The K-term optimum padded with a further atom is therefore not
a local minimum of the (K + 1)-term problem, and the minimax sequence is strictly decreasing wherever
the K-term minimax is attained at an interior point. The average of R under g equals Delta exactly.

This script computes lam, checks its alternation, checks the double zeros, evaluates R on a
logarithmic grid that extends three units of log scale beyond the optimal scales, and reports the
minimum of R on the grid (a negative value would refute the argument) and its maximum in each of the
K + 1 gaps.

Usage: python dual_certificate.py <mixture.csv> <extrema.csv> [dps] [out.csv]

The mixture file has columns i, weight, scale. The extrema file has columns j, z, e_at_z, sign, as
written by remez_ascent.py (minimax_k{K}_ascent_extrema.csv) and by l2_k_high_precision.py
(minimax_k{K}_hp_extrema.csv). The precision dps defaults to 200 digits.
"""

import csv
import sys

import mpmath as mp


def Phi(x):
    return mp.erfc(-x / mp.sqrt(2)) / 2


def phi(x):
    return mp.exp(-(x * x) / 2) / mp.sqrt(2 * mp.pi)


def load(mixture_csv, extrema_csv):
    w, s = [], []
    with open(mixture_csv, newline="") as fh:
        for row in csv.DictReader(fh):
            w.append(mp.mpf(row["weight"]))
            s.append(mp.mpf(row["scale"]))
    x, e = [], []
    with open(extrema_csv, newline="") as fh:
        for row in csv.DictReader(fh):
            x.append(mp.mpf(row["z"]))
            e.append(mp.mpf(row["e_at_z"]))
    order = sorted(range(len(s)), key=lambda i: s[i])
    return [w[i] for i in order], [s[i] for i in order], x, e


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    mp.mp.dps = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    w, s, x, e = load(sys.argv[1], sys.argv[2])
    K, n = len(s), len(x)
    if n != 2 * K:
        sys.exit(f"expected {2 * K} extrema, found {n}")
    sig = [1 if v > 0 else -1 for v in e]
    delta = max(abs(v) for v in e)

    # Collocation of the tangent basis Phi(s_i z) - Phi(s_K z) for i < K and z phi(s_i z) for i <= K.
    A = mp.matrix(n, n - 1)
    for j in range(n):
        for i in range(K - 1):
            A[j, i] = Phi(s[i] * x[j]) - Phi(s[K - 1] * x[j])
        for i in range(K):
            A[j, K - 1 + i] = x[j] * phi(s[i] * x[j])
    head = mp.lu_solve(A[: n - 1, :].T, -A[n - 1, :].T)
    lam = [head[j] for j in range(n - 1)] + [mp.mpf(1)]
    if lam[0] * sig[0] < 0:
        lam = [-v for v in lam]
    alternating = all(lam[j] * sig[j] > 0 for j in range(n))
    norm1 = mp.fsum(abs(v) for v in lam)

    def Psi(t):
        return mp.fsum(lam[j] * Phi(t * x[j]) for j in range(n))

    def dPsi(t):
        return mp.fsum(lam[j] * x[j] * phi(t * x[j]) for j in range(n))

    c = Psi(s[K - 1])

    def R(t):
        return (Psi(t) - c) / norm1

    node_residual = max(max(abs(R(si)), abs(dPsi(si) / norm1)) for si in s)
    lo, hi = mp.log(s[0]) - 3, mp.log(s[-1]) + 3
    grid = 1200
    ts = [mp.exp(lo + (hi - lo) * g / grid) for g in range(grid + 1)]
    r_min = min(R(t) for t in ts)

    print(f"K = {K}, mp.dps = {mp.mp.dps}, Delta = {mp.nstr(delta, 15)}")
    print(f"null vector alternates with the error: {alternating}")
    print(f"largest of |R| and |R'| at the {K} optimal scales: {mp.nstr(node_residual, 5)}")
    print(f"minimum of R on the grid of {grid + 1} scales: {mp.nstr(r_min, 5)}")
    print(f"R(0+) = {mp.nstr((mp.fsum(lam) / 2 - c) / norm1, 8)}, "
          f"R(inf) = {mp.nstr((mp.fsum(lam) - c) / norm1, 8)}")
    rows = []
    edges = [ts[0]] + s + [ts[-1]]
    for g in range(K + 1):
        a, b = mp.log(edges[g]), mp.log(edges[g + 1])
        inner = [mp.exp(a + (b - a) * q / 200) for q in range(1, 200)]
        best = max(((R(t), t) for t in inner), key=lambda pair: pair[0])
        rows.append((g, edges[g], edges[g + 1], best[1], best[0], best[0] / delta))
        print(f"gap {g:2d} ({mp.nstr(edges[g], 6)}, {mp.nstr(edges[g + 1], 6)}): max R = "
              f"{mp.nstr(best[0], 8)} at t = {mp.nstr(best[1], 8)}, "
              f"R / Delta = {mp.nstr(best[0] / delta, 8)}")
    verdict = alternating and r_min > 0
    print(f"verdict: {'PASS, R > 0 on the grid' if verdict else 'FAIL'}")
    if len(sys.argv) > 4:
        with open(sys.argv[4], "w", newline="") as fh:
            fh.write("gap,scale_lo,scale_hi,argmax_scale,max_R,max_R_over_Delta\n")
            for g, a, b, t, r, q in rows:
                fh.write(f"{g},{mp.nstr(a, 20)},{mp.nstr(b, 20)},{mp.nstr(t, 20)},{mp.nstr(r, 20)},"
                         f"{mp.nstr(q, 20)}\n")
    return 0 if verdict else 1


if __name__ == "__main__":
    sys.exit(main())
