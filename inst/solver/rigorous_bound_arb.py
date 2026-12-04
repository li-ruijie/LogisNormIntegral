#!/usr/bin/env python3
"""Rigorous whole-line error bounds for the stored mixtures, in Arb ball arithmetic.

For each order K the stored decimal weights and scales are read as exact rationals, and the
script proves an upper bound on

    sup over the real line of | Lambda(z) - sum_i w_i Phi(s_i z) |

and a two-sided enclosure of the minimax value. Every real operation is a ball operation of
python-flint (Arb), whose results are enclosures with proved radii, so each printed inequality is
established and not estimated. The argument has three parts.

1. Completeness. With e(z) = Lambda(z) - sum_i w_i Phi(s_i z) for real weights of any sum, e' has
   at most 2K zeros on [0, oo) (the extremum bound, from the zero count of Kammler 1976, Lemma 4,
   in the variable t = z^2 / 2). The script exhibits 2K disjoint intervals [x_j - r, x_j + r] in
   (0, oo) at whose ends e' has opposite strict signs. Each then holds exactly one zero of e',
   there are no others, and e is monotone between consecutive intervals.
2. The supremum. Hence sup_{z >= 0} |e| is the largest of |e(0)| = |d| / 2, |e(oo)| = |d|, and
   the suprema of |e| over the 2K intervals, where d = 1 - sum_i w_i is the exact unit-sum
   defect of the stored decimals. On an interval the mean value form
   |e(z)| <= |e(x_j)| + r * sup |e'| is used, with sup |e'| a ball enclosure over the interval.
   On the negative half-line e(-z) = d - e(z), which has the same critical points.
3. The enclosure of the minimax. Dividing the weights by their sum gives a member of the family
   whose error differs from e by at most |d|. Its supremum bounds the minimax from above, and the
   de la Vallee Poussin inequality bounds the minimax from below by the smallest |e(x_j)| less
   |d|, given strictly alternating signs at the 2K points, which are checked. With --deltas, the
   stored bound must also lie within 10^-50 of every point of that enclosure, in relative terms,
   so that the stored bound and the minimax value agree to 50 significant digits.

The error is evaluated in the cancellation-free form e(z) = d - L(z) + sum_i w_i Q(s_i z), with
L(z) = 1 / (1 + exp(z)) and Q = 1 - Phi, so that no leading digits cancel in the far tail.

Usage, from the root of a checkout of the package:
    python inst/solver/rigorous_bound_arb.py inst/certs 1 30 --deltas inst/certs/deltas.csv

General form: rigorous_bound_arb.py CERTS_DIR [K_MIN K_MAX] [--deltas FILE], with K_MIN and K_MAX
defaulting to 1 and 30. Requires python-flint, and mpmath for the candidate critical points.

CERTS_DIR holds minimax_kNN.csv (columns i, weight, scale). With --deltas, each proved upper
bound is compared with the stored bound of that file (columns K, Delta) and must not exceed it.
"""
import argparse
import csv
import sys
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx, fmpq

PREC_BITS = 1400      # working precision of every ball, about 420 decimal digits
NEWTON_STEPS = 12
RADIUS = Fraction(1, 10 ** 70)   # half-width of each isolating interval, relative to 1 + x
CLOSE = Fraction(1, 10 ** 50)    # proved relative distance of a stored bound from the minimax


def to_fmpq(text):
    f = Fraction(text)
    return fmpq(f.numerator, f.denominator)


def load(certs, k):
    path = certs / f"minimax_k{k:02d}.csv"
    with open(path, newline="") as fh:
        rows = sorted(csv.DictReader(fh), key=lambda r: Fraction(r["scale"]))
    weights = [to_fmpq(r["weight"]) for r in rows]
    scales = [to_fmpq(r["scale"]) for r in rows]
    if len(rows) != k:
        raise SystemExit(f"{path} has {len(rows)} rows, expected {k}")
    # The enclosure of the minimax value divides the weights by their sum, which stays in the
    # family only for positive weights and distinct positive scales.
    if not (all(w > 0 for w in weights) and all(s > 0 for s in scales) and len(set(scales)) == k):
        raise SystemExit(f"{path}: the weights and scales must be positive and the scales distinct")
    return weights, scales


class Error:
    """The error e, its first two derivatives, on z > 0, for exact rational weights and scales."""

    def __init__(self, weights, scales):
        self.w = [arb(w) for w in weights]
        self.s = [arb(s) for s in scales]
        total = weights[0]
        for w in weights[1:]:
            total = total + w
        self.defect = arb(fmpq(1) - total)
        self.sqrt2 = arb(2).sqrt()
        self.inv_sqrt_2pi = 1 / (2 * arb.pi()).sqrt()

    def logistic_tail(self, z):
        return 1 / (1 + z.exp())

    def e(self, z):
        acc = self.defect - self.logistic_tail(z)
        for w, s in zip(self.w, self.s):
            acc = acc + w * (s * z / self.sqrt2).erfc() / 2
        return acc

    def d1(self, z):
        tail = self.logistic_tail(z)
        acc = tail * (1 - tail)
        for w, s in zip(self.w, self.s):
            acc = acc - w * s * self.inv_sqrt_2pi * (-(s * z) ** 2 / 2).exp()
        return acc

    def d2(self, z):
        tail = self.logistic_tail(z)
        acc = -tail * (1 - tail) * (1 - 2 * tail)
        for w, s in zip(self.w, self.s):
            acc = acc + w * s ** 3 * z * self.inv_sqrt_2pi * (-(s * z) ** 2 / 2).exp()
        return acc


def midpoint(x):
    """The midpoint of a ball as an exact ball of radius zero."""
    return arb(x.mid())


def critical_points(err, k):
    """Approximate zeros of e' on (0, oo). Not rigorous, only a source of candidates."""
    import mpmath as mp

    mp.mp.dps = 60
    w = [mp.mpf(x.mid().str(60, radius=False)) for x in err.w]
    s = [mp.mpf(x.mid().str(60, radius=False)) for x in err.s]

    def d1(z):
        tail = 1 / (1 + mp.e ** z)
        return tail * (1 - tail) - sum(wi * si * mp.npdf(si * z) for wi, si in zip(w, s))

    z_max = mp.mpf(60) + 2 * k
    grid = [mp.mpf(10) ** t for t in mp.linspace(-4, mp.log10(z_max), 400 * k + 4000)]
    values = [d1(z) for z in grid]
    roots = []
    for a, b, fa, fb in zip(grid, grid[1:], values, values[1:]):
        if fa == 0 or fa * fb < 0:
            roots.append(mp.findroot(d1, (a, b), solver="anderson", tol=mp.mpf(10) ** -50))
    return [arb(mp.nstr(r, 55)) for r in roots]


def refine(err, x):
    for _ in range(NEWTON_STEPS):
        x = midpoint(x - err.d1(x) / err.d2(x))
    return x


def certify(certs, k):
    weights, scales = load(certs, k)
    err = Error(weights, scales)
    candidates = critical_points(err, k)
    if len(candidates) != 2 * k:
        return None, f"found {len(candidates)} candidate critical points, expected {2 * k}"
    points = sorted((refine(err, x) for x in candidates), key=lambda x: float(x.mid()))

    radius_scale = arb(fmpq(RADIUS.numerator, RADIUS.denominator))
    upper = abs(err.defect)            # covers |e(0)| = |d| / 2 and |e(oo)| = |d|
    lower = None
    signs = []
    previous_right = arb(0)
    for x in points:
        r = radius_scale * (1 + x)
        left, right = x - r, x + r
        if not (left > previous_right):
            return None, "isolating intervals overlap or leave the open half-line"
        previous_right = right
        d_left, d_right = err.d1(left), err.d1(right)
        opposite = (d_left > 0 and d_right < 0) or (d_left < 0 and d_right > 0)
        if not opposite:
            return None, f"no proved sign change of e' around z = {float(x.mid()):.6g}"
        interval = x + r * arb(0, 1)                 # the ball [x - r, x + r]
        slope = abs(err.d1(interval))                # encloses |e'| on the interval
        value = err.e(x)
        if not (value > 0 or value < 0):
            return None, f"sign of e undecided at z = {float(x.mid()):.6g}"
        signs.append(1 if value > 0 else -1)
        spread = slope * r
        upper = upper.max(abs(value) + spread)                   # positive half-line
        upper = upper.max(abs(err.defect - value) + spread)      # negative half-line
        magnitude = abs(value)
        lower = magnitude if lower is None else lower.min(magnitude)
    if any(a == b for a, b in zip(signs, signs[1:])):
        return None, "the signs at the critical points do not alternate"
    # The mixture with normalised weights differs from e by at most |d|, so its values alternate
    # at the same points only when the smallest extremum exceeds |d|.
    if not (lower > abs(err.defect)):
        return None, "the alternation of the mixture with normalised weights is not proved"
    return {
        "upper": upper,                         # sup over the real line for the stored decimals
        "minimax_upper": upper + abs(err.defect),
        "minimax_lower": lower - abs(err.defect),
        "defect": err.defect,
        "first_sign": signs[0],
        "last_sign": signs[-1],
    }, None


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("certs", type=Path)
    parser.add_argument("k_min", type=int, nargs="?", default=1)
    parser.add_argument("k_max", type=int, nargs="?", default=30)
    parser.add_argument("--deltas", type=Path)
    args = parser.parse_args()
    ctx.prec = PREC_BITS
    if args.k_min > args.k_max:
        parser.error("K_MIN exceeds K_MAX")

    stored = {}
    if args.deltas:
        with open(args.deltas, newline="") as fh:
            stored = {int(r["K"]): r["Delta"] for r in csv.DictReader(fh)}
        missing = [k for k in range(args.k_min, args.k_max + 1) if k not in stored]
        if missing:
            parser.error(f"{args.deltas} has no row for the orders {missing}")
    else:
        print("no --deltas file given: the suprema are enclosed and no stored bound is compared")

    failures = 0
    for k in range(args.k_min, args.k_max + 1):
        result, problem = certify(args.certs, k)
        if result is None:
            failures += 1
            print(f"K={k:2d}  FAIL  {problem}")
            continue
        up = result["upper"]
        line = (f"K={k:2d}  sup|e| <= {up.upper().str(25, radius=False)}  "
                f"minimax in [{result['minimax_lower'].lower().str(25, radius=False)}, "
                f"{result['minimax_upper'].upper().str(25, radius=False)}]  "
                f"|d| <= {abs(result['defect']).upper().str(3, radius=False)}  "
                f"signs {result['first_sign']:+d}..{result['last_sign']:+d}")
        if k in stored:
            bound = arb(to_fmpq(stored[k]))
            holds = up <= bound
            slack = (bound - up) / bound
            low = result["minimax_lower"]
            distance = (bound.max(result["minimax_upper"]) - low) / low
            near = distance < arb(fmpq(CLOSE.numerator, CLOSE.denominator))
            line += (f"  stored bound holds: {bool(holds)}  "
                     f"relative slack <= {slack.upper().str(3, radius=False)}  "
                     f"relative distance from the minimax <= {distance.upper().str(3, radius=False)}")
            if not (holds and near):
                failures += 1
        print(line, flush=True)
    proved = "ALL PROVED" if args.deltas else "ALL ENCLOSED, NO STORED BOUND COMPARED"
    print(proved if failures == 0 else f"{failures} FAILURE(S)")
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
