#!/usr/bin/env python3
"""Proof of the digits of the stored weights and scales, in Arb ball arithmetic.

For each order K the minimax mixture is a solution of the equioscillation system in the 4K + 1
unknowns (w_1..w_K, s_1..s_K, z_1..z_2K, D),

    e(z_j) - sigma_j D = 0  and  e'(z_j) = 0  for j = 1, ..., 2K,      sum_i w_i - 1 = 0,

where e(z) = Lambda(z) - sum_i w_i Phi(s_i z) and sigma_j alternates in sign. The script proves
that this system has a solution in a box of tiny radius around a refined centre, and that every
stored decimal is that solution rounded to 100 significant digits. Every real operation is a ball
operation of python-flint (Arb), so each printed inequality is established and not estimated.

1. Existence. With m the centre, C an approximate inverse of the Jacobian J(m), and X the box
   m + [-r, r], the Krawczyk operator is
       K(X) = m - C F(m) + (I - C J(X)) (X - m).
   If K(X) lies in the interior of X, the system has exactly one solution x* in X (Rump 2010,
   Theorem 13.3). The operator is that of Krawczyk (1969, equation (25)), who uses it to contract
   a box that is assumed to contain a zero. The script evaluates J over the whole box in ball
   arithmetic and checks the inclusion coordinate by coordinate, as
   |C F(m)|_k + sum_l |I - C J(X)|_kl r_l < r_k.
2. The solution is the minimax mixture. The box is checked to hold only positive weights,
   increasing positive scales, increasing positive points z_j, and a positive D. The error of x*
   vanishes at 0 and at infinity, since the weights of x* sum to one exactly. Its derivative has
   at most 2K zeros on the positive half-line (the extremum bound, from the zero count of
   Kammler 1976, Lemma 4, in the variable t = z^2 / 2), so the z_j are all of them, and the
   supremum of |e| is D, attained with
   alternating signs at 2K points. By the de la Vallee Poussin inequality no mixture of K terms
   has a smaller error, and the minimax mixture is unique, so x* is that mixture and D is the
   minimax error.
3. The stored digits. For each stored weight and scale c, with c* its coordinate of x* and
   ulp = 10^(floor(log10 c) - 99) the unit of its 100th significant digit, the script proves
   |c - c*| < ulp / 2, so that c is c* rounded to 100 significant digits. It prints the largest
   ratio |c - c*| / ulp over the order. Every stored decimal is first checked to be a multiple
   of its ulp. A stored decimal that is a power of ten is tested against ulp / 20 instead, since
   just below it the unit of the 100th digit is ten times smaller.

The centre comes from the stored decimals by Newton's method on the same system, with the
points z_j started at the critical points that rigorous_bound_arb.py locates. Nothing in the
proof depends on how the centre was found.

Usage, from the root of a checkout of the package:
    python inst/solver/prove_parameters_arb.py inst/certs 1 30
    python inst/solver/prove_parameters_arb.py inst/certs_31_50 31 50

General form: prove_parameters_arb.py CERTS_DIR [K_MIN K_MAX] [--digits N] [--values FILE], with
K_MIN and K_MAX defaulting to 1 and 30. CERTS_DIR holds minimax_kNN.csv (columns i, weight,
scale). With --values, the proved enclosure of the minimax error of each order is written to FILE
as two decimals (columns K, lower, upper). Requires python-flint, and mpmath for the candidate
critical points. The existence test is Theorem 13.3 of Rump, "Verification methods: Rigorous
results using floating-point arithmetic", Acta Numerica 19 (2010), 287 to 449.
"""
import argparse
import csv
import hashlib
import sys
from fractions import Fraction
from pathlib import Path

from flint import __version__ as FLINT_VERSION
from flint import arb, arb_mat, ctx, fmpq

from rigorous_bound_arb import Error, critical_points, load, refine

PREC_BITS = 1400          # working precision of every ball, about 420 decimal digits
PREC_MAX = 5600           # the precision is doubled up to here when a step does not succeed
NEWTON_STEPS = 12
INFLATIONS = 30
DIGITS = 100              # significant digits of the stored decimals


def midpoint(x):
    return arb(x.mid())


class System:
    """The equioscillation system and its Jacobian at a point or over a box of balls."""

    def __init__(self, order, first_sign):
        self.k = order
        self.n = 4 * order + 1
        self.signs = [first_sign * (-1) ** j for j in range(2 * order)]
        self.sqrt2 = arb(2).sqrt()
        self.inv_sqrt_2pi = 1 / (2 * arb.pi()).sqrt()

    def split(self, x):
        k = self.k
        return x[:k], x[k:2 * k], x[2 * k:4 * k], x[4 * k]

    def evaluate(self, x, jacobian):
        """F(x) as a list, and J(x) as a list of rows when jacobian is true."""
        k, n = self.k, self.n
        w, s, z, level = self.split(x)
        values, rows_e, rows_d = [], [], []
        for j in range(2 * k):
            tail = 1 / (1 + z[j].exp())                     # 1 - Lambda(z_j)
            e = 1 - tail
            d1 = tail * (1 - tail)
            d2 = -tail * (1 - tail) * (1 - 2 * tail)
            row_e = [arb(0)] * n
            row_d = [arb(0)] * n
            for i in range(k):
                t = s[i] * z[j]
                upper_tail = (t / self.sqrt2).erfc() / 2    # 1 - Phi(s_i z_j)
                density = self.inv_sqrt_2pi * (-t * t / 2).exp()
                e = e - w[i] * (1 - upper_tail)
                d1 = d1 - w[i] * s[i] * density
                d2 = d2 + w[i] * s[i] ** 3 * z[j] * density
                if jacobian:
                    row_e[i] = upper_tail - 1
                    row_e[k + i] = -w[i] * z[j] * density
                    row_d[i] = -s[i] * density
                    row_d[k + i] = -w[i] * density * (1 - t * t)
            values.append((e, d1))
            if jacobian:
                row_e[2 * k + j] = d1
                row_e[4 * k] = arb(-self.signs[j])
                row_d[2 * k + j] = d2
                rows_e.append(row_e)
                rows_d.append(row_d)
        out = [e - self.signs[j] * level for j, (e, _) in enumerate(values)]
        out += [d1 for _, d1 in values]
        total = arb(-1)
        for wi in w:
            total = total + wi
        out.append(total)
        rows = rows_e + rows_d + [[arb(1)] * k + [arb(0)] * (3 * k + 1)] if jacobian else []
        return out, rows


def as_matrix(rows):
    n = len(rows)
    return arb_mat(n, len(rows[0]), [entry for row in rows for entry in row])


def column(values):
    return arb_mat(len(values), 1, values)


def start(certs, order):
    """The stored constants with the critical points of their error, and the first sign."""
    weights, scales = load(certs, order)
    err = Error(weights, scales)
    candidates = critical_points(err, order)
    if len(candidates) != 2 * order:
        raise ArithmeticError(
            f"found {len(candidates)} candidate critical points, expected {2 * order}")
    points = sorted((refine(err, x) for x in candidates), key=lambda x: float(x.mid()))
    values = [err.e(x) for x in points]
    if not all(v > 0 or v < 0 for v in values):
        raise ArithmeticError("the sign of the error is undecided at a critical point")
    first_sign = 1 if values[0] > 0 else -1
    level = sum((abs(v) for v in values), arb(0)) / len(values)
    x = [arb(w) for w in weights] + [arb(s) for s in scales] + points + [midpoint(level)]
    return weights, scales, x, first_sign


def newton(system, x):
    """Newton's method on midpoints, for at most NEWTON_STEPS steps and until the relative step
    is below 2^-(precision - 80). Returns the centre and an upper bound of the last relative step.
    The comparison is made on balls, since the threshold is below the range of a double."""
    last = None
    threshold = arb(2) ** (-(ctx.prec - 80))
    for _ in range(NEWTON_STEPS):
        values, rows = system.evaluate(x, jacobian=True)
        step = as_matrix(rows).solve(column(values))
        x = [midpoint(xk - step[k, 0]) for k, xk in enumerate(x)]
        last = arb(0)
        for k, xk in enumerate(x):
            last = last.max(arb((abs(step[k, 0]) / abs(xk)).upper()))
        if last < threshold:
            break
    return x, last


def krawczyk(system, centre):
    """Radii r with K(X) inside the interior of X = centre + [-r, r], or None, and the number
    of enlargements of the box that were made."""
    n = system.n
    values, rows = system.evaluate(centre, jacobian=True)
    inverse = as_matrix(rows).inv()
    approx = arb_mat(n, n, [midpoint(inverse[i, j]) for i in range(n) for j in range(n)])
    shift = approx * column(values)                              # C F(m), as balls
    shift_bound = [arb(abs(shift[k, 0]).upper()) for k in range(n)]
    tiny = arb(2) ** (-(ctx.prec - 40))
    radii = [2 * shift_bound[k] + tiny * abs(centre[k]) for k in range(n)]
    identity = arb_mat(n, n, [arb(1) if i == j else arb(0) for i in range(n) for j in range(n)])
    for enlargements in range(INFLATIONS):
        box = [centre[k] + radii[k] * arb(0, 1) for k in range(n)]
        _, box_rows = system.evaluate(box, jacobian=True)
        defect = identity - approx * as_matrix(box_rows)         # I - C J(X), as balls
        reach = []
        for k in range(n):
            acc = shift_bound[k]
            for l in range(n):
                acc = acc + arb(abs(defect[k, l]).upper()) * radii[l]
            reach.append(arb(acc.upper()))
        if all(reach[k] < radii[k] for k in range(n)):
            return radii, enlargements
        radii = [(reach[k].max(radii[k])) * arb("1.5") for k in range(n)]
    return None, INFLATIONS


def ordered_and_positive(system, centre, radii):
    k = system.k
    box = [centre[i] + radii[i] * arb(0, 1) for i in range(system.n)]
    w, s, z, level = system.split(box)
    increasing = lambda v: all(a < b for a, b in zip(v, v[1:]))
    return (all(wi > 0 for wi in w) and s[0] > 0 and increasing(s) and z[0] > 0 and increasing(z)
            and level > 0 and len(w) == k)


def exact(x):
    """The midpoint of a ball as an exact rational."""
    mantissa, exponent = x.mid().man_exp()
    return Fraction(int(mantissa)) * Fraction(2) ** int(exponent)


def decimal(value, digits, up):
    """A positive rational as a decimal of `digits` significant digits, rounded down or up."""
    u = ulp_of(value, digits)
    count = value / u
    whole = count.numerator // count.denominator
    if up and whole != count:
        whole += 1
    if u >= 1:
        return str(whole * int(u))
    places = len(str(u.denominator)) - 1
    text = str(whole).rjust(places + 1, "0")
    return f"{text[:-places]}.{text[-places:]}"


def ulp_of(value, digits):
    """The unit of the last of `digits` significant digits of a positive rational."""
    exponent = 0
    while value >= 10 ** (exponent + 1):
        exponent += 1
    while value < Fraction(10) ** exponent:
        exponent -= 1
    return Fraction(10) ** (exponent - (digits - 1))


def prove(certs, order, digits):
    weights, scales, x, first_sign = start(certs, order)
    system = System(order, first_sign)
    centre, last = newton(system, x)
    radii, enlargements = krawczyk(system, centre)
    if radii is None:
        raise ArithmeticError("the Krawczyk inclusion is not proved (last Newton step "
                              f"{last.str(3, radius=False)})")
    if not ordered_and_positive(system, centre, radii):
        raise ArithmeticError("positivity or ordering is not proved on the box")
    worst = arb(0)
    rounded = True
    stored = list(weights) + list(scales)
    for i, c in enumerate(stored):
        f = Fraction(int(c.p), int(c.q))
        u = ulp_of(f, digits)
        if (f / u).denominator != 1:
            raise SystemExit(f"order {order}: a stored constant has more than {digits} digits")
        # Just below a power of ten the unit is ten times smaller, so such a constant is the
        # rounded coordinate only within a twentieth of its own unit.
        limit = "0.05" if f == u * 10 ** (digits - 1) else "0.5"
        distance = abs(arb(c) - centre[i]) + radii[i]
        ratio = distance / arb(fmpq(u.numerator, u.denominator))
        worst = worst.max(ratio)
        rounded = rounded and bool(ratio < arb(limit))
    level = centre[system.n - 1]
    radius = radii[system.n - 1]
    relative = arb(0)
    for i in range(system.n):
        relative = relative.max(radii[i] / abs(centre[i]))
    return {
        "lower": exact((level - radius).lower()),
        "upper": exact((level + radius).upper()),
        "relative_radius": relative,
        "worst": worst,
        "rounded": rounded,
        "first_sign": first_sign,
        "last_step": last,
        "enlargements": enlargements,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("certs", type=Path)
    parser.add_argument("k_min", type=int, nargs="?", default=1)
    parser.add_argument("k_max", type=int, nargs="?", default=30)
    parser.add_argument("--digits", type=int, default=DIGITS)
    parser.add_argument("--values", type=Path)
    args = parser.parse_args()
    if args.k_min > args.k_max:
        parser.error("K_MIN exceeds K_MAX")

    print(f"prove_parameters_arb.py {' '.join(sys.argv[1:])}")
    print(f"python-flint {FLINT_VERSION}, {PREC_BITS} bits, {args.digits} digits, constants from "
          f"{args.certs.resolve()}", flush=True)
    failures = 0
    enclosures = []
    for k in range(args.k_min, args.k_max + 1):
        source = args.certs / f"minimax_k{k:02d}.csv"
        if source.is_file():
            print(f"K={k:2d}  {source.name} sha256 "
                  f"{hashlib.sha256(source.read_bytes()).hexdigest()}", flush=True)
        result, problem = None, None
        precision = PREC_BITS
        while result is None and precision <= PREC_MAX:
            ctx.prec = precision
            try:
                result = prove(args.certs, k, args.digits)
            except (ArithmeticError, ZeroDivisionError) as exc:
                problem = f"{exc} at {precision} bits"
                precision *= 2
        if result is None:
            failures += 1
            print(f"K={k:2d}  FAIL  {problem}", flush=True)
            continue
        if not result["rounded"]:
            failures += 1
        enclosures.append((k, result["lower"], result["upper"]))
        radius = result["relative_radius"].upper().str(3, radius=False)
        print(f"K={k:2d}  solution proved in a box of relative radius <= {radius}  "
              f"minimax error in [{decimal(result['lower'], 30, False)}, "
              f"{decimal(result['upper'], 30, True)}]  "
              f"largest |stored - minimiser| <= {result['worst'].upper().str(6, radius=False)} units "
              f"of digit {args.digits}  every constant correctly rounded: {result['rounded']}  "
              f"({ctx.prec} bits, last Newton step {result['last_step'].str(3, radius=False)}, "
              f"{result['enlargements']} enlargement(s) of the box)", flush=True)
    if args.values and enclosures:
        with open(args.values, "w", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(["K", "lower", "upper"])
            for k, low, up in enclosures:
                writer.writerow([k, decimal(low, args.digits + 20, False),
                                 decimal(up, args.digits + 20, True)])
    print("ALL PROVED" if failures == 0 else f"{failures} FAILURE(S)")
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
