"""Strict K-term minimax normal scale mixtures by cross-K extrapolation and Remez exchange.

The family is f(z) = sum_i w_i Phi(s_i z) with w_i > 0, sum_i w_i = 1, and distinct positive scales,
approximating the logistic distribution function Lambda on z > 0. The error e = Lambda - f of the
minimax of order K equioscillates at 2K points. This script climbs in K. For each order it

1. extrapolates the weights, the scales, and the 2K extrema from the three orders below, each order
   being described by smooth profiles in the rank fraction (i - 1/2) / order,
2. solves the fixed-reference system e(x_j) = (-1)^j h for the weights, the scales, and the level h by
   Newton's method with the exact Jacobian in multiple precision,
3. moves the reference to the extrema of the new error and repeats (the Remez exchange),
4. verifies on a scan of the half-line that the error has exactly 2K sign runs and no value above h,
5. repeats the solve at a higher precision and reports the number of digits on which the two agree.

Newton's method is invariant under recombination of the equations, so the ill-conditioning of the
collocation matrix costs digits and leaves the region of convergence wide. That is why the linear
solves run in multiple precision with no damping term, in contrast to a Levenberg-Marquardt polish.

When the direct solve fails, the script falls back on a homotopy in the target, T_theta =
(1 - theta) m + theta Lambda, where m is the extrapolated mixture. As theta tends to zero the problem
becomes linear Chebyshev approximation of Lambda - m from the tangent space at m, which is a Haar
space, and the solution is then continued to theta = 1.

Errors are evaluated in the cancellation-free tail form, valid for weights of unit sum,

    e(z) = sum_i w_i Q(s_i z) - (1 - theta) sum_i wm_i Q(sm_i z) - theta / (1 + exp(z)),

with Q the upper tail of the standard normal distribution.

Inputs are the certified constants `<certs>/minimax_kNN.csv` (two-digit order, the layout of the
package's `inst/certs`) with the bounds of `<certs>/deltas.csv`, and the orders this script has already
written to `<out>`. The certificate directory stores no extrema, so the 2K alternation points of a
certified order are located by a scan of its error. Outputs per order, in `<out>`:

    minimax_k{K}_ascent.csv           i, weight, scale (scales descending, as in the certified files)
    minimax_k{K}_ascent_extrema.csv   j, z, e_at_z, sign
    minimax_k{K}_ascent_delta.txt     key=value summary

An order whose three files exist is skipped, so an interrupted run resumes where it stopped. The
lowest order that can be computed is 4, since each order starts from the three below it.

Usage, from the root of a checkout of the package:
    python inst/solver/remez_ascent.py --kmin 12 --kmax 22 --out remez_ascent
    python inst/solver/remez_ascent.py --kmin 5 --kmax 5 --out check    (reproduces a certified order)
    python inst/solver/remez_ascent.py --kmin 8 --kmax 8 --method homotopy --out check
"""

import argparse
import csv
import sys
import time
from pathlib import Path

import mpmath as mp


class Fail(Exception):
    """A solver stage did not converge or left the interior of the family."""


# ----------------------------------------------------------------------------------------------------
# Elementary functions
# ----------------------------------------------------------------------------------------------------

def Q(x):
    return mp.erfc(x / mp.sqrt(2)) / 2


def phi(x):
    return mp.exp(-(x * x) / 2) / mp.sqrt(2 * mp.pi)


def logistic_tail(z):
    return 1 / (1 + mp.exp(z))


def mix_tail(w, s, z):
    return mp.fsum(wi * Q(si * z) for wi, si in zip(w, s))


def mix_d1(w, s, z):
    return mp.fsum(wi * si * phi(si * z) for wi, si in zip(w, s))


def mix_d2(w, s, z):
    return -z * mp.fsum(wi * si ** 3 * phi(si * z) for wi, si in zip(w, s))


class Err:
    """Error T_theta - f of the mixture (w, s), with its first two derivatives in z."""

    def __init__(self, w, s, wm=None, sm=None, theta=None):
        self.w, self.s, self.wm, self.sm = w, s, wm, sm
        self.theta = mp.mpf(1) if theta is None else theta

    def e(self, z):
        t = self.theta
        val = mix_tail(self.w, self.s, z) - t * logistic_tail(z)
        if t != 1:
            val -= (1 - t) * mix_tail(self.wm, self.sm, z)
        return val

    def d1(self, z):
        t = self.theta
        L = logistic_tail(z)
        val = -mix_d1(self.w, self.s, z) + t * L * (1 - L)
        if t != 1:
            val += (1 - t) * mix_d1(self.wm, self.sm, z)
        return val

    def d2(self, z):
        t = self.theta
        L = logistic_tail(z)
        val = -mix_d2(self.w, self.s, z) + t * L * (1 - L) * (2 * L - 1)
        if t != 1:
            val += (1 - t) * mix_d2(self.wm, self.sm, z)
        return val


def tangent(w, s, ie, z, order=0):
    """Tangent basis of the family at (w, s) with weight ie eliminated, differentiated `order` times.

    The list holds d f / d w_i for i != ie, then d f / d s_i for every i.
    """
    n = len(w)
    out = []
    if order == 0:
        qe = Q(s[ie] * z)
        out += [qe - Q(s[i] * z) for i in range(n) if i != ie]
        out += [w[i] * z * phi(s[i] * z) for i in range(n)]
    elif order == 1:
        pe = s[ie] * phi(s[ie] * z)
        out += [s[i] * phi(s[i] * z) - pe for i in range(n) if i != ie]
        out += [w[i] * phi(s[i] * z) * (1 - (s[i] * z) ** 2) for i in range(n)]
    else:
        pe = s[ie] ** 3 * z * phi(s[ie] * z)
        out += [pe - s[i] ** 3 * z * phi(s[i] * z) for i in range(n) if i != ie]
        out += [w[i] * phi(s[i] * z) * s[i] ** 2 * z * ((s[i] * z) ** 2 - 3) for i in range(n)]
    return out


class LinErr:
    """Linearised error r0 - sum_k q_k v_k at m, with r0 = Lambda - m and v_k the tangent basis at m."""

    def __init__(self, wm, sm, ie, q):
        self.wm, self.sm, self.ie, self.q = wm, sm, ie, q

    def _comb(self, z, order):
        return mp.fsum(qk * vk for qk, vk in zip(self.q, tangent(self.wm, self.sm, self.ie, z, order)))

    def e(self, z):
        return mix_tail(self.wm, self.sm, z) - logistic_tail(z) - self._comb(z, 0)

    def d1(self, z):
        L = logistic_tail(z)
        return -mix_d1(self.wm, self.sm, z) + L * (1 - L) - self._comb(z, 1)

    def d2(self, z):
        L = logistic_tail(z)
        return -mix_d2(self.wm, self.sm, z) + L * (1 - L) * (2 * L - 1) - self._comb(z, 2)


# ----------------------------------------------------------------------------------------------------
# Extrema and the exchange
# ----------------------------------------------------------------------------------------------------

def root_d1(err, a, b):
    """Zero of e' in [a, b] by Newton's method safeguarded with bisection. None without a sign change."""
    fa, fb = err.d1(a), err.d1(b)
    if fa == 0:
        return a
    if fb == 0:
        return b
    if mp.sign(fa) == mp.sign(fb):
        return None
    x = (a + b) / 2
    tol = mp.mpf(10) ** (-(mp.mp.dps - 12))
    # The budget covers pure bisection at the working precision, which is what remains when every
    # Newton iterate leaves the bracket (a root that sits on an end of the bracket does this).
    for _ in range(4 * mp.mp.prec + 100):
        fx = err.d1(x)
        if fx == 0:
            return x
        if mp.sign(fx) == mp.sign(fa):
            a, fa = x, fx
        else:
            b, fb = x, fx
        d2 = err.d2(x)
        xn = x - fx / d2 if d2 != 0 else None
        if xn is None or not (a < xn < b):
            xn = (a + b) / 2
        if abs(xn - x) <= tol * abs(x):
            return xn
        x = xn
    return x


def scan_lobes(err, zlo, zhi, npts):
    """Sign runs of the error on a grid uniform in sqrt(z). One (x, e(x)) per run, at its largest |e|."""
    a, b = mp.sqrt(zlo), mp.sqrt(zhi)
    zs = [(a + (b - a) * g / npts) ** 2 for g in range(npts + 1)]
    es = [err.e(z) for z in zs]
    lobes = []
    start = 0
    for g in range(1, npts + 2):
        if g == npts + 1 or mp.sign(es[g]) != mp.sign(es[start]):
            gm = max(range(start, g), key=lambda k: abs(es[k]))
            x = root_d1(err, zs[max(gm - 1, 0)], zs[min(gm + 1, npts)])
            if x is None:
                x = zs[gm]
            lobes.append((x, err.e(x)))
            start = g
    return lobes


def select_reference(lobes, N):
    """Reduce an alternating list of lobes to N alternating points, dropping the small ones."""
    L = list(lobes)
    while len(L) > N:
        k = min(range(len(L)), key=lambda i: abs(L[i][1]))
        interior = 0 < k < len(L) - 1
        if interior and len(L) - N >= 2:
            j = k - 1 if abs(L[k - 1][1]) < abs(L[k + 1][1]) else k + 1
            for idx in sorted((k, j), reverse=True):
                L.pop(idx)
        else:
            if interior:
                k = 0 if abs(L[0][1]) < abs(L[-1][1]) else len(L) - 1
            L.pop(k)
    return L


def local_extremum(err, x, lo, hi, sgn):
    """Extremum of sgn * e nearest to x inside (lo, hi).

    Newton's method on e' from x is tried first and accepted when it converges inside (lo, hi) through
    points where sgn * e is concave. Otherwise the search marches uphill to bracket e' = 0 and solves.
    """
    tol = mp.mpf(10) ** (-(mp.mp.dps - 12))
    z = x
    for _ in range(60):
        d2 = err.d2(z)
        if d2 * sgn >= 0:
            break
        zn = z - err.d1(z) / d2
        if not (lo < zn < hi):
            break
        if abs(zn - z) <= tol * abs(z):
            return zn
        z = zn
    d = err.d1(x) * sgn
    if d == 0:
        return x
    up = d > 0
    step = ((hi if up else lo) - x) / 8
    a = x
    for _ in range(7):
        b = a + step
        if (err.d1(b) * sgn > 0) != up:
            r = root_d1(err, min(a, b), max(a, b))
            return r if r is not None else b
        a = b
    return a


def update_reference(err, X, sig):
    N = len(X)
    out = []
    for j, x in enumerate(X):
        lo = X[j - 1] if j > 0 else x / 4
        hi = X[j + 1] if j < N - 1 else x * 2
        out.append(local_extremum(err, x, lo, hi, sig[j]))
    return out


# ----------------------------------------------------------------------------------------------------
# The fixed-reference system
# ----------------------------------------------------------------------------------------------------

def collocation(w, s, ie, X, sig):
    """Matrix [V | sigma]. Rows are reference points, columns the tangent basis and the sign vector."""
    N = len(X)
    A = mp.matrix(N, N)
    for j, x in enumerate(X):
        for k, v in enumerate(tangent(w, s, ie, x, 0)):
            A[j, k] = v
        A[j, N - 1] = sig[j]
    return A


def apply_step(w, s, ie, d, scale=1):
    n = len(w)
    w2, s2 = list(w), list(s)
    k = 0
    for i in range(n):
        if i != ie:
            w2[i] = w[i] + scale * d[k]
            k += 1
    for i in range(n):
        s2[i] = s[i] + scale * d[k]
        k += 1
    w2[ie] = 1 - mp.fsum(w2[i] for i in range(n) if i != ie)
    return w2, s2


def rel_step(w, s, ie, d):
    """Largest relative change that the step d makes to any weight or scale."""
    n = len(w)
    k = 0
    r = mp.mpf(0)
    for i in range(n):
        if i != ie:
            r = max(r, abs(d[k]) / w[i])
            k += 1
    for i in range(n):
        r = max(r, abs(d[k]) / s[i])
        k += 1
    return r


def interior(w, s):
    return min(w) > 0 and min(s) > 0 and all(s[i] < s[i + 1] for i in range(len(s) - 1))


def inner_newton(w, s, h, X, sig, tol, wm=None, sm=None, theta=None, maxit=80, cap=mp.mpf("0.2")):
    """Newton's method for e(x_j) = sig_j h in the unknowns (w, s, h), on a fixed reference.

    The update solves [V | sigma] (dp, dh) = G with G_j = e(x_j) - sig_j h. A step that would change a
    parameter by more than the relative cap is shortened to the cap.
    """
    n = len(w)
    ie = max(range(n), key=lambda i: w[i])
    r = None
    for it in range(maxit):
        err = Err(w, s, wm, sm, theta)
        G = mp.matrix([err.e(x) - sg * h for x, sg in zip(X, sig)])
        d = mp.lu_solve(collocation(w, s, ie, X, sig), G)
        r = rel_step(w, s, ie, d)
        scale = min(mp.mpf(1), cap / r) if r > 0 else mp.mpf(1)
        w, s = apply_step(w, s, ie, d, scale)
        h = h + scale * d[len(X) - 1]
        if not interior(w, s):
            raise Fail(f"inner Newton left the interior at iteration {it}")
        if r < tol:
            return w, s, h, it + 1
    raise Fail(f"inner Newton did not converge in {maxit} iterations, last relative step {mp.nstr(r, 3)}")


def remez(w, s, h, X, sig, tol, wm=None, sm=None, theta=None, maxout=40, log=None):
    """Solve the fixed-reference system, move the reference to the local extrema, and repeat."""
    newton_its = 0
    for out in range(maxout):
        w, s, h, its = inner_newton(w, s, h, X, sig, tol, wm, sm, theta)
        newton_its += its
        Xn = update_reference(Err(w, s, wm, sm, theta), X, sig)
        move = max(abs(a - b) / b for a, b in zip(Xn, X))
        X = Xn
        if log:
            log(f"    exchange {out:2d}: Newton iterations {its:2d}, reference moved "
                f"{mp.nstr(move, 3):>9s}, h = {mp.nstr(h, 12)}")
        if move < tol:
            return w, s, h, X, out + 1, newton_its
    raise Fail(f"the reference was still moving after {maxout} exchanges")


def global_scan(w, s, h, X, wm=None, sm=None, theta=None, per_lobe=60):
    """Scan the half-line. Returns (sup|e| / |h|, the lobes)."""
    smin = s[0] if sm is None else min(s[0], sm[0])
    lobes = scan_lobes(Err(w, s, wm, sm, theta), X[0] / 400, 14 / smin, per_lobe * (len(X) + 4))
    return max(abs(e) for _, e in lobes) / abs(h), lobes


def remez_global(w, s, h, X, sig, tol, wm=None, sm=None, theta=None, log=None, per_lobe=60):
    """Remez with a scan of the whole half-line after each convergence, exchanging when the scan objects."""
    N = len(X)
    exchanges = newton_its = 0
    loose = mp.mpf(10) ** (-(mp.mp.dps // 2 - 10))
    for rnd in range(25):
        w, s, h, X, ex, its = remez(w, s, h, X, sig, tol, wm, sm, theta, log=log)
        exchanges += ex
        newton_its += its
        ratio, lobes = global_scan(w, s, h, X, wm, sm, theta, per_lobe)
        if log:
            log(f"    scan {rnd}: sup|e|/|h| - 1 = {mp.nstr(ratio - 1, 3)}, sign runs {len(lobes)} "
                f"(need {N})")
        if ratio - 1 < loose and len(lobes) == N:
            return w, s, abs(h), X, sig, exchanges, newton_its
        if len(lobes) < N:
            raise Fail(f"the scan found {len(lobes)} sign runs, fewer than the {N} required")
        ref = select_reference(lobes, N)
        X = [x for x, _ in ref]
        first = 1 if ref[0][1] > 0 else -1
        sig = [first * (-1) ** j for j in range(N)]
        h = abs(h)
    raise Fail("the global exchange did not settle in 25 rounds")


# ----------------------------------------------------------------------------------------------------
# Data and extrapolation
# ----------------------------------------------------------------------------------------------------

def read_pairs(csv_path):
    """Weights and scales of a mixture file, ordered by increasing scale."""
    w, s = [], []
    with open(csv_path, newline="") as fh:
        for row in csv.DictReader(fh):
            w.append(mp.mpf(row["weight"]))
            s.append(mp.mpf(row["scale"]))
    order = sorted(range(len(s)), key=lambda i: s[i])
    return [w[i] for i in order], [s[i] for i in order]


def read_mixture(csv_path, extrema_path):
    w, s = read_pairs(csv_path)
    X = []
    with open(extrema_path, newline="") as fh:
        for row in csv.DictReader(fh):
            X.append(mp.mpf(row["z"]))
    return w, s, X


def cert_file(K, certs):
    return certs / f"minimax_k{K:02d}.csv"


def cert_extrema(w, s):
    """The 2K alternation points of a certified mixture, located by a scan of its error."""
    K = len(w)
    lobes = scan_lobes(Err(w, s), mp.mpf("1e-3"), 14 / s[0], 60 * (2 * K + 4))
    if len(lobes) != 2 * K:
        raise SystemExit(f"K = {K}: the scan of the certified mixture found {len(lobes)} sign runs, "
                         f"not {2 * K}")
    return [x for x, _ in lobes]


def load_order(K, certs, out):
    """An order written by this script takes precedence over a certified file of the same order."""
    own = out / f"minimax_k{K}_ascent.csv"
    if own.exists():
        return read_mixture(own, out / f"minimax_k{K}_ascent_extrema.csv")
    w, s = read_pairs(cert_file(K, certs))
    return w, s, cert_extrema(w, s)


def lagrange(xs, ys, x):
    total = mp.mpf(0)
    for i, (xi, yi) in enumerate(zip(xs, ys)):
        term = yi
        for j, xj in enumerate(xs):
            if j != i:
                term *= (x - xj) / (xi - xj)
        total += term
    return total


def local_interp(xs, ys, x):
    """Cubic interpolation on the four nodes nearest to x, extrapolating at the two ends."""
    n = len(xs)
    if n <= 4:
        return lagrange(xs, ys, x)
    k = min(range(n), key=lambda i: abs(xs[i] - x))
    lo = min(max(k - 1 - (1 if xs[k] > x else 0), 0), n - 4)
    return lagrange(xs[lo:lo + 4], ys[lo:lo + 4], x)


def predict(K, certs, out):
    """Extrapolate (w, s, X) at order K from the orders K-1, K-2, and K-3.

    The logarithms of the scales, the weights, and the extrema of each order are interpolated in the
    rank fraction and then extrapolated quadratically in the order at fixed rank fraction.
    """
    below = [load_order(K - d, certs, out) for d in (1, 2, 3)]

    def profile(values, n_out):
        m = len(values)
        xi_src = [(mp.mpf(i) + mp.mpf(1) / 2) / m for i in range(m)]
        logs = [mp.log(v) for v in values]
        return [local_interp(xi_src, logs, (mp.mpf(i) + mp.mpf(1) / 2) / n_out) for i in range(n_out)]

    def extrap(component, n_out):
        a1, a2, a3 = (profile(order[component], n_out) for order in below)
        return [mp.exp(3 * p - 3 * q + r) for p, q, r in zip(a1, a2, a3)]

    w = extrap(0, K)
    total = mp.fsum(w)
    return [v / total for v in w], extrap(1, K), extrap(2, 2 * K)


# ----------------------------------------------------------------------------------------------------
# Solvers for one order
# ----------------------------------------------------------------------------------------------------

def solve_direct(K, guess, tol, log):
    w, s, X = guess
    sig = [(-1) ** j for j in range(2 * K)]
    return remez_global(w, s, mp.mpf(0), X, sig, tol, log=log)


def linear_start(wm, sm, X, log):
    """Linear Remez on the tangent space at m for r0 = Lambda - m. Returns (q, eta, X, sig, ie)."""
    n = len(wm)
    N = 2 * n
    ie = max(range(n), key=lambda i: wm[i])
    sig = [(-1) ** j for j in range(N)]
    for it in range(60):
        A = collocation(wm, sm, ie, X, sig)
        r0 = mp.matrix([mix_tail(wm, sm, x) - logistic_tail(x) for x in X])
        sol = mp.lu_solve(A, r0)
        q, eta = [sol[k] for k in range(N - 1)], sol[N - 1]
        lobes = scan_lobes(LinErr(wm, sm, ie, q), X[0] / 400, 14 / sm[0], 24 * (N + 4))
        if len(lobes) < N:
            raise Fail(f"linear start found {len(lobes)} sign runs, fewer than the {N} required")
        ref = select_reference(lobes, N)
        ratio = max(abs(e) for _, e in lobes) / abs(eta)
        log(f"    linear Remez {it:2d}: eta = {mp.nstr(eta, 8)}, sup/|eta| - 1 = {mp.nstr(ratio - 1, 3)}")
        X = [x for x, _ in ref]
        if ratio - 1 < mp.mpf(10) ** (-12):
            if eta < 0:
                sig, eta = [-v for v in sig], -eta
            return q, eta, X, sig, ie
    raise Fail("the linear Remez start did not converge")


def solve_homotopy(K, guess, tol, log, max_steps=20000):
    """Continue the minimax of T_theta = (1 - theta) m + theta Lambda from theta near 0 to theta = 1."""
    wm, sm, X = guess
    N = 2 * K
    one = mp.mpf(1)
    q, eta, X, sig, ie = linear_start(wm, sm, X, log)
    theta = min(mp.mpf("1e-3") / rel_step(wm, sm, ie, q), mp.mpf("0.5"))
    w, s = apply_step(wm, sm, ie, q, theta)
    h = theta * eta
    w, s, h, X, _, its = remez(w, s, h, X, sig, tol, wm, sm, theta)
    exchanges, newton_its = 0, its
    log(f"    homotopy starts at theta = {mp.nstr(theta, 4)}, h = {mp.nstr(h, 8)}")
    step_rel = mp.mpf("0.05")
    for nstep in range(1, max_steps + 1):
        # Tangent predictor in theta, from [V | sigma] (dp, dh) = r0(X) d(theta).
        ie = max(range(K), key=lambda i: w[i])
        r0 = mp.matrix([mix_tail(wm, sm, x) - logistic_tail(x) for x in X])
        d = mp.lu_solve(collocation(w, s, ie, X, sig), r0)
        speed = rel_step(w, s, ie, d)
        while True:
            th2 = theta + min(step_rel / speed, 1 - theta)
            if 1 - th2 < mp.mpf(10) ** (-(mp.mp.dps - 20)):
                th2 = one
            try:
                w2, s2 = apply_step(w, s, ie, d, th2 - theta)
                if not interior(w2, s2):
                    raise Fail("the predictor left the interior")
                h2 = h + (th2 - theta) * d[N - 1]
                w2, s2, h2, X2, _, its = remez(w2, s2, h2, X, sig, tol, wm, sm, th2)
                break
            except Fail as exc:
                step_rel /= 2
                if step_rel < mp.mpf("1e-14"):
                    raise Fail(f"the step collapsed at theta = {mp.nstr(theta, 10)} ({exc})")
        w, s, h, X, theta = w2, s2, h2, X2, th2
        newton_its += its
        ratio, lobes = global_scan(w, s, h, X, wm, sm, theta, per_lobe=24)
        note = ""
        if ratio - 1 > mp.mpf("1e-9"):
            ref = select_reference(lobes, N)
            X = [x for x, _ in ref]
            first = 1 if ref[0][1] > 0 else -1
            sig = [first * (-1) ** j for j in range(N)]
            w, s, h, X, _, its = remez(w, s, abs(h), X, sig, tol, wm, sm, theta)
            newton_its += its
            exchanges += 1
            note = f", exchanged (sup/h - 1 was {mp.nstr(ratio - 1, 3)})"
        log(f"    step {nstep:5d}: theta = {mp.nstr(theta, 12)}, 1 - theta = {mp.nstr(1 - theta, 3)}, "
            f"h = {mp.nstr(h, 10)}, step {mp.nstr(step_rel, 2)}{note}")
        if theta == 1:
            w, s, h, X, sig, ex, its = remez_global(w, s, h, X, sig, tol, log=log)
            return w, s, h, X, sig, exchanges + ex, newton_its + its
        if its <= 6:
            step_rel = min(step_rel * 2, mp.mpf("0.5"))
    raise Fail(f"the homotopy did not reach theta = 1 in {max_steps} steps")


# ----------------------------------------------------------------------------------------------------
# One order, from the extrapolated guess to the written files
# ----------------------------------------------------------------------------------------------------

def agreement_digits(a, b):
    worst = max(abs(x - y) / abs(y) for x, y in zip(a, b))
    return mp.inf if worst == 0 else -mp.log10(worst)


def delta_of(path):
    for line in path.read_text().splitlines():
        if line.startswith("Delta_K="):
            return mp.mpf(line.split("=", 1)[1])
    raise SystemExit(f"no Delta_K in {path}")


def stored_delta(K, certs):
    """The bound of order K in `<certs>/deltas.csv`."""
    with open(certs / "deltas.csv", newline="") as fh:
        for row in csv.DictReader(fh):
            if int(row["K"]) == K:
                return mp.mpf(row["Delta"])
    raise SystemExit(f"no row for K = {K} in {certs / 'deltas.csv'}")


def previous_delta(K, certs, out):
    own = out / f"minimax_k{K}_ascent_delta.txt"
    return delta_of(own) if own.exists() else stored_delta(K, certs)


def run_order(K, args, log):
    certs, out = Path(args.certs), Path(args.out)
    dps_work = args.dps_base + args.dps_step * max(K - 12, 0)
    dps_hi = dps_work + args.dps_extra
    t0 = time.time()
    mp.mp.dps = dps_work
    tol = mp.mpf(10) ** (-(dps_work // 2))
    guess = predict(K, certs, out)
    method = args.method
    log(f"K = {K}: working precision {dps_work} digits, polish at {dps_hi}, method {method}")
    if method == "direct":
        try:
            w, s, h, X, sig, exchanges, newton_its = solve_direct(K, guess, tol, log)
        except Fail as exc:
            log(f"  the direct solve failed ({exc}), falling back on the target homotopy")
            method = "homotopy"
    if method == "homotopy":
        w, s, h, X, sig, exchanges, newton_its = solve_homotopy(K, guess, tol, log)
    t_work = time.time() - t0

    # Repeat at the higher precision, starting from the working-precision solution.
    w_lo, s_lo, h_lo = list(w), list(s), h
    mp.mp.dps = dps_hi
    tol_hi = mp.mpf(10) ** (-(dps_hi // 2))
    log(f"  repeat at {dps_hi} digits")
    w, s, h, X, sig, _, _ = remez_global(w, s, h, X, sig, tol_hi, log=log, per_lobe=args.per_lobe)
    agree = min(agreement_digits(w_lo, w), agreement_digits(s_lo, s), agreement_digits([h_lo], [h]))

    err = Err(w, s)
    vals = [err.e(x) for x in X]
    delta = max(abs(v) for v in vals)
    spread = 1 - min(abs(v) for v in vals) / delta
    alternating = all(mp.sign(vals[j]) == -mp.sign(vals[j + 1]) for j in range(2 * K - 1))
    ratio, lobes = global_scan(w, s, delta, X, per_lobe=args.per_lobe)
    prev = previous_delta(K - 1, certs, out)
    checks = {
        "sign_runs_equal_2K": len(lobes) == 2 * K,
        "extrema_alternate": bool(alternating),
        "no_value_above_level": ratio - 1 < mp.mpf(10) ** (-(dps_hi // 2 - 10)),
        "weights_positive_scales_distinct": interior(w, s),
        "strictly_below_previous_order": delta < prev,
        "face_ratio_below_0.498": delta / prev < mp.mpf("0.498"),
    }
    ok = all(checks.values())
    digits = dps_hi - 20
    out.mkdir(parents=True, exist_ok=True)
    stem = out / f"minimax_k{K}_ascent"
    if not ok:
        stem = out / f"minimax_k{K}_FAILED"
    with open(f"{stem}.csv", "w", newline="") as fh:
        fh.write("i,weight,scale\n")
        for rank, i in enumerate(reversed(range(K)), start=1):
            fh.write(f"{rank},{mp.nstr(w[i], digits)},{mp.nstr(s[i], digits)}\n")
    with open(f"{stem}_extrema.csv", "w", newline="") as fh:
        fh.write("j,z,e_at_z,sign\n")
        for j, (x, v) in enumerate(zip(X, vals), start=1):
            fh.write(f"{j},{mp.nstr(x, digits)},{mp.nstr(v, digits)},{'+' if v > 0 else '-'}\n")
    certified = cert_file(K, certs)
    lines = [
        f"K={K}",
        f"Delta_K={mp.nstr(delta, digits)}",
        f"ratio_to_previous_order={mp.nstr(delta / prev, 12)}",
        f"relative_spread_of_extrema={mp.nstr(spread, 4)}",
        f"sign_first_positive={vals[0] > 0}",
        f"min_weight={mp.nstr(min(w), 12)}",
        f"scale_range={mp.nstr(s[0], 12)},{mp.nstr(s[-1], 12)}",
        f"last_extremum={mp.nstr(X[-1], 12)}",
        f"method={method}",
        f"mp_dps_work={dps_work}",
        f"mp_dps_polish={dps_hi}",
        f"digits_agreeing_between_precisions={mp.nstr(agree, 5)}",
        f"remez_exchanges={exchanges}",
        f"newton_iterations={newton_its}",
        f"seconds_work={t_work:.1f}",
        f"seconds_total={time.time() - t0:.1f}",
    ] + [f"check_{name}={value}" for name, value in checks.items()]
    if certified.exists():
        wc, sc = read_pairs(certified)
        both = min(agreement_digits(w, wc), agreement_digits(s, sc))
        lines.append(f"digits_agreeing_with_certified_file={mp.nstr(both, 5)}")
    lines.append(f"status={'PASS' if ok else 'FAIL'}")
    Path(f"{stem}_delta.txt").write_text("\n".join(lines) + "\n")
    log(f"  K = {K} {'PASS' if ok else 'FAIL'}: Delta = {mp.nstr(delta, 25)}, ratio to K - 1 = "
        f"{mp.nstr(delta / prev, 8)}, spread {mp.nstr(spread, 3)}, min weight {mp.nstr(min(w), 5)}, "
        f"agreement {mp.nstr(agree, 5)} digits, {time.time() - t0:.0f} s")
    for name, value in checks.items():
        if not value:
            log(f"  FAILED CHECK: {name}")
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--kmin", type=int, required=True)
    ap.add_argument("--kmax", type=int, required=True)
    ap.add_argument("--certs", default="inst/certs",
                    help="directory of the certified minimax_kNN.csv files and deltas.csv")
    ap.add_argument("--out", default="remez_ascent", help="directory for the computed orders")
    ap.add_argument("--method", choices=("direct", "homotopy"), default="direct")
    ap.add_argument("--dps-base", type=int, default=160, help="working digits at K <= 12")
    ap.add_argument("--dps-step", type=int, default=10, help="further working digits per order above 12")
    ap.add_argument("--dps-extra", type=int, default=60, help="further digits of the repeat solve")
    ap.add_argument("--per-lobe", type=int, default=60, help="scan points per sign run in the final scans")
    args = ap.parse_args()
    if args.kmin < 4:
        ap.error("--kmin must be at least 4, since each order starts from the three below it")

    def log(msg):
        print(msg, flush=True)

    log(f"mpmath backend {mp.libmp.BACKEND}, orders {args.kmin} to {args.kmax}, output {args.out}")
    for K in range(args.kmin, args.kmax + 1):
        done = Path(args.out) / f"minimax_k{K}_ascent_delta.txt"
        if done.exists():
            log(f"K = {K}: already written, skipped")
            continue
        if not run_order(K, args, log):
            sys.exit(f"K = {K} failed its checks, stopping the ascent")


if __name__ == "__main__":
    main()
