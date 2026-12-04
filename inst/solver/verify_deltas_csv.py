"""Recompute every shipped bound in inst/certs/deltas.csv from the shipped constants.

For each K in deltas.csv, load the paired certificate CSV minimax_kNN.csv (weights
and scales as exact decimal strings), evaluate the error
e(z) = Lambda(z) - sum_i w_i Phi(s_i z) in mpmath, locate every critical point of e
on (0, Z_MAX] by a dense sign-change scan of e'(z) at scanning precision with
bisection refinement at high precision, and report

    Delta_K = max over critical points z_j of max(|e(z_j)|, |e(-z_j)|)

to 70 significant digits, the number of critical points found, a tail check, and
whether the stored Delta string is that value rounded up at its last digit.

Both half-lines enter because the shipped decimal weights do not sum exactly to
one. With d = 1 - sum_i w_i, the error satisfies e(-z) = d - e(z), so e' is even,
the critical points of the negative half-line are the mirror images of those
found, and the value there is d - e(z_j). The limits are e(0) = d / 2,
e(+infinity) = d, and e(-infinity) = 0, each at most |d| in magnitude. A scan of
(0, Z_MAX] alone would understate the supremum over the real line by up to |d|.

For every row whose cert_form is STRICT the script also runs the completeness test,
n_crit = 2K with strictly alternating signs, and reports the relative spread
1 - min_j |e(z_j)| / max_j |e(z_j)| of the alternation.

Delta_K is the supremum of |e| for the exact decimal constants shipped, so the
recomputation must reproduce the stored digits up to the final digit's rounding up.

With --emit OUT, additionally write a corrected deltas.csv whose Delta column is
the recomputed supremum over the real line of the shipped constants rounded UP at
the last stored digit (so every stored value is a true upper bound for its shipped
mixture), with the source notes of the shipped file. The emit asserts that each new
string and the old one have the same nearest double.

With --orders the verification is restricted to the listed orders, given as a
comma-separated list of orders and ranges (for example 1-5 or 1,3,12-14). Orders
12 and above are the constants of remez_ascent.py.

The exit status is 0 when every verified row passes and 1 otherwise. With --emit
the status is always 0, since the emit pass runs on seed values that are not yet
ceilings and is expected to print FAIL for them.

Usage, from the root of a checkout of the package:
    python inst/solver/verify_deltas_csv.py [certs_dir] [dps_hi] [dps_scan] [--orders LIST] [--emit OUT]

certs_dir defaults to inst/certs, dps_hi to 140, and dps_scan to 40.
"""

import argparse
import csv
import os
import sys

import mpmath as mp

Z_MAX = 80
N_LIN = 16000
N_LOG = 3000


def load_pairs(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    return [(mp.mpf(r["weight"]), mp.mpf(r["scale"])) for r in rows]


def err_at(pairs, z):
    acc = 1 / (1 + mp.e**(-z))
    for w, s in pairs:
        acc -= w * mp.ncdf(s * z)
    return acc


def derr_at(pairs, z):
    lz = 1 / (1 + mp.e**(-z))
    acc = lz * (1 - lz)
    for w, s in pairs:
        acc -= w * s * mp.npdf(s * z)
    return acc


def scan_brackets(pairs, dps_scan):
    with mp.workdps(dps_scan):
        log_grid = [mp.mpf("1e-4") * mp.mpf(10) ** (mp.mpf(4) * i / N_LOG)
                    for i in range(N_LOG + 1)]
        lin_grid = [mp.mpf(Z_MAX) * i / N_LIN for i in range(1, N_LIN + 1)]
        grid = sorted(set(g for g in log_grid + lin_grid if g > 0))
        vals = [derr_at(pairs, z) for z in grid]
        out = []
        for a, b, fa, fb in zip(grid, grid[1:], vals, vals[1:]):
            if fa == 0:
                out.append((a, a))
            elif mp.sign(fa) != mp.sign(fb):
                out.append((a, b))
        return [(mp.mpf(a), mp.mpf(b)) for a, b in out]


def refine(pairs, a, b):
    if a == b:
        return a
    fa = derr_at(pairs, a)
    for _ in range(mp.mp.prec + 40):
        m = (a + b) / 2
        if m == a or m == b:
            break
        fm = derr_at(pairs, m)
        if fm == 0:
            return m
        if mp.sign(fm) == mp.sign(fa):
            a, fa = m, fm
        else:
            b = m
        if b - a < mp.mpf(10) ** (-60):
            break
    return (a + b) / 2


def agree_digits(x, y):
    if x == y:
        return 999
    return int(mp.floor(-mp.log10(abs(x - y) / abs(x))))


SOLVE_NOTE = {
    **{K: "Newton equioscillation solve at mp.dps = 115" for K in range(1, 11)},
    11: "Sturm-seeded CMA-ES with chain-LM, then Newton equioscillation solve at mp.dps = 115",
}
ASCENT_NOTE = ("cross-order extrapolation and Remez exchange with an exact-Jacobian Newton solve at "
               "mp.dps = 160 or more, then Newton equioscillation solve at mp.dps = 115")


def cert_file(K):
    return f"minimax_k{K:02d}.csv"


def note(K):
    """Provenance note of order K, as in the source column of the shipped deltas.csv."""
    return SOLVE_NOTE[K] if K <= 11 else ASCENT_NOTE


def parse_orders(text):
    """Orders from a comma-separated list of orders and ranges, such as 1-5 or 1,3,12-14."""
    orders = set()
    for part in text.split(","):
        lo, _, hi = part.strip().partition("-")
        orders.update(range(int(lo), int(hi or lo) + 1))
    return sorted(orders)


def ceil_string(x, n_sig):
    """Plain-decimal string of x rounded up at the n_sig-th significant digit."""
    e = int(mp.floor(mp.log10(x)))
    m = int(mp.ceil(x * mp.mpf(10) ** (n_sig - 1 - e)))
    digits = str(m)
    if len(digits) > n_sig:
        digits = digits[:-1]
        e += 1
    assert len(digits) == n_sig and e < 0
    out = "0." + "0" * (-e - 1) + digits
    assert mp.mpf(out) >= x
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("certs_dir", nargs="?", default="inst/certs",
                    help="directory holding deltas.csv and minimax_kNN.csv")
    ap.add_argument("dps_hi", nargs="?", type=int, default=140, help="refinement precision")
    ap.add_argument("dps_scan", nargs="?", type=int, default=40, help="scanning precision")
    ap.add_argument("--orders", type=parse_orders, default=None,
                    help="orders to verify, such as 1-5 or 1,3,12-14 (default every row)")
    ap.add_argument("--emit", metavar="OUT", default=None, help="write a corrected deltas.csv to OUT")
    args = ap.parse_args()
    certs_dir, dps_hi, dps_scan, emit_out = args.certs_dir, args.dps_hi, args.dps_scan, args.emit

    with open(os.path.join(certs_dir, "deltas.csv"), newline="") as fh:
        stored_rows = list(csv.DictReader(fh))
    stored = {int(r["K"]): r for r in stored_rows}
    orders = sorted(stored) if args.orders is None else args.orders
    missing = [K for K in orders if K not in stored]
    if missing:
        sys.exit(f"no row in deltas.csv for the orders {missing}")

    print(f"verify_deltas_csv: dps_hi={dps_hi} dps_scan={dps_scan} "
          f"Z_MAX={Z_MAX} N_LIN={N_LIN} N_LOG={N_LOG}")
    ok = True
    new_rows = []
    for K in orders:
        mp.mp.dps = dps_hi
        pairs = load_pairs(os.path.join(certs_dir, cert_file(K)))
        brackets = scan_brackets(pairs, dps_scan)
        roots = [refine(pairs, a, b) for a, b in brackets]
        vals = [err_at(pairs, z) for z in roots]
        defect = 1 - mp.fsum(w for w, _ in pairs)
        pos = max(abs(e) for e in vals)
        neg = max(abs(defect - e) for e in vals)
        delta = max(pos, neg, abs(defect))
        tail = abs(err_at(pairs, mp.mpf(Z_MAX)))
        old = stored[K]["Delta"]
        n_sig = len(old.replace("0.", "").lstrip("0").replace(".", ""))
        agree = agree_digits(delta, mp.mpf(old))
        verdict = "PASS" if old == ceil_string(delta, n_sig) else "FAIL"
        strict = stored[K]["cert_form"] == "STRICT"
        if strict:
            alternates = all(mp.sign(a) == -mp.sign(b) for a, b in zip(vals, vals[1:]))
            if len(roots) != 2 * K or not alternates:
                verdict = "FAIL"
        if verdict == "FAIL":
            ok = False
        print(f"K={K:2d}  n_crit={len(roots):3d}  stored_sig={n_sig:3d}  "
              f"agree~{agree:3d}  tail/Delta={mp.nstr(tail / delta, 3)}  {verdict}")
        print(f"      recomputed Delta = {mp.nstr(delta, 70)}")
        print(f"      1 - sum(w) = {mp.nstr(defect, 5)}  sup on z > 0 = {mp.nstr(pos, 40)}  "
              f"sup on z < 0 = {mp.nstr(neg, 40)}")
        if strict:
            spread = 1 - min(abs(e) for e in vals) / pos
            print(f"      n_crit = 2K and signs alternate: {len(roots) == 2 * K and alternates}  "
                  f"spread = {mp.nstr(spread, 5)}")
        sys.stdout.flush()
        if emit_out:
            new = ceil_string(delta, n_sig)
            assert float(new) == float(old), f"K={K}: double changed"
            new_rows.append({
                "K": str(K), "Delta": new, "digits": stored[K]["digits"],
                "cert_form": stored[K]["cert_form"],
                "source": note(K) + f", supremum of the shipped constants verified at mp.dps = {dps_hi}",
            })
    print("ALL PASS" if ok else "AT LEAST ONE FAIL")
    if emit_out:
        with open(emit_out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["K", "Delta", "digits", "cert_form", "source"])
            w.writeheader()
            w.writerows(new_rows)
        print(f"emitted {emit_out} ({len(new_rows)} rows)")
        return 0
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
