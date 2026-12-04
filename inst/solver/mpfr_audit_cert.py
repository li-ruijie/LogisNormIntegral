#!/usr/bin/env python3
"""mpfr_audit_cert.py, the audit gate. Audit a mixture's minimax error with weights renormalised to sum 1.

All arithmetic is Python mpmath at `--dps` digits. The name contains "mpfr" for historical reasons, and
the script does not use the MPFR library.

Given MIXTURE_CSV with columns (weight, scale), this
  1. loads (w, s),
  2. reports the raw Sum(w) and its deviation from 1,
  3. renormalises w -> w / Sum(w), so that Sum(w) = 1 at the working precision,
  4. locates every critical point of e(z) = Lambda(z) - sum_i w_i Phi(s_i z) on [1e-5, 100] by a
     sign-change scan of e' on a logarithmic grid, refined by bisection and then by Newton's method,
  5. reports Delta = max |e| over the critical points, the counts of dominant extrema (|e| at least
     0.9 and 0.99 of Delta), the sign pattern of the dominant extrema, the number of active atoms
     (w > 1e-15), and the smallest active weight.

A strict certificate of order K shows 2K dominant extrema with alternating signs. Renormalising and
auditing gives the error of a mixture that is actually attainable, so Delta is an upper bound on the
minimax error at the given scales. Renormalisation changes the weights by the defect 1 - Sum(w), so
the audited Delta can differ from a stored whole-line bound by up to that defect.

Writes OUT_TAG.csv (the renormalised mixture at 60 digits) and OUT_TAG_Delta.txt (a summary).

Usage: python mpfr_audit_cert.py MIXTURE_CSV [--dps 100] [--out-tag STEM]
OUT_TAG defaults to <basename of MIXTURE_CSV>_audit in the current directory.
"""
import argparse
import csv
import os
import sys
import time

import mpmath as mp
from mpmath import mpf


def sigma(z):
    return mpf(1) / (mpf(1) + mp.exp(-z))


def sigma_prime(z):
    s = sigma(z)
    return s * (mpf(1) - s)


def sigma_pp(z):
    s = sigma(z)
    return s * (mpf(1) - s) * (mpf(1) - mpf(2) * s)


def Phi(z):
    return mpf("0.5") * (mpf(1) + mp.erf(z / mp.sqrt(2)))


def phi_pdf(z):
    return mp.exp(-z * z / 2) / mp.sqrt(2 * mp.pi)


def load_atoms(path):
    """Weights and scales of a mixture file, ordered by increasing scale."""
    rows = []
    with open(path) as fh:
        for r in csv.DictReader(fh):
            w_str = r["weight"].strip('"') if '"' in r["weight"] else r["weight"]
            s_str = r["scale"].strip('"') if '"' in r["scale"] else r["scale"]
            rows.append((mpf(w_str), mpf(s_str)))
    rows.sort(key=lambda p: float(p[1]))
    return [r[0] for r in rows], [r[1] for r in rows]


def residual_at(z, w_list, s_list):
    out = sigma(z)
    for w, s in zip(w_list, s_list):
        out -= w * Phi(z * s)
    return out


def residual_deriv_at(z, w_list, s_list):
    out = sigma_prime(z)
    for w, s in zip(w_list, s_list):
        out -= w * s * phi_pdf(z * s)
    return out


def residual_2deriv_at(z, w_list, s_list):
    out = sigma_pp(z)
    for wi, si in zip(w_list, s_list):
        out += z * wi * si**3 * phi_pdf(z * si)
    return out


def find_critical_points(w, s, z_min=mpf("0.00001"), z_max=mpf("100"), N=16000):
    log_z_min = mp.log(z_min)
    log_z_max = mp.log(z_max)
    grid = [mp.exp(log_z_min + (log_z_max - log_z_min) * mpf(i) / mpf(N - 1)) for i in range(N)]
    ep_vals = [residual_deriv_at(z, w, s) for z in grid]
    crits = []
    for i in range(N - 1):
        if (ep_vals[i] > 0) != (ep_vals[i + 1] > 0):
            lo, hi = grid[i], grid[i + 1]
            ep_lo_sign = ep_vals[i] > 0
            for _ in range(120):
                mid = (lo + hi) / 2
                ep_mid = residual_deriv_at(mid, w, s)
                if (ep_mid > 0) == ep_lo_sign:
                    lo = mid
                else:
                    hi = mid
                if mp.almosteq(hi, lo, rel_eps=mpf("1e-" + str(mp.mp.dps - 5))):
                    break
            z = (lo + hi) / 2
            for _ in range(40):
                ep = residual_deriv_at(z, w, s)
                if abs(ep) < mpf("1e-" + str(mp.mp.dps - 10)):
                    break
                epp = residual_2deriv_at(z, w, s)
                if abs(epp) < mpf("1e-" + str(mp.mp.dps - 50)):
                    break
                z = z - ep / epp
            crits.append(z)
    crits.sort(key=float)
    return crits


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mixture_csv", help="mixture file with columns i, weight, scale")
    ap.add_argument("--dps", type=int, default=100, help="working precision in decimal digits")
    ap.add_argument("--out-tag", default=None, help="stem of the two output files")
    args = ap.parse_args()
    mp.mp.dps = args.dps
    out_tag = args.out_tag or os.path.splitext(os.path.basename(args.mixture_csv))[0] + "_audit"

    w_raw, s = load_atoms(args.mixture_csv)          # sorted by scale ascending
    K = len(s)
    sum_w = sum(w_raw)
    print(f"[mpfr_audit_cert] INPUT={args.mixture_csv} dps={mp.mp.dps} K={K}")
    print(f"  raw Sum(w)     = {mp.nstr(sum_w, 30)}")
    print(f"  raw Sum(w) - 1 = {mp.nstr(sum_w - 1, 8)}")

    w = [wi / sum_w for wi in w_raw]     # renormalise to Sum(w) = 1 exactly
    w_active = [wi for wi in w if wi > mpf("1e-15")]
    n_active = len(w_active)
    w_min = min(w_active) if w_active else mpf(0)

    print(f"  Finding critical points at dps={mp.mp.dps} ...")
    t0 = time.time()
    crits = find_critical_points(w, s)
    e_vals = [(z, residual_at(z, w, s)) for z in crits]
    abs_e = [abs(e) for _, e in e_vals]
    Delta = max(abs_e)
    t1 = time.time()
    n_90 = sum(1 for x in abs_e if x >= mpf("0.90") * Delta)
    n_99 = sum(1 for x in abs_e if x >= mpf("0.99") * Delta)
    # Sign alternation among the dominant (>= 0.9 Delta) extrema, sorted by z. Exactly 2K
    # alternating dominant extrema is the strict equioscillation of order K.
    dom = sorted([(z, e) for (z, e) in e_vals if abs(e) >= mpf("0.90") * Delta],
                 key=lambda p: float(p[0]))
    dom_signs = [1 if e > 0 else -1 for _, e in dom]
    alternating = (len(dom_signs) > 1 and
                   all(dom_signs[i] != dom_signs[i + 1] for i in range(len(dom_signs) - 1)))

    print(f"\n  Delta (audited, Sum(w)=1) = {mp.nstr(Delta, 30)}")
    print(f"  time = {t1 - t0:.1f}s   #crit = {len(crits)}")
    print(f"  n_active (w>1e-15) = {n_active}/{K}   w_min(active) = {mp.nstr(w_min, 8)}")
    print(f"  dominant extrema: {n_99} at >=0.99*Delta, {n_90} at >=0.90*Delta")
    print(f"  dominant ({len(dom_signs)}) sign pattern: "
          f"{''.join('+' if s > 0 else '-' for s in dom_signs)}  alternating={alternating}")
    print(f"  strict equioscillation (2K = {2 * K} alternating dominant extrema): "
          f"{alternating and len(dom_signs) == 2 * K}")

    pairs = sorted(zip(w, s), key=lambda p: float(p[1]))
    out_dir = os.path.dirname(out_tag)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(f"{out_tag}.csv", "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["i", "weight", "scale"])
        for i, (wi, si) in enumerate(pairs, 1):
            wr.writerow([i, mp.nstr(wi, 60), mp.nstr(si, 60)])
    with open(f"{out_tag}_Delta.txt", "w") as fh:
        fh.write(f"# {os.path.basename(out_tag)}  audit in Python mpmath (dps={mp.mp.dps}), "
                 f"Sum(w)=1 renormalised\n")
        fh.write(f"INPUT_CSV = {args.mixture_csv}\n")
        fh.write(f"K_active  = {n_active}\n")
        fh.write(f"Delta     = {mp.nstr(Delta, 60)}\n")
        fh.write(f"n_dominant_0.90 = {n_90}\n")
        fh.write(f"n_dominant_0.99 = {n_99}\n")
    print(f"  Saved: {out_tag}.csv, {out_tag}_Delta.txt")
    return 0 if alternating and len(dom_signs) == 2 * K else 1


if __name__ == "__main__":
    sys.exit(main())
