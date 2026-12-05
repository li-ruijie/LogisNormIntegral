# Solver and verification scripts

This directory holds the scripts that computed the mixture constants of `inst/certs/` and that verify
them. Every script works in multiple-precision arithmetic, through the Python library mpmath and, for
the proofs of the stored bounds and of the tables that the package's evaluation reads, through the Arb
ball arithmetic of python-flint. None of them is needed to use the package, whose R functions read the
shipped constants.

## Requirements

- Python 3 with mpmath (the runs below used mpmath 1.3.0).
- Optionally gmpy2. When it is installed, mpmath uses it as its arithmetic back end, which is faster
  at the precisions used here. The scripts also run without it, more slowly.
- For `rigorous_bound_arb.py`, `prove_parameters_arb.py`, and `verify_dd_tables.py`, python-flint,
  which provides the Arb ball arithmetic (the runs of the first two below used python-flint 0.9.0).
  `rigorous_bound_arb.py` and `prove_parameters_arb.py` use mpmath only to find candidate critical
  points, which the ball arithmetic then proves, and `verify_dd_tables.py` does not use mpmath.
- For the three shell drivers, `bash` and the standard utilities `awk`, `cp`, `cut`, `date`, `grep`,
  `mkdir`, `mv`, `seq`, `tail`, and `xargs`.

Every command below is run from the root of a checkout of the package source (the directory that
holds `DESCRIPTION`), since the default paths are relative to it. In an installed copy of the
package the same files lie in the directories that
`system.file("solver", package = "LogisNormIntegral")` and
`system.file("certs", package = "LogisNormIntegral")` return, and the scripts take those directories
as arguments.

## The scripts

| Script                   | Role                                                                    |
|--------------------------|-------------------------------------------------------------------------|
| `remez_ascent.py`        | The solver for every order from 4 to 50                                 |
| `l2_k_high_precision.py` | The independent 100-digit generator, the source of the shipped digits   |
| `mpfr_audit_cert.py`     | The audit gate, a fresh critical-point search on a computed mixture     |
| `dual_certificate.py`    | The dual certificate, evidence that one further atom improves the order |
| `verify_deltas_csv.py`   | The verifier of the whole-line bounds of `inst/certs/deltas.csv`        |
| `rigorous_bound_arb.py`  | The proof of the same bounds in ball arithmetic                         |
| `prove_parameters_arb.py` | The proof of the 100 digits of every stored weight and scale           |
| `check_interlacing.py`   | Two interlacing checks on the shipped constants across orders           |
| `verify_dd_tables.py`    | The proof of the data properties behind the rounding bound              |
| `run_remez_ascent.sh`    | Driver for `remez_ascent.py` followed by `l2_k_high_precision.py`       |
| `audit_remez_ascent.sh`  | Driver for the audit gate and the dual certificate                      |
| `stage_strict_certs.sh`  | Driver that assembles a certificate directory and verifies its bounds   |

`remez_ascent.py` computes order $K$ from the three orders below it. It extrapolates their weights,
scales, and extrema to order $K$, solves the equioscillation system on a fixed reference by Newton's
method with the exact Jacobian, moves the reference to the extrema of the new error (the Remez
exchange), and repeats until the reference no longer moves. It then scans the half-line for any value
above the level, repeats the solve at 60 further digits, and records the number of digits on which
the two solves agree. The working precision is 160 digits up to $K = 12$ and 10 more for each order
above. An order fails unless its error has exactly $2K$ sign runs with alternating extrema, no value
above the level, positive weights and distinct scales, and a bound strictly below that of the order
below, with a ratio to it under 0.498. When a certified file of the same order exists, the summary
also records the number of digits on which the two agree. If the direct solve fails, the script
falls back on a homotopy from the extrapolated mixture to the logistic target. The orders below the
first one computed are read from `inst/certs`, whose files store no extrema, so their $2K$
alternation points are located by a scan of their error.

`l2_k_high_precision.py` solves the same equioscillation problem by another route, as a single system
of $4K$ equations in the weights, the scales, the $2K$ extrema, and the level, by the
multidimensional Newton method of mpmath at `mp.dps = 160`, and writes the constants to 100
significant digits. It stops with an error when the largest residual of the system exceeds
$10^{-(d + 40)}$ for $d$ requested digits, since the tolerance test of mpmath alone can accept a
stalled iteration, and it writes the level $\Delta_K$, the seed of the bound, in plain decimal
notation at every size. The shipped files `inst/certs/minimax_kNN.csv` are its output for every
order from 1 to 30.

`mpfr_audit_cert.py` renormalises the weights of a mixture to unit sum, finds every critical point of
its error on $[10^{-5}, 100]$ from a fresh logarithmic grid, and reports the supremum, the number of
extrema within 1 and 10 per cent of it, and whether those extrema alternate. Its exit status is 1
unless it finds exactly $2K$ alternating extrema within 10 per cent of the supremum. Its name
contains "mpfr" for historical reasons, and it runs in Python mpmath without the MPFR library.

`dual_certificate.py` computes the left null vector of the collocation matrix of the tangent space at
the alternation points and evaluates the function $R(t)$ described in the script. A value of $R$ that
is positive at every scale on its grid is numerical evidence that moving weight onto one further atom
lowers the error to first order, and so that the next order is strictly better. A grid proves
nothing, and the strict decrease of the minimax error at every order is proved in the accompanying
paper.

`verify_deltas_csv.py` recomputes, for each row of `deltas.csv`, the supremum over the whole real line
of the error of the shipped decimal constants at `mp.dps = 140`, and passes the row only when the
stored string is that supremum rounded up at its last digit and the error has exactly $2K$ critical
points with alternating signs. The exit status is 1 when any row fails. It is a floating-point
check and proves nothing, and the proof of the bounds is that of `rigorous_bound_arb.py`. With
`--emit` it writes a new `deltas.csv`, in which each bound is the recomputed supremum rounded up at
as many significant digits as the stored value has, and the column `digits` holds that count.

`rigorous_bound_arb.py` proves the same bounds in the Arb ball arithmetic of python-flint, at a
working precision of 1400 bits. It reads the stored weights and scales as exact rationals, stops
unless the weights and scales are positive and the scales distinct, encloses
each of the $2K$ zeros of the derivative of the error in an interval at whose ends the derivative has
opposite signs, bounds the error over each interval by the mean value form, and so encloses the
supremum over the whole real line. The count of $2K$ zeros is complete by the bound on the number of
zeros of the derivative that follows from Lemma 4 of Kammler, "Chebyshev approximation of completely
monotonic functions by sums of exponentials", SIAM Journal on Numerical Analysis 13 (1976), 761 to
774, <https://doi.org/10.1137/0713062>. With `--deltas` it also proves that each stored bound is not
below that supremum, and it stops with an error unless the file holds a row for every order
requested. It ends with `ALL PROVED` only then, and without `--deltas` it ends with
`ALL ENCLOSED, NO STORED BOUND COMPARED`. It also encloses the minimax value from both sides by the
de la Vallée Poussin inequality, after proving that the mixture with weights normalised to unit sum
alternates at the same points, which holds when the smallest extremum exceeds the defect
$|1 - \sum_i w_i|$. Every inequality it prints is established by the ball arithmetic and not
estimated in floating point.

`prove_parameters_arb.py` proves, in the same ball arithmetic, that each stored weight and scale is
the corresponding parameter of the minimax mixture rounded to 100 significant digits. The minimax
mixture of order $K$, the $2K$ points at which its error alternates, and the level of the
alternation solve a system of $4K + 1$ equations, which set the error to plus or minus the level and
its derivative to zero at each point, and the sum of the weights to one. The script refines the
stored constants by Newton's method on that system. It then verifies an inclusion of the Krawczyk
operator on a box around the refined point, with the Jacobian enclosed over the whole box, which
proves that the system has exactly one solution in the box (Theorem 13.3 of Rump, "Verification
methods: Rigorous results using floating-point arithmetic", Acta Numerica 19 (2010), 287 to 449,
<https://doi.org/10.1017/S096249291000005X>). It checks that every point of the box has positive
weights, increasing positive scales, and increasing positive alternation points. Such a solution is
the minimax mixture, by the bound on the number of zeros of the derivative of the error, the de la
Vallée Poussin inequality, and the uniqueness of the minimiser, which the accompanying paper proves.
Last, the script proves that each stored decimal lies within half a unit of its 100th significant
digit of its coordinate of that solution, and prints an enclosure of the minimax error. It imports
`rigorous_bound_arb.py`, which must lie beside it.

`check_interlacing.py` checks, in exact rational arithmetic on the stored decimals, that the scales
and the cumulative weights of consecutive orders interlace. It then checks at 40 digits that the
distribution function of the mixing law of the logistic distribution, evaluated at each scale, lies
between the cumulative weights on either side of it.

`verify_dd_tables.py` proves the properties of `inst/certs/dd_constants.csv` and
`inst/certs/phi_table.csv` on which the proof of the rounding bound of the package's evaluation
rests. It reads every double of the two files as an exact rational. It checks in exact rational
arithmetic that each pair of a weight, a scale, or a squared scale lies within a relative $2^{-105}$
of the 100-digit decimal of `minimax_kNN.csv` and that its trailing part is at most $2^{-53}$ times
its leading part. In Arb ball arithmetic it proves the same of each pair of $\Phi(-k/64)$, proves
that each stored density is within a relative $2^{-53}$ of $\phi(-k/64)$, that the cap
$1.2 \times 10^{-19}$ on $\Phi$ below the table exceeds $\Phi(-9)$, that $|He_9(t)| \phi(t) \le 262$
on $[-9.02, 0.02]$ by subdivision into 8192 balls, and that each tabulated value of $\Phi$ dominates
the increment added to it. It then checks the numerical constants that the proof of the bound uses,
and that $2^{-54} + 2^{-59} + \Delta_K$ lies below $10^{-16}$ exactly for $K = 20, \ldots, 30$. The
proof itself is given in the accompanying paper.

## Recomputing one order

To recompute $K = 12$ from the shipped orders 9, 10, and 11:

```bash
python inst/solver/remez_ascent.py --kmin 12 --kmax 12 --out remez_ascent
python inst/solver/l2_k_high_precision.py 12 100 remez_ascent/minimax_k12_ascent.csv remez_ascent/hp
cmp remez_ascent/hp/minimax_k12_hp.csv inst/certs/minimax_k12.csv && echo identical
```

The first command ends with a line of the form

```
  K = 12 PASS: Delta = ..., ratio to K - 1 = ..., spread ..., min weight ..., agreement ... digits, ... s
```

which gives the level of the equioscillation to 25 digits, its ratio to the bound of order 11, the
relative spread of the $2K$ extrema, the least weight, the number of digits on which the solves at
the two precisions agree, and the time, which depends on the machine. Its summary
`remez_ascent/minimax_k12_ascent_delta.txt` records the number of digits on which the solution agrees
with the shipped `minimax_k12.csv` in the line `digits_agreeing_with_certified_file=`, and ends with
`status=PASS`. The 100-digit re-solve of the second command is byte-identical to the shipped
`minimax_k12.csv`, so the third prints `identical`. The driver `run_remez_ascent.sh` runs the first
two steps for a range of orders:

```bash
bash inst/solver/run_remez_ascent.sh 12 12      # orders 12 to 12, output in remez_ascent/
bash inst/solver/audit_remez_ascent.sh 12 12    # audit and dual certificate of the same orders
```

The audit log `remez_ascent/audit/minimax_k12_ascent_audit.log` reports 24 dominant extrema with the
sign pattern `+-+-...+-` and `strict equioscillation (2K = 24 alternating dominant extrema): True`,
and the dual certificate log `remez_ascent/dual/minimax_k12_dual.log` ends with
`verdict: PASS, R > 0 on the grid`. A quicker check, which reproduces a shipped order in under a
minute even without gmpy2, is

```bash
python inst/solver/remez_ascent.py --kmin 5 --kmax 5 --out check
```

whose summary records `digits_agreeing_with_certified_file=99.636` and `status=PASS`.

Higher orders follow from the orders below, so `--kmin 12 --kmax 30` climbs from the shipped order 11
to order 30, each order computed from the three before it. The orders 31 to 50 of
`inst/certs_31_50/`, which the package deposits as data and does not evaluate with, come from the
same climb continued from order 30, and the `README.md` of that directory gives the commands that
verify them.

## Verifying the stored bounds

```bash
python inst/solver/verify_deltas_csv.py                    # every row of inst/certs/deltas.csv
python inst/solver/verify_deltas_csv.py --orders 1-5       # orders 1 to 5 only
python inst/solver/rigorous_bound_arb.py inst/certs 1 30 --deltas inst/certs/deltas.csv
```

From inside `inst/solver` the last command reads
`python rigorous_bound_arb.py ../certs 1 30 --deltas ../certs/deltas.csv`.

For each order the verifier prints the number of critical points, the agreement in digits with the
stored value, the recomputed supremum to 70 digits, and `PASS` or `FAIL`, and it ends with `ALL PASS`.
For $K = 5$ the lines read

```
K= 5  n_crit= 10  stored_sig=100  agree~100  tail/Delta=3.03e-29  PASS
      recomputed Delta = 0.0000005952886620119252503687056924637239341092245964115913963637133038234481
```

followed by the defect $1 - \sum_i w_i$, the suprema on the two half-lines, and the spread of the
alternation. `rigorous_bound_arb.py` prints one line per order, with the proved upper bound on the
supremum, the enclosure of the minimax value, the bound on the defect, the signs of the first and
last extrema, `stored bound holds: True` with the relative slack (below $3.1 \times 10^{-99}$ at
every order), and the proved relative distance of the stored bound from the minimax value, which must
be below $10^{-50}$ (it is at most $9.12 \times 10^{-68}$ over the orders 1 to 50). Its last line is
`ALL PROVED`.

`stage_strict_certs.sh N` assembles orders 1 to $N$ in the layout of `inst/certs`, each order taken
from the re-solves in `remez_ascent/hp` when present and from `inst/certs` otherwise, recomputes every
bound of the new `deltas.csv` with `--emit`, and verifies the result, which must end with `ALL PASS`.
It stops with an error when a re-solve holds no bound to seed its row. The drivers
`run_remez_ascent.sh` and `audit_remez_ascent.sh` end with exit status 1 when any re-solve, audit, or
dual certificate fails.

```bash
bash inst/solver/stage_strict_certs.sh 12            # writes staged_certs_1_12/
python inst/solver/check_interlacing.py              # orders 1 to 30, ends with ALL PASS
```

After the recomputation of $K = 12$ above, the staged `minimax_k12.csv` and the first 13 lines of the
staged `deltas.csv` (the header and orders 1 to 12) are byte-identical to their shipped counterparts.

## Proving the stored digits

```bash
python inst/solver/prove_parameters_arb.py inst/certs 1 30
python inst/solver/prove_parameters_arb.py inst/certs_31_50 31 50
```

The script first prints its command line, the version of python-flint, and the directory of the
constants. For each order it prints the SHA-256 of the constants file and then one line, with the
relative radius of the box in which the solution is proved to lie (below $10^{-316}$ at every
order), an enclosure of the minimax error to 30 digits, the largest distance of a stored constant
from its coordinate of the solution in units of its 100th significant digit (at most 0.4996 over the
orders 1 to 50), `every constant correctly rounded: True`, and in brackets the precision, a bound on
the last Newton step, and the number of enlargements of the box. Its last line is `ALL PROVED`, and
its exit status is 1 when the inclusion is not proved at some order or a stored digit is not the
correctly rounded one. With `--values FILE` it writes the enclosure of each minimax error to 120
digits. On the desktop of the table below, on 5 December 2026 and beside other jobs, the orders 1 to
30 took 113 s and the orders 31 to 50 took 501 s.

## Verifying the tables of the evaluation

```bash
python inst/solver/verify_dd_tables.py               # reads inst/certs
```

From inside `inst/solver` the command reads `python verify_dd_tables.py ../certs`. The script prints
one line for each check, ending in `PROVED` or `FAIL`, with two further lines that report the
constants of the proof, and its last line is `ALL PROVED` or `FAILURE`, with exit status 0 or 1.

## Run times

Measured on 3 December 2026, one command at a time, on two machines. The desktop has an AMD Ryzen 9
9950X3D processor and ran Python 3.12 with gmpy2 2.3.0 and python-flint 0.9.0, bound to two logical
processors of a host that other jobs shared. The laptop has an Intel Core i7-1370P processor and ran
Python 3.15 with mpmath on its pure-Python back end.

| Command                                         | Machine | Time  |
|-------------------------------------------------|---------|-------|
| `remez_ascent.py --kmin 12 --kmax 12`           | desktop | 23 s  |
| `run_remez_ascent.sh 12 12 1` (with re-solve)   | desktop | 78 s  |
| `audit_remez_ascent.sh 12 12 1`                 | desktop | 11 s  |
| `stage_strict_certs.sh 12`                      | desktop | 68 s  |
| `verify_deltas_csv.py`, orders 1 to 30          | desktop | 219 s |
| `rigorous_bound_arb.py`, orders 1 to 30         | desktop | 99 s  |
| `check_interlacing.py`, orders 1 to 30          | desktop | 34 s  |
| `remez_ascent.py --kmin 5 --kmax 5`             | laptop  | 48 s  |
| `l2_k_high_precision.py 5`                      | laptop  | 57 s  |
| `mpfr_audit_cert.py`, $K = 5$                   | laptop  | 12 s  |
| `dual_certificate.py`, $K = 5$, 300 digits      | laptop  | 44 s  |
| `verify_deltas_csv.py --orders 1-5`             | laptop  | 51 s  |
| `check_interlacing.py`, orders 1 to 30          | laptop  | 125 s |

The time of `remez_ascent.py` grows with the order, through the number of atoms and the working
precision. When the shipped constants were computed on the desktop, the solve of order 30 took 187 s.
Most of the time of `l2_k_high_precision.py` goes to its initial grid scan, and its Newton solve
takes about a second.
