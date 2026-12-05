# Certified minimax mixture data (100 significant digits)

Each CSV records the certified K-atom mixture weights and scales for
the logistic-CDF approximation

$$
\hat{\Lambda}_K(z) \;=\; \sum_{i = 1}^K w_i^\star \, \Phi(s_i^\star z),
$$

with absolute error bounded uniformly by $\Delta_K^\star$ on $\mathbb{R}$.

## Files

| File                              | $K$   | Cert form | $\Delta_K^\star \le$          |
|-----------------------------------|-------|-----------|-------------------------------|
| `minimax_k01.csv` ... `k08.csv`   | 1–8   | STRICT    | see `deltas.csv`              |
| `minimax_k09.csv`                 | 9     | STRICT    | $3.657 \times 10^{-10}$       |
| `minimax_k10.csv`                 | 10    | STRICT    | $6.647 \times 10^{-11}$       |
| `minimax_k11.csv`                 | 11    | STRICT    | $1.259 \times 10^{-11}$       |
| `minimax_k12.csv`                 | 12    | STRICT    | $2.469 \times 10^{-12}$       |
| `minimax_k17.csv`                 | 17    | STRICT    | $1.085 \times 10^{-15}$       |
| `minimax_k22.csv`                 | 22    | STRICT    | $7.819 \times 10^{-19}$       |
| `minimax_k24.csv`                 | 24    | STRICT    | $4.795 \times 10^{-20}$       |
| `minimax_k30.csv`                 | 30    | STRICT    | $1.450 \times 10^{-23}$       |
| `minimax_k13.csv` ... `k29.csv`   | 13–29 | STRICT    | see `deltas.csv`              |
| `deltas.csv`                      | all   | n/a       | the proved bounds themselves  |
| `dd_constants.csv`                | all   | n/a       | n/a (double-double constants) |
| `phi_table.csv`                   | n/a   | n/a       | n/a (table of $\Phi$)         |

The bounds shown are rounded up at the fourth significant figure. Every order from
1 to 30 is present, and every one is a strict certificate. The last two files hold
the data that the package's evaluation reads, described under "Double-double
constants and the table of the normal distribution function" below.

## Column format

All mixture CSVs share the schema:

```
i,weight,scale
1,<w_1>,<s_1>
...
K,<w_K>,<s_K>
```

For every $K = 1, \dots, 30$ the weights sum to 1 and are all positive, and the
scales are positive and distinct. The decimal weights as stored sum to 1 up to a
defect $d = 1 - \sum_i w_i$ that is at most $1.23 \times 10^{-100}$ in magnitude.

`deltas.csv` carries the proved error bounds at their full precision, one row per
$K$, with the schema

```
K,Delta,digits,cert_form,source
```

in which `digits` is the number of significant digits of the stored value, 100 at
every order or 99 where the hundredth digit is a zero, and `cert_form` is `STRICT`
on every row. The `source` column names the computation of the constants and of
the recomputed supremum. Each `Delta` is the supremum over the real line of the
shipped mixture's absolute error for the exact decimal constants in the paired CSV,
rounded up at the last stored digit. `inst/solver/rigorous_bound_arb.py` proves in
Arb ball arithmetic that every stored value is an upper bound for its mixture, with
the count of critical points complete by a proved bound.
`inst/solver/verify_deltas_csv.py` recomputes each supremum at `mp.dps = 140`
(Python mpmath) by dense critical-point search with bisection refinement, as a
floating-point check, and confirms exactly $2K$ critical points with strictly
alternating signs at every order. The error satisfies $e(-z) = d - e(z)$, so both
scripts work on the positive half-line and take the supremum as the larger of
$|e(z_j)|$ and $|d - e(z_j)|$ over the critical points $z_j$. Each `Delta` is the
full-precision counterpart of `minimax_error(K)`, which returns the same value
rounded upward, to the smallest double not below it, so that the shipped double is
itself an upper bound. The rounding is made from 512-bit MPFR values (R package
Rmpfr) when the data are built, since `as.numeric()` in R does not round a string
of 100 digits correctly, and `as.numeric(Delta)` can therefore differ from
`minimax_error(K)` by up to two units in the last place. The bounds decrease strictly in $K$.

Each `Delta` bounds the error of the decimal mixture in exact arithmetic. The
double that the package's evaluation returns carries a proved rounding error of at
most $2^{-54} + 1.74 \times 10^{-18}$ in addition, and
`minimax_error(K, rounding = TRUE)` returns the sum of the two.

The mixture constants are stored at the audited precision of 100 significant
digits. At every order they come from Newton equioscillation solves at
`mp.dps = 160`, with residuals at most $4.2 \times 10^{-154}$ for
$K = 1, \dots, 11$ and $4.7 \times 10^{-161}$ for $K = 12, \dots, 30$. For
$K = 12, \dots, 30$ every stored weight and scale equals the exchange solution
of the solver, which is known to more than 150 digits, rounded to 100 digits.
`inst/solver/prove_parameters_arb.py` proves in Arb ball arithmetic, at every
order, that each stored weight and scale is the corresponding parameter of the
minimax mixture rounded to 100 significant digits.

The files of orders 4 and 11 distributed before version 0.3.0 came from solves
at `mp.dps = 115` that stopped one Newton step early, with residuals of
$4.3 \times 10^{-96}$ and $5.6 \times 10^{-98}$, and their last 8 and 11 digits
were wrong. The other files of orders 1 to 10 are unchanged, and no stored
double changes with the correction.

## Provenance

- K = 1..8: Monahan & Stefanski 1992, *Normal Scale Mixture
  Approximations to F*(x) and Computation of the Logistic-Normal Integral*,
  Table 18.4.1. Reproduced for this package by 100-digit Newton
  equioscillation solves (`mp.dps = 160`).
- K = 9: seeded by CMA-ES with global escape, a Remez warm-start, and a
  256-bit MPFR Newton polish. Shipped constants from the 100-digit Newton
  equioscillation re-solve (`mp.dps = 160`), which gives
  $\Delta = 3.6564505831665499 \times 10^{-10}$.
- K = 10: seeded by perturbed-reference iterated Remez and a 256-bit MPFR
  Newton polish. Shipped constants from the same 100-digit Newton
  equioscillation re-solve (`mp.dps = 160`).
- K = 11: seeded by Sturm-seeded CMA-ES + chain Levenberg-Marquardt +
  sequential 200k LM at `mp.dps = 100` (Python mpmath). Shipped constants
  from the same 100-digit Newton equioscillation re-solve (`mp.dps = 160`),
  whose 22 extrema agree in magnitude to a relative spread of
  $2.1 \times 10^{-89}$.
- K = 12..30: each order extrapolated from the three orders below it and
  solved by Remez exchange with an exact-Jacobian Newton step at 160 to 340
  working digits (Python mpmath), the solve repeated at 60 further digits as a
  check. Shipped constants from the same 100-digit Newton equioscillation
  solve as K = 1..11 (`mp.dps = 160`), seeded with the exchange solution, which
  finds its $2K$ extrema from its own grid scan. An independent critical-point
  search at `mp.dps = 100` finds exactly $2K$ extrema at the supremum, strictly
  alternating, at every order.

## Verification

The shipped data is built by `data-raw/minimax_constants.R` in the source
repository. The Python scripts that computed these constants, that prove every
bound of `deltas.csv` in ball arithmetic, and that recompute it in multiple
precision as a check are in `inst/solver/`, whose
`README.md` gives the commands. To compare the shipped mixture with the logistic
function on a grid:

```r
library(LogisNormIntegral)
z <- seq(-60, 60, length.out = 120001)
u <- 2^-53
report <- function(K) {
    allowed <- minimax_error(K, rounding = TRUE) + 2 * u   # 2 u for plogis(), see below
    err <- max(abs(plogis(z) - phi_minimax_mixture(z, K = K)))
    sprintf("K = %2d: grid max-|err| = %.3e,  certified Delta = %.3e,  allowed = %.3e   %s",
            K, err, minimax_error(K), allowed, if (err <= allowed) "within" else "exceeds")
}
cat(unlist(Map(report, 1:30)), sep = "\n")
```

Here $u = 2^{-53}$ is the unit roundoff. `minimax_error(K, rounding = TRUE)` is
the proved bound on the distance from the double that `phi_minimax_mixture()`
returns to $\Lambda(z)$, namely $2^{-54} + 1.74 \times 10^{-18} + \Delta_K^\star$,
so the mixture side of the comparison needs no further allowance. The other side
is `plogis()`, whose result carries a rounding error of its own, for which R
documents no bound. Even a correctly rounded logistic function would be off by up
to $u/2$ on $[1/2, 1)$, where doubles are $u$ apart. The allowance of $2u$ for
`plogis()` therefore rests on measurement and has no proof. On the grid of the
snippet the grid maximum exceeded `minimax_error(K, rounding = TRUE)` by at most
$1.46u$, and $\Delta_K^\star$ alone by at most $1.98u$, over all 30 orders. The
package test suite makes the same comparison, with the same allowance, at every
order on a grid of step 0.01.

From $K = 19$ on $\Delta_K^\star$ lies below the rounding term, so at those orders
the grid maximum is set by the roundings of the two doubles compared (it is
$u \approx 1.11 \times 10^{-16}$ at every order from 22 on), while the error of the
stored decimal mixture in exact arithmetic remains below $\Delta_K^\star$. Versions
before 0.3.0 summed the products $w_i \Phi(s_i z)$ in double precision with
`pnorm()`, for which no rounding bound could be proved, and their comparison
needed an allowance of $(K + 3)u$.

## Double-double constants and the table of the normal distribution function

`logistic_normal_integral()` and `phi_minimax_mixture()` evaluate the mixture in
double-double arithmetic, in which a pair of doubles $(hi, lo)$ represents the
real number $hi + lo$. They read two tables, stored in the package as internal
data and copied here as text, bit for bit.

- `dd_constants.csv` has one row for each order $K$ and index $i$ (465 rows),
  with the columns `K`, `i`, `weight_hi`, `weight_lo`, `scale_hi`, `scale_lo`,
  `square_hi`, and `square_lo`. They hold the pairs of the weight $w_i$, the
  scale $s_i$, and the square $s_i^2$ of the 100-digit decimals of
  `minimax_kNN.csv`. In each pair $hi$ is the decimal rounded to the nearest
  double and $lo$ is the remainder rounded to the nearest double. The column
  `weight_hi` equals `minimax_weights(K)` and `scale_hi` equals
  `minimax_scales(K)`.
- `phi_table.csv` has one row for each $k = 0, \dots, 576$, with the columns `k`,
  `cdf_hi`, `cdf_lo`, and `density`. With $x = -k/64$, the pair `cdf_hi`,
  `cdf_lo` represents $\Phi(x)$ and `density` is $\phi(x)$ rounded to the nearest
  double, so the table covers $[-9, 0]$ at the multiples of $1/64$.

Every double is written as a C99 hexadecimal floating constant, such as
`0x1.2cde1e711f297p-1`, which gives the significand in hexadecimal and the power
of two in decimal and is therefore exact. `as.numeric()` in R reads such a string
back bit for bit, so the columns should be read as text:

```r
library(LogisNormIntegral)
certs <- system.file("certs", package = "LogisNormIntegral")
pairs <- read.csv(file.path(certs, "dd_constants.csv"), colClasses = "character")
rows <- pairs[["K"]] == "24"
identical(as.numeric(pairs[["weight_hi"]][rows]), minimax_weights(24))   # TRUE
table <- read.csv(file.path(certs, "phi_table.csv"), colClasses = "character")
as.numeric(table[["cdf_hi"]][1:3])                     # Phi(0), Phi(-1/64), Phi(-2/64)
```

Both tables are computed from 512-bit MPFR values in R (package Rmpfr) by
`data-raw/mixture_dd.R` in the source repository. The same script stores 660
reference values of the mixture as internal data, which the package compares with
its compiled evaluation each time it is loaded. The proof of the rounding bound
of the evaluation rests on five properties of these numbers. Each pair is within a
relative $2^{-105}$ of the number it represents, with $|lo| \le 2^{-53} hi$, and
each `density` is within a relative $2^{-53}$ of $\phi(x)$. The cap $1.2 \times
10^{-19}$ that the evaluation places on $\Phi$ below the table exceeds
$\Phi(-9)$. $|He_9(t)| \phi(t) \le 262$ on $[-9.02, 0.02]$, with $He_9$ the
Hermite polynomial of degree 9, which bounds the remainder of the Taylor series.
Each tabulated value of $\Phi$ dominates the increment added to it.
`inst/solver/verify_dd_tables.py` proves the five in exact rational and Arb ball
arithmetic (python-flint), together with the numerical constants that the proof
uses, and a package test asserts that the internal data equal the text copies
bit for bit.
