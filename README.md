# LogisNormIntegral

<!-- badges: start -->
[![R-CMD-check](https://github.com/li-ruijie/LogisNormIntegral/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/li-ruijie/LogisNormIntegral/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

`LogisNormIntegral` is an R package for evaluating the **logistic-normal integral**, the
expected logistic response of a Gaussian latent variable, with a certified bound on the
error of every evaluation.

## The problem

Averaging a logistic response over a normally distributed linear predictor gives

$$
I(\eta, v) \;=\; \mathbb{E}\big[\Lambda(Y)\big], \qquad Y \sim N(\eta, v), \qquad
\Lambda(y) = \frac{1}{1 + e^{-y}} .
$$

This integral has no exact closed form, so it is ordinarily evaluated by adaptive
quadrature or by inner Monte Carlo sampling. Both are costly in computation time when the integral sits
inside an outer loop over parameter draws, which is where applications place it. The
inexpensive alternatives in common use, the rare-outcome formulas of causal mediation and
the one-term probit approximation, carry an error that does not vanish as the outer
sample grows.

This package supplies a third route. A fixed K-term normal-scale mixture collapses the
integral to a finite sum of normal distribution functions, evaluable in closed form, whose
absolute error is bounded uniformly over all $(\eta, v)$ by one certified constant
Delta_K\*. That bound is a property of the shipped constants rather than an estimate
recomputed at each call.

**The guarantee on the returned value.** `logistic_normal_integral()` and
`phi_minimax_mixture()` evaluate the mixture in double-double arithmetic and round it to a
double once. For every finite eta and every finite v >= 0, the returned
double is within 2^-54 + 1.74e-18 of the mixture of the stored constants, by a proof that
rests on IEEE double arithmetic alone, and so within 2^-54 + 1.74e-18 + Delta_K\* of the
integral. At the default order K = 24 that total is at most 5.73e-17, and
`minimax_error(K, rounding = TRUE)` returns it at every order.

## What the package provides

- **Certified minimax normal-scale mixtures.** A K-term mixture
  $\sum_i w_i \Phi(s_i z)$ for the logistic CDF, with uniform absolute error below a
  proved bound Delta_K\*, for every order K = 1, ..., 30. For every K the best K-term
  mixture exists, has positive weights and distinct scales, is the unique minimiser, and
  has an error that equioscillates at exactly 2K points, and the minimax error falls
  strictly with K (Li 2026). The shipped weights and scales are these minimax mixtures
  computed to 100 significant digits, and the uniform error bound Delta_K\* of each order
  is proved for the shipped decimals in Arb ball arithmetic, with a recomputation in
  Python mpmath at 140 digits as a floating-point check. The bound falls from
  Delta <= 9.458e-3 at K = 1 to Delta <= 1.450e-23 at K = 30, below the IEEE
  double-precision unit roundoff 2^-53 from K = 19 on.
- **Closed-form asymptotic series.** Small- and large-variance expansions from the
  exact duality between the integral and Zwegers' Mordell integral.

## Application: causal mediation

The integral is the computational kernel of causal mediation analysis with a binary
outcome and a continuous mediator. The expected potential outcomes, and hence the natural
indirect effect, are logistic-normal integrals in the fitted model parameters, so a
quasi-Bayesian analysis evaluates one per outer draw. A certified mixture evaluation
replaces the inner quadrature or sampling, and its error is bounded by a proved constant,
Delta_K\* plus the rounding of the returned double, rather than by a sampling rate.
`inst/reproduction/Example1.R` times the mixture at the K = 24 default against inner Monte
Carlo at $M_{\rm inner} = 10^4$.
The closed form of Valeri and VanderWeele for the odds ratio of the indirect effect
assumes a rare outcome and does not depend on the intercept of the outcome model. At the
coefficients of that script it returns 11.02 at every prevalence, where the exact odds
ratio is 9.85 when the two outcome probabilities are 0.2 and 1.9 per cent and lies
between 5.27 and 6.41 at the three prevalences the script tests. Those coefficients
describe a strong mediator, with $v = 2.56$. The same script scales the mediator down,
and at $v = 0.16$ the closed form stays within 2.2 per cent of the exact odds ratio at
every outcome probability it tests. On the Western Collaborative Group Study, where
$v = 0.03$ and the outcome is rare, `PublicData.R` finds 1.0826 against an exact
1.0824. In the randomised framing experiment of Brader, Valentino, and Suhay (2008),
where a third of the participants have the outcome and $v = 1.25$, it finds 1.80
against an exact 1.62.
`predict_indirect_effect_qb()` is the entry point, shown under Usage below.

## Installation

The package depends only on base R (>= 3.5.0). It contains C code, so installing it from
source needs a C compiler (Rtools on Windows, the Xcode command line tools on macOS).
Install a tagged source release straight from GitHub:

```r
# install.packages("remotes")
remotes::install_github("li-ruijie/LogisNormIntegral@v0.3.2")
```

Every [release](https://github.com/li-ruijie/LogisNormIntegral/releases) also carries the
source tarball made by `R CMD build`, which includes the built vignette and installs with
the C compiler named above:

```r
install.packages(
  "https://github.com/li-ruijie/LogisNormIntegral/releases/download/v0.3.2/LogisNormIntegral_0.3.2.tar.gz",
  repos = NULL, type = "source")
```

## Usage

```r
library(LogisNormIntegral)

# The logistic-normal integral E[Lambda(Y)], Y ~ N(eta, v)
logistic_normal_integral(eta = 0, v = 1)             # 0.5 by symmetry
logistic_normal_integral(c(-1, 0, 1), v = 2, K = 11)

# Small values to relative accuracy (for example the Gauss-Fermi integral), opt-in,
# with guidance on when to use it under ?logistic_normal_integral
logistic_normal_integral(-30, v = 1, K = 11, relative = TRUE)
minimax_relative_error(v = 1, K = 11)                # 3.2e-11, at every eta

# Certified error bound, weights, and scales for a given order
minimax_error(11)                                    # 1.26e-11
minimax_error(24, rounding = TRUE)                   # below 5.73e-17, bound on the double
minimax_weights(8)
minimax_scales(8)

# The logistic-CDF approximation itself
phi_minimax_mixture(2, K = 10)                       # close to plogis(2)

# Closed-form asymptotic series, branch selected per argument
phi_analytic(0.5, v = 1,  order = 2)                 # small-v series
phi_analytic(10,  v = 20, order = 2)                 # large-v continuation
```

By default the mixture functions use K = 24, the lowest order whose certified bound lies
below 2^-64. Pass `K` to trade accuracy for fewer atoms. The accepted orders are `1:30`,
every one a strict certificate with all weights positive. A whole number above 30 is set
to 30 with a warning, since a higher order cannot improve a double-precision result.

### Fast quasi-Bayesian causal mediation

`predict_indirect_effect_qb()` returns the natural indirect effect (NIE) and expected
potential outcomes for a binary outcome and continuous mediator, with properly
asymmetric quasi-Bayesian intervals:

```r
set.seed(42)
n     <- 500
treat <- rbinom(n, 1, 0.5)
covar <- rnorm(n)
med   <- 0.5 + 1.2 * treat + 0.3 * covar + rnorm(n, sd = 0.8)
y     <- rbinom(n, 1, plogis(-1 + 0.5 * treat + 1.5 * med - 0.2 * covar))
df    <- data.frame(y, treat, med, covar)

mod_m <- lm(med ~ treat + covar, data = df)
mod_y <- glm(y ~ treat + med + covar, data = df, family = binomial)

res <- predict_indirect_effect_qb(
  outcome_model  = mod_y,
  mediator_model = mod_m,
  covar_vals     = data.frame(covar = 0),
  treatment_var  = "treat",
  mediator_var   = "med")
res$NIE
```

## Certified accuracy

Certified uniform absolute error over the whole real line. For every K the bound below is
an upper bound on the error of the shipped mixture, proved in Arb ball arithmetic, and the
shipped mixture is the unique minimax mixture of its order computed to 100 significant
digits. Every bound below is rounded up at the fourth significant figure, so each displayed
value is itself an upper bound:

| K  | Delta_K\* <= | K  | Delta_K\* <= | K  | Delta_K\* <= |
|----|--------------|----|--------------|----|--------------|
| 1  | 9.458e-3     | 11 | 1.259e-11    | 21 | 3.222e-18    |
| 2  | 5.102e-4     | 12 | 2.469e-12    | 22 | 7.819e-19    |
| 3  | 4.356e-5     | 13 | 4.998e-13    | 23 | 1.924e-19    |
| 4  | 4.717e-6     | 14 | 1.041e-13    | 24 | 4.795e-20    |
| 5  | 5.953e-7     | 15 | 2.223e-14    | 25 | 1.210e-20    |
| 6  | 8.388e-8     | 16 | 4.858e-15    | 26 | 3.086e-21    |
| 7  | 1.286e-8     | 17 | 1.085e-15    | 27 | 7.960e-22    |
| 8  | 2.109e-9     | 18 | 2.468e-16    | 28 | 2.075e-22    |
| 9  | 3.657e-10    | 19 | 5.716e-17    | 29 | 5.459e-23    |
| 10 | 6.647e-11    | 20 | 1.347e-17    | 30 | 1.450e-23    |

Use `minimax_error(K)` for the value to double precision, and `inst/certs/deltas.csv` for the
proved bound at its full precision of about 100 digits, which is the figure to quote when a
guarantee is required. Each bound holds for the mixture of the stored decimal constants in
exact arithmetic. The double that the package returns adds a proved rounding error of at most
2^-54 + 1.74e-18, where 2^-54 (about 5.55e-17) is the rounding of a number in [1/2, 1) to a
double, which no double-precision result can avoid, and 1.74e-18 (just above 2^-59) bounds
all the arithmetic before it. `minimax_error(K, rounding = TRUE)` returns the sum of the two,
the bound on the returned double:

| K  | rounding + Delta_K\* <= |
|----|-------------------------|
| 19 | 1.15e-16                |
| 20 | 7.08e-17                |
| 22 | 5.81e-17                |
| 24 | 5.73e-17                |

The total lies below 1e-16 exactly for K = 20, ..., 30, and from K = 19 on the rounding
term exceeds Delta_K\*. The proof assumes IEEE 754 double arithmetic with rounding to
nearest, no wider intermediate precision, and no fusing of a multiplication with an
addition, and it assumes nothing about `pnorm()`, for which R documents no error bound. The
evaluation runs in compiled C code whose source forbids such fusing. When the package is
loaded it tests at run time that the compiled code rounds a product and a subtraction
separately, since a compiler option can override the source, and that it rounds a square root
once, and checks the compiled code against stored reference values. If any check fails it
runs an R implementation of the same operations in its place, which is several times slower
and carries the same bound provided that it passes the reference check itself, and a startup
message says so. If
neither passes, the startup message says that the proved rounding bound does not hold on
that platform.

The proof covers every finite eta and every finite v >= 0. Arguments beyond 2^500 in
magnitude are first reduced by an exact power of two, which moves the mixture by less than
2^-492, so that `logistic_normal_integral(-1e308, 1e308)` is 0. For a non-finite argument
the functions return the reflected sum with no proved bound. It gives the limit there, so
that an infinite eta gives exactly 0 or 1, while an infinite eta with an infinite v gives
`NaN`. A negative v is
not a variance, and `logistic_normal_integral()` returns `NaN` there with one warning for
the call.

With `method = "direct"` the two evaluation functions return the reflected sum instead, the
sum of `w * pnorm()` formed in double precision at -|eta| and subtracted from one for
eta > 0, which no proof covers. Versions before 0.3.0 formed the plain sum, the same
products summed at eta without reflection. Measured against 256-bit MPFR values at 1.75
million arguments at the orders 20, 22, 24, and 30 (`inst/reproduction/Rounding.R`), the plain
sum was off by as much as 5.99e-16 and the reflected sum by as much as 2.80e-16, and a search
directed at the
reflected sum found 3.52e-16 at K = 30. These are observed errors, and no maximum is known
for either sum. Raising the order lowers neither.

The mixtures ship twice, as the LazyData object under `data/` that `minimax_weights()` and
`minimax_scales()` read, and as a plain-text audit deposit under `inst/certs/`. `minimax_error()`
returns the certified bound itself. The double-double constants and the table of the normal
distribution function that the evaluation reads ship as internal data, with exact text copies
in `inst/certs/dd_constants.csv` and `inst/certs/phi_table.csv`. `inst/certs/README.md`
documents the provenance of every copy and carries a verification snippet. `inst/solver/` holds
the Python scripts that computed the constants, that prove every bound of
`inst/certs/deltas.csv` in ball arithmetic and recompute it in multiple precision as a check,
and that prove the properties of the two tables on which the rounding bound rests, with
instructions in its `README.md`. The certified mixtures of orders 31 to 50, whose bounds fall
to 1.958e-34 at K = 50, are deposited as data under `inst/certs_31_50/` for work in higher
precision. The functions of the package evaluate with orders 1 to 30 and do not read them.

## Reproduction

`inst/reproduction/` regenerates the tables, the data of the figures, and the reported values
of the accompanying preprint from the shipped cert data. Each script prints to standard
output, and its captured output is shipped beside it:

- `Frontier.R`: the proved bounds Delta_K\* of every order from 1 to 50, read as text from
  the two `deltas.csv` files and printed to ten significant figures with the ratio to the
  order below, and a grid check of the evaluation at the orders 1 to 30.
- `Rounding.R`: the plain sum, the reflected sum (`method = "direct"`), and the default
  double-double evaluation, each compared with 256-bit values of the integral at the orders
  20, 22, 24, and 30, with 10,000 arguments for each order by default (about three
  minutes) and the full size as an option (needs the package `Rmpfr`).
- `Figures.R`: the data of the two figures, the error of the K = 5 mixture with its ten
  extrema and the error magnitudes of the mixtures of orders 1 to 11, written to
  `tempdir()` (needs `Rmpfr`).
- `Example1.R`: quasi-Bayesian inner-integral speed, bias, and accuracy comparison.
- `Coverage.R`: repeated-sampling coverage of the quasi-Bayesian NIE intervals.
- `Quadrature.R`: the error of Gauss-Hermite rules, of one-term approximations, and of
  the certified mixtures against the variance argument, with their timings.
- `RandomIntercept.R`: population-averaged probabilities of random-intercept logistic
  models on five public clustered data sets, where the variance argument reaches 16.
- `PublicData.R`: the odds ratio of the indirect effect on two public data sets, exact by
  the mixture at the default order 24 against the rare-outcome closed form (needs the
  packages `faraway` and `mediation` for their data).
- `PirjolTiming.R`: per-point accuracy and cost of the corrected Pirjol (2013)
  Poisson evaluator against the certified K = 11 mixture, printed to standard output or
  to a file named by an optional second argument (needs a clone of the upstream
  `dan-pirjol/logisticNormal` package, see `inst/reproduction/README.md`).

The scripts use the base pipe and need R 4.1.0 or later, and `Coverage.R`, `Example1.R`, and
`PirjolTiming.R` need R 4.2.0 or later. `inst/reproduction/README.md` lists the packages
each script needs and the output it prints.

## Mathematical background

The package vignette derives the two families of approximations, states the certification
standard the shipped constants meet, and sets out the existence, equioscillation, uniqueness,
and strict-descent results:

```r
vignette("certified-minimax", package = "LogisNormIntegral")
```

Its source is `vignettes/certified-minimax.Rmd`. The proofs, the certification algorithm, and
the numerical results are given in full in the accompanying preprint, Li (2026),
"Certified minimax normal-scale mixtures for the logistic-normal integral",
[arXiv:2611.32270](https://arxiv.org/abs/2611.32270).

## License

GNU Affero General Public License v3.0 (`LICENSE.md` in the source repository).
Copyright (c) 2026 Ruijie Li.
