# Manuscript reproduction scripts

Each script regenerates one or more tables, figures, or reported values of the
accompanying manuscript, Li (2026), [arXiv:2611.32270](https://arxiv.org/abs/2611.32270),
from the cert data shipped with the package. The section "Items of the paper"
below names the script for every table and figure.

## Scripts

- `Frontier.R`: the table of certified minimax constants, $\Delta_K^\star$ for
  $K = 1, \dots, 50$ to ten significant figures with the ratio of successive
  constants to four decimals, read as text from `../certs/deltas.csv` and
  `../certs_31_50/deltas.csv`, and a grid check of the package evaluation at the
  orders 1 to 30 that it evaluates. Output: `Frontier.output.txt`.
- `Rounding.R`: the table of the rounding of the computed value. At $K = 20$, 22,
  24, and 30 it compares the plain double-precision sum, the reflected sum
  (`method = "direct"`), and the default pair evaluation with 256-bit reference
  values, and prints the proved bound $2^{-54} + 2^{-59} + \Delta_K$ of the pair
  evaluation, the largest observed distance of each evaluation from the integral,
  and the share of arguments at which each is more than $10^{-16}$ from it. It also
  prints the largest excess of the distance of the pair evaluation from the
  mixture of its own order over the final rounding, against the proved $2^{-59}$,
  and it ends with the argument at which the reflected sum is
  $3.52 \times 10^{-16}$ from the integral. Output: `Rounding.output.txt`, from
  the run `Rscript Rounding.R full`. With the argument `large` the script checks
  the pair evaluation alone at finite arguments with $|\eta|$ or $v$ above
  $2^{500}$, which the package first reduces by an exact power of two. Output:
  `Rounding.large.output.txt`, from the run `Rscript Rounding.R large 100000`.
- `Figures.R`: the data of the two figures, the error of the $K = 5$ mixture with
  its ten extrema and the error magnitudes of the mixtures of orders 1 to 11 at
  256 bits, written to `tempdir()` as `fig-equiosc.dat`, `fig-equiosc-ext.dat`,
  and `fig-convergence.dat`, with a summary on stdout. Output:
  `Figures.output.txt`.
- `Example1.R`: the application-section worked example and its method-comparison table, a quasi-Bayesian
  speed/bias/accuracy comparison of inner-integral methods (minimax at the
  $K = 24$ default and at $K = 17$ and $K = 11$, a 30-node Gauss-Hermite rule,
  the one-term probit approximation of Gaynor, Schwartz, and Lin (2019), inner
  Monte Carlo, and optionally Pirjol's pointwise Poisson evaluator at truncation orders 10
  and 30) across three outcome-prevalence regimes, against an
  adaptive-quadrature ground truth. Its third part compares the indirect
  effect on the odds-ratio scale with the rare-outcome closed form of Valeri
  and VanderWeele (2013), at the true coefficients across the intercept,
  across the strength of the mediator, and on the three fitted data sets.
  Output: `Example1.output.txt`.
  The Pirjol rows need the upstream sources, which are third-party and not
  shipped. Clone them and pass the R directory to include those rows:
  ```sh
  git clone https://github.com/dan-pirjol/logisticNormal
  Rscript Example1.R logisticNormal/R
  ```
  Without a path the sweep runs without that engine and says so. A clone that
  predates the upstream correction of the loop bound receives the fix of pull
  request 1 in memory, so the upstream files are used unmodified on disk.
- `Coverage.R`: the application-section repeated-sampling claim, frequentist coverage
  of the nominal 95% quasi-Bayesian NIE intervals over 2000 simulated data sets
  per outcome-prevalence regime, for the certified minimax $K = 11$ mixture. Off
  the same outer draws it also reports how often intervals for the odds ratio of
  the indirect effect cover the exact value, by the mixture and by the
  rare-outcome closed form of Valeri and VanderWeele (2013). The regimes are the
  three of `Example1.R` and two with a rare outcome, one at the same mediator
  coefficients and one at half of them. Output: `Coverage.output.txt`.
- `MediationPackage.R`: the natural indirect effect averaged over the sample, by
  the mixture and by `mediate()` of the R package `mediation`, on the three data
  sets of `Example1.R` with 10,000 draws. For every individual the mixture
  evaluates the two integrals at the same parameter draws, where `mediate()`
  draws one value of the mediator. A third row is the mixture with the error
  variance of the mediator model held at its estimate, as `mediate()` holds it,
  which separates the effect of that choice from the Monte Carlo error of the
  single draws. The script prints the three estimates and intervals, their
  spread over ten seeds, the ratios of the mean widths, and the times.
  Output: `MediationPackage.output.txt`.
- `Trapezoid.R`: the explicit mixture beside the remark on the rate. The
  trapezoidal rule in $\log s$ applied to the mixing integral, with its weights
  divided by their sum, is a $K$-term mixture. For $K = 2, \dots, 14$ the script
  chooses its step and centre by search and prints its uniform error beside
  $\Delta_K^\star$ and the bound of the remark. Output: `Trapezoid.output.txt`.
- `PublicData.R`: the odds ratio of the natural indirect effect on two public data
  sets, exact by the certified $K = 24$ mixture against the rare-outcome closed form of
  Valeri and VanderWeele (2013). In the Western Collaborative Group Study (from the
  CRAN package `faraway`) body-mass index and blood pressure are states rather than
  interventions, measured at the same visit, so the script evaluates the mediation
  formula at the fitted models and offers no causal reading of the data. In the
  framing experiment of Brader, Valentino, and Suhay (2008, from the CRAN package
  `mediation`) the news story is randomised, the mediator is an anxiety scale
  measured after it, and the outcome is a request to contact Congress, which follows
  the emotion items in the published questionnaire, with demographic covariates alone.
  A bootstrap gives the sampling spread of the ratio of the two odds ratios there.
  Output: `PublicData.output.txt`.
- `Quadrature.R`: the error of each evaluator against the variance argument $v$, the
  largest error over 801 values of $\eta$ in $[-10, 10]$ of Gauss-Hermite rules with 10
  to 100 nodes, of two one-term approximations, and of the certified mixtures at
  $K = 8$, 11, and 22, with the smallest rule that matches the $K = 11$ bound at each
  $v$ and the time of each evaluator. Output: `Quadrature.output.txt`.
- `RandomIntercept.R`: population-averaged probabilities of random-intercept logistic
  models fitted to five public clustered data sets (from the CRAN packages `HSAUR3`,
  `geepack`, `MASS`, and `mlmRev`), where $v$ is the fitted variance of the intercept,
  by each evaluator, with the difference between the arms of the toenail trial.
  Output: `RandomIntercept.output.txt`.
- `PirjolTiming.R`: the application-section pointwise comparison. Per-point accuracy and
  per-call cost of the corrected Pirjol (2013) Poisson evaluator at truncation
  orders 30 and 10 against adaptive Gauss-Kronrod reference values, and of the
  certified minimax $K = 11$ mixture, both as a direct double-precision sum
  written out in the script and as one call of the package function, on the
  eight-point grid of the upstream bug report. Output: `PirjolTiming.output.txt`.
- `GaussFermi.R`: the comparison with two approximations of the Gauss-Fermi
  integral of semiconductor physics, against adaptive quadrature. It prints the
  number of terms that the alternating error-function series needs for an error
  of $10^{-2}$, $10^{-4}$, and $10^{-6}$ at six arguments, the largest absolute
  and relative errors of the two-branch closed form of Paasch and Scheinert
  (2010) over $|\eta| \le 30$ at six variances, and the relative error of the
  tilted evaluation of the $K = 11$ mixture against its bound. Output:
  `GaussFermi.output.txt`.

## Items of the paper

In the order in which they appear in the paper:

- The figure of the equioscillation of the $K = 5$ error: `Figures.R`.
- The table of certified minimax constants $\Delta_K^\star$, $K = 1, \dots, 50$:
  `Frontier.R`.
- The figure of the error magnitudes for $K = 1, \dots, 11$: `Figures.R`.
- The table of the rounding of the computed value, and the argument at which the
  reflected sum is $3.52 \times 10^{-16}$ from the integral: `Rounding.R`, run as
  `Rscript Rounding.R full`, which draws 250,000 arguments at $K = 20$, 22, and 30
  and 1,000,000 at $K = 24$ from a fixed seed and takes about two hours on one
  core. `Rounding.output.txt` is the output of that run. Without an argument the
  script draws 10,000 arguments for each order, the first 10,000 of the full run,
  so its largest errors are smaller.
- The check of the rounding bound at arguments beyond $2^{500}$ reported in the
  text: `Rounding.R`, run as `Rscript Rounding.R large 100000`.
- The table of the rare-outcome closed form against the exact odds ratio, by $v$
  and by the outcome probability: `Example1.R`.
- The values for the two public data sets reported in the text: `PublicData.R`.
- The table of the error of each evaluator against $v$: `Quadrature.R`.
- The table of alternative evaluations: its Gauss-Hermite entry comes from
  `Quadrature.R`, and its entries for the two-branch approximation and the
  error-function series from `GaussFermi.R`.
- The table of population-averaged probabilities of random-intercept models:
  `RandomIntercept.R`.
- The pointwise comparison with the evaluator of Pirjol (2013) reported in the
  text: `PirjolTiming.R`.
- The table of the principal results of the appendices and their dependencies
  holds no computed values.
- The coverage of the quasi-Bayesian intervals reported in the text:
  `Coverage.R`.
- The uniform errors of the trapezoidal mixture in the remark on the rate:
  `Trapezoid.R`.
- The comparison with `mediate()` of the package `mediation` reported in the
  text: `MediationPackage.R`.
- The table of the method comparison for the natural indirect effect:
  `Example1.R`.

## Running

After `R CMD INSTALL ../..` or `devtools::install("../..")`:

```sh
Rscript Frontier.R
Rscript Rounding.R
Rscript Figures.R
Rscript Example1.R
Rscript Coverage.R
Rscript PublicData.R
Rscript Quadrature.R
Rscript RandomIntercept.R
```

`Rscript Rounding.R N` draws `N` arguments for each order,
`Rscript Rounding.R full` draws the sizes of the table of the paper, and
`Rscript Rounding.R large N` draws `N` arguments beyond $2^{500}$ for each order.

`PirjolTiming.R` additionally needs a clone of the upstream
[`dan-pirjol/logisticNormal`](https://github.com/dan-pirjol/logisticNormal)
package, which is not shipped with this repository:

```sh
git clone https://github.com/dan-pirjol/logisticNormal
Rscript PirjolTiming.R logisticNormal/R
```

It prints to stdout, or to a file named by an optional second argument.

A clone that predates the upstream correction of the loop bound receives the
one-line fix of upstream pull request 1 in memory, so the cloned files are
used unmodified on disk. A current clone runs as it is.

Or directly from a clone without installing:

```sh
Rscript -e 'devtools::load_all("../.."); source("Frontier.R")'
```

`Frontier.R`, `Rounding.R`, `Figures.R`, `Example1.R`, `Coverage.R`, `PublicData.R`,
`Quadrature.R`, and `RandomIntercept.R` all support the same
two paths to the package, the installed `LogisNormIntegral` or
`devtools::load_all` from a clone, and stop with the same message when neither
is available. Devtools is therefore needed only for the clone path. `Frontier.R`
reads the bounds as text from `deltas.csv` through `system.file()`, and `Rounding.R`
and `Figures.R` read the decimal constants of `../certs/` in the same way.
`Coverage.R` reads the certified constants via package
accessors (`minimax_error(K)`, `minimax_weights(K)`, ...), while `Example1.R`
reaches them through `LogisNormIntegral::logistic_normal_integral()`.
`Frontier.R` and `Rounding.R` print their tables to stdout in a near-publication format.
`PirjolTiming.R` reads `../certs/minimax_k11.csv` directly for its direct sum and
calls the installed package for the other mixture column.

## Software environment

The package depends only on base R (>= 3.5.0) and is compiled at installation. The scripts of
this directory use the base pipe and need R 4.1.0 or later. `Coverage.R`, `Example1.R`, and
`PirjolTiming.R` also use the placeholder `_` of the pipe and need R 4.2.0 or later.
`Frontier.R` and `Coverage.R` use only base R and `LogisNormIntegral`. `Rounding.R` and
`Figures.R` need `Rmpfr` for their 256-bit values and stop with a message when it is absent.
`Example1.R` additionally needs `statmod` (Gauss-Hermite cross-check of the ground-truth integral), and
optionally the cloned upstream `logisticNormal` sources for its pointwise rows.
`PublicData.R` needs the CRAN packages `faraway` and `mediation`, which it reads
for their data alone, and `MediationPackage.R` needs `mediation` for its function
`mediate()`. `Quadrature.R` needs `statmod`, and `RandomIntercept.R` needs
`lme4` and `statmod`, with `HSAUR3`, `geepack`, `MASS`, and `mlmRev` for their data.
`PirjolTiming.R` uses base R, the installed package, the shipped $K = 11$
certificate, and the cloned upstream sources named above. Running the eight package-using scripts from a
clone rather than against an installed package also needs `devtools`. The
multivariate-normal parameter draws are made with base `chol()`, so `MASS` is
needed only by `RandomIntercept.R`, which reads one data set from it.

## Expected output

`Frontier.R` prints 50 rows (K = 1..50, all strict), which agree with the table of
the paper in every digit, from 9.457309176e-03 at K = 1 to 1.957152472e-34 at
K = 50, with ratios rising from 0.0539 to 0.3017. The grid check that follows
prints for K = 1..30 the allowed distance, rounded up, and the largest distance
between `plogis()` and the mixture on the grid. From K = 13 on that distance
exceeds Delta_K by the rounding of the two doubles compared, and from K = 19 on it
is set by that rounding alone, one or two units of 2^-53 (about 1.11e-16), while
the exact error of the mixture stays below Delta_K. Runs in about ten seconds.

`Rounding.R` prints one row for each order. With the default of 10,000 arguments
for each order the plain sum is up to 5.1e-16 from the integral and more than
1e-16 from it at 18 to 22% of the arguments, the reflected sum up to 2.4e-16 and
at 1.0 to 1.5% of them, and the pair evaluation up to 6.9e-17, within its bound
at every argument. The figures for the two sums are observations on the arguments
drawn and change with them. At the final argument the reflected sum is 3.52e-16
from the integral. Runs in three to five minutes.

`Figures.R` prints the names of the three files and a summary. The $K = 5$ error
has ten extrema on (0, 13] with alternating signs, all of magnitude
$\Delta_5^\star = 5.953 \times 10^{-7}$, the outermost at z = 12.0192. On the grid
of the convergence data the largest error of every order lies within 0.002% of
$\Delta_K^\star$, and all 2K extrema of every order lie inside the window. The
three files are identical to the data from which the figures of the paper are
drawn. Runs in about ten seconds.

`Example1.R` prints a pointwise-accuracy table (K = 8/11/17 vs Monte Carlo) and a
quasi-Bayesian NIE comparison across three outcome-prevalence regimes. The minimax
$K = 11$ NIE is ~0.41 / 0.32 / 0.24 (low / moderate / high) and agrees with $K = 17$
to >= 10 decimals (the choice of order is below QB sampling resolution). The third
part prints the odds ratio of the indirect effect, exact against the rare-outcome
closed form of Valeri and VanderWeele, which returns 11.02 at the true coefficients
where the exact value runs from 9.85 to 5.27. Those coefficients give $v = 2.56$. With
the mediator coefficients scaled down, the ratio of the closed form to the exact value
is at most 1.022 at $v = 0.16$ and at most 1.151 at $v = 0.64$ over outcome
probabilities from 0.01 to 0.50. When the Pirjol engine is enabled it
reproduces the mixture to all six printed decimals in the low and moderate
regimes, and is undefined on 3 of 10000 draws at order 10 and 4 at order 30 in
the high regime. That evaluator returns a non-finite value at both ends of its
domain. The lower edge is at $v$ below about $0.0265$ at either order, is
order-independent, and sits where the total mediator coefficient is near zero.
All three order-10 draws and three of the four order-30 draws fall below it.
Both upper edges depend on the mean of the inner normal as well as on $v$. The
order-10 edge lies near $v = 142$ at a zero mean, above every draw of this
regime, so it is not exercised here. At order 30 the upper edge lies within
the sampled range, so no single threshold in $v$ describes it.
The fourth order-30 draw is the largest sampled variance of the regime,
$v = 56.5$, the only draw above the lower edge on which the order-30 evaluator
failed. Those draws are dropped and the count is printed. Needs `statmod`.

`Coverage.R` prints a 3-row coverage table. The certified minimax $K = 11$ QB
interval covers the fixed population NIE at close to the nominal 95% in all three
regimes (95.8 / 95.7 / 95.2%, low / moderate / high, as captured). For the odds
ratio of the indirect effect the mixture intervals cover the exact value in 95.8 /
95.8 / 95.2% of replicates and those of the rare-outcome closed form in 39.6 / 70.4 /
87.8%, off the same outer draws. Since the draws
are formed from a Cholesky factor the percentages reproduce across BLAS builds
(see the platform note in `Example1.R`). Runs in about 80 s.

`PublicData.R` prints three rows and a bootstrap table. In the Western Collaborative
Group Study ($n = 3154$, 8.1% with the event, $v = 0.03$) the closed form gives 1.0826
where the exact odds ratio has geometric mean 1.0824 over the participants and lies
between 1.0819 and 1.0825. In the framing experiment ($n = 265$, 33.2% with the event)
the fit with the exposure-mediator interaction has $v = 1.25$ in the exposed arm, and
the closed form gives 1.8044 against a geometric mean of 1.6198 (ratio 1.114). Without
the interaction $v = 0.76$, and the ratio is 1.060. Over 2,000 bootstrap replicates the
ratio has the 95% interval 1.021 to 1.485 with the interaction and 1.015 to 1.171
without it, and exceeds one in every replicate. The mixture agrees with adaptive
quadrature to 2.3e-16 on every potential-outcome mean. Runs in about a minute.

`Quadrature.R` prints the error table, the node counts, and the timings. A rule of
30 nodes errs by 3.7e-13 at $v = 1$, by 2.3e-7 at $v = 4$, and by 2.9e-4 at $v = 16$,
and matching the $K = 11$ bound takes 25 nodes at $v = 1$, 75 at $v = 4$, and 270 at
$v = 16$. The certified mixtures hold their bounds at every $v$. Runs in about two
minutes.

`RandomIntercept.R` prints one row for each data set and the toenail contrast. The
fitted intercept variance runs from 0.23 (Contraception) to 16.1 (toenail). In the
toenail trial a 30-node rule errs by 2.6e-4 and a 100-node rule by 2.3e-7, and the
difference between the arms at month 6 is off by 2.5% with 20 nodes and by 8.3%
with the attenuation formula of Zeger, Liang, and Albert (1988). Runs in about a
minute.

`PirjolTiming.R` prints an eight-row per-point table and a per-call cost
summary. In the captured output the corrected Poisson evaluator at order 30
matches the Gauss-Kronrod reference to at most 2.3e-16 at about 21.8 us per
call, order 10 to at most 1.6e-12 at about 8.6 us, and the certified $K = 11$
mixture to at most 2.4e-14, within its certified bound, at about 11.1 us per
call of the package function and about 1.6 us for a one-line sum of the eleven
terms. Most of a single call of the package function is its fixed cost, and on
vectors the same evaluation costs about 0.4 us per argument. Timings vary with
hardware.
