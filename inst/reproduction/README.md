# Manuscript reproduction scripts

Each script regenerates one artifact (table or figure) of the accompanying
manuscript, Li (2026), [arXiv:2611.32270](https://arxiv.org/abs/2611.32270),
from the cert data shipped with the package.

## Scripts

- `Table1.R`: the manuscript's certified-constants table. Certified minimax constants
  $\Delta_K^\star$ for $K = 1, \dots, 11$, with the closure pipeline
  for each $K$.
- `Frontier.R`: the certified frontier over every shipped order, the strict
  certificates for $K = 1, \dots, 30$, with the ratio of successive bounds and an
  empirical max-error check at every order.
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
  rare-outcome closed form of Valeri and VanderWeele (2013). Output:
  `Coverage.output.txt`.
- `PublicData.R`: the odds ratio of the natural indirect effect on two public data
  sets, exact by the certified $K = 22$ mixture against the rare-outcome closed form of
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

## Running

After `R CMD INSTALL ../..` or `devtools::install("../..")`:

```sh
Rscript Table1.R
Rscript Frontier.R
Rscript Example1.R
Rscript Coverage.R
Rscript PublicData.R
Rscript Quadrature.R
Rscript RandomIntercept.R
```

`PirjolTiming.R` additionally needs a clone of the upstream
[`dan-pirjol/logisticNormal`](https://github.com/dan-pirjol/logisticNormal)
package, which is not shipped with this repository:

```sh
git clone https://github.com/dan-pirjol/logisticNormal
Rscript PirjolTiming.R logisticNormal/R
```

A clone that predates the upstream correction of the loop bound receives the
one-line fix of upstream pull request 1 in memory, so the cloned files are
used unmodified on disk. A current clone runs as it is.

Or directly from a clone without installing:

```sh
Rscript -e 'devtools::load_all("../.."); source("Table1.R")'
```

`Table1.R`, `Frontier.R`, `Example1.R`, `Coverage.R`, `PublicData.R`, `Quadrature.R`, and
`RandomIntercept.R` all support the same
two paths to the package, the installed `LogisNormIntegral` or
`devtools::load_all` from a clone, and stop with the same message when neither
is available. Devtools is therefore needed only for the clone path. `Table1.R`,
`Frontier.R`, and `Coverage.R` read the certified constants via package
accessors (`minimax_error(K)`, `minimax_weights(K)`, ...), while `Example1.R`
reaches them through `LogisNormIntegral::logistic_normal_integral()`. `Table1.R`
and `Frontier.R` print their tables to stdout in a near-publication format.
`PirjolTiming.R` reads `../certs/minimax_k11.csv` directly for its direct sum and
calls the installed package for the other mixture column.

## Software environment

The package depends only on base R (>= 3.5.0) and is compiled at installation. The scripts of
this directory use the base
pipe and need R 4.1.0 or later. `Table1.R`, `Frontier.R`, and
`Coverage.R` use only base R and `LogisNormIntegral`. `Example1.R` additionally
needs `statmod` (Gauss-Hermite cross-check of the ground-truth integral), and
optionally the cloned upstream `logisticNormal` sources for its pointwise rows.
`PublicData.R` needs the CRAN packages `faraway` and `mediation`, which it reads
for their data alone. `Quadrature.R` needs `statmod`, and `RandomIntercept.R` needs
`lme4` and `statmod`, with `HSAUR3`, `geepack`, `MASS`, and `mlmRev` for their data.
`PirjolTiming.R` uses base R, the installed package, the shipped $K = 11$
certificate, and the cloned upstream sources named above. Running the seven package-using scripts from a
clone rather than against an installed package also needs `devtools`. The
multivariate-normal parameter draws are made with base `chol()`, so `MASS` is
needed only by `RandomIntercept.R`, which reads one data set from it.

## Expected output

`Table1.R` prints 11 rows. The first 8 reproduce Monahan & Stefanski 1992
Table 18.4.1 to 5 significant figures. The last 3 report the certifications of
this work to 16 significant figures, the ceiling a double carries, with the
audited full-precision bounds in `../certs/deltas.csv`. The monotonic ratio
check at the bottom shows ratios increasing from 0.054 (K = 1→2) to 0.189
(K = 10→11).

`Frontier.R` prints 30 rows (K = 1..30, all strict) and the empirical fp64
max-error at every order. From K = 20 on the certified bound lies below the
rounding of the returned double, so the empirical maximum there is set by the
roundings of the mixture and of `plogis()`, one or two units of
2^-53 (about 1.11e-16), while the exact error of the mixture stays below the bound.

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
