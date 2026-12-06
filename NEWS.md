# LogisNormIntegral 0.3.3

* A test no longer fails on platforms whose `sqrt()` rounds twice, such as
  R 4.5.3 on Windows. It now checks that the R kernel is refused there, as it
  is, while the compiled kernel stays in use. Results do not change.

# LogisNormIntegral 0.3.2

* The proved bound on the returned double now holds for every finite `eta` and
  every finite `v >= 0`. Arguments beyond 2^500 in magnitude are first reduced
  by an exact power of two. Earlier versions returned the reflected sum there,
  which carries no proved bound and was up to 3.0e-16 from the integral in a
  test. Results at arguments up to 2^500 do not change.
* The new script `inst/solver/prove_parameters_arb.py` proves in ball
  arithmetic that every stored weight and scale of the orders 1 to 50 is the
  corresponding parameter of the minimax mixture rounded to 100 significant
  digits.
* The new reproduction script `MediationPackage.R` compares the indirect effect
  averaged over a sample with `mediate()` of the package mediation.

# LogisNormIntegral 0.3.1

* `logistic_normal_integral()` and `minimax_relative_error()` return `NaN` with
  one warning where the variance `v` is negative. Earlier versions returned a
  number without meaning for a small negative `v`, such as 0.6255 for
  `logistic_normal_integral(0.5, -0.1)`.
* The arguments `eta`, `v`, and `z` must be numeric or logical, and anything
  else stops with an error. Earlier versions turned a factor into its codes and
  a date into a number of days. The result keeps the names and dimensions of
  the longer argument and no other attribute, and lengths that do not divide
  give one warning.
* Finite arguments above 2^500 give the limit of the integral, where earlier
  versions returned `NaN`.
* `minimax_relative_error()` returns `Inf` where there is no guarantee and `NA`
  where `v` is missing.
* `phi_small_v()`, `phi_analytic()`, `phi_large_v_global()`, and
  `phi_large_v_base()` stop with a clear error for an argument outside their
  domain, `phi_small_v()` no longer overflows at large arguments, and
  `phi_analytic()` returns the exact value at `v = 0`.
* `predict_indirect_effect_qb()` stops with an error that names the problem for
  a model it cannot serve (an outcome model that is not a binomial glm with the
  logit link or that transforms the mediator, a mediator model that is not
  linear, is weighted, or has another response, an offset, an aliased
  coefficient, a covariate missing from `covar_vals`, or a variable name the
  models do not hold). Earlier versions returned a result without meaning for
  several of these. Factor covariates, a factor treatment, and a gaussian
  `glm()` mediator model now work.
* The group example of `predict_indirect_effect_qb()` gives every individual the
  same parameter draws. The earlier example drew new parameters for each
  individual, which made the group interval several times too narrow.
* The compiled kernel is also refused when a test at load finds that the
  compiler fuses a multiplication with an addition or that the square root is
  rounded twice, as in a build without optimisation on Windows.
* The documentation states the results that hold at every order K, describes
  `method = "direct"` as the reflected sum, and gains guidance with examples on
  `relative = TRUE`.
* The bounds of the orders 47 to 50 in `inst/certs_31_50/deltas.csv` are rounded
  up at the 100th significant digit like the others. No result of the functions
  changes. New reproduction scripts `Rounding.R`, `Figures.R`, and
  `GaussFermi.R` cover the remaining tables and figures of the paper.

# LogisNormIntegral 0.3.0

* Every order from K = 1 to K = 30 ships, and every one is a strict certificate,
  with all weights positive and an error that equioscillates at 2K points. The
  certified bound falls from 9.458e-3 at K = 1 to 1.450e-23 at K = 30.
* The certified mixtures of orders 31 to 50 are deposited as data in
  `inst/certs_31_50/`. The functions evaluate with orders 1 to 30 as before.
* The decimal constants of orders 4 and 11 in `inst/certs/` are corrected in
  their last 8 and 11 digits of 100. The stored doubles and all results are
  unchanged.
* Orders 14, 15, 16, 17, and 22 hold different constants, the strict certificates
  for those orders, so results at those orders change. The bound at K = 22 falls
  from 3.605e-15 to 7.819e-19. The certificate files of the earlier constants are
  removed from `inst/certs/`, which holds `minimax_k01.csv` to `minimax_k30.csv`
  and `deltas.csv`.
* The default order moves from 22 to 24, the lowest order whose bound lies below
  2^-64, in `phi_minimax_mixture()`, `logistic_normal_integral()`,
  `minimax_error()`, `minimax_relative_error()`, `minimax_weights()`,
  `minimax_scales()`, and the inner integral of `predict_indirect_effect_qb()`.
  Results at the default change in the last digits.
* The fields `signed`, `cert_form`, and `sum_abs_weights` are removed from the
  elements of `minimax_constants`, each of which holds `K`, `weights`, and
  `scales` alone. Code that reads any of the removed fields must be updated.
* Every function that takes an order `K` stops with an error unless `K` is a
  single whole number of at least 1. A whole number above 30 is set to 30 with a
  warning, since a higher order cannot improve a double-precision result.
  Earlier versions truncated a non-integer order such as K = 2.5 to 2 without a
  warning.
* The mixture is evaluated in double-double arithmetic and rounded to a double
  once. The returned value is within 2^-54 + 1.74e-18 of the mixture of the
  stored constants, and so within 5.8e-17 of the integral at the default order,
  by a proof that rests on IEEE double arithmetic alone. Earlier versions formed
  the plain sum of `w * pnorm()` in double precision, without reflection, and
  were off by up to 5.99e-16 where measured, at the orders 20, 22, 24, and 30.
  `minimax_error(K, rounding = TRUE)` returns the bound that holds
  for the returned double. The evaluation runs in compiled C code, so
  installing from source now needs a C compiler. Where the compiled code does
  not pass a check of its arithmetic when the package is loaded, an R
  implementation with the same bound runs in its place, with a startup message.
* `logistic_normal_integral()` and `phi_minimax_mixture()` gain the argument
  `method`. The default `"double-double"` is the evaluation above.
  `method = "direct"` returns the reflected sum, the sum of `w * pnorm()`
  formed in double precision at -|eta| and subtracted from one for eta > 0,
  which is somewhat faster on some platforms and has no proved rounding bound.
* The stored weights and scales are the doubles nearest to the certified
  decimals, and each stored bound is rounded upward. Earlier versions converted
  the decimals with `as.numeric()`, which does not round 100-digit strings
  correctly, so some constants were one unit in the last place off and some
  stored bounds lay marginally below their decimals, among them those of K = 1,
  3, 6, and 9 in version 0.2.11.

# LogisNormIntegral 0.2.11

* The reproduction scripts compare with the rare-outcome closed form of Valeri and
  VanderWeele (2013).
* New reproduction scripts: `PublicData.R`, `Quadrature.R` (the error of each
  evaluator against the variance argument), and `RandomIntercept.R`
  (population-averaged probabilities of random-intercept logistic models).

# LogisNormIntegral 0.2.10

* Documentation updates only.
