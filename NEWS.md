# LogisNormIntegral 0.3.4

* The reproduction scripts restore the user's `options()` when they finish.

# LogisNormIntegral 0.3.3

* A test no longer fails on platforms whose `sqrt()` rounds twice, such as
  R 4.5.3 on Windows.

# LogisNormIntegral 0.3.2

* The proved bound on the returned double holds for every finite `eta` and every
  finite `v >= 0`. Results at arguments up to 2^500 do not change.
* `inst/solver/prove_parameters_arb.py` proves that the stored weights and scales
  of orders 1 to 50 are the minimax parameters rounded to 100 significant digits.
* The new reproduction script `MediationPackage.R` compares the package with
  `mediate()` of the package mediation.

# LogisNormIntegral 0.3.1

* `logistic_normal_integral()` and `minimax_relative_error()` return `NaN` with a
  warning for a negative variance `v`.
* The arguments `eta`, `v`, and `z` must be numeric or logical. Results keep the
  names and dimensions of the longer argument.
* Finite arguments above 2^500 give the limit of the integral instead of `NaN`.
* `minimax_relative_error()` returns `Inf` where there is no guarantee and `NA`
  where `v` is missing.
* The asymptotic series functions stop with an error outside their domain.
  `phi_small_v()` no longer overflows at large arguments, and `phi_analytic()` is
  exact at `v = 0`.
* `predict_indirect_effect_qb()` stops with an error for models it cannot serve,
  and accepts factor covariates, a factor treatment, and a gaussian `glm()`
  mediator model.
* The group example of `predict_indirect_effect_qb()` uses the same parameter
  draws for every individual. The earlier example gave a group interval several
  times too narrow.
* The compiled code is not used where the compiler or the platform would
  invalidate its rounding bound.
* New reproduction scripts are `Rounding.R`, `Figures.R`, and `GaussFermi.R`.

# LogisNormIntegral 0.3.0

Changes that can affect existing code:

* The default order moves from 22 to 24, so default results change in the last
  digits.
* Orders 14 to 17 and 22 have new constants, so results at those orders change.
* The fields `signed`, `cert_form`, and `sum_abs_weights` are removed from
  `minimax_constants`.
* An order `K` that is not a single whole number of at least 1 is an error, and an
  order above 30 is set to 30 with a warning.
* Installation from source needs a C compiler.

Other changes:

* Every order from K = 1 to K = 30 ships as a strict certificate. The certified
  bound falls from 9.458e-3 at K = 1 to 1.450e-23 at K = 30.
* The mixture is evaluated in double-double arithmetic, with a proved rounding
  error of at most 2^-54 + 1.74e-18. The result is within 5.8e-17 of the integral
  at the default order. `minimax_error(K, rounding = TRUE)` returns the bound that
  includes rounding.
* The new argument `method = "direct"` of `logistic_normal_integral()` and
  `phi_minimax_mixture()` selects a sum in double precision, which has no proved
  rounding bound.
* The stored constants are the doubles nearest to the certified decimals, and the
  stored bounds are rounded upward.
* The certified mixtures of orders 31 to 50 are deposited as data in
  `inst/certs_31_50/`.

# LogisNormIntegral 0.2.11

* The reproduction scripts compare with the rare-outcome closed form of Valeri and
  VanderWeele (2013).
* New reproduction scripts are `PublicData.R`, `Quadrature.R`, and
  `RandomIntercept.R`.

# LogisNormIntegral 0.2.10

* Documentation updates only.
