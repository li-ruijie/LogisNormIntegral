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
  by a proof that rests on IEEE double arithmetic alone. Earlier versions summed
  `w * pnorm()` in double precision and were off by up to 5.7e-16 at every order
  from 19 to 30. `minimax_error(K, rounding = TRUE)` returns the bound that holds
  for the returned double. The evaluation runs in compiled C code, so
  installing from source now needs a C compiler. Where the compiled code does
  not pass a check of its arithmetic when the package is loaded, an R
  implementation with the same bound runs in its place, with a startup message.
* `logistic_normal_integral()` and `phi_minimax_mixture()` gain the argument
  `method`. The default `"double-double"` is the evaluation above.
  `method = "direct"` returns the sum of `w * pnorm()` formed in double
  precision, which is somewhat faster on some platforms and has no proved
  rounding bound.
* The stored weights and scales are the doubles nearest to the certified
  decimals, and each stored bound is rounded upward. Earlier versions converted
  the decimals with `as.numeric()`, which does not round 100-digit strings
  correctly, so some constants were one unit in the last place off and eleven of
  the thirty stored bounds lay marginally below their decimals.

# LogisNormIntegral 0.2.11

* The reproduction scripts compare with the rare-outcome closed form of Valeri and
  VanderWeele (2013).
* New reproduction scripts: `PublicData.R`, `Quadrature.R` (the error of each
  evaluator against the variance argument), and `RandomIntercept.R`
  (population-averaged probabilities of random-intercept logistic models).

# LogisNormIntegral 0.2.10

* Documentation updates only.
