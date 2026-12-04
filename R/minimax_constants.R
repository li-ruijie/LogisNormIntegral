#' Certified minimax constants for the logistic-normal integral
#'
#' @description
#' A list of length 30. Elements `K1, ..., K30` (strict positive certs) each have three fields:
#' \itemize{
#'   \item `K`: integer, the mixture order.
#'   \item `weights`: numeric vector of length K (sums to 1, all positive).
#'   \item `scales`: numeric vector of length K (distinct, positive).
#' }
#'
#' For K = 1, ..., 11, these are the certified global minimax of the
#' approximation problem \eqn{\inf_{f \in F_K} \sup_z |\Lambda(z) - f(z)|}, proved to
#' equioscillate and to be the unique global minimiser (via varisolvency), with the
#' results set out in the package vignette.
#' Source: 100-digit Newton equioscillation
#' solves (`mp.dps = 160`) for K = 1..11, the K = 11 solve seeded by
#' Sturm-seeded CMA-ES + chain LM + sequential 200k LM in 100-digit arithmetic
#' (Python mpmath). The
#' K = 1..8 solves reproduce the published values of Monahan & Stefanski
#' (Balakrishnan 1992 Table 18.4.1) to about eight significant figures. The
#' K = 9 and K = 10 solves are seeded by CMA-ES + Remez and by
#' perturbed-reference iterated Remez respectively.
#'
#' For K = 12, ..., 30 the constants are computed to 100 digits and satisfy the
#' same four certification criteria, with all weights positive, distinct
#' scales, a strict improvement on every lower order, and strict
#' equioscillation at 2K points. Each order is extrapolated from the three
#' orders below it and solved by Remez exchange with an exact-Jacobian Newton
#' step at 160 or more digits, then confirmed by the same 100-digit Newton
#' equioscillation solve (`mp.dps = 160`), all in Python mpmath.
#'
#' The weights and scales stored here are the doubles nearest to the 100-digit
#' decimals of `inst/certs/minimax_kNN.csv`, converted through 512-bit MPFR
#' values (R package Rmpfr) when the data are built, since `as.numeric()` does
#' not round a string of 100 digits correctly.
#'
#' @format List of 30: `K1`--`K30` (strict positive certs).
#' @seealso [minimax_delta], [phi_minimax_mixture], [logistic_normal_integral]
"minimax_constants"

#' Certified minimax error bounds Delta_K*
#'
#' @description
#' Named numeric vector (`K1, ..., K30`). Element `K` is
#' \eqn{\Delta_K^\star}, the
#' certified error bound for the K-term mixture (the supremum-norm error the mixture
#' is verified to meet). The bounds decrease strictly in K. Each element is the
#' decimal bound of `inst/certs/deltas.csv` rounded upward, to the smallest double
#' not below it, so that the stored double is itself an upper bound. The bound
#' holds for the mixture of the stored decimal constants in exact arithmetic, and
#' `minimax_error(K, rounding = TRUE)` gives the bound on the double that the
#' evaluation functions return. See `inst/certs/README.md`
#' for the certification standard and the package vignette for the equioscillation,
#' local-minimality, and global-optimality results.
#'
#' @format Named numeric vector of length 30 (`K1, ..., K30`).
#' @seealso [minimax_constants], [minimax_error]
"minimax_delta"
