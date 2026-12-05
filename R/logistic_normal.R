#' @title Closed-Form Asymptotic and Uniform Solutions for the Logistic-Normal Integral
#' @name logistic_normal
#'
#' @description
#' The logistic-normal integral lacks an exact closed-form solution
#' over the continuous real line. This package provides two classes of solutions:
#'
#' 1. **Mathematical Asymptotics (Exact Duality)**: Duality between the logistic-
#'    normal integral and Zwegers' Mordell integral yields exact asymptotic Taylor
#'    expansions. Accuracy varies across the parameter space (notably at the
#'    crossover variance v ~ 6.0), which can destabilise confidence-interval bounds.
#'
#' 2. **Uniform Minimax Normal Scale Mixture**: A K-term minimax mixture
#'    (Monahan & Stefanski 1992), shipped for every K = 1, ..., 30, gives a
#'    uniform absolute error <= Delta_K* across the entire parameter space in
#'    exact arithmetic, and the returned double adds a proved rounding error
#'    of at most \eqn{2^{-54} + 1.74 \times 10^{-18}} to it.
#'    For every K the best K-term mixture exists, has positive weights and
#'    distinct scales, is the unique global minimiser, and has an error that
#'    equioscillates at exactly 2K points, and the minimax error falls
#'    strictly with K. Monahan & Stefanski conjectured the equioscillation and
#'    computed the K <= 8 values numerically, and the proofs are in Li (2026),
#'    arXiv:2611.32270. The shipped weights and scales are these minimax
#'    mixtures computed to 100 significant digits, and the bound Delta_K* of
#'    each order is proved in ball arithmetic for the shipped decimals
#'    themselves.
#'
#' @details
#' The certified minimax errors (Delta_K*) are bounded as follows, each entry
#' being the stored bound rounded up at the fourth significant figure:
#' \tabular{llllll}{
#'   K = 1 \tab 9.458e-3 \tab K = 11 \tab 1.259e-11 \tab K = 21 \tab 3.222e-18 \cr
#'   K = 2 \tab 5.102e-4 \tab K = 12 \tab 2.469e-12 \tab K = 22 \tab 7.819e-19 \cr
#'   K = 3 \tab 4.356e-5 \tab K = 13 \tab 4.998e-13 \tab K = 23 \tab 1.924e-19 \cr
#'   K = 4 \tab 4.717e-6 \tab K = 14 \tab 1.041e-13 \tab K = 24 \tab 4.795e-20 \cr
#'   K = 5 \tab 5.953e-7 \tab K = 15 \tab 2.223e-14 \tab K = 25 \tab 1.210e-20 \cr
#'   K = 6 \tab 8.388e-8 \tab K = 16 \tab 4.858e-15 \tab K = 26 \tab 3.086e-21 \cr
#'   K = 7 \tab 1.286e-8 \tab K = 17 \tab 1.085e-15 \tab K = 27 \tab 7.960e-22 \cr
#'   K = 8 \tab 2.109e-9 \tab K = 18 \tab 2.468e-16 \tab K = 28 \tab 2.075e-22 \cr
#'   K = 9 \tab 3.657e-10 \tab K = 19 \tab 5.716e-17 \tab K = 29 \tab 5.459e-23 \cr
#'   K = 10 \tab 6.647e-11 \tab K = 20 \tab 1.347e-17 \tab K = 30 \tab 1.450e-23
#' }
#' Each bound is the supremum over the real line of the error of the shipped
#' decimal constants, rounded up at its last stored digit and proved in ball
#' arithmetic (the Arb library, by `inst/solver/rigorous_bound_arb.py`), and
#' `minimax_error()` returns it rounded up to a double.
#' The default order is 24, the lowest whose bound lies below
#' \eqn{2^{-64} \approx 5.42 \times 10^{-20}}. Each bound holds for the mixture
#' of the stored decimal constants in exact arithmetic. The bound on the double
#' that the functions return is given in the next section.
#' See `vignette("certified-minimax")` for the existence, equioscillation,
#' uniqueness, and strict-descent results.
#'
#' Every function that takes an order `K` accepts a single whole number of at
#' least 1. A whole number above 30 is set to 30 with a warning, since 30 is
#' the highest order shipped and the rounding of the returned double exceeds
#' \eqn{\Delta_K^\star} from K = 19 on.
#'
#' @section Accuracy of the returned double:
#' The value returned by [logistic_normal_integral()] and
#' [phi_minimax_mixture()] is within
#' \eqn{2^{-54} + 1.74 \times 10^{-18} + \Delta_K^\star} of the integral (of
#' \eqn{\Lambda(z)} for [phi_minimax_mixture()]), the number that
#' `minimax_error(K, rounding = TRUE)` returns. This total is at
#' most \eqn{5.73 \times 10^{-17}} at the default order K = 24, and the
#' guarantee holds for every finite \eqn{\eta} and every finite
#' \eqn{v \ge 0}.
#'
#' The mixture is evaluated in double-double arithmetic, every intermediate
#' quantity being carried as the unevaluated sum of two doubles, with the normal
#' distribution function rebuilt from a table of \eqn{\Phi} at the multiples of
#' 1/64 in \eqn{[-9, 0]} and a Taylor increment, and the sum is rounded to a
#' double once. On the range above, the returned double is within
#' \eqn{\min(2^{-53} m, 2^{-54}) + 2^{-59}} of the value \eqn{m} of the mixture
#' of the stored 100-digit constants. The proof of this bound assumes IEEE 754
#' double arithmetic with rounding to nearest, no wider intermediate precision,
#' and no fusing of a multiplication with an addition, and it assumes nothing
#' about `pnorm()`. The evaluation runs in compiled code whose source forbids
#' such fusing. When the package is loaded, a run-time test checks that the
#' compiled code rounds a product and a subtraction separately, since a
#' compiler option can override the source, and that it rounds a square root
#' once, and the compiled code is checked against stored reference values. If
#' any check fails, an R implementation of the same operations runs in its
#' place, more slowly and with the same bound, provided that it passes the
#' reference check itself, and a startup message says so when the package is
#' attached. If neither passes, the startup message says that the proved rounding bound does not
#' hold on that platform. Here
#' \eqn{2^{-54} \approx 5.55 \times 10^{-17}} is the rounding of a number in
#' \eqn{[1/2, 1)} to a double, which no double-precision result can avoid, and
#' \eqn{2^{-59} < 1.74 \times 10^{-18}} bounds all the arithmetic before it. The
#' total bound is at most \eqn{1.15 \times 10^{-16}} at K = 19,
#' \eqn{7.08 \times 10^{-17}} at K = 20, and \eqn{5.81 \times 10^{-17}} at
#' K = 22, and it lies below \eqn{10^{-16}} exactly for K = 20, ..., 30. From
#' K = 19 on, \eqn{\Delta_K^\star} lies below the rounding term. The stored
#' constants and the table that the proof relies on are shipped as exact text
#' in `inst/certs/dd_constants.csv` and `inst/certs/phi_table.csv`, and the
#' proof is given in the accompanying paper.
#'
#' Arguments beyond \eqn{2^{500}} in magnitude are first reduced. A variance
#' above \eqn{2^{500}} is multiplied by the power of four that brings it into
#' \eqn{(2^{498}, 2^{500}]}, and \eqn{\eta} by the square root of that
#' power. Both products are exact, unless the one with \eqn{\eta} falls
#' below \eqn{2^{-1022}}, where it is taken as zero. An \eqn{|\eta|} still
#' above \eqn{2^{500}} is then replaced by \eqn{2^{500}}. The reduction moves
#' the mixture by less than \eqn{2^{-492}}, which the bound includes, so that
#' `logistic_normal_integral(-1e308, 1e308)` is 0 and
#' `logistic_normal_integral(2^501, 2^1002)` is within the bound of
#' \eqn{\Phi(1)}.
#'
#' For a non-finite argument the functions return the
#' reflected sum of the products
#' \eqn{w_i \Phi(s_i \eta / \sqrt{1 + s_i^2 v})}, formed in double precision
#' with `pnorm()` at \eqn{-|\eta|} and subtracted from one for
#' \eqn{\eta > 0}, and no bound is proved for that value. The sum gives the
#' limit at such arguments, exactly 0 or 1 for an infinite \eqn{\eta} and 1/2
#' up to rounding for a finite \eqn{\eta} with an infinite \eqn{v}. An
#' infinite \eqn{\eta} with an
#' infinite \eqn{v} gives `NaN`, since the integral has no limit there, and a
#' missing argument gives `NA`. A negative `v` is not a variance, and
#' [logistic_normal_integral()] returns `NaN` at every such element, with one
#' warning for the call.
#'
#' @section Choosing the order and the method:
#' Two arguments trade speed against accuracy. They are the order `K` and, in
#' [logistic_normal_integral()] and [phi_minimax_mixture()], the `method`.
#'
#' **The method decides what is known about the last digits.**
#' `method = "double-double"`, the default, is the evaluation of the previous
#' section. Its result carries the proved bound
#' `minimax_error(K, rounding = TRUE)`. `method = "direct"` forms the
#' reflected sum, the sum of `w * pnorm()` in double precision at
#' \eqn{-|\eta|}, subtracted from one for \eqn{\eta > 0}. No rounding bound is
#' proved for it, since none is documented for `pnorm()`, and
#' `minimax_error(K, rounding = TRUE)` does not apply to it. Measured against
#' 256-bit values at 1.75 million arguments at the orders 20, 22, 24, and 30
#' (the run `Rscript Rounding.R full` of `inst/reproduction`), it was up to
#' \eqn{2.80 \times 10^{-16}} from the integral, and more than
#' \eqn{10^{-16}} from it at about one argument in a hundred, a share that
#' depends on how the arguments are drawn. A search directed at it found
#' \eqn{3.52 \times 10^{-16}} at K = 30, more than six times the rounding that
#' no double can avoid. These figures are observations, and no maximum is
#' known.
#'
#' **The order decides the error of the mixture itself**, the bound
#' \eqn{\Delta_K^\star} of the table above, and the cost of either method is
#' proportional to K. Raising the order helps only while \eqn{\Delta_K^\star}
#' is not small against the rounding of the method. For the default,
#' \eqn{\Delta_K^\star} falls below the rounding term at K = 19, the total
#' bound falls below \eqn{10^{-16}} at K = 20, and from K = 24 on a higher
#' order changes the total bound by less than one part in a thousand. For the
#' reflected sum the limit is K = 19, beyond which its rounding hides any
#' gain.
#'
#' \tabular{lll}{
#'   **Requirement** \tab **Choice** \tab **Error of the returned double** \cr
#'   A bound that can be quoted, at the limit of double precision \tab
#'     default method, K = 24 \tab at most \eqn{5.73 \times 10^{-17}}, proved \cr
#'   The same, at the lowest cost \tab default method, K = 20 \tab
#'     at most \eqn{7.08 \times 10^{-17}}, proved \cr
#'   The last digits are immaterial \tab `"direct"`, K = 19 \tab
#'     no proved bound, up to \eqn{3.52 \times 10^{-16}} observed at orders
#'     20 to 30 \cr
#'   Statistical work to ten digits \tab either method, K = 11 \tab
#'     at most \eqn{1.26 \times 10^{-11}}, where rounding is negligible \cr
#'   Statistical work to eight digits \tab either method, K = 8 \tab
#'     at most \eqn{2.11 \times 10^{-9}}, where rounding is negligible
#' }
#'
#' Use the default method for reference values, for checking other software,
#' for any result whose error bound will be stated, and whenever two results
#' are subtracted or compared near \eqn{10^{-16}}. Use `"direct"` where an
#' error of a few units in the sixteenth decimal place does not matter, as
#' inside a simulation or a sampling loop whose own error is larger by many
#' orders of magnitude, or where the default runs slowly on the platform at
#' hand (see below). At orders up to about 16, \eqn{\Delta_K^\star} exceeds
#' the rounding of either method by a factor of ten or more, so the two
#' methods give the same result for every practical purpose and the choice
#' can be made on speed alone.
#'
#' **Speed.** The default runs in compiled code. On an x86-64 Linux machine its
#' cost on long vectors did not depend on the arguments, about 0.8
#' microseconds per argument at K = 24, whereas the cost of `"direct"`
#' follows that of `pnorm()`, which is lowest near zero. The default took 1.2
#' to 1.9 times as long as `"direct"` there, the higher figures on arguments
#' near zero. On a Windows machine it took less time than `"direct"`, since
#' `pnorm()` is slower there. The ratio therefore depends on the platform and
#' on the arguments, and where speed matters both should be timed with
#' `system.time()` on the arguments at hand. If a startup message reports
#' that the compiled code did not pass its check, the default runs in R,
#' about ten times slower than `"direct"`, with its bound unchanged, and
#' `"direct"` is then the fast choice. Each call also carries a fixed cost,
#' from ten microseconds upward according to the platform and the method, which
#' is many times the cost of one argument, so pass vectors of arguments rather
#' than calling in a loop. The time per argument falls in proportion to K, so
#' K = 11 costs under half of K = 24.
#'
#' @return For `phi_minimax_mixture()` / `logistic_normal_integral()`: the
#'   approximated integral value. For accessors: the underlying certified
#'   weights, scales, or error bound, or the relative error bound of the
#'   tilted evaluation.
NULL

# The one check of the order K, shared by every function that takes it. K must
# be a single finite whole number of at least 1, of type integer or double, so
# 2, 2L, and 2.0 pass and are returned as 2L. Anything else stops, including
# 2.5, which as.integer() alone would truncate to 2 without a warning. A whole
# number above 30 is set to 30 with a warning, since 30 is the highest order
# shipped and the rounding of the returned double exceeds the bound of every
# order from 19 on.
.check_order <- function(K) {
  if (!is.numeric(K) || length(K) != 1L || !is.finite(K) || K != round(K) ||
      K < 1) {
    shown <- if (is.numeric(K) && length(K) == 1L) format(K, digits = 17)
             else paste(deparse(K), collapse = " ")
    stop("K must be a single whole number of at least 1, and got ", shown, ".",
         call. = FALSE)
  }
  if (K > 30) {
    warning("K = ", format(K), " is above 30, the highest order available, ",
            "and K = 30 is used. A higher order cannot improve a ",
            "double-precision result.", call. = FALSE)
    return(30L)
  }
  as.integer(K)
}

#' Evaluate the certified K-term minimax mixture CDF approximation
#'
#' Computes \eqn{f^\star(z) = \sum_i w_i^\star \Phi(s_i^\star z)} using the
#' certified weights and scales for \eqn{K \in \{1, \ldots, 30\}}, every order
#' a strict certificate. The default order 24 has the bound
#' \eqn{\Delta \le 4.795 \times 10^{-20}}.
#'
#' The sum is evaluated in double-double arithmetic and rounded to a double
#' once. For every finite `z` the returned value is within
#' \eqn{2^{-54} + 1.74 \times 10^{-18}} of the mixture of the stored constants,
#' by a proof that rests on IEEE double arithmetic alone, and so within
#' `minimax_error(K, rounding = TRUE)` of the logistic distribution function
#' \eqn{\Lambda(z)}. The section on the returned double in [logistic_normal]
#' gives the details.
#'
#' @param z Numeric (scalar, vector, or array) argument. A logical value is
#'   accepted, so that a bare `NA` passes, and anything else stops with an
#'   error.
#' @param K Integer in 1..30, giving the approximation order. A whole number
#'   above 30 is set to 30 with a warning. Default 24, the lowest order whose
#'   certified bound lies below \eqn{2^{-64}}.
#' @param method `"double-double"`, the default, evaluates the mixture in
#'   double-double arithmetic, with the proved rounding bound described above.
#'   `"direct"` returns the reflected sum, the sum of `w * pnorm()` formed in
#'   double precision at \eqn{-|z|} and subtracted from one for \eqn{z > 0}.
#'   It carries no proved rounding bound, and
#'   `minimax_error(K, rounding = TRUE)` does not apply to it. Its largest
#'   observed distance from the integral is \eqn{3.52 \times 10^{-16}}, found
#'   by a search directed at it at K = 30, and no maximum is known. The
#'   section on choosing the order and the method in [logistic_normal] says
#'   when each is the better choice.
#' @return A double vector, the mixture CDF evaluated at `z`, with the names
#'   and dimensions of `z` and no other attribute.
#' @export
#' @examples
#' phi_minimax_mixture(0, K = 8)      # ~ 0.5
#' phi_minimax_mixture(2, K = 10)     # close to Lambda(2) = 1/(1+exp(-2))
phi_minimax_mixture <- function(z, K = 24L, method = c("double-double", "direct")) {
  K <- .check_order(K)
  .mixture_value(z, 0, K, match.arg(method))
}

#' Evaluate the logistic-normal integral via the certified minimax mixture
#'
#' Computes
#' \deqn{I(\eta, v) = E[\Lambda(Y)], \quad Y \sim N(\eta, v)}
#' using the K-term certified minimax mixture approximation to \eqn{\Lambda}.
#'
#' In exact arithmetic the mixture \eqn{\widehat{I}_K} of the stored constants
#' satisfies \eqn{|I - \widehat{I}_K| \le \Delta_K^\star},
#' where \eqn{\Delta_K^\star} is the proved bound returned by
#' `minimax_error()`.
#'
#' The mixture is evaluated in double-double arithmetic and rounded to a double
#' once. For every finite \eqn{\eta} and every finite \eqn{v \ge 0}, the
#' returned double is within
#' \eqn{\min(2^{-53} \widehat{I}_K, 2^{-54}) + 2^{-59}} of
#' \eqn{\widehat{I}_K(\eta, v)}, by a proof that rests on IEEE double
#' arithmetic alone, so it is within
#' \eqn{2^{-54} + 1.74 \times 10^{-18} + \Delta_K^\star} of the integral, the
#' value of `minimax_error(K, rounding = TRUE)`. That total is at most
#' \eqn{5.73 \times 10^{-17}} at the default K = 24. For a non-finite
#' argument no bound is proved. The section on the returned double in
#' [logistic_normal] gives the details, including the values returned at
#' infinite and missing arguments.
#'
#' The bound is absolute, and a small value of the integral can lose all its
#' relative accuracy. With `relative = TRUE` the small values are evaluated
#' through an exact identity that bounds the relative error instead. The
#' section below says when to use it.
#'
#' @section Small values and relative accuracy:
#' **What `relative = TRUE` does.** The bound \eqn{\Delta_K^\star} is
#' absolute. As \eqn{\eta \to -\infty} the integral decays like
#' \eqn{e^{\eta + v/2}}, while the mixture decays like a Gaussian tail, so the
#' relative error of the mixture tends to one and every significant digit is
#' lost. With `relative = TRUE` every argument with \eqn{\eta < -v/2} is
#' evaluated through the exact identity
#' \deqn{I(\eta, v) = e^{\eta + v/2}\, I(-\eta - v, v),}
#' which follows from \eqn{\Lambda(x) = e^{x} \Lambda(-x)}, and every other
#' argument is evaluated as usual. The second factor is at least
#' \eqn{I(-v/2, v)}, so in exact arithmetic the absolute bound becomes the
#' relative bound \eqn{\Delta_K^\star / I(-v/2, v)}, which holds at every
#' \eqn{\eta}, depends on \eqn{v} alone, and is returned by
#' [minimax_relative_error()].
#'
#' The relative errors measured at \eqn{v = 1} show the effect. The two middle
#' columns are the default evaluation at K = 11 and K = 24, and the last
#' column is the tilted evaluation, the worse of the two orders.
#' \tabular{rrrrr}{
#'   \eqn{\eta} \tab \eqn{I(\eta, 1)} \tab K = 11 \tab K = 24 \tab
#'     `relative = TRUE` \cr
#'   \eqn{-5} \tab 1.1e-2 \tab 2e-13 \tab 0 \tab below 5e-16 \cr
#'   \eqn{-10} \tab 7.5e-5 \tab 5e-9 \tab 0 \tab below 3e-13 \cr
#'   \eqn{-20} \tab 3.4e-9 \tab 1e-3 \tab 9e-13 \tab below 3e-12 \cr
#'   \eqn{-30} \tab 1.5e-13 \tab 0.67 \tab 5e-8 \tab below 3e-13 \cr
#'   \eqn{-40} \tab 7.0e-18 \tab 1.0 \tab 6e-3 \tab 0 \cr
#'   \eqn{-60} \tab 1.4e-26 \tab 1.0 \tab 0.93 \tab 0
#' }
#'
#' **When to use it.** Use `relative = TRUE` when the answer is a small
#' probability that will be divided, logged, or multiplied by something large.
#' Such uses include risk ratios and odds ratios of rare outcomes,
#' log-likelihood contributions \eqn{\log I} of rare events, upper tails, and
#' the Gauss-Fermi integral of semiconductor physics in the nondegenerate
#' regime, which is \eqn{I(\eta, v)} with \eqn{\eta} the reduced Fermi level
#' and \eqn{v} the squared width of a Gaussian density of states. At K = 24
#' the ratio \eqn{I(-24, 1) / I(-25, 1)} is 2.718281827558 by default and
#' 2.718281828168 with `relative = TRUE`, the latter correct to the digits
#' shown. For an upper tail \eqn{1 - I(\eta, v)} at a large \eqn{\eta},
#' compute `logistic_normal_integral(-eta, v, relative = TRUE)`, which equals
#' it by symmetry, and do not subtract from one.
#'
#' **When it is not needed.** Where \eqn{\eta \ge -v/2} nothing is tilted,
#' and the result is identical to the default. Where the value is not small
#' the default already suffices. At K = 24 it is good to \eqn{10^{-10}} in
#' relative terms for any value above about \eqn{6 \times 10^{-7}}, and at
#' K = 11 the same needs a value above about 0.1. For a difference of
#' probabilities, such as a risk difference or an indirect effect on the
#' difference scale, the absolute error is what counts, and the tilt brings
#' nothing.
#'
#' **Why it is not the default.** In exact arithmetic tilting costs nothing,
#' since for \eqn{\eta < -v/2} the tilted error is at most
#' \eqn{e^{\eta + v/2} \Delta_K^\star}. In double precision it has these
#' costs.
#' \enumerate{
#'   \item The proved rounding bound is lost on every argument with
#'     \eqn{\eta < -v/2}, which for a small \eqn{v} is nearly half of all
#'     arguments, values near one half included. The bound covers the mixture
#'     factor \eqn{\widehat{I}_K(-\eta - v, v)} alone, and the rounding of the
#'     tilted argument \eqn{-\eta - v}, of `exp()`, and of the product lies
#'     outside it. Measured at K = 24 for \eqn{v} = 0.01, 0.25, 1, and 9, on
#'     4000 arguments at each with \eqn{\eta} between \eqn{-v/2 - 3} and
#'     \eqn{-v/2}, the default was within 1.0 unit of \eqn{2^{-53}} in relative
#'     terms and the tilted value within 2.2 to 3.0 units, with nothing proved.
#'   \item The exact complement is lost. By default the values at \eqn{\eta}
#'     and \eqn{-\eta} sum to exactly one, and with the tilt they miss it by
#'     rounding.
#'   \item The tilted function is no longer a mixture of normal distribution
#'     functions. It has a seam at \eqn{\eta = -v/2}, where its derivative
#'     jumps by an amount of the order of \eqn{\Delta_K^\star}, and the
#'     formulas of mediation effects, their derivatives, and the collapse over
#'     several mediators are stated for the untilted sum.
#'   \item `exp()` differs between mathematical libraries in the last bit, so
#'     tilted results need not be identical across platforms.
#'   \item The guarantee weakens as \eqn{v} grows. At K = 11 it is at most
#'     \eqn{3.17 \times 10^{-11}} at \eqn{v = 1}, \eqn{6.07 \times 10^{-9}} at
#'     \eqn{v = 36}, and \eqn{2.82 \times 10^{-5}} at \eqn{v = 100}, and at
#'     K = 24 it is at most \eqn{1.21 \times 10^{-19}},
#'     \eqn{2.32 \times 10^{-17}}, and \eqn{1.08 \times 10^{-13}}. For a large
#'     \eqn{v}, raise K and read the guarantee from
#'     [minimax_relative_error()].
#' }
#'
#' @param eta Mean of the Gaussian predictor (scalar, vector, or array).
#' @param v Variance of the Gaussian predictor (scalar, vector, or array). A
#'   negative `v` gives `NaN` at that element, with one warning for the call.
#'   Both `eta` and `v` must be numeric, or logical so that a bare `NA` passes,
#'   and anything else stops with an error. They are recycled to the length of
#'   the longer, with one warning when that length is not a multiple of the
#'   shorter.
#' @param K Integer in 1..30, giving the approximation order. A whole number
#'   above 30 is set to 30 with a warning. Default 24, the lowest order whose
#'   certified bound lies below \eqn{2^{-64}}.
#' @param relative `TRUE` to evaluate arguments with `eta < -v / 2` through the
#'   exponential-tilt identity, which bounds the relative error (see the
#'   section on small values). Default `FALSE`, the mixture itself.
#' @param method `"double-double"`, the default, evaluates the mixture in
#'   double-double arithmetic, with the proved rounding bound described above.
#'   `"direct"` returns the reflected sum, the sum of `w * pnorm()` formed in
#'   double precision at \eqn{-|\eta|} and subtracted from one for
#'   \eqn{\eta > 0}. It carries no proved rounding bound, and
#'   `minimax_error(K, rounding = TRUE)` does not apply to it. Its largest
#'   observed distance from the integral is \eqn{3.52 \times 10^{-16}}, found
#'   by a search directed at it at K = 30, and no maximum is known. The
#'   section on choosing the order and the method in [logistic_normal] says
#'   when each is the better choice.
#' @return A double vector, the approximated integral, vectorised over
#'   (eta, v). It carries the names and dimensions of the longer argument and
#'   no other attribute.
#' @export
#' @examples
#' # E[Lambda(Y)], Y ~ N(eta, v), via the certified mixture
#' logistic_normal_integral(0, 1)                  # 0.5 by symmetry
#' logistic_normal_integral(c(-1, 0, 1), v = 2, K = 11)
#'
#' # A ratio of two rare probabilities needs relative accuracy
#' rare <- logistic_normal_integral(c(-24, -25), 1)
#' tilted <- logistic_normal_integral(c(-24, -25), 1, relative = TRUE)
#' print(rare[1] / rare[2], digits = 13)      # 2.718281827558
#' print(tilted[1] / tilted[2], digits = 13)  # 2.718281828168, correct
#'
#' # An upper tail 1 - I(30, 1), by symmetry and not by subtraction
#' 1 - logistic_normal_integral(30, 1)                # 1.54321e-13, 4th digit wrong
#' logistic_normal_integral(-30, 1, relative = TRUE)  # 1.542811e-13
#'
#' # The relative guarantee weakens as v grows, and a higher order restores it
#' minimax_relative_error(c(1, 36, 100), K = 11)  # <= 3.17e-11, 6.07e-9, 2.82e-5
#' minimax_relative_error(c(1, 36, 100), K = 24)  # <= 1.21e-19, 2.32e-17, 1.08e-13
logistic_normal_integral <- function(eta, v, K = 24L, relative = FALSE,
                                     method = c("double-double", "direct")) {
  K <- .check_order(K)
  method <- match.arg(method)
  if (!isTRUE(relative) && !isFALSE(relative)) {
    stop("relative must be TRUE or FALSE.")
  }
  if (relative) {
    arguments <- .mixture_arguments(eta, v)
    eta <- arguments[["eta"]]
    v <- arguments[["v"]]
    ## A missing argument and a negative v are left to the untilted evaluation,
    ## which returns NA and NaN for them.
    tilt <- !is.na(eta) & !is.na(v) & v >= 0 & eta < -v / 2
    value <- .mixture_recycled(ifelse(tilt, -eta - v, eta), v, K, method)
    tilted <- as.numeric(ifelse(tilt, exp(eta + v / 2) * value, value))
    return(`attributes<-`(tilted, arguments[["shape"]]))
  }
  .mixture_value(eta, v, K, method)
}

#' Certified minimax error bound Delta_K*
#'
#' Returns the certified error bound \eqn{\Delta_K^\star} for the K-term mixture
#' approximation of the logistic CDF, or with `rounding = TRUE` the proved bound
#' on the error of the double that the evaluation returns. Source: the audit
#' deposit in `inst/certs/`.
#'
#' The two bounds cover different quantities.
#' \itemize{
#'   \item \eqn{\Delta_K^\star} (`rounding = FALSE`) bounds the error of the
#'     mixture of the stored decimal constants in exact arithmetic, against
#'     \eqn{\Lambda(z)} and so against the integral \eqn{I(\eta, v)} at every
#'     argument.
#'   \item \eqn{2^{-54} + 1.74 \times 10^{-18} + \Delta_K^\star}
#'     (`rounding = TRUE`) bounds the error of the double that
#'     [logistic_normal_integral()] and [phi_minimax_mixture()] return, for
#'     every finite \eqn{\eta} and every finite \eqn{v \ge 0}. The proof
#'     assumes IEEE 754 double arithmetic
#'     with rounding to nearest, no wider intermediate precision, and no fusing
#'     of a multiplication with an addition.
#' }
#' The bound with rounding is at most \eqn{1.15 \times 10^{-16}} at K = 19,
#' \eqn{7.08 \times 10^{-17}} at K = 20, \eqn{5.81 \times 10^{-17}} at K = 22,
#' and \eqn{5.73 \times 10^{-17}} at the default K = 24, and it lies below
#' \eqn{10^{-16}} exactly for K = 20, ..., 30. From K = 19 on the rounding term
#' exceeds \eqn{\Delta_K^\star}. The section on the returned double in
#' [logistic_normal] describes the evaluation.
#'
#' @param K Integer in 1..30, giving the approximation order. A whole number
#'   above 30 is set to 30 with a warning. Default 24.
#' @param rounding `FALSE` (default) to return \eqn{\Delta_K^\star}, which holds
#'   in exact arithmetic. `TRUE` to return
#'   \eqn{2^{-54} + 1.74 \times 10^{-18} + \Delta_K^\star}, the proved bound on
#'   the returned double, where \eqn{2^{-54}} bounds the final rounding to a
#'   double and \eqn{1.74 \times 10^{-18}}, a decimal just above
#'   \eqn{2^{-59}}, bounds the arithmetic before it.
#' @return A number. With `rounding = FALSE`, the proved bound
#'   \eqn{\Delta_K^\star}, stored as the smallest double not below the decimal
#'   bound of `inst/certs/deltas.csv`. With
#'   `rounding = TRUE`, that number plus \eqn{2^{-54} + 1.74 \times 10^{-18}}.
#' @export
#' @examples
#' minimax_error(8)   # below 2.109e-9
#' minimax_error(11)  # 1.26e-11
#' minimax_error(24, rounding = TRUE)  # below 5.73e-17, the bound on the double
minimax_error <- function(K = 24L, rounding = FALSE) {
  K <- .check_order(K)
  if (!isTRUE(rounding) && !isFALSE(rounding)) {
    stop("rounding must be TRUE or FALSE.")
  }
  if (rounding) {
    return(.DD_ROUNDING + minimax_error(K))
  }
  ## Qualified, not bare. The datasets live in the LazyData environment, which
  ## `library()` attaches to the search path but which is not on a package
  ## function's namespace-imports-base lookup chain. A bare reference therefore
  ## resolves only when the caller happened to attach the package, and fails
  ## under `LogisNormIntegral::minimax_error()` on a loaded-but-unattached
  ## namespace, which is how the reproduction scripts call it.
  LogisNormIntegral::minimax_delta[[paste0("K", K)]]
}

#' Relative error bound of the tilted evaluation
#'
#' Returns a bound on the relative error of
#' `logistic_normal_integral(eta, v, K, relative = TRUE)` that holds at every
#' `eta` in exact arithmetic. The bound is \eqn{\Delta_K^\star / I(-v/2, v)},
#' and it is computed without quadrature as
#' \eqn{\Delta_K^\star / (\widehat{I}_K(-v/2, v) - \epsilon_K)}, with
#' \eqn{\widehat{I}_K(-v/2, v)} the double that [logistic_normal_integral()]
#' returns and \eqn{\epsilon_K} the total bound
#' `minimax_error(K, rounding = TRUE)`, the returned value less its total
#' bound being a lower bound on the integral.
#' The bound weakens as `v` grows, since \eqn{I(-v/2, v)} decreases, and where
#' the mixture value does not exceed \eqn{\epsilon_K} no guarantee is
#' available and the result is `Inf`. This includes an infinite `v` and every
#' `v` so large that the mixture value at \eqn{-v/2} is zero in double
#' precision.
#'
#' In double precision the mixture factor of the tilted evaluation carries the
#' proved rounding error described in [logistic_normal_integral()] in addition.
#' No bound is proved for the rounding of the tilted argument, of `exp()`, and
#' of the product, so the value returned here bounds the relative error of the
#' tilted result in exact arithmetic only. The section on small values in
#' [logistic_normal_integral()] says when the tilted evaluation is worth its
#' costs.
#'
#' @param v Variance of the Gaussian predictor (scalar, vector, or array),
#'   numeric or logical. Anything else stops with an error.
#' @param K Integer in 1..30, giving the approximation order. A whole number
#'   above 30 is set to 30 with a warning. Default 24.
#' @return A double vector of the relative error bounds, vectorised over `v`,
#'   with the names and dimensions of `v` and no other attribute. It is `Inf`
#'   where there is no guarantee, `NA` where `v` is missing, and `NaN` where
#'   `v` is negative, with one warning for the call.
#' @export
#' @examples
#' minimax_relative_error(c(1, 9, 36), K = 11)  # 3.2e-11, 1.3e-10, 6.1e-9
#' minimax_relative_error(c(1, 36, 100), K = 24)  # <= 1.21e-19, 2.32e-17, 1.08e-13
#' minimax_relative_error(c(Inf, NA))             # Inf NA
minimax_relative_error <- function(v, K = 24L) {
  K <- .check_order(K)
  arguments <- .mixture_arguments(v, v)
  v <- arguments[["v"]]
  floor_value <- .mixture_recycled(-v / 2, v, K, "double-double") -
    minimax_error(K, rounding = TRUE)
  ## No guarantee where the lower bound on the integral is not positive, which
  ## includes an infinite v, where the mixture value is not a number.
  guaranteed <- !is.na(floor_value) & floor_value > 0
  bound <- replace(rep_len(Inf, length(v)), guaranteed,
                   minimax_error(K) / floor_value[guaranteed])
  bound <- replace(bound, is.na(v), NA_real_)
  bound <- replace(bound, !is.na(v) & v < 0, NaN)
  `attributes<-`(bound, arguments[["shape"]])
}

#' Certified minimax weights for K-term mixture
#'
#' Returns the weights as the doubles nearest to the certified 100-digit
#' decimals of `inst/certs/minimax_kNN.csv`. The evaluation functions carry
#' each weight as a pair of doubles, of which the value returned here is the
#' leading one (`inst/certs/dd_constants.csv`).
#'
#' @param K Integer in 1..30, giving the approximation order. A whole number
#'   above 30 is set to 30 with a warning. Default 24.
#' @return Numeric vector of K positive weights, the doubles nearest to the
#'   certified decimals. The decimals sum to 1 up to a defect of at most
#'   \eqn{1.23 \times 10^{-100}}, and the doubles sum to 1 up to their rounding.
#' @export
#' @examples
#' w <- minimax_weights(8)
#' sum(w)   # 1
minimax_weights <- function(K = 24L) {
  K <- .check_order(K)
  ## Qualified rather than bare, for the LazyData lookup reason given in
  ## `minimax_error()`.
  LogisNormIntegral::minimax_constants[[paste0("K", K)]]$weights
}

#' Certified minimax scales for K-term mixture
#'
#' Returns the scales as the doubles nearest to the certified 100-digit
#' decimals of `inst/certs/minimax_kNN.csv`. The evaluation functions carry
#' each scale and its square as pairs of doubles, the leading double of the
#' scale being the value returned here (`inst/certs/dd_constants.csv`).
#'
#' @param K Integer in 1..30, giving the approximation order. A whole number
#'   above 30 is set to 30 with a warning. Default 24.
#' @return Numeric vector of K distinct positive scales, the doubles nearest to
#'   the certified decimals.
#' @export
#' @examples
#' minimax_scales(8)
minimax_scales <- function(K = 24L) {
  K <- .check_order(K)
  ## Qualified rather than bare, for the LazyData lookup reason given in
  ## `minimax_error()`.
  LogisNormIntegral::minimax_constants[[paste0("K", K)]]$scales
}

#' Small-v asymptotic series for Pirjol's logistic-normal integral
#'
#' Asymptotic series for the small-variance regime, derived via the
#' transformed Mordell integral representation. Approximates Pirjol's
#' \eqn{\varphi(\eta, v) = 1 - I(\eta, v)}, the reflected form of the integral
#' computed by [logistic_normal_integral].
#'
#' @section Regime of validity:
#' The series is asymptotic, not convergent, so a fixed truncation has a floor
#' that grows with `v`. Against adaptive quadrature at `order = 1` and
#' \eqn{\eta \in [-4, 4]}, the worst-case absolute error is about 1.6e-2 at
#' v = 1, 1.2e-1 at v = 4, and 1.7e-1 at v = 6. Raising `order` helps only while
#' `v` is small. For a bound that holds uniformly in \eqn{(\eta, v)}, use
#' [logistic_normal_integral], whose certified mixture meets
#' \eqn{\Delta_K^\star}. These functions are provided for analytical work in the
#' asymptotic regimes.
#'
#' @param eta Mean of the Gaussian predictor (scalar or vector).
#' @param v Variance of the Gaussian predictor (small, scalar or vector).
#' @param order Number of correction terms (0, 1, or 2)
#' @return Series-truncated approximation to
#'   \eqn{\varphi(\eta, v) = 1 - I(\eta, v)}.
#' @export
#' @examples
#' # Small-variance series, vectorised over eta and v
#' phi_small_v(c(-1, 0, 1), v = 0.5, order = 2)
phi_small_v <- function(eta, v, order = 1) {
  .assert_order(order, "phi_small_v")
  if (!is.numeric(eta) || !is.numeric(v)) {
    stop("phi_small_v: eta and v must be numeric.", call. = FALSE)
  }
  if (any(is.infinite(eta)) || any(is.infinite(v)) || any(v < 0, na.rm = TRUE)) {
    stop("phi_small_v needs a finite eta and a finite nonnegative v.", call. = FALSE)
  }
  ## The series is 0.5 exp(v/8 - eta/2) sech(beta/2) times a polynomial in
  ## S = sech(beta/2), with beta = eta - v/2. It is formed from exp(-|beta|/2),
  ## which cannot overflow, where cosh(beta/2) and its powers overflow once
  ## |beta| exceeds about 470, and the prefactor alone once eta is below -1420.
  half <- abs(eta - v / 2) / 2
  S <- 2 * exp(-half) / (1 + exp(-2 * half))
  lead <- exp(v / 8 - eta / 2 - half) / (1 + exp(-2 * half))
  res <- 1
  if (order >= 1) {
    ## 0.25 (cosh^2 - 2) / cosh^3, divided by sech.
    res <- res + (v / 2) * 0.25 * (1 - 2 * S^2)
  }
  if (order >= 2) {
    # Closed-form 4th derivative of sech(x/2) at x = beta (the heat-kernel
    # term). d^4/dx^4 sech(x/2) = (1/16)(sech - 20 sech^3 + 24 sech^5)(x/2).
    # The large-v branch uses the identical expression in cos. A 5-point
    # finite difference divides cancellation noise by h^4, so the correction
    # was dominated by roundoff (order-2 error worse than order-1).
    res <- res + 0.5 * (v / 2)^2 * (1 / 16) * (1 - 20 * S^2 + 24 * S^4)
  }
  lead * res
}

# Scalar contract for the large-v and dispatch asymptotic functions. Their
# domain mapping (floor(eta / v), the reflection recursion, the v <= 6
# dispatch) is per-element, unlike phi_small_v which is plain vectorised
# arithmetic. Guard with a clear message instead of a cryptic length error.
.assert_scalar_eta_v <- function(eta, v, fn) {
  if (length(eta) != 1L || length(v) != 1L) {
    stop(fn, " is scalar in `eta` and `v`. Use mapply() or Map() over ",
         "(eta, v) to evaluate on a vector of inputs.")
  }
}

# Highest asymptotic correction the series actually implement. Both phi_small_v
# and phi_large_v_base stop at the `order >= 2` branch, and the .small_terms and
# .large_terms tables carry four entries, exactly enough for .trunc_ratio to read
# the first omitted term at orders 0, 1, and 2. Without this guard order 3 read
# past the end of those tables into an NA comparison, and any higher order
# silently returned the order-2 value.
.MAX_ASYMPTOTIC_ORDER <- 2L

# The continuation of the large-variance series applies Pirjol's recurrence
# floor(|eta| / v) times. Above this many steps v is far too small for that
# series to mean anything, and the loop would run for minutes.
.MAX_CONTINUATION <- 1e4

.assert_order <- function(order, fn) {
  if (length(order) != 1L || !is.numeric(order) || !is.finite(order) ||
      order != round(order) || order < 0L ||
      order > .MAX_ASYMPTOTIC_ORDER) {
    stop(fn, " supports `order` 0, 1, or ", .MAX_ASYMPTOTIC_ORDER,
         " only, and got ", paste(format(order), collapse = ", "),
         ". The series implement no higher correction.", call. = FALSE)
  }
}

#' Large-v asymptotic base function on the fundamental domain
#'
#' Evaluates the large-variance series derived from Zwegers' Mordell integral.
#' Valid on the fundamental domain 0 < eta < v. Approximates Pirjol's
#' \eqn{\varphi(\eta, v) = 1 - I(\eta, v)}.
#'
#' @section Regime of validity:
#' The correction terms carry powers of \eqn{2\pi^2 / v}, which is below one
#' only for \eqn{v > 2\pi^2 \approx 19.7}, and the series has poles at the two
#' edges eta = 0 and eta = v of the fundamental domain. It is therefore
#' informative only for large `v` and for eta well inside the domain. Against
#' adaptive quadrature at `order = 1` and \eqn{\eta \in [0.15v, 0.85v]}, the
#' worst-case absolute error is about 6.9 at v = 6, 2.9 at v = 10, 0.83 at
#' v = 20, and 7.7e-2 at v = 60. On \eqn{6 \le v \le 25} neither this series nor
#' [phi_small_v] is accurate. Use [logistic_normal_integral] there, and wherever
#' a bound uniform in \eqn{(\eta, v)} is wanted.
#'
#' @param eta Mean of the Gaussian predictor (scalar).
#' @param v Variance of the Gaussian predictor (scalar).
#' @param order Number of correction terms (0, 1, or 2)
#' @return A numeric scalar, the order-truncated large-variance asymptotic
#'   approximation to \eqn{\varphi(\eta, v) = 1 - I(\eta, v)} on the
#'   fundamental domain 0 < eta < v.
#' @export
#' @examples
#' # Large-variance series on the fundamental domain 0 < eta < v
#' phi_large_v_base(10, v = 20, order = 2)
phi_large_v_base <- function(eta, v, order = 1) {
  .assert_scalar_eta_v(eta, v, "phi_large_v_base")
  .assert_order(order, "phi_large_v_base")
  if (!is.numeric(eta) || !is.numeric(v) || !is.finite(eta) || !is.finite(v)) {
    stop("phi_large_v_base needs a finite eta and a finite positive v.", call. = FALSE)
  }
  if (eta <= 0 || eta >= v) stop("phi_large_v_base is only valid for 0 < eta < v")
  a <- pi * (1 - 2 * eta / v)
  prefactor <- sqrt(pi / (2 * v)) * exp(-eta^2 / (2 * v))
  c <- cos(a / 2)
  term0 <- 1 / c
  res <- prefactor * term0
  if (order >= 1) {
    term1 <- - (2 * pi^2 / v) * (0.25 * (2 - c^2) / c^3)
    res <- res + prefactor * term1
  }
  if (order >= 2) {
    term2 <- 0.5 * (2 * pi^2 / v)^2 * (0.125 * (12 / c^5 - 10 / c^3 + 0.5 / c))
    res <- res + prefactor * term2
  }
  res
}

#' Global continuation of the large-v asymptotic series
#'
#' Maps any (eta, v) into the fundamental domain via Pirjol's recurrences. The
#' recurrences are exact, so the accuracy is that of [phi_large_v_base] at the
#' reduced argument and its regime of validity carries over unchanged. The
#' continuation applies the recurrence \eqn{\lfloor |\eta| / v \rfloor} times,
#' and the function stops with an error when that exceeds \eqn{10^4} steps,
#' since the large-variance series has no meaning at so small a `v`.
#'
#' @param eta Mean of the Gaussian predictor (scalar), finite.
#' @param v Variance of the Gaussian predictor (scalar), finite and positive.
#'   Any other `eta` or `v` stops with an error.
#' @param order Number of correction terms (0, 1, or 2)
#' @return A numeric scalar, the large-variance asymptotic approximation to
#'   \eqn{\varphi(\eta, v) = 1 - I(\eta, v)} at (eta, v), continued from the
#'   fundamental domain to all real eta by Pirjol's recurrences.
#' @export
#' @examples
#' # Large-variance series with automatic domain continuation
#' phi_large_v_global(10, v = 20, order = 2)
#' phi_large_v_global(-5, v = 20, order = 2)   # reflection for eta < 0
phi_large_v_global <- function(eta, v, order = 1) {
  .assert_scalar_eta_v(eta, v, "phi_large_v_global")
  .assert_order(order, "phi_large_v_global")
  if (!is.finite(eta) || !is.finite(v) || v <= 0) {
    stop("phi_large_v_global needs a finite eta and a finite positive v.",
         call. = FALSE)
  }
  if (abs(eta) / v > .MAX_CONTINUATION) {
    stop("phi_large_v_global: the continuation takes |eta| / v steps and is ",
         "refused above ", .MAX_CONTINUATION, ". The large-variance series has ",
         "no meaning at so small a v.", call. = FALSE)
  }
  if (eta < 0) return(1 - phi_large_v_global(-eta, v, order))
  n <- floor(eta / v)
  r <- eta - n * v
  if (r == 0) {
    phi_val <- 0.5
  } else {
    phi_val <- phi_large_v_base(r, v, order)
  }
  if (n > 0) {
    for (k in 0:(n - 1)) {
      x <- r + k * v
      phi_val <- exp(-x - v / 2) * (1 - phi_val)
    }
  }
  phi_val
}

## Bracket terms of each series, so a caller can weigh one branch against the
## other. Both are Sum_k T_k times a branch prefactor, and the prefactor cancels
## in |T_{n+1}| / |Sum_{k<=n} T_k|, which makes that ratio comparable across
## branches. Even derivatives of sech and sec, at u = argument/2:
##   sech: S, S - 2S^3, S - 20S^3 + 24S^5, S - 182S^3 + 840S^5 - 720S^7
##   sec : C, 2C^3 - C, 24C^5 - 20C^3 + C, 720C^7 - 840C^5 + 182C^3 - C
.small_terms <- function(eta, v) {
  ## The common factor S = sech is left out. It cancels in the ratio, and it
  ## underflows to zero once |eta - v/2| passes about 1490, which made every
  ## term zero and the ratio undefined. S^2 is formed from exp(-|beta|/2),
  ## which cannot overflow.
  half <- abs(eta - v / 2) / 2
  S2 <- (2 * exp(-half) / (1 + exp(-2 * half)))^2
  g <- c(1, (1 - 2 * S2) / 4, (1 - 20 * S2 + 24 * S2^2) / 16,
         (1 - 182 * S2 + 840 * S2^2 - 720 * S2^3) / 64)
  k <- 0:3
  (v / 2)^k / factorial(k) * g
}
.large_terms <- function(eta, v) {
  C <- 1 / cos(pi * (1 - 2 * eta / v) / 2)
  kap <- c(C, (2 * C^3 - C) / 4, (24 * C^5 - 20 * C^3 + C) / 16,
           (720 * C^7 - 840 * C^5 + 182 * C^3 - C) / 64)
  j <- 0:3
  (-2 * pi^2 / v)^j / factorial(j) * kap
}
## First-omitted-term diagnostic, the standard truncation estimate for an
## asymptotic series. Small means the series is still helping at this order.
.trunc_ratio <- function(terms, order) {
  s <- sum(terms[seq_len(order + 1L)])
  if (!is.finite(s) || s == 0) return(Inf)
  abs(terms[order + 2L] / s)
}
## The large branch is continued from the reduced argument, so judge it there.
.large_ratio <- function(eta, v, order) {
  rr <- abs(eta) - floor(abs(eta) / v) * v
  if (rr == 0) 0 else .trunc_ratio(.large_terms(rr, v), order)
}
## Shared unreliable-truncation warning. `ratios` reports the diagnostics the
## caller was in a position to judge, and `branch` names the series that supplied
## the returned value.
.warn_truncation <- function(eta, v, ratios, branch) {
  warning(sprintf(
    paste0("phi_analytic: the selected asymptotic series is not reliable at (eta = %g, v = %g). ",
           "%s, and the %s-v branch was returned. Use logistic_normal_integral() for a value ",
           "with a certified bound."),
    eta, v, ratios, branch), call. = FALSE)
}

#' Adaptive dispatch between the asymptotic regimes
#'
#' Evaluates both the small-variance and the large-variance series and returns
#' whichever is better behaved at this \eqn{(\eta, v)}, judged by the size of the
#' first omitted term relative to the partial sum. A branch returning a value
#' outside the unit interval is rejected outright when the other does not, since
#' \eqn{\varphi(\eta, v)} is a probability. When both leave the unit interval
#' there is nothing to reject in favour of, so the smaller-ratio branch is
#' returned and the value it returned is warned on.
#'
#' At \eqn{v = 0} the integral is the logistic function, and the function
#' returns the exact value \eqn{\Lambda(-\eta)}, with the attribute `branch`
#' set to `"small"`, whatever `method` says. Where the continuation of the
#' large-variance series would take more than \eqn{10^4} steps (see
#' [phi_large_v_global]), the adaptive selection returns the small-variance
#' branch.
#'
#' @section Regime of validity:
#' Selection cannot manufacture accuracy that neither series has. The small-v
#' series expands in \eqn{v/2} and the large-v series in \eqn{2\pi^2/v}, so on
#' roughly \eqn{6 \le v \le 25} both are inaccurate and the better of the two may still
#' be wrong in the first or second decimal. Use [logistic_normal_integral] for
#' values. The certified mixture covers that band at \eqn{\Delta_K^\star}, and
#' these series reproduce the paper's analytical forms. Set `warn = FALSE` to
#' silence the warning.
#'
#' @section What the warning does and does not detect:
#' The warning compares the first omitted term of the selected truncation
#' against its own partial sum. That ratio estimates the remainder only while
#' the terms are still decreasing, and inside the band they are not. At
#' \eqn{v \approx 10} the small-variance series expands in \eqn{v/2 \approx 5},
#' so its four tabulated terms grow rather than decay and the ratio ceases to
#' estimate the truncation error, falling below the threshold by virtue of the
#' magnitude of its own denominator.
#' The warning is therefore one-sided. Its presence means the series are
#' visibly failing, and its absence is not evidence of accuracy.
#'
#' Measured on the adaptive selection against adaptive quadrature over
#' \eqn{\eta \in [0.1, 20]} in steps of 0.1 and \eqn{v \in [0.5, 50]} in steps
#' of 0.25 at orders 0, 1, and 2, a grid of 119400 arguments, the warning fires
#' on 62.9 per cent of the grid and the largest error returned without one is
#' 0.30, at \eqn{(\eta, v) = (2.3, 16.5)} and `order = 2`. The range test on the
#' returned value covers the 207 arguments where both branches leave
#' \eqn{[0, 1]}. At 3 of them it is the only signal, a diverged truncation
#' carrying a small ratio whenever its partial sum is large against its first
#' omitted term, and those 3 held the worst error the ratio test alone left
#' unwarned, 0.44 at \eqn{(\eta, v) = (3, 11)} and `order = 2`. No ratio
#' threshold removes what remains. Every ratio criterion tested that leaves no
#' such case unwarned raises a warning on at least 88 per cent of all arguments,
#' including at least 79 per cent of those where the returned value is accurate
#' to better than 0.005, and the error is not monotone in the expansion
#' parameter either. A branch forced through `method` is outside that
#' measurement. It runs the same two tests, and the unit-interval rejection is
#' unavailable, a named branch leaving the selection no alternative to prefer,
#' so the range test on the returned value is the only protection the selection
#' can add. For a value carrying a bound rather than a heuristic,
#' use [logistic_normal_integral].
#'
#' @param eta Mean of the Gaussian predictor (scalar), finite.
#' @param v Variance of the Gaussian predictor (scalar), finite and
#'   nonnegative. Any other `eta` or `v` stops with an error.
#' @param order Number of correction terms (0, 1, or 2)
#' @param method `"adaptive"` (default) selects per argument, `"small"` and
#'   `"large"` force a branch.
#' @param warn `TRUE` or `FALSE`, and anything else stops with an error. Warn
#'   when the first-omitted-term diagnostic of the
#'   selected branch is large at this \eqn{(\eta, v)}, on a branch forced through
#'   `method` as well as on the adaptively selected one, and on either path also
#'   when the value returned falls outside \eqn{[0, 1]}. The diagnostic is a
#'   heuristic rather than a bound, so silence does not certify the value. See
#'   the section below on what it does and does not detect. Default `TRUE`.
#' @return A numeric scalar, the asymptotic-series approximation to
#'   \eqn{\varphi(\eta, v) = 1 - I(\eta, v)}, carrying an attribute `branch`
#'   recording which series supplied it.
#' @export
#' @examples
#' # Selection by argument rather than by a fixed variance threshold
#' phi_analytic(0.5, v = 1, order = 2)
#' phi_analytic(10, v = 20, order = 2)
#' # On the band where neither series works, use the certified mixture instead
#' 1 - logistic_normal_integral(1, 6.5, K = 22)
phi_analytic <- function(eta, v, order = 1,
                         method = c("adaptive", "small", "large"), warn = TRUE) {
  .assert_scalar_eta_v(eta, v, "phi_analytic")
  .assert_order(order, "phi_analytic")
  method <- match.arg(method)
  if (!isTRUE(warn) && !isFALSE(warn)) {
    stop("warn must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(eta) || !is.numeric(v) || !is.finite(eta) || !is.finite(v) ||
      v < 0) {
    stop("phi_analytic needs a finite eta and a finite nonnegative v.",
         call. = FALSE)
  }
  ## At v = 0 the integral is the logistic function, and neither series is
  ## needed. The large-variance series has no meaning there.
  if (v == 0) {
    return(structure(stats::plogis(-eta), branch = "small"))
  }

  ## A forced branch runs the same warn logic as the adaptive path. The branch
  ## the caller names is the branch returned, so its own first-omitted-term
  ## ratio is the diagnostic to test, by the selected-branch rule given below.
  ## Returning before this check left the documented `warn` contract inoperative
  ## on both forced branches, which is the silent failure the adaptive path was
  ## corrected for. The ratio is not sufficient on its own here. A diverged
  ## truncation carries a small ratio whenever its partial sum is large against
  ## its first omitted term, so the ratio test is quietest exactly where the
  ## value is worst. At (eta, v) = (3.5, 12), order 2, the forced small branch
  ## returns -0.289 against a true 0.184 at a ratio of 0.056. The adaptive path
  ## catches that case by rejecting a branch outside [0, 1] in favour of the
  ## other one, and a forced branch has no other one, so the range test is
  ## applied to the returned value instead.
  if (method != "adaptive") {
    value  <- if (method == "small") phi_small_v(eta, v, order)
              else phi_large_v_global(eta, v, order)
    r_pick <- if (method == "small") .trunc_ratio(.small_terms(eta, v), order)
              else .large_ratio(eta, v, order)
    out_of_range <- !is.finite(value) || value < 0 || value > 1
    if (isTRUE(warn) && (r_pick > 0.25 || out_of_range)) {
      .warn_truncation(
        eta, v,
        if (out_of_range) {
          sprintf(paste0("The truncation has left the unit interval, returning %g at a ",
                         "first-omitted-term ratio of %.2g"), value, r_pick)
        } else {
          sprintf("The first-omitted-term ratio is %.2g", r_pick)
        },
        method)
    }
    return(structure(value, branch = method))
  }

  ## Where the continuation would be refused, the large branch is not a
  ## candidate, and its ratio is infinite.
  continued <- abs(eta) / v <= .MAX_CONTINUATION
  small <- phi_small_v(eta, v, order)
  large <- if (continued) phi_large_v_global(eta, v, order) else NaN
  r_small <- .trunc_ratio(.small_terms(eta, v), order)
  r_large <- if (continued) .large_ratio(eta, v, order) else Inf

  ok <- function(x) is.finite(x) && x >= 0 && x <= 1
  pick <- if (ok(small) && !ok(large)) "small"
          else if (ok(large) && !ok(small)) "large"
          else if (r_small <= r_large) "small" else "large"
  value <- if (pick == "small") small else large

  ## Judge the warning on the branch actually returned, not on min(r_small,
  ## r_large). The unit-interval rule above can override the ratio comparison,
  ## so the returned branch is not always the argmin, and the minimum would then
  ## read the rejected branch's ratio. That suppression is anti-correlated with
  ## reliability, since rejection fires when the small branch has diverged out
  ## of [0, 1], and a diverged truncation carries a small ratio whenever its
  ## partial sum is large against its first omitted term. At (eta, v) =
  ## (3.5, 12), order 2, the small branch returned -0.289 and was rejected while
  ## its ratio read 0.056, so the large branch was returned silently at ratio
  ## 4.66 with an error of 0.53 on a quantity confined to [0, 1]. Testing the
  ## selected ratio is strictly conservative, min(...) > 0.25 implying both
  ## ratios exceed 0.25 and therefore implying the selected one does.
  r_pick <- if (pick == "small") r_small else r_large

  ## The unit-interval rule can reject a branch only when the other one is in
  ## range, so it cannot fire when both have diverged. The returned value is
  ## then outside [0, 1] itself, and the ratio test is quietest exactly there,
  ## so the range test is applied to the returned value as well. By the
  ## selection rule above, a returned value outside [0, 1] implies that both
  ## branches were outside it. At (eta, v) = (3, 11), order 2, both leave the
  ## unit interval, the small branch is returned at -0.226 on a ratio of 0.063,
  ## and this test is the only one that fires.
  out_of_range <- !ok(value)

  if (isTRUE(warn) && (r_pick > 0.25 || out_of_range)) {
    .warn_truncation(
      eta, v,
      if (out_of_range) {
        sprintf(paste0("Both branches have left the unit interval, returning %g at ",
                       "first-omitted-term ratios of %.2g (small-v) and %.2g (large-v)"),
                value, r_small, r_large)
      } else {
        sprintf("The first-omitted-term ratios are %.2g (small-v) and %.2g (large-v)",
                r_small, r_large)
      },
      pick)
  }
  structure(value, branch = pick)
}
