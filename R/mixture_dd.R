# Evaluation of the mixture sum_i w_i Phi(s_i eta / sqrt(1 + s_i^2 v)) with every intermediate
# quantity carried as a double-double pair (hi, lo), the unevaluated sum of two doubles, and one
# rounding to a double at the end. A sum of the products w_i * pnorm(a_i) in double precision is
# off by several units in the last place of the result, whatever the order. This evaluation is
# within 1.74e-18 of the mixture of the exact decimal constants before the final rounding.
#
#   1. Reflection. The sum is formed at -|eta|, where every term is at most 1 / 2, and for
#      eta > 0 the result is 1 minus that sum.
#   2. Argument. a_i is formed as a pair from the stored pairs of s_i and s_i^2, by error-free
#      products and one correction step each for the square root and the quotient.
#   3. Distribution function. With x the multiple of 1 / 64 nearest to a_i and d = a_i - x,
#          Phi(x + d) = Phi(x) + phi(x) * sum_{n >= 0} (-1)^n He_n(x) d^(n + 1) / (n + 1)!,
#      where Phi(x) is tabulated as a pair, phi(x) as a double, and He_n is the Hermite
#      polynomial. The series is cut after n = 8. An argument below the table, where Phi is
#      under 1.2e-19, takes pnorm(), confined to [0, 1.2e-19].
#   4. Sum. The products with the weight pairs are accumulated as a pair.
#
# Before these stages the arguments are reduced to the range of the kernels. A variance above
# 2^500 is multiplied by the power of four that brings it into (2^498, 2^500], and eta by the
# square root of that power. The product with the variance is exact, and so is the product with
# eta unless it falls below 2^-1022, where the last replacement sets it to zero. The argument of
# every term changes by less than a relative 2^-492, since the one under the square root is
# then negligible beside s_i^2 v. A reduced |eta| above 2^500 is replaced by 2^500, where every
# term is below 2^-1000 already, and a nonzero |eta| or v below 2^-500 by zero. The three
# replacements move the mixture by less than 2^-492 in all.
#
# Two kernels perform these stages. The R kernel of this file computes the terms of all the
# arguments of a block in one pass over vectors, which hold one element for each pair of an
# argument and an index i. The compiled kernel of src/mixture_dd.c performs the same operations
# on each element in the same order, several times faster. The package uses the compiled kernel
# when the compiler declares strict double arithmetic and the kernel reproduces the stored
# reference values `.dd_selftest` within the proved bound at load, and the R kernel otherwise.
#
# The bound and its proof assume IEEE 754 double precision with rounding to nearest, with no
# wider intermediate precision and no fused multiplication and addition. The constants
# `.dd_constants` and `.phi_table` and the reference values are built by data-raw/mixture_dd.R,
# and the first two are copied as text in inst/certs.

.DD_SPLITTER <- 134217729          # 2^27 + 1, Veltkamp's constant for a 53-bit significand
.DD_STEP <- 64                     # the table holds Phi at the multiples of 1 / 64 in [-9, 0]
.DD_LAST <- 576                    # 9 * 64, the last index of the table
.DD_TAIL_CAP <- 1.2e-19            # above Phi(-9) = 1.1286e-19
.DD_SERIES <- 8L                   # the series is cut after the term in d^9
.DD_SIGNS <- c(-1, 1, -1, 1, -1, 1, -1, 1)
.DD_LARGE <- 2^500                 # the kernels receive |eta| and v up to here
.DD_SMALL <- 2^-500                # a nonzero |eta| or v below this is taken as zero
.DD_BLOCK <- 16384L                # the largest number of elements processed in one pass
.DD_ROUNDING <- 2^-54 + 1.74e-18   # the final rounding and the arithmetic before it
# The reduction of a variance above 2^500. .DD_STEPS holds 2^500 * 4^(k - 1) for k = 1, ..., 262,
# the last being 2^1022, and a variance in (.DD_STEPS[k], .DD_STEPS[k + 1]], or above 2^1022
# when k = 262, is multiplied by .DD_QUARTERS[k] = 4^-k, eta by .DD_HALVES[k] = 2^-k. The tables
# are built by repeated products with a power of two, which are exact, and so they do not depend
# on the library routine for powers.
.DD_STEPS <- .DD_LARGE * cumprod(c(1, rep(4, 261L)))
.DD_QUARTERS <- cumprod(rep(0.25, 262L))
.DD_HALVES <- cumprod(rep(0.5, 262L))

# The sum a + b and its exact rounding error.
.two_sum <- function(a, b) {
    s <- a + b
    bb <- s - a
    list(hi = s, lo = (a - (s - bb)) + (b - bb))
}

.split_double <- function(a) {
    t <- .DD_SPLITTER * a
    hi <- t - (t - a)
    list(hi = hi, lo = a - hi)
}

# The product a * b and its exact rounding error.
.two_prod <- function(a, b) {
    p <- a * b
    sa <- .split_double(a)
    sb <- .split_double(b)
    err <- ((sa[["hi"]] * sb[["hi"]] - p) + sa[["hi"]] * sb[["lo"]] + sa[["lo"]] * sb[["hi"]]) +
        sa[["lo"]] * sb[["lo"]]
    list(hi = p, lo = err)
}

# A stored pair times a double.
.pair_times_double <- function(c_hi, c_lo, x) {
    p <- .two_prod(c_hi, x)
    list(hi = p[["hi"]], lo = p[["lo"]] + c_lo * x)
}

# The series sum_{n = 0}^{8} (-1)^n He_n(x) d^(n + 1) / (n + 1)!. The terms from n = 1 on are
# added from the smallest, and the leading term d is added last.
.phi_increment <- function(x, d) {
    step <- function(state, n) {
        he <- x * state[["he"]] - (n - 1) * state[["he_prev"]]
        power <- state[["power"]] * d / (n + 1)
        list(he_prev = state[["he"]], he = he, power = power,
             terms = c(state[["terms"]], list(.DD_SIGNS[n] * he * power)))
    }
    start <- list(he_prev = 0, he = 1, power = d, terms = list())
    terms <- Reduce(step, seq_len(.DD_SERIES), start)[["terms"]]
    d + Reduce(`+`, rev(terms))
}

# The terms w_i * Phi(a_i) as pairs, for eta <= 0. Every argument is a vector over the elements
# (argument, index), so one call serves all the terms of all the arguments of a block.
.mixture_terms <- function(eta, v, constants, table) {
    radicand_part <- .pair_times_double(constants[["square_hi"]], constants[["square_lo"]], v)
    radicand <- .two_sum(1, radicand_part[["hi"]])
    radicand_lo <- radicand[["lo"]] + radicand_part[["lo"]]
    root_hi <- sqrt(radicand[["hi"]])
    root_sq <- .two_prod(root_hi, root_hi)
    root_lo <- (((radicand[["hi"]] - root_sq[["hi"]]) - root_sq[["lo"]]) + radicand_lo) /
        (2 * root_hi)

    numerator <- .pair_times_double(constants[["scale_hi"]], constants[["scale_lo"]], eta)
    arg_hi <- numerator[["hi"]] / root_hi
    back <- .two_prod(arg_hi, root_hi)
    arg_lo <- ((((numerator[["hi"]] - back[["hi"]]) - back[["lo"]]) + numerator[["lo"]]) -
                   arg_hi * root_lo) / root_hi

    # Elements whose argument lies in the range of the table take the tabulated value and the
    # series. The others, below -9, take pnorm() confined to [0, 1.2e-19], whatever it returns.
    index <- round(-arg_hi * .DD_STEP)
    inside <- index <= .DD_LAST
    row <- index[inside] + 1
    x <- -index[inside] / .DD_STEP
    d <- (arg_hi[inside] - x) + arg_lo[inside]
    increment <- table[["density"]][row] * .phi_increment(x, d)
    cdf <- .two_sum(table[["cdf_hi"]][row], increment)
    cdf_lo <- cdf[["lo"]] + table[["cdf_lo"]][row]
    tail <- pmin(pmax(stats::pnorm(arg_hi[!inside]), 0, na.rm = TRUE), .DD_TAIL_CAP, na.rm = TRUE)
    cdf_hi <- replace(replace(numeric(length(arg_hi)), inside, cdf[["hi"]]), !inside, tail)

    w_hi <- constants[["weight_hi"]]
    w_lo <- constants[["weight_lo"]]
    product <- .two_prod(w_hi, cdf_hi)
    lo <- product[["lo"]][inside] + w_hi[inside] * cdf_lo + w_lo[inside] * cdf[["hi"]]
    list(hi = product[["hi"]], lo = replace(numeric(length(arg_hi)), inside, lo))
}

# The mixture in pair arithmetic for one block of arguments, with 0 <= -eta <= 2^500 and
# 0 <= v <= 2^500, each of them zero or at least 2^-500. The terms are laid out as a matrix
# with one row for each argument and one column for each index.
.mixture_block <- function(eta, v, positive, constants, table) {
    n <- length(eta)
    order <- length(constants[["weight_hi"]])
    spread <- Map(function(values) rep(values, each = n), constants)
    terms <- .mixture_terms(rep(eta, times = order), rep(v, times = order), spread, table)
    hi <- matrix(terms[["hi"]], nrow = n)
    lo <- matrix(terms[["lo"]], nrow = n)
    accumulate <- function(acc, i) {
        s <- .two_sum(acc[["hi"]], hi[, i])
        list(hi = s[["hi"]], lo = acc[["lo"]] + s[["lo"]] + lo[, i])
    }
    total <- Reduce(accumulate, seq_len(order), list(hi = numeric(n), lo = numeric(n)))
    upper <- .two_sum(1, -total[["hi"]])
    ifelse(positive, upper[["hi"]] + (upper[["lo"]] - total[["lo"]]),
           total[["hi"]] + total[["lo"]])
}

# The R kernel. The arguments are processed in blocks, so that no intermediate vector exceeds
# .DD_BLOCK elements. The base pipe is not used in this file, which keeps the package at
# R 3.5.0.
.kernel_interpreted <- function(eta, v, positive, constants, table) {
    per_block <- max(1L, .DD_BLOCK %/% length(constants[["weight_hi"]]))
    blocks <- split(seq_along(eta), (seq_along(eta) - 1L) %/% per_block)
    values <- Map(
        function(rows) .mixture_block(eta[rows], v[rows], positive[rows], constants, table),
        blocks)
    unlist(values, use.names = FALSE)
}

# The compiled kernel, with the same arguments and the same operations.
.kernel_compiled <- function(eta, v, positive, constants, table) {
    .Call(C_mixture_dd, eta, v, positive,
          constants[["weight_hi"]], constants[["weight_lo"]],
          constants[["scale_hi"]], constants[["scale_lo"]],
          constants[["square_hi"]], constants[["square_lo"]],
          table[["cdf_hi"]], table[["cdf_lo"]], table[["density"]])
}

# The mixture in pair arithmetic, for finite eta and finite v >= 0. The arguments are first
# reduced to the range of the kernels, as the head of this file describes. A kernel receives
# -|eta|, v, and the indicator of eta > 0.
.mixture_pairs <- function(eta, v, constants, table, kernel) {
    k <- findInterval(v, .DD_STEPS, left.open = TRUE)
    reduced <- k > 0L
    v <- replace(v, reduced, v[reduced] * .DD_QUARTERS[k[reduced]])
    eta <- replace(eta, reduced, eta[reduced] * .DD_HALVES[k[reduced]])
    eta <- pmax(pmin(eta, .DD_LARGE), -.DD_LARGE)
    eta <- replace(eta, abs(eta) < .DD_SMALL, 0)
    v <- replace(v, v < .DD_SMALL, 0)
    kernel(-abs(eta), v, eta > 0, constants, table)
}

# Whether a kernel returns every stored reference value within the proved bound, which is the
# final rounding plus 1.74e-18. The check catches a kernel whose arithmetic is broken outright. It
# cannot see a fused multiplication and addition, which moves a result by one unit in the last
# place at about one argument in fifty thousand and stays inside the bound at the reference
# values. C_dd_strict() tests for fusing directly, and for a square root that is rounded twice.
.kernel_passes <- function(kernel) {
    check <- .dd_selftest
    within <- function(K) {
        rows <- check[["K"]] == K
        hi <- check[["value_hi"]][rows]
        value <- .mixture_pairs(check[["eta"]][rows], check[["v"]][rows],
                                .dd_constants[[paste0("K", K)]], .phi_table, kernel)
        error <- abs((value - hi) - check[["value_lo"]][rows])
        all(error <= pmin(2^-53 * abs(hi), 2^-54) + (.DD_ROUNDING - 2^-54))
    }
    all(unlist(Map(within, unique(check[["K"]]))))
}

# Whether sqrt() rounds once. The exact root of 1 + 3 * 2^-52 lies just below the midpoint of
# 1 + 2^-52 and 1 + 2^-51, and a routine that rounds to an extended format first returns the
# larger of the two.
.sqrt_rounds_once <- function() sqrt(1 + 3 * 2^-52) == 1 + 2^-52

# The kernel in use, chosen when the package is loaded.
.dd_state <- new.env(parent = emptyenv())

#' @useDynLib LogisNormIntegral, .registration = TRUE
NULL

.onLoad <- function(libname, pkgname) {
    compiled <- isTRUE(.Call(C_dd_strict)) && isTRUE(.kernel_passes(.kernel_compiled))
    assign("compiled", compiled, envir = .dd_state)
    # The R kernel is checked only when it is the one in use.
    assign("interpreted_passes",
           compiled || (.sqrt_rounds_once() && isTRUE(.kernel_passes(.kernel_interpreted))),
           envir = .dd_state)
}

.onAttach <- function(libname, pkgname) {
    if (isTRUE(.dd_state[["compiled"]])) {
        return(invisible(NULL))
    }
    if (isTRUE(.dd_state[["interpreted_passes"]])) {
        packageStartupMessage(
            "LogisNormIntegral: the compiled kernel did not pass its arithmetic check on this ",
            "platform, so the slower R kernel is used. It passed the same check, and the error ",
            "bound is unchanged.")
    } else {
        packageStartupMessage(
            "LogisNormIntegral: neither the compiled kernel nor the R kernel passed its ",
            "arithmetic check on this platform. The proved rounding bound does not hold here.")
    }
}

# The reflected sum of w_i * pnorm(a_i) in double precision, for nonnegative v. It is formed at
# -|eta| and subtracted from one for eta > 0, like the pair evaluation, so an infinite eta gives
# exactly 0 or 1. Above 2^500 the variance swamps the one under the root, and the argument is
# formed as eta / sqrt(v), since both s * eta and s^2 * v can overflow there.
.mixture_plain <- function(eta, v, constants) {
    w <- constants[["weight_hi"]]
    s <- constants[["scale_hi"]]
    lower_eta <- -abs(eta)
    huge <- !is.na(v) & v > .DD_LARGE
    swamped <- lower_eta / sqrt(v)
    lower <- Reduce(
        function(acc, i) {
            argument <- ifelse(huge, swamped, s[i] * lower_eta / sqrt(1 + s[i]^2 * v))
            acc + w[i] * stats::pnorm(argument)
        },
        seq_along(w), numeric(length(eta)))
    ifelse(!is.na(eta) & eta > 0, 1 - lower, lower)
}

# The two arguments of an evaluation, checked and recycled to a common length. Numbers and
# logical values are accepted, the latter so that a bare NA passes. The result carries the names
# and the dimensions of the longer argument and no other attribute, so a class of the input (a
# date, a factor) never reaches a result that is not of that class.
.mixture_arguments <- function(eta, v) {
    numeric_like <- function(x) is.numeric(x) || is.logical(x)
    if (!numeric_like(eta) || !numeric_like(v)) {
        stop("eta and v must be numeric.", call. = FALSE)
    }
    n <- if (length(eta) == 0L || length(v) == 0L) 0L else max(length(eta), length(v))
    if (n > 0L && (n %% length(eta) != 0L || n %% length(v) != 0L)) {
        warning("the length of the longer of eta and v is not a multiple of the length of the ",
                "shorter", call. = FALSE)
    }
    longer <- attributes(if (length(eta) == n) eta else v)
    list(eta = rep_len(as.numeric(eta), n), v = rep_len(as.numeric(v), n),
         shape = longer[intersect(names(longer), c("names", "dim", "dimnames"))])
}

# The mixture of order K at arguments that .mixture_arguments() has prepared. A negative v is not
# a variance, so the result is NaN there, with one warning for the call. With method "direct"
# every argument takes the reflected sum, which has no proved rounding bound.
.mixture_recycled <- function(eta, v, K, method) {
    n <- length(eta)
    if (n == 0L) {
        return(numeric(0))
    }
    negative <- !is.na(v) & v < 0
    if (any(negative)) {
        warning("v is a variance and cannot be negative. NaN is returned at the ", sum(negative),
                if (sum(negative) == 1L) " argument" else " arguments", " with v < 0.",
                call. = FALSE)
        v <- replace(v, negative, 0)
    }
    constants <- .dd_constants[[paste0("K", K)]]
    if (method == "direct") {
        return(replace(.mixture_plain(eta, v, constants), negative, NaN))
    }
    regular <- is.finite(eta) & is.finite(v)
    kernel <- if (isTRUE(.dd_state[["compiled"]])) .kernel_compiled else .kernel_interpreted
    value <- replace(numeric(n), regular,
                     .mixture_pairs(eta[regular], v[regular], constants, .phi_table, kernel))
    if (!all(regular)) {
        value <- replace(value, !regular, .mixture_plain(eta[!regular], v[!regular], constants))
    }
    replace(value, negative, NaN)
}

# The mixture of order K at (eta, v), recycled to a common length.
.mixture_value <- function(eta, v, K, method = "double-double") {
    arguments <- .mixture_arguments(eta, v)
    value <- .mixture_recycled(arguments[["eta"]], arguments[["v"]], K, method)
    `attributes<-`(value, arguments[["shape"]])
}
