# The double-precision result of the mixture evaluation, against reference values of the mixture
# of the exact decimal constants. tests/testthat/fixtures/mixture_reference.csv holds each
# reference as a double-double pair (value_hi + value_lo), printed as hexadecimal constants by
# data-raw/mixture_dd.R from 512-bit MPFR values.

ARITHMETIC_BOUND <- 1.74e-18

reference <- read.csv(test_path("fixtures", "mixture_reference.csv"), colClasses = "character")
reference_number <- function(column) as.numeric(reference[[column]])

test_that("the error-free transformations are exact on this platform", {
    a <- 1 + 2^-30
    product <- LogisNormIntegral:::.two_prod(a, a)
    expect_identical(product[["hi"]], 1 + 2^-29)
    expect_identical(product[["lo"]], 2^-60)
    total <- LogisNormIntegral:::.two_sum(1, 2^-60)
    expect_identical(total[["hi"]], 1)
    expect_identical(total[["lo"]], 2^-60)
})

test_that("the result is the reference rounded to a double, up to the proved arithmetic bound", {
    K <- as.integer(reference[["K"]])
    eta <- reference_number("eta")
    v <- reference_number("v")
    hi <- reference_number("value_hi")
    lo <- reference_number("value_lo")
    results <- Map(function(k) {
        rows <- K == k
        value <- logistic_normal_integral(eta[rows], v[rows], K = k)
        error <- abs((value - hi[rows]) - lo[rows])
        allowed <- pmin(2^-53 * abs(hi[rows]), 2^-54) + ARITHMETIC_BOUND
        expect_true(all(error <= allowed), info = paste("K =", k))
        max(error)
    }, unique(K))
    expect_lte(max(unlist(results)), 2^-54 + ARITHMETIC_BOUND)
})

test_that("the bound holds at finite arguments beyond 2^500", {
    # The references of mixture_reference_large.csv, at arguments that the evaluation first
    # reduces by a power of two.
    large <- read.csv(test_path("fixtures", "mixture_reference_large.csv"),
                      colClasses = "character")
    K <- as.integer(large[["K"]])
    number <- function(column) as.numeric(large[[column]])
    eta <- number("eta")
    v <- number("v")
    hi <- number("value_hi")
    lo <- number("value_lo")
    expect_true(all(is.finite(eta) & is.finite(v)) && any(v > 2^1000) && any(abs(eta) > 2^1000))
    invisible(Map(function(k) {
        rows <- K == k
        value <- logistic_normal_integral(eta[rows], v[rows], K = k)
        error <- abs((value - hi[rows]) - lo[rows])
        allowed <- pmin(2^-53 * abs(hi[rows]), 2^-54) + ARITHMETIC_BOUND
        expect_true(all(error <= allowed), info = paste("K =", k))
    }, unique(K)))
})

test_that("the total bound holds against the logistic function at v = 0", {
    z <- c(seq(-40, 40, by = 0.37), 0)
    exact_minus <- function(value) {
        # value - plogis(z) with the tail taken from the smaller of the two sides
        ifelse(z > 0, (1 - value) - plogis(-z), value - plogis(z))
    }
    invisible(Map(function(K) {
        error <- abs(exact_minus(phi_minimax_mixture(z, K)))
        expect_lte(max(error), minimax_error(K, rounding = TRUE) + 2 * 2^-53)
    }, c(20L, 22L, 24L, 30L)))
})

test_that("minimax_error reports the bound on the returned double on request", {
    invisible(Map(function(K) {
        expect_identical(minimax_error(K, rounding = FALSE), minimax_error(K))
        expect_identical(minimax_error(K, rounding = TRUE),
                         2^-54 + ARITHMETIC_BOUND + minimax_error(K))
    }, c(1L, 11L, 20L, 24L, 30L)))
    expect_lt(minimax_error(20L, rounding = TRUE), 1e-16)
    expect_gt(minimax_error(19L, rounding = TRUE), 1e-16)
    expect_error(minimax_error(24L, rounding = NA), "rounding must be TRUE or FALSE")
    expect_error(minimax_error(24L, rounding = "yes"), "rounding must be TRUE or FALSE")
})

test_that("an order above 30 is set to 30 with a warning", {
    invisible(Map(function(K) {
        expect_warning(value <- logistic_normal_integral(0.7, 2, K = K), "K = 30 is used")
        expect_identical(value, logistic_normal_integral(0.7, 2, K = 30L))
        expect_warning(mixture <- phi_minimax_mixture(0.7, K = K), "K = 30 is used")
        expect_identical(mixture, phi_minimax_mixture(0.7, K = 30L))
        expect_warning(bound <- minimax_error(K), "K = 30 is used")
        expect_identical(bound, minimax_error(30L))
        expect_warning(weights <- minimax_weights(K), "K = 30 is used")
        expect_identical(weights, minimax_weights(30L))
        expect_warning(scales <- minimax_scales(K), "K = 30 is used")
        expect_identical(scales, minimax_scales(30L))
        expect_warning(relative <- minimax_relative_error(1, K = K), "K = 30 is used")
        expect_identical(relative, minimax_relative_error(1, K = 30L))
    }, list(31L, 31, 50, 1e6)))
})

test_that("the mixture at v = 0 and the integral agree bit for bit", {
    z <- c(-30, -3.3, -0.2, 0, 1e-8, 0.9, 7, 25)
    invisible(Map(function(K) {
        expect_identical(phi_minimax_mixture(z, K), logistic_normal_integral(z, 0, K))
    }, c(1L, 11L, 24L, 30L)))
})

test_that("reflection holds to one rounding", {
    eta <- c(0.1, 0.7, 2.3, 5.9, 11)
    v <- c(0, 0.3, 1, 4, 20)
    total <- logistic_normal_integral(eta, v) + logistic_normal_integral(-eta, v)
    expect_lte(max(abs(total - 1)), 2^-53)
    expect_identical(logistic_normal_integral(0, c(0, 1, 50)), c(0.5, 0.5, 0.5))
})

test_that("arguments recycle, keep their attributes, and propagate missing values", {
    expect_identical(logistic_normal_integral(numeric(0), 1), numeric(0))
    expect_identical(logistic_normal_integral(1, numeric(0)), numeric(0))
    expect_identical(logistic_normal_integral(c(-1, 2), 1),
                     c(logistic_normal_integral(-1, 1), logistic_normal_integral(2, 1)))
    expect_identical(logistic_normal_integral(1, c(0.5, 3)),
                     c(logistic_normal_integral(1, 0.5), logistic_normal_integral(1, 3)))
    expect_identical(logistic_normal_integral(c(a = -1, b = 2), 1),
                     c(a = logistic_normal_integral(-1, 1), b = logistic_normal_integral(2, 1)))
    grid <- matrix(c(-2, -1, 1, 2), 2L)
    expect_identical(dim(logistic_normal_integral(grid, 1)), c(2L, 2L))
    expect_identical(logistic_normal_integral(c(NA, 1, NaN), 1)[c(1L, 3L)], c(NA_real_, NaN))
    expect_identical(logistic_normal_integral(1L, 2L), logistic_normal_integral(1, 2))
})

test_that("non-finite arguments take the reflected sum and give the limits", {
    expect_identical(logistic_normal_integral(c(-Inf, Inf), 1), c(0, 1))
    expect_equal(logistic_normal_integral(3, Inf), 0.5, tolerance = 1e-15)
    expect_equal(logistic_normal_integral(2^501, 2^1002), 0.841344746068543, tolerance = 1e-13)
    expect_true(is.nan(suppressWarnings(logistic_normal_integral(1, -1))))
    expect_identical(phi_minimax_mixture(c(-Inf, Inf)), c(0, 1))
})

test_that("the internal constants agree with the plain-text copies", {
    constants <- read.csv(system.file("certs", "dd_constants.csv", package = "LogisNormIntegral"),
                          colClasses = "character")
    columns <- c("weight_hi", "weight_lo", "scale_hi", "scale_lo", "square_hi", "square_lo")
    invisible(Map(function(K) {
        rows <- constants[as.integer(constants[["K"]]) == K, ]
        stored <- LogisNormIntegral:::.dd_constants[[paste0("K", K)]]
        Map(function(column) {
            expect_identical(as.numeric(rows[[column]]), stored[[column]])
        }, columns)
        expect_identical(stored[["weight_hi"]], minimax_weights(K))
        expect_identical(stored[["scale_hi"]], minimax_scales(K))
    }, 1:30))
    table <- read.csv(system.file("certs", "phi_table.csv", package = "LogisNormIntegral"),
                      colClasses = "character")
    stored <- LogisNormIntegral:::.phi_table
    expect_identical(as.integer(table[["k"]]), 0:576)
    invisible(Map(function(column) {
        expect_identical(as.numeric(table[[column]]), stored[[column]])
    }, c("cdf_hi", "cdf_lo", "density")))
})

test_that("the documented bounds on the returned double are ceilings of the computed values", {
    documented <- c(`19` = 1.15e-16, `20` = 7.08e-17, `22` = 5.81e-17, `24` = 5.73e-17,
                    `30` = 5.73e-17)
    last_digit <- c(1e-18, 1e-19, 1e-19, 1e-19, 1e-19)
    invisible(Map(function(K, ceiling_value, unit) {
        bound <- minimax_error(as.integer(K), rounding = TRUE)
        expect_lte(bound, ceiling_value)
        expect_gt(bound, ceiling_value - unit)
    }, names(documented), documented, last_digit))
    expect_identical(minimax_error(rounding = TRUE), minimax_error(24L, rounding = TRUE))
})

test_that("the mixture is within the bound on the double of plogis() on a grid, 2 u allowed for plogis()", {
    # The comparison of inst/certs/README.md. minimax_error(K, rounding = TRUE) bounds the distance
    # from the returned double to Lambda(z), and plogis() has a rounding error of its own, for which
    # 2 u is allowed.
    z <- seq(-60, 60, by = 0.01)
    invisible(Map(function(K) {
        error <- max(abs(plogis(z) - phi_minimax_mixture(z, K)))
        expect_lte(error, minimax_error(K, rounding = TRUE) + 2 * 2^-53)
    }, 1:30))
})
