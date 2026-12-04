# method = "direct": the mixture as a reflected double-precision sum of w * pnorm(), with no proved
# bound on its rounding.

direct_reference <- function(eta, v, K) {
    w <- minimax_weights(K)
    s <- minimax_scales(K)
    lower <- Reduce(function(acc, i) acc + w[i] * pnorm(s[i] * -abs(eta) / sqrt(1 + s[i]^2 * v)),
                    seq_along(w), numeric(length(eta)))
    ifelse(eta > 0, 1 - lower, lower)
}

test_that("the direct method is the reflected sum of w * pnorm()", {
    eta <- c(seq(-15, 15, by = 0.37), 0)
    v <- rep(c(0, 0.3, 2.56, 40), length.out = length(eta))
    invisible(Map(function(K) {
        expect_identical(logistic_normal_integral(eta, v, K = K, method = "direct"),
                         direct_reference(eta, v, K))
        expect_identical(phi_minimax_mixture(eta, K = K, method = "direct"),
                         direct_reference(eta, 0, K))
    }, c(1L, 11L, 24L, 30L)))
})

test_that("the direct method is within a few last places of the default", {
    eta <- seq(-12, 12, length.out = 2001L)
    v <- rep(c(0, 0.25, 1, 4, 36), length.out = 2001L)
    invisible(Map(function(K) {
        gap <- abs(logistic_normal_integral(eta, v, K = K, method = "direct") -
                       logistic_normal_integral(eta, v, K = K))
        expect_lte(max(gap), 1e-15)
        expect_gt(max(gap), 0)
    }, c(20L, 24L, 30L)))
})

test_that("the default is the double-double method and other names are refused", {
    expect_identical(logistic_normal_integral(0.7, 1.3, method = "double-double"),
                     logistic_normal_integral(0.7, 1.3))
    expect_identical(phi_minimax_mixture(0.7, method = "double-double"), phi_minimax_mixture(0.7))
    expect_error(logistic_normal_integral(0.7, 1.3, method = "fast"), "should be one of")
    expect_error(phi_minimax_mixture(0.7, method = "fast"), "should be one of")
})

test_that("the direct method keeps shape, recycling, missing values, and the limits", {
    eta <- matrix(c(-1, 0, 1, NA, 2, 3), nrow = 2L, dimnames = list(c("a", "b"), NULL))
    value <- logistic_normal_integral(eta, 2, method = "direct")
    expect_identical(dim(value), dim(eta))
    expect_identical(dimnames(value), dimnames(eta))
    expect_true(is.na(value[2L, 2L]))
    expect_identical(logistic_normal_integral(c(-Inf, Inf), 1, method = "direct"), c(0, 1))
    expect_identical(logistic_normal_integral(numeric(0), 1, method = "direct"), numeric(0))
})

test_that("the tilted evaluation passes the method on", {
    eta <- c(-30, -5, 0.5)
    tilt <- eta < -1 / 2
    expected <- ifelse(tilt, exp(eta + 1 / 2), 1) *
        logistic_normal_integral(ifelse(tilt, -eta - 1, eta), 1, K = 11L, method = "direct")
    expect_identical(logistic_normal_integral(eta, 1, K = 11L, relative = TRUE, method = "direct"),
                     expected)
})
