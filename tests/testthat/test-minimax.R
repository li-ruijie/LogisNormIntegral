# Certified minimax mixture: structure, the uniform sup-norm bound, the
# v = 0 reduction, the default order 24, and the accepted orders 1 to 30.

positive_K <- 1:30   # every shipped order is a strict certificate (all weights > 0)
# Both half-lines, out to z = 60, beyond the last extremum of every order (about
# 46 at K = 30).
z_grid <- seq(-60, 60, by = 0.01)

test_that("every order is a well-formed positive certificate", {
    expect_identical(names(minimax_constants), paste0("K", positive_K))
    invisible(Map(
        function(K) {
            expect_identical(names(minimax_constants[[paste0("K", K)]]),
                             c("K", "weights", "scales"))
            w <- minimax_weights(K)
            s <- minimax_scales(K)
            expect_length(w, K)
            expect_length(s, K)
            expect_equal(sum(w), 1, tolerance = 1e-12)
            expect_true(all(w > 0))
            expect_true(all(s > 0))
            expect_equal(length(unique(s)), K)
        },
        positive_K
    ))
})

test_that("the stored bounds decrease strictly in K", {
    expect_identical(names(minimax_delta), paste0("K", positive_K))
    expect_true(all(diff(minimax_delta) < 0))
})

test_that("the stored bounds are the decimals of inst/certs/deltas.csv rounded up to doubles", {
    deltas_csv <- system.file("certs", "deltas.csv", package = "LogisNormIntegral")
    skip_if(deltas_csv == "", "inst/certs is not installed")
    audited <- read.csv(deltas_csv, colClasses = "character")
    expect_identical(as.integer(audited[["K"]]), positive_K)
    # as.numeric() does not round a long decimal correctly. Where long double is wider than
    # double it is one unit in the last place off at most. Where it is not, as on ARM64, each
    # of the 100 digits read adds a rounding, up to about 90 units in all. The comparison allows
    # 2^-44, about 500 units, which still fixes the first thirteen digits of every bound.
    ratio <- unname(minimax_delta) / as.numeric(audited[["Delta"]])
    expect_true(all(abs(ratio - 1) <= 2^-44))
})

test_that("mixture stays within its certified sup-norm bound on a grid", {
    # Grid maximum can only under-estimate the continuous sup, which the certified
    # bound covers, so |mixture - Lambda| must not exceed Delta_K beyond the
    # rounding of the two doubles compared. The pad (K + 3) u, with u = 2^-53, dates
    # from the double-precision sum of versions up to 0.2.11 and is kept as a loose
    # check. The sharp one, with the proved bound of the returned double and 2 u for
    # plogis(), is in test-rounding.R.
    invisible(Map(
        function(K) {
            err <- max(abs(phi_minimax_mixture(z_grid, K) - plogis(z_grid)))
            expect_lte(err, minimax_error(K) + (K + 3) * 2^-53)
        },
        positive_K
    ))
})

test_that("logistic_normal_integral at v = 0 reduces to the mixture CDF", {
    eta <- c(-2, -0.5, 0, 0.5, 2)
    invisible(Map(
        function(K) expect_equal(logistic_normal_integral(eta, 0, K),
                                 phi_minimax_mixture(eta, K)),
        c(1L, 8L, 11L, 22L, 24L, 30L)
    ))
})

test_that("the default order is 24", {
    defaults <- Map(
        function(f) formals(f)[["K"]],
        list(phi_minimax_mixture, logistic_normal_integral, minimax_error,
             minimax_relative_error, minimax_weights, minimax_scales)
    )
    invisible(Map(function(k) expect_identical(k, 24L), defaults))
    expect_identical(logistic_normal_integral(c(-1, 0.3), 2),
                     logistic_normal_integral(c(-1, 0.3), 2, K = 24L))
    expect_identical(minimax_error(), minimax_error(24L))
})

test_that("certified error constants match the proved values", {
    expect_equal(minimax_error(11), 1.2584376967160870e-11, tolerance = 1e-12)
    expect_equal(minimax_error(8), 2.1086e-9, tolerance = 1e-4)
})

test_that("orders below 1 and missing orders are rejected", {
    invisible(Map(
        function(K) {
            expect_error(phi_minimax_mixture(0, K = K), "K must be")
            expect_error(logistic_normal_integral(0, 1, K = K), "K must be")
            expect_error(minimax_error(K), "K must be")
            expect_error(minimax_relative_error(1, K = K), "K must be")
            expect_error(minimax_weights(K), "K must be")
            expect_error(minimax_scales(K), "K must be")
        },
        list(0L, -1L, NA_integer_)
    ))
})

test_that("an order that is not a single finite whole number is rejected", {
    # as.integer() used to truncate K = 2.5 to 2 and accept "2" as 2, silently.
    invisible(Map(
        function(K) {
            msg <- "K must be a single whole number of at least 1"
            expect_error(phi_minimax_mixture(0, K = K), msg)
            expect_error(logistic_normal_integral(0, 1, K = K), msg)
            expect_error(minimax_error(K), msg)
            expect_error(minimax_relative_error(1, K = K), msg)
            expect_error(minimax_weights(K), msg)
            expect_error(minimax_scales(K), msg)
        },
        list(2.5, 30.5, NA, NA_real_, NaN, NULL, c(2, 3), "2", Inf, -Inf, TRUE)
    ))
})

test_that("a whole-number order of either type is accepted", {
    invisible(Map(
        function(K) {
            expect_identical(minimax_weights(K), minimax_weights(2L))
            expect_identical(minimax_scales(K), minimax_scales(2L))
            expect_identical(minimax_error(K), minimax_error(2L))
            expect_identical(phi_minimax_mixture(0.7, K = K), phi_minimax_mixture(0.7, K = 2L))
            expect_identical(logistic_normal_integral(0.7, 2, K = K),
                             logistic_normal_integral(0.7, 2, K = 2L))
            expect_identical(minimax_relative_error(1, K = K),
                             minimax_relative_error(1, K = 2L))
        },
        list(2, 2.0, 2L)
    ))
})

test_that("phi_small_v order-2 correction strictly improves on order-1", {
    # Reference matching phi_small_v's convention: phi_small_v(eta, 0, 0) =
    # 1 / (1 + e^eta) = plogis(-eta), so the integrand is plogis(-x) on N(eta, v).
    I_true <- function(eta, v) {
        integrate(function(x) plogis(-x) * dnorm(x, eta, sqrt(v)),
                  -Inf, Inf, rel.tol = 1e-13, abs.tol = 1e-15)[["value"]]
    }
    eta <- 0.7
    invisible(Map(
        function(v) {
            truth <- I_true(eta, v)
            e0 <- abs(phi_small_v(eta, v, 0) - truth)
            e1 <- abs(phi_small_v(eta, v, 1) - truth)
            e2 <- abs(phi_small_v(eta, v, 2) - truth)
            # Each asymptotic order strictly improves in the small-v regime.
            # The pre-fix finite-difference order-2 term failed this (e2 > e1).
            expect_lt(e1, e0)
            expect_lt(e2, e1)
        },
        c(0.125, 0.25, 0.5)
    ))
    # Closed-form 4th derivative gives ~v^3 accuracy, while the old h^4 stencil
    # gave ~8e-3 here (noise), so this bound is the regression guard.
    expect_lt(abs(phi_small_v(eta, 0.125, 2) - I_true(eta, 0.125)), 1e-5)
})

test_that("the certified accessors work on a loaded-but-unattached namespace", {
    ## Regression: minimax_constants and minimax_delta live in the LazyData
    ## environment, which library() attaches to the search path but which is not
    ## on a package function's namespace lookup chain. Bare references therefore
    ## resolved only when the caller happened to attach the package, so every
    ## exported function touching the certified constants failed under `::`,
    ## including from the package's own reproduction scripts.
    skip_on_cran()
    script <- tempfile(fileext = ".R")
    writeLines(c(
        'v <- c(LogisNormIntegral::minimax_error(11L),',
        '       LogisNormIntegral::minimax_weights(11L)[1],',
        '       LogisNormIntegral::minimax_scales(11L)[1],',
        '       LogisNormIntegral::logistic_normal_integral(0, 1),',
        '       LogisNormIntegral::phi_minimax_mixture(0))',
        'stopifnot(all(is.finite(v)))',
        'cat("UNATTACHED_OK\n")'
    ), script)
    out <- suppressWarnings(system2(
        file.path(R.home("bin"), "Rscript"),
        c("--vanilla", shQuote(script)), stdout = TRUE, stderr = TRUE))
    expect_true(any(grepl("UNATTACHED_OK", out)),
                info = paste(out, collapse = "\n"))
})
