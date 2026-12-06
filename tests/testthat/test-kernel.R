# The two kernels of the pair evaluation. The compiled kernel performs the operations of the R
# kernel in the same order, and the package uses it when its arithmetic check passes at load.

ARITHMETIC_BOUND <- 1.74e-18

reference <- read.csv(test_path("fixtures", "mixture_reference.csv"), colClasses = "character")
reference_number <- function(column) as.numeric(reference[[column]])

constants_of <- function(K) LogisNormIntegral:::.dd_constants[[paste0("K", K)]]
pairs_by <- function(kernel) {
    function(eta, v, K) {
        LogisNormIntegral:::.mixture_pairs(eta, v, constants_of(K), LogisNormIntegral:::.phi_table,
                                           kernel)
    }
}
compiled <- pairs_by(LogisNormIntegral:::.kernel_compiled)
interpreted <- pairs_by(LogisNormIntegral:::.kernel_interpreted)

test_that("the compiled kernel passes its check and is in use", {
    skip_on_cran()
    expect_true(LogisNormIntegral:::.dd_state[["compiled"]])
})

test_that("each kernel is within the proved arithmetic bound of the reference values", {
    K <- as.integer(reference[["K"]])
    eta <- reference_number("eta")
    v <- reference_number("v")
    hi <- reference_number("value_hi")
    lo <- reference_number("value_lo")
    invisible(Map(function(evaluate, name) {
        invisible(Map(function(k) {
            rows <- K == k
            error <- abs((evaluate(eta[rows], v[rows], k) - hi[rows]) - lo[rows])
            allowed <- pmin(2^-53 * abs(hi[rows]), 2^-54) + ARITHMETIC_BOUND
            expect_true(all(error <= allowed), info = paste(name, "K =", k))
        }, unique(K)))
    }, list(compiled, interpreted), c("compiled", "interpreted")))
})

test_that("the reduction of huge arguments is by exact powers of two", {
    steps <- LogisNormIntegral:::.DD_STEPS
    quarters <- LogisNormIntegral:::.DD_QUARTERS
    halves <- LogisNormIntegral:::.DD_HALVES
    expect_identical(steps[1L], 2^500)
    expect_identical(steps[-1L] / steps[-length(steps)], rep(4, length(steps) - 1L))
    expect_true(is.finite(steps[length(steps)]) && steps[length(steps)] * 4 == Inf)
    expect_identical(halves * halves, quarters)
    expect_identical(quarters[1L], 0.25)
    expect_identical(quarters[-1L] / quarters[-length(quarters)], rep(0.25, length(quarters) - 1L))
    # Every reduced variance lies in (2^498, 2^500], and the reduction is undone exactly.
    set.seed(6489L)
    v <- c(2^500 * (1 + 2^-52), 2^501, .Machine[["double.xmax"]], 2^runif(2000L, 500, 1023.99))
    k <- findInterval(v, steps, left.open = TRUE)
    reduced <- v * quarters[k]
    expect_true(all(k >= 1L & reduced > 2^498 & reduced <= 2^500))
    expect_identical(reduced / quarters[k], v)
    expect_identical(findInterval(c(0, 1, 2^500), steps, left.open = TRUE), c(0L, 0L, 0L))
})

test_that("the two kernels return the same doubles", {
    skip_on_cran()
    skip_if_not(LogisNormIntegral:::.dd_state[["compiled"]])
    set.seed(6489L)
    n <- 4000L
    invisible(Map(function(K) {
        s <- minimax_scales(K)
        v_edge <- rexp(n, 0.3)
        scale <- sample(s, n, replace = TRUE)
        # Arguments placed where the table row of one term changes, moved by a few last places.
        target <- -(sample(0:577, n, replace = TRUE) + 0.5) / 64
        eta_edge <- target * sqrt(1 + scale^2 * v_edge) / scale * sample(c(-1, 1), n, TRUE) *
            (1 + sample(-3:3, n, replace = TRUE) * 2^-52)
        # Finite arguments beyond 2^500, with eta / sqrt(v) between -9 and 9.
        v_large <- 2^runif(200L, 500, 1023.9)
        eta_large <- runif(200L, -9, 9) * sqrt(v_large)
        eta <- c(rnorm(n, sd = 6), runif(n, -40, 40), eta_edge, eta_large,
                 0, 2^-600, -2^400, 2^500, -2^900, 2^-300)
        v <- c(rexp(n, 0.4), 10^runif(n, -6, 4), v_edge, v_large,
               0, 2^-600, 2^400, 2^500, 2^300, 2^1000)
        expect_identical(compiled(eta, v, K), interpreted(eta, v, K), info = paste("K =", K))
    }, c(1L, 11L, 20L, 24L, 30L)))
})

test_that("the check at load rejects a kernel that does not meet the bound", {
    plain <- function(eta, v, positive, constants, table) {
        value <- LogisNormIntegral:::.mixture_plain(eta, v, constants)
        ifelse(positive, 1 - value, value)
    }
    expect_false(LogisNormIntegral:::.kernel_passes(plain))
    expect_true(LogisNormIntegral:::.kernel_passes(LogisNormIntegral:::.kernel_interpreted))
})

test_that("the compiled kernel handles an empty vector and a long one", {
    skip_if_not(LogisNormIntegral:::.dd_state[["compiled"]])
    expect_identical(compiled(numeric(0), numeric(0), 24L), numeric(0))
    eta <- seq(-12, 12, length.out = 70001L)
    v <- rep(c(0, 0.3, 2.56), length.out = 70001L)
    value <- compiled(eta, v, 24L)
    expect_length(value, 70001L)
    expect_identical(value[c(1L, 35001L, 70001L)],
                     interpreted(eta[c(1L, 35001L, 70001L)], v[c(1L, 35001L, 70001L)], 24L))
})

test_that("the compiled kernel is in use only where the run-time test finds no fused arithmetic", {
    ## A compiler that fuses despite the directives is a property of the platform. The package must
    ## then have fallen back to the R kernel, and that is what is tested.
    strict <- isTRUE(.Call(LogisNormIntegral:::C_dd_strict))
    expect_true(strict || !isTRUE(LogisNormIntegral:::.dd_state[["compiled"]]))
})

test_that("the exported functions return the same doubles under the R kernel", {
    state <- LogisNormIntegral:::.dd_state
    in_use <- state[["compiled"]]
    on.exit(assign("compiled", in_use, envir = state))
    set.seed(6489)
    eta <- c(runif(400, -12, 12), 0, -9.0078125 / 2.3, 1e-300, 2^500)
    v <- c(rexp(400, 0.3), 0, 1, 2^-501, 2^500)
    by_default <- list(logistic_normal_integral(eta, v), phi_minimax_mixture(eta, K = 30),
                       logistic_normal_integral(eta, v, K = 11, relative = TRUE))
    assign("compiled", FALSE, envir = state)
    expect_identical(list(logistic_normal_integral(eta, v), phi_minimax_mixture(eta, K = 30),
                          logistic_normal_integral(eta, v, K = 11, relative = TRUE)),
                     by_default)
})

test_that("the R kernel is accepted only where the square root of R is rounded once", {
    ## The exact root of 1 + 3 * 2^-52 lies just below the midpoint of 1 + 2^-52 and 1 + 2^-51. A
    ## routine that rounds to an extended format first returns 1 + 2^-51, as sqrt() of R 4.5.3 on
    ## Windows does. That is a property of the platform. Where the compiled kernel is not in use,
    ## the R kernel must then have been refused, and that is what is tested. The R kernel passes
    ## the arithmetic check itself by the test above.
    state <- LogisNormIntegral:::.dd_state
    if (!isTRUE(state[["compiled"]])) {
        expect_identical(isTRUE(state[["interpreted_passes"]]),
                         LogisNormIntegral:::.sqrt_rounds_once())
    }
    expect_identical(isTRUE(state[["interpreted_passes"]]), TRUE)
})
