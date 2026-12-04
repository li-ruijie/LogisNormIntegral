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
        eta <- c(rnorm(n, sd = 6), runif(n, -40, 40), eta_edge, 0, 2^-600, -2^400, 2^500)
        v <- c(rexp(n, 0.4), 10^runif(n, -6, 4), v_edge, 0, 2^-600, 2^400, 2^500)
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
