# What the evaluation functions accept, and what they return at the edges of their domain.

test_that("arguments that are not numbers are refused", {
    expect_error(logistic_normal_integral("1", 1), "must be numeric")
    expect_error(logistic_normal_integral(1, "1"), "must be numeric")
    expect_error(logistic_normal_integral(as.Date("2020-01-01"), 1), "must be numeric")
    expect_error(logistic_normal_integral(factor(c("10", "20")), 1), "must be numeric")
    expect_error(logistic_normal_integral(list(1, 2), 1), "must be numeric")
    expect_error(logistic_normal_integral(1 + 0i, 1), "must be numeric")
    expect_error(logistic_normal_integral("1", 1, relative = TRUE), "must be numeric")
    expect_error(phi_minimax_mixture("1"), "must be numeric")
    expect_error(minimax_relative_error("1"), "must be numeric")
})

test_that("missing values pass through, logical NA included", {
    expect_identical(logistic_normal_integral(NA, 1), NA_real_)
    expect_identical(is.na(logistic_normal_integral(c(0, NA_real_), 1)), c(FALSE, TRUE))
    expect_identical(logistic_normal_integral(0, NA_real_), NA_real_)
})

test_that("the result keeps the names and dimensions of the longer argument and nothing else", {
    eta <- c(a = -1, b = 0, c = 1)
    expect_named(logistic_normal_integral(eta, 1), c("a", "b", "c"))
    expect_named(logistic_normal_integral(eta, 1, relative = TRUE), c("a", "b", "c"))
    grid <- matrix(c(-1, 0, 1, 2), 2L, dimnames = list(c("r1", "r2"), c("c1", "c2")))
    out <- logistic_normal_integral(grid, 1)
    expect_identical(dim(out), c(2L, 2L))
    expect_identical(dimnames(out), dimnames(grid))
    classed <- structure(c(-1, 1), class = "units_of_something", note = "kept nowhere")
    plain <- logistic_normal_integral(classed, 1)
    expect_null(attributes(plain))
    expect_identical(plain, logistic_normal_integral(c(-1, 1), 1))
    expect_identical(names(logistic_normal_integral(0, c(x = 1, y = 2))), c("x", "y"))
})

test_that("lengths that do not divide give one warning", {
    expect_warning(out <- logistic_normal_integral(c(-1, 0, 1), c(1, 2)), "not a multiple")
    expect_length(out, 3L)
    warned <- 0L
    withCallingHandlers(
        logistic_normal_integral(c(-1, 0, 1), c(1, 2), relative = TRUE),
        warning = function(w) {
            warned <<- warned + 1L
            invokeRestart("muffleWarning")
        })
    expect_identical(warned, 1L)
})

test_that("a negative variance gives NaN with a single warning", {
    count_warnings <- function(expr) {
        warned <- character(0)
        value <- withCallingHandlers(expr, warning = function(w) {
            warned <<- c(warned, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
        list(value = value, warned = warned)
    }
    invisible(Map(function(method) {
        small <- count_warnings(logistic_normal_integral(1, -0.01, method = method))
        expect_identical(small[["value"]], NaN)
        expect_length(small[["warned"]], 1L)
        expect_match(small[["warned"]], "negative")
        mixed <- count_warnings(logistic_normal_integral(c(0, 1, 2), c(1, -1, 4), method = method))
        expect_identical(is.nan(mixed[["value"]]), c(FALSE, TRUE, FALSE))
        expect_identical(mixed[["value"]][c(1L, 3L)],
                         logistic_normal_integral(c(0, 2), c(1, 4), method = method))
        expect_length(mixed[["warned"]], 1L)
    }, c("double-double", "direct")))
    tilted <- count_warnings(logistic_normal_integral(-5, -1, relative = TRUE))
    expect_identical(tilted[["value"]], NaN)
    expect_length(tilted[["warned"]], 1L)
    bound <- count_warnings(minimax_relative_error(c(1, -1)))
    expect_identical(is.nan(bound[["value"]]), c(FALSE, TRUE))
    expect_length(bound[["warned"]], 1L)
})

test_that("huge finite arguments give the limit and not NaN", {
    invisible(Map(function(method) {
        expect_identical(logistic_normal_integral(-1e308, 1e308, method = method), 0)
        expect_identical(logistic_normal_integral(1e308, 1e308, method = method), 1)
        expect_equal(logistic_normal_integral(0, 1e308, method = method), 0.5, tolerance = 1e-15)
        expect_identical(logistic_normal_integral(1e300, 1e308, method = method), 1)
        expect_equal(logistic_normal_integral(1e10, 1e308, method = method), 0.5, tolerance = 1e-15)
    }, c("double-double", "direct")))
    expect_identical(logistic_normal_integral(-Inf, 1), 0)
    expect_identical(logistic_normal_integral(Inf, 1), 1)
    expect_equal(logistic_normal_integral(1, Inf), 0.5, tolerance = 1e-15)
    expect_identical(logistic_normal_integral(Inf, Inf), NaN)
})

test_that("results are doubles of the right length when an argument is empty", {
    expect_identical(logistic_normal_integral(numeric(0), 1), numeric(0))
    expect_identical(logistic_normal_integral(numeric(0), 1, relative = TRUE), numeric(0))
    expect_identical(logistic_normal_integral(1, numeric(0), relative = TRUE), numeric(0))
    expect_identical(minimax_relative_error(numeric(0)), numeric(0))
})

test_that("the relative bound is infinite where there is none and missing where v is", {
    expect_identical(minimax_relative_error(Inf), Inf)
    expect_identical(minimax_relative_error(c(1, NA))[2L], NA_real_)
    expect_type(minimax_relative_error(NA_real_), "double")
    expect_named(minimax_relative_error(c(a = 1, b = 9)), c("a", "b"))
})

test_that("messages about the order show the value that was refused", {
    expect_error(minimax_error(1 + 1e-15), "1.0000000000000011")
    expect_error(phi_small_v(0, 1, order = 1e10), "order")
})
