## Prepare the double-double constants and the table of the normal distribution function that the
## mixture evaluation reads, the plain-text copies of both, and the reference values of the tests.
##
## Run: Rscript data-raw/mixture_dd.R          (from the package root, needs the Rmpfr package)
## Output: R/sysdata.rda   (.dd_constants, .phi_table, and the reference values .dd_selftest)
##         inst/certs/dd_constants.csv
##         inst/certs/phi_table.csv
##         tests/testthat/fixtures/mixture_reference.csv
##         tests/testthat/fixtures/mixture_reference_large.csv
##
## A double-double pair (hi, lo) represents the real number hi + lo, where hi is the value rounded
## to the nearest double and lo is the remainder rounded to the nearest double. Every pair here is
## computed from a 512-bit MPFR value. The text files print each double as a C99 hexadecimal
## constant, which is exact and which as.numeric() reads back bit for bit.
##
## dd_constants.csv   one row per order K and index i, with the pairs of the weight w_i, the scale
##                    s_i, and the square s_i^2 of the 100-digit constants of minimax_kNN.csv.
## phi_table.csv      one row per k = 0, ..., 576, with x = -k / 64, the pair of Phi(x), and the
##                    density phi(x) rounded to the nearest double.
## mixture_reference.csv   the pair of the mixture sum_i w_i Phi(s_i eta / sqrt(1 + s_i^2 v)) of
##                    the exact decimal constants, at chosen orders and arguments.
## mixture_reference_large.csv   the same pair at finite arguments with |eta| or v above 2^500,
##                    which the evaluation first reduces by a power of two. These rows are
##                    for the tests alone and are not part of .dd_selftest.

suppressPackageStartupMessages(library(Rmpfr))

PREC_BITS <- 512L
STEP <- 64L
X_MAX <- 9L
ORDERS <- 1:30
REFERENCE_ORDERS <- c(1L, 2L, 5L, 8L, 11L, 16L, 19L, 20L, 22L, 24L, 27L, 30L)
REFERENCE_VARIANCES <- c(0, 0.01, 0.25, 1, 4, 36)
MASTER_SEED <- 6489L

certs_dir <- file.path("inst", "certs")
stopifnot(dir.exists(certs_dir), dir.exists("R"))

as_pair <- function(exact) {
    hi <- asNumeric(exact)
    list(hi = hi, lo = asNumeric(exact - mpfr(hi, PREC_BITS)))
}

hex <- function(x) sprintf("%a", x)

read_decimals <- function(K) {
    rows <- read.csv(file.path(certs_dir, sprintf("minimax_k%02d.csv", K)),
                     colClasses = "character")
    rows <- rows[order(as.integer(rows[["i"]])), ]
    stopifnot(nrow(rows) == K)
    list(weight = mpfr(rows[["weight"]], PREC_BITS), scale = mpfr(rows[["scale"]], PREC_BITS))
}

order_constants <- function(K) {
    exact <- read_decimals(K)
    weight <- as_pair(exact[["weight"]])
    scale <- as_pair(exact[["scale"]])
    square <- as_pair(exact[["scale"]]^2)
    list(weight_hi = weight[["hi"]], weight_lo = weight[["lo"]],
         scale_hi = scale[["hi"]], scale_lo = scale[["lo"]],
         square_hi = square[["hi"]], square_lo = square[["lo"]])
}

phi_table <- function() {
    x <- -(0:(X_MAX * STEP)) / STEP
    x_hp <- mpfr(x, PREC_BITS)
    cdf <- as_pair(erfc(-x_hp / sqrt(mpfr(2, PREC_BITS))) / 2)
    density <- asNumeric(exp(-x_hp^2 / 2) / sqrt(2 * Const("pi", PREC_BITS)))
    list(cdf_hi = cdf[["hi"]], cdf_lo = cdf[["lo"]], density = density)
}

mixture_exact <- function(K, eta, v) {
    exact <- read_decimals(K)
    eta_hp <- mpfr(eta, PREC_BITS)
    v_hp <- mpfr(v, PREC_BITS)
    root2 <- sqrt(mpfr(2, PREC_BITS))
    term <- function(i) {
        s <- exact[["scale"]][i]
        exact[["weight"]][i] * erfc(-(s * eta_hp / sqrt(1 + s^2 * v_hp)) / root2) / 2
    }
    Reduce(function(acc, i) acc + term(i), seq_len(K), mpfr(0, PREC_BITS) * eta_hp)
}

reference_arguments <- function() {
    set.seed(MASTER_SEED)
    random <- Map(function(v) {
        data.frame(eta = runif(6L, -1, 1) * 12 * sqrt(1 + v / 3), v = v)
    }, REFERENCE_VARIANCES) |> Reduce(f = rbind)
    special <- data.frame(
        eta = c(0, 0, 2^-600, -2^-600, 40, -40, 700, -700, 2^400, -2^400, 1, -1, 1, -3 * 2^200,
                9.0078125 / 0.5876321328247113, -576.5 / 64, 1 / 128, -1 / 128, 3 * 2^-8),
        v = c(0, 1, 0, 1, 0, 0, 0, 1, 1, 0, 2^-600, 2^-400, 2^400, 2^450, 0, 0, 0, 0, 0))
    rbind(random, special)
}

# Finite arguments beyond 2^500. The random rows place eta / sqrt(v) between -9 and 9, and the
# special rows cover the first doubles above 2^500, even and odd exponents, the largest double,
# and arguments whose mixture is 0, 1 / 2, or 1 to every digit of a double.
large_arguments <- function() {
    set.seed(MASTER_SEED + 1L)
    v <- 2^runif(24L, 500, 1023.9)
    random <- data.frame(eta = runif(24L, -9, 9) * sqrt(v), v = v)
    top <- .Machine[["double.xmax"]]
    special <- data.frame(
        eta = c(-2^250, -2.5 * 2^250, 8.99 * 2^250, -2^251, 3 * 2^300, -3.7 * 2^511, 2^501, -2^501,
                2^1000, -2^1000, 2^700, -top, top, 2^-300, 0, -2^600, 1),
        v = c(2^500 * (1 + 2^-52), 2^501, 2^502, 2^503, 2^600, top, 1, 0,
              2^400, 2^500, top, top, top, 2^1000, top, 2^1001, 2^600))
    rbind(random, special)
}

reference_rows <- function(K, arguments) {
    value <- as_pair(mixture_exact(K, arguments[["eta"]], arguments[["v"]]))
    data.frame(K = K, eta = hex(arguments[["eta"]]), v = hex(arguments[["v"]]),
               value_hi = hex(value[["hi"]]), value_lo = hex(value[["lo"]]))
}

constants_rows <- function(K, constants) {
    data.frame(K = K, i = seq_len(K), Map(hex, constants))
}

main <- function() {
    constants <- Map(order_constants, ORDERS) |> `names<-`(paste0("K", ORDERS))
    table <- phi_table()
    arguments <- reference_arguments()
    reference <- Map(function(K) reference_rows(K, arguments), REFERENCE_ORDERS) |>
        Reduce(f = rbind)
    .dd_constants <- constants
    .phi_table <- table
    # The reference values as doubles, which the package checks its compiled kernel against.
    .dd_selftest <- c(list(K = reference[["K"]]),
                      Map(as.numeric, reference[c("eta", "v", "value_hi", "value_lo")]))
    save(.dd_constants, .phi_table, .dd_selftest, file = file.path("R", "sysdata.rda"),
         version = 2, compress = "xz")

    Map(constants_rows, ORDERS, constants) |>
        Reduce(f = rbind) |>
        write.csv(file.path(certs_dir, "dd_constants.csv"), row.names = FALSE, quote = FALSE)
    data.frame(k = 0:(X_MAX * STEP), Map(hex, table)) |>
        write.csv(file.path(certs_dir, "phi_table.csv"), row.names = FALSE, quote = FALSE)

    fixtures <- file.path("tests", "testthat", "fixtures")
    dir.create(fixtures, recursive = TRUE, showWarnings = FALSE)
    write.csv(reference, file.path(fixtures, "mixture_reference.csv"), row.names = FALSE,
              quote = FALSE)
    large <- large_arguments()
    Map(function(K) reference_rows(K, large), REFERENCE_ORDERS) |>
        Reduce(f = rbind) |>
        write.csv(file.path(fixtures, "mixture_reference_large.csv"), row.names = FALSE,
                  quote = FALSE)
    cat("orders:", length(constants), " table rows:", length(table[["density"]]),
        " reference rows:", nrow(arguments) * length(REFERENCE_ORDERS), "\n")
}

main()
