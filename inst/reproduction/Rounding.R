#!/usr/bin/env Rscript
## Rounding.R
## ---------------------------------------------------------------------------
## The rounding of the computed value. Three double-precision evaluations of
## the mixture of order K are compared with reference values at 256 bits, at
## the orders K = 20, 22, 24, and 30.
##
##   plain      the products w_i * pnorm(t_i) summed in double precision in
##              index order at eta, without reflection, formed here from
##              minimax_weights() and minimax_scales()
##   reflected  logistic_normal_integral(eta, v, K, method = "direct"), the
##              same sum formed at -|eta| and reflected for eta > 0
##   pair       logistic_normal_integral(eta, v, K), the default evaluation in
##              double-double arithmetic
##
## The reference is the 30-term mixture of the decimal constants of
## certs/minimax_k30.csv, evaluated with Rmpfr at 256 bits, which is within
## 1.45e-23 of the integral I(eta, v). For each order the script prints the
## bound 2^-54 + 2^-59 + Delta_K that the package proves for the pair
## evaluation, the largest distance from the integral observed for each
## evaluation, and the share of arguments at which each evaluation is more
## than 1e-16 from the integral. It also prints the largest excess of the
## distance of the pair evaluation from the mixture of its own order, at 256
## bits, over the rounding of that mixture to a double, which is proved to be
## at most 2^-59. The figures for the two sums are observations
## on the arguments drawn and bound nothing, since no bound is documented for
## the error of pnorm(). The script ends with the argument at which a search
## directed at the reflected sum found its largest error.
##
## Three designs of arguments are used in equal parts within each chunk of
## 2,000 arguments.
##   grid      v in {0, 0.01, 0.25, 1, 4, 36} and eta uniform on
##             +-12 sqrt(1 + v / 3)
##   random    log10(v) uniform on [-4, 3] and eta as above
##   boundary  eta chosen so that the argument t_i of one term lies within a
##             few units in the last place of a point at which its table row
##             changes, halfway between two of the abscissae 0, -1/64, ..., -9,
##             or of the end of the table
## The seed of each chunk is drawn from the seed of its order, and the seeds of
## the orders from the master seed 6489, so a run of n arguments per order
## draws the first n arguments of every longer run.
##
## Usage:
##   Rscript Rounding.R          10,000 arguments per order, a few minutes
##   Rscript Rounding.R N        N arguments per order
##   Rscript Rounding.R full     the table of the paper, 250,000 arguments at
##                               K = 20, 22, and 30 and 1,000,000 at K = 24,
##                               which takes about two hours on one core. The
##                               captured output beside this script is this run.
##   Rscript Rounding.R large    the pair evaluation at 10,000 finite arguments
##                               per order with |eta| or v above 2^500
##   Rscript Rounding.R large N  the same at N arguments per order. The captured
##                               output Rounding.large.output.txt is the run
##                               with N = 100000.
## Requires Rmpfr. Runs on one core and writes to stdout alone.
##
## Beyond 2^500 the package first reduces the arguments by an exact power of
## two, and the proved bound covers every finite argument. The designs of the
## mode "large" are, in equal parts within each chunk,
##   ratio     v = 2^u with u uniform on [500, 1023.99] and eta / sqrt(v)
##             uniform on [-9.5, 9.5]
##   boundary  the same v, and eta / sqrt(v) within a few units in the last
##             place of a point at which the table row changes
##   edge      v among the first doubles above 2^500 with eta / 2^250 uniform on
##             [-9.5, 9.5], a huge |eta| with an ordinary v, and a tiny |eta|
##             with a huge v
## The plain and the reflected sums are not formed in this mode. The plain sum
## overflows there, and the reflected sum is no longer what the package returns.
##
## R style: 4-space indentation, Map/Reduce/Filter instead of for-loops,
## `[[` instead of `$`, base pipe `|>`, functional replacement forms.

if (!requireNamespace("Rmpfr", quietly = TRUE)) {
    stop("Rounding.R needs the package Rmpfr for its 256-bit reference values. Install it first.")
}
if (!requireNamespace("LogisNormIntegral", quietly = TRUE)) {
    ## Allow running directly from a clone (without installing the package).
    if (!requireNamespace("devtools", quietly = TRUE)) {
        stop("Install LogisNormIntegral first or run from a clone with devtools.")
    }
    pkg_root <- normalizePath(file.path(getwd(), "..", ".."), mustWork = FALSE)
    if (!dir.exists(pkg_root) || !file.exists(file.path(pkg_root, "DESCRIPTION"))) {
        pkg_root <- normalizePath(getwd(), mustWork = TRUE)
    }
    devtools::load_all(pkg_root)
}

PREC_BITS      <- 256L
CHUNK          <- 2000L
MASTER_SEED    <- 6489L
ORDERS         <- c(20L, 22L, 24L, 30L)
FULL_SIZES     <- c(250000L, 250000L, 1000000L, 250000L)
DEFAULT_SIZE   <- 10000L
GRID_VARIANCES <- c(0, 0.01, 0.25, 1, 4, 36)
DELTA_30       <- 1.45e-23

## The number of arguments for each order, from the command line.
order_sizes <- function(args) {
    if (length(args) == 0L) {
        return(rep(DEFAULT_SIZE, length(ORDERS)))
    }
    if (identical(args[[1L]], "full")) {
        return(FULL_SIZES)
    }
    n <- suppressWarnings(as.integer(args[[1L]]))
    if (is.na(n) || n < CHUNK) {
        stop(sprintf("usage: Rscript Rounding.R [N | full], with N an integer of at least %d", CHUNK))
    }
    rep(n, length(ORDERS))
}

## Chunk sizes that add up to n.
chunk_sizes <- function(n) {
    c(rep(CHUNK, n %/% CHUNK), n %% CHUNK) |> Filter(f = function(m) m > 0L)
}

## Arguments of the three designs, for the scales of the order compared.
draw_arguments <- function(n, scales) {
    third <- n %/% 3L
    spread <- function(v) runif(length(v), -1, 1) * 12 * sqrt(1 + v / 3)
    v_grid <- sample(GRID_VARIANCES, third, replace = TRUE)
    v_random <- 10^runif(third, -4, 3)
    rest <- n - 2L * third
    v_edge <- sample(c(0, 10^runif(rest, -4, 2)), rest, replace = TRUE)
    s <- sample(scales, rest, replace = TRUE)
    target <- -(sample(0:576, rest, replace = TRUE) + 0.5) / 64
    nudge <- 1 + sample(-4:4, rest, replace = TRUE) * 2^-52
    eta_edge <- target * sqrt(1 + s^2 * v_edge) / s * nudge * sample(c(-1, 1), rest, replace = TRUE)
    data.frame(eta = c(spread(v_grid), spread(v_random), eta_edge),
               v = c(v_grid, v_random, v_edge))
}

## Finite arguments beyond 2^500, for the mode "large".
draw_large <- function(n) {
    third <- n %/% 3L
    rest <- n - 2L * third
    v_ratio <- 2^runif(third, 500, 1023.99)
    v_boundary <- 2^runif(third, 500, 1023.99)
    target <- -(sample(0:576, third, replace = TRUE) + 0.5) / 64
    nudge <- 1 + sample(-4:4, third, replace = TRUE) * 2^-52
    eta_boundary <- target * sqrt(v_boundary) * nudge * sample(c(-1, 1), third, replace = TRUE)
    kind <- sample(3L, rest, replace = TRUE)
    v_edge <- ifelse(kind == 1L, 2^500 * (1 + sample(1:64, rest, replace = TRUE) * 2^-52),
              ifelse(kind == 2L, 10^runif(rest, -4, 3), 2^runif(rest, 900, 1023.99)))
    eta_edge <- ifelse(kind == 1L, runif(rest, -9.5, 9.5) * 2^250,
                ifelse(kind == 2L, 2^runif(rest, 500, 1023.99), 2^runif(rest, -1000, -100))) *
        sample(c(-1, 1), rest, replace = TRUE)
    data.frame(eta = c(runif(third, -9.5, 9.5) * sqrt(v_ratio), eta_boundary, eta_edge),
               v = c(v_ratio, v_boundary, v_edge))
}

## The K-term mixture of the decimal constants at PREC_BITS bits.
read_reference <- function(K = 30L) {
    path <- system.file("certs", sprintf("minimax_k%02d.csv", K), package = "LogisNormIntegral")
    rows <- read.csv(path, colClasses = "character")
    rows <- rows[order(as.integer(rows[["i"]])), ]
    list(w = Rmpfr::mpfr(rows[["weight"]], PREC_BITS), s = Rmpfr::mpfr(rows[["scale"]], PREC_BITS))
}
mixture_exact <- function(reference, eta, v) {
    w <- reference[["w"]]
    s <- reference[["s"]]
    eta_hp <- Rmpfr::mpfr(eta, PREC_BITS)
    v_hp <- Rmpfr::mpfr(v, PREC_BITS)
    root2 <- sqrt(Rmpfr::mpfr(2, PREC_BITS))
    term <- function(i) w[i] * Rmpfr::erfc(-(s[i] * eta_hp / sqrt(1 + s[i]^2 * v_hp)) / root2) / 2
    Reduce(function(acc, i) acc + term(i), seq_along(w), Rmpfr::mpfr(0, PREC_BITS) * eta_hp)
}

## The plain sum, in index order at eta.
sum_plain <- function(K, eta, v) {
    w <- LogisNormIntegral::minimax_weights(K)
    s <- LogisNormIntegral::minimax_scales(K)
    Reduce(function(acc, i) acc + w[i] * stats::pnorm(s[i] * eta / sqrt(1 + s[i]^2 * v)),
           seq_along(w), numeric(length(eta)))
}

## Distances from the reference of the three evaluations at the given arguments, and the excess
## of the distance of the pair evaluation from the mixture of its own order over the final
## rounding min(2^-53 m, 2^-54) of that mixture m to a double, which the package proves to be at
## most 2^-59.
distances <- function(reference, K, eta, v) {
    truth <- mixture_exact(reference, eta, v)
    own <- if (K == 30L) truth else mixture_exact(read_reference(K), eta, v)
    gap <- function(x, to) abs(Rmpfr::mpfr(x, PREC_BITS) - to)
    distance <- function(x, to) Rmpfr::asNumeric(gap(x, to))
    pair <- LogisNormIntegral::logistic_normal_integral(eta, v, K)
    rounding <- pmin(abs(own) / 2^53, Rmpfr::mpfr(2^-54, PREC_BITS))
    list(plain = distance(sum_plain(K, eta, v), truth),
         reflected = distance(LogisNormIntegral::logistic_normal_integral(eta, v, K,
                                                                          method = "direct"), truth),
         pair = distance(pair, truth),
         excess = Rmpfr::asNumeric(gap(pair, own) - rounding))
}

## The summary of one chunk, with its own seed.
measure_chunk <- function(seed, n, K, reference) {
    set.seed(seed)
    arguments <- draw_arguments(n, LogisNormIntegral::minimax_scales(K))
    d <- distances(reference, K, arguments[["eta"]], arguments[["v"]])
    c(n = n,
      plain_max = max(d[["plain"]]), plain_over = sum(d[["plain"]] > 1e-16),
      reflected_max = max(d[["reflected"]]), reflected_over = sum(d[["reflected"]] > 1e-16),
      pair_max = max(d[["pair"]]), pair_over = sum(d[["pair"]] > 1e-16),
      excess_max = max(d[["excess"]]))
}

## The summary of one order over its chunks.
measure_order <- function(K, n, seed, reference) {
    set.seed(seed)
    sizes <- chunk_sizes(n)
    seeds <- sample.int(.Machine[["integer.max"]], length(sizes), replace = TRUE)
    chunks <- Map(function(s, m) measure_chunk(s, m, K, reference), seeds, sizes) |>
        Reduce(f = rbind) |>
        matrix(ncol = 8L, dimnames = list(NULL, c("n", "plain_max", "plain_over", "reflected_max",
                                                  "reflected_over", "pair_max", "pair_over",
                                                  "excess_max")))
    delta <- LogisNormIntegral::minimax_error(K)
    data.frame(K = K, delta = delta, bound = 2^-54 + 2^-59 + delta, n = sum(chunks[, "n"]),
               plain_max = max(chunks[, "plain_max"]),
               plain_share = sum(chunks[, "plain_over"]) / sum(chunks[, "n"]),
               reflected_max = max(chunks[, "reflected_max"]),
               reflected_share = sum(chunks[, "reflected_over"]) / sum(chunks[, "n"]),
               pair_max = max(chunks[, "pair_max"]),
               pair_share = sum(chunks[, "pair_over"]) / sum(chunks[, "n"]),
               excess_max = max(chunks[, "excess_max"]))
}

## A bound rounded up at the given significant figure, so that the printed value is a bound.
ceiling_e <- function(x, sig) {
    e <- floor(log10(x))
    m <- ceiling(x / 10^e * 10^(sig - 1L)) / 10^(sig - 1L)
    sprintf("%.*fe%+03d", sig - 1L, m, as.integer(e))
}

format_row <- function(r) {
    sprintf("%2d  %-9s  %-8s  %9s  %8.2e  %5.1f%%  %8.2e  %5.1f%%  %8.2e  %5.1f%%",
            r[["K"]], ceiling_e(r[["delta"]], 4L), ceiling_e(r[["bound"]], 3L),
            formatC(r[["n"]], format = "d", big.mark = ","),
            r[["plain_max"]], 100 * r[["plain_share"]],
            r[["reflected_max"]], 100 * r[["reflected_share"]],
            r[["pair_max"]], 100 * r[["pair_share"]])
}

## The mode "large": the pair evaluation of one order at arguments beyond 2^500.
measure_large <- function(K, n, seed, reference) {
    set.seed(seed)
    sizes <- chunk_sizes(n)
    seeds <- sample.int(.Machine[["integer.max"]], length(sizes), replace = TRUE)
    own_reference <- if (K == 30L) reference else read_reference(K)
    chunk <- function(s, m) {
        set.seed(s)
        arguments <- draw_large(m)
        eta <- arguments[["eta"]]
        v <- arguments[["v"]]
        truth <- mixture_exact(reference, eta, v)
        own <- if (K == 30L) truth else mixture_exact(own_reference, eta, v)
        pair <- Rmpfr::mpfr(LogisNormIntegral::logistic_normal_integral(eta, v, K), PREC_BITS)
        rounding <- pmin(abs(own) / 2^53, Rmpfr::mpfr(2^-54, PREC_BITS))
        c(pair_max = max(Rmpfr::asNumeric(abs(pair - truth))),
          excess_max = max(Rmpfr::asNumeric(abs(pair - own) - rounding)))
    }
    chunks <- Map(chunk, seeds, sizes) |> Reduce(f = rbind) |> matrix(ncol = 2L)
    delta <- LogisNormIntegral::minimax_error(K)
    data.frame(K = K, bound = 2^-54 + 2^-59 + delta, n = n, pair_max = max(chunks[, 1L]),
               excess_max = max(chunks[, 2L]))
}

main_large <- function(args) {
    n <- if (length(args) == 0L) DEFAULT_SIZE else suppressWarnings(as.integer(args[[1L]]))
    if (is.na(n) || n < CHUNK) {
        stop(sprintf("usage: Rscript Rounding.R large [N], with N an integer of at least %d", CHUNK))
    }
    reference <- read_reference()
    set.seed(MASTER_SEED + 1L)
    order_seeds <- sample.int(.Machine[["integer.max"]], length(ORDERS), replace = TRUE)
    rows <- Map(function(K, s) measure_large(K, n, s, reference), ORDERS, order_seeds) |>
        Reduce(f = rbind)
    cat("Distance from the integral of the pair evaluation at finite arguments beyond 2^500\n")
    cat(strrep("=", 78), "\n", sep = "")
    cat("  Reference: the 30-term mixture at 256 bits, within 1.45e-23 of the integral.\n")
    cat("  Bound: 2^-54 + 2^-59 + Delta_K, rounded up. Excess: the largest excess of the\n")
    cat("  distance from the mixture of the same order over the final rounding.\n\n")
    cat(sprintf("%2s  %-8s  %9s  %8s  %8s\n", "K", "Bound", "Arguments", "Pair", "Excess"))
    cat(strrep("-", 78), "\n", sep = "")
    cat(paste(Map(function(i) {
        r <- rows[i, ]
        sprintf("%2d  %-8s  %9s  %8.2e  %8.2e", r[["K"]], ceiling_e(r[["bound"]], 3L),
                formatC(r[["n"]], format = "d", big.mark = ","), r[["pair_max"]], r[["excess_max"]])
    }, seq_len(nrow(rows))), collapse = "\n"), "\n", sep = "")
    cat(strrep("-", 78), "\n", sep = "")
    within <- all(rows[["pair_max"]] + DELTA_30 <= rows[["bound"]]) &&
        all(rows[["excess_max"]] <= 2^-59)
    cat(sprintf("Pair evaluation within its bound at every argument: %s\n",
                if (within) "yes" else "NO"))
    cat(sprintf("Largest excess: %.2e, against the 2^-59 = %.2e that is proved.\n",
                max(rows[["excess_max"]]), 2^-59))
}

main <- function() {
    args <- commandArgs(trailingOnly = TRUE)
    if (length(args) >= 1L && identical(args[[1L]], "large")) {
        return(main_large(args[-1L]))
    }
    sizes <- args |> order_sizes()
    reference <- read_reference()
    set.seed(MASTER_SEED)
    order_seeds <- sample.int(.Machine[["integer.max"]], length(ORDERS), replace = TRUE)
    rows <- Map(function(K, n, s) measure_order(K, n, s, reference), ORDERS, sizes, order_seeds) |>
        Reduce(f = rbind)

    cat("Distance from the integral of three double-precision evaluations of the mixture\n")
    cat(strrep("=", 98), "\n", sep = "")
    cat("  Reference: the 30-term mixture at 256 bits, within 1.45e-23 of the integral.\n")
    cat("  Bound: 2^-54 + 2^-59 + Delta_K, proved for the pair evaluation, rounded up.\n")
    cat("  Each column Share gives the share of arguments more than 1e-16 from the integral.\n\n")
    cat(sprintf("%2s  %-9s  %-8s  %9s  %8s  %6s  %8s  %6s  %8s  %6s\n",
                "K", "Delta_K", "Bound", "Arguments", "Plain", "Share", "Reflect.", "Share",
                "Pair", "Share"))
    cat(strrep("-", 98), "\n", sep = "")
    cat(paste(Map(function(i) format_row(rows[i, ]), seq_len(nrow(rows))), collapse = "\n"), "\n",
        sep = "")
    cat(strrep("-", 98), "\n", sep = "")
    cat("The figures for the plain and the reflected sums are the largest distances observed on\n")
    cat("these arguments. They are observations and not bounds.\n")
    within <- all(rows[["pair_max"]] + DELTA_30 <= rows[["bound"]])
    cat(sprintf("Pair evaluation within its bound at every argument: %s\n",
                if (within) "yes" else "NO"))
    cat(sprintf(paste0("Largest excess of its distance from the mixture of its own order over the ",
                       "final rounding:\n%.2e, against the 2^-59 = %.2e that is proved.\n"),
                max(rows[["excess_max"]]), 2^-59))

    ## The argument found by a search directed at the reflected sum.
    eta <- as.numeric("0x1.5ccd9f9fd2ffdp+0")
    v <- as.numeric("0x1.3a9605b0bedd2p+6")
    d <- distances(reference, 30L, eta, v)
    cat(sprintf(paste0("\nAt K = 30, eta = 0x1.5ccd9f9fd2ffdp+0, and v = 0x1.3a9605b0bedd2p+6, the ",
                       "reflected sum is\n%.2e and the pair evaluation %.2e from the integral.\n"),
                d[["reflected"]], d[["pair"]]))
}

main()
