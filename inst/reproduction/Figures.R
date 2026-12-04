#!/usr/bin/env Rscript
## Figures.R
## ---------------------------------------------------------------------------
## The data of the two figures of the paper, written to tempdir().
##
##   fig-equiosc.dat      the error e(z) = Lambda(z) - sum_i w_i Phi(s_i z) of the
##                        K = 5 mixture on z = 0, 0.01, ..., 13, in units of 1e-7
##   fig-equiosc-ext.dat  its 2K = 10 extrema on (0, Inf), in units of 1e-7
##   fig-convergence.dat  the magnitude |e_K(z)| for K = 1, ..., 11 on
##                        z = 0.02, 0.04, ..., 22
##
## The curve of the equioscillation figure is computed in double precision,
## since Delta_5 = 5.95e-7 lies far above the rounding of the doubles, which
## resolve e(z) to about ten significant figures relative to Delta_5. The
## extrema are the zeros of the derivative of e(z), bracketed on a grid in
## double precision and refined at 256 bits with Rmpfr.
##
## The convergence data cannot be computed in double precision. Delta_11 =
## 1.26e-11 lies only about 5.7e4 units of 2^-52 above zero, so a residual in
## double precision would carry four or five correct digits at K = 11, and its
## zero crossings would be set by rounding near 1e-15 rather than by the
## mixture. At 256 bits the arithmetic lies about sixty-six orders of magnitude
## below Delta_11, so every plotted feature is a property of the mixture and
## not of its evaluation.
##
## All constants are read from the decimal files of the installed package
## (certs/minimax_kNN.csv and certs/deltas.csv).
##
## Usage: Rscript Figures.R
## Requires Rmpfr. Writes the three files to tempdir() and prints their names
## and a summary.
##
## R style: 4-space indentation, Map/Reduce/Filter instead of for-loops,
## `[[` instead of `$`, base pipe `|>`, functional replacement forms.

if (!requireNamespace("Rmpfr", quietly = TRUE)) {
    stop("Figures.R needs the package Rmpfr for its 256-bit computations. Install it first.")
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

PREC  <- 256L
KS    <- 1:11
ZMAX  <- 22
STEP  <- 0.02

cert_path <- function(name) system.file("certs", name, package = "LogisNormIntegral")
read_cert <- function(k, ...) read.csv(cert_path(sprintf("minimax_k%02d.csv", k)), ...)

## ------------------------------------------------------------------------
## The equioscillation figure, K = 5.
## ------------------------------------------------------------------------

## The error of the K = 5 mixture in double precision.
error_dbl <- function(cert, z) {
    mixture <- Map(function(w, s) w * pnorm(s * z), cert[["weight"]], cert[["scale"]]) |>
        Reduce(f = `+`)
    plogis(z) - mixture
}

## The error and its derivative at PREC bits.
error_mpfr <- function(cert, z) {
    w <- Rmpfr::mpfr(cert[["weight"]], PREC)
    s <- Rmpfr::mpfr(cert[["scale"]], PREC)
    mixture <- Reduce(`+`, Map(function(i) w[i] * Rmpfr::pnorm(s[i] * z), seq_along(w)))
    1 / (1 + exp(-z)) - mixture
}
slope_mpfr <- function(cert, z) {
    w <- Rmpfr::mpfr(cert[["weight"]], PREC)
    s <- Rmpfr::mpfr(cert[["scale"]], PREC)
    root_2pi <- sqrt(2 * Rmpfr::Const("pi", PREC))
    mixture <- Reduce(`+`, Map(function(i) w[i] * s[i] * exp(-(s[i] * z)^2 / 2) / root_2pi,
                               seq_along(w)))
    exp(-z) / (1 + exp(-z))^2 - mixture
}

## The extrema of the error on (0, 13], as zeros of its derivative. A sign
## change of the derivative in double precision brackets each zero, which
## Rmpfr::unirootR then refines at PREC bits.
find_extrema <- function(cert_dbl, cert_chr) {
    slope_dbl <- function(z) {
        mixture <- Map(function(w, s) w * s * dnorm(s * z), cert_dbl[["weight"]],
                       cert_dbl[["scale"]]) |>
            Reduce(f = `+`)
        dlogis(z) - mixture
    }
    grid <- seq(0.005, 13, by = 0.005)
    sign_change <- which(diff(sign(slope_dbl(grid))) != 0)
    z <- Map(function(i) {
        lo <- Rmpfr::mpfr(grid[[i]], PREC)
        hi <- Rmpfr::mpfr(grid[[i + 1L]], PREC)
        Rmpfr::unirootR(function(x) slope_mpfr(cert_chr, x), c(lo, hi),
                        tol = Rmpfr::mpfr(2, PREC)^-200)[["root"]]
    }, sign_change)
    e <- Map(function(x) error_mpfr(cert_chr, x), z)
    data.frame(z = unlist(Map(Rmpfr::asNumeric, z)), e = unlist(Map(Rmpfr::asNumeric, e)))
}

cert5_dbl <- read_cert(5L)
cert5_chr <- read_cert(5L, colClasses = "character")
z_curve <- seq(0, 13, by = 0.01)
err_curve <- error_dbl(cert5_dbl, z_curve)
extrema <- find_extrema(cert5_dbl, cert5_chr)

equiosc_file <- file.path(tempdir(), "fig-equiosc.dat")
extrema_file <- file.path(tempdir(), "fig-equiosc-ext.dat")
write.csv(data.frame(z = z_curve, e = err_curve * 1e7), equiosc_file, row.names = FALSE, quote = FALSE)
write.csv(data.frame(z = extrema[["z"]], e = extrema[["e"]] * 1e7), extrema_file,
          row.names = FALSE, quote = FALSE)

## ------------------------------------------------------------------------
## The convergence figure, K = 1, ..., 11.
## ------------------------------------------------------------------------

## |e_K(z)| at PREC bits, from the decimal weights and scales.
resid_abs <- function(k, z) {
    cert    <- read_cert(k, colClasses = "character")
    weights <- Rmpfr::mpfr(cert[["weight"]], PREC)
    scales  <- Rmpfr::mpfr(cert[["scale"]], PREC)
    mixture <- Reduce(`+`, Map(function(i) weights[[i]] * Rmpfr::pnorm(scales[[i]] * z),
                               seq_len(nrow(cert))))
    abs(1 / (1 + exp(-z)) - mixture)
}

z_dbl <- seq(STEP, ZMAX, by = STEP)
z     <- Rmpfr::mpfr(z_dbl, PREC)

curves <- `names<-`(Map(function(k) Rmpfr::asNumeric(resid_abs(k, z)), KS), sprintf("a%d", KS))

body <- c(list(z = sprintf("%.2f", z_dbl)),
          Map(function(v) sprintf("%.4e", pmax(v, 1e-99)), curves))

convergence_file <- file.path(tempdir(), "fig-convergence.dat")
write.table(do.call(data.frame, body), convergence_file, row.names = FALSE, quote = FALSE, sep = " ")

## ------------------------------------------------------------------------
## Summary.
## ------------------------------------------------------------------------

deltas <- read.csv(cert_path("deltas.csv"), colClasses = "character")
certified <- `names<-`(Map(function(k) Rmpfr::asNumeric(Rmpfr::mpfr(
                                           deltas[deltas[["K"]] == as.character(k), "Delta"], PREC)),
                           KS),
                       sprintf("a%d", KS))
delta5 <- certified[["a5"]]

cat("Data of the figures, written to the temporary directory <tempdir>\n")
cat("=========================================================================\n")
cat(sprintf("  <tempdir>/%-22s %d points\n", basename(equiosc_file), length(z_curve)))
cat(sprintf("  <tempdir>/%-22s %d points\n", basename(extrema_file), nrow(extrema)))
cat(sprintf("  <tempdir>/%-22s %d points, %d curves\n\n", basename(convergence_file),
            length(z_dbl), length(KS)))

cat("Equioscillation, K = 5 (Delta_5 = 5.953e-7 to four figures)\n")
cat(sprintf("  extrema on (0, 13]            %d (expect 2K = 10)\n", nrow(extrema)))
cat(sprintf("  signs strictly alternate      %s\n",
            if (all(diff(sign(extrema[["e"]])) != 0)) "yes" else "NO"))
cat(sprintf("  |e| at the extrema            %.10e to %.10e\n",
            min(abs(extrema[["e"]])), max(abs(extrema[["e"]]))))
cat(sprintf("  largest relative difference   %.1e from Delta_5\n",
            max(abs(abs(extrema[["e"]]) / delta5 - 1))))
cat(sprintf("  outermost extremum            z = %.4f\n", max(extrema[["z"]])))
cat(sprintf("  largest |e| on the curve      %.6e (at most Delta_5)\n", max(abs(err_curve))))
cat(sprintf("  e(0)                          %.3e (zero by oddness)\n\n", err_curve[[1L]]))

## The grid maximum approaches Delta_K from below, the sampled peak missing the
## true extremum by at most a quadratic in the step, so the ratio below checks
## both the constants and the resolution of the grid.
cat(sprintf("Convergence, z in [%.2f, %.2f] by %.2f at %d bits\n", STEP, ZMAX, STEP, PREC))
cat(sprintf("%5s  %16s  %16s  %9s\n", "K", "max |e_K| (grid)", "Delta_K", "ratio"))
cat(paste(Map(function(k) {
    nm  <- sprintf("a%d", k)
    obs <- max(curves[[nm]])
    sprintf("%5d  %16.6e  %16.6e  %9.7f", k, obs, certified[[nm]], obs / certified[[nm]])
}, KS), collapse = "\n"), "\n", sep = "")

## Every one of the 2K extrema must lie inside the window, as the caption of
## the figure states. An extremum is counted as a maximal run of grid points
## above 0.99 Delta_K. A threshold of 0.999 would be too strict for this grid,
## four of the eleven orders then holding a lobe with no sample within 0.1 per
## cent of its peak.
peaks <- function(k) {
    v   <- curves[[sprintf("a%d", k)]]
    idx <- which(v >= 0.99 * certified[[sprintf("a%d", k)]])
    c(count = sum(diff(c(-1L, idx)) > 1L), z = max(z_dbl[idx]))
}

cat("\nExtrema resolved at the level of Delta_K (expect 2K, all inside the window)\n")
cat(paste(Map(function(k, e) {
    sprintf("%5d  resolved %2d of 2K = %2d  last point of the outermost run z = %6.2f%s",
            k, e[["count"]], 2 * k, e[["z"]],
            if (e[["count"]] == 2 * k && e[["z"]] < ZMAX) "" else "   <-- check")
}, KS, Map(peaks, KS)), collapse = "\n"), "\n", sep = "")
