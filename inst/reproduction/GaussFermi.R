#!/usr/bin/env Rscript
# GaussFermi.R
# Compare the approximations used in organic-semiconductor physics for the Gauss-Fermi integral
# with the certified normal scale mixtures, against an adaptive quadrature reference. The
# figures of the paper for the two-branch closed form and for the error-function series come
# from the second and the first table printed here.
#
# The Gauss-Fermi integral G(zeta; s) = (1 / (sqrt(2 pi) s)) *
# int exp(-xi^2 / (2 s^2)) / (exp(xi - zeta) + 1) d xi is the logistic-normal integral
# I(eta, v) = E[Lambda(eta + sqrt(v) Z)] with eta = zeta and v = s^2.
#
# Part 1, the alternating error-function series. Expanding Lambda as a geometric series on each
# half-line (Mehmetoglu 2014, Selvaggi 2018) gives
#   I = Phi(eta / s) + sum_{p >= 1} (-1)^(p - 1) * (a_p - b_p),
#   a_p = exp(p eta + p^2 v / 2) * Phi(-(eta + p v) / s),
#   b_p = exp(-p eta + p^2 v / 2) * Phi((eta - p v) / s),     s = sqrt(v).
#
# Part 2, the two-branch closed form of Paasch and Scheinert (2010). The formulas were first taken
# from the DEVSIM implementation (src/MathEval/GaussFermi.cc, which cites doi:10.1063/1.3374475) and
# were checked on 2026-11-19 against equations (8) to (11) of the article, which they match:
#   zeta >= -s^2:  G = Phi(H zeta / s),                   H = (sqrt(2) / s) erfc^{-1}(exp(-s^2 / 2)),
#   zeta <  -s^2:  G = exp(s^2 / 2 + zeta) / (exp(K (zeta + s^2)) + 1),
#                  K = 2 (1 - (H / s) sqrt(2 / pi) exp(s^2 (1 - H^2) / 2)).
#
# Part 3, relative accuracy. The mixture carries an absolute guarantee, and it decays faster than
# the integral, so its relative error tends to one as eta -> -infinity. The exponential-tilt identity
#   I(eta, v) = exp(eta + v / 2) * I(-eta - v, v)
# (from Lambda(x) = exp(x) Lambda(-x) and a shift of the Gaussian mean by s) moves every argument
# with eta < -v / 2 to one above -v / 2, where I >= I(-v / 2, v), so the relative error of the
# tilted evaluation is at most Delta / I(-v / 2, v) for every eta.
#
# Usage, from inst/reproduction:
#   Rscript GaussFermi.R                     the three tables on stdout
#   Rscript GaussFermi.R OUTPUT_DIRECTORY    the same, and each table as a CSV file there
# Requires an installed LogisNormIntegral. Runs on one core in about a minute.

library(LogisNormIntegral)

# Adaptive quadrature in z, split at the midpoint of the logistic factor so that both the
# saturated side and the exponential tail are resolved to relative accuracy.
reference <- function(eta, v) {
    s <- sqrt(v)
    f <- function(z) plogis(eta + s * z) * dnorm(z)
    mid <- min(max(-eta / s, -37), 37)
    piece <- function(a, b) {
        integrate(f, a, b, rel.tol = 1e-13, abs.tol = 0, subdivisions = 4000L)[["value"]]
    }
    piece(-38, mid) + piece(mid, 38)
}

series_terms <- function(eta, v, n) {
    s <- sqrt(v)
    p <- seq_len(n)
    a <- exp(p * eta + p^2 * v / 2 + pnorm(-(eta + p * v) / s, log.p = TRUE))
    b <- exp(-p * eta + p^2 * v / 2 + pnorm((eta - p * v) / s, log.p = TRUE))
    (-1)^(p - 1) * (a - b)
}

series_error <- function(eta, v, n, ref) {
    abs(pnorm(eta / sqrt(v)) + sum(series_terms(eta, v, n)) - ref)
}

# Smallest n after which the partial sums stay within tol of the reference.
terms_needed <- function(eta, v, tol, ref, n_max = 2e6) {
    partial <- pnorm(eta / sqrt(v)) + cumsum(series_terms(eta, v, n_max))
    last_bad <- max(c(0L, which(abs(partial - ref) > tol)))
    if (last_bad >= n_max) NA_integer_ else last_bad + 1L
}

series_point <- function(eta, v) {
    ref <- reference(eta, v)
    data.frame(
        eta = eta,
        v = v,
        reference = ref,
        mixture_k11_error = abs(logistic_normal_integral(eta, v, K = 11) - ref),
        series_terms_1e2 = terms_needed(eta, v, 1e-2, ref),
        series_terms_1e4 = terms_needed(eta, v, 1e-4, ref),
        series_terms_1e6 = terms_needed(eta, v, 1e-6, ref),
        series_error_at_11 = series_error(eta, v, 11L, ref),
        series_error_at_1000 = series_error(eta, v, 1000L, ref)
    )
}

paasch_scheinert <- function(eta, v) {
    s <- sqrt(v)
    # erfc^{-1}(y) = -qnorm(y / 2) / sqrt(2), evaluated on the log scale.
    h <- -qnorm(-v / 2 - log(2), log.p = TRUE) / s
    k <- 2 * (1 - (h / s) * sqrt(2 / pi) * exp(v * (1 - h^2) / 2))
    if (eta < -v) exp(v / 2 + eta) / (exp(k * (eta + v)) + 1) else pnorm(h * eta / s)
}

# Largest eta on the grid at which the relative error still exceeds tol, the grid being symmetric
# and the relative error of every method growing toward eta -> -infinity.
onset <- function(eta, rel, tol) {
    bad <- which(rel > tol)
    if (length(bad) == 0L) NA_real_ else max(eta[bad])
}

grid_row <- function(v, eta) {
    ref <- mapply(reference, eta, v)
    ps <- mapply(paasch_scheinert, eta, v)
    m1 <- mapply(function(e) logistic_normal_integral(e, v, K = 1), eta)
    m11 <- mapply(function(e) logistic_normal_integral(e, v, K = 11), eta)
    data.frame(
        v = v,
        ps_max_abs = max(abs(ps - ref)),
        ps_max_rel = max(abs(ps - ref) / ref),
        k1_max_abs = max(abs(m1 - ref)),
        k11_max_abs = max(abs(m11 - ref)),
        k11_max_rel = max(abs(m11 - ref) / ref),
        k11_rel_1e6_below_eta = onset(eta, abs(m11 - ref) / ref, 1e-6),
        k11_rel_1e2_below_eta = onset(eta, abs(m11 - ref) / ref, 1e-2),
        reference_at_1e6_onset = {
            at <- onset(eta, abs(m11 - ref) / ref, 1e-6)
            if (is.na(at)) NA_real_ else ref[[which(eta == at)]]
        }
    )
}

tilted <- function(eta, v, K) {
    if (eta < -v / 2) {
        exp(eta + v / 2) * logistic_normal_integral(-eta - v, v, K = K)
    } else {
        logistic_normal_integral(eta, v, K = K)
    }
}

tilt_row <- function(v, eta) {
    ref <- mapply(reference, eta, v)
    til <- mapply(function(e) tilted(e, v, 11), eta)
    floor_value <- reference(-v / 2, v)
    data.frame(
        v = v,
        identity_max_rel_gap = max(abs(ref - exp(eta + v / 2) * mapply(reference, -eta - v, v)) / ref),
        tilted_k11_max_rel = max(abs(til - ref) / ref),
        relative_bound = minimax_error(11) / floor_value,
        floor_value = floor_value
    )
}

main <- function() {
    args <- commandArgs(trailingOnly = TRUE)
    save <- function(table, name) {
        if (length(args) >= 1L) write.csv(table, file.path(args[[1L]], name), row.names = FALSE)
    }
    old_options <- options(width = 220, max.print = 10000L)
    on.exit(options(old_options))

    points <- expand.grid(eta = c(1, 3), v = c(1, 9, 25))
    series <- Map(series_point, points[["eta"]], points[["v"]]) |> Reduce(f = rbind)
    save(series, "gauss_fermi_series_check.csv")
    print(format(series, digits = 3), row.names = FALSE)

    eta <- seq(-30, 30, by = 0.25)
    grid <- c(1, 4, 9, 16, 25, 36) |> Map(f = function(v) grid_row(v, eta)) |> Reduce(f = rbind)
    save(grid, "gauss_fermi_closed_form_check.csv")
    print(format(grid, digits = 3), row.names = FALSE)

    eta_wide <- seq(-60, 30, by = 0.25)
    tilt <- c(1, 4, 9, 16, 25, 36) |> Map(f = function(v) tilt_row(v, eta_wide)) |> Reduce(f = rbind)
    save(tilt, "gauss_fermi_tilt_check.csv")
    print(format(tilt, digits = 3), row.names = FALSE)
}

main()
