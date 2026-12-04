#!/usr/bin/env Rscript
## Trapezoid.R
## ---------------------------------------------------------------------------
## An explicit K-term mixture from the trapezoidal rule, against the minimax.
##
## The logistic function is the normal scale mixture
##   Lambda(z) = int_0^Inf Phi(s z) q(s) ds,
## with q the mixing density of Stefanski (1991). In the variable u = log s the
## trapezoidal rule with step h and K nodes centred at c,
##   s_j = exp(c + h (j - (K - 1) / 2)),   w_j = h q(s_j) s_j,   j = 0, ..., K - 1,
## has positive weights, and with the weights divided by their sum it is a
## K-term mixture of the family that the minimax problem ranges over. For each
## K the script chooses h and c by a grid search followed by a Nelder-Mead
## refinement, and prints the uniform error of the resulting mixture beside the
## certified minimax bound Delta_K and beside the bound of the paper's remark
## on the rate, (K^(2/K) - 1) / sqrt(2 pi e) + 2 * 3.72 / K^2.
##
## The uniform error is the largest error on a grid of 20,000 points of the
## half-line in double precision. It is an observation and no bound. The search
## runs on a grid of 2,000 points, it is deterministic, and a better choice of
## h and c may exist at any K.
##
## Usage, from inst/reproduction:
##   Rscript Trapezoid.R
## Requires an installed LogisNormIntegral. Runs on one core in about a minute.
## Captured output: Trapezoid.output.txt next to this script.
##
## R style: 4-space indentation, Map/Reduce/Filter instead of for-loops,
## `[[` instead of `$`, base pipe `|>`, functional replacement forms.

library(LogisNormIntegral)

## The mixing density, by its series for small s and by the series that the
## theta transformation gives for large s. Each converges fast on its side of
## s = 0.6, and the two agree where both are accurate, which main() checks.
q_small <- function(s) {
    n <- 1:60
    mapply(function(x) (2 / x^3) * sum((-1)^(n - 1) * n^2 * exp(-n^2 / (2 * x^2))), s)
}
q_large <- function(s) {
    k <- 0:60
    mapply(function(x) {
        a <- pi^2 * (2 * k + 1)^2 * x^2
        2 * sqrt(2 * pi) * sum((a - 1) * exp(-a / 2))
    }, s)
}
q <- function(s) ifelse(s < 0.6, q_small(pmin(s, 0.6)), q_large(pmax(s, 0.6)))

## The trapezoidal mixture with K nodes, step h, and centre c in log s.
trapezoid <- function(K, h, centre) {
    s <- exp(centre + h * (seq_len(K) - 1 - (K - 1) / 2))
    w <- h * q(s) * s
    list(w = w / sum(w), s = s)
}

## The largest error on a grid of z, in the form that does not cancel in the tail.
Z_SEARCH <- exp(seq(log(1e-4), log(200), length.out = 2000L))
Z_REPORT <- exp(seq(log(1e-4), log(200), length.out = 20000L))
sup_error <- function(mixture, z = Z_SEARCH) {
    tail_mixture <- as.vector(pnorm(outer(z, mixture[["s"]]), lower.tail = FALSE) %*%
                              mixture[["w"]])
    max(abs(tail_mixture - plogis(-z)))
}

## The best step and centre found for one order.
search <- function(K) {
    grid <- expand.grid(h = seq(0.10, 1.20, by = 0.02), centre = seq(-1.00, 0.00, by = 0.05))
    value <- mapply(function(h, centre) sup_error(trapezoid(K, h, centre)),
                    grid[["h"]], grid[["centre"]])
    objective <- function(p) if (p[[1L]] <= 0) 1 else sup_error(trapezoid(K, p[[1L]], p[[2L]]))
    refine <- function(i) {
        optim(c(grid[["h"]][[i]], grid[["centre"]][[i]]), objective,
              control = list(reltol = 1e-12, maxit = 2000L))
    }
    ## The refinement starts from each of the ten best points of the grid, since the error has
    ## several local minima in (h, centre).
    fits <- Map(refine, order(value)[1:10])
    fit <- fits[[which.min(mapply(function(f) f[["value"]], fits))]]
    mixture <- trapezoid(K, fit[["par"]][[1L]], fit[["par"]][[2L]])
    data.frame(K = K, h = fit[["par"]][[1L]], centre = fit[["par"]][[2L]],
               error = sup_error(mixture, Z_REPORT), min_weight = min(mixture[["w"]]),
               delta = minimax_error(K),
               remark = (K^(2 / K) - 1) / sqrt(2 * pi * exp(1)) + 2 * 3.72 / K^2)
}

main <- function() {
    s <- seq(0.45, 0.85, by = 0.01)
    cat(sprintf("Largest relative difference of the two series for q on [0.45, 0.85]: %.1e\n",
                max(abs(q_small(s) / q_large(s) - 1))))
    cat(sprintf("Mass of q by quadrature: %.12f\n\n",
                integrate(q, 0, Inf, rel.tol = 1e-12)[["value"]]))
    rows <- Map(search, 2:14) |> Reduce(f = rbind)
    cat("Uniform error of the K-term trapezoidal mixture in log s, step h and centre by search\n")
    cat(strrep("-", 86), "\n", sep = "")
    cat(sprintf("%2s  %7s  %8s  %10s  %10s  %10s  %7s  %10s\n", "K", "h", "centre", "error",
                "Delta_K", "remark", "ratio", "min weight"))
    cat(strrep("-", 86), "\n", sep = "")
    cat(paste(Map(function(i) {
        r <- rows[i, ]
        sprintf("%2d  %7.4f  %8.4f  %10.3e  %10.3e  %10.3e  %7.1f  %10.3e", r[["K"]], r[["h"]],
                r[["centre"]], r[["error"]], r[["delta"]], r[["remark"]],
                r[["error"]] / r[["delta"]], r[["min_weight"]])
    }, seq_len(nrow(rows))), collapse = "\n"), "\n", sep = "")
    cat(strrep("-", 86), "\n", sep = "")
    cat("error: largest error of the trapezoidal mixture on the grid, an observation.\n")
    cat("Delta_K: the certified minimax bound. remark: the bound of the remark on the rate.\n")
    cat("ratio: error / Delta_K. Every weight is positive.\n")
}

main()
