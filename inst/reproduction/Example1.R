## Example1.R: Speed / bias / accuracy comparison of inner-integral methods
##                in quasi-Bayesian causal mediation.
##
## Run from the package root or from inst/reproduction/:
##   Rscript inst/reproduction/Example1.R
##
## Captured output: see Example1.output.txt next to this script.
##
## Platform note. The script is seeded and the parameter draws use
## `rmvnorm_chol` below, a Cholesky factorisation of the covariance. The
## Cholesky factor of a positive definite matrix is unique, so the draws are
## reproducible across BLAS and LAPACK builds up to last-bit arithmetic.
##
## This replaced MASS::mvrnorm on 2026-08-05. mvrnorm factors
## with eigen(), whose eigenvector signs are not fixed by the matrix, so a
## different LAPACK flipped them and the same seed produced a different draw.
## Measured on Debian 13 / R 4.5.0 / OpenBLAS 0.3.29 against the earlier
## Windows reference-BLAS capture, seven of the nine N_qb = 1e4 point estimates
## printed a different four-decimal value and four of the nine bias entries
## rounded differently. Every published number in the method-comparison
## table was regenerated once when the draw changed.
##
## ---------------------------------------------------------------------------
## What this script demonstrates
## ---------------------------------------------------------------------------
##
## In causal mediation with a binary outcome and a continuous mediator, the
## Natural Indirect Effect (NIE) is
##
##   NIE = E[Y(1, M(1))] - E[Y(1, M(0))],
##
## whose ingredients are logistic-normal integrals
##
##   E[Y(1, M(t))] = E_M[ Lambda( alpha_1 + beta_M * M ) ],
##   M ~ N(mu_t, sigma_M^2).
##
## Quasi-Bayesian (QB) Monte Carlo wraps the NIE in an outer simulation: draw
## N_qb parameter samples from the asymptotic distribution of the fitted
## regression coefficients, evaluate the inner integral for each draw, and
## take quantiles of the resulting NIE distribution. The bottleneck is the
## inner integral, and the comparison below holds the QB outer loop fixed and
## swaps the inner integral.
##
## Seven inner-integral methods:
##   (A) Minimax mixture, K = 24 (the package default, Delta <= 4.8e-20). Analytic.
##   (B) Minimax mixture, K = 17 (Delta <= 1.1e-15). Analytic.
##   (C) Minimax mixture, K = 11 (Delta <= 1.3e-11). Analytic.
##   (D) Gauss-Hermite quadrature with 30 fixed nodes. Deterministic, no error bound.
##   (E) One-term probit, pnorm(x / 1.6) for the logistic function. Analytic, approximate.
##   (F) Inner Monte Carlo with M_inner = 10^3. Sample-based, noisy.
##   (G) Inner Monte Carlo with M_inner = 10^4. Sample-based, tighter.
##
## Run under three outcome-prevalence scenarios (theta_0 = -3, -1, 0), with
## low, moderate, and high marginal outcome rates (P(Y=1) ~ 0.38, 0.69,
## 0.82). None of these is "rare" in the standard epidemiological sense
## (P <= 0.10).
##
## Part 3 compares the NIE on the odds-ratio scale with the closed form of
## Valeri and VanderWeele (2013), following VanderWeele and Vansteelandt
## (2010). That form assumes a rare outcome, under which the logit is close
## to the log and the expectation over the normal mediator is a moment
## generating function, and gives
##
##   OR_NIE = exp{ (theta_M + theta_TM * z) * gamma_T * (1 - 0) }.
##
## It is the method of their SAS and SPSS macros and of the R package
## regmedint. It involves no evaluation of the integral, so it is compared
## on the scale it reports, against the exact odds ratio from the certified
## mixture, at the true coefficients across the intercept, across the
## strength of the mediator, and on the three fitted data sets.
##
## R style: 4-space indentation, Map/Reduce/Filter instead of for-loops,
## `[[` instead of `$`, base pipe `|>`, functional replacement forms.

Sys.setenv(
    OPENBLAS_NUM_THREADS = "1",
    OMP_NUM_THREADS      = "1",
    MKL_NUM_THREADS      = "1"
)

find_pkg_root <- function() {
    candidates <- c(".", "..", file.path("..", ".."))
    hits <- Filter(function(p) file.exists(file.path(p, "DESCRIPTION")), candidates)
    if (length(hits) == 0L) NA_character_ else normalizePath(hits[[1L]])
}
if (!requireNamespace("LogisNormIntegral", quietly = TRUE)) {
    if (!requireNamespace("devtools", quietly = TRUE)) {
        stop("Install LogisNormIntegral first or run from a clone with devtools.")
    }
    pkg_root <- find_pkg_root()
    if (is.na(pkg_root)) {
        stop("Cannot find DESCRIPTION. Install LogisNormIntegral or run from the repo.")
    }
    devtools::load_all(pkg_root)
}
## Sign-determinate multivariate normal draw.
##
## MASS::mvrnorm factors the covariance with eigen(). Eigenvector signs are not
## fixed by the matrix, so a different LAPACK build flips them and the same seed
## yields a different (equally valid) draw. The Cholesky factor is unique for a
## positive definite matrix, upper triangular with positive diagonal, so this
## routine reproduces across builds up to last-bit arithmetic. The pivoted branch
## preserves the tolerance of a numerically singular covariance that mvrnorm
## obtained from its pmax(ev, 0), and is also sign-determinate.
rmvnorm_chol <- function(n, mu, Sigma) {
    p <- length(mu)
    R <- tryCatch(chol(Sigma), error = function(e) NULL)
    if (is.null(R)) {
        pc  <- chol(Sigma, pivot = TRUE)
        R   <- pc[, order(attr(pc, "pivot")), drop = FALSE]
    }
    out <- matrix(stats::rnorm(n * p), nrow = n, ncol = p) %*% R
    out <- sweep(out, 2L, mu, "+")
    `dimnames<-`(out, list(NULL, names(mu)))
}

## Optional fourth inner engine: Pirjol's pointwise Poisson-summation evaluator.
##
## The upstream package is third-party and is not shipped here. Supply its R
## source directory to include it, either as the first argument or through the
## PIRJOL_SRC environment variable:
##
##   git clone https://github.com/dan-pirjol/logisticNormal
##   Rscript Example1.R logisticNormal/R
##
## The published loop bound truncates the Poisson dual sum, harmless for v <~ 4
## but leaving errors near 1e-1 at larger v. A clone that predates the upstream
## correction receives the one-line fix of pull request 1 in memory, exactly as
## PirjolTiming.R does, so the upstream files are used unmodified on disk. A
## current clone needs no change. Without a path the sweep runs without this
## engine and says so.
pirjol_src <- local({
    a <- commandArgs(trailingOnly = TRUE)
    if (length(a) >= 1L && nzchar(a[[1L]])) a[[1L]] else Sys.getenv("PIRJOL_SRC")
})

phi_pirjol <- NULL
if (nzchar(pirjol_src)) {
    src_files <- file.path(pirjol_src, c("gPoisson.R", "gRec.R", "phiLogisticNormal.R"))
    if (!all(file.exists(src_files))) {
        stop(sprintf("PIRJOL_SRC does not hold the three upstream files: %s", pirjol_src))
    }
    BUG_LINE <- "for (j in 0:2*Nmax-1){"
    FIX_LINE <- "for (j in 0:(2*Nmax-1)){"
    env <- new.env(parent = globalenv())
    ## Patch and source each upstream file, returning its loop-bound site count.
    ## PirjolTiming.R runs the identical job with the same Map + Reduce shape.
    hits <- Map(function(f) {
        txt <- readLines(f, warn = FALSE)
        hit <- trimws(txt) == BUG_LINE
        tmp <- tempfile(fileext = ".R")
        writeLines(replace(txt, hit, sub(BUG_LINE, FIX_LINE, txt[hit], fixed = TRUE)), tmp)
        sys.source(tmp, env)
        unlink(tmp)
        sum(hit)
    }, src_files)
    n_sites <- Reduce(`+`, hits, accumulate = FALSE)
    if (n_sites > 1L) {
        stop(sprintf("expected at most one loop-bound site upstream, found %d", n_sites))
    }
    ## Upstream returns phi = 1 - I, so the integral is the complement.
    phi_up     <- get("phiLogisticNormal", envir = env)
    phi_pirjol <- function(eta, v, n_terms) 1 - phi_up(eta, v, n_terms)
    ## The path is deliberately not echoed, so the captured output carries no
    ## local filesystem detail.
    cat("Pirjol pointwise engine ENABLED (",
        if (n_sites == 1L) {
            "loop-bound fix of pull request 1 applied in memory"
        } else {
            "loop bound already corrected upstream, used as cloned"
        },
        ").\n\n", sep = "")
} else {
    cat("Pirjol pointwise engine skipped (no PIRJOL_SRC). Pass the upstream R\n",
        "source directory as the first argument to include it.\n\n", sep = "")
}

set.seed(2026)

## ---------------------------------------------------------------------------
## Part 1: single-integral accuracy spot-check
## ---------------------------------------------------------------------------

reference_integral <- function(eta, v) {
    ## High-precision reference for I(eta, v) = E[Lambda(eta + sqrt(v) Z)],
    ## Z ~ N(0,1). Computed by R's adaptive Gauss-Kronrod (`integrate`) on the
    ## standardised integrand, then cross-checked against 500-node Gauss-Hermite
    ## via `statmod::gauss.quad`. Both methods agree to <= 1e-13 across the
    ## test grid, and we keep the cross-check live so any future regression is
    ## caught immediately.
    ##
    ## NOTE: 100-node GH (the previous reference) has ~6e-11 error at v = 9,
    ## *larger* than the K = 17 minimax bound (Delta_17 <= 1.1e-15), so it
    ## could not be used to certify the minimax mixtures it was meant to
    ## validate. Bumping to 500 nodes and cross-checking against `integrate`
    ## restores a reference more accurate than the methods being tested.
    if (!requireNamespace("statmod", quietly = TRUE)) {
        stop("Need statmod for Gauss-Hermite cross-check.")
    }
    integrand <- function(z) stats::plogis(eta + sqrt(v) * z) * stats::dnorm(z)
    val_int <- stats::integrate(
        integrand, -Inf, Inf,
        rel.tol = .Machine[["double.eps"]]^0.75,
        abs.tol = .Machine[["double.eps"]]^0.75,
        subdivisions = 1000L
    )[["value"]]

    gh      <- statmod::gauss.quad(500L, "hermite")
    z_gh    <- eta + sqrt(2 * v) * gh[["nodes"]]
    val_gh  <- sum(gh[["weights"]] * stats::plogis(z_gh)) / sqrt(pi)

    if (abs(val_int - val_gh) > 1e-13) {
        stop(sprintf(
            "Reference methods disagree at (eta=%g, v=%g): integrate=%.16f  GH500=%.16f  diff=%.3e",
            eta, v, val_int, val_gh, abs(val_int - val_gh)
        ))
    }
    val_int
}

cat("Part 1: pointwise accuracy at six (eta, v) configurations\n")
cat("=========================================================================\n")
cat("  - 'truth' = adaptive Gauss-Kronrod (`integrate`), cross-checked against\n")
cat("    500-node Gauss-Hermite quadrature (agreement asserted to <= 1e-13).\n")
cat("    The original 100-node GH reference had ~6e-11 error at v = 9, which\n")
cat("    is larger than the K = 17 minimax bound Delta_17 <= 1.1e-15 and would\n")
cat("    thus measure the *reference's* error, not the minimax error.\n")
cat("  - K = 8, 11, 17 are the minimax mixtures shipped with this package.\n")
cat("  - MC M = 10^2, 10^4, 10^6 are i.i.d. Monte Carlo estimates of E_M[Lambda].\n\n")

test_grid <- data.frame(
    eta = c(-2.0, 0.0, 2.0, -1.0, 1.0, 0.5),
    v   = c( 0.5, 1.0, 1.0,  4.0, 4.0, 9.0)
)

acc_row <- function(eta, v) {
    I_true <- reference_integral(eta, v)
    mc_err <- function(M) abs(mean(plogis(rnorm(M, eta, sqrt(v)))) - I_true)
    data.frame(
        eta       = eta,
        v         = v,
        I_true    = I_true,
        err_K8    = abs(LogisNormIntegral::logistic_normal_integral(eta, v, K = 8L)  - I_true),
        err_K11   = abs(LogisNormIntegral::logistic_normal_integral(eta, v, K = 11L) - I_true),
        err_K17   = abs(LogisNormIntegral::logistic_normal_integral(eta, v, K = 17L) - I_true),
        err_MC1e2 = mc_err(1e2),
        err_MC1e4 = mc_err(1e4),
        err_MC1e6 = mc_err(1e6)
    )
}

acc <- Map(acc_row, test_grid[["eta"]], test_grid[["v"]]) |>
    Reduce(rbind, x = _)
print(acc, digits = 3L, row.names = FALSE)

cat("\nReference bounds:\n")
cat("  Delta_K^* (uniform)         : K =  8 -> 2.2e-09,  K = 11 -> 1.3e-11,  K = 17 -> 1.1e-15\n")
cat("  MC std error ~ 1/sqrt(M)    : M = 1e2 -> 5e-2,    M = 1e4 -> 5e-3,    M = 1e6 -> 5e-4\n\n")

## ---------------------------------------------------------------------------
## Part 2: quasi-Bayesian NIE estimation across outcome-prevalence scenarios
## ---------------------------------------------------------------------------

cat("Part 2: quasi-Bayesian Monte Carlo for the Natural Indirect Effect (NIE)\n")
cat("=========================================================================\n")
cat("  Synthetic mediation data (n = 500): treat -> mediator -> binary outcome.\n")
cat("  Generated from known true coefficients so we have two reference values:\n")
cat("    NIE_pop:  population NIE from the true data-generating process\n")
cat("              (high-precision quadrature on the true coefficients).\n")
cat("    NIE_hat:  data-conditional NIE the QB methods should estimate\n")
cat("              (high-precision quadrature on the fitted coefficients).\n")
cat("  All QB methods evaluate the same NIE. Only the *inner* integral differs.\n")
cat("  Three outcome-prevalence scenarios (theta_0 = -3, -1, 0) cover low,\n")
cat("  moderate, and high marginal P(Y=1) (~0.38, 0.69, 0.82).\n\n")

## Ground-truth NIE at covar = 0, contrast z = 1, z' : 0 -> 1. Uses
## `reference_integral` (adaptive Gauss-Kronrod cross-checked against 500-node
## Gauss-Hermite). See the Part 1 header for why this replaces the previous
## 100-node GH reference.
potential_means_via_reference <- function(theta_0, theta_T, theta_M, theta_TM, theta_C,
                                          gamma_0, gamma_T, gamma_C, sigma_M,
                                          z = 1, covar_val = 0) {
    alpha_1 <- theta_0 + theta_T * z + theta_C * covar_val
    beta_M  <- theta_M + theta_TM * z
    mu_M1   <- gamma_0 + gamma_T * 1 + gamma_C * covar_val
    mu_M0   <- gamma_0 + gamma_T * 0 + gamma_C * covar_val
    v_inner <- beta_M^2 * sigma_M^2
    c(Y_11 = reference_integral(alpha_1 + beta_M * mu_M1, v_inner),
      Y_10 = reference_integral(alpha_1 + beta_M * mu_M0, v_inner))
}
nie_via_reference <- function(...) {
    p <- potential_means_via_reference(...)
    p[["Y_11"]] - p[["Y_10"]]
}
odds <- function(p) p / (1 - p)
## The NIE on the odds-ratio scale, exact.
nie_or_via_reference <- function(...) {
    p <- potential_means_via_reference(...)
    odds(p[["Y_11"]]) / odds(p[["Y_10"]])
}

## Scenario labels are relative among the three settings here. None is
## "rare" in the strict epidemiological sense (P(Y=1) <= 0.1).
scenarios <- list(
    list(name = "low      (theta_0 = -3.0)", theta_0 = -3.0),
    list(name = "moderate (theta_0 = -1.0)", theta_0 = -1.0),
    list(name = "high     (theta_0 =  0.0)", theta_0 =  0.0)
)
common_pars <- list(
    theta_T = 0.5, theta_M = 1.5, theta_TM = 0.5, theta_C = -0.2,
    gamma_0 = 0.5, gamma_T = 1.2, gamma_C = 0.3, sigma_M = 0.8
)
n <- 500L
N_grid <- c(100L, 1000L, 10000L)

## Inner-integral implementations for the QB loop. Each takes eta and v vectors
## of length N_qb and returns Y_11 / Y_10 vectors of the same length.
inner_eval <- function(eta_11, eta_10, v_both, method) {
    tp <- method[["type"]]
    if (identical(tp, "mixture")) {
        K <- method[["K"]]
        ## The package default is the double-double evaluation. A method entry may ask for the
        ## reflected double-precision sum, which has no proved rounding bound.
        how <- if (is.null(method[["method"]])) "double-double" else method[["method"]]
        list(
            Y_11 = LogisNormIntegral::logistic_normal_integral(eta_11, v_both, K = K,
                                                              method = how),
            Y_10 = LogisNormIntegral::logistic_normal_integral(eta_10, v_both, K = K,
                                                              method = how)
        )
    } else if (identical(tp, "gh")) {
        ## Fixed-node Gauss-Hermite quadrature against the standard normal law.
        rule <- statmod::gauss.quad.prob(method[["nodes"]], dist = "normal")
        gh   <- function(eta) {
            Reduce(function(acc, j) {
                acc + rule[["weights"]][[j]] * plogis(eta + sqrt(v_both) * rule[["nodes"]][[j]])
            }, seq_along(rule[["nodes"]]), 0)
        }
        list(Y_11 = gh(eta_11), Y_10 = gh(eta_10))
    } else if (identical(tp, "probit")) {
        ## One normal distribution function in place of the logistic function,
        ## pnorm(x / 1.6), as in Gaynor, Schwartz, and Lin (2019).
        list(
            Y_11 = pnorm(eta_11 / sqrt(1.6^2 + v_both)),
            Y_10 = pnorm(eta_10 / sqrt(1.6^2 + v_both))
        )
    } else if (identical(tp, "mc")) {
        M_inner <- method[["M"]]
        mc_one  <- function(eta_i, v_i) mean(plogis(rnorm(M_inner, eta_i, sqrt(v_i))))
        list(
            Y_11 = mapply(mc_one, eta_11, v_both),
            Y_10 = mapply(mc_one, eta_10, v_both)
        )
    } else if (identical(tp, "pirjol")) {
        ## Pointwise Poisson-summation evaluator, one scalar call per draw. The
        ## truncation order is fixed here, which is the per-draw management the
        ## manuscript's comparison section describes as its cost.
        n_terms <- method[["n_terms"]]
        one     <- function(eta_i, v_i) phi_pirjol(eta_i, v_i, n_terms)
        list(
            Y_11 = mapply(one, eta_11, v_both),
            Y_10 = mapply(one, eta_10, v_both)
        )
    } else {
        stop(sprintf("Unknown inner-method type: %s", tp))
    }
}

## QB NIE for one (fit, method, N_qb, seed). `fit` is a list bundling the
## fitted coefficients and covariance matrices for the current scenario.
## Quasi-Bayesian parameter draws for one fit, reduced to the arguments of the
## two integrals. Sets the seed, so every caller sees the same draws.
qb_arguments <- function(fit, N_qb, seed) {
    set.seed(seed)
    theta_draws       <- rmvnorm_chol(N_qb, fit[["theta_hat"]], fit[["V_theta"]])
    gamma_draws       <- rmvnorm_chol(N_qb, fit[["gamma_hat"]], fit[["V_gamma"]])
    sigma_M_sq_draws  <- fit[["df_resid"]] *
        fit[["sigma_M_hat"]]^2 / rchisq(N_qb, fit[["df_resid"]])

    covar_val <- 0
    z         <- 1
    mu_M1     <- as.numeric(gamma_draws %*% c(1, 1, covar_val))
    mu_M0     <- as.numeric(gamma_draws %*% c(1, 0, covar_val))

    ## theta column order for `y ~ treat * mediator + covar`:
    ##   (Intercept), treat, mediator, covar, treat:mediator
    alpha_1 <- as.numeric(theta_draws %*% c(1, z, 0, covar_val, 0))
    beta_M  <- theta_draws[, "mediator"] + z * theta_draws[, "treat:mediator"]
    list(
        eta_11  = alpha_1 + beta_M * mu_M1,
        eta_10  = alpha_1 + beta_M * mu_M0,
        v_both  = beta_M^2 * sigma_M_sq_draws,
        beta_M  = beta_M,
        gamma_T = gamma_draws[, "treat"]
    )
}

compute_NIE_for_fit <- function(fit, N_qb, method, seed = 1L) {
    args <- qb_arguments(fit, N_qb, seed)
    yy   <- inner_eval(args[["eta_11"]], args[["eta_10"]], args[["v_both"]], method)
    NIE <- yy[["Y_11"]] - yy[["Y_10"]]

    ## An inner engine may fail to return a number on some draws. Pirjol's
    ## Poisson-summation evaluator does so at both ends of its domain. The lower
    ## edge is at v below about 0.0265 at either truncation order, is
    ## order-independent, and sits where the total mediator coefficient is near
    ## zero, so it is reached in the high-prevalence regime, where that
    ## coefficient crosses zero. Both upper edges depend on the (eta, v)
    ## argument pair. The order-10 edge lies near v = 142 at a zero mean, above
    ## every draw sampled here. At order 30 the upper edge lies within the
    ## sampled range, so no single threshold in v describes it. In the captured
    ## high-prevalence run the three order-10 failures and three of the four
    ## order-30 failures are lower-edge draws, and the fourth is the largest
    ## sampled variance of the regime, v = 56.5, the only draw above the lower
    ## edge on which the order-30 evaluator failed. Drop those draws, report how
    ## many, and continue, so one undefined draw does not abort the whole
    ## interval. The certified mixture is finite for every argument, so this
    ## affects only the pointwise route.
    ok      <- is.finite(NIE)
    n_bad   <- sum(!ok)
    if (n_bad == length(NIE)) {
        return(list(mean = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_, n_bad = n_bad))
    }
    NIE <- NIE[ok]
    list(
        mean  = mean(NIE),
        ci_lo = unname(quantile(NIE, 0.025)),
        ci_hi = unname(quantile(NIE, 0.975)),
        n_bad = n_bad
    )
}

## Generate and fit one scenario, returning a list bundling everything downstream
## QB code needs.
fit_scenario <- function(scn) {
    set.seed(2026)
    treat    <- rbinom(n, 1, 0.5)
    covar    <- rnorm(n)
    mediator <- common_pars[["gamma_0"]] + common_pars[["gamma_T"]] * treat +
        common_pars[["gamma_C"]] * covar +
        rnorm(n, sd = common_pars[["sigma_M"]])
    logit_p  <- scn[["theta_0"]] + common_pars[["theta_T"]] * treat +
        common_pars[["theta_M"]] * mediator +
        common_pars[["theta_TM"]] * treat * mediator +
        common_pars[["theta_C"]] * covar
    y        <- rbinom(n, 1, plogis(logit_p))
    df       <- data.frame(y = y, treat = treat, mediator = mediator, covar = covar)
    py1      <- mean(y)

    mod_m <- lm(mediator ~ treat + covar, data = df)
    mod_y <- glm(y ~ treat * mediator + covar, data = df, family = binomial)

    theta_hat   <- coef(mod_y)
    gamma_hat   <- coef(mod_m)
    sigma_M_hat <- summary(mod_m)[["sigma"]]

    NIE_pop <- nie_via_reference(
        scn[["theta_0"]], common_pars[["theta_T"]], common_pars[["theta_M"]],
        common_pars[["theta_TM"]], common_pars[["theta_C"]],
        common_pars[["gamma_0"]], common_pars[["gamma_T"]],
        common_pars[["gamma_C"]], common_pars[["sigma_M"]]
    )
    NIE_hat <- nie_via_reference(
        theta_hat[["(Intercept)"]], theta_hat[["treat"]],
        theta_hat[["mediator"]],    theta_hat[["treat:mediator"]],
        theta_hat[["covar"]],
        gamma_hat[["(Intercept)"]], gamma_hat[["treat"]],
        gamma_hat[["covar"]],       sigma_M_hat
    )

    reference_at <- function(f, theta_0, pars_theta, pars_gamma, sigma_M) {
        f(theta_0, pars_theta[[1L]], pars_theta[[2L]], pars_theta[[3L]], pars_theta[[4L]],
          pars_gamma[[1L]], pars_gamma[[2L]], pars_gamma[[3L]], sigma_M)
    }
    true_theta <- common_pars[c("theta_T", "theta_M", "theta_TM", "theta_C")]
    true_gamma <- common_pars[c("gamma_0", "gamma_T", "gamma_C")]
    hat_theta  <- theta_hat[c("treat", "mediator", "treat:mediator", "covar")]
    hat_gamma  <- gamma_hat[c("(Intercept)", "treat", "covar")]

    list(
        scenario    = scn[["name"]],
        py1         = py1,
        OR_pop      = reference_at(nie_or_via_reference, scn[["theta_0"]], true_theta,
                                   true_gamma, common_pars[["sigma_M"]]),
        OR_hat      = reference_at(nie_or_via_reference, theta_hat[["(Intercept)"]],
                                   hat_theta, hat_gamma, sigma_M_hat),
        OR_rare_pop = exp((common_pars[["theta_M"]] + common_pars[["theta_TM"]]) *
                              common_pars[["gamma_T"]]),
        OR_rare_hat = exp((theta_hat[["mediator"]] + theta_hat[["treat:mediator"]]) *
                              gamma_hat[["treat"]]),
        theta_hat   = theta_hat,
        V_theta     = vcov(mod_y),
        gamma_hat   = gamma_hat,
        V_gamma     = vcov(mod_m),
        sigma_M_hat = sigma_M_hat,
        df_resid    = mod_m[["df.residual"]],
        NIE_pop     = NIE_pop,
        NIE_hat     = NIE_hat
    )
}

## Eight methods kept in a list so the inner loop is Map.
methods <- list(
    list(label = "minimax K=24 (default)",
         note  = "(certified, Delta_24 <= 4.8e-20)",
         spec  = list(type = "mixture", K = 24L)),
    list(label = "minimax K=24, direct sum",
         note  = "(reflected sum, rounding not proved)",
         spec  = list(type = "mixture", K = 24L, method = "direct")),
    list(label = "minimax K=17",
         note  = "(certified, Delta_17 <= 1.1e-15)",
         spec  = list(type = "mixture", K = 17L)),
    list(label = "minimax K=11",
         note  = "(certified, Delta_11 = 1.3e-11)",
         spec  = list(type = "mixture", K = 11L)),
    list(label = "Gauss-Hermite, 30 nodes",
         note  = "(fixed rule, no error bound)",
         spec  = list(type = "gh", nodes = 30L)),
    list(label = "probit, one term",
         note  = "(Gaynor, Schwartz, and Lin 2019)",
         spec  = list(type = "probit")),
    list(label = "inner MC, M = 1e3", note = NULL, spec = list(type = "mc", M = 1e3)),
    list(label = "inner MC, M = 1e4", note = NULL, spec = list(type = "mc", M = 1e4))
)

## Pirjol's pointwise evaluator joins the sweep only when the upstream sources
## were supplied. Two truncation orders, matching PirjolTiming.R, since the
## order is the quantity the loop has to manage per draw.
if (!is.null(phi_pirjol)) {
    methods <- c(methods, list(
        list(label = "Pirjol Poisson, n = 10",
             note  = "(pointwise, corrected loop bound)",
             spec  = list(type = "pirjol", n_terms = 10L)),
        list(label = "Pirjol Poisson, n = 30",
             note  = "(pointwise, corrected loop bound)",
             spec  = list(type = "pirjol", n_terms = 30L))
    ))
}

fmt_speedup <- function(t_other, t_ref) {
    if (t_ref < 1e-3) sprintf(">%6.0fx slower (minimax below timer floor)", t_other / 1e-3)
    else              sprintf("%7.0fx slower",                              t_other / t_ref)
}

## Time and tabulate one (scenario, method, N_qb) row.
time_one_method <- function(fit, N_qb, method, t_ref = NA_real_) {
    t0  <- proc.time()[["elapsed"]]
    res <- compute_NIE_for_fit(fit, N_qb, method[["spec"]], seed = 7L)
    dt  <- proc.time()[["elapsed"]] - t0
    note <- method[["note"]]
    if (is.null(note) && !is.na(t_ref)) note <- fmt_speedup(dt, t_ref)
    if (is.null(note)) note <- ""
    n_bad <- if (is.null(res[["n_bad"]])) 0L else res[["n_bad"]]
    if (n_bad > 0L) {
        note <- sprintf("%s  [UNDEFINED on %d of %d draws, dropped]", note, n_bad, N_qb)
    }
    cat(sprintf("    %-23s NIE = %+.6f  CI = [%+.6f, %+.6f]  bias = %+10.3e  time = %6.3fs   %s\n",
                method[["label"]], res[["mean"]], res[["ci_lo"]], res[["ci_hi"]],
                res[["mean"]] - fit[["NIE_hat"]], dt, note))
    data.frame(
        scenario      = fit[["scenario"]],
        py1           = fit[["py1"]],
        N_qb          = N_qb,
        method        = method[["label"]],
        NIE           = res[["mean"]],
        ci_lo         = res[["ci_lo"]],
        ci_hi         = res[["ci_hi"]],
        bias_vs_hat   = res[["mean"]] - fit[["NIE_hat"]],
        ci_covers_hat = (fit[["NIE_hat"]] >= res[["ci_lo"]]) &
                        (fit[["NIE_hat"]] <= res[["ci_hi"]]),
        time_s        = dt,
        n_undefined   = n_bad
    )
}

## One scenario over all N_qb and all methods, giving rows for the summary table.
rows_for_scenario <- function(fit) {
    cat(sprintf("--- Scenario: %s  (marginal P(Y=1) = %.3f) ---\n",
                fit[["scenario"]], fit[["py1"]]))
    cat(sprintf("    NIE_pop = %+.6f  NIE_hat = %+.6f  |NIE_hat - NIE_pop| = %.3e\n\n",
                fit[["NIE_pop"]], fit[["NIE_hat"]],
                abs(fit[["NIE_hat"]] - fit[["NIE_pop"]])))

    rows_for_N <- function(N_qb) {
        cat(sprintf("  N_qb = %d:\n", N_qb))
        ## Run the first method (minimax K=24, the default) to establish t_ref
        ## for the MC speedup labels.
        first <- time_one_method(fit, N_qb, methods[[1L]], t_ref = NA_real_)
        rest  <- Map(function(m) time_one_method(fit, N_qb, m, t_ref = first[["time_s"]]),
                     methods[-1L])
        cat("\n")
        c(list(first), rest) |> Reduce(rbind, x = _)
    }
    Map(rows_for_N, N_grid) |> Reduce(rbind, x = _)
}

fits        <- Map(fit_scenario, scenarios)
summary_df  <- Map(rows_for_scenario, fits) |> Reduce(rbind, x = _)

cat("=========================================================================\n")
cat("Summary table  (bias_vs_hat = QB estimate - NIE_hat)\n\n")
print(summary_df, digits = 5L, row.names = FALSE)

## ---------------------------------------------------------------------------
## Part 3: the NIE on the odds-ratio scale against the rare-outcome closed form
## ---------------------------------------------------------------------------

cat("\nPart 3: the NIE odds ratio against the rare-outcome closed form\n")
cat("=========================================================================\n")
cat("  Valeri and VanderWeele (2013): OR_NIE = exp{(theta_M + theta_TM) gamma_T},\n")
cat("  derived under a rare outcome and free of theta_0. Exact OR_NIE =\n")
cat("  odds(E[Y(1, M(1))]) / odds(E[Y(1, M(0))]), by the reference quadrature.\n\n")

## (a) At the true coefficients, across the intercept. The closed form is one
## number, since it does not depend on theta_0.
sweep_row <- function(theta_0) {
    p <- potential_means_via_reference(
        theta_0, common_pars[["theta_T"]], common_pars[["theta_M"]],
        common_pars[["theta_TM"]], common_pars[["theta_C"]],
        common_pars[["gamma_0"]], common_pars[["gamma_T"]],
        common_pars[["gamma_C"]], common_pars[["sigma_M"]]
    )
    or_exact <- odds(p[["Y_11"]]) / odds(p[["Y_10"]])
    or_rare  <- exp((common_pars[["theta_M"]] + common_pars[["theta_TM"]]) *
                        common_pars[["gamma_T"]])
    data.frame(
        theta_0      = theta_0,
        P_Y11        = p[["Y_11"]],
        P_Y10        = p[["Y_10"]],
        OR_exact     = or_exact,
        OR_rare_form = or_rare,
        ratio        = or_rare / or_exact
    )
}
cat("  (a) True coefficients, by intercept (v = 2.56 throughout):\n\n")
sweep_df <- Map(sweep_row, c(-9, -7.5, -6, -4.5, -3, -1, 0)) |> Reduce(rbind, x = _)
print(sweep_df, digits = 5L, row.names = FALSE)

## (b) Across the strength of the mediator. The two mediator coefficients of
## the outcome model are scaled by a common factor, which moves v and the
## closed form together, and the intercept is solved so that the outcome
## probability with the mediator at its control law, E[Y(1, M(0))], takes a
## stated value. Each cell is the closed form divided by the exact odds ratio.
baseline_risks <- c(0.01, 0.05, 0.10, 0.25, 0.50)
grid_cell <- function(beta_M, risk) {
    v      <- beta_M^2 * common_pars[["sigma_M"]]^2
    eta_10 <- uniroot(function(e) reference_integral(e, v) - risk, c(-40, 40),
                      tol = 1e-13)[["root"]]
    p_11   <- reference_integral(eta_10 + beta_M * common_pars[["gamma_T"]], v)
    exp(beta_M * common_pars[["gamma_T"]]) / (odds(p_11) / odds(risk))
}
grid_row <- function(scale) {
    beta_M <- scale * (common_pars[["theta_M"]] + common_pars[["theta_TM"]])
    ratios <- mapply(function(risk) grid_cell(beta_M, risk), baseline_risks)
    data.frame(
        scale        = scale,
        v            = beta_M^2 * common_pars[["sigma_M"]]^2,
        OR_rare_form = exp(beta_M * common_pars[["gamma_T"]])
    ) |> cbind(`names<-`(as.list(ratios), sprintf("risk_%.2f", baseline_risks)))
}
cat("\n  (b) Closed form over exact odds ratio, by mediator strength (rows) and\n")
cat("      by E[Y(1, M(0))] (columns):\n\n")
grid_df <- Map(grid_row, c(0.125, 0.25, 0.5, 0.75, 1)) |> Reduce(rbind, x = _)
print(grid_df, digits = 5L, row.names = FALSE)

## (c) On the three fitted data sets, with quasi-Bayesian intervals off the
## draws of Part 2 (N_qb = 10^4, the same seed). The mixture gives the exact
## odds ratio at each draw, and the closed form is evaluated at the same draw.
or_row <- function(fit) {
    args <- qb_arguments(fit, 10000L, seed = 7L)
    mix  <- function(eta) LogisNormIntegral::logistic_normal_integral(eta, args[["v_both"]], K = 22L)
    or_mix  <- odds(mix(args[["eta_11"]])) / odds(mix(args[["eta_10"]]))
    or_rare <- exp(args[["beta_M"]] * args[["gamma_T"]])
    ci <- function(x) unname(quantile(x, c(0.025, 0.975)))
    data.frame(
        scenario      = fit[["scenario"]],
        OR_pop        = fit[["OR_pop"]],
        OR_hat        = fit[["OR_hat"]],
        mix_lo        = ci(or_mix)[1L],
        mix_hi        = ci(or_mix)[2L],
        rare_form_hat = fit[["OR_rare_hat"]],
        rare_lo       = ci(or_rare)[1L],
        rare_hi       = ci(or_rare)[2L],
        rare_over_hat = fit[["OR_rare_hat"]] / fit[["OR_hat"]]
    )
}
cat("\n  (c) Fitted data sets (n = 500), 95% quasi-Bayesian intervals:\n\n")
or_df <- Map(or_row, fits) |> Reduce(rbind, x = _)
print(or_df, digits = 5L, row.names = FALSE)

cat("\nNotes:\n")
cat("  - All methods estimate NIE_hat (the data-conditional posterior target).\n")
cat("  - 'bias_vs_hat' = QB posterior mean - NIE_hat.\n")
cat("      * Minimax K = 24, 17, 11: inner-integral error is bounded by each\n")
cat("        Delta_K^* (4.8e-20 to 1.3e-11), invisible against QB outer noise.\n")
cat("      * Inner MC: O(sigma_Lambda / sqrt(M_inner)) noise per draw, which\n")
cat("        averages out as N_qb -> infty but inflates CI width at small M_inner.\n")
cat("  - All three minimax variants (K = 24, 17, 11) agree to >= 10 decimals\n")
cat("    everywhere, so the choice of order is below QB sampling resolution.\n")
cat("  - The rare-outcome closed form does not depend on the intercept, so it\n")
cat("    returns one odds ratio at every prevalence. The exact odds ratio falls\n")
cat("    as the outcome becomes common, and the closed form overstates it.\n")
cat("  - The overstatement shrinks with the strength of the mediator. At\n")
cat("    v = 0.16 it stays within 2.2 per cent at every outcome probability\n")
cat("    of the grid, against a factor of about two at v = 2.56.\n")
## The ratio of the inner Monte Carlo time to the mixture time at N_qb = 10^4,
## one for each scenario, read from the rows timed above.
mc_ratio <- function(scn) {
    at   <- summary_df[["scenario"]] == scn & summary_df[["N_qb"]] == 10000L
    time <- function(label) summary_df[["time_s"]][at & summary_df[["method"]] == label]
    time("inner MC, M = 1e4") / time("minimax K=24 (default)")
}
mc_ratios <- mapply(mc_ratio, unique(summary_df[["scenario"]]))
cat("  - Against inner MC at M_inner = 10^4, the certified mixture at the\n")
cat(sprintf("    K = 24 default, this script's timing reference, is %.0fx, %.0fx,\n",
            mc_ratios[[1L]], mc_ratios[[2L]]))
cat(sprintf("    and %.0fx faster in this run.\n", mc_ratios[[3L]]))

invisible(summary_df)
