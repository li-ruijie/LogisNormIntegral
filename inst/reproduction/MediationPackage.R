#!/usr/bin/env Rscript
## MediationPackage.R
## ---------------------------------------------------------------------------
## The natural indirect effect averaged over the sample, by the certified
## mixture and by mediate() of the R package mediation.
##
## Both methods are quasi-Bayesian: they draw the coefficients of the two
## fitted models from their asymptotic normal law and report the mean and the
## 2.5% and 97.5% quantiles of the effect over the draws. They differ in how
## each draw is turned into an effect.
##
##   mixture    For every individual the mean outcome under each law of the
##              mediator is the logistic-normal integral, evaluated by
##              predict_indirect_effect_qb() with the 24-term mixture, and the
##              effect of a draw is the average over the sample. The same
##              draws serve every individual, as Example C of the help of that
##              function prescribes. The error variance of the mediator model
##              is drawn with the coefficients.
##   mediate()  For every individual one value of the mediator is drawn at
##              each parameter draw, and the fitted outcome probability at
##              that value is averaged over the sample. The effect of a draw
##              therefore carries the sampling error of n single draws. The
##              error standard deviation of the mediator model is held at its
##              estimate (mediation 4.5.1).
##
## The two methods thus differ in two respects, which act on the width of the
## interval in opposite directions: the single draws of the mediator add Monte
## Carlo error, and the fixed error variance removes a source of uncertainty.
## A third row separates them. It is the mixture with the error variance held
## at its estimate, formed in this script from draws of the coefficients alone,
## so it differs from mediate() only in integrating the mediator out.
##
## The effect compared is E[Y(1, M(1))] - E[Y(1, M(0))], which mediate()
## reports as the average causal mediation effect of the treated (d1).
##
## The three data sets are those of Example1.R (the same seed, n = 500, and
## the outcome intercepts -3, -1, and 0), each analysed with 10,000 draws.
## The plug-in value is the sample average of the effect at the fitted
## coefficients, by the mixture. Each row is run with ten seeds: the first
## gives the estimate, the interval, and the time printed, and the ten together
## give the standard deviation of the estimate across seeds and the mean width
## of the interval.
##
## Usage, from inst/reproduction:
##   Rscript MediationPackage.R
## Requires an installed LogisNormIntegral and the package mediation. Runs on
## one core in about a quarter of an hour. A time printed here is meaningful only when
## the machine does nothing else.
## Captured output: MediationPackage.output.txt next to this script.
##
## R style: 4-space indentation, Map/Reduce/Filter instead of for-loops,
## `[[` instead of `$`, base pipe `|>`, functional replacement forms.

Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

library(LogisNormIntegral)
if (!requireNamespace("mediation", quietly = TRUE)) {
    stop("MediationPackage.R needs the package mediation. Install it first.")
}

N_OBS <- 500L
N_SIM <- 10000L
SEEDS <- 1:10
PARS <- list(theta_T = 0.5, theta_M = 1.5, theta_TM = 0.5, theta_C = -0.2,
             gamma_0 = 0.5, gamma_T = 1.2, gamma_C = 0.3, sigma_M = 0.8)
SCENARIOS <- list(low = -3, moderate = -1, high = 0)

## The data set and the two fitted models of one scenario, generated as in Example1.R.
fit_scenario <- function(theta_0) {
    set.seed(2026)
    treat <- rbinom(N_OBS, 1, 0.5)
    covar <- rnorm(N_OBS)
    mediator <- PARS[["gamma_0"]] + PARS[["gamma_T"]] * treat + PARS[["gamma_C"]] * covar +
        rnorm(N_OBS, sd = PARS[["sigma_M"]])
    logit_p <- theta_0 + PARS[["theta_T"]] * treat + PARS[["theta_M"]] * mediator +
        PARS[["theta_TM"]] * treat * mediator + PARS[["theta_C"]] * covar
    data <- data.frame(y = rbinom(N_OBS, 1, plogis(logit_p)), treat = treat,
                       mediator = mediator, covar = covar)
    list(data = data,
         mediator_model = lm(mediator ~ treat + covar, data = data),
         outcome_model = glm(y ~ treat * mediator + covar, data = data, family = binomial))
}

## The effect at the fitted coefficients, averaged over the sample.
plug_in <- function(fit) {
    theta <- coef(fit[["outcome_model"]])
    gamma <- coef(fit[["mediator_model"]])
    covar <- fit[["data"]][["covar"]]
    slope <- theta[["mediator"]] + theta[["treat:mediator"]]
    base <- theta[["(Intercept)"]] + theta[["treat"]] + theta[["covar"]] * covar
    centre <- gamma[["(Intercept)"]] + gamma[["covar"]] * covar
    v <- slope^2 * sigma(fit[["mediator_model"]])^2
    mean(logistic_normal_integral(base + slope * (centre + gamma[["treat"]]), v) -
         logistic_normal_integral(base + slope * centre, v))
}

summarise <- function(draws) {
    c(estimate = mean(draws), lower = unname(quantile(draws, 0.025)),
      upper = unname(quantile(draws, 0.975)))
}

## The mixture: the draws of the effect of each individual, at the same parameter draws.
by_mixture <- function(fit, seed) {
    data <- fit[["data"]]
    effect_of <- function(i) {
        set.seed(seed)
        draws <- predict_indirect_effect_qb(
            outcome_model = fit[["outcome_model"]], mediator_model = fit[["mediator_model"]],
            covar_vals = data[i, , drop = FALSE], treatment_var = "treat",
            mediator_var = "mediator", n_sim = N_SIM, return_draws = TRUE)[["draws"]]
        draws[["Y_1_M_1"]] - draws[["Y_1_M_0"]]
    }
    total <- Reduce(function(acc, i) acc + effect_of(i), seq_len(nrow(data)), numeric(N_SIM))
    summarise(total / nrow(data))
}

## The mixture with the error variance of the mediator model held at its estimate. The
## coefficients of each model are drawn from their asymptotic normal law by a Cholesky factor.
by_mixture_fixed <- function(fit, seed) {
    set.seed(seed)
    draw <- function(model) {
        z <- matrix(rnorm(N_SIM * length(coef(model))), nrow = N_SIM)
        `colnames<-`(sweep(z %*% chol(vcov(model)), 2L, coef(model), "+"), names(coef(model)))
    }
    theta <- draw(fit[["outcome_model"]])
    gamma <- draw(fit[["mediator_model"]])
    slope <- theta[, "mediator"] + theta[, "treat:mediator"]
    v <- slope^2 * sigma(fit[["mediator_model"]])^2
    effect_of <- function(x) {
        base <- theta[, "(Intercept)"] + theta[, "treat"] + theta[, "covar"] * x
        centre <- gamma[, "(Intercept)"] + gamma[, "covar"] * x
        logistic_normal_integral(base + slope * (centre + gamma[, "treat"]), v) -
            logistic_normal_integral(base + slope * centre, v)
    }
    covar <- fit[["data"]][["covar"]]
    total <- Reduce(function(acc, x) acc + effect_of(x), covar, numeric(N_SIM))
    summarise(total / length(covar))
}

by_mediate <- function(fit, seed) {
    set.seed(seed)
    out <- mediation::mediate(fit[["mediator_model"]], fit[["outcome_model"]], treat = "treat",
                              mediator = "mediator", sims = N_SIM)
    c(estimate = out[["d1"]], lower = unname(out[["d1.ci"]][[1L]]),
      upper = unname(out[["d1.ci"]][[2L]]))
}

## One method on one data set: the first seed timed, and the summary over all seeds.
measure <- function(method, fit) {
    seconds <- system.time(first <- method(fit, SEEDS[[1L]]))[["elapsed"]]
    rest <- Map(function(seed) method(fit, seed), SEEDS[-1L])
    runs <- Reduce(rbind, c(list(first), rest))
    list(first = first, seconds = seconds, sd_estimate = sd(runs[, "estimate"]),
         mean_width = mean(runs[, "upper"] - runs[, "lower"]))
}

report <- function(name, theta_0) {
    fit <- fit_scenario(theta_0)
    mixture <- measure(by_mixture, fit)
    fixed <- measure(by_mixture_fixed, fit)
    mediate <- measure(by_mediate, fit)
    line <- function(label, m) {
        sprintf("  %-15s %8.4f  (%7.4f, %7.4f)  %9.2e  %10.4f  %7.1f s", label,
                m[["first"]][["estimate"]], m[["first"]][["lower"]], m[["first"]][["upper"]],
                m[["sd_estimate"]], m[["mean_width"]], m[["seconds"]])
    }
    cat(sprintf("%s (theta_0 = %g), outcome prevalence %.2f, plug-in effect %.4f\n", name,
                theta_0, mean(fit[["data"]][["y"]]), plug_in(fit)))
    cat(line("mixture", mixture), "\n", line("mixture, fixed", fixed), "\n",
        line("mediate()", mediate), "\n", sep = "")
    ratios <- c(fixed = fixed[["mean_width"]] / mixture[["mean_width"]],
                mediate = mediate[["mean_width"]] / mixture[["mean_width"]],
                noise = mediate[["mean_width"]] / fixed[["mean_width"]])
    cat(sprintf(paste0("  mean width over that of the mixture: fixed %.4f, mediate() %.4f. ",
                       "mediate() over fixed: %.4f\n\n"),
                ratios[["fixed"]], ratios[["mediate"]], ratios[["noise"]]))
    ratios
}

main <- function() {
    cat(R.version.string, ", LogisNormIntegral ",
        as.character(packageVersion("LogisNormIntegral")), ", mediation ",
        as.character(packageVersion("mediation")), "\n", sep = "")
    cat(sprintf("n = %d, %d draws, %d seeds, load at start %s\n\n", N_OBS, N_SIM, length(SEEDS),
                tryCatch(strsplit(readLines("/proc/loadavg"), " ")[[1L]][[1L]],
                         error = function(e) "not available", warning = function(w) "not available")))
    cat(sprintf("  %-15s %8s  %18s  %9s  %10s  %9s\n", "method", "estimate", "95% interval",
                "sd(est.)", "mean width", "time"))
    ratios <- Map(report, names(SCENARIOS), SCENARIOS)
    cat("estimate, 95% interval, time: the first seed. sd(est.), mean width: over the seeds.\n")
    cat("mixture, fixed: the mixture with the error variance of the mediator model held at its\n")
    cat("estimate, as mediate() holds it.\n")
    by_set <- function(name) {
        paste(sprintf("%.4f", unlist(Map(function(r) r[[name]], ratios))), collapse = ", ")
    }
    cat(sprintf("Mean width over that of the mixture, by data set: fixed %s, mediate() %s\n",
                by_set("fixed"), by_set("mediate")))
    cat(sprintf("Mean width of mediate() over that of the mixture with the variance held: %s\n",
                by_set("noise")))
}

main()
