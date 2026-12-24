#!/usr/bin/env Rscript
## PublicData.R
## ---------------------------------------------------------------------------
## The odds ratio of the natural indirect effect on a public data set, exact by
## the certified mixture against the rare-outcome closed form of Valeri and
## VanderWeele (2013).
##
## Example1.R makes the same comparison at synthetic coefficients, where one
## residual standard deviation of the mediator multiplies the odds of the
## outcome by about five (v = 2.56). This script measures how far the two
## answers lie apart at the mediator strength of a fitted model.
##
##   WCGS       Western Collaborative Group Study (Rosenman et al. 1975), from
##              the CRAN package faraway. Exposure: body-mass index of 25 or
##              more. Mediator: systolic blood pressure. Outcome: coronary heart
##              disease.
##   Framing    The framing experiment of Brader, Valentino, and Suhay (2008),
##              from the CRAN package mediation. Exposure: a news story with
##              negative tone and a Latino immigrant, against the other three
##              cells of the 2 x 2 design, randomised. Mediator: the anxiety
##              scale (anxious, worried, and angry about increased immigration,
##              3 to 12), measured after the story. Outcome: the request that an
##              email opposing immigration be sent to Congress, a behaviour that
##              follows the emotion items in the published questionnaire.
##
## The analysis fits a normal linear model for the mediator and a logistic
## model for the outcome with an exposure-by-mediator interaction, as in
## Section 5 of the accompanying paper, and for the framing data also without
## the interaction. In WCGS, body-mass index and blood pressure are states
## rather than interventions, and both were measured at the same visit, so the
## computation evaluates the mediation formula at the fitted models and offers
## no causal reading of the data. In the framing data the exposure is
## randomised, but the covariates are demographic alone, so a causal reading
## rests on sequential ignorability given them. A nonparametric bootstrap gives
## the sampling spread of the ratio of the closed form to the exact odds ratio
## there.
##
## The closed form is one number for the data set, exp{(theta_M + theta_TM)
## gamma_T}. The exact odds ratio is conditional on the covariates and varies
## with them, so its geometric mean, minimum, and maximum over the individuals
## are reported.
##
## Usage: Rscript PublicData.R
## Requires the packages faraway and mediation for their data alone.
##
## R style: 4-space indentation, Map/Reduce/Filter instead of for-loops,
## `[[` instead of `$`, base pipe `|>`, functional replacement forms.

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

## A data set of a package that need not be attached.
package_data <- function(name, package) {
    if (!requireNamespace(package, quietly = TRUE)) {
        stop(sprintf("Install the package %s, which holds the %s data.", package, name))
    }
    env <- new.env()
    utils::data(list = name, package = package, envir = env)
    as.data.frame(env[[name]])
}
set_col <- function(d, name, value) `[[<-`(d, name, value = value)
odds <- function(p) p / (1 - p)

## Adaptive quadrature, the independent check on the mixture.
reference_integral <- function(eta, v) {
    integrate(function(m) plogis(eta + sqrt(v) * m) * dnorm(m), -Inf, Inf,
              rel.tol = 1e-12, abs.tol = 1e-14)[["value"]]
}

## Fit the two models and compare the two odds ratios of the indirect effect
## of moving the exposure from 0 to 1 in the mediator, with the direct exposure
## held at 1.
compare <- function(label, d, a, m, y, covars, interaction = TRUE, check = TRUE) {
    d       <- d[complete.cases(d[, c(a, m, y, covars)]), ]
    rhs     <- paste(covars, collapse = " + ")
    fit_m   <- lm(as.formula(paste(m, "~", a, "+", rhs)), data = d)
    joint   <- if (interaction) "*" else "+"
    fit_y   <- glm(as.formula(paste(y, "~", a, joint, m, "+", rhs)), data = d, family = binomial)
    gamma   <- coef(fit_m)
    theta   <- coef(fit_y)
    sigma_M <- summary(fit_m)[["sigma"]]
    inter   <- grep(":", names(theta), value = TRUE)
    theta_TM <- if (length(inter)) theta[[inter]] else 0
    beta_M  <- function(z) theta[[m]] + theta_TM * z
    ## Linear predictors of each individual with the exposure terms removed.
    mean_m0 <- as.vector(predict(fit_m, newdata = set_col(d, a, 0)))
    x_y     <- model.matrix(fit_y)
    rest    <- !(colnames(x_y) %in% c(a, m, inter))
    base_y  <- as.vector(x_y[, rest, drop = FALSE] %*% theta[rest])
    eta     <- function(z_m) base_y + theta[[a]] + beta_M(1) * (mean_m0 + gamma[[a]] * z_m)
    v       <- beta_M(1)^2 * sigma_M^2
    mixture <- function(z_m) LogisNormIntegral::logistic_normal_integral(eta(z_m), v, K = 24L)
    quad    <- function(z_m) mapply(function(e) reference_integral(e, v), eta(z_m))
    p_11    <- mixture(1)
    p_10    <- mixture(0)
    or_i    <- odds(p_11) / odds(p_10)
    data.frame(
        data          = label,
        interaction   = interaction,
        n             = nrow(d),
        prevalence    = mean(d[[y]]),
        v_exposed     = v,
        v_unexposed   = beta_M(0)^2 * sigma_M^2,
        OR_rare_form  = exp(beta_M(1) * gamma[[a]]),
        OR_exact_mean = exp(mean(log(or_i))),
        OR_exact_min  = min(or_i),
        OR_exact_max  = max(or_i),
        rare_over_exact = exp(beta_M(1) * gamma[[a]]) / exp(mean(log(or_i))),
        p_interaction = if (length(inter)) summary(fit_y)[["coefficients"]][inter, 4L] else NA_real_,
        mixture_abs_err = if (check) max(abs(p_11 - quad(1)), abs(p_10 - quad(0))) else NA_real_
    )
}

## Nonparametric bootstrap of the ratio of the closed form to the exact odds
## ratio, and of the exact odds ratio itself, resampling individuals, with one
## seed for each replicate drawn from the master seed 6489. The interval of the
## exact odds ratio gives the sampling uncertainty against which the bias of
## the closed form is read.
bootstrap_ratio <- function(d, a, m, y, covars, interaction, B = 2000L, seed = 6489L) {
    set.seed(seed)
    seeds  <- sample.int(.Machine[["integer.max"]], B)
    reps <- Map(function(s) {
        set.seed(s)
        db <- d[sample.int(nrow(d), replace = TRUE), ]
        fit <- suppressWarnings(compare("boot", db, a, m, y, covars, interaction, check = FALSE))
        c(fit[["rare_over_exact"]], fit[["OR_exact_mean"]])
    }, seeds) |> Reduce(f = rbind)
    ratios <- reps[, 1L]
    q <- stats::quantile(ratios, c(0.025, 0.5, 0.975))
    q_or <- stats::quantile(reps[, 2L], c(0.025, 0.975))
    data.frame(interaction = interaction, B = B, q2.5 = q[[1L]], median = q[[2L]],
               q97.5 = q[[3L]], share_above_1 = mean(ratios > 1),
               OR_exact_q2.5 = q_or[[1L]], OR_exact_q97.5 = q_or[[2L]])
}

wcgs <- package_data("wcgs", "faraway")
wcgs <- wcgs |>
    set_col("overweight", as.numeric(703 * wcgs[["weight"]] / wcgs[["height"]]^2 >= 25)) |>
    set_col("type_a", as.numeric(wcgs[["dibep"]] == "A")) |>
    set_col("chd01", as.numeric(wcgs[["chd"]] == "yes"))

framing <- package_data("framing", "mediation")
framing_covars <- c("age", "educ", "gender", "income")

results <- rbind(
    compare("WCGS", wcgs, "overweight", "sdp", "chd01", c("age", "cigs", "type_a")),
    compare("Framing", framing, "treat", "emo", "cong_mesg", framing_covars),
    compare("Framing", framing, "treat", "emo", "cong_mesg", framing_covars, interaction = FALSE)
)
framing_cc <- framing[complete.cases(framing[, c("treat", "emo", "cong_mesg", framing_covars)]), ]
spread <- rbind(
    bootstrap_ratio(framing_cc, "treat", "emo", "cong_mesg", framing_covars, TRUE),
    bootstrap_ratio(framing_cc, "treat", "emo", "cong_mesg", framing_covars, FALSE)
)

cat("The odds ratio of the natural indirect effect on a public data set\n")
cat("=========================================================================\n")
cat("  Exact: the certified K = 24 mixture, conditional on the covariates of each\n")
cat("  individual. Closed form: Valeri and VanderWeele (2013), rare outcome.\n\n")
old_options <- options(width = 200)
print(results, digits = 5L, row.names = FALSE)
cat("\nFraming data, bootstrap of rare_over_exact (quantiles over the replicates),\n")
cat("with the 95% interval of the exact odds ratio (geometric mean) beside it:\n")
print(spread, digits = 4L, row.names = FALSE)
cat("\nNotes:\n")
cat("  - v is the squared log odds ratio of the outcome for one residual standard\n")
cat("    deviation of the mediator, (theta_M + theta_TM z)^2 sigma_M^2.\n")
cat("  - mixture_abs_err is the largest difference between the mixture and adaptive\n")
cat("    quadrature over every potential-outcome mean evaluated.\n")

options(old_options)
invisible(results)
