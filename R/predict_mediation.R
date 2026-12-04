#' Predict Causal Mediation Effects via Fast Quasi-Bayesian Monte Carlo
#'
#' @description
#' Computes the Natural Indirect Effect (NIE) and Expected Potential Outcomes
#' \eqn{E[Y(r_Y, M(r_M))]} for a binary outcome and continuous mediator.
#'
#' **Rationale for Quasi-Bayesian over the Delta Method:**
#' While the Delta Method can provide analytic confidence intervals for single
#' potential outcomes, it forces a symmetric Normal approximation
#' onto the sampling variance. Indirect effects (like the NIE) are the product
#' of two random variables (the \eqn{\alpha\beta} path). Their true sampling distribution
#' is highly skewed and asymmetric. Applying the Delta Method (Sobel Test) here
#' produces incorrect, artificially symmetric confidence intervals that fail to
#' capture the true uncertainty skew.
#'
#' Quasi-Bayesian Monte Carlo simulation avoids that approximation, at the cost of
#' evaluating the logistic-normal integral by numerical quadrature inside the draw
#' loop, which has historically made it slow. Replacing that quadrature with the
#' certified minimax normal scale mixture (\code{\link{logistic_normal_integral}}
#' at the default order K = 24, whose certified error bound is 4.795e-20)
#' reduces the inner integral to a closed-form sum, so the default 10000 draws
#' complete in a fraction of a second and the skew and asymmetry of the
#' indirect effect are retained in full. The double that the sum returns is
#' within 5.73e-17 of the integral (\code{minimax_error(24, rounding = TRUE)}).
#'
#' @param outcome_model A binomial (or quasibinomial) model with the logit link,
#'   fitted by [stats::glm()], predicting Y. The mediator must enter its linear
#'   predictor linearly, as the variable itself, alone or in an interaction with
#'   other terms, since the logistic-normal integral is the mean of the outcome
#'   only then. A model with another link, a term that transforms the mediator,
#'   such as `I(med^2)` or `pmax(med, 0)`, an offset, or an aliased coefficient
#'   is refused.
#' @param mediator_model A linear model fitted by [stats::lm()], or by
#'   [stats::glm()] with the gaussian family and the identity link, predicting the
#'   continuous mediator M, as the response of the model. A model with an
#'   offset, prior weights, or an aliased coefficient is refused.
#' @param treat_val Value of the treatment condition (e.g., 1, or a level such as
#'   `"treated"` when the treatment is a factor).
#' @param control_val Value of the control condition (e.g., 0).
#' @param covar_vals A named list or single-row data.frame giving one covariate
#'   profile to condition on. It must give a value for every covariate of the
#'   two models, that is, every variable of their formulas, other than the
#'   treatment and the mediator, that is a column of the data they were fitted
#'   to, a factor by one of its levels. The terms of the models are evaluated
#'   on the profile as [stats::predict()] evaluates them on new data, so a term
#'   that depends on the whole sample, such as `I(x - mean(x))`, must be
#'   computed as a column of the data before the models are fitted. Multi-row
#'   input is rejected. To aggregate across individuals, call once per profile
#'   with the same parameter draws and average the draws (see the group
#'   g-computation example).
#' @param treatment_var Character string naming the treatment variable, which
#'   must be a predictor of `mediator_model`.
#' @param mediator_var Character string naming the mediator variable, which
#'   must be the response of `mediator_model` and a predictor of
#'   `outcome_model`.
#' @param n_sim Number of Quasi-Bayesian Monte Carlo simulations, a whole number
#'   of at least 2 (default 10000).
#' @param alpha Significance level for confidence intervals, strictly between 0
#'   and 1 (default 0.05).
#' @param return_draws Logical. If \code{TRUE}, returns the raw Quasi-Bayesian
#'   Monte Carlo simulation draws (default \code{FALSE}).
#'
#' @return A list containing the estimates and asymmetric confidence intervals
#'         for the Natural Indirect Effect (NIE) and the potential outcomes.
#'         If \code{return_draws} is \code{TRUE}, a \code{draws} list is also included.
#'
#' @examples
#' \donttest{
#' # 1. Simulate data
#' set.seed(42)
#' N <- 500
#' treat <- rbinom(N, 1, 0.5)
#' covar <- rnorm(N)
#' med <- 0.5 + 1.2 * treat + 0.3 * covar + rnorm(N, sd = 0.8)
#' logit_p <- -1.0 + 0.5 * treat + 1.5 * med - 0.2 * covar
#' y <- rbinom(N, 1, plogis(logit_p))
#' df <- data.frame(y = y, treat = treat, med = med, covar = covar)
#'
#' # 2. Fit models
#' mod_m <- lm(med ~ treat + covar, data = df)
#' mod_y <- glm(y ~ treat + med + covar, data = df, family = binomial)
#'
#' # ---------------------------------------------------------
#' # Example A: Individual CI (Predicted Probabilities)
#' # ---------------------------------------------------------
#' # Compute for a specific individual profile (covar = 0)
#' res_indiv <- predict_indirect_effect_qb(
#'   outcome_model = mod_y,
#'   mediator_model = mod_m,
#'   covar_vals = data.frame(covar = 0),
#'   treatment_var = "treat",
#'   mediator_var = "med",
#'   return_draws = TRUE
#' )
#' print(res_indiv$NIE)
#'
#' # ---------------------------------------------------------
#' # Example B: Individual CI (Odds Ratio)
#' # ---------------------------------------------------------
#' # Using the same individual simulation draws, calculate the Odds Ratio (OR) distribution
#' odds_11 <- res_indiv$draws$Y_1_M_1 / (1 - res_indiv$draws$Y_1_M_1)
#' odds_10 <- res_indiv$draws$Y_1_M_0 / (1 - res_indiv$draws$Y_1_M_0)
#' OR_NIE <- odds_11 / odds_10
#'
#' cat("Individual OR Estimate:", mean(OR_NIE), "\n")
#' cat("Individual OR 95% CI:", quantile(OR_NIE, c(0.025, 0.975)), "\n")
#'
#' # ---------------------------------------------------------
#' # Example C: Group CI (G-computation across the sample)
#' # ---------------------------------------------------------
#' # To compute the group expected potential outcomes, evaluate the integral for
#' # every individual at the same parameter draws and average them per draw. The
#' # seed is reset before each call so that every call makes the same draws.
#' # Without it each individual would get independent draws, the parameter
#' # uncertainty would average away, and the interval would be far too narrow.
#' n_sim <- 10000
#' group_Y_1_M_1 <- numeric(n_sim)
#' group_Y_1_M_0 <- numeric(n_sim)
#'
#' # Loop over a subset of individuals (first 50) for illustration
#' for (i in 1:50) {
#'   set.seed(2026)
#'   res_i <- predict_indirect_effect_qb(
#'     outcome_model = mod_y,
#'     mediator_model = mod_m,
#'     covar_vals = df[i, , drop = FALSE],
#'     treatment_var = "treat",
#'     mediator_var = "med",
#'     return_draws = TRUE
#'   )
#'   # Accumulate draws
#'   group_Y_1_M_1 <- group_Y_1_M_1 + res_i$draws$Y_1_M_1
#'   group_Y_1_M_0 <- group_Y_1_M_0 + res_i$draws$Y_1_M_0
#' }
#'
#' # Average across the individuals
#' group_Y_1_M_1 <- group_Y_1_M_1 / 50
#' group_Y_1_M_0 <- group_Y_1_M_0 / 50
#' group_NIE <- group_Y_1_M_1 - group_Y_1_M_0
#'
#' cat("Group NIE Estimate:", mean(group_NIE), "\n")
#' cat("Group NIE 95% CI:", quantile(group_NIE, c(0.025, 0.975)), "\n")
#' }
#' @importFrom stats coef vcov quantile delete.response terms model.matrix rchisq
#' @importFrom stats family formula model.frame model.offset sigma
#' @export
predict_indirect_effect_qb <- function(outcome_model, mediator_model,
                                       treat_val = 1, control_val = 0,
                                       covar_vals = list(),
                                       treatment_var = "treat",
                                       mediator_var = "med",
                                       n_sim = 10000,
                                       alpha = 0.05,
                                       return_draws = FALSE) {

  # 1. Quasi-Bayesian Parameter Draws
  #
  # Draws use a Cholesky factor rather than an eigendecomposition. The
  # Cholesky factor of a positive definite matrix is unique (upper triangular
  # with positive diagonal), so a given seed yields the same draws on every
  # BLAS and LAPACK build. MASS::mvrnorm, used here in earlier drafts,
  # factors with eigen(), whose eigenvector signs are not fixed by the matrix,
  # so the same seed produced different (equally valid) draws under a different
  # BLAS and the returned interval moved in its third decimal. The pivoted
  # branch keeps the tolerance of a numerically singular covariance that
  # mvrnorm obtained from its pmax(ev, 0), and is also sign-determinate.
  rmvnorm_chol <- function(n, mu, Sigma) {
    p <- length(mu)
    R <- tryCatch(chol(Sigma), error = function(e) NULL)
    if (is.null(R)) {
      pc <- chol(Sigma, pivot = TRUE)
      R  <- pc[, order(attr(pc, "pivot")), drop = FALSE]
    }
    out <- matrix(stats::rnorm(n * p), nrow = n, ncol = p) %*% R
    out <- sweep(out, 2L, mu, "+")
    dimnames(out) <- list(NULL, names(mu))
    out
  }

  # This routine conditions on a single covariate profile. Multi-row input
  # would be silently reduced to its first row by the model.matrix [1, ]
  # extractions below, so reject it explicitly. To aggregate across
  # individuals, call once per profile and average the draws (see the group
  # g-computation example).
  n_profile <- nrow(as.data.frame(covar_vals))
  if (n_profile > 1L) {
    stop("`covar_vals` must specify a single covariate profile (one row), got ",
         n_profile, " rows. Call once per profile and average the draws to ",
         "aggregate across individuals.")
  }

  # The integral E[plogis(a + b M)] over a normal M is the mean of the outcome
  # only for a logit link and a linear predictor that is linear in M, and the
  # draws below assume a normal mediator with a residual variance. A model
  # outside that description would return a number without meaning, so it is
  # refused here.
  logit_glm <- inherits(outcome_model, "glm") &&
    family(outcome_model)[["family"]] %in% c("binomial", "quasibinomial") &&
    family(outcome_model)[["link"]] == "logit"
  if (!logit_glm) {
    stop("`outcome_model` must be a binomial glm with the logit link.", call. = FALSE)
  }
  gaussian_glm <- inherits(mediator_model, "glm") &&
    family(mediator_model)[["family"]] == "gaussian" &&
    family(mediator_model)[["link"]] == "identity"
  linear_model <- inherits(mediator_model, "lm") && !inherits(mediator_model, "mlm") &&
    (!inherits(mediator_model, "glm") || gaussian_glm)
  if (!linear_model) {
    stop("`mediator_model` must be a linear model fitted by lm(), or by glm() with the ",
         "gaussian family and the identity link.", call. = FALSE)
  }
  # With prior weights the residual variance of the mediator differs between
  # observations, and sigma() is the variance of none of them.
  prior_weights <- stats::weights(mediator_model)
  if (!is.null(prior_weights) && any(prior_weights != 1)) {
    stop("Prior weights are not supported in `mediator_model`.", call. = FALSE)
  }
  has_offset <- function(model) !is.null(model.offset(model.frame(model)))
  if (has_offset(outcome_model) || has_offset(mediator_model)) {
    stop("Offsets are not supported in `outcome_model` or `mediator_model`.", call. = FALSE)
  }
  if (anyNA(coef(outcome_model)) || anyNA(coef(mediator_model))) {
    stop("Aliased coefficients (NA) are not supported. Refit the model without the ",
         "redundant terms.", call. = FALSE)
  }
  if (!is.numeric(n_sim) || length(n_sim) != 1L || !is.finite(n_sim) ||
      n_sim != round(n_sim) || n_sim < 2) {
    stop("`n_sim` must be a single whole number of at least 2.", call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha >= 1) {
    stop("`alpha` must be a single number strictly between 0 and 1.", call. = FALSE)
  }

  # The two names must be those of the models. A name found in neither would
  # be set in the profile without effect, and the indirect effect would come
  # back as exactly zero.
  predictors <- function(model) all.vars(delete.response(terms(model)))
  if (!is.character(treatment_var) || length(treatment_var) != 1L ||
      !treatment_var %in% predictors(mediator_model)) {
    stop("`treatment_var` must name a predictor of `mediator_model`.", call. = FALSE)
  }
  if (!is.character(mediator_var) || length(mediator_var) != 1L ||
      !mediator_var %in% predictors(outcome_model)) {
    stop("`mediator_var` must name a predictor of `outcome_model`.", call. = FALSE)
  }
  if (!identical(formula(mediator_model)[[2L]], as.name(mediator_var))) {
    stop("The response of `mediator_model` must be the mediator `", mediator_var, "`.",
         call. = FALSE)
  }

  # The linear predictor is linear in the mediator exactly when the mediator
  # enters the formula as the variable itself, alone or in an interaction. A
  # test at a few values of the mediator would pass a term such as
  # pmax(med, 0), so the variables of the formula are inspected instead.
  outcome_variables <- as.list(attr(delete.response(terms(outcome_model)), "variables"))[-1L]
  transformed <- Filter(function(variable) {
    mediator_var %in% all.vars(variable) && !identical(variable, as.name(mediator_var))
  }, outcome_variables)
  if (length(transformed) > 0L) {
    stop("`outcome_model` must be linear in the mediator `", mediator_var, "`, which must ",
         "enter the formula as the variable itself. The formula holds ",
         paste(Map(function(variable) paste(deparse(variable), collapse = ""), transformed),
               collapse = ", "), ".", call. = FALSE)
  }

  # Every covariate of the two models must come from the profile. model.frame()
  # would otherwise look a missing one up in the environment of the formula and
  # condition on whatever it found. The covariates of a model are the variables
  # of its formula that are columns of the data it was fitted to, or, for a fit
  # without a data argument, the variables with one value for each row. A
  # constant such as pi is not one.
  covariates <- function(model) {
    variables <- predictors(model)
    env <- environment(formula(model))
    data <- tryCatch(eval(model[["call"]][["data"]], env), error = function(e) NULL)
    if (is.list(data)) return(intersect(variables, names(data)))
    if (is.environment(data)) env <- data
    rows <- nrow(model.frame(model)) + length(model[["na.action"]])
    Filter(function(name) NROW(get0(name, envir = env)) == rows, variables)
  }
  df_base <- as.data.frame(covar_vals)
  if (nrow(df_base) == 0) df_base <- data.frame(placeholder = 1)
  needed <- setdiff(union(covariates(outcome_model), covariates(mediator_model)),
                    c(treatment_var, mediator_var))
  missing_covariates <- setdiff(needed, names(df_base))
  if (length(missing_covariates) > 0L) {
    stop("`covar_vals` gives no value for ", paste(missing_covariates, collapse = ", "), ".",
         call. = FALSE)
  }

  sim_theta <- rmvnorm_chol(n_sim, coef(outcome_model), vcov(outcome_model))
  sim_gamma <- rmvnorm_chol(n_sim, coef(mediator_model), vcov(mediator_model))

  # Simulate the residual variance of the mediator
  s_sq_est <- sigma(mediator_model)^2
  df_resid <- mediator_model[["df.residual"]]
  sim_s_sq <- df_resid * s_sq_est / rchisq(n_sim, df_resid)

  # 2. Build Model Matrices for the requested covariate profile. The factor
  # levels and the contrasts are those of the fit, so a factor can be given by
  # one of its levels.
  design_row <- function(model, data) {
    tt <- delete.response(terms(model))
    frame <- model.frame(tt, data, xlev = model[["xlevels"]])
    model.matrix(tt, frame, contrasts.arg = model[["contrasts"]])[1, ]
  }

  # Predictor matrices for M(treat) and M(control)
  df_M1 <- df_base; df_M1[[treatment_var]] <- treat_val
  df_M0 <- df_base; df_M0[[treatment_var]] <- control_val

  X_M1 <- design_row(mediator_model, df_M1)
  X_M0 <- design_row(mediator_model, df_M0)

  # Predictor matrix for Y(treat) excluding the mediator. The natural indirect
  # effect holds the exposure at treat_val in the outcome model for both terms,
  # so no control-exposure outcome row is needed.
  df_Y1 <- df_base; df_Y1[[treatment_var]] <- treat_val; df_Y1[[mediator_var]] <- 0

  X_Y1 <- design_row(outcome_model, df_Y1)

  # Matrix to extract the 'b' coefficient (the mediator effect on Y)
  df_Y_med1 <- df_Y1; df_Y_med1[[mediator_var]] <- 1
  X_Y_med1 <- design_row(outcome_model, df_Y_med1)
  b_vec <- X_Y_med1 - X_Y1

  # 3. Vectorised certified minimax scale mixture across all n_sim draws.
  # Delegates to the package's certified K = 24 mixture (the default order). The mixture
  # I_hat(eta, v) = sum_i w_i Phi(s_i eta / sqrt(1 + s_i^2 v)) of the stored constants meets
  # |I(eta, v) - I_hat| <= Delta_24, at most 4.795e-20 (minimax_error(24)), and the double
  # returned is within minimax_error(24, rounding = TRUE), at most 5.73e-17, of
  # I(eta, v) = E[Lambda(Y)] (see logistic_normal_integral).
  minimax_phi_vec <- function(eta, v) {
    logistic_normal_integral(eta, v, K = 24L)
  }

  # 4. Compute Linear Predictors across all draws
  mu_1 <- as.numeric(sim_gamma %*% X_M1)
  mu_0 <- as.numeric(sim_gamma %*% X_M0)

  a_1 <- as.numeric(sim_theta %*% X_Y1)
  b   <- as.numeric(sim_theta %*% b_vec)

  # 5. Compute Eta and V for the potential outcomes under Treatment
  # E[Y(1, M(1))]
  eta_11 <- a_1 + b * mu_1
  v_11   <- (b^2) * sim_s_sq

  # E[Y(1, M(0))]
  eta_10 <- a_1 + b * mu_0
  v_10   <- (b^2) * sim_s_sq

  # 6. Evaluate the integral for all n_sim draws in one vectorised call
  Y_1_M_1 <- minimax_phi_vec(eta_11, v_11)
  Y_1_M_0 <- minimax_phi_vec(eta_10, v_10)

  # 7. Compute the Natural Indirect Effect
  NIE <- Y_1_M_1 - Y_1_M_0

  # Extract properly asymmetric confidence intervals
  res <- list(
    NIE = list(
      estimate = mean(NIE),
      ci_lower = unname(quantile(NIE, alpha / 2)),
      ci_upper = unname(quantile(NIE, 1 - alpha / 2))
    ),
    Y_1_M_1 = list(
      estimate = mean(Y_1_M_1),
      ci_lower = unname(quantile(Y_1_M_1, alpha / 2)),
      ci_upper = unname(quantile(Y_1_M_1, 1 - alpha / 2))
    ),
    Y_1_M_0 = list(
      estimate = mean(Y_1_M_0),
      ci_lower = unname(quantile(Y_1_M_0, alpha / 2)),
      ci_upper = unname(quantile(Y_1_M_0, 1 - alpha / 2))
    )
  )

  if (return_draws) {
    res <- `[[<-`(res, "draws", list(
      NIE = NIE,
      Y_1_M_1 = Y_1_M_1,
      Y_1_M_0 = Y_1_M_0
    ))
  }

  return(res)
}
