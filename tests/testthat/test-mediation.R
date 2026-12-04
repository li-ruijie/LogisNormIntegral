# predict_indirect_effect_qb: single-profile contract and value ranges.

make_models <- function() {
    set.seed(42)
    N <- 200
    treat <- rbinom(N, 1, 0.5)
    covar <- rnorm(N)
    med <- 0.5 + 1.2 * treat + 0.3 * covar + rnorm(N, sd = 0.8)
    y <- rbinom(N, 1, plogis(-1 + 0.5 * treat + 1.5 * med - 0.2 * covar))
    df <- data.frame(y = y, treat = treat, med = med, covar = covar)
    list(mod_m = lm(med ~ treat + covar, data = df),
         mod_y = glm(y ~ treat + med + covar, data = df, family = binomial))
}

test_that("predict_indirect_effect_qb rejects multi-row covar_vals", {
    m <- make_models()
    expect_error(
        predict_indirect_effect_qb(m[["mod_y"]], m[["mod_m"]],
                                   covar_vals = data.frame(covar = c(0, 1)),
                                   n_sim = 50L),
        "single covariate profile"
    )
})

test_that("predict_indirect_effect_qb runs on a single covariate profile", {
    m <- make_models()
    set.seed(1)
    res <- predict_indirect_effect_qb(m[["mod_y"]], m[["mod_m"]],
                                      covar_vals = data.frame(covar = 0),
                                      n_sim = 400L)
    expect_true(is.finite(res[["NIE"]][["estimate"]]))
    expect_lt(res[["NIE"]][["ci_lower"]], res[["NIE"]][["ci_upper"]])
})

mediation_data <- function() {
    set.seed(6489)
    n <- 300
    d <- data.frame(treat = rbinom(n, 1, 0.5), covar = rnorm(n))
    d[["med"]] <- 0.5 + 1.2 * d[["treat"]] + 0.3 * d[["covar"]] + rnorm(n, sd = 0.8)
    d[["y"]] <- rbinom(n, 1, plogis(-1 + 0.5 * d[["treat"]] + 1.5 * d[["med"]] - 0.2 * d[["covar"]]))
    d[["grp"]] <- factor(sample(c("a", "b", "c"), n, replace = TRUE))
    d[["arm"]] <- factor(ifelse(d[["treat"]] == 1, "T", "C"))
    d
}

test_that("models that the logistic-normal integral does not describe are refused", {
    d <- mediation_data()
    mod_m <- lm(med ~ treat + covar, data = d)
    mod_y <- glm(y ~ treat + med + covar, binomial, data = d)
    profile <- list(covar = 0)
    call <- function(outcome, mediator, ...) {
        predict_indirect_effect_qb(outcome, mediator, covar_vals = profile, n_sim = 50L, ...)
    }
    expect_error(call(glm(y ~ treat + med + covar, binomial(link = "probit"), data = d), mod_m),
                 "logit")
    expect_error(call(lm(y ~ treat + med + covar, data = d), mod_m), "logit")
    expect_error(call(glm(y ~ treat + med + I(med^2) + covar, binomial, data = d), mod_m),
                 "linear in the mediator")
    expect_error(call(glm(y ~ treat + med + offset(covar), binomial, data = d), mod_m), "[Oo]ffset")
    expect_error(call(mod_y, glm(med ~ treat + covar, Gamma(link = "log"), data = within(d, {
        med <- exp(med)
    }))), "mediator_model")
    aliased <- within(d, copy <- covar)
    expect_error(call(glm(y ~ treat + med + covar + copy, binomial, data = aliased), mod_m),
                 "[Aa]liased")
})

test_that("a covariate missing from the profile is an error and not a lookup elsewhere", {
    d <- mediation_data()
    mod_m <- lm(med ~ treat + covar, data = d)
    mod_y <- glm(y ~ treat + med + covar, binomial, data = d)
    covar <- 3
    expect_error(predict_indirect_effect_qb(mod_y, mod_m, covar_vals = list(), n_sim = 50L),
                 "covar")
    expect_identical(covar, 3)
})

test_that("the number of draws and the level are checked", {
    d <- mediation_data()
    mod_m <- lm(med ~ treat + covar, data = d)
    mod_y <- glm(y ~ treat + med + covar, binomial, data = d)
    call <- function(...) predict_indirect_effect_qb(mod_y, mod_m, covar_vals = list(covar = 0), ...)
    expect_error(call(n_sim = 1.5), "n_sim")
    expect_error(call(n_sim = 0), "n_sim")
    expect_error(call(n_sim = 50L, alpha = 2), "alpha")
    expect_error(call(n_sim = 50L, alpha = 0), "alpha")
})

test_that("factor covariates, a factor treatment, and a gaussian glm mediator are supported", {
    d <- mediation_data()
    with_factor <- function() {
        set.seed(1)
        predict_indirect_effect_qb(glm(y ~ treat + med + grp, binomial, data = d),
                                   lm(med ~ treat + grp, data = d),
                                   covar_vals = list(grp = "b"), n_sim = 400L)[["NIE"]]
    }
    by_factor <- with_factor()
    expect_true(is.finite(by_factor[["estimate"]]))
    ## The same profile written with dummy variables gives the same draws.
    dummies <- within(d, {
        grp_b <- as.numeric(grp == "b")
        grp_c <- as.numeric(grp == "c")
    })
    set.seed(1)
    by_dummy <- predict_indirect_effect_qb(
        glm(y ~ treat + med + grp_b + grp_c, binomial, data = dummies),
        lm(med ~ treat + grp_b + grp_c, data = dummies),
        covar_vals = list(grp_b = 1, grp_c = 0), n_sim = 400L)[["NIE"]]
    expect_equal(by_factor, by_dummy, tolerance = 1e-10)

    set.seed(2)
    by_arm <- predict_indirect_effect_qb(glm(y ~ arm + med + covar, binomial, data = d),
                                         lm(med ~ arm + covar, data = d),
                                         treat_val = "T", control_val = "C",
                                         covar_vals = list(covar = 0), treatment_var = "arm",
                                         n_sim = 400L)[["NIE"]]
    set.seed(2)
    by_number <- predict_indirect_effect_qb(glm(y ~ treat + med + covar, binomial, data = d),
                                            lm(med ~ treat + covar, data = d),
                                            covar_vals = list(covar = 0), n_sim = 400L)[["NIE"]]
    expect_equal(by_arm, by_number, tolerance = 1e-10)

    set.seed(3)
    by_lm <- predict_indirect_effect_qb(glm(y ~ treat + med + covar, binomial, data = d),
                                        lm(med ~ treat + covar, data = d),
                                        covar_vals = list(covar = 0), n_sim = 400L)[["NIE"]]
    set.seed(3)
    by_glm <- predict_indirect_effect_qb(glm(y ~ treat + med + covar, binomial, data = d),
                                         glm(med ~ treat + covar, gaussian, data = d),
                                         covar_vals = list(covar = 0), n_sim = 400L)[["NIE"]]
    expect_equal(by_glm, by_lm, tolerance = 1e-10)
})

test_that("the group example draws the parameters once for every individual", {
    d <- mediation_data()
    mod_m <- lm(med ~ treat + covar, data = d)
    mod_y <- glm(y ~ treat + med + covar, binomial, data = d)
    draws <- function(i, seed) {
        if (!is.null(seed)) set.seed(seed)
        predict_indirect_effect_qb(mod_y, mod_m, covar_vals = d[i, , drop = FALSE], n_sim = 2000L,
                                   return_draws = TRUE)[["draws"]][["NIE"]]
    }
    shared <- Reduce(`+`, Map(draws, 1:20, 2026)) / 20
    set.seed(2026)
    separate <- Reduce(`+`, Map(draws, 1:20, list(NULL))) / 20
    ## Independent draws for each individual average the parameter uncertainty away.
    expect_gt(diff(quantile(shared, c(0.025, 0.975))), 2 * diff(quantile(separate, c(0.025, 0.975))))
})

test_that("a term that is not linear in the mediator is refused whatever its values at 0, 1, and 2", {
    d <- mediation_data()
    mod_m <- lm(med ~ treat + covar, data = d)
    call <- function(outcome) {
        predict_indirect_effect_qb(outcome, mod_m, covar_vals = list(covar = 0), n_sim = 50L)
    }
    expect_error(call(glm(y ~ treat + pmax(med, 0) + covar, binomial, data = d)),
                 "linear in the mediator")
    expect_error(call(glm(y ~ treat + abs(med) + covar, binomial, data = d)), "linear in the mediator")
    expect_error(call(glm(y ~ treat + med + sin(pi * med) + covar, binomial, data = d)),
                 "linear in the mediator")
    ## The mediator itself in an interaction stays linear.
    interaction <- call(glm(y ~ treat * med + covar, binomial, data = d))
    expect_true(is.finite(interaction[["NIE"]][["estimate"]]))
})

test_that("a constant in a formula is not taken for a covariate", {
    d <- mediation_data()
    d[["month"]] <- rep_len(1:12, nrow(d))
    centre <- 0.25
    mod_m <- lm(med ~ treat, data = d)
    mod_y <- glm(y ~ treat + med + sin(2 * pi * month / 12) + I(covar - centre), binomial, data = d)
    res <- predict_indirect_effect_qb(mod_y, mod_m, covar_vals = list(month = 3, covar = 0),
                                      n_sim = 50L)
    expect_true(is.finite(res[["NIE"]][["estimate"]]))
    expect_error(predict_indirect_effect_qb(mod_y, mod_m, covar_vals = list(month = 3), n_sim = 50L),
                 "no value for covar")
})

test_that("a variable name that the models do not hold is refused", {
    d <- mediation_data()
    mod_m <- lm(med ~ treat + covar, data = d)
    mod_y <- glm(y ~ treat + med + covar, binomial, data = d)
    row <- d[1, , drop = FALSE]
    expect_error(predict_indirect_effect_qb(mod_y, mod_m, covar_vals = row, n_sim = 50L,
                                            mediator_var = "Med"), "mediator_var")
    expect_error(predict_indirect_effect_qb(mod_y, mod_m, covar_vals = row, n_sim = 50L,
                                            treatment_var = "Treat"), "treatment_var")
    ## The mediator of the outcome model must be the response of the mediator model.
    expect_error(predict_indirect_effect_qb(mod_y, lm(covar ~ treat, data = d), covar_vals = row,
                                            n_sim = 50L), "response")
})

test_that("a weighted mediator model is refused", {
    d <- mediation_data()
    mod_y <- glm(y ~ treat + med + covar, binomial, data = d)
    d[["w"]] <- rep(c(1, 3), length.out = nrow(d))
    call <- function(mediator) {
        predict_indirect_effect_qb(mod_y, mediator, covar_vals = list(covar = 0), n_sim = 50L)
    }
    ## The residual variance of the mediator then differs between observations, and sigma() is
    ## not the variance of any of them.
    expect_error(call(lm(med ~ treat + covar, data = d, weights = w)), "weights")
    expect_error(call(glm(med ~ treat + covar, gaussian, data = d, weights = w)), "weights")
})
