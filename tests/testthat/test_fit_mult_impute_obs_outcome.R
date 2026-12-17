library(basecamb)

make_imputed <- function() {
  set.seed(1)
  n <- 100
  data <- data.frame(y = rnorm(n),
                     b = rbinom(n, 1, 0.4),
                     time = rexp(n, 0.1) + 1,
                     status = rbinom(n, 1, 0.7),
                     x = rnorm(n),
                     z = rnorm(n))
  data$y[1:30] <- NA       # 30 missing outcomes
  data$b[1:10] <- NA       # 10 missing outcomes
  data$time[1:5] <- NA     # 5 missing times ...
  data$status[6:12] <- NA  # ... and 7 missing events
  data$x[31:50] <- NA
  mice::mice(data, m = 3, printFlag = FALSE, seed = 1)
}

test_that("only cases with observed outcome are used", {
  imp <- make_imputed()

  mod <- fit_mult_impute_obs_outcome(imp, y ~ x + z, fitter = rms::ols, verbose = FALSE)
  expect_equal(unname(mod$stats["n"]), 70)

  expect_message(fit_mult_impute_obs_outcome(imp, y ~ x + z, fitter = rms::ols),
                 "30 case\\(s\\) with missing outcome \\[y\\] excluded")
})

test_that("both time and event of a Surv() outcome must be observed", {
  imp <- make_imputed()

  mod <- fit_mult_impute_obs_outcome(imp, survival::Surv(time, status) ~ x + z,
                                     fitter = rms::cph, verbose = FALSE)
  expect_equal(unname(mod$stats["Obs"]), 88)
})

test_that("transformed outcomes are matched to their variables", {
  imp <- make_imputed()

  mod <- fit_mult_impute_obs_outcome(imp, log(time) ~ x + z, fitter = rms::ols, verbose = FALSE)
  expect_equal(unname(mod$stats["n"]), 95)
})

test_that("fitter arguments are accepted in ... and in fitargs", {
  imp <- make_imputed()

  mod_dots <- fit_mult_impute_obs_outcome(imp, b ~ x + z, fitter = stats::glm,
                                          family = binomial, verbose = FALSE)
  mod_list <- fit_mult_impute_obs_outcome(imp, b ~ x + z, fitter = stats::glm,
                                          fitargs = list(family = binomial), verbose = FALSE)

  expect_equal(mod_dots$family$family, "binomial")
  expect_equal(coef(mod_dots), coef(mod_list))
  expect_equal(length(mod_dots$y), 90)
  # x and y are always kept
  expect_false(is.null(mod_dots$x))
})

test_that("the returned fit records the user's call and can be updated", {
  imp <- make_imputed()

  mod <- fit_mult_impute_obs_outcome(imp, y ~ x + z, fitter = rms::ols, verbose = FALSE)
  expect_equal(mod$call[[1]], quote(fit_mult_impute_obs_outcome))
  expect_equal(mod$call$formula, quote(y ~ x + z))

  mod_x <- update(mod, . ~ . - z)
  expect_equal(names(coef(mod_x)), c("Intercept", "x"))
})

test_that("arguments of fit.mult.impute() itself are passed on directly", {
  imp <- make_imputed()

  mod <- fit_mult_impute_obs_outcome(imp, y ~ x + z, fitter = rms::ols,
                                     n.impute = 2, verbose = FALSE)
  expect_equal(mod$n.impute, 2)
})

test_that("informative errors", {
  imp <- make_imputed()

  expect_error(fit_mult_impute_obs_outcome(imp, not_there ~ x, fitter = rms::ols),
               "Outcome variable\\(s\\) not found in the imputed data: not_there")
  expect_error(fit_mult_impute_obs_outcome(imp, ~ x, fitter = rms::ols),
               "no left-hand side")
  expect_error(fit_mult_impute_obs_outcome(imp, y ~ x, fitter = rms::ols, list(1)),
               "must be named")
})

test_that("a failing fit on old Hmisc versions names the Hmisc version", {
  imp <- make_imputed()

  # simulate Hmisc < 5.0-1: fitter arguments are then given to fit.mult.impute()
  # directly, which the installed version rejects
  local_mocked_bindings(.hmisc_has_fitargs = function() FALSE)
  expect_error(fit_mult_impute_obs_outcome(imp, b ~ x + z, fitter = stats::glm,
                                           family = binomial, verbose = FALSE),
               "failed with the installed Hmisc .*Hmisc >= 5.0-1")
})
