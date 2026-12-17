library(basecamb)

test_that("cox.zph.mids handles cases correctly", {

  # create data
  data <- data.frame(time = 101:200, status = rep(c(0,1), 50), pred = rep(c(1:9, NA), 10))
  imputed_data <- mice::mice(data, seed = 1)
  cox_mod <- Hmisc::fit.mult.impute(survival::Surv(time, status) ~ pred,
  fitter = rms::cph, xtrans = imputed_data)

  cox.zph.mids(cox_mod, imputed_data, verbose = FALSE)

  # reference computed by hand on the same imputations, so the test does not
  # depend on the imputed values a given mice version draws for this seed
  expected <- vapply(1:imputed_data$m, function(i) {
    d <- mice::complete(imputed_data, i)
    survival::cox.zph(survival::coxph(survival::Surv(time, status) ~ pred, data = d))$table["GLOBAL", "p"]
  }, numeric(1))
  expect_equal(cox.zph.mids(cox_mod, imputed_data, verbose = FALSE), expected)
  expect_message(cox.zph.mids(cox_mod, imputed_data), '0 out of 5 global p-values were smaller than 0.05')
  expect_message(cox.zph.mids(cox_mod, imputed_data, p_level = 0.5), '1 out of 5 global p-values were smaller than 0.5')

  expect_equal(names(cox.zph.mids(cox_mod, imputed_data, global_only = FALSE)), c('imputation', 'pred', 'GLOBAL'))
  expect_equal(dim(cox.zph.mids(cox_mod, imputed_data, global_only = FALSE)), c(5, 3))
  expect_message(cox.zph.mids(cox_mod, imputed_data, global_only = FALSE), '0 out of 5 global p-values were smaller than 0.05')
  expect_message(cox.zph.mids(cox_mod, imputed_data, global_only = FALSE), '0 out of 5 individual p-values were smaller than 0.05')

  expect_warning(cox.zph.mids(cox_mod, imputed_data, p_only = FALSE), 'P_only cannot be FALSE when global_only is TRUE.')

  expect_equal(names(cox.zph.mids(cox_mod, imputed_data, p_only = FALSE, global_only = FALSE)),
               c('imputation', 'pred_p', 'pred_chisq', 'pred_df', 'GLOBAL_p', 'GLOBAL_chisq', 'GLOBAL_df'))
  expect_equal(dim(cox.zph.mids(cox_mod, imputed_data, p_only = FALSE, global_only = FALSE)), c(5,7))
  expect_message(cox.zph.mids(cox_mod, imputed_data, p_only = FALSE, global_only = FALSE),
                 '0 out of 5 global p-values were smaller than 0.05')
  expect_message(cox.zph.mids(cox_mod, imputed_data, p_only = FALSE, global_only = FALSE),
                 '0 out of 5 individual p-values were smaller than 0.05')

  expect_equal(length(cox.zph.mids(cox_mod, imputed_data, return_raw = TRUE)), 5)
  expect_equal(class(cox.zph.mids(cox_mod, imputed_data, return_raw = TRUE)[[1]]), 'cox.zph')

  expect_error(expect_message(cox.zph.mids(cox_mod, imputed_data, verbose = FALSE)))
  expect_error(expect_message(cox.zph.mids(cox_mod, imputed_data, global_only = FALSE, verbose = FALSE)))
  expect_error(expect_message(cox.zph.mids(cox_mod, imputed_data, global_only = FALSE, p_only = FALSE, verbose = FALSE)))

})

test_that("cox.zph.mids uses only cases with observed outcome", {

  set.seed(1)
  data <- data.frame(time = rexp(100, 0.1) + 1, status = rbinom(100, 1, 0.7), pred = rnorm(100))
  data$time[1:8] <- NA     # missing times ...
  data$status[9:12] <- NA  # ... and events are imputed, but not used for the tests
  data$pred[20:40] <- NA
  imputed_data <- mice::mice(data, m = 3, printFlag = FALSE, seed = 1)
  obs <- 13:100
  cox_mod <- fit_mult_impute_obs_outcome(imputed_data, survival::Surv(time, status) ~ pred,
                                         fitter = rms::cph, verbose = FALSE)

  expect_message(cox.zph.mids(cox_mod, imputed_data),
                 "12 case\\(s\\) with missing outcome \\[time, status\\] excluded")

  # same as refitting on the observed cases of each imputation by hand
  expected <- vapply(1:3, function(i) {
    d <- mice::complete(imputed_data, i)[obs, ]
    survival::cox.zph(survival::coxph(survival::Surv(time, status) ~ pred, data = d))$table["GLOBAL", "p"]
  }, numeric(1))
  expect_equal(cox.zph.mids(cox_mod, imputed_data, verbose = FALSE), expected)

  # each test uses the events of the observed cases only
  raw <- cox.zph.mids(cox_mod, imputed_data, return_raw = TRUE, verbose = FALSE)
  expect_equal(nrow(raw[[1]]$y), sum(data$status[obs]))
})

