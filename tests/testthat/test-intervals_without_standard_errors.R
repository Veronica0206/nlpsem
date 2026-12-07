test_that("model-based intervals work with an empty estimate table and default p_values", {
  dat <- data.frame(score = seq(-1, 2, length.out = 40))
  model <- OpenMx::mxModel("location", type = "RAM", manifestVars = "score",
    OpenMx::mxPath("one", "score", free = TRUE, values = .4, labels = "center"),
    OpenMx::mxPath("score", arrows = 2, free = FALSE, values = 1),
    OpenMx::mxData(dat, type = "raw"))
  model <- OpenMx::mxOption(model, "Standard Errors", "No")
  model <- OpenMx::mxRun(model, silent = TRUE)
  fit <- methods::new("myMxOutput", mxOutput = model)
  expect_null(model@output[["vcov"]])
  expect_message(printTable(fit), "lacks a usable parameter covariance matrix")

  # Older fits could retain a populated table of zero SEs despite missing uncertainty.
  legacy <- fit
  legacy@Estimates <- data.frame(Name = "center", Estimate = mean(dat$score), SE = 0)
  output <- capture.output(expect_message(printTable(legacy), "lacks a usable parameter covariance matrix"))
  expect_length(output, 0)
  for (ci_type in c("Wald", "all")){
    expect_error(getEstimateStats(model, legacy@Estimates, CI_type = ci_type, rep = 4),
                 "require a usable parameter covariance matrix")
  }
  expect_error(getEstimateStats(model, legacy@Estimates, CI = FALSE),
               "require a usable parameter covariance matrix")
  estimates <- getEstimateStats(model, legacy@Estimates, CI = FALSE, p_values = FALSE)
  expect_equal(estimates@wald["center", "Estimate"], mean(dat$score))
  expect_named(estimates@wald, c("Estimate", "SE"))

  profile <- getEstimateStats(model, fit@Estimates, CI_type = "likelihood")
  expect_identical(rownames(profile@likelihood), "center")
  center <- mean(dat$score)
  expect_equal(profile@likelihood$Estimate, center, tolerance = 1e-5)
  limits <- c(profile@likelihood$lik_lbound, profile@likelihood$lik_ubound)
  expect_lt(limits[1], center)
  expect_gt(limits[2], center)
  # For a normal mean with variance fixed at one, the likelihood-ratio statistic
  # is n * (limit - center)^2. Check each numerical endpoint's implied confidence
  # level to within 0.2 percentage points across OpenMx optimizers.
  coverage <- pchisq(nrow(dat) * (limits - center)^2, df = 1)
  expect_true(all(abs(coverage - .95) < .002))
  expect_equal(nrow(profile@wald), 0L)

  boot <- getEstimateStats(model, CI_type = "bootstrap", rep = 4)
  expect_identical(rownames(boot@bootstrap), "center")
  expect_true(all(is.finite(unlist(boot@bootstrap))))
  expect_equal(attr(boot@bootstrap, "bootstrap_diagnostics")$successful, 4L)
})

test_that("Wald output explains an empty table and ordinary empty fits retain fitting guidance", {
  empty <- data.frame()
  expect_error(getEstimateStats(est_in = empty), "Wald output requires a nonempty")
  expect_error(getEstimateStats(est_in = empty, CI_type = "all", rep = 4),
               "Wald output requires a nonempty")
  expect_error(getEstimateStats(CI = FALSE, CI_type = "bootstrap"),
               "Wald output requires a nonempty")

  model <- .load_extdata("getLGCM_examples.RData")$Math_LGCM_BLS_f@mxOutput
  fit <- methods::new("myMxOutput", mxOutput = model)
  expect_message(printTable(fit), "paramOut = TRUE")
})
