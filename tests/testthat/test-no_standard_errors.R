.uncertainty_example <- function(optimizer = "CSOLNP", standard_errors = "No", hessian = "Yes") {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv) else NULL
  settings <- list("Default optimizer" = optimizer, "Standard Errors" = standard_errors,
                   "Calculate Hessian" = hessian, "Number of Threads" = 1L)
  old <- lapply(names(settings), function(key) OpenMx::mxOption(NULL, key))
  on.exit({
    for (i in seq_along(old)) OpenMx::mxOption(NULL, names(settings)[i], old[[i]])
    if (had_seed) assign(".Random.seed", seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  })
  for (key in names(settings)) OpenMx::mxOption(NULL, key, settings[[key]])
  dat <- getSimData(n = 160, nT = 5, jitter = 0.1, sub_Model = "LGCM",
                    curveFun = "LIN", y_var = "Outcome", seed = 136)
  warnings <- character()
  fit <- withCallingHandlers(
    suppressMessages(getLGCM(dat, t_var = "T", y_var = "Outcome", curveFun = "LIN",
                             intrinsic = FALSE, records = 1:5, paramOut = TRUE)),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(fit = fit, warnings = warnings)
}

test_that("paramOut = TRUE keeps the fitted model when standard errors are switched off", {
  out <- .uncertainty_example()
  expect_s4_class(out$fit, "myMxOutput")
  expect_null(out$fit@mxOutput@output[["vcov"]])
  expect_true(is.finite(out$fit@mxOutput@output$Minus2LogLikelihood))
  expect_length(OpenMx::omxGetParameters(out$fit@mxOutput), 6)
  # The table is left out, and one warning says why
  expect_equal(nrow(out$fit@Estimates), 0)
  expect_equal(sum(grepl("estimate table requested with 'paramOut = TRUE' was not built",
                         out$warnings, fixed = TRUE)), 1)
  expect_equal(getDiagnostics(out$fit)$standard_errors$status, "unavailable")
})

test_that("getFigure names the missing standard errors", {
  out <- .uncertainty_example()
  expect_error(getFigure(model = out$fit@mxOutput, sub_Model = "LGCM", y_var = "Outcome", curveFun = "LIN",
                         y_model = "LGCM", t_var = "T", records = 1:5, xstarts = 0),
               "needs the standard errors of the fitted model")
  expect_error(plot(out$fit, draw = FALSE), "needs the standard errors of the fitted model")
})

test_that("fits with standard errors pass the check silently", {
  eL <- .load_extdata("getLGCM_examples.RData")
  for (name in ls(eL)) {
    model <- get(name, envir = eL)
    if (methods::is(model, "myMxOutput")) model <- model@mxOutput
    if (!methods::is(model, "MxModel")) next
    expect_false(nlpsem:::.lacks_parameter_cov(model))
    expect_silent(available <- nlpsem:::.estimates_available(model))
    expect_true(available)
  }
})

test_that("confidence intervals use the covariance stored by the optimizer", {
  for (optimizer in c("SLSQP", "CSOLNP")) {
    out <- .uncertainty_example(optimizer, standard_errors = "Yes", hessian = "No")
    model <- out$fit@mxOutput
    expect_equal(model@output$status$code, 0L)
    expect_length(coef(out$fit), 6L)
    covariance <- model@output[["vcov"]]
    if (is.null(covariance) || !any(diag(covariance) > 0, na.rm = TRUE)) {
      expect_equal(nrow(out$fit@Estimates), 0L)
      expect_equal(sum(grepl("estimate table requested", out$warnings, fixed = TRUE)), 1L)
      expect_error(plot(out$fit, draw = FALSE), "lacks usable parameter covariance")
    } else {
      expect_equal(nrow(out$fit@Estimates), 6L)
      expect_true(all(is.finite(out$fit@Estimates$SE)))
      p <- plot(out$fit, draw = FALSE)@figures[[1]][[1]]$data
      expect_gt(nrow(p), 1L)
      expect_true(all(is.finite(p$Y_hat_u) & p$Y_hat_u > p$Y_hat_l))
    }
  }
})

test_that("all-zero covariance is unusable and a missing variance can be local", {
  fitted <- .load_extdata("getLGCM_examples.RData")$Math_LGCM_TIC_BLS_f@mxOutput
  incomplete <- fitted
  residual <- match("Y_residuals", names(fitted@output$estimate))
  expect_false(is.na(residual))
  incomplete@output$standardErrors[residual, 1] <- NA_real_
  incomplete@output$vcov[residual, ] <- 0
  incomplete@output$vcov[, residual] <- 0
  expect_false(nlpsem:::.lacks_parameter_cov(incomplete))
  fitted@output$vcov[] <- 0
  fitted@output$standardErrors[] <- NA_real_
  expect_true(nlpsem:::.lacks_parameter_cov(fitted))
  expect_warning(ok <- nlpsem:::.estimates_available(fitted), "table requested")
  expect_false(ok)
  expect_error(getFigure(fitted, sub_Model = "LGCM", y_var = "Y", curveFun = "LIN",
                         y_model = "LGCM", t_var = "T", records = 1:5, xstarts = 0),
               "lacks usable parameter covariance")
})
