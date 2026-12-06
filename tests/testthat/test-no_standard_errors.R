# A fit made while the OpenMx option "Standard Errors" is "No" has no parameter
# covariance matrix, so mxSE() cannot build the estimate table or the pointwise
# intervals of a figure. The fitting functions keep the fitted model and
# getFigure() names the cause.
.no_se_example <- local({
  fitted <- NULL
  function(){
    if (!is.null(fitted)) return(fitted)
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
    old_optimizer <- OpenMx::mxOption(NULL, "Default optimizer")
    old_threads <- OpenMx::mxOption(NULL, "Number of Threads")
    old_se <- OpenMx::mxOption(NULL, "Standard Errors")
    on.exit({
      if (had_seed) assign(".Random.seed", seed, envir = .GlobalEnv)
      else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
      OpenMx::mxOption(NULL, "Default optimizer", old_optimizer)
      OpenMx::mxOption(NULL, "Number of Threads", old_threads)
      OpenMx::mxOption(NULL, "Standard Errors", old_se)
    })
    OpenMx::mxOption(NULL, "Default optimizer", "CSOLNP")
    OpenMx::mxOption(NULL, "Number of Threads", 1L)
    OpenMx::mxOption(NULL, "Standard Errors", "No")
    set.seed(5374)
    n <- 120L
    dat <- data.frame(ID = seq_len(n))
    intercept <- rnorm(n, 10, 2)
    slope <- rnorm(n, 1, .3)
    for (j in 1:4){
      dat[[paste0("Time", j)]] <- (j - 1) + runif(n, -.08, .08)
      dat[[paste0("Outcome", j)]] <- intercept + slope * dat[[paste0("Time", j)]] + rnorm(n, 0, .5)
    }
    warned <- character()
    fit <- withCallingHandlers(
      suppressMessages(getLGCM(dat, t_var = "Time", y_var = "Outcome", curveFun = "LIN",
                               intrinsic = FALSE, records = 1:4, paramOut = TRUE)),
      warning = function(w) {
        warned <<- c(warned, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    fitted <<- list(fit = fit, warnings = warned)
    fitted
  }
})

test_that("paramOut = TRUE keeps the fitted model when standard errors are switched off", {
  out <- .no_se_example()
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
  out <- .no_se_example()
  expect_error(getFigure(model = out$fit@mxOutput, sub_Model = "LGCM", y_var = "Outcome", curveFun = "LIN",
                         y_model = "LGCM", t_var = "Time", records = 1:4, xstarts = 0),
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
