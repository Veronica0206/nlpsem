test_that("saved fits remain usable with their original OpenMx provenance", {
  # Exercise the original stored version. A backend may emit the documented advisory
  # or may load the fit quietly. Other warnings remain visible to testthat.
  e <- new.env()
  load(system.file("extdata", "getLGCM_examples.RData", package = "nlpsem"), envir = e)
  obj <- e$Math_LGCM_TIC_BLS_f
  before <- serialize(obj, NULL)
  sys.source(system.file("examples", "saved-fit-warnings.R", package = "nlpsem"), envir = environment())
  out <- withCallingHandlers(
    nlpsem:::getLGCM.output(obj@mxOutput, growth_TIC = c("ex1", "ex2"), names = obj@Estimates$Name),
    warning = function(w) if (is_saved_fit_advisory(w)) invokeRestart("muffleWarning")
  )
  expect_equal(out, obj@Estimates)
  expect_identical(serialize(obj, NULL), before)
})

test_that("saved-fit examples show the first version advisory and preserve other warnings", {
  sys.source(system.file("examples", "saved-fit-warnings.R", package = "nlpsem"), envir = environment())
  advisory <- paste0(
    "You are using OpenMx version ", utils::packageVersion("OpenMx"),
    " with a model created by OpenMx version 2.22.11.",
    " This may work fine (fingers crossed), but if you run into ",
    "trouble then please recreate your model with the current version of OpenMx."
  )
  other <- paste("Numerical issue with a model created by OpenMx version 2.22.11.", advisory)
  seen <- character()
  withCallingHandlers({
    with_saved_fit(warning(advisory))
    with_saved_fit({ warning(advisory); warning(other) })
  }, warning = function(w) {
    seen <<- c(seen, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_identical(seen, c(advisory, other))
})
