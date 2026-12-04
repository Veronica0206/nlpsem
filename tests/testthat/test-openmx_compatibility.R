test_that("saved fits remain usable with their original OpenMx provenance", {
  # Unlike .load_extdata(), keep the original version slot. Permit only OpenMx's exact
  # cross-version advisory; numerical or other unexpected warnings still reach testthat.
  e <- new.env()
  load(system.file("extdata", "getLGCM_examples.RData", package = "nlpsem"), envir = e)
  obj <- e$Math_LGCM_TIC_BLS_f
  before <- serialize(obj, NULL)
  current <- utils::packageVersion("OpenMx")
  original <- package_version(obj@mxOutput@.version)
  advisory <- paste0(
    "You are using OpenMx version ", current,
    " with a model created by OpenMx version ", original,
    ". This may work fine (fingers crossed), but if you run into ",
    "trouble then please recreate your model with the current version of OpenMx."
  )
  advisories <- 0L
  allow_advisory <- function(w) {
    if (identical(conditionMessage(w), advisory)) {
      advisories <<- advisories + 1L
      invokeRestart("muffleWarning")
    }
  }
  out <- withCallingHandlers(
    nlpsem:::getLGCM.output(obj@mxOutput, growth_TIC = c("ex1", "ex2"), names = obj@Estimates$Name),
    warning = allow_advisory
  )
  expect_equal(out, obj@Estimates)
  expect_identical(serialize(obj, NULL), before)
  if (current$major != original$major || current$minor != original$minor) {
    expect_gt(advisories, 0L)
  } else {
    expect_equal(advisories, 0L)
  }
  expect_warning(withCallingHandlers(warning("Unrelated numerical warning"), warning = allow_advisory),
                 "^Unrelated numerical warning$")
})
