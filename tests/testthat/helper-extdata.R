# Shared helpers for tests that use the fitted example objects shipped in inst/extdata.

# OpenMx records the version that created a model and warns on every later call made under a
# different major or minor version. The shipped fits keep the version that fitted them
# (inst/extdata/REGENERATED.txt). The tests check what nlpsem computes and prints from these fits,
# which must hold under every supported OpenMx release, so the loaded copies are marked with the
# running version.
.mark_current_openmx <- function(x) {
  if (methods::is(x, "myMxOutput")) {
    x@mxOutput <- .mark_current_openmx(x@mxOutput)
  } else if (methods::is(x, "MxModel")) {
    x@.version <- as.character(utils::packageVersion("OpenMx"))
    x@submodels <- lapply(x@submodels, .mark_current_openmx)
  }
  x
}

.load_extdata <- function(file) {
  path <- system.file("extdata", file, package = "nlpsem")
  testthat::skip_if(path == "", paste(file, "not available"))
  e <- new.env()
  suppressWarnings(load(path, envir = e))
  for (name in ls(e)) assign(name, .mark_current_openmx(get(name, envir = e)), envir = e)
  e
}

.rebaseline_rms <- function() {
  env <- new.env()
  data("RMS_dat", package = "nlpsem", envir = env)
  dat <- env$RMS_dat
  baseT <- dat$T1
  for (j in 1:9) dat[[paste0("T", j)]] <- dat[[paste0("T", j)]] - baseT
  dat
}
