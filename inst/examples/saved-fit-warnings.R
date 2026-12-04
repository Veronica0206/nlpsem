# Only the version advisory for the shipped OpenMx 2.22.11 fits is expected.
is_saved_fit_advisory <- local({
  expected <- paste0(
    "You are using OpenMx version ", utils::packageVersion("OpenMx"),
    " with a model created by OpenMx version 2.22.11.",
    " This may work fine (fingers crossed), but if you run into ",
    "trouble then please recreate your model with the current version of OpenMx."
  )
  function(x) inherits(x, "warning") && identical(conditionMessage(x), expected)
})

# Source this file once per help example so the reader sees the advisory once.
with_saved_fit <- local({
  seen <- FALSE
  function(expr) withCallingHandlers(expr, warning = function(w) {
    if (is_saved_fit_advisory(w)) {
      if (seen) invokeRestart("muffleWarning")
      seen <<- TRUE
    }
  })
})
