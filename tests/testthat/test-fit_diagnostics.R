.diagnostics_example <- local({
  fitted <- NULL
  function() {
    if (!is.null(fitted)) return(fitted)
    old_optimizer <- OpenMx::mxOption(NULL, "Default optimizer")
    old_threads <- OpenMx::mxOption(NULL, "Number of Threads")
    on.exit({
      OpenMx::mxOption(NULL, "Default optimizer", old_optimizer)
      OpenMx::mxOption(NULL, "Number of Threads", old_threads)
    })
    OpenMx::mxOption(NULL, "Default optimizer", "CSOLNP")
    OpenMx::mxOption(NULL, "Number of Threads", 1L)
    # Deterministic Gaussian quantiles provide a well-conditioned small real fit.
    dat <- data.frame(Y = stats::qnorm((seq_len(80) - .5) / 80))
    model <- OpenMx::mxModel("diagnosticExample", type = "RAM", manifestVars = "Y", latentVars = "F",
      OpenMx::mxPath("F", "Y", arrows = 1, free = FALSE, values = 1),
      OpenMx::mxPath("F", arrows = 2, free = TRUE, values = .8, labels = "variance"),
      OpenMx::mxPath("Y", arrows = 2, free = FALSE, values = .1),
      OpenMx::mxPath("one", "F", free = TRUE, values = 0, labels = "mean"),
      OpenMx::mxData(dat, type = "raw"))
    fitted <<- suppressMessages(OpenMx::mxRun(model, silent = TRUE))
    fitted
  }
})

test_that("diagnostics distinguish numerical checks from fit acceptance without mutation", {
  model <- .diagnostics_example()
  before <- serialize(model, NULL)
  diagnostics <- getDiagnostics(model)
  expect_true(diagnostics$optimizer$status_zero)
  expect_true(diagnostics$optimizer$finite_likelihood)
  expect_true(all(diagnostics$covariance$status == "positive_definite"))
  expect_identical(diagnostics$hessian$status, "positive_definite")
  expect_identical(diagnostics$standard_errors$status, "no_issues_detected")
  expect_length(diagnostics$issues, 0L)
  expect_identical(diagnostics$repeated_starts, "not_assessed")
  expect_identical(diagnostics$component_sizes$status, "not_applicable")
  expect_identical(serialize(model, NULL), before)
  wrapped <- methods::new("myMxOutput", mxOutput = model, Estimates = data.frame())
  expect_identical(getDiagnostics(wrapped), diagnostics)
})

test_that("status zero does not hide inadmissible shipped latent covariances", {
  # The shipped multiple-group random-knot example reaches status 0 with positive variances but an
  # indefinite growth-factor covariance matrix in group 1.
  examples <- .load_extdata("getMGroup_examples.RData")
  output <- getDiagnostics(examples$MGroup_Math_BLS_LGCM_f)
  expect_true(output$optimizer$status_zero)
  latent <- subset(output$covariance, block == "Latent disturbances")
  expect_true(all(latent$minimum_variance > 0))
  expect_identical(latent$status[grepl("Class1", latent$model)], "indefinite")
  expect_identical(latent$status[grepl("Class2", latent$model)], "positive_definite")
  original <- subset(output$covariance, matrix == "c1Y_psi0")
  expect_equal(original$minimum_eigenvalue, -0.005265433, tolerance = 1e-5)
  expect_true(any(grepl("Covariance problem", output$issues, fixed = TRUE)))
  # The change-from-baseline TVC example, inadmissible in its 1.0.0.9000 fit, now passes.
  expect_identical(getDiagnostics(.load_extdata("getTVCmodel_examples.RData")$Math_TVCchgBL_BLS_r)$issues, character(0))
})

test_that("covariance diagnostics are scale-aware and allow deterministic zero disturbances", {
  valid <- matrix(c(4, 1, 1, 9), 2)
  scaling <- diag(c(.00001, 10000))
  a <- nlpsem:::.diagnostic_matrix(valid, 1e-8)
  b <- nlpsem:::.diagnostic_matrix(scaling %*% valid %*% scaling, 1e-8)
  expect_identical(a$status, b$status)
  expect_equal(a$scaled_minimum_eigenvalue, b$scaled_minimum_eigenvalue)
  invalid <- matrix(c(1, 2, 2, 1), 2)
  expect_identical(nlpsem:::.diagnostic_matrix(invalid, 1e-8)$status, "indefinite")
  expect_identical(nlpsem:::.diagnostic_matrix(scaling %*% invalid %*% scaling, 1e-8)$status, "indefinite")
  zeros <- nlpsem:::.diagnostic_matrix(diag(c(1, 0)), 1e-8)
  expect_identical(zeros$status, "near_boundary")
  expect_identical(zeros$negative_diagonals, "")
  expect_identical(nlpsem:::.diagnostic_matrix(matrix(0, 2, 2), 1e-8)$status, "near_boundary")
  expect_identical(nlpsem:::.diagnostic_matrix(matrix(c(1, 1, 1, 0), 2), 1e-8)$status, "indefinite")
  expect_identical(nlpsem:::.diagnostic_matrix(matrix(c(1, 0, 2, 1), 2), 1e-8)$status, "not_symmetric")
})

test_that("missing or invalid information remains explicit", {
  model <- .diagnostics_example()
  model@output <- list()
  output <- getDiagnostics(model)
  expect_true(is.na(output$optimizer$status))
  expect_true(all(output$covariance$status == "unavailable"))
  expect_identical(output$hessian$status, "unavailable")
  expect_identical(output$standard_errors$status, "unavailable")
  model <- .diagnostics_example()
  model@output$status$code <- 6L
  model@output$standardErrors[1, 1] <- NA_real_
  model@output$calculatedHessian <- diag(c(1, -1))
  model@output$infoDefinite <- FALSE
  output <- getDiagnostics(model)
  expect_false(output$optimizer$status_zero)
  expect_identical(output$standard_errors$status, "issues_detected")
  expect_false(output$hessian$openmx_info_definite)
  expect_true(any(grepl("Hessian", output$issues)))
  expect_true(any(grepl("Standard errors", output$issues)))
  unsupported <- OpenMx::mxModel("unsupported")
  expect_identical(getDiagnostics(unsupported)$covariance$status, "unavailable")
  expect_error(getDiagnostics(NULL), "myMxOutput or MxModel")
  for (tol in list(NA, NaN, Inf, 0, -1, 1, c(.1, .2), "tiny")) {
    expect_error(getDiagnostics(model, tolerance = tol), "tolerance")
  }
})

test_that("row-dependent covariances are not assessed from cached values", {
  model <- .diagnostics_example()
  model@matrices$S@labels[1, 1] <- "data.rowVariance"
  output <- getDiagnostics(model)
  expect_identical(output$covariance$status, "unavailable")
  expect_match(output$covariance$detail, "row-specific")
  model <- .diagnostics_example()
  model <- OpenMx::mxModel(model,
    OpenMx::mxMatrix("Full", 1, 1, labels = "data.rowVariance", name = "rowCovariance"),
    OpenMx::mxAlgebra(rowCovariance, name = "dependent"),
    OpenMx::mxAlgebra(dependent, name = "Y_psi0"))
  # Test transitive algebra dependency detection independently of refitting.
  expect_true(nlpsem:::.diagnostic_has_definition_variables(model, "Y_psi0"))
  expect_false(nlpsem:::.diagnostic_has_definition_variables(model, "S"))
})

test_that("jointly fitted children and mixture component sizes are inspected", {
  examples <- .load_extdata("getMIX_examples.RData")
  output <- getDiagnostics(examples$Math_BLS_LGCM3)
  expect_equal(length(unique(output$covariance$model)), 3L)
  expect_true(any(grepl("Class3", output$covariance$model)))
  sizes <- output$component_sizes$table
  expect_equal(nrow(sizes), 3L)
  expect_equal(sum(sizes$assigned_n), 500)
  expect_equal(sum(sizes$posterior_n), 500, tolerance = 1e-10)
  expect_equal(sum(sizes$assigned_proportion), 1)
  covariate <- getDiagnostics(examples$RM_BLS_PLGCM3)
  expect_identical(covariate$component_sizes$status, "available")
  expect_equal(sum(covariate$component_sizes$table$posterior_n), 500, tolerance = 1e-10)
  group <- OpenMx::mxModel("joint", OpenMx::mxRename(.diagnostics_example(), "First"),
                           OpenMx::mxRename(.diagnostics_example(), "Second"),
                           OpenMx::mxFitFunctionMultigroup(c("First", "Second")))
  group@output <- .diagnostics_example()@output
  group@submodels$Second@matrices$S@values["F", "F"] <- -1
  output <- getDiagnostics(group)
  expect_equal(length(unique(output$covariance$model)), 2L)
  expect_true(any(grepl("Second", output$covariance$model[output$covariance$status == "negative_variance"])))
  expect_identical(output$component_sizes$status, "not_applicable")
})

test_that("a nested model outside the fitted objective is not read as estimates", {
  dat <- data.frame(Y = stats::qnorm((seq_len(80) - .5) / 80))
  ram <- function(name, free, variance, variable = "Y") OpenMx::mxModel(name, type = "RAM", manifestVars = variable,
    OpenMx::mxPath(variable, arrows = 2, free = free, values = variance, labels = if (free) paste0(name, "_variance") else NA),
    OpenMx::mxPath("one", variable, free = free, values = 0, labels = if (free) paste0(name, "_mean") else NA),
    OpenMx::mxData(stats::setNames(dat, variable), type = "raw"))
  run <- function(model) suppressMessages(OpenMx::mxRun(model, silent = TRUE))
  alone <- run(ram("parent", TRUE, 1))
  # A nested model with a fixed negative variance that nothing names
  nested <- run(OpenMx::mxModel(ram("parent", TRUE, 1), ram("spare", FALSE, -5)))
  expect_equal(nested@output$status$code, 0)
  expect_equal(nested@output$Minus2LogLikelihood, alone@output$Minus2LogLikelihood)
  output <- getDiagnostics(nested)
  expect_length(output$issues, 0L)
  expect_identical(output$issues, getDiagnostics(alone)$issues)
  spare <- output$covariance[output$covariance$model == "parent/spare", ]
  expect_identical(spare$status, "unavailable")
  expect_match(spare$detail, "Takes no part in the fitted objective")
  expect_identical(output$covariance[output$covariance$model == "parent", ],
                   getDiagnostics(alone)$covariance)

  # The same nested model, named by an algebra or by a matrix that the fit function does not use: the fit
  # is the same fit, and the nested model stays outside it.
  reporting <- run(OpenMx::mxModel(ram("parent", TRUE, 1), ram("spare", FALSE, -5),
                                   OpenMx::mxAlgebra(spare.S, name = "report_only")))
  copying <- run(OpenMx::mxModel(ram("parent", TRUE, 1), ram("spare", FALSE, -5),
    OpenMx::mxMatrix("Full", 1, 1, free = FALSE, values = 0, labels = "spare.S[1,1]", name = "report_copy")))
  for (unused in list(reporting, copying)) {
    expect_equal(unused@output$status$code, 0)
    expect_equal(unused@output$Minus2LogLikelihood, alone@output$Minus2LogLikelihood)
    expect_equal(OpenMx::omxGetParameters(unused), OpenMx::omxGetParameters(alone))
    output <- getDiagnostics(unused)
    expect_length(output$issues, 0L)
    spare <- output$covariance[output$covariance$model == "parent/spare", ]
    expect_identical(spare$status, "unavailable")
    expect_match(spare$detail, "Takes no part in the fitted objective")
    expect_identical(output$covariance[output$covariance$model == "parent", ],
                     getDiagnostics(alone)$covariance)
  }

  # An observed variable may carry the name of the nested model. After the fit the expectation keeps that
  # name among the columns that it read, and the name of a variable names no model.
  normal <- OpenMx::mxModel("parent",
    OpenMx::mxMatrix("Symm", 1, 1, free = TRUE, values = 1, labels = "parent_variance", name = "covariance"),
    OpenMx::mxMatrix("Full", 1, 1, free = TRUE, values = 0, labels = "parent_mean", name = "means"),
    OpenMx::mxExpectationNormal("covariance", "means", dimnames = "spare"), OpenMx::mxFitFunctionML(),
    OpenMx::mxData(stats::setNames(dat, "spare"), type = "raw"))
  for (parent in list(ram("parent", TRUE, 1, variable = "spare"), normal)) {
    namesake <- run(OpenMx::mxModel(parent, ram("spare", FALSE, -5)))
    expect_equal(namesake@output$status$code, 0)
    expect_equal(namesake@output$Minus2LogLikelihood, alone@output$Minus2LogLikelihood)
    expect_equal(OpenMx::omxGetParameters(namesake), OpenMx::omxGetParameters(alone))
    output <- getDiagnostics(namesake)
    expect_length(output$issues, 0L)
    spare <- output$covariance[output$covariance$model == "parent/spare", ]
    expect_identical(spare$status, "unavailable")
    expect_match(spare$detail, "Takes no part in the fitted objective")
  }

  # Use is kept for each object. The objective of this model is the fit function of its nested model, so
  # the model's own expectation and the fixed negative variance in its S take no part in the fit.
  aggregate <- run(OpenMx::mxModel("aggregate", ram("Active", TRUE, 1),
    OpenMx::mxAlgebra(Active.fitfunction, name = "total"), OpenMx::mxFitFunctionAlgebra("total"),
    OpenMx::mxMatrix("Zero", 1, 1, name = "A"), OpenMx::mxMatrix("Symm", 1, 1, free = FALSE, values = -1, name = "S"),
    OpenMx::mxMatrix("Iden", 1, 1, name = "F"), OpenMx::mxMatrix("Zero", 1, 1, name = "M"),
    OpenMx::mxExpectationRAM("A", "S", "F", "M", dimnames = "Y"), OpenMx::mxData(dat, type = "raw")))
  expect_equal(aggregate@output$status$code, 0)
  expect_equal(aggregate@output$Minus2LogLikelihood, alone@output$Minus2LogLikelihood)
  expect_equal(unname(OpenMx::omxGetParameters(aggregate)), unname(OpenMx::omxGetParameters(alone)))
  output <- getDiagnostics(aggregate)
  expect_length(output$issues, 0L)
  own <- output$covariance[output$covariance$model == "aggregate", ]
  expect_identical(own$status, "unavailable")
  expect_match(own$detail, "Takes no part in the fitted objective")
  expect_setequal(output$covariance$status[output$covariance$model == "aggregate/Active"], "positive_definite")

  # A cached covariance algebra is calculated after the fit. It is read when it draws on the fit, and not
  # when it draws on the nested model that the fit left out.
  cached <- run(OpenMx::mxModel(ram("parent", TRUE, 1), ram("spare", FALSE, -5),
                                OpenMx::mxAlgebra(S * 1, name = "own_psi0"),
                                OpenMx::mxAlgebra(spare.S * 1, name = "outside_psi0")))
  expect_equal(cached@output$Minus2LogLikelihood, alone@output$Minus2LogLikelihood)
  expect_equal(unname(cached@algebras$outside_psi0@result), matrix(-5))
  output <- getDiagnostics(cached)
  expect_length(output$issues, 0L)
  expect_identical(output$covariance$status[output$covariance$matrix %in% "own_psi0"], "positive_definite")
  outside <- output$covariance[output$covariance$matrix %in% "outside_psi0", ]
  expect_identical(outside$status, "unavailable")
  expect_match(outside$detail, "Takes no part in the fitted objective")

  # A scalar label names the value of the matrix entries that carry it. A cached algebra that reads the
  # fixed variance of the unused model through its label reads the same value as one that names the matrix.
  labelled <- ram("spare", FALSE, -5)
  labelled@matrices$S@labels["Y", "Y"] <- "unused_variance"
  by_label <- list(
    run(OpenMx::mxModel(ram("parent", TRUE, 1), labelled, OpenMx::mxAlgebra(unused_variance * 1, name = "report_psi0"))),
    run(OpenMx::mxModel(ram("parent", TRUE, 1), labelled, OpenMx::mxAlgebra(unused_variance * 1, name = "through"),
                        OpenMx::mxAlgebra(through * 1, name = "report_psi0"))),
    run(OpenMx::mxModel(ram("parent", TRUE, 1), labelled,
      OpenMx::mxMatrix("Full", 1, 1, free = FALSE, values = -5, labels = "unused_variance", name = "helper"),
      OpenMx::mxAlgebra(helper * 1, name = "report_psi0"))))
  for (outside in by_label) {
    expect_equal(outside@output$status$code, 0)
    expect_equal(outside@output$Minus2LogLikelihood, alone@output$Minus2LogLikelihood)
    expect_equal(OpenMx::omxGetParameters(outside), OpenMx::omxGetParameters(alone))
    expect_equal(unname(outside@algebras$report_psi0@result), matrix(-5))
    output <- getDiagnostics(outside)
    expect_length(output$issues, 0L)
    report <- output$covariance[output$covariance$matrix %in% "report_psi0", ]
    expect_identical(report$status, "unavailable")
    expect_match(report$detail, "Takes no part in the fitted objective")
  }
  # The label of a fitted value is read: the parent's own variance, also when the unused model shares it.
  sharing <- ram("spare", FALSE, 1)
  sharing@matrices$S@free["Y", "Y"] <- TRUE
  sharing@matrices$S@labels["Y", "Y"] <- "parent_variance"
  own_label <- list(
    run(OpenMx::mxModel(ram("parent", TRUE, 1), OpenMx::mxAlgebra(parent_variance * 1, name = "report_psi0"))),
    run(OpenMx::mxModel(ram("parent", TRUE, 1), sharing, OpenMx::mxAlgebra(parent_variance * 1, name = "report_psi0"))),
    run(OpenMx::mxModel(ram("parent", TRUE, 1), OpenMx::mxAlgebra(-1 * parent_variance, name = "report_psi0"))))
  for (inside in own_label) {
    expect_equal(inside@output$Minus2LogLikelihood, alone@output$Minus2LogLikelihood)
    expect_equal(unname(OpenMx::omxGetParameters(inside)["parent_variance"]),
                 unname(OpenMx::omxGetParameters(alone)["parent_variance"]))
  }
  status <- function(model) {
    output <- getDiagnostics(model)
    output$covariance$status[output$covariance$matrix %in% "report_psi0"]
  }
  expect_identical(vapply(own_label, status, ""), c("positive_definite", "positive_definite", "negative_variance"))
  expect_length(getDiagnostics(own_label[[2L]])$issues, 0L)
  expect_match(getDiagnostics(own_label[[3L]])$issues, "parent/report_psi0", fixed = TRUE)

  # A child that the objective names is still read, and one that it does not name is not.
  first <- OpenMx::mxRename(.diagnostics_example(), "First")
  second <- OpenMx::mxRename(.diagnostics_example(), "Second")
  second@matrices$S@values["F", "F"] <- -1
  stored <- function(...) {
    model <- OpenMx::mxModel("joint", first, second, ...)
    model@output <- .diagnostics_example()@output
    model
  }
  flags_second <- function(model) any(grepl("joint/Second", getDiagnostics(model)$issues, fixed = TRUE))
  expect_true(flags_second(stored(OpenMx::mxFitFunctionMultigroup(c("First", "Second")))))
  expect_true(flags_second(stored(OpenMx::mxAlgebra(First.fitfunction + Second.fitfunction, name = "total"),
                                  OpenMx::mxFitFunctionAlgebra("total"))))
  expect_false(flags_second(stored(OpenMx::mxFitFunctionMultigroup("First"))))
  expect_false(flags_second(stored()))
  # A matrix that copies a value of the second child brings the child in when the objective uses the
  # matrix, and not when the matrix is only stored.
  copy <- OpenMx::mxMatrix("Full", 1, 1, free = FALSE, values = 0, labels = "Second.S[1,1]", name = "copy")
  expect_true(flags_second(stored(copy, OpenMx::mxAlgebra(First.fitfunction + copy, name = "total"),
                                  OpenMx::mxFitFunctionAlgebra("total"))))
  expect_false(flags_second(stored(copy, OpenMx::mxAlgebra(First.fitfunction * 1, name = "total"),
                                   OpenMx::mxFitFunctionAlgebra("total"))))
  expect_false(flags_second(stored(OpenMx::mxAlgebra(Second.S * 2, name = "report"),
                                   OpenMx::mxFitFunctionMultigroup("First"))))

  # An independent nested model is optimized on its own: it is read as a fit of its own.
  side <- run(OpenMx::mxModel(ram("parent", TRUE, 1), OpenMx::mxModel(ram("side", TRUE, 1), independent = TRUE)))
  expect_equal(side$side@output$status$code, 0)
  checked <- getDiagnostics(side)$covariance
  expect_setequal(checked$status[checked$model == "parent/side"], "positive_definite")
  side@submodels$side@matrices$S@values["Y", "Y"] <- -1
  expect_true(any(grepl("parent/side", getDiagnostics(side)$issues, fixed = TRUE)))
})

test_that("the objects of the fitted objective are found from what the fit function uses", {
  leaf <- function(name) OpenMx::mxModel(name, type = "RAM", manifestVars = "Y",
                                         OpenMx::mxPath("Y", arrows = 2, free = FALSE, values = 1))
  objects <- function(...) nlpsem:::.diagnostic_fitted_objects(OpenMx::mxModel("top", leaf("G1"), leaf("G2"), ...))
  models <- function(model) unique(sub("[.].*$", "", nlpsem:::.diagnostic_fitted_objects(model)))
  reached <- function(...) models(OpenMx::mxModel("top", leaf("G1"), leaf("G2"), ...))
  expect_identical(reached(), "top")
  expect_setequal(reached(OpenMx::mxFitFunctionMultigroup(c("G1", "G2"))), c("top", "G1", "G2"))
  expect_setequal(reached(OpenMx::mxFitFunctionMultigroup("G1.fitfunction")), c("top", "G1"))
  expect_setequal(reached(OpenMx::mxMatrix("Full", 2, 1, values = 1, name = "w"),
                          OpenMx::mxExpectationMixture(c("G1", "G2"), weights = "w", scale = "softmax"),
                          OpenMx::mxFitFunctionML()), c("top", "G1", "G2"))
  expect_setequal(reached(OpenMx::mxAlgebra(G2.fitfunction * 1, name = "total"),
                          OpenMx::mxFitFunctionAlgebra("total")), c("top", "G2"))
  expect_setequal(reached(OpenMx::mxAlgebra(G2.objective * 1, name = "total"),
                          OpenMx::mxFitFunctionAlgebra("total")), c("top", "G2"))
  # An algebra or a matrix that the fit function does not use brings no model in, whatever it names.
  copy <- OpenMx::mxMatrix("Full", 1, 1, labels = "G2.S[1,1]", name = "copy")
  expect_identical(reached(copy), "top")
  expect_identical(reached(OpenMx::mxAlgebra(G2.S * 2, name = "report")), "top")
  expect_setequal(reached(copy, OpenMx::mxAlgebra(G2.S * 2, name = "report"),
                          OpenMx::mxFitFunctionMultigroup("G1")), c("top", "G1"))
  expect_setequal(reached(copy, OpenMx::mxAlgebra(G1.fitfunction * 1, name = "total"),
                          OpenMx::mxFitFunctionAlgebra("total")), c("top", "G1"))
  # The same matrix brings the model in once the objective uses it, directly or through another algebra.
  expect_setequal(reached(copy, OpenMx::mxAlgebra(G1.fitfunction + copy, name = "total"),
                          OpenMx::mxFitFunctionAlgebra("total")), c("top", "G1", "G2"))
  expect_setequal(reached(copy, OpenMx::mxAlgebra(copy * 2, name = "twice"),
                          OpenMx::mxAlgebra(G1.fitfunction + twice, name = "total"),
                          OpenMx::mxFitFunctionAlgebra("total")), c("top", "G1", "G2"))
  # A parameter label and a definition variable name no object of another model.
  expect_identical(reached(OpenMx::mxMatrix("Full", 1, 2, labels = c("G2_variance", "G2.data.x"), name = "used"),
                           OpenMx::mxAlgebra(used * 1, name = "total"), OpenMx::mxFitFunctionAlgebra("total")), "top")
  # An R fit function can read any model below it.
  expect_setequal(reached(OpenMx::mxFitFunctionR(function(model, state) 0)), c("top", "G1", "G2"))
  # The expectation of the fitted model uses its own matrices: a square-bracket label in its S names the
  # model that holds the value, and a between-level matrix names the model that it joins.
  source <- OpenMx::mxModel("parent", type = "RAM", manifestVars = "Y", leaf("G1"), leaf("G2"),
                            OpenMx::mxPath("Y", arrows = 2, free = FALSE, values = 1, labels = "G2.S[1,1]"))
  expect_setequal(models(source), c("parent", "G2"))
  upper <- OpenMx::mxModel("district", type = "RAM", latentVars = "u",
                           OpenMx::mxData(data.frame(id = 1:3), type = "raw", primaryKey = "id"),
                           OpenMx::mxPath("u", arrows = 2, free = TRUE, values = 1, labels = "between"))
  lower <- OpenMx::mxModel("student", type = "RAM", upper, leaf("spare"), manifestVars = "Y",
                           OpenMx::mxData(data.frame(id = rep(1:3, each = 2), Y = c(-1, 1, 0, 2, -2, 0)), type = "raw"),
                           OpenMx::mxPath("Y", arrows = 2, free = TRUE, values = 1, labels = "within"),
                           OpenMx::mxPath("district.u", "Y", free = FALSE, values = 1, joinKey = "id"))
  expect_setequal(models(lower), c("student", "district"))
  lower@output <- .diagnostics_example()@output
  checked <- getDiagnostics(lower)$covariance
  expect_setequal(checked$status[checked$model == "student/district"], "positive_definite")
  expect_setequal(checked$status[checked$model == "student/spare"], "unavailable")
  # One level down: a model is reached in turn through a reached model, and not through one left outside.
  inner <- OpenMx::mxModel("inner", leaf("G1"), leaf("G2"), OpenMx::mxFitFunctionMultigroup(c("G1", "G2")))
  expect_identical(models(OpenMx::mxModel("top", inner, leaf("spare"))), "top")
  expect_setequal(models(OpenMx::mxModel("top", inner, leaf("spare"), OpenMx::mxFitFunctionMultigroup("inner"))),
                  c("top", "inner", "G1", "G2"))
  # Use is kept for each object. A value copied from the S of G2 brings in that matrix, not the expectation
  # of G2 or its other matrices; a group brings in its fit function, its expectation and their matrices.
  used <- objects(copy, OpenMx::mxAlgebra(G1.fitfunction + copy, name = "total"), OpenMx::mxFitFunctionAlgebra("total"))
  expect_true(all(c("top.fitfunction", "top.total", "top.copy", "G2.S", "G1.fitfunction", "G1.expectation", "G1.S") %in% used))
  expect_false(any(c("G2.fitfunction", "G2.expectation", "G2.A") %in% used))
  # A slot that describes the data names no model: here a variable called G2 among the dimensions of the
  # expectation.
  namesake <- OpenMx::mxModel("top", leaf("G1"), leaf("G2"),
    OpenMx::mxMatrix("Symm", 1, 1, values = 1, name = "covariance"), OpenMx::mxMatrix("Full", 1, 1, name = "means"),
    OpenMx::mxExpectationNormal("covariance", "means", dimnames = "G2"), OpenMx::mxFitFunctionML())
  expect_identical(namesake@expectation@dims, "G2")
  expect_identical(models(namesake), "top")
  # The fit function of a model whose objective is an algebra, a set of groups or an R function does not
  # bring in the expectation of its own model.
  own <- function(...) "top.expectation" %in% nlpsem:::.diagnostic_fitted_objects(OpenMx::mxModel(
    "top", type = "RAM", manifestVars = "Y", leaf("G1"), OpenMx::mxPath("Y", arrows = 2, free = FALSE, values = 1), ...))
  expect_true(own())
  expect_false(own(OpenMx::mxFitFunctionMultigroup("G1")))
  expect_false(own(OpenMx::mxAlgebra(G1.fitfunction * 1, name = "total"), OpenMx::mxFitFunctionAlgebra("total")))
  # An R fit function can read every object of its model and of the models below it.
  expect_true(own(OpenMx::mxFitFunctionR(function(model, state) 0)))
  expect_true(all(c("G1.S", "G2.S", "G1.expectation", "G2.expectation") %in%
                    objects(OpenMx::mxFitFunctionR(function(model, state) 0))))
  # An algebra that the objective does not use holds fitted results when the objective uses the expectation
  # of its model and the algebra draws on nothing outside the fit, directly or through another object.
  calculated <- function(...) nlpsem:::.diagnostic_fitted_objects(OpenMx::mxModel(
    "top", type = "RAM", manifestVars = "Y", leaf("G1"), OpenMx::mxPath("Y", arrows = 2, free = FALSE, values = 1), ...))
  # An algebra objective that reads the S of its own model uses that matrix and not the expectation.
  direct <- calculated(OpenMx::mxAlgebra(G1.fitfunction + S, name = "total"), OpenMx::mxFitFunctionAlgebra("total"))
  expect_true("top.S" %in% direct)
  expect_false("top.expectation" %in% direct)
  helper <- OpenMx::mxMatrix("Full", 1, 1, labels = "G1.S[1,1]", name = "helper")
  expect_true("top.report" %in% calculated(OpenMx::mxAlgebra(S * 2, name = "report")))
  expect_false("top.report" %in% calculated(OpenMx::mxAlgebra(G1.S * 2, name = "report")))
  expect_false("top.report" %in% calculated(helper, OpenMx::mxAlgebra(helper * 2, name = "report")))
  expect_false("top.report" %in% calculated(OpenMx::mxAlgebra(S * 2, name = "report"), OpenMx::mxFitFunctionMultigroup("G1")))
  expect_true("G1.report" %in% nlpsem:::.diagnostic_fitted_objects(OpenMx::mxModel("top",
    OpenMx::mxModel(leaf("G1"), OpenMx::mxAlgebra(S * 2, name = "report")), OpenMx::mxFitFunctionMultigroup("G1"))))
  # A scalar label is in the fit when a matrix that the objective uses holds it, whatever else holds it.
  named <- function(name, label) OpenMx::mxModel(name, type = "RAM", manifestVars = "Y",
    OpenMx::mxPath("Y", arrows = 2, free = FALSE, values = 1, labels = label))
  report <- function(...) "top.report" %in% nlpsem:::.diagnostic_fitted_objects(
    OpenMx::mxModel(named("top", "top_variance"), named("G1", "G1_variance"), ...))
  holding <- function(label, free = FALSE) OpenMx::mxMatrix("Full", 1, 1, free = free, values = 1, labels = label, name = "helper")
  expect_true(report(OpenMx::mxAlgebra(top_variance * 2, name = "report")))
  expect_false(report(OpenMx::mxAlgebra(G1_variance * 2, name = "report")))
  expect_false(report(OpenMx::mxAlgebra(G1_variance * 2, name = "through"), OpenMx::mxAlgebra(through * 2, name = "report")))
  expect_false(report(OpenMx::mxAlgebra(top_variance + G1_variance, name = "report")))
  expect_true(report(holding("top_variance"), OpenMx::mxAlgebra(helper * 2, name = "report")))
  expect_false(report(holding("G1_variance"), OpenMx::mxAlgebra(helper * 2, name = "report")))
  expect_false(report(holding("helper_only"), OpenMx::mxAlgebra(helper_only * 2, name = "report")))
  # A free entry of a matrix outside the objective is a start, with a label of its own or without one.
  expect_false(report(holding("helper_only", free = TRUE), OpenMx::mxAlgebra(helper * 2, name = "report")))
  expect_false(report(holding(NA, free = TRUE), OpenMx::mxAlgebra(helper * 2, name = "report")))
  expect_true(report(holding(NA), OpenMx::mxAlgebra(helper %*% S, name = "report")))
  expect_true("top.report" %in% nlpsem:::.diagnostic_fitted_objects(
    OpenMx::mxModel(named("top", "shared"), named("G1", "shared"), OpenMx::mxAlgebra(shared * 2, name = "report"))))
  # The objective also reads a label through an algebra that it uses, whatever matrix holds the label. The
  # label is then fitted; the matrix that holds it, its model and its expectation stay outside the objective.
  through <- nlpsem:::.diagnostic_fitted_objects(OpenMx::mxModel("top", type = "RAM", manifestVars = "Y",
    named("G1", "G1_variance"), OpenMx::mxPath("Y", arrows = 2, free = FALSE, values = 1, labels = "active[1,1]"),
    OpenMx::mxAlgebra(G1_variance * 1, name = "active"), OpenMx::mxAlgebra(G1_variance * 2, name = "report")))
  expect_true(all(c("top.S", "top.active", "top.report") %in% through))
  expect_false(any(c("G1.S", "G1.expectation", "G1.fitfunction") %in% through))
  # A calculated algebra counts in a model that has an object in the objective, with or without its
  # expectation: here the objective of `top` is its group G1, and the expectation of `top` takes no part.
  grouped <- function(...) "top.report" %in% nlpsem:::.diagnostic_fitted_objects(OpenMx::mxModel(
    named("top", "top_variance"), named("G1", "G1_variance"), OpenMx::mxFitFunctionMultigroup("G1"), ...))
  expect_true(grouped(OpenMx::mxAlgebra(G1_variance * 2, name = "report")))
  expect_true(grouped(OpenMx::mxAlgebra(G1.S * 2, name = "report")))
  expect_false(grouped(OpenMx::mxAlgebra(top_variance * 2, name = "report")))
  expect_false(grouped(OpenMx::mxAlgebra(S * 2, name = "report")))
  # An algebra of a model that the objective leaves out stays out, whatever it reads.
  expect_false("G1.inside" %in% nlpsem:::.diagnostic_fitted_objects(OpenMx::mxModel(named("top", "top_variance"),
    OpenMx::mxModel(named("G1", "G1_variance"), OpenMx::mxAlgebra(top_variance * 2, name = "inside")))))
})

test_that("a cached covariance algebra on fitted values is read however the objective reads them", {
  dat <- data.frame(Y = stats::qnorm((seq_len(80) - .5) / 80))
  run <- function(model) suppressMessages(OpenMx::mxRun(model, silent = TRUE))
  status <- function(model, name) {
    output <- getDiagnostics(model)
    output$covariance$status[output$covariance$matrix %in% name]
  }
  # One latent variable with variance 1 and a residual variance of 0.1. The loading enters A through the
  # algebra `loading`, which reads the free value by the name of its matrix or by its scalar label.
  loaded <- function(by_label, ...) OpenMx::mxModel("parent", type = "RAM", manifestVars = "Y", latentVars = "F",
    OpenMx::mxData(dat, type = "raw"),
    OpenMx::mxPath("F", "Y", free = FALSE, values = 1, labels = "loading[1,1]"),
    OpenMx::mxPath("F", arrows = 2, free = FALSE, values = 1),
    OpenMx::mxPath("Y", arrows = 2, free = FALSE, values = 0.1),
    OpenMx::mxPath("one", "Y", free = TRUE, values = 0, labels = "mean"),
    OpenMx::mxMatrix("Full", 1, 1, free = TRUE, values = 1, labels = "lambda", name = "loading_value"),
    if (by_label) OpenMx::mxAlgebra(lambda * 1, name = "loading") else OpenMx::mxAlgebra(loading_value * 1, name = "loading"),
    ...)
  # The fitted variance of Y, reported from the label, through another algebra, and through a matrix that
  # shares the label.
  reports <- list(
    list(OpenMx::mxAlgebra(lambda^2 + 0.1, name = "observed_psi0")),
    list(OpenMx::mxAlgebra(lambda^2, name = "square"), OpenMx::mxAlgebra(square + 0.1, name = "observed_psi0")),
    list(OpenMx::mxMatrix("Full", 1, 1, free = TRUE, values = 1, labels = "lambda", name = "helper"),
         OpenMx::mxAlgebra(helper %*% helper + 0.1, name = "observed_psi0")))
  for (report in reports) {
    by_matrix <- run(do.call(loaded, c(list(FALSE), report)))
    by_label <- run(do.call(loaded, c(list(TRUE), report)))
    expect_equal(by_label@output$status$code, 0)
    expect_equal(by_label@output$Minus2LogLikelihood, by_matrix@output$Minus2LogLikelihood, tolerance = 1e-6)
    expect_equal(OpenMx::omxGetParameters(by_label), OpenMx::omxGetParameters(by_matrix), tolerance = 1e-6)
    expect_gt(abs(OpenMx::omxGetParameters(by_label)[["lambda"]] - 1), 0.01)
    expect_equal(by_label@algebras$observed_psi0@result, by_matrix@algebras$observed_psi0@result, tolerance = 1e-6)
    for (fit in list(by_matrix, by_label)) {
      expect_length(getDiagnostics(fit)$issues, 0L)
      expect_identical(status(fit, "observed_psi0"), "positive_definite")
    }
  }
  # A negative report on the fitted loading is reported either way.
  for (by_label in c(FALSE, TRUE)) {
    negative <- run(loaded(by_label, OpenMx::mxAlgebra(-1 * lambda^2, name = "observed_psi0")))
    expect_identical(status(negative, "observed_psi0"), "negative_variance")
    expect_match(getDiagnostics(negative)$issues, "parent/observed_psi0", fixed = TRUE)
  }

  # A report stored in a model whose objective is the fit function of its nested model. The expectation of
  # that model takes no part; its report is read when it draws on the fit, and not when it reads the
  # model's own unused S.
  active <- OpenMx::mxModel("Active", type = "RAM", manifestVars = "Y", OpenMx::mxData(dat, type = "raw"),
    OpenMx::mxPath("Y", arrows = 2, free = TRUE, values = 1, labels = "active_variance"),
    OpenMx::mxPath("one", "Y", free = TRUE, values = 0, labels = "active_mean"))
  aggregate <- function(report) run(OpenMx::mxModel("aggregate", active, report,
    OpenMx::mxAlgebra(Active.fitfunction, name = "total"), OpenMx::mxFitFunctionAlgebra("total"),
    OpenMx::mxMatrix("Zero", 1, 1, name = "A"), OpenMx::mxMatrix("Symm", 1, 1, free = FALSE, values = -1, name = "S"),
    OpenMx::mxMatrix("Iden", 1, 1, name = "F"), OpenMx::mxMatrix("Zero", 1, 1, name = "M"),
    OpenMx::mxExpectationRAM("A", "S", "F", "M", dimnames = "Y"), OpenMx::mxData(dat, type = "raw")))
  for (report in list(OpenMx::mxAlgebra(active_variance * 1, name = "report_psi0"),
                      OpenMx::mxAlgebra(Active.S * 1, name = "report_psi0"))) {
    fitted <- aggregate(report)
    expect_identical(status(fitted, "report_psi0"), "positive_definite")
    expect_identical(status(fitted, "S")[1L], "unavailable")
    expect_length(getDiagnostics(fitted)$issues, 0L)
  }
  own <- aggregate(OpenMx::mxAlgebra(S * 1, name = "report_psi0"))
  expect_equal(unname(own@algebras$report_psi0@result), matrix(-1))
  expect_identical(status(own, "report_psi0"), "unavailable")
  expect_length(getDiagnostics(own)$issues, 0L)
})

# A stored-results fixture with a known joint covariance. It does not fit or
# silently recompute cached algebras; the independent joint matrix is explicit.
.diagnostics_cross_fixture <- function(prefix = "") {
  variables <- c("Reading0", "Reading1", "Math0", "Math1")
  left <- matrix(paste0(prefix, c("read00", "read01", "read01", "read11")), 2L)
  right <- matrix(paste0(prefix, c("math00", "math01", "math01", "math11")), 2L)
  cross_labels <- matrix(paste0(prefix, c("cross00", "cross10", "cross01", "cross11")), 2L)
  labels <- rbind(cbind(left, cross_labels), cbind(t(cross_labels), right))
  cross <- matrix(c(-.2, .3, .1, -.1), 2L)
  joint <- rbind(cbind(diag(2), cross), cbind(t(cross), diag(2)))
  block_algebra <- function(grid, name) {
    text <- paste0("rbind(", paste(apply(grid, 1L, function(row) {
      paste0("cbind(", paste(row, collapse = ","), ")")
    }), collapse = ","), ")")
    OpenMx::mxAlgebraFromString(text, name = name)
  }
  cross_name <- paste0(prefix, "ReadingEfficiencyMathReasoning_psi_s")
  left_name <- paste0(prefix, "ReadingEfficiency_psi_s")
  model <- OpenMx::mxModel("crossBlockExample", type = "RAM",
    manifestVars = "Y", latentVars = variables,
    OpenMx::mxPath(from = variables, to = variables, connect = "unique.pairs",
      arrows = 2, free = FALSE, values = joint[lower.tri(joint, diag = TRUE)],
      labels = labels[lower.tri(labels, diag = TRUE)]),
    OpenMx::mxPath("Y", arrows = 2, free = FALSE, values = 1),
    block_algebra(cross_labels, cross_name), block_algebra(left, left_name))
  model@algebras[[cross_name]]@result <- cross
  model@algebras[[left_name]]@result <- diag(2)
  model@output <- list(Minus2LogLikelihood = 1, status = list(code = 0L))
  list(model = model, cross_name = cross_name, left_name = left_name,
       variables = variables, joint = joint)
}

test_that("cross blocks use their joint covariance regardless of names or class prefixes", {
  for (prefix in c("", "c12")) {
    fixture <- .diagnostics_cross_fixture(prefix)
    expect_gt(min(eigen(fixture$joint, symmetric = TRUE)$values), 0)
    output <- getDiagnostics(fixture$model)
    expect_true(all(output$covariance$status == "positive_definite"))
    expect_false(fixture$cross_name %in% output$covariance$matrix)
    expect_identical(output$cross_covariances$matrix, fixture$cross_name)
    expect_identical(output$cross_covariances$status, "joint_covariance_checked")
    expect_identical(output$cross_covariances$row_variables, "Reading0, Reading1")
    expect_identical(output$cross_covariances$column_variables, "Math0, Math1")
    expect_length(output$issues, 0L)
    parent <- OpenMx::mxModel("joint", OpenMx::mxRename(fixture$model, "Class12"))
    parent@output <- fixture$model@output
    child <- getDiagnostics(parent)
    expect_identical(child$cross_covariances$model, "joint/Class12")
    expect_length(child$issues, 0L)
  }
})

test_that("valid marginal blocks cannot conceal an inadmissible joint covariance", {
  fixture <- .diagnostics_cross_fixture("c123")
  model <- fixture$model
  cross <- matrix(c(-1.2, .3, .1, -1.1), 2L)
  joint <- rbind(cbind(diag(2), cross), cbind(t(cross), diag(2)))
  expect_lt(min(eigen(joint, symmetric = TRUE)$values), 0)
  model@matrices$S@values[fixture$variables, fixture$variables] <- joint
  model@algebras[[fixture$cross_name]]@result <- cross
  output <- getDiagnostics(model)
  expect_true(all(subset(output$covariance, matrix == "S" & block != "Manifest residuals")$status == "indefinite"))
  expect_identical(subset(output$covariance, matrix == fixture$left_name)$status, "positive_definite")
  expect_true(any(grepl("Covariance problem", output$issues, fixed = TRUE)))
  expect_identical(output$cross_covariances$status, "joint_covariance_checked")

  # Numerical asymmetry alone never exempts a genuine covariance algebra.
  model <- fixture$model
  model@algebras[[fixture$left_name]]@result[1L, 2L] <- .2
  output <- getDiagnostics(model)
  expect_identical(subset(output$covariance, matrix == fixture$left_name)$status, "not_symmetric")
  expect_true(any(grepl(fixture$left_name, output$issues, fixed = TRUE)))
})
