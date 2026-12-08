#' Inspect Numerical Diagnostics of a Stored Fit
#'
#' @description Separates optimizer completion from covariance admissibility,
#' Hessian quality, standard-error availability and mixture component sizes.
#' The function inspects stored results without refitting, changing constraints,
#' or treating an optimizer status of zero as statistical acceptance.
#'
#' @param object A fitted \code{myMxOutput} object or an OpenMx \code{MxModel}.
#' @param tolerance Positive finite tolerance below one for symmetry and
#' eigenvalue checks after diagonal scaling. Default is \code{1e-8}.
#'
#' @return A list with \code{optimizer}, a \code{covariance} data frame,
#' a \code{cross_covariances} data frame recording recognized cross blocks,
#' \code{hessian}, \code{standard_errors}, \code{component_sizes},
#' \code{issues}, \code{repeated_starts}, and \code{limitations}.
#' Each covariance row identifies its model, matrix and block. The raw and
#' scaled minimum eigenvalues are reported separately. Empty or unsupported
#' checks are explicitly unavailable. \code{issues} lists detected problems;
#' an empty list of issues does not certify statistical validity.
#'
#' @details
#' A fitted result requires a finite stored \code{Minus2LogLikelihood} and an
#' optimizer status. Other fit objectives, including weighted least squares,
#' are outside this diagnostic's current scope. For fitted RAM models, checks
#' cover the stored S matrix and its latent
#' disturbance and manifest residual blocks, including jointly fitted children.
#' An S matrix is checked as estimates when the fitted objective uses it. The
#' search starts at the fit function of the fitted model and follows what each
#' object uses in turn, through the slots that name objects: a
#' maximum-likelihood fit function uses the expectation of its own model, a
#' multigroup fit function its groups and an algebra fit function its algebra;
#' an expectation uses its matrices, its mixture components and its
#' between-level matrices; an algebra uses the objects in its formula; a
#' matrix uses the objects in its square-bracket labels and the model that it
#' joins. Slots that describe the data, such as the names of the observed
#' variables, name no object. Use is kept for each object: a matrix is used
#' when the objective uses one of its entries, and reaching one object of a
#' model brings in no other object of that model, so the expectation of a
#' model whose objective is an algebra of other fit functions is not checked.
#' An independent nested model with fitted results of its own is checked as a
#' fit of its own. An S matrix that the search does not reach is reported as
#' unavailable, in the fitted model or in a nested model, because its stored
#' values are not estimates. An algebra or a matrix that the fit function does
#' not use brings nothing into the objective, whatever it names. The R fit
#' function is the exception: its slots do not name what it reads, and it can
#' read every object of its model and of the models nested in it. All of these
#' objects are therefore treated as used, and a stored matrix that the
#' function does not read is checked with the others. A fit function or an
#' expectation of a class that the search does not know is treated in the
#' same way.
#' Cached nlpsem covariance algebras ending in \code{_psi0}, \code{_psi_r} or
#' \code{_psi_s} are also inspected, when the objective uses them or when it
#' uses an object of their model and they draw on nothing outside the fit,
#' directly or through the objects that they read. An object draws on the fit
#' when the objective uses it; otherwise an algebra must belong to a model
#' with an object in the objective, and a matrix to a model whose expectation
#' the objective uses. A scalar label names the value shared by the matrix
#' entries that carry it: it draws on the fit when the objective reads it, in
#' a matrix or in an algebra that it uses, and names a start or a constant
#' otherwise.
#' Scalar-label block algebras are matched to
#' their positions in RAM S. A block joining distinct variable sets is reported
#' separately in \code{cross_covariances}: its entries may be negative and it need not be
#' symmetric. Admissibility is checked on the assembled joint RAM S, not on
#' the cross block alone. This structural matching does not infer roles from
#' outcome-name lengths or from the numerical symmetry of a fitted block.
#' Covariance matrices depending on definition
#' variables are not evaluated for individual rows. Other expectation types,
#' missing cached results and unfitted models are marked unavailable.
#'
#' Eigenvalues are calculated after a diagonal congruence transformation using
#' the square roots of absolute diagonal entries; a zero diagonal uses its row's
#' largest absolute entry (or the smallest positive double for an all-zero row).
#' This permits structurally zero disturbance variances. A negative diagonal is
#' always reported. Scaled eigenvalues below minus \code{tolerance} indicate an
#' indefinite matrix; near-zero eigenvalues are reported as \code{near_boundary}
#' and require substantive interpretation rather than automatic rejection.
#'
#' Hessian diagnostics use the stored calculated Hessian, falling back to the
#' stored Hessian, and separately report OpenMx's \code{infoDefinite} flag.
#' Positive semidefiniteness is insufficient for an invertible Hessian, so a
#' singular or near-singular Hessian is flagged. Standard errors are checked for
#' completeness, finiteness and positivity for the estimated free parameters.
#' These checks do not establish identification or calibrated uncertainty.
#'
#' For recognized nlpsem mixture models, component sizes include hard assignment
#' counts and sums of posterior probabilities. Empty hard-assignment classes
#' are flagged; there is no universal acceptable class-size threshold.
#' Multiple starts, likelihood optimality, row-specific implied covariances,
#' interval coverage and statistical model assumptions remain unassessed.
#' Results describe the stored fit; manually changing it can leave cached
#' outputs stale. Refit a modified model before interpreting these diagnostics.
#' Covariance checks assume references resolve within each RAM model; custom
#' cross-model covariance expressions require additional independent checks.
#'
#' The fitting functions (\code{getLGCM()}, \code{getLCSM()}, \code{getTVCmodel()}, \code{getMGM()},
#' \code{getMediation()}, \code{getMGroup()} and \code{getMIX()}) run these checks on each new fit and return
#' the fit with a warning of class \code{"nlpsem_diagnostics_warning"} that lists the issues when there are
#' any, so that a solution with, for example, an indefinite covariance matrix is not reported silently.
#' Missing standard errors are recorded as unavailable and do not raise the warning.
#'
#' @examples
#' load(system.file("extdata", "getTVCmodel_examples.RData", package = "nlpsem"))
#' diagnostics <- getDiagnostics(Math_TVCchgBL_BLS_r)
#' diagnostics$optimizer
#' diagnostics$covariance
#' diagnostics$issues
#'
#' @seealso \code{\link{getSpecification}}, \code{\link{getPosterior}}
#' @export
getDiagnostics <- function(object, tolerance = 1e-8) {
  if (methods::is(object, "myMxOutput")) object <- object@mxOutput
  if (!methods::is(object, "MxModel")) {
    stop("'object' must be a myMxOutput or MxModel object.", call. = FALSE)
  }
  if (!is.numeric(tolerance) || length(tolerance) != 1L ||
      !is.finite(tolerance) || tolerance <= 0 || tolerance >= 1) {
    stop("'tolerance' must be one finite number between zero and one.", call. = FALSE)
  }
  code <- object@output$status$code
  status <- if (length(code) == 1L && is.finite(code)) as.integer(code) else NA_integer_
  fit <- object@output$Minus2LogLikelihood
  fitted <- length(fit) == 1L && is.finite(fit) && !is.na(status)
  issues <- character()
  if (!is.na(status) && status != 0L) issues <- c(issues, paste("Optimizer status is", status))
  if (!fitted) issues <- c(issues, "A finite fitted likelihood and optimizer status are not both available")

  rows <- cross_rows <- list()
  add <- function(model, matrix, block, values = NULL, unavailable = NULL) {
    check <- .diagnostic_matrix(values, tolerance)
    if (!is.null(unavailable)) {
      check$status <- "unavailable"
      check$detail <- unavailable
    }
    rows[[length(rows) + 1L]] <<- data.frame(
      model = model, matrix = matrix, block = block, dimension = check$dimension,
      status = check$status, minimum_variance = check$minimum_diagonal,
      minimum_eigenvalue = check$minimum_eigenvalue,
      scaled_minimum_eigenvalue = check$scaled_minimum_eigenvalue,
      negative_variances = check$negative_diagonals, detail = check$detail,
      stringsAsFactors = FALSE)
  }
  # Objects whose stored values come from the fit; a stored matrix outside them is not read as estimates
  from_fit <- if (fitted) .diagnostic_fitted_objects(object) else character()
  in_fit <- function(model, name) paste(model@name, name, sep = ".") %in% from_fit
  not_fitted <- if (fitted) "Takes no part in the fitted objective" else "Model has no fitted results"
  walk <- function(model, path) {
    ram <- methods::is(model@expectation, "MxExpectationRAM")
    if (ram) {
      ref <- model@expectation@S
      S <- if (length(ref) == 1L) model@matrices[[ref]] else NULL
      S_fitted <- in_fit(model, "expectation") || (length(ref) == 1L && in_fit(model, ref))
      if (!S_fitted) {
        add(path, if (length(ref) == 1L) ref else "S", "RAM disturbances",
            unavailable = paste0(not_fitted, "; ", if (fitted) "stored values" else "starts", " are not checked as estimates"))
      } else if (is.null(S)) {
        add(path, if (length(ref) == 1L) ref else "S", "RAM disturbances",
            unavailable = "RAM S is not a local stored matrix")
      } else if (.diagnostic_has_definition_variables(model, ref)) {
        add(path, ref, "RAM disturbances", unavailable = "Definition-variable covariance requires row-specific evaluation")
      } else {
        values <- S@values
        add(path, ref, "RAM disturbances", values)
        labels <- rownames(values)
        if (!is.null(labels)) {
          latent <- intersect(labels, model@latentVars)
          manifest <- intersect(labels, model@manifestVars)
          if (length(latent)) add(path, ref, "Latent disturbances", values[latent, latent, drop = FALSE])
          if (length(manifest)) add(path, ref, "Manifest residuals", values[manifest, manifest, drop = FALSE])
        }
      }
      covariances <- grep("_psi(0|_r|_s)$", names(model@algebras), value = TRUE)
      for (name in covariances) {
        unavailable <- if (!in_fit(model, name)) not_fitted else if (
          .diagnostic_has_definition_variables(model, name)) "Definition-variable covariance requires row-specific evaluation" else NULL
        values <- model@algebras[[name]]@result
        cross <- if (!is.null(S)) {
          .diagnostic_cross_covariance(model@algebras[[name]]@formula, S@labels)
        } else NULL
        if (is.null(cross)) {
          add(path, name, "Stored covariance algebra", values, unavailable)
        } else {
          stored <- is.matrix(values) && length(values) &&
            identical(dim(values), c(length(cross$rows), length(cross$columns)))
          finite <- stored && all(is.finite(values))
          joint_available <- S_fitted && !.diagnostic_has_definition_variables(model, ref)
          cross_status <- if (!is.null(unavailable) || !stored) "unavailable" else if (!finite) "nonfinite" else if (
            joint_available) "joint_covariance_checked" else "joint_covariance_unavailable"
          cross_rows[[length(cross_rows) + 1L]] <<- data.frame(model = path, matrix = name,
            rows = length(cross$rows), columns = length(cross$columns),
            row_variables = paste(cross$rows, collapse = ", "),
            column_variables = paste(cross$columns, collapse = ", "),
            status = cross_status,
            detail = if (cross_status == "joint_covariance_checked") {
              "Cross-covariance of distinct RAM variable sets; admissibility is checked in the full RAM S matrix"
            } else "Cross-covariance of distinct RAM variable sets; inspect its stored-result status and RAM S availability",
            stringsAsFactors = FALSE)
          if (cross_status == "nonfinite") issues <<- c(issues, paste0("Cross-covariance problem: ", path, "/", name, " (nonfinite)"))
        }
      }
    } else if (!length(model@submodels)) {
      add(path, NA_character_, "Covariance", unavailable = "Only stored RAM covariance matrices are supported")
    }
    for (name in names(model@submodels)) walk(model@submodels[[name]], paste(path, name, sep = "/"))
  }
  walk(object, object@name)
  covariance <- if (length(rows)) do.call(rbind, rows) else data.frame(
    model = character(), matrix = character(), block = character(), dimension = integer(),
    status = character(), minimum_variance = numeric(), minimum_eigenvalue = numeric(),
    scaled_minimum_eigenvalue = numeric(), negative_variances = character(), detail = character())
  cross_covariances <- if (length(cross_rows)) do.call(rbind, cross_rows) else data.frame(
    model = character(), matrix = character(), rows = integer(), columns = integer(),
    row_variables = character(), column_variables = character(), status = character(), detail = character())
  bad_covariance <- covariance$status %in% c("indefinite", "negative_variance", "nonfinite", "not_symmetric")
  if (any(bad_covariance)) issues <- c(issues, paste0("Covariance problem: ",
    covariance$model[bad_covariance], "/", covariance$matrix[bad_covariance], " (",
    covariance$block[bad_covariance], ": ", covariance$status[bad_covariance], ")"))

  H <- object@output$calculatedHessian
  hessian_source <- "calculatedHessian"
  if (!is.matrix(H) || !length(H)) {
    H <- object@output$hessian
    hessian_source <- "hessian"
  }
  hessian <- .diagnostic_matrix(if (fitted) H else NULL, tolerance)
  if (hessian$status == "negative_variance") hessian$status <- "negative_diagonal"
  hessian$source <- if (is.matrix(H) && length(H)) hessian_source else NA_character_
  flag <- object@output$infoDefinite
  hessian$openmx_info_definite <- if (is.logical(flag) && length(flag) == 1L) flag else NA
  if (!hessian$status %in% c("positive_definite", "unavailable")) {
    issues <- c(issues, paste("Hessian is", hessian$status))
  }
  if (identical(hessian$openmx_info_definite, FALSE)) issues <- c(issues, "OpenMx reports infoDefinite = FALSE")
  n_parameters <- length(OpenMx::omxGetParameters(object, free = TRUE))
  se <- object@output$standardErrors
  se <- if (fitted && is.numeric(se)) as.numeric(se) else numeric()
  standard_errors <- list(status = if (!length(se)) "unavailable" else if (
    length(se) != n_parameters || any(!is.finite(se)) || any(se <= 0, na.rm = TRUE)) "issues_detected" else "no_issues_detected",
    expected = n_parameters, available = length(se),
    nonfinite = sum(!is.finite(se)), nonpositive = sum(is.finite(se) & se <= 0))
  if (standard_errors$status == "issues_detected") issues <- c(issues, "Standard errors are incomplete, nonfinite or nonpositive")

  component_sizes <- list(status = "not_applicable", table = data.frame(), detail = "Not a recognized nlpsem mixture")
  if (methods::is(object@expectation, "MxExpectationMixture")) {
    component_sizes$status <- "unavailable"
    component_sizes$detail <- "Model has no fitted results"
    if (fitted) {
      covariates <- if (is.null(object@matrices$weightsV)) NULL else {
        labels <- as.vector(object@matrices$weightsV@labels)
        sub("^data[.]", "", labels[!is.na(labels) & grepl("^data[.]", labels)])
      }
      if (!length(covariates)) covariates <- NULL
      posterior <- tryCatch(getPosterior(object, nClass = length(object@submodels),
                                        cluster_TIC = covariates), error = function(e) e)
      if (inherits(posterior, "error")) {
        component_sizes$detail <- conditionMessage(posterior)
        issues <- c(issues, "Mixture posterior sizes could not be calculated")
      } else {
        k <- ncol(posterior@prob)
        hard <- as.integer(table(factor(posterior@membership, levels = seq_len(k))))
        expected <- colSums(posterior@prob)
        component_sizes$table <- data.frame(component = names(object@submodels),
          assigned_n = hard, posterior_n = expected,
          assigned_proportion = hard / nrow(posterior@prob), stringsAsFactors = FALSE)
        component_sizes$status <- if (any(hard == 0L)) "empty_assignment_class" else "available"
        component_sizes$detail <- "Posterior counts do not establish class identification or solution stability"
        if (any(hard == 0L)) issues <- c(issues, "At least one mixture class has no maximum-posterior assignments")
      }
    }
  }
  list(optimizer = list(status = status, status_zero = if (is.na(status)) NA else status == 0L,
                         finite_likelihood = length(fit) == 1L && is.finite(fit)),
       covariance = covariance, cross_covariances = cross_covariances,
       hessian = hessian, standard_errors = standard_errors,
       component_sizes = component_sizes, issues = unique(issues),
       repeated_starts = "not_assessed",
       limitations = c("No refitting or statistical acceptance is performed",
         "Definition-variable covariances and other unsupported expectations are not fully checked",
         "Identification, global optimality, repeated-start stability, and interval calibration are not established",
         "Stored outputs can be stale if a fitted model was manually modified"))
}

# The slots through which a fit function or an expectation names what it uses: `objects` slots name matrices
# and algebras, `models` slots name models. They are the slots that OpenMx's own dependency methods read
# (genericFitDependencies(), genericExpDependencies()), with the derivative and augmentation slots of the
# GREML fit function. Every other character slot describes the data or the object itself (dims, threshnames,
# .runDims, units and so on) and names nothing that the fit uses. OpenMx records the expectation of its own
# model as a dependency of every fit function; `expectation` is TRUE here for the classes that calculate
# their value from it, so that the expectation of a model with an algebra, multigroup or row objective is
# not taken as used. A class outside these tables, such as the R fit function, is opaque: what it reads
# cannot be told from its slots.
.diagnostic_reference_slots <- list(
  fitfunction = list(
    MxFitFunctionML = list(expectation = TRUE),
    MxFitFunctionWLS = list(expectation = TRUE),
    MxFitFunctionGREML = list(expectation = TRUE, objects = c("dV", "aug", "augGrad", "augHess", "dyhat")),
    MxFitFunctionMultigroup = list(models = "groups"),
    MxFitFunctionAlgebra = list(objects = c("algebra", "gradient", "hessian")),
    MxFitFunctionRow = list(objects = c("rowAlgebra", "reduceAlgebra"))),
  expectation = list(
    MxExpectationRAM = list(objects = c("A", "S", "F", "M", "thresholds", "discrete", "selectionVector", "between")),
    MxExpectationLISREL = list(objects = c("LX", "LY", "BE", "GA", "PH", "PS", "TD", "TE", "TH", "TX", "TY", "KA", "AL",
                                           "thresholds", "discrete", "selectionVector")),
    MxExpectationNormal = list(objects = c("covariance", "means", "thresholds", "discrete", "selectionVector")),
    MxExpectationStateSpace = list(objects = c("A", "B", "C", "D", "Q", "R", "x0", "P0", "u", "t")),
    MxExpectationBA81 = list(objects = c("item", "mean", "cov")),
    MxExpectationGREML = list(objects = c("V", "yhat")),
    MxExpectationMixture = list(objects = "weights", models = "components"),
    MxExpectationHiddenMarkov = list(objects = c("initial", "transition"), models = "components")))

# The objects of `model` and of the models nested in it whose stored values come from the fit, as
# "model.object" keys. The objective uses an object when a path of uses leads to it from the fit function of
# `model`:
#   a fit function    the objects and the models in its reference slots, and the expectation of its own model
#                     when its value is calculated from it (.diagnostic_reference_slots)
#   an expectation    the objects and the models in its reference slots
#   an algebra        the symbols of its formula
#   a matrix          the objects of its square-bracket labels ("G1.S[1,1]") and the expectation of the model
#                     that it joins
# An object name is read inside the model that holds it: an object of that model or an object of another
# model ("G1.S"). A model name stands for the fit function of that model, and only a `models` slot holds one
# (a multigroup group may also be written "G1.fitfunction"). Parameter labels, definition variables and the
# names of observed variables name no object. An algebra or a matrix that nothing on this path uses brings
# nothing in, whatever it names, and reaching one object of a model says nothing about its other objects. An
# independent nested model is optimized on its own and keeps its own results, so its fit function starts a
# path of its own. A fit function or an expectation of an opaque class can read every object of its model and
# of the models below it, so all of them count as used.
# An algebra that the objective does not use is calculated after the fit. Its stored result comes from the fit
# when the objective uses an object of its model and the algebra draws on nothing outside the fit, directly
# or through what it reads:
#   a scalar label    names the value that every matrix entry carrying it shares. The objective reads it
#                     through a matrix that it uses and that holds the label, or through an algebra that it
#                     uses and that names the label. A label that the objective reads in neither way names
#                     a start or a constant, wherever the matrices that hold it are
#   an algebra        holds no value of its own: its labels and its objects decide, in a model that has an
#                     object in the objective
#   a matrix          that the objective does not use holds constants and starts. It counts in a model whose
#                     expectation is used, when it has no free entry without a label and its labels and
#                     square-bracket references draw on the fit in turn
# A label that the objective reads says nothing about the matrix that holds it: the matrix, its model and
# the expectation of that model stay outside the objective unless a path of uses reaches them.
.diagnostic_fitted_objects <- function(model) {
  models <- list()
  collect <- function(m) {
    models[[m@name]] <<- m
    for (child in m@submodels) collect(child)
  }
  collect(model)
  everything <- function(m) {
    c(lapply(c("fitfunction", "expectation", names(m@matrices), names(m@algebras)), function(object) c(m@name, object)),
      unlist(lapply(m@submodels, everything), recursive = FALSE, use.names = FALSE))
  }
  named <- function(x, slots) {
    slots <- slots[vapply(slots, function(s) methods::.hasSlot(x, s), logical(1))]
    unlist(lapply(slots, function(s) {
      value <- methods::slot(x, s)
      if (is.character(value)) value else character()
    }), use.names = FALSE)
  }
  holds <- function(m, object) {
    switch(object, fitfunction = !is.null(m@fitfunction), expectation = !is.null(m@expectation),
           object %in% c(names(m@matrices), names(m@algebras)))
  }
  # One object name, read inside model `m`, as c(model, object); NULL when it names no object
  object_of <- function(m, reference) {
    if (is.na(reference) || !nzchar(reference)) return(NULL)
    if (reference == "objective") reference <- "fitfunction"
    if (holds(m, reference)) return(c(m@name, reference))
    owner <- sub("[.].*$", "", reference)
    object <- sub("^[^.]*[.]", "", reference)
    if (object == "objective") object <- "fitfunction"
    if (owner != reference && owner %in% names(models) && holds(models[[owner]], object)) return(c(owner, object))
    NULL
  }
  # One entry of a `models` slot: a model name, or an object name
  model_of <- function(m, reference) {
    if (!is.na(reference) && reference %in% names(models)) c(reference, "fitfunction") else object_of(m, reference)
  }
  # What one object of model `m` uses, as c(model, object) pairs; NULL when its class is opaque
  uses <- function(m, object) {
    found <- if (object %in% c("fitfunction", "expectation")) {
      x <- methods::slot(m, object)
      if (is.null(x)) return(list())
      known <- .diagnostic_reference_slots[[object]]
      known <- known[vapply(names(known), function(known_class) methods::is(x, known_class), logical(1))]
      if (!length(known)) return(NULL)
      c(lapply(named(x, known[[1L]]$objects), function(reference) object_of(m, reference)),
        lapply(named(x, known[[1L]]$models), function(reference) model_of(m, reference)),
        if (isTRUE(known[[1L]]$expectation)) list(object_of(m, "expectation")))
    } else if (!is.null(m@algebras[[object]])) {
      lapply(all.names(m@algebras[[object]]@formula, functions = FALSE), function(reference) object_of(m, reference))
    } else {
      x <- m@matrices[[object]]
      labels <- as.vector(x@labels)
      joins <- methods::.hasSlot(x, "joinModel") && length(x@joinModel) == 1L && !is.na(x@joinModel) &&
        x@joinModel %in% names(models)
      c(lapply(sub("\\[.*$", "", labels[!is.na(labels) & grepl("[", labels, fixed = TRUE)]),
               function(reference) object_of(m, reference)),
        if (joins) list(c(x@joinModel, "expectation")))
    }
    Filter(Negate(is.null), found)
  }
  own_fit <- function(m) {
    fit <- m@output$Minus2LogLikelihood
    code <- m@output$status$code
    isTRUE(m@independent) && length(fit) == 1L && is.finite(fit) && length(code) == 1L && is.finite(code)
  }
  starts <- unique(c(model@name, names(models)[vapply(models, own_fit, logical(1))]))
  queue <- lapply(starts, function(name) c(name, "fitfunction"))
  used <- character()
  reached <- list()
  while (length(queue)) {
    at <- queue[[1L]]
    queue <- queue[-1L]
    key <- paste(at, collapse = ".")
    if (key %in% used) next
    used <- c(used, key)
    reached[[length(reached) + 1L]] <- at
    found <- uses(models[[at[1L]]], at[2L])
    queue <- c(queue, if (is.null(found)) everything(models[[at[1L]]]) else found)
  }
  # The scalar labels that each matrix holds: not square-bracket references, not definition variables
  held <- do.call(c, unname(lapply(models, function(m) {
    stats::setNames(lapply(m@matrices, function(x) {
      labels <- as.vector(x@labels)
      unique(labels[!is.na(labels) & !grepl("[", labels, fixed = TRUE) & !grepl("(^|[.])data[.]", labels)])
    }), paste(m@name, names(m@matrices), sep = ".")[seq_along(m@matrices)])
  })))
  tree_labels <- unique(unlist(held, use.names = FALSE))
  # The scalar labels that one object of model `m` reads: those that a matrix holds, those that the formula
  # of an algebra names
  reads <- function(m, object) {
    if (is.null(m@algebras[[object]])) return(held[[paste(m@name, object, sep = ".")]])
    symbols <- all.names(m@algebras[[object]]@formula, functions = FALSE)
    intersect(symbols[vapply(symbols, function(symbol) is.null(object_of(m, symbol)), logical(1))], tree_labels)
  }
  # The labels that the objective reads, through the matrices and the algebras that it uses
  fit_labels <- unique(unlist(lapply(reached, function(at) reads(models[[at[1L]]], at[2L])), use.names = FALSE))
  takes_part <- function(name) any(startsWith(used, paste0(name, ".")))
  fitted_model <- function(name) paste(name, "expectation", sep = ".") %in% used
  draws_on_fit <- function(at, seen = character()) {
    key <- paste(at, collapse = ".")
    if (key %in% used || key %in% seen) return(TRUE)
    if (at[2L] %in% c("fitfunction", "expectation")) return(FALSE)
    m <- models[[at[1L]]]
    x <- m@matrices[[at[2L]]]
    own <- if (is.null(x)) takes_part(at[1L]) else fitted_model(at[1L]) && !any(x@free & is.na(x@labels))
    own && all(reads(m, at[2L]) %in% fit_labels) &&
      all(vapply(uses(m, at[2L]), draws_on_fit, logical(1), seen = c(seen, key)))
  }
  calculated <- unlist(lapply(names(models)[vapply(names(models), takes_part, logical(1))], function(name) {
    keys <- paste(name, names(models[[name]]@algebras), sep = ".")[seq_along(models[[name]]@algebras)]
    keys[!keys %in% used & vapply(names(models[[name]]@algebras), function(algebra) {
      draws_on_fit(c(name, algebra))
    }, logical(1))]
  }), use.names = FALSE)
  c(used, calculated)
}

# Recognize scalar-label blocks by their placement in S, not by their names or
# fitted values. A covariance block is a principal submatrix; a cross block
# occupies two disjoint variable sets and is assessed within the joint S.
.diagnostic_cross_covariance <- function(formula, labels) {
  scalar_grid <- function(expr) {
    if (is.symbol(expr)) return(matrix(as.character(expr), 1L, 1L))
    if (!is.call(expr) || !as.character(expr[[1L]]) %in% c("rbind", "cbind")) return(NULL)
    parts <- lapply(as.list(expr)[-1L], scalar_grid)
    if (!length(parts) || any(vapply(parts, is.null, logical(1)))) return(NULL)
    bind <- as.character(expr[[1L]])
    sizes <- vapply(parts, if (bind == "rbind") ncol else nrow, integer(1))
    if (length(unique(sizes)) != 1L) return(NULL)
    do.call(bind, parts)
  }
  grid <- scalar_grid(formula)
  if (is.null(grid) || !is.matrix(labels)) return(NULL)
  first <- which(!is.na(labels) & labels == grid[1L, 1L], arr.ind = TRUE)
  if (!nrow(first)) return(NULL)
  found <- list()
  for (i in seq_len(nrow(first))) {
    rows <- lapply(grid[, 1L], function(label) which(!is.na(labels[, first[i, 2L]]) & labels[, first[i, 2L]] == label))
    columns <- lapply(grid[1L, ], function(label) which(!is.na(labels[first[i, 1L], ]) & labels[first[i, 1L], ] == label))
    # Equality-constrained or otherwise ambiguous mappings are not guessed.
    if (any(lengths(rows) != 1L) || any(lengths(columns) != 1L)) next
    rows <- unlist(rows, use.names = FALSE)
    columns <- unlist(columns, use.names = FALSE)
    if (anyDuplicated(rows) || anyDuplicated(columns) ||
        !identical(unname(labels[rows, columns, drop = FALSE]), unname(grid))) next
    # A principal (or overlapping) block must not be exempted from checking.
    if (length(intersect(rows, columns))) return(NULL)
    found[[length(found) + 1L]] <- list(rows = rows, columns = columns)
  }
  if (!length(found)) return(NULL)
  result <- found[[1L]]
  result$rows <- if (is.null(rownames(labels))) as.character(result$rows) else rownames(labels)[result$rows]
  result$columns <- if (is.null(colnames(labels))) as.character(result$columns) else colnames(labels)[result$columns]
  result
}

# Inspect stored expressions, following references so indirect definition
# variables cannot make a cached covariance look constant. Unknown references
# are left to the unavailable-matrix handling above.
.diagnostic_has_definition_variables <- function(model, name, seen = character()) {
  if (name %in% seen) return(FALSE)
  seen <- c(seen, name)
  matrix <- model@matrices[[name]]
  if (!is.null(matrix)) {
    labels <- as.vector(matrix@labels)
    if (any(grepl("(^|[.])data[.]", labels), na.rm = TRUE)) return(TRUE)
    references <- sub("\\[.*$", "", labels[!is.na(labels) & grepl("\\[", labels)])
  } else {
    algebra <- model@algebras[[name]]
    if (is.null(algebra)) return(FALSE)
    references <- all.names(algebra@formula, functions = FALSE)
    if (any(grepl("(^|[.])data[.]", references))) return(TRUE)
  }
  references <- intersect(references, c(names(model@matrices), names(model@algebras)))
  any(vapply(references, function(ref) .diagnostic_has_definition_variables(model, ref, seen), logical(1)))
}

.diagnostic_matrix <- function(x, tolerance) {
  out <- list(dimension = 0L, status = "unavailable", minimum_diagonal = NA_real_,
              minimum_eigenvalue = NA_real_, scaled_minimum_eigenvalue = NA_real_,
              negative_diagonals = "", detail = "No nonempty square stored matrix")
  if (!is.matrix(x) || !is.numeric(x) || !nrow(x) || nrow(x) != ncol(x)) return(out)
  out$dimension <- nrow(x)
  if (any(!is.finite(x))) {
    out$status <- "nonfinite"; out$detail <- "Matrix contains nonfinite values"; return(out)
  }
  diagonal <- diag(x)
  out$minimum_diagonal <- min(diagonal)
  names <- rownames(x)
  if (is.null(names)) names <- as.character(seq_len(nrow(x)))
  out$negative_diagonals <- paste(names[diagonal < 0], collapse = ", ")
  scale <- sqrt(abs(diagonal))
  zero <- scale == 0
  if (any(zero)) scale[zero] <- sqrt(pmax(apply(abs(x[zero, , drop = FALSE]), 1L, max), .Machine$double.xmin))
  normalized <- sweep(sweep(x, 1L, scale, "/"), 2L, scale, "/")
  if (any(!is.finite(normalized))) {
    out$status <- "nonfinite"; out$detail <- "Diagonal scaling overflowed"; return(out)
  }
  if (max(abs(normalized - t(normalized))) > tolerance * max(1, max(abs(normalized)))) {
    out$status <- "not_symmetric"; out$detail <- "Scaled matrix is not symmetric within tolerance"; return(out)
  }
  out$minimum_eigenvalue <- tryCatch(min(eigen(x, symmetric = TRUE, only.values = TRUE)$values), error = function(e) NA_real_)
  out$scaled_minimum_eigenvalue <- min(eigen(normalized, symmetric = TRUE, only.values = TRUE)$values)
  out$status <- if (any(diagonal < 0)) "negative_variance" else if (out$scaled_minimum_eigenvalue < -tolerance) {
    "indefinite"
  } else if (out$scaled_minimum_eigenvalue <= tolerance) "near_boundary" else "positive_definite"
  out$detail <- "Stored matrix; diagonal-scaled eigenvalue classification"
  out
}

## Warn when the diagnostics of a new fit report issues; the fit is returned either way.
.warn_fit_issues <- function(object) {
  issues <- tryCatch(getDiagnostics(object)$issues, error = function(e) {
    paste("the diagnostics could not be computed:", conditionMessage(e))
  })
  if (length(issues)) {
    shown <- paste(utils::head(issues, 3L), collapse = "; ")
    if (length(issues) > 3L) shown <- paste0(shown, "; and ", length(issues) - 3L, " more")
    warning(structure(class = c("nlpsem_diagnostics_warning", "warning", "condition"),
                      list(message = paste0("getDiagnostics() reports ", length(issues), " issue(s) with this solution: ",
                                            shown, ". Inspect them before interpreting the estimates."),
                           call = NULL)))
  }
  object
}
