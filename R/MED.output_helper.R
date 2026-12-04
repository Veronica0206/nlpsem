#' @title Extract Point Estimates And Standard Errors of Longitudinal Mediation Model
#'
#' @description This function computes and returns a data frame containing point estimates and standard errors for the parameters of
#' a longitudinal mediation model.
#'
#' @param model An object representing a fitted longitudinal mediation model.
#' @param y_var A string specifying the prefix of the column names corresponding to the outcome variable at each study wave.
#' It takes the value passed from \code{getMediation()}.
#' @param m_var A string specifying the prefix of the column names corresponding to the mediator variable at each study wave.
#' It takes the value passed from \code{getMediation()}.
#' @param x_type A string indicating the type of predictor variable used in the model. Supported values are \code{"baseline"}
#' and \code{"longitudinal"}. It takes the value passed from \code{getMediation()}.
#' @param x_var A string specifying the baseline predictor if \code{x_type = "baseline"}, or the prefix of the column names
#' corresponding to the predictor variable at each study wave if \code{x_type = "longitudinal"}. It takes the value passed from
#' \code{getMediation()}.
#' @param curveFun A string specifying the functional form of the growth curve. Supported options include: \code{"linear"}
#' (or \code{"LIN"}), and \code{"bilinear spline"} (or \code{"BLS"}). It takes the value passed from \code{getMediation()}.
#' @param names A character vector specifying parameter names. It takes the value passed from \code{getMediation()}.
#'
#' @return A data frame containing the point estimates and standard errors for parameters of a longitudinal mediation model.
#'
#' @keywords internal
#' @noRd
#'
#' @importFrom OpenMx mxEval mxSE
#'
getMED.output <- function(model, y_var, m_var, x_type, x_var, curveFun, names, class_index = NULL){
  longitudinal <- x_type == "longitudinal"
  factors <- if (curveFun %in% c("linear", "LIN")) c("0", "1") else c("1", "r", "2")
  pairs <- .upper_tri_labels(factors)
  canonical <- .auto_names_MED(curveFun, x_type, x_var, m_var, y_var)
  names <- .validate_output_names(names, length(canonical))

  # Free parameters live in the parent fit. Derived quantities are algebras in the
  # appropriate submodel, but their SEs must use the full fitted parameter covariance.
  component <- if (is.null(class_index)) model else model@submodels[[class_index]]
  prefix <- if (is.null(class_index)) "" else paste0("c", class_index)
  scope <- if (is.null(class_index)) "" else paste0(component@name, ".")
  derived <- list(M_mean = paste0("muetaM", factors), Y_mean = paste0("muetaY", factors),
                  mediator = if (longitudinal) paste0("mediator", .med_3index(factors)) else
                    paste0("Mediator", pairs),
                  total = paste0("total", if (longitudinal) pairs else factors))

  # Map the published row names to exact OpenMx labels rather than relying on the
  # order of the parameter vector or on the spelling of the user's data columns.
  free <- setdiff(canonical, unlist(derived, use.names = FALSE))
  labels <- stats::setNames(free, free)
  for (role in c(if (longitudinal) "X", "M", "Y")){
    if (role == "X"){
      labels[paste0("muetaX", factors)] <- paste0("X_mean", factors)
    } else{
      labels[paste0("alpha", role, factors)] <- paste0(role, "_alpha", factors)
    }
    if (length(factors) == 3L) labels[paste0("mug", role)] <- paste0(role, "_knot")
    psi <- .med_psi_labels(role, factors, suffix = if (role == "X") "" else "_r")
    labels[psi] <- paste0(role, "_psi", pairs)
  }
  labels["residualsM"] <- paste0(m_var, "_residuals")
  labels["residualsY"] <- paste0(y_var, "_residuals")
  labels["residualsYM"] <- paste0(y_var, m_var, "_RES")
  if (longitudinal){
    labels["residualsX"] <- paste0(x_var, "_residuals")
    labels["residualsMX"] <- paste0(m_var, x_var, "_RES")
    labels["residualsYX"] <- paste0(y_var, x_var, "_RES")
  }
  raw <- .free_by_label(model, paste0(prefix, labels))
  estimate <- se <- stats::setNames(rep(NA_real_, length(canonical)), canonical)
  estimate[names(labels)] <- raw$est
  se[names(labels)] <- raw$se
  for (algebra in names(derived)){
    local_name <- paste0(prefix, algebra)
    value <- component@algebras[[local_name]]@result
    error <- mxSE(paste0(scope, local_name), model, forceName = TRUE, silent = TRUE)
    if (longitudinal && algebra == "total"){
      cells <- lower.tri(value, diag = TRUE)
      value <- value[cells]
      error <- error[cells]
    }
    rows <- derived[[algebra]]
    estimate[rows] <- as.numeric(value)
    se[rows] <- as.numeric(error)
  }
  data.frame(Name = paste0(prefix, names), Estimate = unname(estimate), SE = unname(se))
}
