#' @title Generate Visualization for Fitted Model
#'
#' @description This function generates visualizations for the output of a fitted model. When a Latent Growth Curve Model
#' (LGCM) is fitted for the longitudinal process, it provides (class-specific) estimated growth status with 95\% pointwise confidence
#' intervals. When a Latent Change Score Model (LCSM) is fitted for the longitudinal process, it provides (class-specific)
#' estimated interval-average growth rate with 95\% pointwise confidence intervals and change from baseline with 95\% pointwise confidence intervals. These
#' visualizations are particularly useful for understanding the results and trajectories of different classes or groups
#' within the model.
#' Intervals use the delta method and the full estimated covariance of the growth parameters, including
#' estimated rates, knots, and covariate-adjusted means. They describe uncertainty in the model-implied
#' mean curve, not prediction intervals or simultaneous confidence bands. Bounds are not truncated to
#' the observed-data range. Intrinsic bilinear-spline curves retain the fitted smoothed loadings at the
#' expansion knot and the mean knot deviation, including their joint uncertainty. For a nonintrinsic
#' bilinear spline, an interval is omitted at the exact estimated knot when the knot has nonzero
#' uncertainty and the two slopes differ, because the derivative is not unique.
#' Multiple-group change-score plots use each group's mean observation times; mixture plots use pooled
#' mean times as a common reference grid.
#' Change curves and their intervals are relative to the first selected observation time on that grid.
#' LCSM plots use the fitted discrete change recurrence, including its midpoint approximation for exponential
#' and Jenss--Bayley curves, rather than the corresponding continuous growth curve. Selecting a subset of
#' fitted waves retains all intervening fitted increments and rebases the change to the first selected wave.
#' Rates are the fitted change between consecutive selected waves divided by their time difference, displayed
#' at the interval's ending time. Nonparametric rate plots show each rate as a horizontal segment across its
#' corresponding interval. Their intervals propagate the joint covariance of these contrasts. Waves
#' may be selected in fitted order or its reverse; arbitrary reorderings and repeated waves are rejected.
#' For two selected waves, the single interval is displayed as a point with a vertical confidence interval.
#' For one selected growth-curve wave, a dot shows the fitted level at the mean time of that wave,
#' with a vertical bar for its 95\% pointwise confidence interval when available. Known groups use their
#' own mean time at that wave; mixture classes share the pooled mean time.
#' Change-score plots require at least two distinct fitted waves.
#' For the observed curve, only finite time and outcome pairs contribute. The method depends on
#' the largest group size and the fewest distinct usable times in any represented group.
#' With one distinct time in any group, crosses show the group means at each observed time.
#' With two to four distinct times, lines connect the occasion means. The same lines are used
#' with five to nine distinct times if the largest group has at least 1,000 observations.
#' Otherwise \pkg{ggplot2} uses loess for smaller groups and a generalized additive model
#' from \pkg{mgcv} for groups of 1,000 or more (based on the largest group).
#' Current versions of ggplot2 use a linear model when the GAM is selected and mgcv is unavailable.
#' These smoothing choices apply only to the observed curve.
#'
#' @param model A fitted mxModel object. Specifically, this should be the \code{mxOutput} slot from the result returned by
#' one of the estimation functions provided by this package. The pointwise confidence intervals need the standard
#' errors of the fit. If the parameter covariance is missing or provides no usable variances,
#' the function stops before drawing intervals. Check the OpenMx standard error and Hessian settings.
#' @param nClass An integer specifying the number of latent classes for the mixture model or manifested classes for multiple
#' group model. Default is \code{NULL}, indicating a single-group model.
#' @param cluster_TIC A string or character vector representing the column name(s) for time-invariant covariate(s)
#' indicating cluster formations. Default is \code{NULL}, indicating no such time-invariant covariates are present
#' in the model.
#' @param grp_var A string specifying the column that indicates manifested classes when applicable.
#' @param sub_Model A string that specifies the (class-specific) model. Supported sub-models include \code{"LGCM"} (for latent
#' growth curve models), \code{"LCSM"} (for latent change score models), \code{"TVC"} (for latent growth curve models or latent
#' change score models with a time-varying covariate), \code{"MGM"} (for multivariate latent growth curve models or latent change
#' score models), and \code{"MED"} (for longitudinal mediation models).
#' @param y_var A string or character vector representing the prefix of the column names for the outcome variable(s)
#' at each study wave.
#' @param curveFun A string specifying the functional forms of the growth curve(s). Supported options for \code{y_model = "LGCM"}
#' include: \code{"linear"} (or \code{"LIN"}), \code{"quadratic"} (or \code{"QUAD"}), \code{"negative exponential"} (or \code{"EXP"}),
#' \code{"Jenss-Bayley"} (or \code{"JB"}), and \code{"bilinear spline"} (or \code{"BLS"}). Supported options for \code{y_model =
#' "LCSM"} include: \code{"nonparametric"} (or \code{"NonP"}), \code{"quadratic"} (or \code{"QUAD"}), \code{"negative exponential"}
#' (or \code{"EXP"}), and \code{"Jenss-Bayley"} (or \code{"JB"}).
#' @param y_model A string that specifies how to fit longitudinal outcomes. Supported values are \code{"LGCM"} and \code{"LCSM"}.
#' By default, this is \code{NULL} as this argument is only required when \code{sub_Model} is \code{"TVC"} or \code{"MGM"}.
#' @param t_var A string specifying the prefix of the column names corresponding to the time variable at each study
#' wave. For \code{sub_Model} being \code{"MGM"} or \code{"MED"}, \code{t_var} should be a character vector where
#' each element corresponds to the time variable prefix for each respective longitudinal process.
#' @param records A numeric vector representing the indices of the study waves. For \code{sub_Model} being \code{"MGM"}
#' or \code{"MED"}, \code{records} should be a list of numeric vectors, where each vector provides the indices of the
#' observed study waves for each longitudinal process.
#' @param m_var A string that specifies the prefix of the column names corresponding to the mediator variable at each time point.
#' Default is \code{NULL} as this argument is only required when \code{sub_Model} is \code{"MED"}.
#' @param x_type A string indicating the type of predictor variable used in the model. Supported values are \code{"baseline"}
#' and \code{"longitudinal"}. Default is \code{NULL} as this argument is only required when \code{sub_Model} is \code{"MED"}.
#' @param x_var A string specifying the baseline predictor if \code{x_type = "baseline"}, or the prefix of the column names
#' corresponding to the predictor variable at each study wave if \code{x_type = "longitudinal"}. Default is \code{NULL} as this
#' argument is only required when \code{sub_Model} is \code{"MED"}.
#' @param xstarts A numeric value to indicate the starting time of the longitudinal process.
#' @param xlab A string representing the time unit (e.g., "Week", "Month", or "Year") for the x-axis. Default is
#' "Time".
#' @param outcome A string or character vector representing the name(s) of the longitudinal process(es) under examination.
#'
#' @return An object of class \code{figOutput} containing a slot named \code{figures}. This slot holds a ggplot object or a list
#' of ggplot objects, each representing a figure for the fitted model. If the \code{figures} slot contains a list of ggplot objects,
#' individual figures can be visualized using the \code{show()} function.
#'
#' @seealso \code{\link{getLGCM}}, \code{\link{getLCSM}}, \code{\link{getTVCmodel}}, \code{\link{getMGM}},
#' \code{\link{getMediation}}, \code{\link{getMGroup}}, \code{\link{getMIX}}
#'
#' @export
#'
#' @examples
#' # Fitted models shipped with the package
#' # Show the OpenMx version advisory only once for these saved fits.
#' source(system.file("examples", "saved-fit-warnings.R", package = "nlpsem"), local = TRUE)
#' load(system.file("extdata", "getLGCM_examples.RData", package = "nlpsem"))
#' # Single-group bilinear spline latent growth curve model with time-invariant covariates
#' Figure1 <- with_saved_fit(getFigure(
#'   model = Math_LGCM_TIC_BLS_f@mxOutput, sub_Model = "LGCM", y_var = "M", curveFun = "BLS",
#'   y_model = "LGCM", t_var = "T", records = 1:9, xstarts = xstarts, xlab = "Month",
#'   outcome = "Mathematics"
#' ))
#' show(Figure1)
#' # Three-class mixture of bilinear spline models
#' load(system.file("extdata", "getMIX_examples.RData", package = "nlpsem"))
#' Figure2 <- with_saved_fit(getFigure(
#'   model = Math_BLS_LGCM3@mxOutput, nClass = 3, sub_Model = "LGCM", y_var = "M",
#'   curveFun = "BLS", y_model = "LGCM", t_var = "T", records = 1:9, xstarts = xstarts,
#'   xlab = "Month", outcome = "Mathematics"
#' ))
#' show(Figure2)
#' # Longitudinal mediation model: one figure per process (outcome, mediator)
#' load(system.file("extdata", "getMediation_examples.RData", package = "nlpsem"))
#' Figure3 <- with_saved_fit(getFigure(
#'   model = Med2_LGCM_BLS@mxOutput, sub_Model = "MED", y_var = "M", m_var = "R",
#'   x_type = "baseline", x_var = "ex1", curveFun = "BLS", t_var = rep("T", 2),
#'   records = list(1:9, 1:9), xstarts = xstarts, xlab = "Month",
#'   outcome = c("Mathematics", "Reading")
#' ))
#' show(Figure3)
getFigure <- function(model, nClass = NULL, cluster_TIC = NULL, grp_var = NULL, sub_Model, y_var,
                      curveFun, y_model = NULL, t_var, records, m_var = NULL, x_type = NULL, x_var = NULL,
                      xstarts, xlab = "Time", outcome = "Process"){
  if (.lacks_parameter_cov(model)){
    stop("getFigure() needs the standard errors of the fitted model for pointwise confidence intervals. ",
         "This fit lacks usable parameter covariance. Check the OpenMx standard error and Hessian ",
         "settings before refitting.", call. = FALSE)
  }
  if (sub_Model == "MGM" && length(y_var) != length(outcome)){
    stop("Please ensure provide a name for each longitudinal process!")
  }
  if (sub_Model == "MED"){
    if (x_type == "baseline" && length(outcome) != 2){
      stop("Please ensure provide a name for both longitudinal mediator and longitudinal outcome!")
    }
    else if (x_type == "longitudinal" && length(outcome) != 3){
      stop("Please ensure provide a name for longitudinal predictor, longitudinal mediator and longitudinal outcome!")
    }
  }
  if (sub_Model %in% c("LGCM", "LCSM")){
    figures <- getFitFig(model = model, nClass = nClass, cluster_TIC = cluster_TIC, grp_var = grp_var,
                         sub_Model = sub_Model, t_var = t_var, records = records, y_var = y_var,
                         curveFun = curveFun, y_model = sub_Model, xstarts = xstarts, xlab = xlab,
                         outcome = outcome)
    output <- list(figures)
  }
  else if (sub_Model == "TVC"){
    figures <- getFitFig(model = model, nClass = nClass, cluster_TIC = cluster_TIC, grp_var = grp_var,
                         sub_Model = sub_Model, t_var = t_var, records = records, y_var = y_var,
                         curveFun = curveFun, y_model = y_model, xstarts = xstarts, xlab = xlab,
                         outcome = outcome)
    output <- list(figures)
  }
  else if (sub_Model == "MGM"){
    figures_L <- list()
    for (traj in seq_along(y_var)){
      figures_L[[traj]] <- getFitFig(model = model, nClass = nClass, cluster_TIC = cluster_TIC,
                                     grp_var = grp_var, sub_Model = sub_Model, t_var = t_var[traj],
                                     records = records[[traj]], y_var = y_var[traj], curveFun = curveFun,
                                     y_model = y_model, xstarts = xstarts, xlab = xlab, outcome = outcome[traj])
    }
    output <- figures_L
  }
  else if (sub_Model == "MED"){
    figures_L <- list()
    if (x_type == "baseline"){
      traj_var <- c(y_var, m_var)
    } else {
      traj_var <- c(y_var, m_var, x_var)
    }
    for (traj in seq_along(traj_var)){
      figures_L[[traj]] <- getFitFig(model = model, nClass = nClass, cluster_TIC = cluster_TIC,
                                     grp_var = grp_var, sub_Model = sub_Model, t_var = t_var[traj],
                                     records = records[[traj]], y_var = traj_var[traj], curveFun = curveFun,
                                     y_model = "LGCM", xstarts = xstarts, xlab = xlab, outcome = outcome[traj],
                                     med_role = c("Y", "M", "X")[traj])
    }
    output <- figures_L
  }
  figOut <- new("figOutput", figures = output)
  return(figOut)
}

