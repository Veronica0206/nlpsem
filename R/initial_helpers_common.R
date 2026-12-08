#' @keywords internal
#' @noRd

## Helper: project a symmetric matrix to the nearest positive-definite matrix.
## Used to ensure residual covariance matrices (computed as Cov(GF) - B*Cov(X)*B')
## are valid when sampling variability causes small negative eigenvalues.
.ensure_pd <- function(mat, tol = 1e-6, label = ""){
  eig <- eigen(mat, symmetric = TRUE)
  if (any(eig$values < tol)){
    warning("Residual covariance matrix", if (nzchar(label)) paste0(" (", label, ")") else "",
            " had negative eigenvalues (min = ", round(min(eig$values), 8),
            "); projecting to nearest positive-definite matrix.", call. = FALSE)
    eig$values <- pmax(eig$values, tol)
    mat <- eig$vectors %*% diag(eig$values, nrow = length(eig$values)) %*% t(eig$vectors)
    mat <- (mat + t(mat)) / 2
  }
  mat
}

## Helper: convert class proportions to softmax/logit starts relative to class 1.
.mixture_weight_starts <- function(prop_starts){
  prop_starts <- as.numeric(prop_starts)
  if (!length(prop_starts)) return(prop_starts)

  if (any(!is.finite(prop_starts)) || any(prop_starts <= 0)){
    warning("Mixture proportion starts must be positive and finite; using equal softmax starts.",
            call. = FALSE)
    prop_starts <- rep(1, length(prop_starts))
  }

  prop_starts <- prop_starts / sum(prop_starts)
  c(0, log(prop_starts[-1] / prop_starts[1]))
}

## Helper: intercept-only softmax starts from provisional class labels.
.cluster_tic_intercept_starts <- function(labels, nClass){
  counts <- tabulate(as.integer(labels), nbins = nClass) + 0.5
  logits <- .mixture_weight_starts(counts)
  cbind(logits)
}

## Helper: robust multinomial-logit starts for cluster-forming TICs.
## The provisional classes come in `labels`, apart from the predictors, so a predictor column of any name
## (a column called "label" included) is read as supplied.
.cluster_tic_weight_starts <- function(dat, cluster_TIC, nClass, shrink = 0.7, labels = dat$label){
  keep <- labels %in% seq_len(nClass)
  x_raw <- dat[keep, cluster_TIC, drop = FALSE]
  labels <- labels[keep]
  complete <- stats::complete.cases(x_raw)
  x_raw <- x_raw[complete, , drop = FALSE]
  labels <- labels[complete]

  intercept_only <- .cluster_tic_intercept_starts(labels, nClass)
  n_coef <- length(cluster_TIC) + 1
  fallback <- matrix(0, nrow = nClass, ncol = n_coef)
  fallback[, 1] <- intercept_only[, 1]

  if (!length(labels) || length(unique(labels)) < 2){
    warning("Cluster TIC starts had insufficient labeled observations; using intercept-only softmax starts.",
            call. = FALSE)
    return(fallback)
  }

  x_means <- vapply(x_raw, function(col) mean(col, na.rm = TRUE), numeric(1))
  x_sds <- vapply(x_raw, function(col) stats::sd(col, na.rm = TRUE), numeric(1))
  active <- is.finite(x_sds) & x_sds > 0

  if (!any(active)){
    warning("Cluster TIC starts had no varying predictors; using intercept-only softmax starts.",
            call. = FALSE)
    return(fallback)
  }

  x_scaled <- sweep(x_raw[, active, drop = FALSE], 2, x_means[active], FUN = "-")
  x_scaled <- sweep(x_scaled, 2, x_sds[active], FUN = "/")
  # Positional predictor names, so that no predictor can share the name of the response
  colnames(x_scaled) <- paste0("x", seq_len(ncol(x_scaled)))
  fit_dat <- data.frame(label = factor(labels, levels = seq_len(nClass)), x_scaled)

  mod_nnet <- tryCatch(
    suppressWarnings(nnet::multinom(label ~ ., data = fit_dat, trace = FALSE)),
    error = function(e) NULL
  )

  if (is.null(mod_nnet)){
    warning("Cluster TIC multinomial start model failed; using intercept-only softmax starts.",
            call. = FALSE)
    return(fallback)
  }

  coef_scaled <- summary(mod_nnet)$coefficient
  if (is.null(dim(coef_scaled))){
    coef_scaled <- matrix(coef_scaled, nrow = 1)
  } else{
    coef_scaled <- as.matrix(coef_scaled)
  }
  if (!nrow(coef_scaled)){
    return(fallback)
  }

  coef_unscaled <- matrix(0, nrow = nClass - 1, ncol = n_coef)
  coef_unscaled[, 1] <- coef_scaled[, 1, drop = TRUE]
  slope_scaled <- coef_scaled[, -1, drop = FALSE]
  slope_unscaled <- sweep(slope_scaled, 2, x_sds[active], FUN = "/")
  coef_unscaled[, 1] <- coef_unscaled[, 1] - slope_scaled %*% (x_means[active] / x_sds[active])
  coef_unscaled[, 1 + which(active)] <- slope_unscaled

  coef_unscaled[, 1] <- intercept_only[-1, 1] + shrink * (coef_unscaled[, 1] - intercept_only[-1, 1])
  coef_unscaled[, -1] <- coef_unscaled[, -1, drop = FALSE] * shrink

  out <- matrix(0, nrow = nClass, ncol = n_coef)
  out[-1, ] <- coef_unscaled
  out
}

## Helper: residual-correlation starts between longitudinal processes, from the per-person curve residuals
## that getUNI.GF() attaches to its growth factors ("residuals" attribute). Residuals are paired occasion by
## occasion over the records the two processes share. Centring the raw scores at the person mean (the 0.4
## heuristic) leaves the growth trend in the deviations, so two processes that grow together looked almost
## perfectly correlated (r > 0.9 on the shipped example data although the fitted residual correlation is 0.24);
## that start made the class-specific multivariate models unfittable. Falls back to 0.3 with a warning when
## a pair has too few jointly observed residuals.
.residual_correlation_starts <- function(res_list, labels = seq_along(res_list), fallback = 0.3, clamp = 0.9,
                                         records = NULL){
  n <- length(res_list)
  out <- numeric(0)
  if (n < 2) return(out)
  for (i in seq_len(n - 1)){
    for (j in (i + 1):n){
      ri <- res_list[[i]]; rj <- res_list[[j]]
      r <- NA_real_
      if (is.matrix(ri) && is.matrix(rj) && nrow(ri) == nrow(rj)){
        # Multivariate outcomes may have different record sets. Match the actual
        # occasions, just as the residual covariance paths in the model do.
        if (is.null(records)){
          common <- seq_len(min(ncol(ri), ncol(rj)))
          ii <- jj <- common
        } else{
          common <- intersect(records[[i]], records[[j]])
          ii <- match(common, records[[i]])
          jj <- match(common, records[[j]])
        }
        ri <- ri[, ii, drop = FALSE]; rj <- rj[, jj, drop = FALSE]
        ok <- is.finite(ri) & is.finite(rj)
        if (sum(ok) > 2) r <- suppressWarnings(stats::cor(ri[ok], rj[ok]))
      }
      if (!is.finite(r)){
        warning("Residual correlation start for ", labels[i], " and ", labels[j],
                " could not be estimated from the per-person curve residuals; falling back to ", fallback, ".",
                call. = FALSE)
        r <- fallback
      }
      out <- c(out, max(min(r, clamp), -clamp))
    }
  }
  out
}

## Helper: labels of the cluster-TIC multinomial coefficients, one row per class and one column per coefficient
## (the intercept first). The class and coefficient indices are joined directly ("beta21"), as in every model
## built so far, whenever that gives each cell a label of its own. It does not with eleven or more classes and
## ten or more predictors (class 11's intercept and class 1's tenth coefficient would both be "beta110"); an
## underscore then separates the two indices ("beta11_0", "beta1_10").
.cluster_tic_labels <- function(nClass, nTIC){
  class <- rep(seq_len(nClass), times = nTIC + 1L)
  coefficient <- rep(0:nTIC, each = nClass)
  labels <- paste0("beta", class, coefficient)
  if (anyDuplicated(labels)) labels <- paste0("beta", class, "_", coefficient)
  matrix(labels, nrow = nClass)
}

## Helper: names for cluster-TIC multinomial coefficients in output, class by class from the second class on.
.cluster_tic_param_names <- function(nClass, cluster_TIC){
  as.vector(t(.cluster_tic_labels(nClass, length(cluster_TIC))[-1L, , drop = FALSE]))
}

## Helper: damp non-intrinsic BLS multivariate covariance starts for class-specific fits.
## Single-group MGM can tolerate the data-driven transformed covariance, but mixture and
## multigroup submodels are much more sensitive because each class/group uses a smaller sample.
.stabilize_class_specific_mgm_starts <- function(starts, curveFun, intrinsic, shrink = 0.6){
  if (isTRUE(intrinsic) || !curveFun %in% c("bilinear spline", "BLS")) return(starts)
  if (is.null(starts$means) || is.null(starts$covMatrix) || !is.matrix(starts$covMatrix)) return(starts)

  n_traj <- length(starts$means)
  if (!n_traj) return(starts)

  keep_idx <- unlist(lapply(seq_len(n_traj), function(traj) ((traj - 1L) * 4L + 1L):((traj - 1L) * 4L + 3L)))
  if (max(keep_idx) > nrow(starts$covMatrix)) return(starts)

  reduced_cov <- starts$covMatrix[keep_idx, keep_idx, drop = FALSE] * shrink
  starts$covMatrix[keep_idx, keep_idx] <- .ensure_pd(reduced_cov, label = "class-specific fixed-knot multivariate starts")
  starts
}

## Helper: provisional class labels for mixture starts. k-means runs on the persons whose
## growth-factor starts are complete; the remaining persons are assigned to the nearest
## class centre over their finite coordinates (or to the largest class when none is finite).
## Classes are ordered by the mean of their centres so labels are reproducible across runs.
## Each class needs at least min_size persons to compute its class-specific starting values. When
## k-means on the growth factors leaves a class smaller than that (it can isolate a few outlying
## persons, e.g. near-linear trajectories whose individual negative exponential fits have a very
## large change and a very small rate), the classes are formed on the normal scores of each growth
## factor instead, so that neither the units of a growth factor nor single persons determine them.
## When that does not help either (too few persons), the k-means classes are kept with a warning.
.provisional_class_labels <- function(growth_factor, nClass, min_size = 1L){
  gf <- as.matrix(growth_factor)
  complete <- stats::complete.cases(gf)
  if (sum(complete) < nClass){
    stop("Only ", sum(complete), " person(s) have complete growth-factor starts; at least ", nClass,
         " are needed to form the provisional classes of a mixture model.")
  }
  labels <- .kmeans_class_labels(gf, complete, nClass)
  if (min(tabulate(labels, nbins = nClass)) < min_size){
    scores <- apply(gf, 2, function(x){
      r <- rank(x, na.last = "keep", ties.method = "average")
      stats::qnorm((r - 0.5) / sum(!is.na(r)))
    })
    score_labels <- .kmeans_class_labels(matrix(scores, nrow = nrow(gf)), complete, nClass)
    if (min(tabulate(score_labels, nbins = nClass)) >= min_size) return(score_labels)
    warning("The provisional classes formed for the starting values have ",
            paste(tabulate(labels, nbins = nClass), collapse = ", "), " persons; each class needs at least ",
            min_size, " for stable class-specific starting values. Consider supplying starts, or fitting fewer ",
            "classes or fewer growth TICs.", call. = FALSE)
  }
  labels
}

.kmeans_class_labels <- function(gf, complete, nClass){
  km <- kmeans(x = gf[complete, , drop = FALSE], centers = nClass, iter.max = 100)
  order_indices <- order(apply(km$centers, 1, mean))
  labels <- rep(NA_integer_, nrow(gf))
  labels[complete] <- match(km$cluster, order_indices)
  if (any(!complete)){
    centers <- km$centers[order_indices, , drop = FALSE]
    largest <- which.max(tabulate(labels[complete], nbins = nClass))
    for (i in which(!complete)){
      ok <- is.finite(gf[i, ])
      if (!any(ok)){
        labels[i] <- largest
      } else{
        d2 <- colSums((t(centers[, ok, drop = FALSE]) - gf[i, ok])^2)
        labels[i] <- which.min(d2)
      }
    }
  }
  labels
}

## Helper: smallest provisional class that supports the class-specific starting values: the
## growth-factor covariance matrix needs one person more than there are growth factors, and the
## regression of each growth factor on the growth TICs one more than it has coefficients.
.min_class_size <- function(nGF, nTIC = 0L){
  as.integer(max(nGF + 1L, if (nTIC > 0L) nTIC + 2L else 0L))
}

## Helper: covariate effects (on growth factors, mediator or outcome, or of a TVC) that the data cannot
## determine (the regression coefficient is aliased: a covariate is constant or collinear in the persons
## used) start at 0.
.zero_aliased_effects <- function(beta){
  if (anyNA(beta)){
    warning("Covariate effect(s) could not be estimated for the starting values (constant or collinear ",
            "covariates in the persons used); starting them at 0.", call. = FALSE)
    beta[is.na(beta)] <- 0
  }
  beta
}
