# User-supplied residual-correlation starts. A single res_cor value starts every
# pair of processes and a shorter vector is recycled. The models are built from
# fixed start values and are not fitted.
.res_cor_med_data <- function() {
  dat <- data.frame(g = rep(1:2, each = 8), XB = seq_len(16) / 16)
  for (j in 1:4) {
    dat[[paste0("T", j)]] <- j - 1
    for (prefix in c("Y", "M", "X")) dat[[paste0(prefix, j)]] <- j + seq_len(16) / 10
  }
  dat
}

.res_cor_med_starts <- function(xtype) {
  process <- list(means = c(0, 1), covMatrix = diag(2), residuals = 1)
  Y <- M <- X <- process
  M$residuals <- 4
  X$residuals <- 9
  Y$beta_m <- matrix(0, 2, 2)
  Y$beta_x <- M$beta <- if (xtype == "baseline") rep(0, 2) else matrix(0, 2, 2)
  if (xtype == "baseline") X <- list(means = 0, covMatrix = matrix(1))
  list(Y = Y, M = M, X = X)
}

# Start correlations of the residual pairs, in the order outcome-mediator,
# outcome-predictor, mediator-predictor. The residual variances start at 1, 4, 9.
.res_cor_med_built <- function(res_cor, xtype = "longitudinal", container = "single") {
  nproc <- if (xtype == "baseline") 2L else 3L
  args <- list(dat = .res_cor_med_data(), t_var = rep("T", nproc), y_var = "Y", m_var = "M",
               x_var = if (xtype == "baseline") "XB" else "X", x_type = xtype, curveFun = "LIN",
               records = rep(list(1:4), nproc), starts = .res_cor_med_starts(xtype), res_cor = res_cor)
  models <- if (container == "single") {
    list(do.call(nlpsem:::getMED.mxModel, args))
  } else {
    args$starts <- rep(list(args$starts), 2)
    do.call(nlpsem:::getsub.MED, c(args, list(nClass = 2, container = container, grp_var = "g")))
  }
  lapply(models, function(model) {
    v <- model$S$values
    if (xtype == "baseline") return(v["Y1", "M1"] / sqrt(1 * 4))
    c(v["Y1", "M1"] / sqrt(1 * 4), v["Y1", "X1"] / sqrt(1 * 9), v["M1", "X1"] / sqrt(4 * 9))
  })
}

test_that("a single res_cor value starts every pair of mediation processes", {
  expect_equal(.res_cor_med_built(0.2)[[1]], rep(0.2, 3))
  # A shorter vector is recycled
  expect_equal(.res_cor_med_built(c(0.3, 0.3))[[1]], rep(0.3, 3))
  # One value per pair is used as given
  expect_equal(.res_cor_med_built(c(0.1, 0.2, 0.4))[[1]], c(0.1, 0.2, 0.4))
  # The default is unchanged
  expect_equal(.res_cor_med_built(NULL)[[1]], rep(0.3, 3))
  # A baseline predictor leaves one pair
  expect_equal(.res_cor_med_built(0.2, xtype = "baseline")[[1]], 0.2)
})

test_that("class-specific mediation models start every pair in each class", {
  for (container in c("multigroup", "mixture")) {
    built <- .res_cor_med_built(list(0.2, c(0.1, 0.2, 0.4)), container = container)
    expect_equal(built[[1]], rep(0.2, 3))
    expect_equal(built[[2]], c(0.1, 0.2, 0.4))
  }
})

test_that("a single res_cor value starts every pair of multivariate outcomes", {
  dat <- .golden_data(n = 200)
  start_cor <- function(res_cor, y_var = c("R", "M", "S")) {
    n <- length(y_var)
    st <- nlpsem:::getMULTI.initial(dat = dat, t_var = rep("T", n), y_var = y_var, curveFun = "LIN",
                                    records = rep(list(2:9), n), res_scale = rep(0.1, n), res_cor = res_cor)
    r <- stats::cov2cor(st$residuals)
    r[upper.tri(r)][order(row(r)[upper.tri(r)], col(r)[upper.tri(r)])]
  }
  expect_equal(start_cor(0.2), rep(0.2, 3))
  expect_equal(start_cor(c(0.3, 0.3)), rep(0.3, 3))
  # One value per pair follows the order of y_var: (1, 2), (1, 3), (2, 3)
  expect_equal(start_cor(c(0.1, 0.2, 0.4)), c(0.1, 0.2, 0.4))
  expect_equal(start_cor(0.2, y_var = c("R", "M")), 0.2)
})
