# Check the public tables against the named free parameters in the fitted OpenMx
# model. Comparing with an earlier output table would reproduce a mislabeled row.
.expect_med_parameters <- function(fit, reported, raw, class_prefix = "") {
  table <- fit@Estimates
  output <- fit@mxOutput@output
  keys <- paste0(class_prefix, raw)
  rows <- match(paste0(class_prefix, reported), table$Name)
  expect_false(anyNA(rows))
  expect_true(all(keys %in% names(output$estimate)))
  expect_true(all(keys %in% rownames(output$standardErrors)))
  expect_equal(table$Estimate[rows], unname(output$estimate[keys]))
  expect_equal(table$SE[rows], unname(output$standardErrors[keys, 1]))
}

test_that("shipped mediation tables use the fitted paths, variances and indirect effects", {
  e <- .load_extdata("getMediation_examples.RData")
  baseline <- e$Med2_LGCM_BLS
  longitudinal <- e$Med3_LGCM_BLS
  .expect_med_parameters(baseline, c("residualsM", "residualsY", "residualsYM"),
                         c("R_residuals", "M_residuals", "MR_RES"))
  paths <- grep("^betaX", names(longitudinal@mxOutput@output$estimate), value = TRUE)
  expect_length(paths, 12L)
  .expect_med_parameters(longitudinal, c(paths, "residualsX", "residualsM", "residualsY",
                                          "residualsMX", "residualsYX", "residualsYM"),
                         c(paths, "R_residuals", "M_residuals", "S_residuals",
                           "MR_RES", "SR_RES", "SM_RES"))

  # The first indirect effect multiplies X1 -> M1 by M1 -> Y1. Verify its
  # uncertainty independently via the gradient of that product.
  model <- longitudinal@mxOutput
  effects <- c("betaX1M1", "betaM1Y1")
  theta <- unname(model@output$estimate[effects])
  cov <- stats::vcov(model)[effects, effects]
  row <- longitudinal@Estimates[longitudinal@Estimates$Name == "mediator111", ]
  expect_equal(row$Estimate, prod(theta))
  expect_equal(row$SE, sqrt(drop(rev(theta) %*% cov %*% rev(theta))), tolerance = 1e-6)

  custom <- paste0("row", seq_len(nrow(longitudinal@Estimates)))
  renamed <- nlpsem:::getMED.output(model, "S", "M", c(type = "longitudinal"), "R", "BLS", custom)
  expect_identical(renamed$Name, custom)
  expect_equal(renamed[c("Estimate", "SE")], longitudinal@Estimates[c("Estimate", "SE")])
})

test_that("grouped and mixture mediation tables use the actual data prefixes", {
  skip_on_cran()
  # Fixed occasions make both fits quick; both classes retain their own residuals.
  dat <- getSimData(n = 400, nT = 4, jitter = 0, sub_Model = "MED", curveFun = "LIN",
                    y_var = "Score", m_var = "Middle", x_var = "Pred", x_type = "baseline", seed = 2026)
  dat$group <- rep(1:2, length.out = nrow(dat))
  args <- list(dat = dat, sub_Model = "MED", t_var = c("T", "T"), y_var = "Score", m_var = "Middle",
               x_var = "Pred", x_type = "baseline", curveFun = "LIN", records = rep(list(1:4), 2),
               paramOut = TRUE)
  old <- options("mxOption")
  on.exit(options(old), add = TRUE)
  OpenMx::mxOption(NULL, "Default optimizer", "CSOLNP")
  grouped <- suppressMessages(do.call(getMGroup, c(args, list(grp_var = "group"))))
  expect_equal(nrow(grouped@Estimates), 62L)
  canonical <- sub("^c1", "", grouped@Estimates$Name[startsWith(grouped@Estimates$Name, "c1")])
  paths <- c("betaM0", "betaY0", "betaM0Y1")
  labels <- c(paths, "residualsY", "residualsM", "residualsYM")
  raw <- c(paths, "Score_residuals", "Middle_residuals", "ScoreMiddle_RES")
  for (prefix in c("c1", "c2")) .expect_med_parameters(grouped, labels, raw, prefix)

  custom <- paste0("row", seq_along(canonical))
  mixture <- suppressMessages(do.call(getMIX, c(args, list(prop_starts = 1, names = custom))))
  expect_identical(mixture@Estimates$Name, paste0("c1", custom))
  .expect_med_parameters(mixture, custom[match(labels, canonical)], raw, "c1")
})

test_that("new longitudinal linear mediation tables keep the two predictor paths distinct", {
  dat <- getSimData(n = 400, nT = 4, jitter = 0, sub_Model = "MED", curveFun = "LIN",
                    y_var = "Y", m_var = "M", x_var = "X", x_type = "longitudinal", seed = 921)
  old <- options("mxOption")
  on.exit(options(old), add = TRUE)
  OpenMx::mxOption(NULL, "Default optimizer", "CSOLNP")
  fit <- suppressMessages(getMediation(dat, t_var = rep("T", 3), y_var = "Y", m_var = "M",
                                      x_type = "longitudinal", x_var = "X", curveFun = "LIN",
                                      records = rep(list(1:4), 3), paramOut = TRUE))
  paths <- grep("^betaX", names(fit@mxOutput@output$estimate), value = TRUE)
  expect_length(paths, 6L)
  .expect_med_parameters(fit, c(paths, "residualsX", "residualsM", "residualsY"),
                         c(paths, "X_residuals", "M_residuals", "Y_residuals"))
})

test_that("ambiguous mediation covariance labels cannot silently constrain different paths", {
  prefixes <- list(y_var = "AB", m_var = "A", x_var = "BA", x_type = "longitudinal", curveFun = "LIN")
  args <- c(prefixes, list(dat = data.frame(), records = rep(list(1:4), 3), t_var = rep("T", 3)))
  message <- "Ambiguous mediation residual covariance label ABA_RES for YM and MX"
  expect_error(do.call(getMediation, args), message, fixed = TRUE)
  expect_error(do.call(getMGroup, c(args, list(sub_Model = "MED", grp_var = "group"))), message, fixed = TRUE)
  expect_error(do.call(getMIX, c(args, list(sub_Model = "MED", prop_starts = 1))), message, fixed = TRUE)
  expect_error(do.call(getSimData, c(prefixes, list(sub_Model = "MED"))), message, fixed = TRUE)
  # AB is a valid process name when its variance AB_residuals and the
  # contemporaneous A/B covariance AB_RES refer to different labels.
  expect_invisible(nlpsem:::validate_med_names("A", "B", "AB", "longitudinal"))
  # A baseline column is not a longitudinal residual process.
  expect_invisible(nlpsem:::validate_med_names("AB", "A", "BA", "baseline"))
})
