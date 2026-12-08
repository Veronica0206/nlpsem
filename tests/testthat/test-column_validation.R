test_that("validate_columns catches missing y_var columns", {
  dat <- data.frame(T1 = 1, T2 = 2, Y1 = 10, Y2 = 20)
  # Y3 doesn't exist

  expect_error(
    nlpsem:::validate_columns(dat, t_var = "T", y_var = "Y", records = 1:3),
    "Column\\(s\\) not found in data:.*T3.*Y3"
  )
})

test_that("validate_columns catches missing t_var columns", {
  dat <- data.frame(T1 = 1, T2 = 2, Y1 = 10, Y2 = 20, Y3 = 30)
  expect_error(
    nlpsem:::validate_columns(dat, t_var = "T", y_var = "Y", records = 1:3),
    "Column\\(s\\) not found in data:.*T3"
  )
})

test_that("validate_columns passes when all columns exist", {
  dat <- data.frame(T1 = 1, T2 = 2, T3 = 3, Y1 = 10, Y2 = 20, Y3 = 30)
  expect_silent(nlpsem:::validate_columns(dat, t_var = "T", y_var = "Y", records = 1:3))
})

test_that("validate_columns checks growth_TIC columns", {
  dat <- data.frame(T1 = 1, Y1 = 10, ex1 = 0.5)
  expect_error(
    nlpsem:::validate_columns(dat, t_var = "T", y_var = "Y", records = 1, growth_TIC = c("ex1", "ex2")),
    "Column\\(s\\) not found in data:.*ex2"
  )
})

test_that("validate_columns checks TVC columns", {
  dat <- data.frame(T1 = 1, T2 = 2, Y1 = 10, Y2 = 20)
  expect_error(
    nlpsem:::validate_columns(dat, t_var = "T", y_var = "Y", records = 1:2, TVC = "Rs"),
    "Column\\(s\\) not found in data:.*Rs1.*Rs2"
  )
})

test_that("validate_columns checks grp_var column", {
  dat <- data.frame(T1 = 1, Y1 = 10)
  expect_error(
    nlpsem:::validate_columns(dat, t_var = "T", y_var = "Y", records = 1, grp_var = "SEX"),
    "Column\\(s\\) not found in data:.*SEX"
  )
})

test_that("validate_columns works with list records (MGM/MED)", {
  dat <- data.frame(T1 = 1, T2 = 2, R1 = 10, R2 = 20, M1 = 5, M2 = 6)
  expect_silent(
    nlpsem:::validate_columns(dat, t_var = c("T", "T"), y_var = c("R", "M"),
                     records = list(1:2, 1:2))
  )
  expect_error(
    nlpsem:::validate_columns(dat, t_var = c("T", "T"), y_var = c("R", "M"),
                     records = list(1:2, 1:3)),
    "Column\\(s\\) not found in data:.*M3"
  )
})

test_that("validate_columns handles baseline x_type", {
  dat <- data.frame(T1 = 1, Y1 = 10, M1 = 5, age = 25)
  expect_silent(
    nlpsem:::validate_columns(dat, t_var = "T", y_var = "Y", records = list(1, 1),
                     m_var = "M", x_var = "age", x_type = "baseline")
  )
  expect_error(
    nlpsem:::validate_columns(dat, t_var = "T", y_var = "Y", records = list(1, 1),
                     m_var = "M", x_var = "missing_var", x_type = "baseline"),
    "Column\\(s\\) not found in data:.*missing_var"
  )
})

test_that("validate_columns checks cluster_TIC columns", {
  dat <- data.frame(T1 = 1, Y1 = 10, gx1 = 0.5)
  expect_error(
    nlpsem:::validate_columns(dat, t_var = "T", y_var = "Y", records = 1,
                     cluster_TIC = c("gx1", "gx2")),
    "Column\\(s\\) not found in data:.*gx2"
  )
})

test_that("a class-membership predictor cannot also be a variable of the class-specific models", {
  roles <- function(...) nlpsem:::validate_cluster_TIC_roles(...)
  expect_silent(roles(NULL, sub_Model = "LGCM", y_var = "Y", records = 1:3, growth_TIC = "x"))
  expect_silent(roles("z", sub_Model = "LGCM", y_var = "Y", records = 1:3, growth_TIC = "x"))
  # A time variable is a definition variable and may also predict class membership.
  expect_silent(roles("T3", sub_Model = "LGCM", y_var = "Y", records = 1:3, growth_TIC = "x"))
  expect_error(roles(c("z", "x"), sub_Model = "LGCM", y_var = "Y", records = 1:3, growth_TIC = "x"),
               "also model: x\\.")
  expect_error(roles("Y1", sub_Model = "LCSM", y_var = "Y", records = 1:3), "also model: Y1\\.")
  expect_error(roles(c("W2", "x"), sub_Model = "TVC", y_var = "Y", records = 1:3, TVC = "W",
                     growth_TIC = "x"), "also model: W2, x\\.")
  # Multivariate and mediation models: each process has its own record set.
  expect_error(roles("M3", sub_Model = "MGM", y_var = c("R", "M"), records = list(1:2, 1:3)),
               "also model: M3\\.")
  expect_silent(roles("R3", sub_Model = "MGM", y_var = c("R", "M"), records = list(1:2, 1:3)))
  expect_error(roles("x", sub_Model = "MED", y_var = "Y", m_var = "M", x_var = "x", x_type = "baseline",
                     records = list(1:3, 1:3)), "also model: x\\.")
  expect_error(roles(c("M2", "X3"), sub_Model = "MED", y_var = "Y", m_var = "M", x_var = "X",
                     x_type = "longitudinal", records = list(1:3, 1:3, 1:3)), "also model: M2, X3\\.")
})

test_that("getMIX() rejects a column in both roles before any fitting", {
  dat <- data.frame(T1 = 0, T2 = 1, T3 = 2, Y1 = 1, Y2 = 2, Y3 = 3, x = 0.5)
  call <- function(...) getMIX(dat = dat, prop_starts = c(0.5, 0.5), sub_Model = "LGCM", t_var = "T",
                               y_var = "Y", records = 1:3, curveFun = "LIN", intrinsic = FALSE, ...)
  expect_error(call(cluster_TIC = "x", growth_TIC = "x"),
               "cluster_TIC names column\\(s\\) that the class-specific models also model: x\\.")
  expect_error(call(cluster_TIC = "Y1"), "also model: Y1\\.")
})

test_that("the role check reads x_type and sub_Model by value, as the model builders do", {
  roles <- function(...) nlpsem:::validate_cluster_TIC_roles(...)
  med <- function(cluster_TIC, x_type) roles(cluster_TIC, sub_Model = "MED", y_var = "Y", m_var = "M", x_var = "x",
                                             x_type = x_type, records = list(1:3, 1:3))
  # A named string, a factor and a protected string all build the baseline-predictor model.
  for (x_type in list("baseline", c(role = "baseline"), factor("baseline"), I("baseline"))) {
    expect_error(med("x", x_type), "also model: x\\.")
    expect_silent(med("z", x_type))
  }
  # With a longitudinal predictor the columns x1, x2 and x3 are modeled; a separate column x is not.
  long <- function(cluster_TIC) roles(cluster_TIC, sub_Model = "MED", y_var = "Y", m_var = "M", x_var = "x",
                                      x_type = c(role = "longitudinal"), records = list(1:3, 1:3, 1:3))
  expect_silent(long("x"))
  expect_error(long("x2"), "also model: x2\\.")
  expect_error(roles("x", sub_Model = factor("LGCM"), y_var = "Y", records = 1:3, growth_TIC = "x"),
               "also model: x\\.")
  expect_silent(roles("z", sub_Model = factor("LGCM"), y_var = "Y", records = 1:3, growth_TIC = "x"))
})

test_that("getMIX() rejects a baseline predictor in both roles for a plain and for a named x_type", {
  dat <- data.frame(T1 = 0, T2 = 1, T3 = 2, Y1 = 1, Y2 = 2, Y3 = 3, M1 = 1, M2 = 2, M3 = 3, x = 0.5, z = 0.1)
  # The starting values come after the role check: a call that reaches them has passed it.
  local_mocked_bindings(getMIX.initial = function(...) stop("reached the starting values"))
  call <- function(cluster_TIC, x_type) getMIX(dat = dat, prop_starts = c(0.5, 0.5), sub_Model = "MED",
                                               cluster_TIC = cluster_TIC, t_var = c("T", "T"), y_var = "Y",
                                               m_var = "M", x_var = "x", x_type = x_type,
                                               records = list(1:3, 1:3), curveFun = "LIN")
  expect_error(call("x", "baseline"), "also model: x\\.")
  expect_error(call("x", c(role = "baseline")), "also model: x\\.")
  # A separate class-membership predictor passes with either form.
  expect_error(call("z", "baseline"), "reached the starting values")
  expect_error(call("z", c(role = "baseline")), "reached the starting values")
})

test_that("the process-name checks read sub_Model and y_model by value", {
  # The pair ("A", "B") and the process "AB" would share the identifier "AB".
  dat <- data.frame(grp = rep(1:2, each = 3), T1 = 0, T2 = 1, T3 = 2)
  for (prefix in c("A", "AB", "B")) for (j in 1:3) dat[[paste0(prefix, j)]] <- j + seq_len(6) / 10
  # The starting values come after the name check: a call that reaches them has skipped it.
  local_mocked_bindings(getMIX.initial = function(...) stop("reached the starting values"),
                        getMGroup.initial = function(...) stop("reached the starting values"))
  for (sub_Model in list("MGM", c(model = "MGM"), factor("MGM"), I("MGM"))) {
    expect_error(getMIX(dat = dat, prop_starts = c(0.5, 0.5), sub_Model = sub_Model, t_var = rep("T", 3),
                        records = list(1:3, 1:3, 1:3), y_var = c("A", "AB", "B"), curveFun = "LIN",
                        intrinsic = FALSE, y_model = "LGCM"), "Ambiguous multivariate names")
    expect_error(getMGroup(dat = dat, grp_var = "grp", sub_Model = sub_Model, t_var = rep("T", 3),
                           records = list(1:3, 1:3, 1:3), y_var = c("A", "AB", "B"), curveFun = "LIN",
                           intrinsic = FALSE, y_model = "LGCM"), "Ambiguous multivariate names")
  }
  for (y_model in list("LCSM", c(model = "LCSM"), factor("LCSM"))) {
    expect_error(nlpsem:::validate_mgm_names(c("Y", "y"), y_model), "letter case")
  }
  expect_silent(nlpsem:::validate_mgm_names(c("Y", "y"), c(model = "LGCM")))
})
