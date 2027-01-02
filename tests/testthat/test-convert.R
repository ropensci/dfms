library(collapse)
library(xts)

test_that("convert() to KFAS keeps missing values and reproduces the forecasts", {
  skip_if_not_installed("KFAS")
  X <- diff(BM14_M[, 1:8])
  X[nrow(X) - 0:1, 1:3] <- NA # Ragged edge
  mod <- suppressMessages(DFM(X, r = 2, p = 2))
  expect_true(mod$anyNA)
  k <- convert(mod, to = "KFAS")
  expect_identical(unattrib(is.na(k$y)), unattrib(attr(mod$X_imp, "missing")))
  fc <- sapply(predict(k, n.ahead = 3), as.numeric)
  expect_equal(unattrib(fc), unattrib(predict(mod, h = 3)$X_fcst), tolerance = 1e-6)
})

test_that("convert() does not accept models it cannot represent", {
  X <- diff(BM14_M[, 1:8])
  expect_error(convert(suppressMessages(DFM(X, r = 1, idio.ar1 = TRUE)), to = "KFAS"), "AR\\(1\\)")
  s <- BM14_Models$small
  XQ <- merge(diff(BM14_M), diff(BM14_Q))[-1, s]
  qv <- BM14_Models$series[s & BM14_Models$freq == "Q"]
  mod <- suppressMessages(DFM(XQ, r = 1, quarterly.vars = qv))
  expect_error(convert(mod, to = "KFAS"), "quarterly.vars")
  expect_error(convert(mod, to = "dlm"), "quarterly.vars")
})

test_that("convert() supports the two-step estimator", {
  skip_if_not_installed("KFAS")
  X <- na.omit(diff(BM14_M[, 1:8]))
  mod <- DFM(X, r = 2, p = 2, em.method = "none")
  fc <- sapply(predict(convert(mod, to = "KFAS"), n.ahead = 3), as.numeric)
  # KFAS runs the smoother with the final estimates, so that results differ slightly
  expect_lt(max(abs(fc - predict(mod, h = 3)$X_fcst)), 0.05)
})
