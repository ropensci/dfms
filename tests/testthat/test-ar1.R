library(collapse)
library(xts)

# Simulated data with AR(1) errors: monthly series, and optionally quarterly ones (weighted sums observed every 3rd month)
sim_ar1 <- function(seed, TT = 120, nm = 6, nq = 0, r = 1, miss = 0) {
  set.seed(seed)
  n <- nm + nq
  ar1 <- function(k, rho) replicate(k, as.numeric(arima.sim(list(ar = rho), TT + 4)))
  X <- tcrossprod(ar1(r, 0.7), matrix(rnorm(n * r, 0.8, 0.5), n)) + ar1(n, 0.5)
  if(nq) X[, nm + seq_len(nq)] <- stats::filter(X[, nm + seq_len(nq)], c(1, 2, 3, 2, 1), sides = 1)
  X <- X[-(1:4), ]
  if(nq) X[-seq(3, TT, 3), nm + seq_len(nq)] <- NA
  if(miss) X[, 1:nm][sample(TT * nm, miss * TT * nm)] <- NA
  colnames(X) <- paste0("x", seq_len(n))
  X
}
fit <- function(...) suppressWarnings(suppressMessages(DFM(..., max.missing = 1)))

# Log-likelihood of the data as a function of the loadings of the monthly series, at the estimates of the other parameters
loglik_C <- function(mod) {
  s <- mod$ss_full
  X <- unattrib(mod$X_imp)
  dim(X) <- dim(mod$X_imp)
  if(mod$anyNA) X[attr(mod$X_imp, "missing")] <- NA
  function(i, j, h) {
    s$C[i, j] <- s$C[i, j] + h
    SKFS(X, s$A, s$C, s$Q, s$R, drop(s$F_0), s$P_0, loglik = TRUE)$loglik
  }
}

test_that("the likelihood of models with AR(1) errors does not decrease and is maximal in the loadings", {
  mods <- list(fit(sim_ar1(1), r = 1, idio.ar1 = TRUE, min.iter = 400, max.iter = 400),
               fit(sim_ar1(2, r = 2, miss = 0.1), r = 2, idio.ar1 = TRUE, min.iter = 400, max.iter = 400),
               fit(sim_ar1(3, nq = 2), r = 1, idio.ar1 = TRUE, quarterly.vars = c("x7", "x8"), min.iter = 150, max.iter = 150))
  for(mod in mods) {
    expect_gt(min(diff(mod$loglik)), -1e-6)
    ll <- loglik_C(mod)
    for(i in 1:3) for(j in seq_len(nrow(mod$A))) # Gain from a Newton step in each loading
      expect_lt((ll(i, j, 1e-3) - ll(i, j, -1e-3))^2 / (8 * abs(ll(i, j, 1e-3) + ll(i, j, -1e-3) - 2 * ll(i, j, 0))), 0.01)
  }
})

test_that("the likelihood does not decrease if quarterly data start in the first month and the starting loadings are poor", {
  X <- sim_ar1(8, TT = 50, nq = 2)[3:50, ]
  s <- fit(X, r = 1, idio.ar1 = TRUE, quarterly.vars = c("x7", "x8"), min.iter = 1, max.iter = 1)$ss_full
  s$C[7:8, 1:5] <- rep(c(1, 2, 3, 2, 1), each = 2) * -0.5
  X <- fscale(X)
  loglik <- numeric(40)
  for(i in 1:40) {
    s <- dfms:::EMstepBMMQidio(X, s$A, s$C, s$Q, s$R, drop(s$F_0), s$P_0, r = 1, p = 1, n = 8, nq = 2, sr = 1, TT = 48, rQi = 2, rRi = 1)
    loglik[i] <- s$loglik
  }
  expect_gt(min(diff(loglik)), -1e-6) # Fell by 5.8 without the months before the sample in the regression
})

test_that("loadings of models with AR(1) errors are estimated", {
  mod <- fit(sim_ar1(1), r = 1, idio.ar1 = TRUE)
  expect_gt(max(abs(mod$C - mod$eigen$vectors[, 1])), 0.05)
  # Restrictions on quarterly loadings
  modq <- fit(sim_ar1(3, nq = 2), r = 1, idio.ar1 = TRUE, quarterly.vars = c("x7", "x8"))
  expect_equal(unattrib(modq$ss_full$C[7:8, 1:5]), unattrib(modq$C[7:8, 1] %o% c(1, 2, 3, 2, 1)))
})

test_that("tol does not affect the model with AR(1) errors", {
  X <- sim_ar1(1)
  expect_identical(fit(X, r = 1, idio.ar1 = TRUE, tol = 1e-2, max.iter = 25)$ss_full,
                   fit(X, r = 1, idio.ar1 = TRUE, tol = 1e-8, max.iter = 25)$ss_full)
})

test_that("restrictions and the two-step estimator work with AR(1) errors", {
  X <- sim_ar1(3, nq = 2)
  mod <- fit(X[, 1:6], r = 1, idio.ar1 = TRUE, rR = "identity", rQ = "diagonal")
  expect_equal(unattrib(diag(mod$R)), rep(1, 6))
  expect_gt(min(diff(mod$loglik)), -1e-6)
  mod <- fit(X, r = 1, idio.ar1 = TRUE, rR = "identity", quarterly.vars = c("x7", "x8"))
  expect_equal(unattrib(diag(mod$R))[1:6], rep(1, 6))
  expect_gt(min(diff(mod$loglik)), -1e-6)
  mod <- fit(X, r = 1, p = 2, idio.ar1 = TRUE, em.method = "none", quarterly.vars = c("x7", "x8"))
  expect_equal(dim(mod$e), dim(X))
  expect_length(mod$rho, 8L)
  expect_false(anyNA(predict(mod, h = 2)$X_fcst))
})

test_that("summary() and residuals() use the factor part and observed values with AR(1) errors", {
  X <- sim_ar1(3, nq = 2, miss = 0.2)
  mod <- fit(X, r = 1, idio.ar1 = TRUE, quarterly.vars = c("x7", "x8"))
  Fa <- mod$F_qml[, 1]
  common <- cbind(Fa %o% mod$C[1:6, 1], stats::filter(Fa, c(1, 2, 3, 2, 1), sides = 1) %o% mod$C[7:8, 1])
  res <- fscale(X) - common
  res <- res[-(1:4), ] # Lags of the factor are not available for the first months
  R2 <- summary(mod)$R2
  expect_equal(unattrib(R2), unattrib(1 - fvar(res)), tolerance = 0.05)
  expect_equal(unattrib(residuals(mod, standardized = TRUE, use.full.state = FALSE)[-(1:4), ]), unattrib(res))
  # Residuals are the same on both scales, and add up to the data with the fitted values
  for(full in c(TRUE, FALSE)) {
    r1 <- residuals(mod, standardized = TRUE, use.full.state = full)
    expect_equal(unattrib(r1 %r*% fsd(X)), unattrib(residuals(mod, use.full.state = full)))
    expect_equal(unattrib(r1 + fitted(mod, standardized = TRUE, use.full.state = full)), unattrib(fscale(X)))
  }
})

test_that("forecasts from the factors and AR(1) errors are those of the full state", {
  mod <- fit(sim_ar1(3, nq = 2), r = 1, idio.ar1 = TRUE, quarterly.vars = c("x7", "x8"))
  expect_equal(predict(mod, h = 6)$X_fcst, predict(mod, h = 6, use.full.state = FALSE)$X_fcst, tolerance = 1e-4) # The measurement variance is not exactly 0
})

test_that("resFUN replaces the AR(1) forecasts of the errors", {
  mod <- fit(sim_ar1(1), r = 1, idio.ar1 = TRUE)
  zero <- predict(mod, h = 3, resFUN = function(x, h) numeric(h), resAC = 0)
  expect_equal(unattrib(zero$X_fcst), unattrib(tcrossprod(zero$F_fcst, mod$C)))
  ar1 <- predict(mod, h = 3, resAC = 0, resFUN = function(x, h) x[length(x)] * mod$rho[["x1"]]^(1:h))
  expect_equal(unattrib(ar1$X_fcst[, "x1"]), unattrib(predict(mod, h = 3)$X_fcst[, "x1"]), tolerance = 1e-2)
})
