# Simulated mixed-frequency data with known quarterly error variance (#111)
sim_MQ <- function(TT = 600, nm = 4, nq = 2) {
  f <- as.numeric(arima.sim(list(ar = 0.7), TT + 4))
  XM <- outer(f, rep(0.8, nm)) + matrix(rnorm((TT + 4) * nm), TT + 4)
  # Mariano-Murasawa aggregation of latent monthly series with unit error variance
  XQ <- sapply(seq_len(nq), function(i) stats::filter(0.8 * f + rnorm(TT + 4), c(1, 2, 3, 2, 1), sides = 1))
  X <- cbind(XM, XQ)[-(1:4), ]
  colnames(X) <- c(paste0("m", seq_len(nm)), paste0("q", seq_len(nq)))
  X[-seq(3, TT, 3), nm + seq_len(nq)] <- NA
  X
}

test_that("MQ model aggregates quarterly errors and recovers their variance", {
  set.seed(11)
  X <- sim_MQ()
  qv <- c("q1", "q2")
  mod <- suppressMessages(DFM(X, r = 1, p = 1, quarterly.vars = qv))

  # States: 5 factor lags, then e_t, ..., e_{t-4} for both quarterly series
  A_err <- mod$ss_full$A[6:15, 6:15]
  expect_equal(A_err, rbind(matrix(0, 2, 10), cbind(diag(8), matrix(0, 8, 2))))

  # True Var(e_t) in standardized units is 1 / Var(x). Without the shift estimates are ~19 times too large
  ratio <- diag(mod$R)[qv] * apply(X[, qv], 2, var, na.rm = TRUE)
  expect_true(all(ratio > 0.5 & ratio < 2))

  # Quarterly loadings need to be updated by EM, without material decreases in the likelihood
  init <- DFM(X, r = 1, p = 1, quarterly.vars = qv, em.method = "none")
  expect_true(all(abs(mod$C[qv, 1] - init$ss_full$C[5:6, 1]) > 1e-6))
  expect_true(all(diff(mod$loglik) > -1e-8))
})

test_that("EM likelihood of the MQ model does not decrease in short samples", {
  for (seed in 1:5) {
    set.seed(seed)
    X <- sim_MQ(TT = 60)
    for (r in 1:2) {
      # A tight tolerance keeps EM running, so the maximum number of iterations may be reached
      mod <- suppressWarnings(suppressMessages(
        DFM(X, r = r, p = 1, quarterly.vars = c("q1", "q2"), tol = 1e-12, max.iter = 150)
      ))
      expect_gt(min(diff(mod$loglik)), -1e-8)
    }
  }
})
