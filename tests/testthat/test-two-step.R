sim_MQ_two_step <- function(TT = 600, nm = 4) {
  f <- as.numeric(arima.sim(list(ar = 0.7), TT + 4))
  XM <- outer(f, rep(0.8, nm)) + matrix(rnorm((TT + 4) * nm), TT + 4)
  q <- stats::filter(0.8 * f + rnorm(TT + 4), c(1, 2, 3, 2, 1), sides = 1)
  X <- cbind(XM, q)[-(1:4), ]
  colnames(X) <- c(paste0("m", seq_len(nm)), "q")
  X[-seq(3, TT, 3), "q"] <- NA
  X
}

test_that("two-step loadings use observed values only", {
  set.seed(1)
  TT <- 1000
  f <- as.numeric(arima.sim(list(ar = 0.7), TT))
  X <- outer(f, rep(1, 6)) + matrix(rnorm(TT * 6), TT)
  colnames(X) <- paste0("x", 1:6)
  X[sample(TT, 0.6 * TT), 1] <- NA
  mod <- DFM(X, r = 1, p = 1, em.method = "none")
  # Reference: OLS on observed rows
  Xs <- scale(X)
  ols <- sapply(1:6, function(i) coef(lm(Xs[, i] ~ 0 + mod$F_2s))[[1L]])
  expect_equal(unname(mod$C[, 1]), ols, tolerance = 1e-8)
  # All true loadings are equal
  expect_equal(mod$C[[1, 1]], mean(mod$C[-1, 1]), tolerance = 0.1)
  expect_equal(diag(mod$R), 1 - summary(mod)$R2, tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("two-step loadings of quarterly series are on the aggregated factors", {
  set.seed(11)
  X <- sim_MQ_two_step()
  mod <- DFM(X, r = 1, p = 1, quarterly.vars = "q", em.method = "none")
  Fq <- stats::filter(mod$F_2s[, 1], c(1, 2, 3, 2, 1), sides = 1)
  expect_equal(mod$C[["q", 1]], coef(lm(scale(X)[, "q"] ~ 0 + Fq))[[1L]], tolerance = 1e-8)
  # The factors explain most of the quarterly series
  res <- residuals(mod, standardized = TRUE, use.full.state = FALSE)
  expect_gt(1 - var(res[, "q"], na.rm = TRUE), 0.7)
})

test_that("summary() applies the aggregation weights to quarterly series", {
  set.seed(11)
  X <- sim_MQ_two_step()
  X <- cbind(X, q2 = -X[, "q"] + rnorm(nrow(X)))
  for (em in c("none", "BM")) {
    # The order of quarterly.vars should not matter
    mod <- suppressMessages(DFM(X, r = 1, p = 1, quarterly.vars = c("q2", "q"), em.method = em))
    res <- residuals(mod, standardized = TRUE, use.full.state = FALSE)
    R2 <- summary(mod)$R2
    expect_equal(R2, 1 - apply(res, 2, var, na.rm = TRUE), tolerance = 1e-8, ignore_attr = TRUE)
    expect_true(all(R2[c("q", "q2")] > 0.6))
  }
})

test_that("two-step loadings are not overfitted for series with very few observations", {
  for (seed in 1:5) {
    set.seed(seed)
    f <- replicate(2, as.numeric(arima.sim(list(ar = 0.7), 200)))
    X <- f %*% matrix(rnorm(12), 2) + matrix(rnorm(1200), 200)
    colnames(X) <- paste0("x", 1:6)
    X[-sample(200, 8), 6] <- NA
    expect_warning(mod <- DFM(X, r = 2, p = 1, em.method = "none"), "x6")
    expect_gt(mod$R[6, 6], 0.3)
    expect_lt(max(abs(mod$C[6, ])), 0.5)
  }
})
