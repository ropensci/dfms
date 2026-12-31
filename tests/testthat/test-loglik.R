library(collapse)

test_that("the log-likelihood is that of the joint normal distribution, with missing values", {
  set.seed(11)
  TT <- 8; n <- 4
  A <- matrix(c(0.5, 0.1, -0.2, 0.4), 2); C <- matrix(rnorm(n * 2), n)
  Q <- diag(c(1, 0.5)); R <- diag(runif(n, 0.2, 1)); F_0 <- c(0.3, -0.1); P_0 <- diag(2)
  X <- matrix(rnorm(TT * n), TT)
  X[c(2, 7, 12, 13, 21, 30)] <- NA
  X[5, ] <- NA
  # Mean and covariance of the stacked observations
  m <- matrix(0, 2, TT); V <- list(); f <- F_0; P <- P_0
  for(t in 1:TT) { f <- A %*% f; P <- A %*% P %*% t(A) + Q; m[, t] <- f; V[[t]] <- P }
  mu <- c(C %*% m)
  S <- matrix(0, n * TT, n * TT)
  for(s in 1:TT) { G <- V[[s]]; for(t in s:TT) {
    B <- C %*% G %*% t(C) + if(s == t) R else 0
    S[(t - 1) * n + 1:n, (s - 1) * n + 1:n] <- B
    S[(s - 1) * n + 1:n, (t - 1) * n + 1:n] <- t(B)
    G <- A %*% G
  } }
  x <- c(t(X)); o <- !is.na(x); e <- (x - mu)[o]; S <- S[o, o]
  ll <- -0.5 * (sum(o) * log(2 * pi) + c(determinant(S)$modulus) + sum(e * solve(S, e)))
  expect_equal(SKFS(X, A, C, Q, R, F_0, P_0, loglik = TRUE)$loglik, ll)
  expect_equal(SKF(X, A, C, Q, R, F_0, P_0, loglik = TRUE)$loglik, ll)
})

test_that("the log-likelihood is finite with many series", {
  set.seed(1)
  n <- 350; TT <- 40
  X <- as.numeric(arima.sim(list(ar = 0.7), TT)) %o% rnorm(n) + 0.1 * rnorm(TT * n)
  mod <- suppressMessages(DFM(X, r = 1))
  expect_true(is.finite(logLik(mod)) && mod$converged)
})
