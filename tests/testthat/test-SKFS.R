
library(collapse)

NCRAN <- Sys.getenv("NCRAN") == "TRUE"

# Two-Step factor estimates from monthly BM (2014) data
X <- fscale(diff(qM(BM14_M)))
r <- 5L # 5 Factors
p <- 3L # 3 Lags
n <- ncol(X)

# Initializing the Kalman Filter with PCA results
X_imp <- tsnarmimp(X)                 # Imputing Data
v <- eigen(cov(X_imp))$vectors[, 1:r] # PCA
F_pc <- X_imp %*% v                   # Principal component factor estimates
C <- cbind(v, matrix(0, n, r*p-r))    # Observation matrix
res <- X - tcrossprod(F_pc, v)        # Residuals from static predictions
R <- diag(fvar(res))                  # Observation residual covariance
var <- .VAR(F_pc, p)                  # VAR(p)
A <- rbind(t(var$A), diag(1, r*p-r, r*p))
Q <- matrix(0, r*p, r*p)              # VAR residual matrix
Q[1:r, 1:r] <- cov(var$res)
F_0 <- var$X[1L, ]                    # Initial factor estimate and covariance
P_0 <- ainv(diag((r*p)^2) - kronecker(A,A)) %*% unattrib(Q)
dim(P_0) <- c(r*p, r*p)

## Run standartized data through Kalman filter and smoother once
kfs_res <- SKFS(X, A, C, Q, R, F_0, P_0, FALSE)

## Two-step solution is state mean from the Kalman smoother
F_kal <- kfs_res$F_smooth[, 1:r, drop = FALSE]
colnames(F_kal) <- paste0("f", 1:r)

# See that this is equal to the Two-Step estimate by DFM()
test_that("smoothed states equal the Two-Step estimate by DFM()", {
  if(NCRAN) expect_equal(F_kal, DFM(X, r, p, em.method = "none", pos.corr = FALSE)$F_2s) else expect_equal(1L,1L)
})

# Same in two parts
kfs_res2 <- with(SKF(X, A, C, Q, R, F_0, P_0, FALSE), FIS(A, F, F_pred, P, P_pred))
F_kal2 <- kfs_res2$F_smooth[, 1:r, drop = FALSE]
colnames(F_kal2) <- paste0("f", 1:r)

test_that("SKF() and FIS() give the same as SKFS()", {
  if(NCRAN) expect_equal(F_kal, F_kal2) else expect_equal(1L,1L)
})


test_that("smoothed states and covariances are those of the joint normal distribution, with missing values", {
  set.seed(11)
  TT <- 6; n <- 3; k <- 2
  A <- matrix(c(0.5, 0.1, -0.2, 0.4), 2); C <- matrix(rnorm(n * k), n)
  Q <- diag(c(1, 0.5)); R <- diag(runif(n, 0.2, 1)); F_0 <- c(0.3, -0.1); P_0 <- diag(2)
  X <- matrix(rnorm(TT * n), TT)
  X[c(2, 9, 13)] <- NA
  X[c(3, TT), ] <- NA
  # Mean and covariance of the stacked states z_0, ..., z_T
  i <- function(t) t * k + 1:k
  m <- numeric((TT + 1) * k); V <- matrix(0, (TT + 1) * k, (TT + 1) * k)
  m[i(0)] <- F_0; V[i(0), i(0)] <- P_0
  for(t in 1:TT) {
    m[i(t)] <- A %*% m[i(t - 1)]
    V[i(t), ] <- A %*% V[i(t - 1), ]
    V[, i(t)] <- t(V[i(t), ])
    V[i(t), i(t)] <- A %*% V[i(t - 1), i(t - 1)] %*% t(A) + Q
  }
  # Conditional on the observations
  x <- c(t(X)); o <- !is.na(x)
  H <- cbind(matrix(0, TT * n, k), diag(TT) %x% C)[o, ]
  K <- V %*% t(H) %*% solve(H %*% V %*% t(H) + (diag(TT) %x% R)[o, o])
  m <- m + K %*% (x[o] - H %*% m); V <- V - K %*% H %*% V
  ks <- SKFS(X, A, C, Q, R, F_0, P_0)
  expect_equal(c(ks$F_smooth_0, t(ks$F_smooth)), c(m))
  expect_equal(ks$P_smooth_0, V[i(0), i(0)])
  for(t in 1:TT) {
    expect_equal(ks$P_smooth[, , t], V[i(t), i(t)])
    expect_equal(ks$PPm_smooth[, , t], V[i(t), i(t - 1)]) # Cov(z_t, z_t-1)
  }
})

test_that("the initial state covariance solves V = A V A' + Q", {
  set.seed(5)
  k <- 6
  lag <- cbind(rbind(0, diag(k / 2 - 1)), 0) # Lagged states only
  Q <- diag(c(1, 0.5, 2, 0.1, 1e-6, 1e-6)); Q[1, 2] <- Q[2, 1] <- 0.3
  for(root in c(0.5, 0.99, 1.05)) { # The last one is not stationary
    A <- matrix(rnorm(9), 3); A <- root * A / max(Mod(eigen(A)$values))
    A <- rbind(cbind(A, matrix(0, 3, 3)), cbind(matrix(0, 3, 3), lag))
    V <- dfms:::stationary_cov(A, Q)
    expect_equal(V, A %*% V %*% t(A) + Q)
    expect_equal(c(V), c(solve(diag(k^2) - A %x% A, c(Q))))
  }
})
