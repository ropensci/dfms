# EM step for Mixed-Frequency with Idiosyncratic AR(1) Errors
# Based on MATLAB: EM_DFM_SS_idio_restrMQ.m EMstep()
#
# State vector: [factors(rpC), monthly_errors(nm), quarterly_error_lags(5*nq)]
#
# Parameters:
# X: T x n matrix of observed data (standardized, with NAs)
# A: state_dim x state_dim transition matrix
# C: n x state_dim observation matrix
# Q: state_dim x state_dim state covariance matrix
# R: n x n observation covariance matrix (fixed small value kappa)
# Z_0 (F_0): state_dim x 1 initial state vector
# V_0 (P_0): state_dim x state_dim initial state covariance
# r: number of factors
# p: number of lags in factor VAR
# n: total number of series
# nq: number of quarterly series
# sr: 1:r sequence
# TT: number of time periods
# rQi: restriction on Q (0=identity, 1=diagonal, 2=unrestricted)
# rRi: restriction on R (0=identity, 1=diagonal, 2=unrestricted)

EMstepBMMQidio <- function(X, A, C, Q, R, Z_0, V_0, r, p, n, nq, sr, TT, rQi, rRi) {

  # Dimensions
  rC <- 5L
  pC <- max(p, rC)
  rp <- r * p
  rpC <- r * pC
  nm <- n - nq

  # Index sequences
  snm <- seq_len(nm)
  srp <- seq_len(rp)
  srpC <- seq_len(rpC)

  # State block indices
  monthly_idx <- (rpC + 1L):(rpC + nm)  # Monthly AR1 errors
  # Indices for first lag of each quarterly error
  quarterly_first_idx <- rpC + nm + seq(1L, 5L * nq, by = 5L)

  # Run Kalman filter with current parameter estimates
  kfs_res <- SKFS(X, A, C, Q, R, Z_0, V_0, TRUE)

  # Extract Kalman smoother output
  Zsmooth <- kfs_res$F_smooth
  Vsmooth <- kfs_res$P_smooth
  VVsmooth <- kfs_res$PPm_smooth
  Zsmooth0 <- kfs_res$F_smooth_0
  Vsmooth0 <- kfs_res$P_smooth_0
  loglik <- kfs_res$loglik

  # ==========================================
  # Factor expectations (indices 1:rpC)
  # ==========================================
  tmp <- rbind(Zsmooth0[srpC], Zsmooth[-TT, srpC, drop = FALSE])
  tmp2 <- sum3(Vsmooth[srpC, srpC, -TT, drop = FALSE])
  EZZ <- crossprod(Zsmooth[, srpC, drop = FALSE]) %+=% (tmp2 + Vsmooth[srpC, srpC, TT])  # E(Z'Z)
  EZZ_BB <- crossprod(tmp) %+=% (tmp2 + Vsmooth0[srpC, srpC])  # E(Z(-1)'Z(-1))
  EZZ_FB <- crossprod(Zsmooth[, srpC, drop = FALSE], tmp) %+=% sum3(VVsmooth[srpC, srpC, , drop = FALSE])  # E(Z'Z(-1))

  # ==========================================
  # Update A and Q matrices
  # ==========================================
  A_new <- A
  Q_new <- Q

  # Factor transition matrix update: A(1:r, 1:rp)
  A_new[sr, srp] <- EZZ_FB[sr, srp, drop = FALSE] %*% ainv(EZZ_BB[srp, srp, drop = FALSE])

  # Factor covariance update: Q(1:r, 1:r)
  if(rQi) {
    Qsr <- (EZZ[sr, sr] - tcrossprod(A_new[sr, srp, drop = FALSE], EZZ_FB[sr, srp, drop = FALSE])) / TT
    Q_new[sr, sr] <- if(rQi == 2L) Qsr else diag(diag(Qsr), r)
  } else {
    Q_new[sr, sr] <- diag(r)
  }

  # ==========================================
  # Loadings and AR(1) errors: positions rpC+1 to rpC+nm for monthly variables, and the first
  # lag of each quarterly error: rpC+nm+1, rpC+nm+6, rpC+nm+11, ...
  # For quarterly variables, the regression is on the latent monthly series: the aggregation has no
  # parameters, and the restrictions on the lagged loadings hold by construction (as in EMstepBMMQ()).
  # ==========================================
  if(rRi == 2L) stop("Cannot estimate unrestricted observation covariance matrix together with AR(1) serial correlation")
  all_error_idx <- c(monthly_idx, quarterly_first_idx)
  err <- Mstep_AR1(kfs_res, diag(A)[all_error_idx], sr, all_error_idx, TT)
  if(!rRi) err$sigma2[snm] <- 1
  diag(A_new)[all_error_idx] <- err$rho
  diag(Q_new)[all_error_idx] <- err$sigma2
  C_new <- C
  C_new[, sr] <- C[, sr] + err$D
  C_new[-snm, seq_len(rC * r)] <- kronecker(t(c(1, 2, 3, 2, 1)), C_new[-snm, sr, drop = FALSE])

  # ==========================================
  # Update initial conditions: covariance blocks of factors, monthly errors, and the lags of each quarterly error
  # ==========================================
  V_0_new <- V_0
  V_0_new[srpC, srpC] <- Vsmooth0[srpC, srpC]
  V_0_new[monthly_idx, monthly_idx] <- diag(diag(Vsmooth0[monthly_idx, monthly_idx, drop = FALSE]), nm)
  for (i in quarterly_first_idx) V_0_new[i + 0:4, i + 0:4] <- Vsmooth0[i + 0:4, i + 0:4]

  return(list(
    A = A_new,
    C = C_new,
    Q = Q_new,
    R = R,  # R stays fixed at kappa * I
    F_0 = drop(Zsmooth0),
    P_0 = V_0_new,
    loglik = loglik
  ))
}
