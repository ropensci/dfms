# M-step for the loadings, autocorrelations and error variances of models with AR(1) errors
#
# The errors e_t are part of the state and the measurement variance is fixed at a small number (kappa). Regressing x_t - E(e_t)
# on f_t, as in Banbura and Modugno (2014), then just returns the old loadings, up to a step proportional to kappa.
# Here the complete data are the latent series y_t = c'f_t + e_t for t >= 1, of which x_t is a noisy measurement (or, for
# quarterly series, a weighted sum). Given rho, the M-step for c is a regression of y_t - rho y_{t-1} on f_t - rho f_{t-1}, thus
# c_new = c + d, where d is the regression of e_t - rho e_{t-1} on f_t - rho f_{t-1}. Then rho and the variance follow from
# e_t - d'f_t. The initial state is not changed by d, hence the terms in f_0 drop out.
#
# kfs_res: output of SKFS()
# rho: current AR(1) coefficients
# sr: 1:r, position of f_t in the state vector
# eind: position of e_t in the state vector, for each series
# TT: number of time periods
# Returns the change in the loadings (D), the AR(1) coefficients (rho) and the innovation variances (sigma2)
Mstep_AR1 <- function(kfs_res, rho, sr, eind, TT) {
  ind <- c(sr, eind)
  r <- length(sr)
  ie <- r + seq_along(eind)
  Z <- kfs_res$F_smooth[, ind, drop = FALSE]
  Z0 <- kfs_res$F_smooth_0[ind]
  V0 <- kfs_res$P_smooth_0[ind, ind]
  V <- kfs_res$P_smooth[ind, ind,, drop = FALSE]
  VV <- kfs_res$PPm_smooth[ind, ind,, drop = FALSE]

  # Sums over t of E(z_t z_t'), E(z_{t-1} z_{t-1}') and E(z_t z_{t-1}'), where z_t = (f_t, e_t)
  S11 <- crossprod(Z[-TT,, drop = FALSE]) + rowSums(V[,, -TT, drop = FALSE], dims = 2L) # Without t = 0
  S00 <- S11 + tcrossprod(Z[TT, ]) + V[,, TT]
  S01 <- crossprod(Z[-1L,, drop = FALSE], Z[-TT,, drop = FALSE]) + rowSums(VV[,, -1L, drop = FALSE], dims = 2L)
  # e_0 is part of the initial state
  S11e <- diag(S11)[ie] + (Z0^2 + diag(V0))[ie]
  S01e <- S01[, ie, drop = FALSE] + tcrossprod(Z[1L, ], Z0[ie]) + VV[, ie, 1L]

  D <- matrix(0, length(eind), r)
  sigma2 <- rho
  for (i in seq_along(eind)) {
    j <- ie[i]
    a <- rho[i]
    G <- S00[sr, sr] - a * (S01[sr, sr] + t(S01[sr, sr])) + a^2 * S11[sr, sr]
    d <- drop(ainv(G) %*% (S00[sr, j] - a * (S01[j, sr] + S01e[sr, i]) + a^2 * S11[sr, j]))
    e00 <- S00[j, j] - 2 * sum(d * S00[sr, j]) + sum(d * (S00[sr, sr] %*% d))
    e11 <- S11e[i] - 2 * sum(d * S11[sr, j]) + sum(d * (S11[sr, sr] %*% d))
    e01 <- S01e[j, i] - sum(d * (S01[j, sr] + S01e[sr, i])) + sum(d * (S01[sr, sr] %*% d))
    rho[i] <- e01 / e11
    sigma2[i] <- (e00 - e01^2 / e11) / TT
    D[i, ] <- d
  }
  list(D = D, rho = rho, sigma2 = sigma2)
}


# Define the inputs of the function
# X: a matrix with n rows and TT columns representing the observed data at each time t.
# A: a transition matrix with size r*p+r*r.
# C: an observation matrix with size n*r.
# Q: a covariance matrix for the state equation disturbances with size r*p+r*r.
# R: a covariance matrix for the observation disturbances with size n*n.
# Z_0: the initial value of the state variable.
# V_0: the initial value of the variance-covariance matrix of the state variable.
# r: order of the state autoregression (AR) process.
# p: number of lags in the state AR process.
# i_idio: a vector of indicators specifying which variables are idiosyncratic noise variables.'

# Z_0 = F_0; V_0 = P_0
EMstepBMidio = function(X, A, C, Q, R, Z_0, V_0, r, p, n, sr, TT, rQi, rRi) {

  # Define dimensions of the input arguments
  srp = seq_len(r*p)
  rp1nr = (r*p+1L):ncol(A)

  # Compute expected sufficient statistics for a single Kalman filter sequence
  # Run the Kalman filter with the current parameter estimates
  kfs_res = SKFS(X, A, C, Q, R, Z_0, V_0, TRUE)

  # Extract values from the Kalman Filter output
  Zsmooth = kfs_res$F_smooth
  Vsmooth = kfs_res$P_smooth
  VVsmooth = kfs_res$PPm_smooth
  Zsmooth0 = kfs_res$F_smooth_0
  Vsmooth0 = kfs_res$P_smooth_0
  loglik = kfs_res$loglik

  # Perform algebraic operations involving E(Z_t), E(Z_{t-1}), Y_t, Y_{t-1} to update A_new, Q_new, C_new, and R_new

  # Normal Expectations to get Z(t+1) and A(t+1).
  tmp = rbind(Zsmooth0[srp], Zsmooth[-TT, srp, drop = FALSE])
  tmp2 = sum3(Vsmooth[srp, srp, -TT, drop = FALSE])
  EZZ = crossprod(Zsmooth[, srp, drop = FALSE]) %+=% (tmp2 + Vsmooth[srp, srp, TT])                   # E(Z'Z)
  EZZ_BB = crossprod(tmp) %+=% (tmp2 + Vsmooth0[srp, srp])                                            # E(Z(-1)'Z(-1))
  EZZ_FB = crossprod(Zsmooth[, srp, drop = FALSE], tmp) %+=% sum3(VVsmooth[srp, srp,, drop = FALSE])  # E(Z'Z(-1))

  # Update matrices A and Q
  A_new = A
  Q_new = Q

  # System matrices
  A_new[sr, srp] = EZZ_FB[sr, , drop = FALSE] %*% ainv(EZZ_BB)
  if(rQi) {
    Qsr = (EZZ[sr, sr] - tcrossprod(A_new[sr, srp, drop = FALSE], EZZ_FB[sr,, drop = FALSE])) / TT
    Q_new[sr, sr] = if(rQi == 2L) Qsr else diag(diag(Qsr), r)
  } else Q_new[sr, sr] = diag(r)

  # Loadings and AR(1) errors
  if(rRi == 2L) stop("Cannot estimate unrestricted observation covariance matrix together with AR(1) serial correlation")
  err = Mstep_AR1(kfs_res, diag(A)[rp1nr], sr, rp1nr, TT)
  C_new = C
  C_new[, sr] = C[, sr] + err$D
  A_new[rp1nr, rp1nr] = diag(err$rho)
  Q_new[rp1nr, rp1nr] = if(rRi) diag(err$sigma2) else diag(n)

  # Set initial conditions
  V_0_new = V_0
  V_0_new[srp, srp] = Vsmooth0[srp, srp]
  V_0_new[rp1nr, rp1nr] = diag(diag(Vsmooth0[rp1nr, rp1nr, drop = FALSE]))

  return(list(A = A_new,
              C = C_new,
              Q = Q_new,
              R = R, # Fixed at kappa * I
              F_0 = drop(Zsmooth0),
              P_0 = V_0_new,
              loglik = kfs_res$loglik))

}
