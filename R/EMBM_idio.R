# M-step for the loadings, autocorrelations and error variances of models with AR(1) errors
#
# The errors e_t are part of the state and the measurement variance is fixed at a small number (kappa). Regressing x_t - E(e_t)
# on f_t, as in Banbura and Modugno (2014), then just returns the old loadings, up to a step proportional to kappa.
# Here the complete data are the latent series y_t = c'f_t + e_t for t >= 1, of which x_t is a noisy measurement (or, for
# quarterly series, a weighted sum). Given rho, the M-step for c is a regression of y_t - rho y_{t-1} on f_t - rho f_{t-1}, thus
# c_new = c + d, where d is the regression of e_t - rho e_{t-1} on f_t - rho f_{t-1}. Then rho and the variance follow from
# e_t - d'f_t. The initial state is not changed by d, hence the terms in f_0 drop out.
#
# For quarterly series, the first observations also depend on the months before the sample, which are in the initial state. Thus
# the complete data include y_0, ..., y_{-4}, and e_0, ..., e_{-4} also change with d: the terms in f_0 stay, and the regression
# includes these months, weighted by the inverse of their initial covariance. Their initial mean is free, thus only covariances enter.
#
# kfs_res: output of SKFS()
# rho: current AR(1) coefficients
# sigma2: current innovation variances
# V_0: current covariance of the initial state
# sr: 1:r, position of f_t in the state vector
# eind: position of e_t in the state vector, for each series
# TT: number of time periods
# nq: number of quarterly series (the last ones), where e_t is followed by its 4 lags in the state vector
# Returns the change in the loadings (D), the AR(1) coefficients (rho), the innovation variances (sigma2), and the
# initial state (F_0, V_0) with new values for the errors of quarterly series
Mstep_AR1 <- function(kfs_res, rho, sigma2, V_0, sr, eind, TT, nq = 0L) {
  n <- length(eind)
  r <- length(sr)
  Zf <- kfs_res$F_smooth[, sr, drop = FALSE]
  Ze <- kfs_res$F_smooth[, eind, drop = FALSE]
  V <- kfs_res$P_smooth
  VV <- kfs_res$PPm_smooth
  F_0 <- drop(kfs_res$F_smooth_0)
  P_0 <- kfs_res$P_smooth_0
  Zfl <- Zf[-TT,, drop = FALSE] # f_{t-1} for t > 1
  Zel <- rbind(F_0[eind], Ze[-TT,, drop = FALSE]) # e_{t-1}

  # Sums over t of E(f_t f_t'), E(f_{t-1} f_{t-1}') and E(f_t f_{t-1}') + E(f_{t-1} f_t'), the latter two without f_0
  ff00 <- crossprod(Zf) + sum3(V[sr, sr,, drop = FALSE])
  ff11 <- ff00 - tcrossprod(Zf[TT, ]) - V[sr, sr, TT]
  ff01 <- crossprod(Zf[-1L,, drop = FALSE], Zfl) + sum3(VV[sr, sr, -1L, drop = FALSE])
  ff01 <- ff01 + t(ff01)
  # The same for E(f_t e_t'), E(f_{t-1} e_{t-1}') and E(f_t e_{t-1}') + E(f_{t-1} e_t')
  fe00 <- crossprod(Zf, Ze) + sum3(V[sr, eind,, drop = FALSE])
  fe11 <- fe00 - tcrossprod(Zf[TT, ], Ze[TT, ]) - V[sr, eind, TT]
  fe01 <- crossprod(Zf, Zel) + sum3(VV[sr, eind,, drop = FALSE]) +
    t(crossprod(Ze[-1L,, drop = FALSE], Zfl) + sum3(VV[eind, sr, -1L, drop = FALSE]))
  # The same for each error, including e_0, which is part of the initial state
  k <- dim(V)[1L]
  de <- eind + (eind - 1L) * k
  dind <- rep(de, TT) + rep(0:(TT-1L) * k^2, each = n) # Diagonal elements of the errors in V and VV
  ee00 <- .colSums(Ze^2, TT, n) + .rowSums(V[dind], n, TT)
  ee11 <- ee00 - Ze[TT, ]^2 - V[dind[(TT-1L)*n + seq_len(n)]] + F_0[eind]^2 + P_0[de]
  ee01 <- .colSums(Ze * Zel, TT, n) + .rowSums(VV[dind], n, TT)

  if(nq) { # Quarterly series: add the terms in f_0
    iq <- (n-nq+1L):n
    eq <- eind[iq]
    ff11q <- ff11 + tcrossprod(F_0[sr]) + P_0[sr, sr]
    ff01q <- tcrossprod(Zf[1L, ], F_0[sr]) + VV[sr, sr, 1L]
    ff01q <- ff01 + ff01q + t(ff01q)
    fe11[, iq] <- fe11[, iq] + tcrossprod(F_0[sr], F_0[eq]) + P_0[sr, eq]
    fe01[, iq] <- fe01[, iq] + tcrossprod(F_0[sr], Ze[1L, iq]) + matrix(VV[eq, sr, 1L], r, nq, byrow = TRUE)
    # Covariances of f_0, ..., f_{-4}: one column for each pair of lags
    fl <- seq_len(5L*r)
    ffl <- P_0[fl, fl]
    dim(ffl) <- c(r, 5L, r, 5L)
    ffl <- aperm.default(ffl, c(1L, 3L, 2L, 4L))
    dim(ffl) <- c(r^2, 25L)
    F_0l <- matrix(F_0[fl], r)
  }

  # Change in the loadings (one column for each series)
  D <- fe00 - fe01 %r*% rho + fe11 %r*% rho^2
  for (i in seq_len(n-nq)) D[, i] <- ainv(ff00 - rho[i] * ff01 + rho[i]^2 * ff11) %*% D[, i]
  if(nq) for (i in iq) {
    el <- eind[i] + 0:4 # e_0, ..., e_{-4}
    fel <- P_0[fl, el]
    dim(fel) <- c(r, 25L)
    W <- as.vector(ainv(V_0[el, el])) * sigma2[i]
    d <- ainv(ff00 - rho[i] * ff01q + rho[i]^2 * ff11q + as.vector(ffl %*% W)) %*% (D[, i] + fel %*% W)
    D[, i] <- d
    # Initial state: e_0 - d'f_0, ..., e_{-4} - d'f_{-4}
    F_0[el] <- F_0[el] - crossprod(F_0l, d)
    fel <- matrix(crossprod(d, fel), 5L)
    V_0[el, el] <- P_0[el, el] - fel - t(fel) + as.vector(crossprod(ffl, as.vector(tcrossprod(d))))
  }

  # Autocorrelations and variances of e_t - d'f_t
  ee00 <- ee00 + .colSums(D * (ff00 %*% D - 2 * fe00), r, n)
  dff11 <- ff11 %*% D
  dff01 <- ff01 %*% D
  if(nq) {
    dff11[, iq] <- ff11q %*% D[, iq]
    dff01[, iq] <- ff01q %*% D[, iq]
  }
  ee11 <- ee11 + .colSums(D * (dff11 - 2 * fe11), r, n)
  ee01 <- ee01 + .colSums(D * (dff01 / 2 - fe01), r, n)
  rho <- ee01 / ee11
  list(D = t(D), rho = rho, sigma2 = (ee00 - ee01 * rho) / TT, F_0 = F_0, V_0 = V_0)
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
  err = Mstep_AR1(kfs_res, diag(A)[rp1nr], diag(Q)[rp1nr], V_0, sr, rp1nr, TT)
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
