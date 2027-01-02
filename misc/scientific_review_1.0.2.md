# Scientific review of dfms 1.0.2 (release candidate)

> **Status note (31 December 2026, written after the review).** This is the unedited report of an AI review (Claude Opus) of the 1.0.2 release candidate, which was not released. It was followed up in version 1.1.0. Only file paths were removed.
>
> **Checked again with separate scripts.** Findings 1 to 3, 5 to 15 and the first three errors in 18 were reproduced or confirmed in the code. Milder than reported: the gain in accuracy from finding 1 varies (error of the common component 0.095 to 0.091 in one simulation, 23-32% lower in a later one with the final code, and no gain in one-step forecasts), and finding 7 depends on the design (R² of the factors 0.75-0.91 against 0.89-0.93 for BM). Findings 16 (inflated r with quarterly series) and 17 were not checked again.
>
> | Finding | In 1.1.0 |
> |---|---|
> | 1 | Fixed: exact M-step for the loadings, `Mstep_AR1()`. For quarterly series it includes the months before the sample, as pointed out by @charlescoverdale in #111 |
> | 2 | Fixed: rows with any data at the end are kept, message if empty ones are removed |
> | 3, 5, 6, 8, 9, 11, 12, 15, 18 | Fixed |
> | 4 | Missing values and two-step models fixed; error for MQ and AR(1) models, which are not supported |
> | 7 | Warning, as the DGR algorithm has no treatment of missing data |
> | 10, 14, 16 | Documented in `?DFM` and `?ICr`; formulas in `?ICr` corrected |
> | 13 | Warning; published values of the target are used |
> | 17 | `loglik` documented, starting covariance of MQ + AR(1) fixed. The starting states of DGR and of the two-step filter are unchanged, because the effect is negligible and results for complete data would change |
> | 19 | Fixed, except that compact fitted values of quarterly series still use zeros for lags before the sample |

Candidate: the `development` branch at version 1.0.2 (commit 07f94af). All `R/` and `src/` files were read in full and compared with the BM14 MATLAB code (`EM_DFM_SS*.m`, `runKF*.m`, `News_DFM_ML.m`, `remNaNs_spline.m`, `para_const.m`), section 2 of the BM14 paper and the DGR code (`DynFA.m`).

Scripts (`tNN_*.R`) and outputs (`tNN*.out`) named below were temporary and are not part of the repository. The main tools there are an exact joint-Gaussian calculation of smoothed states and likelihood (`util.R`) and a check that each parameter block is at its likelihood maximum (`gc.R`). Unless marked "by reading", every finding was confirmed by a run.

Terms used below:
- LL: log-likelihood.
- MQ: mixed monthly/quarterly model (`quarterly.vars`).
- AR(1) model: `idio.ar1 = TRUE`.
- kappa: the small fixed measurement variance in AR(1) models.
- Category (a): dfms departs from BM14 and is wrong. (b): departs and is right. (c): follows BM14 (or DGR) and both are questionable.

## Summary

- The core is right: Kalman filter, smoother, EM without AR(1) errors (monthly and MQ), the `news()` decomposition and default forecasts. The estimation changes made in 1.0.2 are correct.
- The most serious scientific problem comes from BM14 itself. With `idio.ar1 = TRUE` the loadings are practically never estimated and stay at their starting (PCA) values.
- Several options and output functions return wrong numbers without a warning (findings 2 to 9).
- None of the findings is a regression introduced by 1.0.2.

| # | Finding | Severity | Cat. | Fix changes estimates? |
|---|---|---|---|---|
| 1 | AR(1) models: loadings stay at starting values | wrong results | c | yes, all AR(1) models |
| 2 | Sparse last months dropped by default; forecasts then refer to the wrong month | wrong results | a | only if such rows exist |
| 3 | `summary()` R² of quarterly series wrong in MQ + AR(1) | wrong results | a | no |
| 4 | `convert()` wrong with missing data, MQ, AR(1) | wrong results | a | no |
| 5 | `method = "2s"` returns QML results | wrong results | a | no |
| 6 | `predict(resFUN=)` double counts AR(1) errors | wrong results | a | no |
| 7 | `em.method = "DGR"` treats missing values as zeros | wrong results | a | only that option |
| 8 | `rR = "none"` gives meaningless estimates | wrong results | a | only that option |
| 9 | `tol` also sets kappa in AR(1) models | wrong results if `tol` is changed | a | only if `tol` is not 1e-4 |
| 10 | Two-step MQ: `predict()` uses other matrices than those reported | inconsistency | a | forecasts only |
| 11 | `residuals()` returns different objects for AR(1) models | inconsistency | a | no |
| 12 | LL constant with missing data; overflow for large n | inconsistency | a/c | no, except stopping in extreme cases |
| 13 | `news()` ignores data revisions without saying so | document | c | no |
| 14 | Default stopping rule is loose | document | c | yes if changed |
| 15 | Fallback for short quarterly series has no effect | wrong in rare cases | a | rare cases |
| 16 | `ICr()` formulas misprinted; r too high with MQ data | document | a | no |
| 17 | Small timing and reporting points | minor | a/c | negligible |
| 18 | Argument combinations that fail with obscure errors | minor | a | no |
| 19 | Errors in the vignettes and help pages | minor | a | no |

## Findings

### 1. With `idio.ar1 = TRUE` the loadings are practically never estimated

**Affected:** every `idio.ar1 = TRUE` model, monthly and MQ. **Severity:** wrong results. **Category (c)**, in the code since AR(1) errors were added in March 2023. **Certainty:** very high for the problem, high for the proposed fix.

**Where:** `R/EMBM_idio.R:67-94`, `R/EMBM_MQ_idio.R:124-182`; kappa is set in `R/init_cond.R:66, 278`. MATLAB: `EM_DFM_SS_idio.m:139-151, 245` and `EM_DFM_SS_idio_restrMQ.m:157-191, 319` (R = 1e-4). Paper: eqs. (14)-(15) and the loadings update that follows.

**Why:** the errors e are states, so given the data x − e = C_old f + ξ with Var(ξ) = kappa. The update regresses x − e on f and therefore returns C_old plus a term of order kappa/σ². As kappa goes to 0, EM cannot move C at all. More iterations do not help in practice.

**Evidence:**
- Simulated monthly model (`t04_idio.R`, `t04a.out`): largest change of any loading from PCA is 1.9e-4 after 26 iterations and 0.02 after 3000. The A, rho, Q and σ² blocks are at their maximum; the C block is not.
- MQ + AR(1) shows the same (`t05b.out`).
- BM14 monthly data, r = p = 2 (`t14_real.R`, `t14.out`). "Proper step" is the corrected update described under Fix:

| | LL, dfms default stop | LL, dfms 300 its | LL, proper step 5 its | LL, proper step 100 its | max change of C: dfms / proper |
|---|---|---|---|---|---|
| small (n = 10) | −4074.8 | −4069.3 | −4056.6 | −4046.8 | 0.0007 / 0.40 |
| medium (n = 39) | −15994.8 | −15981.7 | −15904.9 | −15893.0 | 0.0005 / 0.13 |

- Canonical correlations between the dfms factors and the proper-step factors: 0.994 and 0.903 (small), 0.996 and 0.989 (medium).
- Monte Carlo, 15 samples per setting, T = 150, r = 1, rho = 0.7 (`t06_fix.R`, `mc_*.rds`): mean squared error of the common component relative to its variance, dfms → proper step:

| | no missing | 30% missing |
|---|---|---|
| n = 8 | 0.41 → 0.32 | 0.64 → 0.51 |
| n = 25 | 0.15 → 0.10 | 0.24 → 0.14 |

  The proper step was better in 80 to 100% of samples, with LL higher by 11 to 29 on average.
- The factors themselves are less affected than the loadings (factor R² 0.706 → 0.726 for n = 8, 0.924 → 0.927 for n = 25), and AR(1) models still recover factors slightly better than models without AR(1) errors. For the common component with n = 25, however, the current AR(1) option is no better than leaving it off (error 0.153 versus 0.157 without missing data, 0.240 versus 0.227 with).

**Fix:** use the same idea as the #113 quarterly step, treating y_t = C f_t + e_t as the complete data. For each series, regress e_t − ρe_{t−1} on f_t − ρf_{t−1} using smoothed moments, add the coefficient to C, then update ρ and σ² with the adjusted errors. My prototype never lowers the LL. The quarterly version is not written or tested. This changes the estimates of all AR(1) models, so it belongs in its own release. For 1.0.2: state in `?DFM` that loadings stay close to their PCA starting values.

### 2. Months at the end with more than 80% missing are dropped by default

**Affected:** anyone nowcasting with a sparse last month, all models. **Severity:** wrong results (forecast dates). **Category (a)**, since 2021. **Certainty:** very high.

**Where:** `R/DFM.R:437-441`, `R/utils.R:264-287`. BM14 uses the 80% rule only for starting values. Its EM drops only fully missing rows and its final filter runs on all of y (`EM_DFM_SS_restrMQ.m:54-76`). Using these sparse observations is the main selling point of BM14.

**Evidence:**
- BM14 small model with only `pms_pmi` and `euro325` released in the last month, 86% missing (`t10_bm14.R rm`, `t10_rm.out`). Row 353 is dropped and the only message is "Converged after 26 iterations". `predict(h = 1)` for GDP then returns −1.308, which is for month T, not T+1. With `max.missing = 1` the T+1 forecast is −0.538.
- `news()` with 1 of 10 series released in the old last month (`t15_newsrow.R`): `t.fcst` becomes 99 instead of 100, the revision is 1.74 with no releases listed, versus −0.90 with 3 releases when `max.missing = 1`.
- `man/news.Rd:112-118` documents this for `news()`; `?DFM` and `?predict.dfm` do not. On the original BM14 data only the empty first row is dropped.
- By reading: `na.rm.method = "all"` also removes rows inside the sample, which breaks the time spacing of the VAR.

**Fix:** apply the rule only to the starting values. Minimum for 1.0.2: a message when rows with some data are dropped at the end, naming `max.missing = 1`. Estimates change only for data with such rows.

### 3. `summary()` R² of quarterly series is wrong for MQ + AR(1)

**Severity:** wrong results. **Category (a).** **Certainty:** very high.

**Where:** `R/methods.R:100-105`. The code uses the monthly latent error `e` instead of the (1,2,3,2,1) weighted error.

**Evidence:**
- BM14 small model (`t18.out`): R² shown as 0.99, 1.00, 0.99, 0.99; correct values are 0.70, 0.85, 0.56, 0.34. Simulated: 1.00/1.00 shown versus 0.75/0.71 (`t08.out`).
- NEWS 1.0.2 says the R² of quarterly series is fixed. That holds only without AR(1) errors.
- Related: in monthly AR(1) models `e` includes smoothed values in missing periods. A series with 60% missing shows R² 0.69 versus 0.21 on observed values (`t12.out`).

**Fix:** compute residuals as x minus the factor part, on observed values, for all models. No estimates change.

### 4. `convert()` is wrong for missing data, MQ and AR(1) models

**Severity:** wrong results. **Category (a)**, new in 1.0.1. **Certainty:** very high.

**Where:** `R/convert.R:63-94`.

**Evidence** (`t09_convert.R`, `t09.out`; KFAS against dfms):

| Model | max factor difference (sd of F) | max forecast difference (sd units) |
|---|---|---|
| complete monthly data | 0.09, first period only (1.6) | 1e-16 |
| 30% missing + ragged edge | 2.74 (1.4) | 0.42 |
| MQ | 7.98 (1.5) | 0.86 |
| AR(1) | 0.45 (1.6) | 0.45 |
| two-step | error | error |

- Missing data: `y` is the imputed data (line 81), so the model contains no NAs. `man/convert.Rd:50` says the original missing values are restored.
- MQ: lags, weights and error states are left out. AR(1): rho is ignored and the innovation variance is used as H.
- The initial state uses smoothed values, which uses the data twice. The effect fades after the first periods.

**Fix:** restore NAs, and build from `ss_full` with a1 = A F_0 and P1 = A P_0 A' + Q. Minimum for 1.0.2: restore NAs and `stop()` for MQ, AR(1) and two-step.

### 5. `method = "2s"` on a QML fit returns QML results

**Affected:** `fitted()`, `residuals()`, `predict()` with the default `use.full.state = TRUE`. **Severity:** wrong results. **Category (a)**, since 1.0.0 (db1f40c). **Certainty:** very high.

**Where:** `R/methods.R:365-376, 996-1014`. `ss_full` holds only the QML run but is used for any method except `"pca"`.

**Evidence** (`t08.out`): `fitted(m, "2s") - fitted(m, "qml")` is exactly 0. With `use.full.state = FALSE` it is up to 0.78 (monthly), 7.06 (MQ) and 0.48 (AR(1)). `predict()` returns two-step factors followed by QML forecasts.

**Fix:** use `ss_full` only if `method` is the one it was built with. No estimates change.

### 6. `predict(resFUN=)` double counts AR(1) errors

**Affected:** `idio.ar1 = TRUE` with `resFUN` and default `use.full.state`. **Severity:** wrong results. **Category (a)**, since 1.0.0. **Certainty:** very high.

**Where:** `R/methods.R:1052-1062` with `:431-439`. The full-state forecast already contains ρ^h e_T. `residuals(standardized = TRUE)` then returns `e` again and its forecast is added on top.

**Evidence:** simulated series x5, h = 1: factors only 0.157, full state −0.273, with `resFUN` −0.703 (`t09.out`). BM14 small: `ecs_ec_sent_ind` 0.940 becomes 1.497 (`t18.out`).

**Fix:** use the residuals that remain after the full state, or ignore `resFUN` with a warning for AR(1) models.

### 7. `em.method = "DGR"` with missing data treats missing values as zeros

**Severity:** wrong results. **Category (a)**; DGR's code has no missing data. Since 2021. **Certainty:** very high.

**Where:** `src/EM_algorithm.cpp:32-34`, `R/EMDGR.R:21, 30`, `R/DFM.R:562-564`. The comment there ("it's like skipping those obs") is not true, because the factor moments are summed over all periods. This is the same mistake that #112 fixed for the two-step estimator.

**Evidence** (`t09.out`):
- Series x1 with 10/30/50% missing: sd of its common component 0.78/0.58/0.43, versus 0.89 with full data and about 0.86 with BM.
- 30% missing at random in all series: R² with the true factors 0.21 (BM 0.81, two-step 0.81), LL falls from −2152 to −2404, and `converged = TRUE`.

`"auto"` picks BM when there are NAs, so only an explicit `"DGR"` is affected. `?DFM` says only that missing values are "not explicitly accounted for".

**Fix:** stop, or switch to BM with a warning.

### 8. `rR = "none"` gives meaningless estimates

**Severity:** wrong results. **Category (a)**; BM14 allows only a diagonal R. Since 2021/2022. **Certainty:** very high.

**Where:** `R/EMBM.R:59-72`, `R/EMBM_MQ.R:101-116`, `R/EMDGR.R:31`.
- `R_new[R_new < 1e-7] = 1e-7` replaces every negative covariance, not only small variances.
- The BM versions remove only the diagonal of the old R for observed series, so the old off-diagonals are added again every period and grow.

**Evidence** (`t02_3.out`, `t03.out`): eigenvalues of R range from −0.06 to 0.74 after one iteration and from −67 to 90 after 100. LL goes −570, −634, −9437 at iterations 1, 2 and 5. In MQ the LL reaches +355492 and the fit is reported as converged without a warning.

**Fix:** disallow it. A correct full R is possible for complete data, but the model is then barely identified.

### 9. `tol` also sets kappa in AR(1) models

**Severity:** wrong results if `tol` is changed; undocumented. **Category (a)**; BM14 fixes 1e-4. Since 2023-03-27 (9c09f49). **Certainty:** very high.

**Where:** `R/init_cond.R:66, 278`, passed from `R/DFM.R:470, 473`.

**Evidence** (`t04b.out`): after 100 iterations the largest change in loadings is 0.051, 7.6e-4 and 7.6e-8 for `tol` = 1e-2, 1e-4 and 1e-8. Tightening convergence freezes the loadings even harder.

**Fix:** a separate constant of 1e-4. Nothing changes at the default `tol`.

### 10. Two-step MQ: reported matrices are not the ones used for forecasts

**Affected:** `em.method = "none"` with `quarterly.vars`; slightly with AR(1). **Severity:** inconsistency. **Category (a).** **Certainty:** very high.

**Where:** `R/DFM.R:9-45`. `ss_full` keeps the starting matrices while the reported A, C, Q, R are re-estimated.

**Evidence** (`t12.out`): A[1,1] is 0.811 reported and 0.783 used. The h = 1 forecast of quarterly x7 is 0.289 with the full state and 0.544 without. In two-step fits `diag(R)` for quarterly series is the variance of the aggregated error (0.34); in EM fits it is the monthly one (0.016). That factor of about 20 is not documented.

**Fix:** build `ss_full` from the reported matrices and document the scale of R.

### 11. `residuals()` returns different things for AR(1) models

**Severity:** inconsistency. **Category (a).** **Certainty:** very high.

**Where:** `R/methods.R:431-439`. `standardized = TRUE` always returns `e` and ignores `method` and `use.full.state`. `standardized = FALSE` returns x − Cf − e, which is practically 0.

**Evidence** (`t08.out`): the two differ in scale by factors of several hundred to several thousand. Standardized fitted plus residuals miss x by up to 2.8 sd. Quarterly standardized residuals are the monthly latent error (scale 0.12 of the right one), which also affects `plot(type = "residual")`.

**Fix:** same definition in both cases. No estimates change.

### 12. Log-likelihood: constant with missing data, and overflow for large n

**Where:** `src/KalmanFiltering.cpp:31, 88-89, 204, 261-262`. **Certainty:** very high.

- **Constant.** Every period subtracts n·log(2π) even when fewer series are observed. LL is too low by ½·log(2π) per missing value: −2149.95 versus the exact −1854.05 in an MQ example (`t08.out`). This affects the level of `logLik()` and slightly the relative stopping rule, not the estimates for given iterations. (a), since 2022.
- **Overflow.** `det(S)` over- or underflows for large n. With n = 300 and 400, T = 100 and low noise, LL is Inf and EM runs to `max.iter` (`t11.out`). When the determinant underflows to 0 the period is skipped silently. BM14's `log(det(iF))` has the same weakness (c).

**Fix:** use the number of observed series and `log_det`. Estimates change only where the stopping point changes.

### 13. `news()`: revisions of published data are ignored without a warning

**Severity:** document. **Category (c)**; the paper explicitly sets revisions aside. **Certainty:** very high.

**Where:** `R/methods.R:721-744` and the release search in `news()`; `News_DFM_ML.m:13-21`.

- If an already published value changes, the impacts no longer add up to the revision: −0.623 versus −0.350 (monthly), 5.35 versus 0.70 (MQ). With only a revision and no new release, the forecast changes by 0.175 and all impacts are 0 (`t07.out`). `man/news.Rd:94-95` states equality.
- If the target is published and unchanged in both vintages, `y_old` is the smoothed fit and a false "news" item appears (−0.036 in the example).
- With `rR = "none"` the decomposition is also off (`methods.R:693`, `News_DFM_ML.m:83-87`). This disappears if finding 8 is fixed by disallowing the option.

**Fix:** warn when common observations differ between vintages. If the target is in the old vintage, use its published value.

### 14. The default stopping rule is loose

**Severity:** document. **Category (c)**; it is BM14's own rule. **Certainty:** very high.

**Evidence** (`t10_tol.out`), BM14 small MQ model, default stop at iteration 26 against 1500 iterations:

| | LL | max difference in GDP fit (sd 0.58) | same, last 6 months |
|---|---|---|---|
| no AR(1) | −5541.6 → −5540.6 | 0.17 | 0.016 |
| AR(1) | −5385.9 → −5361.6 | 1.51 | 0.19 |

The AR(1) row mostly reflects finding 1. In a simulated panel with n = 60 the default was fully adequate (`t16.out`).

**Fix:** a sentence in `?DFM` recommending a smaller `tol` for small n, after finding 9 is fixed.

### 15. The fallback for short quarterly series has no effect

**Severity:** wrong in rare cases (fewer than 5r + 2 quarterly observations). **Category (a)**, since 2023 (cdb1fb1). **Certainty:** very high.

**Where:** `R/init_cond.R:98-101, 179-182`. The index of observed values is computed before the imputed series is put in, so the imputed values are never used. MATLAB recomputes it (`EM_DFM_SS_restrMQ.m:258-265`). `two_step_loadings()` does this correctly.

**Evidence** (`t11.out`, r = 4): with 12 observations the loadings are −57, −23, −81, −46 instead of about 0.05. With 18 or more they are normal.

**Fix:** recompute `nna` after the replacement.

### 16. `ICr()`

- The code is right and matches Bai and Ng to 3e-15 (`t11.out`). The formulas for IC1 and IC2 in `man/ICr.Rd:46-47` have "+ ln(...)" where the penalty should be multiplied: r · (n+T)/(nT) · ln(...). **Minor.**
- With quarterly series in the data, spline interpolation inflates the suggested r. True r = 2: mean suggestions 2/2/2 with 30 monthly series, 3.7/3.2/4.5 when 10 of them are quarterly, 2.4/2.0/2.8 on the 20 monthly ones alone. **Worth documenting:** run `ICr()` on the monthly series.

### 17. Small timing and reporting points (minor)

- **`loglik` belongs to the parameters before the last update** (`R/DFM.R:566-592, 658`), while the help page says it is that of the reported model. Differences 0.0001 to 0.09 (`t08.out`). The factors do belong to the returned parameters.
- **DGR starting state** (`src/EM_algorithm.cpp:46-47, 54-55`). The smoothed state at t = 1 is reused as the state at t = 0; DGR's own filter uses t = 1. LL can fall by about 1e-4 and ends 0.5 below BM. Forecasts differ by at most 0.004 sd (`t16.out`). This is the default for complete data.
- **Two-step starting state** (`R/init_cond.R:23`). The state at t = p is used at t = 0. The effect is 0.08 at t = 1 and gone by t = 6 (`t17.out`).
- **MQ + AR(1) starting covariance** (`R/EMBM_MQ_idio.R:187`). Uses `Vsmooth[,,1]`. MATLAB's index 1 is t = 0, so it should be `Vsmooth0`. LL never fell over 300 iterations in 6 samples (`t17.out`), so the effect is negligible.

### 18. Argument combinations that fail with obscure errors (`t03.out`, minor)

- `rQ = "diagonal"` with `r = 1`: "number of items to replace..." (`R/init_cond.R:20`, `R/EMBM.R:35`; `diag()` of a scalar).
- `idio.ar1 = TRUE` with `rR = "identity"`: "object 'res_AC1' not found" (`R/init_cond.R:41-54`). With MQ it runs, but LL drops by about 140 in one step; I did not trace why.
- MQ + AR(1) with `em.method = "none"` always fails (`R/DFM.R:512`).

### 19. Errors in the vignettes and help pages (minor)

- **Introduction vignette, data logged more than once.** The printed `head(BM14_Q)` (line 352) shows gdp 2.632160, which is log(log(gdp)), before the code takes logs again. The printed `ip_tot_cstr` growth (line 474) equals the difference of the triple log (`t13_vig.R`). The vignette was apparently knitted repeatedly in one session. All MQ, AR(1) and news output shown there is affected; rebuild it in a fresh session.
- **Theory vignette (PDF):**
  - The transition block for the quarterly errors is written as an identity I^q (eq. 40). It must be a shift matrix with zeros in the first row block, which is the same mistake as bug #111.
  - The stacked state should end at f_{t−p+1}, not f_{t−p}.
  - Lagged loadings need q ≤ p − 1, not q < r − 1.
- **`?DFM`:**
  - `check.increased` is described the wrong way round (`man/DFM.Rd:60`).
  - It is not stated that a quarterly value must sit in the third month of its quarter.
- **Compact fitted values** of quarterly series use zeros for missing lags in the first 4 months.

## Checked and found correct

- **Filter and smoother:** states, covariances, lag-one covariances, t = 0 values and LL (apart from finding 12) agree with a direct joint-Gaussian calculation to about 1e-14, with complete data, random gaps, empty rows and gaps at both ends (`t01_kfs.R`).
- **EM without AR(1), BM:** LL never falls and all parameter blocks are at their maximum at convergence, for complete and missing data, all `rQ`, and `rR` diagonal or identity (`t02_1.out`, `t02_4.out`).
- **MQ without AR(1), including #111 and #113:** same result, gradients below 3e-4 (`t05a.out`). Over 12 further samples LL never fell in any of the four BM variants (`t12.out`).
- **AR(1) models:** A, rho, Q and σ² updates are right; only C is not.
- **State-space set-up:** aggregation weights, restriction matrix, division by 19 and error blocks match MATLAB (by reading and by the likelihood checks).
- **Two-step (1.0.2 change):** the monthly estimator equals my own PCA + VAR + smoother to 3e-15. The loading of a series with 50% missing is no longer shrunk (−0.356 versus −0.354 with full data) (`t16.out`).
- **`news()`:** old and new forecasts and the sum of impacts are exact to 1e-10 in six model types, for targets before, at and after the releases, with no data revisions and diagonal R (`t07.out`).
- **`predict()`** (without `resFUN`) equals my own recursion in every model. Fitted plus residuals equals x on the original scale. The order of `quarterly.vars` no longer matters. R² is right in all models except those in finding 3 (`t08.out`).
- **Package tests:** 99 checks, 0 failures, 8 skipped, run on my copy.

## Not checked

- MATLAB and Octave are not available, so BM14's code was compared by reading and by my own calculations, not by running it.
- The Julia, R and Python ports were not run. The bundled Python file also fixes the measurement variance at 1e-4, so it probably shares finding 1 (by reading only).
- BM14's appendix derivations were not read closely.
- The proper loadings step (finding 1) was written and tested for monthly models only.
- `news()` was not tested separately with raw data as `comparison` or with several targets at once.
- Non-stationary VAR estimates, where the starting covariance can be invalid, were not tested.
- I skimmed the earlier AI notes at the end. They contained nothing that changes a finding. `news_review_report.md` finds no deviations, which holds only without data revisions.

## Odd but right (please do not "fix")

- **Quarterly loadings step (#113)** differs from BM14's restricted regression, which ignores the covariance between factors and errors. dfms is right (b).
- **P_0 updated block by block** in MQ and AR(1) models: this is the exact update under that restriction.
- **R = 0 for quarterly series** in MQ without AR(1), and 1e-6 added to zero diagonals of Q: harmless.
- **`predict()` with and without full state differs for quarterly series:** the full state carries the known recent errors, which is right.
- **The filter predicts before the first update,** so `F_0`/`P_0` refer to t = 0, as in BM14.
- **Paper versus code:** the paper's AR(1) loadings update has a "+" where a "−" is needed; the code has it right. The paper describes random draws for initial missing values; code and MATLAB use splines, which only affects starting values.

## Should anything hold up 1.0.2?

Not because of its own changes: they are correct, improve on 1.0.1, and nothing found is a regression. I would still take a short delay for small fixes that leave default estimates unchanged, because these cases return wrong numbers silently:

1. Quarterly R² with AR(1) errors (finding 3), since NEWS says it is fixed.
2. `method = "2s"` and `resFUN` (5, 6).
3. `convert()`: restore NAs and stop for MQ, AR(1) and two-step (4).
4. Stop or warn for `"DGR"` with missing data and for `rR = "none"` (7, 8).
5. A message when sparse last rows are dropped (2).
6. A fixed kappa instead of `tol` (9), and a note in `?DFM` on the loadings of AR(1) models (1).
7. Rebuild the introduction vignette in a fresh session (19).

The proper loadings step for AR(1) models (1) and keeping sparse rows in estimation (2) change results and should follow in a separate release with their own NEWS entries.
