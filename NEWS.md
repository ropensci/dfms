# dfms 1.1.0

This release corrects several computations, following a scientific review of the package against the original codes of Banbura and Modugno (2014). Estimates change for mixed-frequency models, models with AR(1) errors, Two-Step estimation with missing data, and datasets where few series are available in the last periods. Other models estimated by EM are not affected, except that they may need a different number of iterations with missing data, where the log-likelihood changes by a constant.

## Changes to estimates

* Fixed mixed-frequency estimation without AR(1) errors (`quarterly.vars` with `idio.ar1 = FALSE`): the lagged quarterly error states did not shift in the transition matrix, so the (1, 2, 3, 2, 1) aggregation of quarterly errors was not applied and their variance was strongly overestimated. The initial quarterly error variance is now also divided by 19, as in the original code of Banbura and Modugno (2014). Estimates from such models will change. Thanks @charlescoverdale for reporting (#111).

* The EM update of quarterly loadings in mixed-frequency models without AR(1) errors is now an exact M-step, so the likelihood does not decrease. It includes the months before the sample that the first quarterly values depend on. Estimates change slightly. Thanks @charlescoverdale (#111, #113, #115).

* The loadings of models with AR(1) errors (`idio.ar1 = TRUE`) are now estimated. In the algorithm of Banbura and Modugno (2014), they practically remain at their starting values from PCA. `DFM()` now uses an exact M-step for the same model, which reaches a clearly higher likelihood. For quarterly series, it includes the months before the sample, as pointed out by @charlescoverdale (#111). In simulations with 8-25 series, the error in the estimated common component fell by 23-32%, whereas the average accuracy of one-step-ahead forecasts did not change. See `?DFM`.

* Periods at the end of the sample are now always kept if any series is available. Previously, `DFM()` removed them without notice if more than 80% of the series were missing (`max.missing`), so that `predict()` forecasted from an earlier period than expected and the latest releases were ignored. `max.missing` now only applies at the beginning of the sample (or to all periods with `na.rm.method = "all"`). A message is shown if empty periods at the end are removed.

* `DFM(..., em.method = "none")` now estimates the loadings of series with missing values from the observed data points. Missing values were previously treated as zeros, which shrunk these loadings towards zero. In mixed-frequency models, the loadings of quarterly series are now estimated on the (1, 2, 3, 2, 1) weighted factors, consistent with `fitted()` and `residuals()` (#111). Series with fewer than `5*r+2` observations are estimated with imputed values, with a warning. Thanks @charlescoverdale (#112).

* In models with AR(1) errors, `tol` no longer changes the (small and fixed) variance of the measurement error, which is always `1e-4`.

* Starting values for the loadings of quarterly series with fewer than `5*r+2` observations now use imputed values, as intended. Before, they could be extremely large.

## Changes to methods

* `summary()` now computes the residuals and R-squared of all models from the factors and the observed data points. Before, quarterly series did not use the (1, 2, 3, 2, 1) weights, and models with AR(1) errors used estimated monthly errors, so that the R-squared of quarterly series was understated without and strongly overstated with AR(1) errors (#111). `fitted()` and `residuals()` with `use.full.state = FALSE` now return quarterly series in the right order if `quarterly.vars` is not in the order of the columns.

* `fitted()`, `residuals()` and `predict()` with `method = "2s"` now use the Two-Step factor estimates for models estimated by EM. Since v1.0.0 they returned the QML results, unless `use.full.state = FALSE` (#111).

* `residuals(..., standardized = TRUE)` now has the same definition as `standardized = FALSE` in models with AR(1) errors, where it returned the estimated errors. These are available in the `e` element of the model. Residual plots now show the residuals from the factors for all models.

* `predict(..., resFUN = )` no longer counts AR(1) errors twice: in models with AR(1) errors, `resFUN` now replaces the AR(1) forecasts of the errors. With `use.full.state = FALSE`, the forecasts of quarterly series now include the weighted sum of these errors, not only the last monthly one.

* `news()` now warns if data already available in the old vintage was revised, in which case the impacts do not add up to the forecast revision. If the target itself was already available, its published value is used as the old forecast.

* `news()` now also decomposes revisions of true forecasts: `t.fcst` can be after the end of the sample, for all model types. The run time does not depend on the forecast horizon. The new vintage can now have more periods than the old one. If `DFM()` removed empty periods at the end of the old vintage and `comparison` is a dataset, releases in these periods are no longer ignored.

* `news()` is much faster (about 9 times for the medium mixed-frequency model of Banbura and Modugno (2014)) and its memory use no longer increases with the distance between the target period and the releases, which could require many gigabytes. Results are the same up to numerical precision.

* `convert(..., to = "KFAS")` now passes missing values on as missing, as documented. Before, the imputed values were treated as observed data, which affected smoothed factors, forecasts and prediction intervals. Models with `quarterly.vars` or `idio.ar1 = TRUE` were not converted correctly and now give an error (#111). Two-Step models (`em.method = "none"`) can now be converted.

* The log-likelihood now only counts observed data points in its constant term, and can no longer overflow with several hundred series, in which case the EM algorithm did not converge.

## Other changes

* Mixed-frequency models and models with AR(1) errors are estimated more than twice as fast, through a faster Kalman smoother (`SKFS()`) and a faster computation of the initial state covariance, which required inverting a very large matrix with many states. The results are the same.

* `DFM(..., rR = "none")` now gives an error if the BM algorithm is used (missing data, `quarterly.vars` or `em.method = "BM"`), where it did not produce a valid covariance matrix (#111).

* Fixed `DFM(..., idio.ar1 = TRUE, rR = "identity")`, which failed with `object 'res_AC1' not found`. The AR(1) coefficients are estimated as usual and only the error variances are fixed at 1 (#111). Thanks @charlescoverdale (#114).

* `DFM(..., em.method = "DGR")` now gives a warning if data is missing, as missing values are treated as zeros in the EM iterations. `rR = "none"` with the DGR algorithm no longer sets negative error covariances to zero.

* Fixed errors with `rQ = "diagonal"` and `r = 1` and with `em.method = "none"` in mixed-frequency models with AR(1) errors.

* Corrected the theoretical vignette (transition matrix of the quarterly errors, length of the state vector) and the formulas for the information criteria in `?ICr`. The introductory vignette was updated.

# dfms 1.0.1

* New function `convert()` to export `dfm` objects to `dlm` or `KFAS` state-space formats, enabling their forecasting, smoothing, and prediction-interval functionality. Thanks @kletts (#106).
* Fixed `convert(..., to = "KFAS")` for multivariate models.

# dfms 1.0.0

* *dfms* is now part of [rOpenSci](https://ropensci.org/) – following completion of a scientific review by @eeholmes and @santikka. This means the repo shifted to [ropensci/dfms](https://github.com/ropensci/dfms) and the docs (now in rOpenSci style) to [docs.ropensci.org/dfms](https://docs.ropensci.org/dfms/). 

* Added a `news()` function for news decomposition identifying the contribution of new data releases to DFM predictions/nowcasts following research codes by Banbura and Modugno (2014). It supports efficient multi-target news estimation, has been tested with MQ/AR(1) model versions, and is suitable for mixed-frequency nowcasting applications.

* Added arguments `save.full.state` to `DFM()` and `use.full.state` to `predict()`, `fitted()`, and `residuals()` - default `TRUE`. Full-state output includes idiosyncratic components (when modeled with `idio.ar1 = TRUE`). This generally improves the accuracy of DFM forecasts, but changes the interpretation for residuals/fitted values, 
which are then no longer a function of the factors alone. 

* Marked 1.0.0 as the package is now peer-reviewed and feature-complete within the intended scope: the full and efficient implementation of Banbura and Modugno (2014) in R.

# dfms 0.4.0

* Added support for mixed-frequency estimation with AR(1) idiosyncratic errors (`quarterly.vars` combined with `idio.ar1 = TRUE`). This implements the full model of Banbura and Modugno (2014), allowing observation errors to follow AR(1) processes while handling mixed monthly-quarterly data with temporal aggregation constraints.

* New internal functions `init_cond_MQ_idio()` and `EMstepBMMQidio()` implement the EM algorithm for the combined MQ + idio.ar1 case, with state vector structure `[factors, monthly_errors, quarterly_error_lags]`.

* Updated `plot.dfm()` with `type = "residual"` to properly handle mixed-frequency and AR(1) error models by using the `residuals()` method internally.

* Added examples and documentation for the new MQ + idio.ar1 functionality in both the `DFM()` help page and the introductory vignette.

# dfms 0.3.2

* Minor internal C++ changes to ensure compatibility with *RcppArmadillo* 15.0.2.

# dfms 0.3.1

* Fixed bug which occurred with only one quarterly variable (#73). Thanks @SantiagoD999 for reporting.

# dfms 0.3.0

* Added argument `quarterly.vars`, enabling mixed-frequency estimation with monthly and quarterly data following Banbura and Modugno (2014). The data matrix should contain the quarterly variables at the end (after the monthly ones).

# dfms 0.2.2

* Replace Armadillo `inv_sympd()` by Armadillo `inv()` in C++ Kalman Filter to improve numerical robustness at a minor performance cost.

# dfms 0.2.1

* Fixed print bug in `summary.dfm`: print method showed that model had AR(1) errors even though `idio.ar1 = FALSE` by default. 

# dfms 0.2.0

* Added argument `idio.ar1 = TRUE` allowing estimation of approximate DFM's with AR(1) observation errors. 

* Added a small theoretical vignette entitled 'Dynamic Factor Models: A Very Short Introduction'. This vignette lays a foundation for the present and future functionality of *dfms*. I plan to implement all features described in this vignette until summer 2023. 

# dfms 0.1.5

* Added argument `na.keep = TRUE` to `fitted.dfm`. Setting `na.keep = FALSE` allows interpolation of data based on the DFM. Thanks @apoorvalal (#45).

# dfms 0.1.4

* Fixed minor bug in `summary.dfm` occurring if only one factor was estimated (basically an issue with dropping matrix dimensions which lead the factor summary statistics to be displayed without names).

# dfms 0.1.3

* Implemented some minor CRAN comments, no changes to functionality. 

# dfms 0.1.2

* New default `em.method = "auto"`, which uses `"BM"` if the data has any missing values and `"DGR"` otherwise. 

* Added vignette providing a walkthrough of the main features. 

# dfms 0.1.1

* Renamed package from *DFM* to *dfms*. Lowercase names are preferred by [rOpenSci](<https://devguide.ropensci.org/building.html?q=package%20name#package-name-and-metadata>), and this also helps distinguish the package name from the main function `DFM()`. The new name was inspired by the *vars* package. 
