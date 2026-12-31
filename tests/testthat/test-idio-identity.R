library(xts)

test_that("idio.ar1 = TRUE works with rR = 'identity'", {
  X <- diff(BM14_M[, 1:10])
  for(em in c("BM", "none")) {
    mod <- suppressWarnings(suppressMessages(DFM(X, r = 2, p = 1, idio.ar1 = TRUE, rR = "identity", em.method = em, max.iter = 30)))
    expect_s3_class(mod, "dfm")
    expect_equal(unname(mod$R), diag(10))
    expect_length(mod$rho, 10L)
    expect_true(all(is.finite(mod$rho) & abs(mod$rho) < 1))
    expect_equal(dim(mod$e), dim(mod$X_imp))
    if(em == "BM") expect_true(all(diff(mod$loglik) > -1e-8))
  }
})
