dat_bin <- local({
  set.seed(1)
  n <- 500
  x1 <- rnorm(n); x2 <- rnorm(n); Z <- rnorm(n); V <- rnorm(n)
  S <- as.integer(0.2 + 0.5 * x1 - 0.4 * x2 - 0.5 * Z + rnorm(n) > 0)
  Y <- as.integer(0.1 + 0.6 * x1 - 0.3 * x2 + rnorm(n) > 0)
  Y[S == 0] <- 0L
  data.frame(S = S, Y_obs = Y, x1 = x1, x2 = x2, Z = Z, V = V)
})

test_that("HeckSelect and RidgeBPSS fit the binary model", {
  fit_hs <- HeckSelect(S ~ x1 + x2 + Z, Y_obs ~ x1 + x2 + V, data = dat_bin,
                       penalty = "alasso", Model = "Normal")
  expect_s3_class(fit_hs, "HeckSelect")
  expect_true(all(is.finite(unlist(stats::coef(fit_hs)))))
  fit_rb <- RidgeBPSS(S ~ x1 + x2 + Z, Y_obs ~ x1 + x2 + V, data = dat_bin,
                      lambda = 0.1, lambda.rho = 0)
  expect_s3_class(fit_rb, "RidgeBPSS")
})
