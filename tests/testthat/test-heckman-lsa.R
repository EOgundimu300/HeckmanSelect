fit <- heckman_mle(f_sel, f_out, data = sim_heckman(1000, 0.5, 2026))

test_that("lambda = 0 returns the MLE and lambda_max removes every slope", {
  al <- heckman_lsa(fit, penalty = "alasso")
  L <- length(al$lambda)
  expect_equal(al$lambda[L], 0)
  expect_equal(unname(al$theta[, L]), unname(fit$theta), tolerance = 1e-8)
  s <- heckman_lsa(fit, penalty = "alasso", lambda = al$lambda_max * c(1, 1 - 1e-6))
  expect_equal(s$df, c(0, 1))
})

test_that("solutions satisfy the KKT conditions along the path", {
  for (pen in c("alasso", "lasso")) {
    o <- heckman_lsa(fit, penalty = pen)
    expect_true(all(o$converged))
    expect_lt(max(o$kkt), 1e-8)
  }
})

test_that("the adaptive lasso recovers the true sparsity pattern here", {
  al <- heckman_lsa(fit, penalty = "alasso")
  nz <- names(which(al$theta[al$P, al$best] != 0))
  expect_setequal(nz, c("S:x1", "S:x2", "S:x3", "S:x8", "O:x1", "O:x2", "O:x3"))
})

test_that("covariances: lasso delta = inverse information block; sandwich is smaller", {
  la <- heckman_lsa(fit, penalty = "lasso")
  A <- la$vcov$support
  MAi <- solve(fit$information[A, A])
  expect_equal(unname(la$vcov$delta), unname(MAi), tolerance = 1e-8)
  expect_gte(min(eigen(MAi - la$vcov$sandwich, symmetric = TRUE, only.values = TRUE)$values), -1e-12)
  tb <- heckman_coef(la)
  expect_true(all(is.na(tb$se_delta[tb$estimate == 0])))
})
