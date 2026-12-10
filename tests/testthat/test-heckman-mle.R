test_that("analytic score and Hessian agree with numerical derivatives", {
  skip_if_not_installed("numDeriv")
  fit <- heckman_mle(f_sel, f_out, data = sim_heckman(400, 0.5, 11))
  d <- fit$data
  th <- fit$theta + seq(-0.2, 0.2, length.out = length(fit$theta))
  v <- heckman_nll(th, d, deriv = 2L)
  g <- numDeriv::grad(function(t) heckman_nll(t, d), th)
  J <- numDeriv::jacobian(function(t) attr(heckman_nll(t, d, 1L), "gradient"), th)
  expect_lt(max(abs(attr(v, "gradient") - g)) / max(abs(g)), 1e-6)
  expect_lt(max(abs(attr(v, "hessian") - J)) / max(abs(J)), 1e-6)
  expect_true(isSymmetric(attr(v, "hessian"), tol = 0))
})

test_that("the MLE is certified and matches sampleSelection", {
  skip_if_not_installed("sampleSelection")
  dat <- sim_heckman(1000, 0.5, 2026)
  fit <- heckman_mle(f_sel, f_out, data = dat)
  expect_identical(fit$status, "converged")
  expect_lt(fit$newton_decrement, 1e-10)
  ss <- sampleSelection::selection(f_sel, f_out, data = dat, method = "ml")
  expect_equal(fit$loglik, as.numeric(stats::logLik(ss)), tolerance = 1e-8)
  expect_equal(unname(heckman_coef(fit)$estimate), as.numeric(stats::coef(ss)), tolerance = 1e-5)
})

test_that("missing outcomes are allowed only for unselected units", {
  dat <- sim_heckman(300, 0.5, 3)
  expect_s3_class(heckman_mle(f_sel, f_out, data = dat), "heckman_mle")
  bad <- dat; bad$y[which(bad$s == 1)[1]] <- NA
  expect_error(heckman_mle(f_sel, f_out, data = bad), "selected unit")
  bad <- dat; bad$x8[1] <- NA
  expect_error(heckman_mle(f_sel, f_out, data = bad), "selection equation")
})

test_that("a likelihood without an interior maximum is flagged and refused", {
  fit <- suppressWarnings(heckman_mle(f_sel, f_out, data = sim_heckman(500, 0.9, 4)))
  expect_identical(fit$status, "boundary")
  expect_false(fit$converged)
  expect_error(heckman_lsa(fit), "certified interior MLE")
})
