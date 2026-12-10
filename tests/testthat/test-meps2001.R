test_that("MEPS2001 has the documented structure", {
  expect_equal(dim(MEPS2001), c(3328L, 10L))
  expect_equal(sum(MEPS2001$ambexp == 0), 526L)
  expect_identical(MEPS2001$dambexp == 1L, MEPS2001$ambexp > 0)
  expect_identical(is.na(MEPS2001$lambexp), MEPS2001$ambexp == 0)
})

test_that("the application of Ogundimu (2022, Section 5.2) is reproduced", {
  fit <- heckman_mle(dambexp ~ age + female + educ + blhisp + totchr + ins + income,
                     lambexp ~ age + female + educ + blhisp + totchr + ins,
                     data = MEPS2001)
  expect_identical(fit$status, "converged")
  expect_equal(round(fit$theta[["atanh(rho)"]], 3), -0.131)
  al <- heckman_lsa(fit, penalty = "alasso")
  zero <- names(which(al$theta[al$P, al$best] == 0))
  expect_setequal(zero, c("O:educ", "O:ins"))
  la <- heckman_lsa(fit, penalty = "lasso")
  expect_equal(la$lambda[la$best], 0)
})
