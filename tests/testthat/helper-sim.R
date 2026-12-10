## Design of Ogundimu (2022), Section 5.1, Scenario 1: x8 is an exclusion
## restriction; y is NA for unselected units.
sim_heckman <- function(n, rho, seed) {
  set.seed(seed)
  X <- matrix(rnorm(n * 8), n, 8) %*% chol(0.5^abs(outer(1:8, 1:8, "-")))
  colnames(X) <- paste0("x", 1:8)
  e2 <- rnorm(n); e1 <- rho * e2 + sqrt(1 - rho^2) * rnorm(n)
  s <- as.integer(1.5 + X[, 1] + X[, 2] + X[, 3] + X[, 8] + e2 > 0)
  y <- 0.5 + X[, 1] + X[, 2] + 1.5 * X[, 3] + e1
  y[s == 0] <- NA
  data.frame(s, y, X)
}
f_sel <- s ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8
f_out <- y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7
