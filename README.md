# HeckmanSelect

Regularized estimation for sample-selection models: the bivariate
probit model with sample selection (BPSS) for binary outcomes and the
Gaussian Heckman model for continuous outcomes.

## Overview

`HeckmanSelect` implements penalized estimators for sample-selection
models, suitable for reject-inference applications in credit scoring
and related selection-bias problems, with binary or continuous
outcomes.

### Binary outcomes

Three complementary penalized estimators for the bivariate probit
model with sample selection:

- **`HeckSelect()`** — lasso (Tibshirani 1996) and adaptive-lasso 
  (Zou 2006) penalization via a Least-Squares Approximation (LSA) 
  surrogate with coordinate descent and warm starts. Supports 
  Normal-error and Ali–Mikhail–Haq (AMH) copula dependence structures.
- **`RidgeBPSS()`** — ridge penalization via direct trust-region 
  optimization of the penalized negative log-likelihood, with 
  separate penalty parameters for regression coefficients and the 
  selectivity parameter.

Both fitters support automatic tuning of the penalty parameter(s) 
via BIC, AIC, or GCV, and return S3 objects with `print`, `summary`, 
`coef`, `predict`, and `logLik` methods.

Bootstrap optimism-corrected internal validation is provided via 
the `bootValidate()` S3 generic, which reports paired-optimism-
corrected AUC, AUPR (area under precision-recall curve), Brier 
score, ECE (expected calibration error), and MCE (maximum 
calibration error). Paired computation is used because AUC and 
AUPR can fail when a bootstrap sample misses one class, while 
Brier, ECE, and MCE remain computable — a naive 
`mean(training) - mean(test)` would mix different replicate sets 
per metric.

### Continuous outcomes

Lasso and adaptive-lasso estimation for the Gaussian Heckman
sample-selection model by the least-squares approximation (LSA) of
Ogundimu (2022). The unpenalized maximum likelihood fit is computed
once and reused by both penalties and any tuning grid.

- **`heckman_mle()`** — unpenalized maximum likelihood with analytic
  gradient and observed information, run from several starting
  values of atanh(rho). Convergence is certified by a positive
  definite information and a negligible Newton decrement. When the
  likelihood is highest towards |rho| = 1, so that no interior
  maximum exists, the fit is flagged `"boundary"` and the LSA is
  refused.
- **`heckman_lsa()`** — lasso or adaptive-lasso regularization path
  of the LSA about the MLE, by coordinate descent with warm starts,
  from a data-dependent `lambda_max` down to zero. Intercepts, sigma
  and rho are unpenalized. The penalty is tuned by BIC or AIC on the
  exact log-likelihood.
- **`heckman_coef()`** — estimates on the natural scale (sigma, rho)
  with standard errors. For penalized fits it reports delta-method
  and sandwich standard errors, which treat the selected model as
  fixed and are not valid post-selection inference.
- **`heckman_nll()`** — negative log-likelihood with analytic
  gradient and Hessian.

GCV is not offered for the continuous model: the Gaussian
log-likelihood can be positive, so a likelihood-based GCV would
depend on the units of the outcome.

## Included data

The package bundles the **American Express credit card dataset** 
(Greene 1998): 13,444 applications with 56 variables covering 
demographics, credit history, spending patterns, and ZIP-code-level 
socioeconomic indicators. This is the standard benchmark dataset 
for reject-inference research. See `?AmEx` for full variable 
documentation.

It also bundles **`MEPS2001`**: ambulatory health-care expenditures of
3,328 individuals from the 2001 Medical Expenditure Panel Survey, as
distributed with Cameron and Trivedi (2010). Expenditure is zero for 526
individuals, so log expenditure is observed for 2,802. These are the data
analysed in Section 5.2 of Ogundimu (2022). See `?MEPS2001`.

## Installation

```r
# install.packages("devtools")
devtools::install_github("EOgundimu300/HeckmanSelect")
```

To install a specific tagged version:

```r
devtools::install_github("EOgundimu300/HeckmanSelect@v2.1.0")
```

## Quick example: binary outcome (synthetic data)

```r
library(HeckmanSelect)

set.seed(1)
n <- 500
x1 <- rnorm(n); x2 <- rnorm(n); Z <- rnorm(n); V <- rnorm(n)
S <- as.integer(0.2 + 0.5*x1 - 0.4*x2 - 0.5*Z + rnorm(n) > 0)
Y <- as.integer(0.1 + 0.6*x1 - 0.3*x2 + rnorm(n) > 0)
Y[S == 0] <- 0L
dat <- data.frame(S = S, Y_obs = Y, x1 = x1, x2 = x2, Z = Z, V = V)

# Adaptive-lasso fit
fit_hs <- HeckSelect(S ~ x1 + x2 + Z, Y_obs ~ x1 + x2 + V,
                      data = dat, penalty = "alasso", Model = "Normal")
summary(fit_hs)

# Ridge fit
fit_rb <- RidgeBPSS(S ~ x1 + x2 + Z, Y_obs ~ x1 + x2 + V,
                     data = dat, lambda = 0.1, lambda.rho = 0)
summary(fit_rb)

# Bootstrap validation (requires the PRROC package)
val <- bootValidate(fit_hs, data = dat, mboot = 200, seed = 1)
val$resu
```

## Quick example: continuous outcome (synthetic data)

The design is Scenario 1 of Ogundimu (2022). `x8` enters only the
selection equation, as an exclusion restriction, and `x4`–`x7` are
irrelevant in both equations. The outcome is `NA` for unselected
units.

```r
library(HeckmanSelect)

set.seed(2026)
n <- 1000
X <- matrix(rnorm(n * 8), n, 8) %*% chol(0.5^abs(outer(1:8, 1:8, "-")))
colnames(X) <- paste0("x", 1:8)
e2 <- rnorm(n); e1 <- 0.5 * e2 + sqrt(1 - 0.5^2) * rnorm(n)   # rho = 0.5
s <- as.integer(1.5 + X[, 1] + X[, 2] + X[, 3] + X[, 8] + e2 > 0)
y <- 0.5 + X[, 1] + X[, 2] + 1.5 * X[, 3] + e1                # sigma = 1
y[s == 0] <- NA
dat <- data.frame(s, y, X)

sel <- s ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8
out <- y ~ x1 + x2 + x3 + x4 + x5 + x6 + x7

# Unpenalized MLE and observed information, computed once
fit <- heckman_mle(sel, out, data = dat)
fit                         # status, log-likelihood, estimates and SEs

# Adaptive lasso and lasso from the same fit; lambda tuned by BIC
# (crit = "aic" for AIC)
fit_al <- heckman_lsa(fit, penalty = "alasso")
fit_al                      # here exactly the 7 relevant slopes are non-zero
fit_la <- heckman_lsa(fit, penalty = "lasso")

# Estimates on the natural scale (sigma, rho) with delta-method and
# sandwich standard errors
heckman_coef(fit_al)
```

## Example on AmEx

```r
library(HeckmanSelect)
data(AmEx)

outcome   <- DEFAULT  ~ AGE + ACADMOS + ADEPCNT + MAJORDRG + 
             MINORDRG + OWNRENT + INCOME + SELFEMPL
selection <- CARDHLDR ~ AGE + ACADMOS + ADEPCNT + MAJORDRG + 
             MINORDRG + OWNRENT + INCOME + SELFEMPL + BANKSAV + BANKCH

fit <- HeckSelect(selection, outcome, data = AmEx,
                   penalty = "alasso", Model = "AMH", crit = "bic")
summary(fit)

# Paired-optimism bootstrap validation
val <- bootValidate(fit, data = AmEx, mboot = 200, seed = 1)
val$resu
```

## Example on MEPS2001 (continuous outcome)

The application in Section 5.2 of Ogundimu (2022): log ambulatory
expenditure is observed only for individuals with positive expenditure,
and income enters only the selection equation.

```r
library(HeckmanSelect)
data(MEPS2001)

selection <- dambexp ~ age + female + educ + blhisp + totchr + ins + income
outcome   <- lambexp ~ age + female + educ + blhisp + totchr + ins

fit <- heckman_mle(selection, outcome, data = MEPS2001)
fit
fit$theta[["atanh(rho)"]]                        # -0.131

fit_al <- heckman_lsa(fit, penalty = "alasso")   # lambda tuned by BIC
fit_al                                           # educ and ins leave the outcome equation

fit_la <- heckman_lsa(fit, penalty = "lasso")
fit_la$lambda[fit_la$best]                       # 0: the lasso keeps the unpenalized fit

# The tuning grid of the paper: step 0.1 from 0 to lambda_max
fit_al01 <- heckman_lsa(fit, penalty = "alasso",
                        lambda = seq(0, fit_al$lambda_max, by = 0.1))
fit_al01$theta["atanh(rho)", fit_al01$best]      # -0.3225
```

As reported in Section 5.2 of the paper, the adaptive lasso removes
`educ` and `ins` from the outcome equation, the lasso tuned by BIC
retains the unpenalized fit, and the estimate of atanh(rho) moves from
-0.131 to -0.323. With the default grid of `heckman_lsa()` the adaptive
lasso selects the same model, with atanh(rho) = -0.324.

## Methodology

The methods implemented in this package are described in:

- Ogundimu, E. O. (2019). Prediction of default probability by using 
  statistical models for rare events. *Journal of the Royal 
  Statistical Society: Series A*, 182(4), 1143–1162.
- Ogundimu, E. O. (2022). Regularization and variable selection in
  Heckman selection model. *Statistical Papers*, 63, 421–439.
  [doi:10.1007/s00362-021-01246-z](https://doi.org/10.1007/s00362-021-01246-z)
- Ogundimu, E. O. (2024). On Lasso and adaptive Lasso for non-random 
  sample in credit scoring. *Statistical Modelling*, 24(2), 115-138.


## Citation

To cite `HeckmanSelect` in publications, use:

```r
citation("HeckmanSelect")
```

## License

MIT © Emmanuel Ogundimu. See `LICENSE` for details.

## Contributing

Issues and pull requests are welcome at 
[https://github.com/EOgundimu300/HeckmanSelect/issues](https://github.com/EOgundimu300/HeckmanSelect/issues).
