# HeckmanSelect 2.1.0

* Gaussian Heckman selection model for a continuous outcome:
  `heckman_mle()` (unpenalized maximum likelihood with analytic
  derivatives, several starting values for atanh(rho), and certification of
  an interior maximum), `heckman_lsa()` (lasso and adaptive-lasso paths by
  the least squares approximation of Ogundimu (2022), tuned by BIC or AIC),
  `heckman_coef()` (estimates with delta-method and sandwich standard
  errors) and `heckman_nll()` (negative log-likelihood with analytic
  gradient and Hessian).
* New data set `MEPS2001`: ambulatory expenditures from the 2001 Medical
  Expenditure Panel Survey, the application in Ogundimu (2022).
* Unit tests with testthat.

# HeckmanSelect 2.0.0

* Lasso and adaptive-lasso (`HeckSelect()`) and ridge (`RidgeBPSS()`)
  estimation for the bivariate probit model with sample selection, with
  bootstrap optimism-corrected validation (`bootValidate()`) and the `AmEx`
  data.
