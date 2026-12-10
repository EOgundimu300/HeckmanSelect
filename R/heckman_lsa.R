## =============================================================================
## heckman_lsa.R
##
## Lasso and adaptive Lasso for the Gaussian Heckman sample selection model by
## the least squares approximation (LSA) of Ogundimu (2022), Statistical Papers
## 63:421-439, Section 4.1.
##
## Model:  s_i = 1(w_i'gamma + e2_i > 0);  y_i = x_i'beta + sigma e1_i is
## observed only when s_i = 1;  (e1, e2) standard bivariate normal with
## correlation rho. Estimation metric (paper, Section 5.1):
##   theta = (gamma, beta, tau = log(sigma), kappa = atanh(rho)).
## Intercepts, tau and kappa are unpenalised.
##
## LSA objective, with lambda on the scale of the paper's coordinate update:
##   1/2 (theta - c)' M (theta - c) + lambda * sum_{j penalised} w_j |theta_j|,
## M the observed information at the MLE theta~, c = theta~ - M^{-1} g the
## centre implied by the paper's pseudo-response (c = theta~ at an exact
## MLE), w_j = 1 (Lasso) or |theta~_j|^(-delta) (adaptive Lasso).
##
## Usage
##   fit <- heckman_mle(selection, outcome, data)  # MLE and information, once
##   al  <- heckman_lsa(fit, "alasso")             # path, BIC, standard errors
##   la  <- heckman_lsa(fit, "lasso")              # same MLE reused
##   heckman_coef(al)                              # estimates and SEs
##
## Dependencies: base R and stats only.
## =============================================================================


## ---- data ------------------------------------------------------------------

## Design matrices. The outcome and outcome covariates are used only for
## selected units (s = 1) and may be NA when s = 0. Any other missing value is
## an error: deleting rows silently would change the estimand (deleting
## selected rows, for instance, conditions on s = 1).
.hk_data <- function(selection, outcome, data) {
  mfS <- model.frame(selection, data, na.action = na.pass)
  mfO <- model.frame(outcome, data, na.action = na.pass)
  s <- model.response(mfS)
  if (is.logical(s)) s <- as.integer(s)
  if (!is.numeric(s) || anyNA(s) || !all(s %in% 0:1))
    stop("selection response must be 0/1 or logical, without missing values")
  W <- model.matrix(attr(mfS, "terms"), mfS)
  X <- model.matrix(attr(mfO, "terms"), mfO)
  y <- as.numeric(model.response(mfO))
  if (nrow(W) != length(s) || nrow(X) != length(s) || length(y) != length(s))
    stop("the selection and outcome equations have different numbers of rows")
  if (anyNA(W)) stop("missing values in the selection equation")
  sel <- s == 1L
  if (anyNA(y[sel]) || anyNA(X[sel, ]))
    stop("missing outcome or outcome covariate for a selected unit (s = 1)")
  if (!any(sel) || all(sel)) stop("need both selected and unselected units")
  X1 <- X[sel, , drop = FALSE]
  if (qr(W)$rank < ncol(W)) stop("selection design matrix is rank deficient")
  if (qr(X1)$rank < ncol(X)) stop("outcome design matrix of the selected units is rank deficient")
  qW <- ncol(W); pX <- ncol(X); k <- qW + pX + 2L
  int <- c(attr(attr(mfS, "terms"), "intercept"), attr(attr(mfO, "terms"), "intercept")) == 1L
  list(W1 = W[sel, , drop = FALSE], W0 = W[!sel, , drop = FALSE], X1 = X1, y1 = y[sel],
       N = length(s), n1 = sum(sel), qW = qW, pX = pX, k = k,
       unpen = c(if (int[1]) 1L, if (int[2]) qW + 1L, k - 1L, k),
       names = c(paste0("S:", colnames(W)), paste0("O:", colnames(X)),
                 "log(sigma)", "atanh(rho)"))
}


## ---- likelihood ------------------------------------------------------------

## Inverse Mills ratio m(u) = phi(u)/Phi(u) and v(u) = m(u){u + m(u)} = -m'(u).
## For u > -20 on the log scale. For u <= -20, Laplace's continued fraction for
## dl(t) = m(-t) - t, t = -u, gives u + m(u) = dl(t) without cancellation; the
## log-scale formula has relative error of order eps * u^2 there. 25 terms
## give double precision for t >= 20.
.hk_mills <- function(u) {
  m <- dl <- numeric(length(u))
  i <- u > -20
  m[i] <- exp(dnorm(u[i], log = TRUE) - pnorm(u[i], log.p = TRUE))
  dl[i] <- u[i] + m[i]
  if (!all(i)) {
    t <- -u[!i]; cf <- 0
    for (j in 25:2) cf <- j / (t + cf)
    dl[!i] <- 1 / (t + cf)
    m[!i] <- t + dl[!i]
  }
  v <- m * dl
  v[m == 0] <- 0                         # limit as u -> +Inf
  list(m = m, v = v)
}

## Negative log-likelihood at theta for data d (from .hk_data, or fit$data).
## deriv = 1 attaches the analytic gradient, deriv = 2 also the analytic
## Hessian (the observed information), as attributes. With
## sqrt(1 - rho^2) = 1/cosh(kappa), the probit argument of a selected unit is
## a_i = eta_i cosh(kappa) + z_i sinh(kappa), z_i = (y_i - x_i'beta)/sigma.
## Non-finite values are returned as Inf so that optimisers reject the step.
#' Negative log-likelihood of the Gaussian Heckman selection model
#'
#' Evaluates the negative log-likelihood of the Heckman sample selection model
#' with a continuous outcome and, optionally, its analytic gradient and Hessian
#' (the observed information).
#'
#' @param theta numeric vector on the estimation scale
#'   \eqn{(\gamma, \beta, \log\sigma, \mathrm{atanh}\,\rho)}, ordered as
#'   \code{fit$theta}.
#' @param d the data list stored in \code{fit$data} by
#'   \code{\link{heckman_mle}}.
#' @param deriv 0 for the value only; 1 to attach the gradient as attribute
#'   \code{"gradient"}; 2 to attach the gradient and the Hessian (attribute
#'   \code{"hessian"}).
#'
#' @return the negative log-likelihood, or \code{Inf} if it is not finite,
#'   with the requested attributes.
#'
#' @seealso \code{\link{heckman_mle}}
#'
#' @examples
#' set.seed(1)
#' n <- 500
#' X <- matrix(rnorm(n * 3), n, 3, dimnames = list(NULL, paste0("x", 1:3)))
#' e2 <- rnorm(n); e1 <- 0.5 * e2 + sqrt(1 - 0.5^2) * rnorm(n)
#' s <- as.integer(0.5 + X[, 1] + X[, 3] + e2 > 0)   # x3: exclusion restriction
#' y <- ifelse(s == 1, 1 + X[, 1] - X[, 2] + e1, NA)  # NA when not selected
#' dat <- data.frame(s, y, X)
#' fit <- heckman_mle(s ~ x1 + x2 + x3, y ~ x1 + x2, data = dat)
#' v <- heckman_nll(fit$theta, fit$data, deriv = 2)
#' max(abs(attr(v, "gradient")))   # zero at the MLE
#' @export
heckman_nll <- function(theta, d, deriv = 0L) {
  iG <- seq_len(d$qW); iB <- d$qW + seq_len(d$pX); it <- d$k - 1L; ik <- d$k
  tau <- theta[[it]]; kap <- theta[[ik]]
  ch <- cosh(kap); sh <- sinh(kap); es <- exp(-tau)
  eta1 <- drop(d$W1 %*% theta[iG]); eta0 <- drop(d$W0 %*% theta[iG])
  z <- (d$y1 - drop(d$X1 %*% theta[iB])) * es
  a <- eta1 * ch + z * sh
  val <- -(sum(pnorm(-eta0, log.p = TRUE)) + sum(pnorm(a, log.p = TRUE)) -
           d$n1 * (tau + 0.5 * log(2 * pi)) - 0.5 * sum(z^2))
  if (!is.finite(val)) return(Inf)
  if (deriv < 1L) return(val)

  M1 <- .hk_mills(a); M0 <- .hk_mills(-eta0)
  m1 <- M1$m; m0 <- M0$m
  ak <- eta1 * sh + z * ch                                   # d a / d kappa
  attr(val, "gradient") <- -c(crossprod(d$W1, m1 * ch) - crossprod(d$W0, m0),
                              es * crossprod(d$X1, z - m1 * sh),
                              sum(z^2 - 1 - m1 * z * sh),
                              sum(m1 * ak))
  if (deriv < 2L) return(val)

  v1 <- M1$v; v0 <- M0$v
  H <- matrix(0, d$k, d$k)
  H[iG, iG] <- crossprod(d$W1, d$W1 * (v1 * ch^2)) + crossprod(d$W0, d$W0 * v0)
  H[iG, iB] <- -(es * ch * sh) * crossprod(d$W1, d$X1 * v1)
  H[iG, it] <- -(ch * sh) * crossprod(d$W1, v1 * z)
  H[iG, ik] <- crossprod(d$W1, v1 * ch * ak - m1 * sh)
  H[iB, iB] <- es^2 * crossprod(d$X1, d$X1 * (1 + v1 * sh^2))
  H[iB, it] <- es * crossprod(d$X1, v1 * z * sh^2 - m1 * sh + 2 * z)
  H[iB, ik] <- es * crossprod(d$X1, m1 * ch - v1 * sh * ak)
  H[it, it] <- sum(v1 * z^2 * sh^2 - m1 * z * sh + 2 * z^2)
  H[it, ik] <- sum(m1 * z * ch - v1 * z * sh * ak)
  H[ik, ik] <- sum(v1 * ak^2 - m1 * a)
  H[lower.tri(H)] <- t(H)[lower.tri(H)]                     # exact symmetry
  attr(val, "hessian") <- H
  val
}


## ---- unpenalised MLE --------------------------------------------------------

## Heckman two-step estimates, used only as a starting value. A two-step
## correlation outside [-0.9, 0.9] is truncated for the start, and an inverse
## Mills ratio collinear with the outcome design gives an OLS start with
## rho = 0. Neither changes the estimator, which is the likelihood maximum.
.hk_start <- function(d) {
  g0 <- suppressWarnings(glm.fit(rbind(d$W1, d$W0), rep(1:0, c(d$n1, nrow(d$W0))),
                                 family = binomial(link = "probit")))$coefficients
  eta1 <- drop(d$W1 %*% g0); mm <- .hk_mills(eta1)
  ols <- lm.fit(cbind(d$X1, mm$m), d$y1)
  if (anyNA(ols$coefficients)) {
    ols <- lm.fit(d$X1, d$y1)
    return(c(g0, ols$coefficients, log(sqrt(mean(ols$residuals^2))), 0))
  }
  bm <- ols$coefficients[[d$pX + 1L]]
  sig <- sqrt(mean(ols$residuals^2) + bm^2 * mean(mm$v))
  c(g0, ols$coefficients[seq_len(d$pX)], log(sig), atanh(max(min(bm / sig, 0.9), -0.9)))
}

## Unpenalised MLE and observed information, computed once.
##
## The log-likelihood is not globally concave and can increase towards
## |rho| = 1, possibly above an interior local maximum, in which case no
## interior MLE exists. nlminb (analytic gradient and Hessian) is therefore run
## from the two-step start and from that start with atanh(rho) set to each
## value of kappa_starts. The values +/-3 and +/-6 (rho = +/-0.995, +/-0.99999)
## probe the boundary: the profile likelihood can dip beyond an interior
## maximum and rise again towards |rho| = 1, so starts on both sides of the
## dip are needed to detect a higher boundary supremum.
## The run with the largest log-likelihood is kept and refined by
## Newton steps, each accepted only if it lowers the Newton decrement
## g' M^{-1} g. The fit is certified ("converged") only if the information is
## positive definite and the Newton decrement is below 1e-10. The exit code
## of nlminb is not used: it can report success at a rho -> 1 boundary point
## and 'singular convergence' at an exact interior maximum. Certification is
## local: it cannot exclude a higher likelihood elsewhere; the additional
## starts reduce, but cannot remove, that risk.
## status: "converged"; "boundary" (the best point has |rho| > 1 - 1e-6: the
## likelihood has no interior maximum); "indefinite" or "singular" (interior
## point whose information, scaled to unit diagonal, has eigenvalues below
## -10 k eps or within 10 k eps of 0: saddle point or non-identification);
## "not converged" (interior point, PD information, Newton decrement above
## 1e-10: an optimisation failure). M is never modified.
#' Unpenalised MLE of the Gaussian Heckman selection model
#'
#' Fits the Heckman sample selection model with a continuous outcome by maximum
#' likelihood and returns the observed information. The fit is the expansion
#' point of the least squares approximation used by \code{\link{heckman_lsa}};
#' it is computed once per data set and reused by both penalties and any
#' tuning grid.
#'
#' The model is \eqn{s_i = 1(w_i^\top\gamma + \varepsilon_{2i} > 0)} and
#' \eqn{y_i = x_i^\top\beta + \sigma\varepsilon_{1i}}, where \eqn{y_i} is
#' observed only if \eqn{s_i = 1} and
#' \eqn{(\varepsilon_{1i}, \varepsilon_{2i})} is standard bivariate normal
#' with correlation \eqn{\rho}. The parameters are estimated on the scale
#' \eqn{\theta = (\gamma, \beta, \log\sigma, \mathrm{atanh}\,\rho)} with
#' the analytic gradient and Hessian. \code{\link[stats]{nlminb}} is run from
#' the Heckman two-step estimate and from that start with
#' \eqn{\mathrm{atanh}\,\rho} set to each value of \code{kappa_starts}; the
#' run with the largest log-likelihood is refined by Newton steps.
#'
#' The fit is certified (\code{status = "converged"}) only if the observed
#' information is positive definite and the Newton decrement is below
#' \eqn{10^{-10}}. Otherwise \code{status} is \code{"boundary"} (the
#' likelihood is highest towards \eqn{|\rho| = 1}, so no interior maximum
#' exists), \code{"indefinite"} or \code{"singular"} (saddle point or
#' non-identification), or \code{"not converged"}, and a warning is issued.
#' The information matrix is never modified.
#'
#' @param selection a formula for the selection equation; the response is 0/1
#'   or logical.
#' @param outcome a formula for the outcome equation. The response may be
#'   \code{NA} for unselected units; any other missing value is an error.
#' @param data a data frame containing all variables in the two formulas.
#' @param start optional starting value on the estimation scale, of length
#'   equal to the number of parameters. Default: the Heckman two-step estimate.
#' @param kappa_starts values of \eqn{\mathrm{atanh}\,\rho} used as additional
#'   starting points.
#' @param control a list of control arguments passed to
#'   \code{\link[stats]{nlminb}}.
#' @param x an object of class \code{"heckman_mle"}.
#' @param digits number of digits printed.
#' @param ... currently ignored.
#'
#' @return an object of class \code{"heckman_mle"}, a list with components
#'   \code{theta} (estimates on the estimation scale), \code{loglik},
#'   \code{gradient}, \code{information} (observed information), \code{chol}
#'   (its Cholesky factor, if positive definite), \code{status},
#'   \code{converged}, \code{newton_decrement}, \code{newton_steps},
#'   \code{kappa} (condition number of the information scaled to unit
#'   diagonal), \code{starts} (one row per optimiser run) and \code{data}.
#'
#' @references
#' Ogundimu, E. O. (2022). Regularization and variable selection in Heckman
#' selection model. \emph{Statistical Papers}, 63, 421--439.
#' \doi{10.1007/s00362-021-01246-z}
#'
#' @seealso \code{\link{heckman_lsa}}, \code{\link{heckman_coef}},
#'   \code{\link{heckman_nll}}
#'
#' @examples
#' set.seed(1)
#' n <- 500
#' X <- matrix(rnorm(n * 3), n, 3, dimnames = list(NULL, paste0("x", 1:3)))
#' e2 <- rnorm(n); e1 <- 0.5 * e2 + sqrt(1 - 0.5^2) * rnorm(n)
#' s <- as.integer(0.5 + X[, 1] + X[, 3] + e2 > 0)   # x3: exclusion restriction
#' y <- ifelse(s == 1, 1 + X[, 1] - X[, 2] + e1, NA)  # NA when not selected
#' dat <- data.frame(s, y, X)
#' fit <- heckman_mle(s ~ x1 + x2 + x3, y ~ x1 + x2, data = dat)
#' fit
#' fit$starts   # one row per optimiser run
#' @importFrom stats lm.fit nlminb
#' @export
heckman_mle <- function(selection, outcome, data, start = NULL,
                        kappa_starts = c(-6, -3, -1, 0, 1, 3, 6),
                        control = list(eval.max = 500L, iter.max = 300L)) {
  d <- .hk_data(selection, outcome, data)
  st <- if (is.null(start)) .hk_start(d) else as.numeric(start)
  if (length(st) != d$k || anyNA(st)) stop("'start' must have length ", d$k, " and no NA")
  starts <- c(list(unname(st)), lapply(kappa_starts, function(k0) replace(unname(st), d$k, k0)))
  runs <- lapply(starts, function(s0) {
    last <- new.env()
    ev <- function(th, deriv) {                  # one data pass per point
      if (is.null(last$th) || any(th != last$th) || last$deriv < deriv) {
        dv <- if (deriv > 0L) 2L else 0L
        last$v <- heckman_nll(th, d, dv); last$th <- th; last$deriv <- dv
      }
      last$v
    }
    tryCatch(nlminb(s0, function(th) as.numeric(ev(th, 0L)),
                    function(th) attr(ev(th, 1L), "gradient"),
                    function(th) attr(ev(th, 2L), "hessian"), control = control),
             error = function(e) list(par = s0, objective = Inf, message = conditionMessage(e)))
  })
  obj <- vapply(runs, function(o) if (is.finite(o$objective)) o$objective else Inf, 0)
  th <- runs[[which.min(obj)]]$par
  f <- heckman_nll(th, d, 2L)
  if (!is.finite(f)) stop("no finite log-likelihood was reached from any start")
  g <- attr(f, "gradient"); M <- attr(f, "hessian")
  R <- tryCatch(chol(M), error = function(e) NULL)
  nd <- if (is.null(R)) NA_real_ else sum(backsolve(R, g, transpose = TRUE)^2)
  nsteps <- 0L
  while (!is.null(R) && nd > 1e-25 && nsteps < 5L) {
    th1 <- th - backsolve(R, backsolve(R, g, transpose = TRUE))
    f1 <- heckman_nll(th1, d, 2L)
    R1 <- if (is.finite(f1)) tryCatch(chol(attr(f1, "hessian")), error = function(e) NULL)
    if (is.null(R1)) break
    nd1 <- sum(backsolve(R1, attr(f1, "gradient"), transpose = TRUE)^2)
    if (!(nd1 < nd)) break
    th <- th1; f <- f1; g <- attr(f1, "gradient"); M <- attr(f1, "hessian")
    R <- R1; nd <- nd1; nsteps <- nsteps + 1L
  }
  names(th) <- names(g) <- d$names; dimnames(M) <- list(d$names, d$names)

  dM <- diag(M); kappa <- NA_real_
  if (all(dM > 0)) {
    ev <- eigen(M / sqrt(outer(dM, dM)), symmetric = TRUE, only.values = TRUE)$values
    tol <- 10 * d$k * .Machine$double.eps
    info <- if (min(ev) < -tol) "indefinite" else if (min(ev) <= tol || is.null(R)) "singular" else "pd"
    if (info == "pd") kappa <- max(ev) / min(ev)
  } else info <- if (any(dM < 0)) "indefinite" else "singular"
  converged <- info == "pd" && nd < 1e-10
  rho <- tanh(th[[d$k]])
  status <- if (converged) "converged" else if (abs(rho) > 1 - 1e-6) "boundary" else
    if (info == "pd") "not converged" else info
  if (!converged) {
    warning(sprintf("no certified interior maximum (%s): %s information, Newton decrement %.3g, at rho = %.10f, sigma = %.4g%s",
                    status, info, nd, rho, exp(th[[d$k - 1L]]),
                    if (status == "boundary") "; the likelihood is highest towards |rho| = 1, so the LSA is undefined (runs in $starts)" else ""),
            call. = FALSE)
  } else if (kappa > 1e8) {
    warning(sprintf("information is ill-conditioned (scaled condition number %.3g): weakly identified", kappa),
            call. = FALSE)
  }
  structure(list(theta = th, loglik = -as.numeric(f), gradient = g, information = M,
                 chol = if (info == "pd") R, status = status, converged = converged,
                 newton_decrement = nd, newton_steps = nsteps, kappa = kappa,
                 starts = data.frame(start_rho = tanh(vapply(starts, `[`, 0, d$k)),
                                     end_rho = tanh(vapply(runs, function(o) o$par[d$k], 0)),
                                     loglik = -obj),
                 data = d), class = "heckman_mle")
}


## ---- LSA path ---------------------------------------------------------------

## Coordinate descent for f(b) = 1/2 (b - c)' S (b - c) + sum_j pen_j |b_j|,
## S positive definite, pen_j >= 0 (Inf keeps b_j = 0). On entry g = S (b - c);
## g is updated incrementally, one column of S per move. Sweeps alternate
## between all coordinates (which checks the inactive ones) and the active set;
## the stopping rule is the largest move in standard-error units,
## |Delta_j| sqrt(S_jj) < tol. When the sign pattern is unchanged over a sweep,
## the stationarity equations on the active set are solved exactly and the
## solution is accepted only if every KKT condition holds, which certifies the
## unique minimiser.
.hk_cd <- function(S, c, pen, b, g, tol, maxit) {
  p <- length(c); dS <- diag(S); rs <- sqrt(dS)
  sweeps <- 0L; full <- TRUE; idx <- seq_len(p); pat0 <- sign(b); tried <- FALSE
  done <- function(conv, exact) list(b = b, g = g, sweeps = sweeps, converged = conv, exact = exact)
  repeat {
    dmax <- 0
    for (j in idx) {
      zj <- dS[j] * b[j] - g[j]; pj <- pen[j]
      nb <- if (zj > pj) (zj - pj) / dS[j] else if (zj < -pj) (zj + pj) / dS[j] else 0
      if (nb != b[j]) {
        dj <- nb - b[j]; g <- g + S[, j] * dj; b[j] <- nb
        if (abs(dj) * rs[j] > dmax) dmax <- abs(dj) * rs[j]
      }
    }
    sweeps <- sweeps + 1L
    pat <- sign(b)
    if (!identical(pat, pat0)) {
      pat0 <- pat; tried <- FALSE
    } else if (!tried && any(b != 0)) {              # exact solve on the active set
      tried <- TRUE; A <- b != 0; sA <- sign(b[A])
      rhs <- -pen[A] * sA
      if (!all(A)) rhs <- rhs + drop(S[A, !A, drop = FALSE] %*% c[!A])
      RA <- tryCatch(chol(S[A, A, drop = FALSE]), error = function(e) NULL)
      if (!is.null(RA)) {
        bA <- c[A] + backsolve(RA, backsolve(RA, rhs, transpose = TRUE))
        if (all(sign(bA) == sA)) {
          bn <- numeric(p); bn[A] <- bA; gn <- drop(S %*% (bn - c))
          if (all(abs(gn[!A]) <= pen[!A] * (1 + 1e-10))) { b <- bn; g <- gn; return(done(TRUE, TRUE)) }
        }
      }
    }
    if (dmax < tol) {
      if (full) return(done(TRUE, FALSE))
      full <- TRUE; idx <- seq_len(p)
    } else if (full) {
      full <- FALSE; idx <- which(b != 0)
    }
    if (sweeps >= maxit) return(done(FALSE, FALSE))
  }
}

## Regularisation path, tuning and standard errors for one penalty.
##
## The unpenalised block U is profiled out exactly: for slopes b,
##   theta_U(b) = c_U - M_UU^{-1} M_UP (b - c_P),
## leaving 1/2 (b - c_P)' S (b - c_P) + lambda sum_j w_j |b_j| with
## S = M_PP - M_PU M_UU^{-1} M_UP. lambda_max = max_j |(S c_P)_j| / w_j is the
## smallest lambda at which every slope is zero (the paper's definition).
## Default grid: nlambda geometric values from lambda_max to
## lambda.min.ratio * lambda_max, then 0; a user grid, such as the paper's
## seq(0, lambda_max, 0.1), may be supplied. Warm starts follow the grid.
## Tuning (paper, Section 4.1) uses the exact log-likelihood at the penalised
## estimate: BIC = -2 l + df log(N), AIC = -2 l + 2 df, df = number of
## non-zero slopes, N = total sample size. Path points whose coordinate
## descent did not converge are excluded from tuning.
#' Lasso and adaptive lasso by the least squares approximation
#'
#' Computes the lasso or adaptive-lasso regularisation path of the Gaussian
#' Heckman selection model by the least squares approximation (LSA) of
#' Ogundimu (2022), tunes the penalty by BIC or AIC, and returns approximate
#' standard errors at the tuned value.
#'
#' The negative log-likelihood is replaced by its quadratic expansion about the
#' MLE in \code{fit}, and
#' \deqn{\frac{1}{2}(\theta - c)^\top M (\theta - c) +
#'   \lambda \sum_j w_j |\theta_j|}{1/2 (theta - c)' M (theta - c) + lambda sum_j w_j |theta_j|}
#' is minimised over a grid of \eqn{\lambda} by coordinate descent with warm
#' starts, where \eqn{M} is the observed information and \eqn{c} the MLE. The
#' sum runs over the slopes of both equations; the intercepts,
#' \eqn{\log\sigma} and \eqn{\mathrm{atanh}\,\rho} are unpenalised and
#' profiled out exactly. The weights are \eqn{w_j = 1} for the lasso and
#' \eqn{w_j = |\tilde\theta_j|^{-\delta}} for the adaptive lasso, with
#' \eqn{\tilde\theta} the MLE. The largest violation of the
#' Karush-Kuhn-Tucker conditions is reported for every solution. The criteria use the exact log-likelihood at
#' the penalised estimate: BIC \eqn{= -2\ell + df \log N} and
#' AIC \eqn{= -2\ell + 2\, df}, with \eqn{df} the number of non-zero slopes
#' and \eqn{N} the total sample size.
#'
#' Standard errors (see \code{\link{heckman_coef}}) treat the selected model
#' as fixed; they are not valid post-selection inference.
#'
#' @param fit a certified fit from \code{\link{heckman_mle}}.
#' @param penalty \code{"alasso"} (adaptive lasso) or \code{"lasso"}.
#' @param delta positive exponent of the adaptive weights.
#' @param lambda optional grid of non-negative penalty values. Default:
#'   \code{nlambda} geometric values from \code{lambda_max}, the smallest value
#'   at which every slope is zero, to \code{lambda.min.ratio * lambda_max},
#'   followed by 0.
#' @param nlambda number of non-zero values in the default grid.
#' @param lambda.min.ratio ratio of the smallest to the largest non-zero value
#'   of the default grid.
#' @param crit tuning criterion, \code{"bic"} or \code{"aic"}.
#' @param tol convergence tolerance of the coordinate descent: the largest
#'   coordinate move in standard-error units.
#' @param maxit maximum number of coordinate-descent sweeps per value of
#'   \code{lambda}.
#' @param x an object of class \code{"heckman_lsa"}.
#' @param digits number of digits printed.
#' @param ... currently ignored.
#'
#' @return an object of class \code{"heckman_lsa"}, a list with components
#'   including \code{lambda}, \code{lambda_max}, \code{theta} (estimates on
#'   the estimation scale, one column per \code{lambda}), \code{df},
#'   \code{loglik}, \code{ic}, \code{best} (index of the tuned
#'   \code{lambda}), \code{converged}, \code{exact}, \code{kkt},
#'   \code{weights} and \code{vcov} (covariances at the tuned
#'   \code{lambda}).
#'
#' @references
#' Ogundimu, E. O. (2022). Regularization and variable selection in Heckman
#' selection model. \emph{Statistical Papers}, 63, 421--439.
#' \doi{10.1007/s00362-021-01246-z}
#'
#' @seealso \code{\link{heckman_mle}}, \code{\link{heckman_coef}}
#'
#' @examples
#' set.seed(1)
#' n <- 500
#' X <- matrix(rnorm(n * 3), n, 3, dimnames = list(NULL, paste0("x", 1:3)))
#' e2 <- rnorm(n); e1 <- 0.5 * e2 + sqrt(1 - 0.5^2) * rnorm(n)
#' s <- as.integer(0.5 + X[, 1] + X[, 3] + e2 > 0)   # x3: exclusion restriction
#' y <- ifelse(s == 1, 1 + X[, 1] - X[, 2] + e1, NA)  # NA when not selected
#' dat <- data.frame(s, y, X)
#' fit <- heckman_mle(s ~ x1 + x2 + x3, y ~ x1 + x2, data = dat)
#' al <- heckman_lsa(fit, penalty = "alasso")   # BIC
#' al
#' la <- heckman_lsa(fit, penalty = "lasso", crit = "aic")
#' la$lambda[la$best]
#' @export
heckman_lsa <- function(fit, penalty = c("alasso", "lasso"), delta = 1, lambda = NULL,
                        nlambda = 100L, lambda.min.ratio = 1e-4, crit = c("bic", "aic"),
                        tol = 1e-10, maxit = 1e5L) {
  penalty <- match.arg(penalty); crit <- match.arg(crit)
  if (!inherits(fit, "heckman_mle")) stop("'fit' must come from heckman_mle()")
  if (!fit$converged)
    stop("the LSA needs a certified interior MLE; status of 'fit': ", fit$status)
  d <- fit$data; M <- fit$information; R <- fit$chol
  U <- d$unpen; P <- setdiff(seq_len(d$k), U)
  if (!length(P)) stop("no penalised coefficients")
  cen <- fit$theta - backsolve(R, backsolve(R, fit$gradient, transpose = TRUE))
  w <- if (penalty == "lasso") rep(1, length(P)) else abs(fit$theta[P])^(-delta)
  names(w) <- d$names[P]
  fin <- is.finite(w)                              # w = Inf only if an MLE slope is 0

  RU <- chol(M[U, U, drop = FALSE])
  V <- backsolve(RU, M[U, P, drop = FALSE], transpose = TRUE)
  S <- M[P, P, drop = FALSE] - crossprod(V)
  K <- backsolve(RU, V)                            # M_UU^{-1} M_UP
  cP <- cen[P]; s0 <- drop(S %*% cP); rs <- sqrt(diag(S))
  lambda_max <- max(abs(s0[fin]) / w[fin])
  if (is.null(lambda)) {
    lambda <- c(lambda_max * lambda.min.ratio^seq(0, 1, length.out = nlambda), 0)
  } else {
    if (any(!is.finite(lambda)) || any(lambda < 0)) stop("'lambda' must be finite and non-negative")
    lambda <- sort(unique(lambda), decreasing = TRUE)
  }

  L <- length(lambda)
  theta <- matrix(NA_real_, d$k, L, dimnames = list(d$names, NULL))
  nll <- kkt <- numeric(L); sweeps <- integer(L); conv <- exact <- logical(L)
  b <- numeric(length(P)); g <- -s0                # start at b = 0
  for (l in seq_len(L)) {
    pen <- ifelse(fin, lambda[l] * w, Inf)
    r <- .hk_cd(S, cP, pen, b, g, tol, maxit)
    b <- r$b; g <- r$g
    theta[P, l] <- b
    theta[U, l] <- cen[U] - drop(K %*% (b - cP))
    nll[l] <- heckman_nll(theta[, l], d)
    nz <- b != 0
    kkt[l] <- max(0, abs(g[nz] + pen[nz] * sign(b[nz])) / rs[nz], (abs(g[!nz]) - pen[!nz]) / rs[!nz])
    conv[l] <- r$converged; exact[l] <- r$exact; sweeps[l] <- r$sweeps
  }
  df <- colSums(theta[P, , drop = FALSE] != 0)
  ic <- cbind(bic = 2 * nll + log(d$N) * df, aic = 2 * nll + 2 * df)
  ic[!conv, ] <- NA
  if (!any(conv)) stop("coordinate descent did not converge at any lambda")
  if (!all(conv)) warning(sum(!conv), " lambda value(s) did not converge; excluded from tuning")
  out <- structure(list(lambda = lambda, lambda_max = lambda_max, theta = theta, df = df,
                        loglik = -nll, ic = ic, crit = crit, best = which.min(ic[, crit]),
                        converged = conv, exact = exact, sweeps = sweeps, kkt = kkt,
                        penalty = penalty, delta = delta, weights = w, P = P, U = U,
                        centre = cen, fit = fit), class = "heckman_lsa")
  out$vcov <- .hk_vcov(out, out$best)
  out
}


## ---- standard errors ----------------------------------------------------------

## Approximate covariance of the non-zero estimates at path point l. Let A be
## the unpenalised parameters plus the non-zero slopes and M_AA the matching
## block of the information at the MLE.
##  delta:    first-order covariance of the LSA solution as a function of the
##            MLE, holding A and the signs s fixed. The solution solves
##            M_AA (theta_A - c_A) - M_AI c_I + lambda w_A s_A = 0, so
##            d theta_A / d theta~ = M_AA^{-1} (M_A. + G E_A), with
##            G = diag(delta lambda w_j sign(theta~_j) s_j / |theta~_j|) from the
##            adaptive weights (G = 0 for the Lasso, giving M_AA^{-1}), and
##            V = L M^{-1} L'.
##  sandwich: (M_AA + D)^{-1} M_AA (M_AA + D)^{-1}, D = diag(lambda w_j/|theta_j|)
##            on the non-zero slopes: eq. (11) of the paper corrected (local
##            quadratic approximation of the penalty, Fan and Li 2001).
## Both condition on the selected model and ignore selection uncertainty: they
## are not valid post-selection inference.
.hk_vcov <- function(obj, l) {
  fit <- obj$fit; M <- fit$information; th <- obj$theta[, l]; lam <- obj$lambda[l]
  P <- obj$P; k <- length(th)
  A <- sort(c(obj$U, P[th[P] != 0])); pA <- A %in% P
  w <- numeric(k); w[P] <- obj$weights
  MA <- M[A, A, drop = FALSE]; RA <- chol(MA)
  D <- ifelse(pA, lam * w[A] / abs(th[A]), 0)
  Bi <- chol2inv(chol(MA + diag(D, length(A))))
  V_sw <- crossprod(RA %*% Bi)
  G <- if (obj$penalty == "alasso")
    ifelse(pA, obj$delta * lam * w[A] * sign(fit$theta[A]) * sign(th[A]) / abs(fit$theta[A]), 0)
  else numeric(length(A))
  Lm <- chol2inv(RA) %*% M[A, , drop = FALSE]
  Lm[, A] <- Lm[, A] + chol2inv(RA) * rep(G, each = length(A))
  V_d <- crossprod(backsolve(fit$chol, t(Lm), transpose = TRUE))
  dimnames(V_sw) <- dimnames(V_d) <- list(names(th)[A], names(th)[A])
  list(support = A, delta = V_d, sandwich = V_sw)
}

## Estimates on the natural scale (sigma, rho) with standard errors (delta
## method for sigma and rho). For a heckman_mle object: inverse information.
## For a heckman_lsa object at path point l (default: the tuned lambda): the
## 'delta' and 'sandwich' covariances above; NA for coefficients set to zero.
#' Estimates and standard errors of a Heckman selection fit
#'
#' Returns the estimates on the natural scale, with \eqn{\sigma} and
#' \eqn{\rho} in place of \eqn{\log\sigma} and \eqn{\mathrm{atanh}\,\rho},
#' and their standard errors (delta method for \eqn{\sigma} and \eqn{\rho}).
#'
#' For a \code{"heckman_mle"} object the standard errors come from the inverse
#' observed information. For a \code{"heckman_lsa"} object two approximate
#' standard errors are given for the non-zero estimates at path point
#' \code{l}: \code{se_delta}, the first-order covariance of the LSA solution
#' as a function of the MLE with the selected set and signs held fixed (it
#' includes the variability of the adaptive weights); and \code{se_sandwich},
#' the local-quadratic-approximation sandwich of Fan and Li (2001), a corrected
#' form of equation (11) of Ogundimu (2022). Coefficients set to zero have
#' \code{NA} standard errors. Both condition on the selected model and are not
#' valid post-selection inference.
#'
#' @param object an object of class \code{"heckman_mle"} or
#'   \code{"heckman_lsa"}.
#' @param l index of the path point for a \code{"heckman_lsa"} object;
#'   defaults to the tuned \code{lambda}.
#'
#' @return a data frame with one row per parameter and columns
#'   \code{estimate} and \code{se} (MLE), or \code{estimate},
#'   \code{se_delta} and \code{se_sandwich} (LSA).
#'
#' @references
#' Fan, J. and Li, R. (2001). Variable selection via nonconcave penalized
#' likelihood and its oracle properties. \emph{Journal of the American
#' Statistical Association}, 96, 1348--1360.
#'
#' Ogundimu, E. O. (2022). Regularization and variable selection in Heckman
#' selection model. \emph{Statistical Papers}, 63, 421--439.
#' \doi{10.1007/s00362-021-01246-z}
#'
#' @seealso \code{\link{heckman_mle}}, \code{\link{heckman_lsa}}
#'
#' @examples
#' set.seed(1)
#' n <- 500
#' X <- matrix(rnorm(n * 3), n, 3, dimnames = list(NULL, paste0("x", 1:3)))
#' e2 <- rnorm(n); e1 <- 0.5 * e2 + sqrt(1 - 0.5^2) * rnorm(n)
#' s <- as.integer(0.5 + X[, 1] + X[, 3] + e2 > 0)   # x3: exclusion restriction
#' y <- ifelse(s == 1, 1 + X[, 1] - X[, 2] + e1, NA)  # NA when not selected
#' dat <- data.frame(s, y, X)
#' fit <- heckman_mle(s ~ x1 + x2 + x3, y ~ x1 + x2, data = dat)
#' heckman_coef(fit)                           # MLE
#' heckman_coef(heckman_lsa(fit, "alasso"))    # adaptive lasso, BIC
#' @export
heckman_coef <- function(object, l = object$best) {
  if (inherits(object, "heckman_mle")) {
    if (!object$converged) stop("the MLE is not certified: ", object$status)
    th <- object$theta; se <- list(se = sqrt(diag(chol2inv(object$chol))))
  } else {
    V <- if (l == object$best) object$vcov else .hk_vcov(object, l)
    th <- object$theta[, l]
    se <- list(se_delta = rep(NA_real_, length(th)), se_sandwich = rep(NA_real_, length(th)))
    se$se_delta[V$support] <- sqrt(diag(V$delta))
    se$se_sandwich[V$support] <- sqrt(diag(V$sandwich))
  }
  k <- length(th); i <- seq_len(k - 2L)
  jac <- c(rep(1, k - 2L), exp(th[[k - 1L]]), 1 - tanh(th[[k]])^2)
  data.frame(estimate = c(th[i], exp(th[[k - 1L]]), tanh(th[[k]])),
             lapply(se, function(s) jac * s),
             row.names = c(names(th)[i], "sigma", "rho"))
}

#' @rdname heckman_mle
#' @export
print.heckman_mle <- function(x, digits = 4, ...) {
  cat(sprintf("Heckman selection model, unpenalised MLE: N = %d, selected = %d\n",
              x$data$N, x$data$n1))
  cat(sprintf("status: %s; log-likelihood %.4f; Newton decrement %.2g; scaled condition number %.3g\n",
              x$status, x$loglik, x$newton_decrement, x$kappa))
  if (x$converged) print(round(heckman_coef(x), digits))
  invisible(x)
}

#' @rdname heckman_lsa
#' @export
print.heckman_lsa <- function(x, digits = 4, ...) {
  l <- x$best
  cat(sprintf("LSA %s, %s: lambda = %.5g (lambda_max = %.5g); %d of %d slopes non-zero\n",
              if (x$penalty == "alasso") "adaptive Lasso" else "Lasso", toupper(x$crit),
              x$lambda[l], x$lambda_max, x$df[l], length(x$P)))
  print(round(heckman_coef(x, l), digits))
  cat("Standard errors treat the selected model as fixed; not valid post-selection inference.\n")
  invisible(x)
}
