#' Ambulatory expenditure data (MEPS 2001)
#'
#' Ambulatory health-care expenditures of 3,328 individuals from the 2001
#' Medical Expenditure Panel Survey. This is the extract distributed with
#' Cameron and Trivedi (2010) and analysed with the lasso and adaptive lasso
#' in Section 5.2 of Ogundimu (2022). Expenditure is zero for 526 individuals
#' (15.8\%), so its logarithm is observed only for the 2,802 individuals with
#' positive expenditure.
#'
#' @format A data frame with 3,328 rows and 10 variables:
#' \describe{
#'   \item{ambexp}{ambulatory expenditure; zero for 526 individuals.}
#'   \item{lambexp}{\code{log(ambexp)} if \code{ambexp > 0}, otherwise
#'     \code{NA}. The source file stores it in single precision.}
#'   \item{dambexp}{1 if \code{ambexp > 0}, 0 otherwise.}
#'   \item{age}{age; the values range from 2.1 to 6.4, consistent with age
#'     in years divided by 10.}
#'   \item{female}{1 if female, 0 otherwise.}
#'   \item{educ}{years of education (0 to 17).}
#'   \item{blhisp}{1 if black or Hispanic, 0 otherwise.}
#'   \item{totchr}{number of chronic conditions (0 to 5).}
#'   \item{ins}{insurance status: 1 if insured, 0 otherwise.}
#'   \item{income}{income as coded in the source file (from -90.05 to
#'     237.30).}
#' }
#'
#' @details In Ogundimu (2022) the selection equation contains all
#'   covariates, with \code{income} as the exclusion restriction, and the
#'   outcome equation models \code{lambexp} on the remaining six. The same
#'   observations and values are distributed as \code{MEPS2001} in the
#'   \pkg{ssmrob} package, where the binary variables are logical.
#'
#' @source File \code{mus16data.dta} accompanying Cameron and Trivedi (2010),
#'   \url{https://www.stata-press.com/data/musr/mus16data.dta}. The data are an
#'   extract from the 2001 Medical Expenditure Panel Survey of the Agency for
#'   Healthcare Research and Quality.
#'
#' @references
#' Cameron, A. C. and Trivedi, P. K. (2010). \emph{Microeconometrics Using
#' Stata}, revised edition. College Station, TX: Stata Press.
#'
#' Ogundimu, E. O. (2022). Regularization and variable selection in Heckman
#' selection model. \emph{Statistical Papers}, 63, 421--439.
#' \doi{10.1007/s00362-021-01246-z}
#'
#' @seealso \code{\link{heckman_mle}}, \code{\link{heckman_lsa}}
#'
#' @examples
#' data(MEPS2001)
#' fit <- heckman_mle(dambexp ~ age + female + educ + blhisp + totchr + ins + income,
#'                    lambexp ~ age + female + educ + blhisp + totchr + ins,
#'                    data = MEPS2001)
#' fit
#' heckman_lsa(fit, penalty = "alasso")
"MEPS2001"
