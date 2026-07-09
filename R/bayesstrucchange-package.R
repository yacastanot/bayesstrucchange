#' bayesstrucchange: Bayesian Single Changepoint Regression Models
#'
#' @description
#' `bayesstrucchange` fits Bayesian two-regime regression models with a
#' single unknown changepoint, for both cross-sectional/time-series data and
#' longitudinal (panel) data. It implements the five estimation algorithms
#' developed in Castano's MSc thesis (Universidad Nacional de Colombia):
#'
#' \enumerate{
#'   \item [bsc_constant()] -- linear regression, one changepoint,
#'     constant (homoscedastic) variance in each regime.
#'   \item [bsc_heterogeneous()] -- linear regression, one changepoint,
#'     heterogeneous variance in each regime (the log-variance is a linear
#'     function of covariates, estimated via a working-variable / Fisher
#'     scoring Metropolis-Hastings step).
#'   \item [bsc_longitudinal_cs()] -- longitudinal regression, one
#'     changepoint, compound-symmetry (exchangeable) within-subject
#'     covariance in each regime.
#'   \item [bsc_longitudinal_ar1()] -- longitudinal regression, one
#'     changepoint, first-order autoregressive AR(1) within-subject
#'     covariance in each regime.
#'   \item [bsc_longitudinal_arma11()] -- longitudinal regression, one
#'     changepoint, ARMA(1,1) within-subject covariance in each regime.
#' }
#'
#' All five models share the same general form: the regression coefficients
#' (and residual variance, where applicable) of the two regimes are drawn
#' from conjugate full conditional distributions with a Gibbs step, any
#' variance or correlation parameter without a closed-form full conditional
#' is updated with a Metropolis-Hastings step, and the changepoint itself is
#' updated with a bounded random-walk Metropolis step. See the help page of
#' each function for the exact model equations and prior specification.
#'
#' @section Common workflow:
#' Every `bsc_*()` fitting function returns an object of class `"bsc_fit"`
#' with a `print()`, `summary()` and `plot()` method (see
#' [print.bsc_fit()], [summary.bsc_fit()] and [plot.bsc_fit()]), and a
#' `changepoint()` accessor to extract a point estimate and credible
#' interval for the changepoint.
#'
#' @section Covariance structures:
#' The building blocks used by the longitudinal models are exported as
#' standalone helpers: [cov_compound_symmetry()], [cov_ar1()] and
#' [cov_arma11()].
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom stats dnorm dbeta quantile rnorm runif sd median as.ts
#' @importFrom graphics par hist plot abline legend mtext
## usethis namespace: end
NULL
