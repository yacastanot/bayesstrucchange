#' Classical (Schwarz information criterion) scan for a starting changepoint
#'
#' Performs a grid search over every admissible changepoint `tau` for a
#' simple two-regime mean-shift model (constant mean and variance within
#' each regime, estimated by least squares), and returns the value of `tau`
#' that minimizes the residual-sum-of-squares-based Schwarz information
#' criterion described in Chapter 2 of the source thesis ("informative
#' approach"). This is a fast, fully classical pre-scan, useful only to
#' obtain a reasonable starting value for `tau` before running one of the
#' `bsc_*()` Bayesian samplers on series where the default midpoint start
#' would take many iterations to reach the true changepoint (e.g. long time
#' series). It ignores any covariate structure and is not a substitute for
#' the Bayesian model fit.
#'
#' @param y Numeric response vector, ordered along the changepoint index
#'   (time or another natural ordering variable).
#' @param min_segment Minimum number of observations allowed in each
#'   segment (defaults to `2`).
#'
#' @return An integer, the value of `tau` (as an index into `y`) that
#'   minimizes the Schwarz information criterion.
#' @export
#'
#' @examples
#' set.seed(1)
#' y <- c(rnorm(30, 0, 1), rnorm(30, 5, 1))
#' changepoint_sic_scan(y)
changepoint_sic_scan <- function(y, min_segment = 2) {
  n <- length(y)
  sic <- function(tau) {
    y1 <- y[seq_len(tau)]
    y2 <- y[(tau + 1):n]
    s2 <- sum((y1 - mean(y1))^2) + sum((y2 - mean(y2))^2)
    n * log(s2)
  }
  candidates <- min_segment:(n - min_segment)
  values <- vapply(candidates, sic, numeric(1))
  candidates[which.min(values)]
}

#' Bounded random-walk proposal for the changepoint (internal)
#'
#' Implements the reflected bounded random-walk kernel used for `tau` in
#' every `bsc_*()` sampler (thesis equations 3.12 / 3.32): a uniform draw
#' centered at the current value with half-width `delta`, clipped so the
#' proposal never leaves `[lower, upper]`.
#'
#' @param tau_current Current value of the chain.
#' @param lower,upper Admissible range for `tau`.
#' @param delta Half-width of the random-walk step.
#'
#' @return A single numeric proposal (not yet truncated to an integer).
#' @keywords internal
#' @noRd
propose_tau <- function(tau_current, lower, upper, delta) {
  if (abs(tau_current - lower) <= delta) {
    stats::runif(1, lower, tau_current + delta)
  } else if (abs(upper - tau_current) <= delta) {
    stats::runif(1, tau_current - delta, upper)
  } else {
    stats::runif(1, tau_current - delta, tau_current + delta)
  }
}

#' Metropolis-Hastings accept/reject decision (internal)
#'
#' Draws the acceptance decision for a Metropolis-Hastings step from a log
#' acceptance ratio, treating a non-finite ratio caused by numerical
#' overflow in the likelihood of an extreme proposal (which shows up as
#' `NaN`, typically `-Inf - (-Inf)`) as an automatic rejection instead of
#' letting `NaN` propagate into `log(runif(1)) < log_alpha` and abort the
#' chain. Legitimate `-Inf` (always reject) and `Inf` (always accept)
#' ratios are handled correctly, since `NaN` is the only case intercepted.
#'
#' @param log_alpha Log Metropolis-Hastings acceptance ratio.
#'
#' @return `TRUE` if the proposal is accepted, `FALSE` otherwise.
#' @keywords internal
#' @noRd
accept_proposal <- function(log_alpha) {
  if (is.nan(log_alpha)) return(FALSE)
  log(stats::runif(1)) < log_alpha
}

#' Posterior summary table (internal)
#'
#' Builds a data frame with the posterior mean, median, standard deviation
#' and a 95% credible interval for each parameter in `draws`.
#'
#' @param draws A named list of numeric vectors (or single-column matrices),
#'   one per scalar parameter.
#'
#' @return A data frame with one row per parameter.
#' @keywords internal
#' @noRd
summarize_draws <- function(draws) {
  rows <- lapply(draws, function(x) {
    x <- as.numeric(x)
    c(mean = mean(x), median = stats::median(x), sd = stats::sd(x),
      `2.5%` = unname(stats::quantile(x, 0.025)),
      `97.5%` = unname(stats::quantile(x, 0.975)))
  })
  out <- as.data.frame(do.call(rbind, rows))
  rownames(out) <- names(draws)
  out
}

#' Construct a `bsc_fit` object (internal)
#'
#' Common constructor used by every `bsc_*()` fitting function so that all
#' of them return an object with the same shape, supporting the shared
#' [print.bsc_fit()], [summary.bsc_fit()], [plot.bsc_fit()] and
#' [changepoint()] methods.
#'
#' @param subclass Character scalar, the specific model subclass (e.g.
#'   `"bsc_constant"`).
#' @param draws Named list of posterior draws (one entry per scalar
#'   parameter, plus `tau`).
#' @param acceptance_rate Named numeric vector of Metropolis-Hastings
#'   acceptance rates.
#' @param call The matched call of the fitting function.
#' @param model_info A named list with model metadata (sample size,
#'   number of regression coefficients, covariance structure, etc.).
#'
#' @return An object of class `c(subclass, "bsc_fit")`.
#' @keywords internal
#' @noRd
new_bsc_fit <- function(subclass, draws, acceptance_rate, call, model_info) {
  structure(
    list(
      draws = draws,
      summary = summarize_draws(draws),
      acceptance_rate = acceptance_rate,
      call = call,
      model_info = model_info
    ),
    class = c(subclass, "bsc_fit")
  )
}
