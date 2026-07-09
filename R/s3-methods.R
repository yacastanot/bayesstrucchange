#' Print a `bsc_fit` object
#'
#' @param x An object of class `"bsc_fit"`, as returned by [bsc_constant()],
#'   [bsc_heterogeneous()], [bsc_longitudinal_cs()], [bsc_longitudinal_ar1()]
#'   or [bsc_longitudinal_arma11()].
#' @param digits Number of significant digits to print.
#' @param ... Further arguments, currently ignored.
#'
#' @return `x`, invisibly.
#' @export
print.bsc_fit <- function(x, digits = 4, ...) {
  cat("<", class(x)[1], "> Bayesian single-changepoint model\n", sep = "")
  cat("Call: "); print(x$call)
  cat("\n")
  if (!is.null(x$model_info$n)) {
    cat("Observations:", x$model_info$n)
    if (!is.null(x$model_info$n_subjects)) {
      cat(" (", x$model_info$n_subjects, " subjects x ",
          x$model_info$n_time, " time points)", sep = "")
    }
    cat("\n")
  }
  if (!is.null(x$model_info$covariance)) {
    cat("Covariance structure:", x$model_info$covariance, "\n")
  }
  cat("Posterior draws retained:", length(x$draws$tau), "\n\n")

  cat("Metropolis-Hastings acceptance rate(s):\n")
  print(round(x$acceptance_rate * 100, 1))

  cat("\nPosterior summary:\n")
  print(round(x$summary, digits))

  cp <- changepoint(x)
  cat(sprintf("\nChangepoint (tau): %s (95%% CI: %s - %s)\n",
              format(cp$estimate, digits = digits),
              format(cp$ci[1], digits = digits),
              format(cp$ci[2], digits = digits)))

  invisible(x)
}

#' Summarize a `bsc_fit` object
#'
#' In addition to the posterior mean, median, standard deviation and 95%
#' credible interval already stored in `object$summary`, this method
#' computes the effective sample size and Geweke convergence diagnostic for
#' every parameter, using \pkg{coda}.
#'
#' @param object An object of class `"bsc_fit"`.
#' @param ... Further arguments, currently ignored.
#'
#' @return An object of class `"summary.bsc_fit"`: a list with elements
#'   `table` (the posterior summary augmented with effective sample size and
#'   Geweke's Z statistic) and `acceptance_rate`.
#' @export
summary.bsc_fit <- function(object, ...) {
  mc <- coda::mcmc(as.data.frame(object$draws))
  ess <- coda::effectiveSize(mc)
  gew <- coda::geweke.diag(mc)$z

  table <- object$summary
  table$ess <- ess[rownames(table)]
  table$geweke_z <- gew[rownames(table)]

  out <- list(table = table, acceptance_rate = object$acceptance_rate,
              call = object$call)
  class(out) <- "summary.bsc_fit"
  out
}

#' @export
print.summary.bsc_fit <- function(x, digits = 4, ...) {
  cat("Call: "); print(x$call)
  cat("\nMetropolis-Hastings acceptance rate(s):\n")
  print(round(x$acceptance_rate * 100, 1))
  cat("\nPosterior summary (ess = effective sample size,",
      "geweke_z = Geweke's convergence Z statistic):\n")
  print(round(x$table, digits))
  invisible(x)
}

#' Plot a `bsc_fit` object
#'
#' Draws either trace plots or histograms of the retained posterior draws
#' for every scalar parameter in the model, arranged in a grid.
#'
#' @param x An object of class `"bsc_fit"`.
#' @param which One of `"trace"` (default) or `"histogram"`.
#' @param ask Passed to [graphics::par()]; set to `TRUE` to pause between
#'   pages when there are more parameters than fit on one page.
#' @param ... Further arguments passed to [graphics::plot()] or
#'   [graphics::hist()].
#'
#' @return `x`, invisibly.
#' @export
plot.bsc_fit <- function(x, which = c("trace", "histogram"), ask = FALSE, ...) {
  which <- match.arg(which)
  params <- names(x$draws)
  n_par <- length(params)
  n_col <- min(2, n_par)
  n_row <- ceiling(n_par / n_col)

  op <- graphics::par(mfrow = c(min(n_row, 3), n_col), ask = ask)
  on.exit(graphics::par(op))

  for (p in params) {
    lab <- p
    if (which == "trace") {
      graphics::plot(stats::as.ts(x$draws[[p]]), xlab = "Iteration", ylab = "", main = lab, ...)
    } else {
      graphics::hist(x$draws[[p]], xlab = "", ylab = "", main = lab, nclass = 40, ...)
    }
  }
  invisible(x)
}

#' Extract the changepoint estimate from a fitted model
#'
#' @param object A fitted model object.
#' @param ... Further arguments passed to methods.
#'
#' @return A list with elements `estimate` (posterior median of `tau`),
#'   `ci` (a length-2 vector with the 95% credible interval) and `draws`
#'   (the full posterior sample of `tau`).
#' @export
changepoint <- function(object, ...) {
  UseMethod("changepoint")
}

#' @rdname changepoint
#' @export
changepoint.bsc_fit <- function(object, ...) {
  tau <- object$draws$tau
  list(
    estimate = stats::median(tau),
    ci = unname(stats::quantile(tau, c(0.025, 0.975))),
    draws = tau
  )
}
