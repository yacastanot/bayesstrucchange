#' Bayesian single-changepoint regression with constant variance
#'
#' Fits the two-regime linear regression model with a single unknown
#' changepoint `tau` and constant (homoscedastic) residual variance within
#' each regime (thesis Chapter 3, Section 3.1, equations 3.1-3.12):
#' \deqn{y_i = x_i'\beta_1 + \epsilon_{1i}, \; \epsilon_{1i} \sim N(0, \sigma_1^2), \quad i = 1, \dots, \tau}
#' \deqn{y_i = x_i'\beta_2 + \epsilon_{2i}, \; \epsilon_{2i} \sim N(0, \sigma_2^2), \quad i = \tau+1, \dots, n}
#' with priors \eqn{\beta_d \sim N(0, 10^k I_p)}, \eqn{\sigma_d^2 \sim
#' IG(v_0/2, v_0 \lambda_0/2)} with \eqn{\lambda_0 = 10^k}, and
#' \eqn{\tau \sim \mathrm{Unif}\{p+1, \dots, n-p-1\}}.
#'
#' Estimation is by a Metropolis-within-Gibbs sampler: \eqn{\beta_1, \beta_2}
#' and \eqn{\sigma_1^2, \sigma_2^2} are drawn exactly from their conjugate
#' full conditionals (multivariate normal and inverse-gamma, respectively),
#' and `tau` is updated with a bounded random-walk Metropolis step.
#'
#' @param y Numeric response vector of length `n`.
#' @param x Numeric design matrix with `n` rows (one row per observation of
#'   `y`, in the same order used to define the changepoint). If `NULL`
#'   (the default), an intercept-only design (a single column of `1`s) is
#'   used, giving a simple two-regime mean-shift model.
#' @param prior_scale Exponent `k` controlling the vagueness of the priors
#'   for \eqn{\beta_d} and \eqn{\sigma_d^2}: `beta_d ~ N(0, 10^k I)` and the
#'   inverse-gamma scale is `lambda_0 = 10^k`. Defaults to `4`.
#' @param v0 Prior degrees of freedom for the inverse-gamma prior on
#'   \eqn{\sigma_d^2}. Defaults to `0.001` (a vague prior).
#' @param delta Half-width of the bounded random-walk proposal for `tau`.
#'   Defaults to `1`; increase it for long series where the default step
#'   would take many iterations to traverse the admissible range (see
#'   [changepoint_sic_scan()] for a way to also pick a better starting
#'   value).
#' @param tau_init Optional starting value for `tau`. Defaults to
#'   `floor(n / 2)`.
#' @param n_burn Number of burn-in (warm-up) iterations to discard.
#' @param n_iter Number of iterations to keep after burn-in (before
#'   thinning).
#' @param thin Thinning interval applied to the post-burn-in draws.
#' @param verbose Logical; if `TRUE`, print progress messages every
#'   `verbose_every` iterations.
#' @param verbose_every Number of iterations between progress messages.
#'
#' @return An object of class `c("bsc_constant", "bsc_fit")`. See
#'   [print.bsc_fit()], [summary.bsc_fit()], [plot.bsc_fit()] and
#'   [changepoint()] for the available methods. The `draws` element is a
#'   named list with the retained posterior samples of `beta1`, `beta2`
#'   (one entry per regression coefficient, named `beta1_1`, `beta1_2`,
#'   ..., and likewise for regime 2), `sigma2_1`, `sigma2_2` and `tau`.
#'
#' @references
#' Castano, Y. (2019). *Modelos de regresion con punto de cambio y varianza
#' heterogenea: propuestas bayesianas* (MSc thesis). Universidad Nacional de
#' Colombia. Chapter 3, Section 3.1.
#'
#' @seealso [bsc_heterogeneous()] for the analogous model with heterogeneous
#'   variance.
#'
#' @export
#'
#' @examples
#' set.seed(1)
#' n <- 60
#' y <- c(rnorm(30, mean = 5, sd = 1), rnorm(30, mean = 10, sd = 1))
#' fit <- bsc_constant(y, n_burn = 200, n_iter = 800, thin = 2)
#' print(fit)
#' changepoint(fit)
bsc_constant <- function(y, x = NULL,
                          prior_scale = 4, v0 = 0.001, delta = 1,
                          tau_init = NULL,
                          n_burn = 5000, n_iter = 20000, thin = 2,
                          verbose = FALSE, verbose_every = 5000) {

  call <- match.call()
  y <- as.numeric(y)
  n <- length(y)
  if (is.null(x)) x <- matrix(1, nrow = n, ncol = 1)
  x <- as.matrix(x)
  if (nrow(x) != n) stop("`x` must have as many rows as `y` has elements.", call. = FALSE)
  p <- ncol(x)

  Y <- matrix(y, ncol = 1)
  X <- x

  k <- prior_scale
  n_total <- n_burn + n_iter

  b01 <- rep(0, p); B01 <- diag(10^k, p)
  b02 <- rep(0, p); B02 <- diag(10^k, p)
  lambda0 <- 10^k
  B01_inv <- solve(B01); B01_inv_b01 <- B01_inv %*% b01
  B02_inv <- solve(B02); B02_inv_b02 <- B02_inv %*% b02

  beta1_c <- matrix(NA_real_, n_total, p)
  beta2_c <- matrix(NA_real_, n_total, p)
  sigma1_c <- numeric(n_total)
  sigma2_c <- numeric(n_total)
  tau_c <- numeric(n_total)

  beta1_c[1, ] <- 0
  beta2_c[1, ] <- 0
  sigma1_c[1] <- 1
  sigma2_c[1] <- 1
  tau_c[1] <- if (is.null(tau_init)) floor(n / 2) else tau_init
  n_accept_tau <- 0

  for (i in 2:n_total) {

    tau_prev <- floor(tau_c[i - 1])
    idx1 <- 1:tau_prev
    idx2 <- (tau_prev + 1):n
    X1 <- X[idx1, , drop = FALSE]; Y1 <- Y[idx1, , drop = FALSE]
    X2 <- X[idx2, , drop = FALSE]; Y2 <- Y[idx2, , drop = FALSE]

    ## beta_d | y, sigma^2, tau (Gibbs, eq. 3.7)
    B11 <- solve(t(X1) %*% X1 + B01_inv)
    B12 <- solve(t(X2) %*% X2 + B02_inv)
    b11 <- B11 %*% (B01_inv_b01 + t(X1) %*% Y1)
    b12 <- B12 %*% (B02_inv_b02 + t(X2) %*% Y2)
    beta1_c[i, ] <- mvtnorm::rmvnorm(1, b11, B11)
    beta2_c[i, ] <- mvtnorm::rmvnorm(1, b12, B12)

    ## sigma_d^2 | y, beta, tau (Gibbs, eq. 3.9)
    res1 <- Y1 - X1 %*% beta1_c[i, ]
    res2 <- Y2 - X2 %*% beta2_c[i, ]
    v11 <- (tau_prev + v0) / 2
    v12 <- ((n - tau_prev) + v0) / 2
    lambda11 <- (v0 * lambda0 + drop(t(res1) %*% res1)) / 2
    lambda12 <- (v0 * lambda0 + drop(t(res2) %*% res2)) / 2
    sigma1_c[i] <- invgamma::rinvgamma(1, v11, lambda11)
    sigma2_c[i] <- invgamma::rinvgamma(1, v12, lambda12)

    ## tau | y, beta, sigma^2 (bounded random-walk Metropolis, eq. 3.12)
    tau_prop <- propose_tau(tau_c[i - 1], p + 1, n - p - 1, delta)
    tau_prop_f <- floor(tau_prop)
    idx1p <- 1:tau_prop_f
    idx2p <- (tau_prop_f + 1):n
    X1p <- X[idx1p, , drop = FALSE]; Y1p <- Y[idx1p, , drop = FALSE]
    X2p <- X[idx2p, , drop = FALSE]; Y2p <- Y[idx2p, , drop = FALSE]

    log_alpha <-
      sum(stats::dnorm(Y1p, X1p %*% beta1_c[i, ], sqrt(sigma1_c[i]), log = TRUE)) -
      sum(stats::dnorm(Y1, X1 %*% beta1_c[i, ], sqrt(sigma1_c[i]), log = TRUE)) +
      sum(stats::dnorm(Y2p, X2p %*% beta2_c[i, ], sqrt(sigma2_c[i]), log = TRUE)) -
      sum(stats::dnorm(Y2, X2 %*% beta2_c[i, ], sqrt(sigma2_c[i]), log = TRUE))

    if (accept_proposal(log_alpha)) {
      n_accept_tau <- n_accept_tau + 1
      tau_c[i] <- tau_prop
    } else {
      tau_c[i] <- tau_c[i - 1]
    }

    if (verbose && i %% verbose_every == 0) {
      message(sprintf("iteration %d/%d - tau acceptance rate: %.1f%%",
                       i, n_total, n_accept_tau * 100 / i))
    }
  }

  keep <- seq(n_burn + 1, n_total, by = thin)

  draws <- list()
  for (j in seq_len(p)) draws[[paste0("beta1_", j)]] <- beta1_c[keep, j]
  for (j in seq_len(p)) draws[[paste0("beta2_", j)]] <- beta2_c[keep, j]
  draws$sigma2_1 <- sigma1_c[keep]
  draws$sigma2_2 <- sigma2_c[keep]
  draws$tau <- tau_c[keep]

  new_bsc_fit(
    subclass = "bsc_constant",
    draws = draws,
    acceptance_rate = c(tau = n_accept_tau / (n_total - 1)),
    call = call,
    model_info = list(n = n, p = p, covariance = "constant (homoscedastic)")
  )
}
