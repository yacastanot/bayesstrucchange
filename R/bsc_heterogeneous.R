#' Bayesian single-changepoint regression with heterogeneous variance
#'
#' Fits the two-regime linear regression model with a single unknown
#' changepoint `tau` and heterogeneous residual variance within each regime
#' (thesis Chapter 3, Section 3.2, equations 3.13-3.20):
#' \deqn{y_i = x_i'\beta_1 + \epsilon_{1i}, \; \epsilon_{1i} \sim N(0, \sigma_{1i}^2), \quad i = 1, \dots, \tau}
#' \deqn{y_i = x_i'\beta_2 + \epsilon_{2i}, \; \epsilon_{2i} \sim N(0, \sigma_{2i}^2), \quad i = \tau+1, \dots, n}
#' with \eqn{\log(\sigma_{di}^2) = z_i'\gamma_d}, \eqn{d = 1, 2}, so the
#' variance can change smoothly with a set of covariates `z` within each
#' regime (unlike [bsc_constant()], where it is a single free parameter per
#' regime). Priors are \eqn{\beta_d \sim N(0, 10^k I_p)},
#' \eqn{\gamma_d \sim N(0, 10^k I_r)} and
#' \eqn{\tau \sim \mathrm{Unif}\{p+1, \dots, n-p-1\}}.
#'
#' Estimation is by a Metropolis-within-Gibbs sampler. \eqn{\beta_1, \beta_2}
#' are drawn exactly from their conjugate full conditional (multivariate
#' normal, eq. 3.18). \eqn{\gamma_1, \gamma_2} have no closed-form full
#' conditional; they are updated with an independence Metropolis-Hastings
#' step whose proposal is built from Gamerman's (1997) / Cepeda's (2001)
#' working-variable / Fisher-scoring approximation (eqs. 3.19-3.20). `tau`
#' is updated with a bounded random-walk Metropolis step.
#'
#' @inheritParams bsc_constant
#' @param z Numeric design matrix for the log-variance, with `n` rows. If
#'   `NULL` (the default), `z` is set equal to `x` (or to an intercept-only
#'   column if `x` is also `NULL`). Passing an intercept-only `z` while `x`
#'   has other covariates reduces this model to two regimes each with a
#'   single free variance parameter, as in [bsc_constant()] but estimated
#'   with a Metropolis-Hastings step instead of exact conjugate sampling;
#'   passing covariates (e.g. a linear or quadratic time trend) lets the
#'   variance evolve within a regime, which is the model's main advantage
#'   over [bsc_constant()].
#'
#' @return An object of class `c("bsc_heterogeneous", "bsc_fit")`. The
#'   `draws` element is a named list with the retained posterior samples of
#'   `beta1`, `beta2` (`beta1_1`, `beta1_2`, ...), `gamma1`, `gamma2`
#'   (`gamma1_1`, `gamma1_2`, ...) and `tau`. Use `exp(draws$gamma1_1)` etc.
#'   to recover the fitted variance when `z` is intercept-only.
#'
#' @references
#' Castano, Y. (2019). *Modelos de regresion con punto de cambio y varianza
#' heterogenea: propuestas bayesianas* (MSc thesis). Universidad Nacional de
#' Colombia. Chapter 3, Section 3.2.
#'
#' Cepeda-Cuervo, E. (2001). *Modelagem da variabilidade em modelos
#' lineares generalizados* (PhD thesis). Universidade Federal do Rio de
#' Janeiro.
#'
#' Gamerman, D. (1997). Sampling from the posterior distribution in
#' generalized linear mixed models. *Statistics and Computing*, 7(1), 57-68.
#'
#' @seealso [bsc_constant()] for the analogous model with constant variance.
#'
#' @export
#'
#' @examples
#' set.seed(1)
#' n <- 80
#' y <- c(rnorm(40, mean = 0, sd = 1), rnorm(40, mean = 3, sd = 3))
#' fit <- bsc_heterogeneous(y, n_burn = 200, n_iter = 800, thin = 2)
#' print(fit)
#' changepoint(fit)
bsc_heterogeneous <- function(y, x = NULL, z = NULL,
                               prior_scale = 4, delta = 1,
                               tau_init = NULL,
                               n_burn = 5000, n_iter = 20000, thin = 2,
                               verbose = FALSE, verbose_every = 5000) {

  call <- match.call()
  y <- as.numeric(y)
  n <- length(y)
  if (is.null(x)) x <- matrix(1, nrow = n, ncol = 1)
  x <- as.matrix(x)
  if (is.null(z)) z <- x
  z <- as.matrix(z)
  if (nrow(x) != n || nrow(z) != n) {
    stop("`x` and `z` must have as many rows as `y` has elements.", call. = FALSE)
  }
  p <- ncol(x); r <- ncol(z)

  Y <- matrix(y, ncol = 1)
  X <- x; Z <- z
  k <- prior_scale
  n_total <- n_burn + n_iter
  p_max <- max(p, r)

  bg1 <- rep(0, p); Bg1 <- diag(10^k, p)
  bg2 <- rep(0, p); Bg2 <- diag(10^k, p)
  gb1 <- rep(0, r); Gb1 <- diag(10^k, r)
  gb2 <- rep(0, r); Gb2 <- diag(10^k, r)

  Bg1_inv <- solve(Bg1); Bg1_inv_b <- Bg1_inv %*% bg1
  Bg2_inv <- solve(Bg2); Bg2_inv_b <- Bg2_inv %*% bg2
  Gb1_inv <- solve(Gb1); Gb1_inv_g <- Gb1_inv %*% gb1
  Gb2_inv <- solve(Gb2); Gb2_inv_g <- Gb2_inv %*% gb2

  beta1_c <- matrix(NA_real_, n_total, p)
  beta2_c <- matrix(NA_real_, n_total, p)
  gamma1_c <- matrix(NA_real_, n_total, r)
  gamma2_c <- matrix(NA_real_, n_total, r)
  tau_c <- numeric(n_total)
  n_accept_g1 <- 0; n_accept_g2 <- 0; n_accept_tau <- 0

  tau0 <- if (is.null(tau_init)) floor(n / 2) else tau_init
  idx0 <- 1:tau0; idx0c <- (tau0 + 1):n
  X0 <- X[idx0, , drop = FALSE]; X0c <- X[idx0c, , drop = FALSE]
  Z0 <- Z[idx0, , drop = FALSE]; Z0c <- Z[idx0c, , drop = FALSE]
  Y0 <- Y[idx0, , drop = FALSE]; Y0c <- Y[idx0c, , drop = FALSE]
  beta1_c[1, ] <- drop(solve(t(X0) %*% X0) %*% t(X0) %*% Y0)
  beta2_c[1, ] <- drop(solve(t(X0c) %*% X0c) %*% t(X0c) %*% Y0c)
  gamma1_c[1, ] <- drop(solve(t(Z0) %*% Z0) %*% t(Z0) %*% log((Y0 - X0 %*% beta1_c[1, ])^2))
  gamma2_c[1, ] <- drop(solve(t(Z0c) %*% Z0c) %*% t(Z0c) %*% log((Y0c - X0c %*% beta2_c[1, ])^2))
  tau_c[1] <- tau0

  for (i in 2:n_total) {

    tau_prev <- floor(tau_c[i - 1])
    idx1 <- 1:tau_prev; idx2 <- (tau_prev + 1):n
    X1 <- X[idx1, , drop = FALSE]; X2 <- X[idx2, , drop = FALSE]
    Z1 <- Z[idx1, , drop = FALSE]; Z2 <- Z[idx2, , drop = FALSE]
    Y1 <- Y[idx1, , drop = FALSE]; Y2 <- Y[idx2, , drop = FALSE]

    ## beta_d | y, gamma, tau (Gibbs, eq. 3.18)
    prec1 <- drop(exp(-Z1 %*% gamma1_c[i - 1, ]))
    prec2 <- drop(exp(-Z2 %*% gamma2_c[i - 1, ]))
    Bg11 <- solve(Bg1_inv + t(X1 * prec1) %*% X1)
    Bg12 <- solve(Bg2_inv + t(X2 * prec2) %*% X2)
    bg11 <- drop(Bg11 %*% (Bg1_inv_b + t(X1 * prec1) %*% Y1))
    bg12 <- drop(Bg12 %*% (Bg2_inv_b + t(X2 * prec2) %*% Y2))
    beta1_c[i, ] <- mvtnorm::rmvnorm(1, bg11, Bg11)
    beta2_c[i, ] <- mvtnorm::rmvnorm(1, bg12, Bg12)

    ## gamma_d | y, beta, tau (working-variable / Fisher-scoring proposal,
    ## eqs. 3.19-3.20, with a Metropolis-Hastings correction, eq. algorithm
    ## step 4 of Section 3.2)
    res1 <- Y1 - X1 %*% beta1_c[i, ]; res2 <- Y2 - X2 %*% beta2_c[i, ]
    ywork1 <- drop(Z1 %*% gamma1_c[i - 1, ] + (res1^2) * exp(-Z1 %*% gamma1_c[i - 1, ]) - 1)
    ywork2 <- drop(Z2 %*% gamma2_c[i - 1, ] + (res2^2) * exp(-Z2 %*% gamma2_c[i - 1, ]) - 1)

    Gb11 <- solve(Gb1_inv + 0.5 * t(Z1) %*% Z1)
    Gb12 <- solve(Gb2_inv + 0.5 * t(Z2) %*% Z2)
    gb11 <- drop(Gb11 %*% (Gb1_inv_g + 0.5 * t(Z1) %*% ywork1))
    gb12 <- drop(Gb12 %*% (Gb2_inv_g + 0.5 * t(Z2) %*% ywork2))
    gamma1_prop <- drop(mvtnorm::rmvnorm(1, gb11, Gb11))
    gamma2_prop <- drop(mvtnorm::rmvnorm(1, gb12, Gb12))

    ywork1_prop <- drop(Z1 %*% gamma1_prop + (res1^2) * exp(-Z1 %*% gamma1_prop) - 1)
    ywork2_prop <- drop(Z2 %*% gamma2_prop + (res2^2) * exp(-Z2 %*% gamma2_prop) - 1)
    gb11_prop <- drop(Gb11 %*% (Gb1_inv_g + 0.5 * t(Z1) %*% ywork1_prop))
    gb12_prop <- drop(Gb12 %*% (Gb2_inv_g + 0.5 * t(Z2) %*% ywork2_prop))

    log_alpha_g1 <-
      sum(stats::dnorm(Y1, X1 %*% beta1_c[i, ], sqrt(exp(Z1 %*% gamma1_prop)), log = TRUE)) -
      sum(stats::dnorm(Y1, X1 %*% beta1_c[i, ], sqrt(exp(Z1 %*% gamma1_c[i - 1, ])), log = TRUE)) +
      mvtnorm::dmvnorm(gamma1_prop, gb1, Gb1, log = TRUE) -
      mvtnorm::dmvnorm(gamma1_c[i - 1, ], gb1, Gb1, log = TRUE) +
      mvtnorm::dmvnorm(gamma1_prop, gb11, Gb11, log = TRUE) -
      mvtnorm::dmvnorm(gamma1_c[i - 1, ], gb11_prop, Gb11, log = TRUE)

    if (accept_proposal(log_alpha_g1)) {
      n_accept_g1 <- n_accept_g1 + 1
      gamma1_c[i, ] <- gamma1_prop
    } else {
      gamma1_c[i, ] <- gamma1_c[i - 1, ]
    }

    log_alpha_g2 <-
      sum(stats::dnorm(Y2, X2 %*% beta2_c[i, ], sqrt(exp(Z2 %*% gamma2_prop)), log = TRUE)) -
      sum(stats::dnorm(Y2, X2 %*% beta2_c[i, ], sqrt(exp(Z2 %*% gamma2_c[i - 1, ])), log = TRUE)) +
      mvtnorm::dmvnorm(gamma2_prop, gb2, Gb2, log = TRUE) -
      mvtnorm::dmvnorm(gamma2_c[i - 1, ], gb2, Gb2, log = TRUE) +
      mvtnorm::dmvnorm(gamma2_prop, gb12, Gb12, log = TRUE) -
      mvtnorm::dmvnorm(gamma2_c[i - 1, ], gb12_prop, Gb12, log = TRUE)

    if (accept_proposal(log_alpha_g2)) {
      n_accept_g2 <- n_accept_g2 + 1
      gamma2_c[i, ] <- gamma2_prop
    } else {
      gamma2_c[i, ] <- gamma2_c[i - 1, ]
    }

    ## tau | y, beta, gamma (bounded random-walk Metropolis)
    tau_prop <- propose_tau(tau_c[i - 1], p_max + 1, n - p_max - 1, delta)
    tau_prop_f <- floor(tau_prop)
    idx1p <- 1:tau_prop_f; idx2p <- (tau_prop_f + 1):n
    X1p <- X[idx1p, , drop = FALSE]; X2p <- X[idx2p, , drop = FALSE]
    Z1p <- Z[idx1p, , drop = FALSE]; Z2p <- Z[idx2p, , drop = FALSE]
    Y1p <- Y[idx1p, , drop = FALSE]; Y2p <- Y[idx2p, , drop = FALSE]

    log_alpha_tau <-
      sum(stats::dnorm(Y1p, X1p %*% beta1_c[i, ], sqrt(exp(Z1p %*% gamma1_c[i, ])), log = TRUE)) -
      sum(stats::dnorm(Y1, X1 %*% beta1_c[i, ], sqrt(exp(Z1 %*% gamma1_c[i, ])), log = TRUE)) +
      sum(stats::dnorm(Y2p, X2p %*% beta2_c[i, ], sqrt(exp(Z2p %*% gamma2_c[i, ])), log = TRUE)) -
      sum(stats::dnorm(Y2, X2 %*% beta2_c[i, ], sqrt(exp(Z2 %*% gamma2_c[i, ])), log = TRUE))

    if (accept_proposal(log_alpha_tau)) {
      n_accept_tau <- n_accept_tau + 1
      tau_c[i] <- tau_prop
    } else {
      tau_c[i] <- tau_c[i - 1]
    }

    if (verbose && i %% verbose_every == 0) {
      message(sprintf("iteration %d/%d - acceptance  gamma1: %.1f%%  gamma2: %.1f%%  tau: %.1f%%",
                       i, n_total, n_accept_g1 * 100 / i, n_accept_g2 * 100 / i,
                       n_accept_tau * 100 / i))
    }
  }

  keep <- seq(n_burn + 1, n_total, by = thin)

  draws <- list()
  for (j in seq_len(p)) draws[[paste0("beta1_", j)]] <- beta1_c[keep, j]
  for (j in seq_len(p)) draws[[paste0("beta2_", j)]] <- beta2_c[keep, j]
  for (j in seq_len(r)) draws[[paste0("gamma1_", j)]] <- gamma1_c[keep, j]
  for (j in seq_len(r)) draws[[paste0("gamma2_", j)]] <- gamma2_c[keep, j]
  draws$tau <- tau_c[keep]

  new_bsc_fit(
    subclass = "bsc_heterogeneous",
    draws = draws,
    acceptance_rate = c(gamma1 = n_accept_g1 / (n_total - 1),
                         gamma2 = n_accept_g2 / (n_total - 1),
                         tau = n_accept_tau / (n_total - 1)),
    call = call,
    model_info = list(n = n, p = p, r = r, covariance = "heterogeneous")
  )
}
