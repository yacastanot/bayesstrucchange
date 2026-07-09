#' Bayesian single-changepoint longitudinal model with ARMA(1,1) covariance
#'
#' Fits a balanced-panel (longitudinal) linear regression model with a
#' single unknown changepoint `tau` in the time index and an ARMA(1,1)
#' within-subject covariance in each regime (thesis Chapter 3, Section 3.4,
#' equations 3.21, 3.25, 3.27, 3.30, 3.32-3.35):
#' \deqn{y_{ij} = x_{ij}'\beta_1 + \epsilon_{1ij}, \quad j = 1, \dots, \tau}
#' \deqn{y_{ij} = x_{ij}'\beta_2 + \epsilon_{2ij}, \quad j = \tau+1, \dots, t}
#' for subject \eqn{i = 1, \dots, n}, with \eqn{Var(y_i) = \sigma_d^2 M_d},
#' \eqn{(M_d)_{jj} = 1}, \eqn{(M_d)_{jk} = \rho_d \gamma_d^{|j-k|-1}} for
#' \eqn{j \neq k} (see [cov_arma11()]). Priors are
#' \eqn{\beta_d \sim N(0, 10^k I_p)},
#' \eqn{\sigma_d^2 \sim IG(10^{-k}, 10^{-k} \times 100)},
#' \eqn{\rho_d \sim Beta(a_{\rho d}, b_{\rho d})},
#' \eqn{\gamma_d \sim Beta(a_{\gamma d}, b_{\gamma d})} and
#' \eqn{\tau \sim \mathrm{Unif}\{2, \dots, t-2\}}.
#'
#' Estimation follows the same Metropolis-within-Gibbs scheme as
#' [bsc_longitudinal_cs()] and [bsc_longitudinal_ar1()] (conjugate Gibbs
#' steps for \eqn{\beta_d} and \eqn{\sigma_d^2}; reflected random-walk
#' Metropolis-Hastings for \eqn{\rho_d} and \eqn{\gamma_d}; bounded
#' random-walk Metropolis for `tau`), with two differences specific to
#' ARMA(1,1): (1) an extra pair of Metropolis-Hastings steps updates
#' \eqn{\gamma_1, \gamma_2} (eq. 3.34); and (2) because not every
#' `(rho, gamma)` pair in `[0, 1] x [0, 1]` produces a positive-definite
#' covariance matrix (unlike compound symmetry or AR(1), which have a single
#' correlation parameter), every proposal for `rho`, `gamma` or `tau` is
#' checked with [is_positive_definite()] and rejected outright if it falls
#' outside the valid region.
#'
#' Because ARMA(1,1) has two correlation-type parameters per regime, `gamma`
#' can be weakly identified when segments are short, and a flat
#' `Beta(1, 1)` prior may let its chain drift to and stick at a boundary (0
#' or 1) with a collapsing posterior standard deviation. If that happens,
#' tighten `a_gamma1`/`b_gamma1`/`a_gamma2`/`b_gamma2` towards a symmetric,
#' moderately informative prior (e.g. `Beta(4, 4)`, the default) instead of
#' the flat `Beta(1, 1)`; see the thesis Section 4.1.5 for a worked
#' comparison of prior choices.
#'
#' @inheritParams bsc_longitudinal_cs
#' @param a_gamma1,b_gamma1,a_gamma2,b_gamma2 Shape parameters of the
#'   \eqn{Beta(a, b)} prior on \eqn{\gamma_1} and \eqn{\gamma_2}. Default to
#'   `4` (a symmetric, moderately informative prior); see Details.
#'
#' @return An object of class `c("bsc_longitudinal_arma11", "bsc_fit")`.
#'   The `draws` element is a named list with the retained posterior
#'   samples of `beta1_1, beta1_2, ...`, `beta2_1, beta2_2, ...`,
#'   `sigma2_1`, `sigma2_2`, `rho1`, `rho2`, `gamma1`, `gamma2` and `tau`.
#'
#' @references
#' Castano, Y. (2019). *Modelos de regresion con punto de cambio y varianza
#' heterogenea: propuestas bayesianas* (MSc thesis). Universidad Nacional de
#' Colombia. Chapter 3, Section 3.4.
#'
#' @seealso [bsc_longitudinal_cs()] and [bsc_longitudinal_ar1()] for the
#'   compound-symmetry and AR(1) within-subject covariance structures, of
#'   which ARMA(1,1) is a generalization (`gamma = 1` gives compound
#'   symmetry, `gamma = rho` gives AR(1)).
#'
#' @export
#'
#' @examples
#' set.seed(7)
#' n <- 10; t <- 6; tau <- 3
#' beta1 <- c(6.8, -2.5); beta2 <- c(2.5, 4.5)
#' block1 <- cov_arma11(sigma = sqrt(0.53), rho = 0.6, gamma = 0.7, n_time = tau)
#' block2 <- cov_arma11(sigma = sqrt(0.74), rho = 0.7, gamma = 0.8, n_time = t - tau)
#' x_t <- cbind(1, (1:t) / t)
#' y_array <- matrix(NA_real_, t, n)
#' x_array <- array(x_t, dim = c(t, 2, n))
#' for (i in seq_len(n)) {
#'   y_array[1:tau, i]     <- mvtnorm::rmvnorm(1, x_t[1:tau, ] %*% beta1, block1)
#'   y_array[(tau+1):t, i] <- mvtnorm::rmvnorm(1, x_t[(tau+1):t, ] %*% beta2, block2)
#' }
#' \donttest{
#' fit <- bsc_longitudinal_arma11(y_array, x_array, n_burn = 200, n_iter = 800, thin = 2)
#' print(fit)
#' }
bsc_longitudinal_arma11 <- function(y_array, x_array,
                                     prior_scale = 4,
                                     a_rho1 = 7, b_rho1 = 5,
                                     a_rho2 = 7, b_rho2 = 5,
                                     a_gamma1 = 4, b_gamma1 = 4,
                                     a_gamma2 = 4, b_gamma2 = 4,
                                     delta = 1,
                                     tau_init = NULL,
                                     n_burn = 2000, n_iter = 18000, thin = 5,
                                     verbose = FALSE, verbose_every = 2000) {

  call <- match.call()
  t_dim <- nrow(y_array); n <- ncol(y_array); p <- dim(x_array)[2]
  if (dim(x_array)[1] != t_dim || dim(x_array)[3] != n) {
    stop("`x_array` must have dimensions t x p x n, matching `y_array` (t x n).",
         call. = FALSE)
  }
  k <- prior_scale
  n_total <- n_burn + n_iter
  p_min <- 2

  b01 <- rep(0, p); B01 <- diag(10^k, p)
  b02 <- rep(0, p); B02 <- diag(10^k, p)
  v0 <- 10^(-k); sigma2_0 <- 100

  B01_inv <- solve(B01); B01_inv_b01 <- B01_inv %*% b01
  B02_inv <- solve(B02); B02_inv_b02 <- B02_inv %*% b02

  beta1_c <- matrix(NA_real_, n_total, p)
  beta2_c <- matrix(NA_real_, n_total, p)
  sigma1_c <- numeric(n_total); sigma2_c <- numeric(n_total)
  rho1_c <- numeric(n_total); rho2_c <- numeric(n_total)
  gamma1_c <- numeric(n_total); gamma2_c <- numeric(n_total)
  tau_c <- numeric(n_total)
  n_accept_rho1 <- 0; n_accept_rho2 <- 0
  n_accept_gamma1 <- 0; n_accept_gamma2 <- 0; n_accept_tau <- 0

  beta1_c[1, ] <- 0; beta2_c[1, ] <- 0
  sigma1_c[1] <- 1; sigma2_c[1] <- 1
  rho1_c[1] <- 0.5; rho2_c[1] <- 0.5
  gamma1_c[1] <- 0.5; gamma2_c[1] <- 0.5
  tau_c[1] <- if (is.null(tau_init)) floor(t_dim / 2) else tau_init

  extract_xj <- function(idx, j) matrix(x_array[idx, , j], nrow = length(idx), ncol = p)

  ## Unlike AR(1)/compound symmetry (a single correlation parameter),
  ## ARMA(1,1) requires an explicit positive-definiteness check: not every
  ## (rho, gamma) pair in [0, 1] x [0, 1] is a valid covariance, and an
  ## invalid proposal would otherwise make dmvnorm() return NaN silently.
  accumulate_products <- function(idx, inv) {
    xtsx <- matrix(0, p, p); xtsy <- matrix(0, p, 1)
    for (j in 1:n) {
      xj <- extract_xj(idx, j)
      xtsxj <- t(xj) %*% inv
      xtsx <- xtsx + xtsxj %*% xj
      xtsy <- xtsy + xtsxj %*% y_array[idx, j]
    }
    list(xtsx = xtsx, xtsy = xtsy)
  }

  loglik_blocks <- function(idx, beta, block) {
    total <- 0
    for (j in 1:n) {
      mu <- extract_xj(idx, j) %*% beta
      total <- total + mvtnorm::dmvnorm(y_array[idx, j], mu, block, log = TRUE)
    }
    total
  }

  quadratic_sum <- function(idx, beta, inv) {
    total <- 0
    for (j in 1:n) {
      res <- y_array[idx, j] - extract_xj(idx, j) %*% beta
      total <- total + drop(t(res) %*% inv %*% res)
    }
    total
  }

  for (i in 2:n_total) {

    tau_prev <- floor(tau_c[i - 1])
    idx1 <- 1:tau_prev; idx2 <- (tau_prev + 1):t_dim

    ## beta_d | y, sigma, rho, gamma, tau (Gibbs, eq. 3.25): weighted by the
    ## inverse of the FULL covariance (includes sigma^2)
    block1 <- cov_arma11(sqrt(sigma1_c[i - 1]), rho1_c[i - 1], gamma1_c[i - 1], tau_prev)
    block2 <- cov_arma11(sqrt(sigma2_c[i - 1]), rho2_c[i - 1], gamma2_c[i - 1], t_dim - tau_prev)
    inv1 <- solve(block1); inv2 <- solve(block2)

    p1 <- accumulate_products(idx1, inv1)
    p2 <- accumulate_products(idx2, inv2)
    Bb11 <- solve(p1$xtsx + B01_inv); bb11 <- drop(Bb11 %*% (p1$xtsy + B01_inv_b01))
    Bb12 <- solve(p2$xtsx + B02_inv); bb12 <- drop(Bb12 %*% (p2$xtsy + B02_inv_b02))
    beta1_c[i, ] <- mvtnorm::rmvnorm(1, bb11, Bb11)
    beta2_c[i, ] <- mvtnorm::rmvnorm(1, bb12, Bb12)

    ## sigma_d^2 | y, beta, rho, gamma, tau (Gibbs, eq. 3.27): weighted ONLY
    ## by the inverse of the CORRELATION matrix (no sigma^2 factor)
    corr1 <- cov_arma11(1, rho1_c[i - 1], gamma1_c[i - 1], tau_prev)
    corr2 <- cov_arma11(1, rho2_c[i - 1], gamma2_c[i - 1], t_dim - tau_prev)
    inv_corr1 <- solve(corr1); inv_corr2 <- solve(corr2)
    r1 <- quadratic_sum(idx1, beta1_c[i, ], inv_corr1)
    r2 <- quadratic_sum(idx2, beta2_c[i, ], inv_corr2)
    v11 <- (n * tau_prev + v0) / 2
    v12 <- (n * (t_dim - tau_prev) + v0) / 2
    lambda11 <- (v0 * sigma2_0 + r1) / 2
    lambda12 <- (v0 * sigma2_0 + r2) / 2
    sigma1_c[i] <- invgamma::rinvgamma(1, v11, lambda11)
    sigma2_c[i] <- invgamma::rinvgamma(1, v12, lambda12)

    ## rho1 | y, beta, sigma, gamma, tau: reflected random walk (eq. 3.30)
    rho1_prop <- if (rho1_c[i - 1] <= 0.5) {
      stats::runif(1, 0, 2 * rho1_c[i - 1])
    } else {
      stats::runif(1, 2 * rho1_c[i - 1] - 1, 1)
    }
    block1_rprop <- cov_arma11(sqrt(sigma1_c[i]), rho1_prop, gamma1_c[i - 1], tau_prev)
    block1_rcur <- cov_arma11(sqrt(sigma1_c[i]), rho1_c[i - 1], gamma1_c[i - 1], tau_prev)
    log_alpha_rho1 <- if (!is_positive_definite(block1_rprop)) {
      -Inf
    } else {
      stats::dbeta(rho1_prop, a_rho1, b_rho1, log = TRUE) -
        stats::dbeta(rho1_c[i - 1], a_rho1, b_rho1, log = TRUE) +
        loglik_blocks(idx1, beta1_c[i, ], block1_rprop) -
        loglik_blocks(idx1, beta1_c[i, ], block1_rcur)
    }

    if (accept_proposal(log_alpha_rho1)) {
      n_accept_rho1 <- n_accept_rho1 + 1
      rho1_c[i] <- rho1_prop
    } else {
      rho1_c[i] <- rho1_c[i - 1]
    }

    ## rho2 (analogous)
    rho2_prop <- if (rho2_c[i - 1] <= 0.5) {
      stats::runif(1, 0, 2 * rho2_c[i - 1])
    } else {
      stats::runif(1, 2 * rho2_c[i - 1] - 1, 1)
    }
    block2_rprop <- cov_arma11(sqrt(sigma2_c[i]), rho2_prop, gamma2_c[i - 1], t_dim - tau_prev)
    block2_rcur <- cov_arma11(sqrt(sigma2_c[i]), rho2_c[i - 1], gamma2_c[i - 1], t_dim - tau_prev)
    log_alpha_rho2 <- if (!is_positive_definite(block2_rprop)) {
      -Inf
    } else {
      stats::dbeta(rho2_prop, a_rho2, b_rho2, log = TRUE) -
        stats::dbeta(rho2_c[i - 1], a_rho2, b_rho2, log = TRUE) +
        loglik_blocks(idx2, beta2_c[i, ], block2_rprop) -
        loglik_blocks(idx2, beta2_c[i, ], block2_rcur)
    }

    if (accept_proposal(log_alpha_rho2)) {
      n_accept_rho2 <- n_accept_rho2 + 1
      rho2_c[i] <- rho2_prop
    } else {
      rho2_c[i] <- rho2_c[i - 1]
    }

    ## gamma1 | y, beta, sigma, rho, tau: reflected random walk (eq. 3.34)
    gamma1_prop <- if (gamma1_c[i - 1] <= 0.5) {
      stats::runif(1, 0, 2 * gamma1_c[i - 1])
    } else {
      stats::runif(1, 2 * gamma1_c[i - 1] - 1, 1)
    }
    block1_gprop <- cov_arma11(sqrt(sigma1_c[i]), rho1_c[i], gamma1_prop, tau_prev)
    block1_gcur <- cov_arma11(sqrt(sigma1_c[i]), rho1_c[i], gamma1_c[i - 1], tau_prev)
    log_alpha_gamma1 <- if (!is_positive_definite(block1_gprop)) {
      -Inf
    } else {
      stats::dbeta(gamma1_prop, a_gamma1, b_gamma1, log = TRUE) -
        stats::dbeta(gamma1_c[i - 1], a_gamma1, b_gamma1, log = TRUE) +
        loglik_blocks(idx1, beta1_c[i, ], block1_gprop) -
        loglik_blocks(idx1, beta1_c[i, ], block1_gcur)
    }

    if (accept_proposal(log_alpha_gamma1)) {
      n_accept_gamma1 <- n_accept_gamma1 + 1
      gamma1_c[i] <- gamma1_prop
    } else {
      gamma1_c[i] <- gamma1_c[i - 1]
    }

    ## gamma2 (analogous)
    gamma2_prop <- if (gamma2_c[i - 1] <= 0.5) {
      stats::runif(1, 0, 2 * gamma2_c[i - 1])
    } else {
      stats::runif(1, 2 * gamma2_c[i - 1] - 1, 1)
    }
    block2_gprop <- cov_arma11(sqrt(sigma2_c[i]), rho2_c[i], gamma2_prop, t_dim - tau_prev)
    block2_gcur <- cov_arma11(sqrt(sigma2_c[i]), rho2_c[i], gamma2_c[i - 1], t_dim - tau_prev)
    log_alpha_gamma2 <- if (!is_positive_definite(block2_gprop)) {
      -Inf
    } else {
      stats::dbeta(gamma2_prop, a_gamma2, b_gamma2, log = TRUE) -
        stats::dbeta(gamma2_c[i - 1], a_gamma2, b_gamma2, log = TRUE) +
        loglik_blocks(idx2, beta2_c[i, ], block2_gprop) -
        loglik_blocks(idx2, beta2_c[i, ], block2_gcur)
    }

    if (accept_proposal(log_alpha_gamma2)) {
      n_accept_gamma2 <- n_accept_gamma2 + 1
      gamma2_c[i] <- gamma2_prop
    } else {
      gamma2_c[i] <- gamma2_c[i - 1]
    }

    ## tau | y, beta, sigma, rho, gamma: bounded random-walk Metropolis
    ## (eq. 3.32)
    tau_prop <- propose_tau(tau_c[i - 1], p_min, t_dim - p_min, delta)
    tau_prop_f <- floor(tau_prop)
    idx1p <- 1:tau_prop_f; idx2p <- (tau_prop_f + 1):t_dim

    block1_tprop <- cov_arma11(sqrt(sigma1_c[i]), rho1_c[i], gamma1_c[i], tau_prop_f)
    block2_tprop <- cov_arma11(sqrt(sigma2_c[i]), rho2_c[i], gamma2_c[i], t_dim - tau_prop_f)
    block1_tcur <- cov_arma11(sqrt(sigma1_c[i]), rho1_c[i], gamma1_c[i], tau_prev)
    block2_tcur <- cov_arma11(sqrt(sigma2_c[i]), rho2_c[i], gamma2_c[i], t_dim - tau_prev)

    log_alpha_tau <- if (!is_positive_definite(block1_tprop) || !is_positive_definite(block2_tprop)) {
      -Inf
    } else {
      loglik_blocks(idx1p, beta1_c[i, ], block1_tprop) -
        loglik_blocks(idx1, beta1_c[i, ], block1_tcur) +
        loglik_blocks(idx2p, beta2_c[i, ], block2_tprop) -
        loglik_blocks(idx2, beta2_c[i, ], block2_tcur)
    }

    if (accept_proposal(log_alpha_tau)) {
      n_accept_tau <- n_accept_tau + 1
      tau_c[i] <- tau_prop
    } else {
      tau_c[i] <- tau_c[i - 1]
    }

    if (verbose && i %% verbose_every == 0) {
      message(sprintf(
        "iteration %d/%d - acceptance  rho1: %.1f%%  rho2: %.1f%%  gamma1: %.1f%%  gamma2: %.1f%%  tau: %.1f%%",
        i, n_total, n_accept_rho1 * 100 / i, n_accept_rho2 * 100 / i,
        n_accept_gamma1 * 100 / i, n_accept_gamma2 * 100 / i, n_accept_tau * 100 / i))
    }
  }

  keep <- seq(n_burn + 1, n_total, by = thin)

  draws <- list()
  for (j in seq_len(p)) draws[[paste0("beta1_", j)]] <- beta1_c[keep, j]
  for (j in seq_len(p)) draws[[paste0("beta2_", j)]] <- beta2_c[keep, j]
  draws$sigma2_1 <- sigma1_c[keep]
  draws$sigma2_2 <- sigma2_c[keep]
  draws$rho1 <- rho1_c[keep]
  draws$rho2 <- rho2_c[keep]
  draws$gamma1 <- gamma1_c[keep]
  draws$gamma2 <- gamma2_c[keep]
  draws$tau <- tau_c[keep]

  new_bsc_fit(
    subclass = "bsc_longitudinal_arma11",
    draws = draws,
    acceptance_rate = c(rho1 = n_accept_rho1 / (n_total - 1),
                         rho2 = n_accept_rho2 / (n_total - 1),
                         gamma1 = n_accept_gamma1 / (n_total - 1),
                         gamma2 = n_accept_gamma2 / (n_total - 1),
                         tau = n_accept_tau / (n_total - 1)),
    call = call,
    model_info = list(n = t_dim, p = p, n_subjects = n, n_time = t_dim,
                       covariance = "ARMA(1,1)")
  )
}
