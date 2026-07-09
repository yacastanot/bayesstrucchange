#' Compound symmetry covariance matrix
#'
#' Builds the compound symmetry (exchangeable) covariance matrix used by
#' [bsc_longitudinal_cs()]: \eqn{Var(y_i) = \sigma^2 M}, with \eqn{M_{jj} = 1}
#' and \eqn{M_{jk} = \rho} for \eqn{j \neq k}. This is always positive
#' definite for \eqn{\rho \in [0, 1)}.
#'
#' @param sigma Standard deviation (not variance) of the block.
#' @param rho Common correlation between any two measurements, in `[0, 1)`.
#' @param n_time Dimension of the block (number of within-subject
#'   measurements in the segment).
#'
#' @return An `n_time` x `n_time` covariance matrix.
#' @export
#'
#' @examples
#' cov_compound_symmetry(sigma = 2, rho = 0.6, n_time = 4)
cov_compound_symmetry <- function(sigma, rho, n_time) {
  m <- matrix(rho, n_time, n_time)
  diag(m) <- 1
  sigma^2 * m
}

#' First-order autoregressive AR(1) covariance matrix
#'
#' Builds the AR(1) covariance matrix used by [bsc_longitudinal_ar1()]:
#' \eqn{Var(y_i) = \sigma^2 [\rho^{|j-k|}]_{j,k}}.
#'
#' @inheritParams cov_compound_symmetry
#' @param rho Lag-1 autocorrelation, in `(-1, 1)`.
#'
#' @return An `n_time` x `n_time` covariance matrix.
#' @export
#'
#' @examples
#' cov_ar1(sigma = 2, rho = 0.6, n_time = 4)
cov_ar1 <- function(sigma, rho, n_time) {
  sigma^2 * rho^abs(outer(seq_len(n_time), seq_len(n_time), "-"))
}

#' ARMA(1,1) covariance matrix
#'
#' Builds the ARMA(1,1) covariance matrix used by
#' [bsc_longitudinal_arma11()]: \eqn{Var(y_i) = \sigma^2 M}, with
#' \eqn{M_{jj} = 1} and \eqn{M_{jk} = \rho \gamma^{|j-k|-1}} for
#' \eqn{j \neq k}. Setting `gamma = 1` reduces to compound symmetry and
#' `gamma = rho` reduces to AR(1). Not every `(rho, gamma)` pair in
#' `[0, 1] x [0, 1]` yields a positive-definite matrix; use
#' [is_positive_definite()] to check a candidate block before using it.
#'
#' @inheritParams cov_ar1
#' @param gamma Moving-average decay parameter, in `[0, 1]`.
#'
#' @return An `n_time` x `n_time` covariance matrix.
#' @export
#'
#' @examples
#' cov_arma11(sigma = 1, rho = 0.65, gamma = 0.95, n_time = 4)
cov_arma11 <- function(sigma, rho, gamma, n_time) {
  lag <- abs(outer(seq_len(n_time), seq_len(n_time), "-"))
  m <- ifelse(lag == 0, 1, rho * gamma^(lag - 1))
  sigma^2 * m
}

#' Check whether a matrix is positive definite
#'
#' A thin wrapper around [chol()] used by [bsc_longitudinal_arma11()] to
#' reject Metropolis-Hastings proposals that fall outside the valid
#' parameter region of the ARMA(1,1) covariance structure.
#'
#' @param m A square numeric matrix.
#'
#' @return `TRUE` if `m` is positive definite, `FALSE` otherwise.
#' @export
#'
#' @examples
#' is_positive_definite(cov_arma11(1, 0.65, 0.95, 4))
#' is_positive_definite(matrix(c(1, 2, 2, 1), 2, 2))
is_positive_definite <- function(m) {
  tryCatch({
    chol(m)
    TRUE
  }, error = function(e) FALSE)
}
