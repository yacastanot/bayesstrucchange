simulate_longitudinal <- function(n, t, tau, beta1, beta2, block1, block2, extra_x = NULL) {
  x_t <- if (is.null(extra_x)) cbind(1, seq_len(t)) else cbind(1, seq_len(t), extra_x)
  p <- ncol(x_t)
  y_array <- matrix(NA_real_, t, n)
  x_array <- array(x_t, dim = c(t, p, n))
  for (i in seq_len(n)) {
    mu1 <- drop(x_t[1:tau, , drop = FALSE] %*% beta1)
    mu2 <- drop(x_t[(tau + 1):t, , drop = FALSE] %*% beta2)
    y_array[1:tau, i] <- mvtnorm::rmvnorm(1, mu1, block1)
    y_array[(tau + 1):t, i] <- mvtnorm::rmvnorm(1, mu2, block2)
  }
  list(y_array = y_array, x_array = x_array)
}
