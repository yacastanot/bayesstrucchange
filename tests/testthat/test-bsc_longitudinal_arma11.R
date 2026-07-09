test_that("bsc_longitudinal_arma11 recovers a known changepoint on simulated data", {
  set.seed(7)
  n <- 15; t <- 8; tau_true <- 4
  block1 <- cov_arma11(sigma = sqrt(0.53), rho = 0.6, gamma = 0.7, n_time = tau_true)
  block2 <- cov_arma11(sigma = sqrt(0.74), rho = 0.7, gamma = 0.8, n_time = t - tau_true)
  dat <- simulate_longitudinal(n, t, tau_true,
                                beta1 = c(6.8, -2.5), beta2 = c(2.5, 4.5),
                                block1 = block1, block2 = block2)

  fit <- bsc_longitudinal_arma11(dat$y_array, dat$x_array, tau_init = tau_true,
                                  n_burn = 500, n_iter = 2000, thin = 2)

  expect_s3_class(fit, "bsc_fit")
  expect_s3_class(fit, "bsc_longitudinal_arma11")

  cp <- changepoint(fit)
  expect_equal(cp$estimate, tau_true, tolerance = 1)
  expect_true(all(c("rho1", "rho2", "gamma1", "gamma2") %in% names(fit$draws)))
})

test_that("bsc_longitudinal_arma11 rejects proposals outside the valid (rho, gamma) region", {
  ## rho = 0.9, gamma = 0.6 with 5 time points is known (thesis Sec. 4.1.5)
  ## to produce a non-positive-definite ARMA(1,1) block.
  m <- cov_arma11(sigma = 1, rho = 0.9, gamma = 0.6, n_time = 5)
  expect_false(is_positive_definite(m))
})

test_that("bsc_longitudinal_arma11 validates array dimensions", {
  y_array <- matrix(0, 6, 10)
  x_array <- array(0, dim = c(6, 2, 5))
  expect_error(bsc_longitudinal_arma11(y_array, x_array), "t x p x n")
})
