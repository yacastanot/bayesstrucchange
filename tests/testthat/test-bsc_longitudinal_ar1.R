test_that("bsc_longitudinal_ar1 recovers a known changepoint on simulated data", {
  set.seed(7)
  n <- 15; t <- 8; tau_true <- 4
  block1 <- cov_ar1(sigma = 3, rho = 0.5, n_time = tau_true)
  block2 <- cov_ar1(sigma = 1.5, rho = 0.7, n_time = t - tau_true)
  dat <- simulate_longitudinal(n, t, tau_true,
                                beta1 = c(30, 5), beta2 = c(90, -5),
                                block1 = block1, block2 = block2)

  fit <- bsc_longitudinal_ar1(dat$y_array, dat$x_array, tau_init = tau_true,
                               n_burn = 500, n_iter = 2000, thin = 2)

  expect_s3_class(fit, "bsc_fit")
  expect_s3_class(fit, "bsc_longitudinal_ar1")

  cp <- changepoint(fit)
  expect_equal(cp$estimate, tau_true, tolerance = 1)
})

test_that("bsc_longitudinal_ar1 validates array dimensions", {
  y_array <- matrix(0, 6, 10)
  x_array <- array(0, dim = c(6, 2, 5))
  expect_error(bsc_longitudinal_ar1(y_array, x_array), "t x p x n")
})
