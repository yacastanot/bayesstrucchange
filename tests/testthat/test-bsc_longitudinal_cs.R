test_that("bsc_longitudinal_cs recovers a known changepoint on simulated data", {
  set.seed(7)
  n <- 15; t <- 8; tau_true <- 4
  block1 <- cov_compound_symmetry(sigma = 2, rho = 0.5, n_time = tau_true)
  block2 <- cov_compound_symmetry(sigma = 1.5, rho = 0.6, n_time = t - tau_true)
  dat <- simulate_longitudinal(n, t, tau_true,
                                beta1 = c(50, -3), beta2 = c(10, 4),
                                block1 = block1, block2 = block2)

  fit <- bsc_longitudinal_cs(dat$y_array, dat$x_array, tau_init = tau_true,
                              n_burn = 500, n_iter = 2000, thin = 2)

  expect_s3_class(fit, "bsc_fit")
  expect_s3_class(fit, "bsc_longitudinal_cs")

  cp <- changepoint(fit)
  expect_equal(cp$estimate, tau_true, tolerance = 1)
  expect_true(all(c("rho1", "rho2", "sigma2_1", "sigma2_2") %in% names(fit$draws)))
})

test_that("bsc_longitudinal_cs validates array dimensions", {
  y_array <- matrix(0, 6, 10)
  x_array <- array(0, dim = c(5, 2, 10))
  expect_error(bsc_longitudinal_cs(y_array, x_array), "t x p x n")
})
