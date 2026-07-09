test_that("bsc_heterogeneous recovers a known changepoint on simulated data", {
  set.seed(42)
  n <- 100; tau_true <- 50
  y <- c(stats::rnorm(tau_true, mean = 0, sd = 1),
         stats::rnorm(n - tau_true, mean = 5, sd = 4))

  fit <- bsc_heterogeneous(y, tau_init = tau_true, n_burn = 500, n_iter = 2000, thin = 2)

  expect_s3_class(fit, "bsc_fit")
  expect_s3_class(fit, "bsc_heterogeneous")

  cp <- changepoint(fit)
  expect_equal(cp$estimate, tau_true, tolerance = 5)

  expect_true(all(c("gamma1_1", "gamma2_1") %in% names(fit$draws)))
  expect_true(all(fit$acceptance_rate > 0))
})

test_that("bsc_heterogeneous accepts a distinct variance design z", {
  set.seed(7)
  n <- 80; tau_true <- 40
  t_std <- scale(seq_len(n))[, 1]
  y <- c(stats::rnorm(tau_true, mean = 1, sd = 1),
         stats::rnorm(n - tau_true, mean = 1, sd = 2))

  fit <- bsc_heterogeneous(y, z = cbind(1, t_std), tau_init = tau_true,
                            n_burn = 300, n_iter = 1200, thin = 2)
  expect_true(all(c("gamma1_1", "gamma1_2", "gamma2_1", "gamma2_2") %in% names(fit$draws)))
})

test_that("bsc_heterogeneous validates input dimensions", {
  y <- stats::rnorm(20)
  z_bad <- matrix(1, nrow = 10, ncol = 1)
  expect_error(bsc_heterogeneous(y, z = z_bad), "as many rows")
})
