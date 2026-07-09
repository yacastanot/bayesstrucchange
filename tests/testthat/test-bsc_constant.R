test_that("bsc_constant recovers a known changepoint on simulated data", {
  set.seed(42)
  n <- 80; tau_true <- 40
  y <- c(stats::rnorm(tau_true, mean = 5, sd = 1),
         stats::rnorm(n - tau_true, mean = 15, sd = 1))

  fit <- bsc_constant(y, tau_init = tau_true, n_burn = 500, n_iter = 2000, thin = 2)

  expect_s3_class(fit, "bsc_fit")
  expect_s3_class(fit, "bsc_constant")

  cp <- changepoint(fit)
  expect_equal(cp$estimate, tau_true, tolerance = 3)
  expect_true(cp$ci[1] <= cp$estimate && cp$estimate <= cp$ci[2])

  expect_equal(length(fit$draws$tau), length(seq(501, 2500, by = 2)))
  expect_true(fit$acceptance_rate["tau"] > 0)
})

test_that("bsc_constant works with a custom design matrix", {
  set.seed(1)
  n <- 60; tau_true <- 30
  x_var <- stats::rnorm(n)
  y <- c(2 + 3 * x_var[1:tau_true] + stats::rnorm(tau_true, sd = 0.5),
         10 - 1 * x_var[(tau_true + 1):n] + stats::rnorm(n - tau_true, sd = 0.5))
  x_mat <- cbind(1, x_var)

  fit <- bsc_constant(y, x = x_mat, tau_init = tau_true,
                       n_burn = 300, n_iter = 1200, thin = 2)
  expect_equal(ncol(x_mat), 2)
  expect_true(all(c("beta1_1", "beta1_2", "beta2_1", "beta2_2") %in% names(fit$draws)))
})

test_that("bsc_constant validates input dimensions", {
  y <- stats::rnorm(20)
  x_bad <- matrix(1, nrow = 15, ncol = 1)
  expect_error(bsc_constant(y, x = x_bad), "as many rows")
})

test_that("print, summary and plot methods run without error", {
  set.seed(3)
  y <- c(stats::rnorm(30, 0, 1), stats::rnorm(30, 8, 1))
  fit <- bsc_constant(y, n_burn = 200, n_iter = 800, thin = 2)

  expect_output(print(fit), "bsc_constant")
  s <- summary(fit)
  expect_s3_class(s, "summary.bsc_fit")
  expect_true(all(c("ess", "geweke_z") %in% names(s$table)))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot(fit, which = "trace"))
  expect_silent(plot(fit, which = "histogram"))
})
