test_that("changepoint_sic_scan recovers an obvious mean shift", {
  set.seed(1)
  y <- c(stats::rnorm(40, 0, 1), stats::rnorm(40, 10, 1))
  tau_hat <- changepoint_sic_scan(y)
  expect_equal(tau_hat, 40, tolerance = 3)
})

test_that("changepoint_sic_scan respects min_segment", {
  set.seed(1)
  y <- c(stats::rnorm(40, 0, 1), stats::rnorm(40, 10, 1))
  tau_hat <- changepoint_sic_scan(y, min_segment = 10)
  expect_true(tau_hat >= 10 && tau_hat <= length(y) - 10)
})
