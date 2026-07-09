test_that("cov_compound_symmetry has the right shape and values", {
  m <- cov_compound_symmetry(sigma = 2, rho = 0.5, n_time = 3)
  expect_equal(dim(m), c(3, 3))
  expect_true(isSymmetric(m))
  expect_equal(diag(m), rep(4, 3))
  expect_equal(m[1, 2], 2)
  expect_true(is_positive_definite(m))
})

test_that("cov_ar1 has the right shape and decaying off-diagonal values", {
  m <- cov_ar1(sigma = 1, rho = 0.6, n_time = 4)
  expect_equal(dim(m), c(4, 4))
  expect_true(isSymmetric(m))
  expect_equal(diag(m), rep(1, 4))
  expect_equal(m[1, 2], 0.6)
  expect_equal(m[1, 3], 0.6^2)
  expect_equal(m[1, 4], 0.6^3)
  expect_true(is_positive_definite(m))
})

test_that("cov_arma11 matches the thesis numerical example (eq. 1.17)", {
  m <- cov_arma11(sigma = 1, rho = 0.65, gamma = 0.95, n_time = 5)
  expect_equal(m[1, 2], 0.65, tolerance = 1e-8)
  expect_equal(m[1, 3], 0.65 * 0.95, tolerance = 1e-8)
  expect_equal(m[1, 4], 0.65 * 0.95^2, tolerance = 1e-8)
  expect_equal(m[1, 5], 0.65 * 0.95^3, tolerance = 1e-8)
  expect_true(is_positive_definite(m))
})

test_that("cov_arma11 reduces to compound symmetry when gamma = 1", {
  arma <- cov_arma11(sigma = 1.5, rho = 0.4, gamma = 1, n_time = 4)
  cs <- cov_compound_symmetry(sigma = 1.5, rho = 0.4, n_time = 4)
  expect_equal(arma, cs)
})

test_that("cov_arma11 reduces to AR(1) when gamma = rho", {
  arma <- cov_arma11(sigma = 1.5, rho = 0.4, gamma = 0.4, n_time = 4)
  ar1 <- cov_ar1(sigma = 1.5, rho = 0.4, n_time = 4)
  expect_equal(arma, ar1)
})

test_that("is_positive_definite correctly flags an invalid matrix", {
  bad <- matrix(c(1, 2, 2, 1), 2, 2)
  expect_false(is_positive_definite(bad))
  good <- diag(2)
  expect_true(is_positive_definite(good))
})
