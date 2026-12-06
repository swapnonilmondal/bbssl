test_that("seeded calls restore the caller's random-number state", {
  X <- cbind(a = c(0, 1, 2, 3, 4), b = c(2, 0, -2, 0, 2))
  y <- c(0, 1, 4, 3, 5)
  set.seed(123)
  before <- .Random.seed
  fit1 <- fit_bbssl(y, X, 1, 8, 0.2, n_samples = 4, seed = 6)
  expect_identical(.Random.seed, before)
  fit2 <- fit_bbssl(y, X, 1, 8, 0.2, n_samples = 4, seed = 6)
  expect_identical(fit1$beta, fit2$beta)
  expect_identical(fit1$mu, fit2$mu)
  expect_identical(fit1$intercept, fit2$intercept)
  fit3 <- fit_bbssl(y, X, 1, 8, 0.2, n_samples = 4, seed = 7)
  expect_false(identical(fit1$mu, fit3$mu))
  invisible(fit_bbssl(y, X, 1, 8, 0.2, n_samples = 2))
  expect_false(identical(.Random.seed, before))
})

test_that("parallel draws reproduce serial draws on fork-capable systems", {
  skip_on_os("windows")
  skip_on_cran()
  X <- cbind(a = c(0, 1, 2, 3, 4), b = c(2, 0, -2, 0, 2))
  y <- c(0, 1, 4, 3, 5)
  serial <- fit_bbssl(y, X, 1, 8, 0.2, n_samples = 5, seed = 19, cores = 1)
  parallel <- fit_bbssl(y, X, 1, 8, 0.2, n_samples = 5, seed = 19, cores = 2)
  expect_identical(serial$beta, parallel$beta)
  expect_identical(serial$mu, parallel$mu)
  expect_identical(serial$intercept, parallel$intercept)
  expect_identical(serial$converged, parallel$converged)
  expect_equal(parallel$cores, 2L)
})

test_that("Windows reports the serial-only restriction explicitly", {
  skip_if_not(.Platform$OS.type == "windows")
  expect_error(fit_bbssl(1:4, matrix(1:8, ncol = 2), 1, 8, 0.2,
                         n_samples = 2, cores = 2), "Windows")
})
