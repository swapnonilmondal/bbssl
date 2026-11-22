test_that("fit_bbssl returns draws and supports the main methods", {
  X <- cbind(x1 = seq(-1, 1, length.out = 12),
             x2 = rep(c(-1, 1), 6))
  y <- 1 + 2 * X[, 1] - 0.5 * X[, 2]

  fit <- fit_bbssl(
    y, X, sigma2 = 1, lambda0 = 8, lambda1 = 0.2,
    theta = 0.4, n_samples = 3, maxit = 20, seed = 10
  )

  expect_s3_class(fit, "bbssl_fit")
  expect_equal(dim(coef(fit)), c(3L, 3L))
  expect_equal(dim(predict(fit, X[1:2, , drop = FALSE])), c(2L, 3L))
  expect_equal(nrow(summary(fit)), 2L)
  expect_true(all(is.finite(coef(fit))))
})

test_that("a supplied seed reproduces the same draws", {
  X <- cbind(x1 = c(-1, 0, 1, 2), x2 = c(2, -1, 0, 1))
  y <- c(0.5, -0.2, 1.1, 1.8)

  fit1 <- fit_bbssl(y, X, sigma2 = 1, lambda0 = 6, lambda1 = 0.2,
                    theta = 0.5, n_samples = 2, maxit = 10, seed = 27)
  fit2 <- fit_bbssl(y, X, sigma2 = 1, lambda0 = 6, lambda1 = 0.2,
                    theta = 0.5, n_samples = 2, maxit = 10, seed = 27)

  expect_identical(fit1$beta, fit2$beta)
})

test_that("invalid model inputs fail with a useful message", {
  X <- matrix(1:8, ncol = 2)
  y <- 1:4

  expect_error(
    fit_bbssl(y, X, sigma2 = 0, lambda0 = 5, lambda1 = 0.1),
    "sigma2.*positive"
  )
  expect_error(
    fit_bbssl(y, X, sigma2 = 1, lambda0 = 0.1, lambda1 = 0.2),
    "lambda0 > lambda1"
  )
})
