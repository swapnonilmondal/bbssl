# Independent R objective, used to check the native optimizer.
ssl_loss <- function(beta, y, X, weights, sigma2, mu, lambda0, lambda1,
                     theta, intercept = 0) {
  residual <- y - intercept - drop(X %*% beta)
  a <- log1p(-theta) + log(lambda0 / 2) - lambda0 * abs(beta - mu)
  b <- log(theta) + log(lambda1 / 2) - lambda1 * abs(beta - mu)
  m <- pmax(a, b)
  sum(weights * residual^2) / (2 * sigma2) -
    sum(m + log(exp(a - m) + exp(b - m)))
}

test_that("native one-coordinate solutions minimize the independent R objective", {
  X <- matrix(c(-2, -1, 0, 1, 2), ncol = 1)
  weights <- c(0.5, 2, 1, 0.5, 1)
  for (rate in c(2, 40)) {
    for (signal in c(0, -2, 2)) {
      y <- signal * X[, 1]
      mu <- 0.15
      opt <- bbssl:::.bbssl_optimize(y, X, weights, 1, rate, 0.2,
                                       0.4, mu, 100, 1e-9)
      objective <- function(z) ssl_loss(z, y, X, weights, 1, mu, rate, 0.2, 0.4)
      grid <- seq(-4, 4, length.out = 2001)
      values <- vapply(grid, objective, numeric(1))
      # Refine every local grid minimum and explicitly include the prior cusp.
      local <- which(values[-c(1, length(values))] <= values[-c(1, 2)] &
                     values[-c(1, length(values))] <= values[-c(length(values)-1,
                                                                 length(values))]) + 1L
      reference <- min(c(objective(mu), values[1], tail(values, 1),
                         vapply(local, function(i) optimize(objective,
                           c(grid[i - 1], grid[i + 1]), tol = 1e-10)$objective,
                           numeric(1))))
      expect_equal(objective(opt$beta), reference, tolerance = 1e-7)
      expect_true(opt$converged)
    }
  }
})

test_that("weighted intercept satisfies its normal equation for every draw", {
  X <- cbind(a = c(-2, -1, 0, 1, 2, 5), b = c(2, 0, 1, -1, 2, 0))
  y <- c(0, 1, 4, 2, 6, 9)
  n <- length(y)
  B <- 5L
  fit <- fit_bbssl(y, X, 1, 8, 0.2, alpha = 0.5, n_samples = B, seed = 99)
  set.seed(99)
  for (b in seq_len(B)) {
    g <- rgamma(n, shape = 0.5, rate = 1)
    w <- n * g / sum(g)
    mu <- bbssl:::.bbssl_rlaplace(ncol(X), 8)
    residual <- y - fit$intercept[b] - drop(X %*% fit$beta[, b])
    expect_equal(sum(w * residual), 0, tolerance = 1e-8)
    expect_equal(unname(fit$mu[, b]), mu * unname(fit$x_scale))
  }
})

test_that("standardization is reversed correctly on the returned scale", {
  X <- cbind(a = c(1, 3, 5, 7, 8), b = c(90, -20, 30, 80, 15))
  y <- c(3, 4, 9, 8, 12)
  center <- colMeans(X)
  Xc <- sweep(X, 2L, center, "-")
  scale <- sqrt(nrow(X)) / sqrt(colSums(Xc^2))
  Xs <- sweep(Xc, 2L, scale, "*")
  actual <- fit_bbssl(y, X, 1, 8, 0.2, n_samples = 5, seed = 15)
  manual <- fit_bbssl(y - mean(y), Xs, 1, 8, 0.2, n_samples = 5,
                      standardize = FALSE, seed = 15)
  expect_equal(actual$beta, sweep(manual$beta, 1L, scale, "*"), tolerance = 1e-7)
  expect_equal(actual$intercept, unname(mean(y) + manual$intercept -
                 drop(crossprod(center, actual$beta))), tolerance = 1e-7)
  expect_equal(predict(actual, X), predict(manual, Xs) + mean(y), tolerance = 1e-7)
})

test_that("the iteration limit is reported without silently claiming convergence", {
  X <- matrix(c(-2, -1, 0, 1, 2), ncol = 1)
  fit <- fit_bbssl(100 * X[, 1], X, 1, 8, 0.2, n_samples = 2,
                   maxit = 1, tol = 1e-10, seed = 3, intercept = FALSE)
  expect_equal(fit$iterations, c(1L, 1L))
  expect_false(any(fit$converged))
})

test_that("native boundary rejects wrong dimensions and invalid weights", {
  X <- matrix(1:6, ncol = 2)
  opt <- bbssl:::.bbssl_optimize
  expect_error(opt(1:2, X, rep(1, 3), 1, 8, 0.2, 0.5, c(0, 0), 10, 1e-6),
               "dimensions")
  expect_error(opt(1:3, X, c(1, -1, 1), 1, 8, 0.2, 0.5, c(0, 0), 10, 1e-6),
               "nonnegative")
  expect_error(opt(1:3, X, rep(0, 3), 1, 8, 0.2, 0.5, c(0, 0), 10, 1e-6),
               "positive sum")
})
