# Public interface: reject incompatible objects before entering C++.
test_that("response and design must be finite and compatible", {
  X <- cbind(a = 1:6, b = c(2, 1, 0, 2, 3, 1))
  y <- 1:6
  fit <- function(y, X, ...) fit_bbssl(y, X, sigma2 = 1, lambda0 = 8,
                                      lambda1 = 0.2, n_samples = 2, ...)
  expect_error(fit(c(1, NA, 3:6), X), "finite numeric vector")
  expect_error(fit(as.character(y), X), "finite numeric vector")
  expect_error(fit(matrix(y), X), "finite numeric vector")
  expect_error(fit(1, matrix(1)), "length at least 2")
  expect_error(fit(y, X[-1, ]), "nrow")
  expect_error(fit(y, y), "matrix or data frame")
  Xbad <- X; Xbad[1, 1] <- Inf
  expect_error(fit(y, Xbad), "finite numeric matrix")
  expect_error(fit(y, matrix(character(12), nrow = 6)), "finite numeric matrix")
  expect_error(fit(y, matrix(numeric(), nrow = 6, ncol = 0)), "at least one column")
  Xbad <- X; colnames(Xbad) <- c("a", "a")
  expect_error(fit(y, Xbad), "nonempty and unique")
  colnames(Xbad) <- c("a", "")
  expect_error(fit(y, Xbad), "nonempty and unique")
  expect_error(fit(y, cbind(X, constant = 1)), "constant or zero-variance")
  expect_s3_class(fit(y, as.data.frame(X), seed = 1), "bbssl_fit")
  expect_s3_class(fit(y, cbind(X, constant = 1), standardize = FALSE,
                      seed = 1), "bbssl_fit")
})

test_that("invalid scalar and logical controls produce specific errors", {
  args <- list(y = 1:6, X = matrix(1:12, ncol = 2), sigma2 = 1,
               lambda0 = 8, lambda1 = 0.2, n_samples = 2, seed = 1)
  bad <- list(sigma2 = Inf, lambda0 = 0.1, lambda1 = -1, theta = 1,
              alpha = 0, n_samples = 2.5, maxit = 0, tol = NA_real_,
              intercept = NA, standardize = 1, seed = 1.5,
              selection_threshold = -1, cores = 0)
  for (name in names(bad)) {
    changed <- args
    changed[name] <- bad[name]
    expect_error(do.call(fit_bbssl, changed), name)
  }
  for (name in c("n_samples", "maxit", "cores")) {
    changed <- args
    changed[[name]] <- .Machine$integer.max + 1
    expect_error(do.call(fit_bbssl, changed), name)
  }
})

test_that("unnamed columns receive deterministic predictor names", {
  X <- matrix(c(1, 3, 2, 5, 0, 1, -1, 2), ncol = 2)
  fit <- fit_bbssl(1:4, X, 1, 8, 0.2, n_samples = 3, seed = 2)
  expect_identical(rownames(fit$beta), c("x1", "x2"))
  expect_identical(colnames(fit$beta), paste0("draw", 1:3))
  expect_identical(dimnames(fit$beta), dimnames(fit$mu))
})
