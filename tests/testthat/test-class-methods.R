make_example_fit <- function(n_samples = 5L, intercept = TRUE) {
  X <- cbind(a = c(-2, -1, 0, 1, 2, 3), b = c(1, -1, 1, -1, 1, -1))
  fit_bbssl(1 + 2 * X[, 1] - X[, 2], X, 1, 8, 0.2,
            n_samples = n_samples, seed = 12, intercept = intercept)
}

test_that("constructor and validator enforce the S3 invariants", {
  fit <- make_example_fit()
  expect_s3_class(fit, "bbssl_fit")
  expect_identical(bbssl:::validate_bbssl_fit(fit), fit)
  expect_identical(dim(fit$beta), c(fit$p, fit$n_samples))
  expect_length(fit$intercept, fit$n_samples)
  expect_true(all(is.finite(fit$mu)))
  bad <- fit; bad$beta[1, 1] <- NA_real_
  expect_error(bbssl:::validate_bbssl_fit(bad), "coefficient matrix")
  bad <- fit; bad$mu <- bad$mu[, -1, drop = FALSE]
  expect_error(bbssl:::validate_bbssl_fit(bad), "prior center matrix")
  bad <- fit; bad$converged <- logical(0)
  expect_error(bbssl:::validate_bbssl_fit(bad), "draw diagnostics")
  bad <- fit; bad$x_scale[1] <- 0
  expect_error(bbssl:::validate_bbssl_fit(bad), "preprocessing")
  bad <- fit; bad$theta <- 2
  expect_error(bbssl:::validate_bbssl_fit(bad), "model metadata")
  expect_error(bbssl:::validate_bbssl_fit(list()), "bbssl_fit")
})

test_that("coef and summary agree with direct calculations", {
  fit <- make_example_fit()
  expect_equal(coef(fit)[-1, , drop = FALSE], fit$beta)
  expect_equal(unname(coef(fit)[1, ]), fit$intercept)
  s <- summary(fit)
  expect_named(s, c("term", "mean", "sd", "lower_95", "upper_95",
                    "inclusion_probability"))
  expect_equal(s$mean, unname(rowMeans(fit$beta)))
  expect_equal(s$sd, unname(apply(fit$beta, 1L, sd)))
  expect_equal(s$lower_95, unname(apply(fit$beta, 1L, quantile, probs = 0.025)))
  expect_equal(s$upper_95, unname(apply(fit$beta, 1L, quantile, probs = 0.975)))
  expect_equal(s$inclusion_probability,
               unname(rowMeans(abs(fit$beta) > fit$selection_threshold)))
  expect_true(all(s$lower_95 <= s$upper_95))
})

test_that("single predictor and single draw retain valid shapes", {
  X <- matrix(c(-2, -1, 0, 1, 2), ncol = 1)
  fit <- fit_bbssl(2 * X[, 1], X, 1, 8, 0.2, n_samples = 1,
                   intercept = FALSE, seed = 11)
  expect_equal(dim(fit$beta), c(1L, 1L))
  expect_equal(dim(coef(fit)), c(1L, 1L))
  expect_equal(fit$intercept, 0)
  expect_true(is.na(summary(fit)$sd))
  expect_equal(summary(fit)$lower_95, summary(fit)$upper_95)
  expect_equal(dim(predict(fit, X)), c(5L, 1L))
})

test_that("print returns the original object invisibly", {
  fit <- make_example_fit()
  out <- capture.output(result <- withVisible(print(fit)))
  expect_true(any(grepl("coordinate fits converged", out, fixed = TRUE)))
  expect_identical(result$value, fit)
  expect_false(result$visible)
})

test_that("predict uses original-scale coefficients and reorders names", {
  fit <- make_example_fit()
  Xnew <- cbind(a = c(1, -2), b = c(0, 3))
  expected <- sweep(Xnew %*% fit$beta, 2L, fit$intercept, "+")
  expect_equal(predict(fit, Xnew), expected)
  expect_equal(predict(fit, Xnew[, c("b", "a")]), expected)
  expect_equal(predict(fit, as.data.frame(Xnew)), expected)
  expect_equal(predict(fit, unname(Xnew)), expected)
  expect_error(predict(fit, Xnew[, 1, drop = FALSE]), "training number")
  expect_error(predict(fit, cbind(a = 1, missing = 2)), "Named columns")
  expect_error(predict(fit, cbind(a = 1, b = Inf)), "finite")
  expect_error(predict(fit, c(1, 2)), "matrix or data frame")
  expect_equal(dim(predict(fit, Xnew[FALSE, , drop = FALSE])), c(0L, 5L))
})

test_that("both plots display the correct numerical summaries", {
  fit <- make_example_fit()
  figure <- tempfile(fileext = ".pdf")
  grDevices::pdf(figure)
  on.exit({ grDevices::dev.off(); unlink(figure) }, add = TRUE)
  interval <- withVisible(plot(fit))
  expect_false(interval$visible)
  expect_equal(interval$value$mean, summary(fit)$mean)
  expect_equal(interval$value$lower, summary(fit)$lower_95)
  expect_equal(interval$value$upper, summary(fit)$upper_95)
  selection <- plot(fit, type = "selection")
  expect_equal(selection$frequency, summary(fit)$inclusion_probability)
  narrow <- plot(fit, level = 0.5)
  expect_true(all(narrow$lower >= interval$value$lower))
  expect_true(all(narrow$upper <= interval$value$upper))
  expect_error(plot(fit, level = 1), "level")
  expect_error(plot(fit, type = "unknown"), "arg")
})
