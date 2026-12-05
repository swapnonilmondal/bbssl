#' Coefficients from a BB-SSL fit
#'
#' @param object A `bbssl_fit` object.
#' @param ... Ignored.
#' @return A coefficient matrix with posterior draws in columns. An intercept
#'   row is included when the model was fitted with an intercept.
#' @export
#' @importFrom stats coef
coef.bbssl_fit <- function(object, ...) {
  ans <- object$beta
  if (object$intercept_enabled) {
    ans <- rbind(`(Intercept)` = object$intercept, ans)
  }
  ans
}

#' Summarize a BB-SSL fit
#'
#' @param object A `bbssl_fit` object.
#' @param ... Ignored.
#' @return A data frame with one row per predictor and approximate posterior
#'   means, standard deviations, equal-tail 95 percent intervals, and
#'   threshold-based coefficient inclusion frequencies.
#' @details The inclusion frequency is the proportion of approximate draws
#'   whose absolute coefficient exceeds `object$selection_threshold` on the
#'   original scale. It is not a sampled latent inclusion indicator. The
#'   summary excludes the intercept. Standard deviations are `NA` when only
#'   one draw is available.
#' @export
summary.bbssl_fit <- function(object, ...) {
  draws <- object$beta
  probs <- t(apply(draws, 1L, stats::quantile,
                   probs = c(0.025, 0.975), names = FALSE))
  data.frame(
    term = rownames(draws),
    mean = rowMeans(draws),
    sd = apply(draws, 1L, stats::sd),
    lower_95 = probs[, 1L],
    upper_95 = probs[, 2L],
    inclusion_probability = rowMeans(abs(draws) > object$selection_threshold),
    row.names = NULL,
    check.names = FALSE
  )
}

#' Print a BB-SSL fit
#'
#' @param x A `bbssl_fit` object.
#' @param ... Ignored.
#' @return The object, invisibly.
#' @details Prints the number of observations, predictors, draws and converged
#'   fits, followed by predictors with a threshold-based inclusion frequency
#'   of at least 0.5.
#' @export
print.bbssl_fit <- function(x, ...) {
  cat("Bayesian Bootstrap Spike-and-Slab LASSO fit\n")
  cat(sprintf("  observations: %d\n  predictors: %d\n  draws: %d\n",
              x$n, x$p, x$n_samples))
  cat(sprintf("  coordinate fits converged: %d/%d\n",
              sum(x$converged), x$n_samples))
  s <- summary(x)
  selected <- s$term[s$inclusion_probability >= 0.5]
  cat("  predictors with inclusion frequency >= 0.5: ",
      if (length(selected)) paste(selected, collapse = ", ") else "none", "\n", sep = "")
  invisible(x)
}

#' Predict from a BB-SSL fit
#'
#' @param object A `bbssl_fit` object.
#' @param newdata Numeric matrix or data frame of predictors, with the same
#'   columns as the training design matrix. If names are supplied, the
#'   columns are reordered to match the fitted predictor names.
#' @param ... Ignored.
#' @return A numeric matrix of fitted conditional-mean draws, with one row per
#'   observation in `newdata` and one column per approximate posterior draw.
#'   The returned values do not include new Gaussian residual noise.
#' @export
#' @importFrom stats predict
predict.bbssl_fit <- function(object, newdata, ...) {
  newdata <- as.matrix(newdata)
  if (!is.numeric(newdata) || ncol(newdata) != object$p || any(!is.finite(newdata))) {
    stop("`newdata` must be a finite numeric matrix with the training number of columns.",
         call. = FALSE)
  }
  if (!is.null(colnames(newdata)) && !is.null(rownames(object$beta))) {
    if (!all(rownames(object$beta) %in% colnames(newdata))) {
      stop("Named columns in `newdata` must include all fitted predictor names.", call. = FALSE)
    }
    newdata <- newdata[, rownames(object$beta), drop = FALSE]
  }
  pred <- newdata %*% object$beta
  if (object$intercept_enabled) pred <- sweep(pred, 2L, object$intercept, "+")
  colnames(pred) <- colnames(object$beta)
  pred
}
