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
  frequency <- rowMeans(abs(x$beta) > x$selection_threshold)
  selected <- rownames(x$beta)[frequency >= 0.5]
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
  if (!is.matrix(newdata) && !is.data.frame(newdata)) {
    stop("`newdata` must be a numeric matrix or data frame.", call. = FALSE)
  }
  newdata <- as.matrix(newdata)
  if (!is.numeric(newdata) || ncol(newdata) != object$p || any(!is.finite(newdata))) {
    stop("`newdata` must be a finite numeric matrix with the training number of columns.",
         call. = FALSE)
  }
  if (!is.null(colnames(newdata)) && !is.null(rownames(object$beta))) {
    if (anyNA(colnames(newdata)) || anyDuplicated(colnames(newdata)) ||
        !all(rownames(object$beta) %in% colnames(newdata))) {
      stop("Named columns in `newdata` must include all fitted predictor names.", call. = FALSE)
    }
    newdata <- newdata[, rownames(object$beta), drop = FALSE]
  }
  pred <- newdata %*% object$beta
  if (object$intercept_enabled) pred <- sweep(pred, 2L, object$intercept, "+")
  colnames(pred) <- colnames(object$beta)
  pred
}

#' Plot coefficient uncertainty or selection frequency
#'
#' @param x A fitted `bbssl_fit` object.
#' @param y Unused; included for compatibility with the plot generic.
#' @param type Either `"interval"` (coefficient means and equal-tail intervals)
#'   or `"selection"` (threshold-based selection frequencies).
#' @param level A number strictly between zero and one; the interval level.
#' @param main Optional plot title.
#' @param xlab Optional horizontal-axis label.
#' @param xlim Optional horizontal-axis limits.
#' @param col Color of the interval or frequency marks.
#' @param ... Additional graphical parameters passed to `graphics::plot()`.
#' @return Invisibly, a data frame of the values displayed in the plot.
#' @details Coefficient intervals summarize the approximate draws on the
#'   original scale. Selection frequencies use `x$selection_threshold`;
#'   the reference line at 0.5 is a descriptive selection rule. Neither
#'   display includes the intercept. A zero reference line aids interpretation
#'   of the coefficient intervals.
#' @seealso [fit_bbssl()], [summary.bbssl_fit()]
#' @export
#' @importFrom graphics plot
plot.bbssl_fit <- function(x, y = NULL, type = c("interval", "selection"),
                           level = 0.95, main = NULL, xlab = NULL,
                           xlim = NULL, col = "#500000", ...) {
  type <- match.arg(type)
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1) {
    stop("`level` must be strictly between zero and one.", call. = FALSE)
  }
  terms <- rownames(x$beta)
  positions <- rev(seq_len(x$p))
  if (type == "interval") {
    limits <- t(apply(x$beta, 1L, stats::quantile,
                       probs = c((1 - level) / 2, (1 + level) / 2), names = FALSE))
    values <- data.frame(term = terms, mean = rowMeans(x$beta),
                         lower = limits[, 1L], upper = limits[, 2L],
                         row.names = NULL)
    if (is.null(main)) main <- paste0(format(100 * level), "% coefficient intervals")
    if (is.null(xlab)) xlab <- "Coefficient (original scale)"
    if (is.null(xlim)) xlim <- range(0, values$mean, values$lower, values$upper)
    center <- values$mean
  } else {
    values <- data.frame(term = terms,
                         frequency = rowMeans(abs(x$beta) > x$selection_threshold),
                         row.names = NULL)
    if (is.null(main)) main <- "Threshold-based selection frequencies"
    if (is.null(xlab)) xlab <- "Fraction of draws above threshold"
    if (is.null(xlim)) xlim <- c(0, 1)
    center <- values$frequency
  }
  graphics::plot(center, positions, type = "n", xlim = xlim,
                 ylim = c(0.5, x$p + 0.5), yaxt = "n", ylab = "Predictor",
                 main = main, xlab = xlab, ...)
  graphics::axis(2, at = positions, labels = terms, las = 1)
  if (type == "interval") {
    graphics::abline(v = 0, lty = 2, col = "grey65")
    graphics::segments(values$lower, positions, values$upper, positions,
                       col = col, lwd = 2)
  } else {
    graphics::abline(v = 0.5, lty = 2, col = "grey65")
    graphics::segments(0, positions, center, positions, col = col, lwd = 2)
  }
  graphics::points(center, positions, col = col, pch = 19)
  invisible(values)
}
