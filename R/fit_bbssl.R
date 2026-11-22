#' Fit Bayesian Bootstrap Spike-and-Slab LASSO
#'
#' Produces independent BB-SSL pseudo-posterior draws for Gaussian linear
#' regression. Each draw uses observation weights sampled from
#' \eqn{n\,\mathrm{Dirichlet}(\alpha,\ldots,\alpha)}, spike-Laplace
#' jitter centers, and a coordinate-wise mode of the weighted likelihood
#' times a fixed-\eqn{\theta} SSL prior. The noise variance is treated as
#' known, as in the main regression model in Nie and Ročková (2023).
#'
#' The paper's Algorithm 2 integrates over a random inclusion probability
#' with a Beta prior. This initial implementation conditions on a fixed
#' `theta`; it is therefore a useful fixed-\eqn{\theta} BB-SSL variant,
#' not a complete reproduction of the random-\eqn{\theta} algorithm.
#'
#' @param y Numeric response vector of length `n`.
#' @param X Numeric `n` by `p` design matrix. If `intercept = TRUE`, columns
#'   and response are centered internally. By default, columns are also
#'   rescaled to have Euclidean norm `sqrt(n)`, matching the paper's
#'   regression convention.
#' @param sigma2 Known positive error variance.
#' @param lambda0 Spike Laplace rate; must be larger than `lambda1`.
#' @param lambda1 Slab Laplace rate.
#' @param theta Fixed prior slab probability, strictly between zero and one.
#' @param alpha Positive symmetric Dirichlet concentration for the observation
#'   weights. The default `1` gives uniform Dirichlet weights.
#' @param n_samples Number of independent pseudo-posterior draws.
#' @param intercept Whether to center `y` and predictors and estimate an
#'   intercept.
#' @param standardize Whether to rescale each centered predictor to norm
#'   `sqrt(n)`.
#' @param maxit Maximum coordinate-descent sweeps per draw.
#' @param tol Convergence tolerance for the maximum coefficient change.
#' @param seed Optional random seed. If supplied, the caller's random-number
#'   state is restored when fitting finishes.
#' @param selection_threshold Absolute coefficient threshold used by
#'   [summary.bbssl_fit()] to calculate inclusion frequencies.
#'
#' @return An object of class `bbssl_fit`, containing the coefficient draws,
#'   intercept draws, convergence information, and preprocessing values.
#' @references Nie, L. and Ro\u030ckov\u00e1, V. (2023). Bayesian Bootstrap
#'   Spike-and-Slab LASSO. *Journal of the American Statistical Association*,
#'   118(543), 2013--2028. doi:10.1080/01621459.2022.2025815.
#' @export
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(80), ncol = 4)
#' y <- drop(X %*% c(1, 0, 0, -1)) + rnorm(20)
#' fit <- fit_bbssl(y, X, sigma2 = 1, lambda0 = 10, lambda1 = 0.1,
#'                  n_samples = 10, seed = 2)
#' coef(fit)
fit_bbssl <- function(y, X, sigma2, lambda0, lambda1, theta = 0.5,
                      alpha = 1, n_samples = 200, intercept = TRUE,
                      standardize = TRUE, maxit = 500, tol = 1e-6,
                      seed = NULL, selection_threshold = 1e-8) {
  if (!is.numeric(y) || !is.null(dim(y)) || length(y) < 2L || any(!is.finite(y))) {
    stop("`y` must be a finite numeric vector of length at least 2.", call. = FALSE)
  }
  X <- as.matrix(X)
  if (!is.numeric(X) || length(dim(X)) != 2L || nrow(X) != length(y) ||
      ncol(X) < 1L || any(!is.finite(X))) {
    stop("`X` must be a finite numeric matrix with nrow(X) = length(y) and at least one column.",
         call. = FALSE)
  }
  if (anyDuplicated(colnames(X))) stop("Column names in `X` must be unique.", call. = FALSE)
  if (is.null(colnames(X))) colnames(X) <- paste0("x", seq_len(ncol(X)))
  scalar_positive <- function(z) is.numeric(z) && length(z) == 1L && is.finite(z) && z > 0
  if (!scalar_positive(sigma2)) stop("`sigma2` must be a positive finite scalar.", call. = FALSE)
  if (!scalar_positive(lambda1) || !scalar_positive(lambda0) || lambda0 <= lambda1) {
    stop("Require finite rates `lambda0 > lambda1 > 0`.", call. = FALSE)
  }
  if (!is.numeric(theta) || length(theta) != 1L || !is.finite(theta) || theta <= 0 || theta >= 1) {
    stop("`theta` must lie strictly between 0 and 1.", call. = FALSE)
  }
  if (!scalar_positive(alpha)) stop("`alpha` must be positive.", call. = FALSE)
  if (!scalar_positive(n_samples) || n_samples != as.integer(n_samples)) {
    stop("`n_samples` must be a positive integer.", call. = FALSE)
  }
  if (!scalar_positive(maxit) || maxit != as.integer(maxit)) {
    stop("`maxit` must be a positive integer.", call. = FALSE)
  }
  if (!scalar_positive(tol)) stop("`tol` must be positive.", call. = FALSE)
  if (!is.logical(intercept) || length(intercept) != 1L || is.na(intercept) ||
      !is.logical(standardize) || length(standardize) != 1L || is.na(standardize)) {
    stop("`intercept` and `standardize` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(selection_threshold) || length(selection_threshold) != 1L ||
      !is.finite(selection_threshold) || selection_threshold < 0) {
    stop("`selection_threshold` must be a finite nonnegative scalar.", call. = FALSE)
  }
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed))) {
    stop("`seed` must be NULL or a finite numeric scalar.", call. = FALSE)
  }

  n <- length(y)
  x_center <- if (intercept) colMeans(X) else rep(0, ncol(X))
  y_center <- if (intercept) mean(y) else 0
  Xc <- sweep(X, 2L, x_center, "-")
  yc <- y - y_center
  x_scale <- rep(1, ncol(X))
  if (standardize) {
    norms <- sqrt(colSums(Xc^2))
    if (any(norms <= .Machine$double.eps)) {
      stop("Cannot standardize a constant or zero-variance column in `X`.", call. = FALSE)
    }
    x_scale <- sqrt(n) / norms
    Xc <- sweep(Xc, 2L, x_scale, "*")
  }

  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  if (!is.null(seed)) {
    on.exit({
      if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
      else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    }, add = TRUE)
    set.seed(seed)
  }

  p <- ncol(Xc)
  beta_draws <- matrix(0, p, n_samples,
                       dimnames = list(colnames(X), paste0("draw", seq_len(n_samples))))
  mu_draws <- matrix(0, p, n_samples, dimnames = dimnames(beta_draws))
  intercept_draws <- numeric(n_samples)
  iterations <- integer(n_samples)
  converged <- logical(n_samples)

  for (b in seq_len(n_samples)) {
    g <- stats::rgamma(n, shape = alpha, rate = 1)
    w <- n * g / sum(g)
    mu <- .bbssl_rlaplace(p, rate = lambda0)
    opt <- .bbssl_optimize(yc, Xc, w, sigma2, lambda0, lambda1,
                           theta, mu, maxit, tol)
    beta_orig <- opt$beta * x_scale
    beta_draws[, b] <- beta_orig
    mu_draws[, b] <- mu * x_scale
    intercept_draws[b] <- y_center - sum(x_center * beta_orig)
    iterations[b] <- opt$iterations
    converged[b] <- opt$converged
  }

  structure(list(
    beta = beta_draws,
    intercept = intercept_draws,
    mu = mu_draws,
    iterations = iterations,
    converged = converged,
    sigma2 = sigma2,
    lambda0 = lambda0,
    lambda1 = lambda1,
    theta = theta,
    alpha = alpha,
    n_samples = as.integer(n_samples),
    n = n,
    p = p,
    intercept_enabled = intercept,
    x_center = x_center,
    x_scale = x_scale,
    y_center = y_center,
    selection_threshold = selection_threshold,
    call = match.call()
  ), class = "bbssl_fit")
}
