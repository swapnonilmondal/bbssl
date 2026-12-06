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
#' @param X Numeric `n` by `p` design matrix or numeric data frame. If `intercept = TRUE`, columns
#'   and response are centered internally. By default, columns are also
#'   rescaled to have Euclidean norm `sqrt(n)`, matching the paper's
#'   regression convention.
#' @param sigma2 Known positive error variance.
#' @param lambda0 Spike Laplace rate; must be larger than `lambda1`.
#' @param lambda1 Slab Laplace rate.
#' @param theta Fixed prior slab probability, strictly between zero and one.
#' @param alpha Positive symmetric Dirichlet concentration for the observation
#'   weights. The default `1` gives a uniform distribution over the simplex.
#' @param n_samples Number of independent pseudo-posterior draws.
#' @param intercept Whether to center `y` and predictors and estimate an
#'   weighted intercept for each bootstrap draw.
#' @param standardize Whether to rescale each centered predictor to norm
#'   `sqrt(n)`.
#' @param maxit Maximum coordinate-descent sweeps per draw.
#' @param tol Convergence tolerance for the maximum coefficient change.
#' @param seed Optional integer random seed. If supplied, the caller's random-number
#'   state is restored when fitting finishes.
#' @param selection_threshold Absolute coefficient threshold used by
#'   [summary.bbssl_fit()] to calculate inclusion frequencies.
#' @param cores Number of CPU processes for independent bootstrap draws.
#'   Defaults to one. On macOS and Linux, use more than one from an R
#'   terminal to enable parallel fitting. Windows supports one process.
#'   Random inputs are generated in the main process, so changing the
#'   number of processes does not change the draws for a fixed seed.
#'
#' @details The optimizer uses derivative brackets and safeguarded Newton steps
#'   to minimize the weighted SSL objective one coordinate at a time. Since the
#'   joint objective is nonconvex, convergence is not a guarantee of a global
#'   joint optimum. An intercept, when enabled, is profiled out using the
#'   replicate's weighted means. Results are on the
#'   original predictor scale. These are optimization-based approximate draws,
#'   rather than posterior samples from MCMC.
#' @return An S3 list of class `bbssl_fit`. The `beta` and `mu` fields are
#'   `p` by `n_samples` matrices of coefficient draws and prior centers, with
#'   predictors in rows and draws in columns. `intercept` contains one value per
#'   draw (zero when disabled). `iterations` and `converged` record the sweep
#'   count and convergence flag for each draw. The list also stores the model
#'   settings, dimensions, preprocessing values, CPU count and original call.
#' @seealso [summary.bbssl_fit()], [coef.bbssl_fit()], [predict.bbssl_fit()],
#'   [plot.bbssl_fit()]
#' @references Nie, L. and Ro\u030ckov\u00e1, V. (2023). Bayesian Bootstrap
#'   Spike-and-Slab LASSO. *Journal of the American Statistical Association*,
#'   118(543), 2013--2028. doi:10.1080/01621459.2022.2025815.
#' @export
#' @useDynLib bbssl, .registration = TRUE
#' @importFrom Rcpp evalCpp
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
                      seed = NULL, selection_threshold = 1e-8, cores = 1L) {
  fit_call <- match.call()
  # Validate the model inputs before allocating matrices or generating draws.
  if (!is.numeric(y) || !is.null(dim(y)) || length(y) < 2L || any(!is.finite(y))) {
    stop("`y` must be a finite numeric vector of length at least 2.", call. = FALSE)
  }
  if (!is.matrix(X) && !is.data.frame(X)) {
    stop("`X` must be a numeric matrix or data frame.", call. = FALSE)
  }
  X <- as.matrix(X)
  if (!is.numeric(X) || length(dim(X)) != 2L || nrow(X) != length(y) ||
      ncol(X) < 1L || any(!is.finite(X))) {
    stop("`X` must be a finite numeric matrix with nrow(X) = length(y) and at least one column.",
         call. = FALSE)
  }
  if (is.null(colnames(X))) colnames(X) <- paste0("x", seq_len(ncol(X)))
  if (anyNA(colnames(X)) || any(!nzchar(colnames(X))) || anyDuplicated(colnames(X))) {
    stop("Column names in `X` must be nonempty and unique.", call. = FALSE)
  }
  scalar_positive <- function(z) is.numeric(z) && length(z) == 1L && is.finite(z) && z > 0
  if (!scalar_positive(sigma2)) stop("`sigma2` must be a positive finite scalar.", call. = FALSE)
  if (!scalar_positive(lambda1) || !scalar_positive(lambda0) || lambda0 <= lambda1) {
    stop("Require finite rates `lambda0 > lambda1 > 0`.", call. = FALSE)
  }
  if (!is.numeric(theta) || length(theta) != 1L || !is.finite(theta) || theta <= 0 || theta >= 1) {
    stop("`theta` must lie strictly between 0 and 1.", call. = FALSE)
  }
  if (!scalar_positive(alpha)) stop("`alpha` must be positive.", call. = FALSE)
  positive_integer <- function(z) {
    scalar_positive(z) && z <= .Machine$integer.max && z == floor(z)
  }
  if (!positive_integer(n_samples)) {
    stop("`n_samples` must be a positive integer.", call. = FALSE)
  }
  if (!positive_integer(maxit)) {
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
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L ||
      !is.finite(seed) || abs(seed) > .Machine$integer.max || seed != floor(seed))) {
    stop("`seed` must be NULL or an integer in the R seed range.", call. = FALSE)
  }
  if (!positive_integer(cores)) {
    stop("`cores` must be a positive integer.", call. = FALSE)
  }
  cores <- min(as.integer(cores), as.integer(n_samples))
  if (cores > 1L && .Platform$OS.type == "windows") {
    stop("Parallel fitting on Windows requires `cores = 1` in this version.",
         call. = FALSE)
  }

  # Use unweighted centering and, optionally, unit average squared column norms.
  n <- length(y)
  x_center <- if (intercept) colMeans(X) else rep(0, ncol(X))
  y_center <- if (intercept) mean(y) else 0
  Xc <- sweep(X, 2L, x_center, "-")
  yc <- y - y_center
  x_scale <- rep(1, ncol(X))
  if (any(!is.finite(Xc)) || any(!is.finite(yc))) {
    stop("Non-finite centered data; check the scale of your inputs.", call. = FALSE)
  }
  if (standardize) {
    norms <- sqrt(colSums(Xc^2))
    if (any(!is.finite(norms))) {
      stop("Non-finite predictor norms; rescale the input columns.", call. = FALSE)
    }
    if (any(norms <= .Machine$double.eps)) {
      stop("Cannot standardize a constant or zero-variance column in `X`.", call. = FALSE)
    }
    x_scale <- sqrt(n) / norms
    Xc <- sweep(Xc, 2L, x_scale, "*")
  }

  # A user-supplied seed makes the perturbations reproducible without changing
  # the caller's random-number stream.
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

  # Store the predictors in rows and independent bootstrap draws in columns.
  p <- ncol(Xc)
  beta_draws <- matrix(0, p, n_samples,
                       dimnames = list(colnames(X), paste0("draw", seq_len(n_samples))))
  mu_draws <- matrix(0, p, n_samples, dimnames = dimnames(beta_draws))
  intercept_draws <- numeric(n_samples)
  iterations <- integer(n_samples)
  converged <- logical(n_samples)

  draw_inputs <- function() {
    # Independent gamma draws, normalized to sum to n, give Dirichlet weights.
    g <- stats::rgamma(n, shape = alpha, rate = 1)
    total <- sum(g)
    if (!is.finite(total) || total <= 0) {
      stop("Could not normalize bootstrap weights; check `alpha`.", call. = FALSE)
    }
    list(weights = n * (g / total), mu = .bbssl_rlaplace(p, rate = lambda0))
  }
  optimize_draw <- function(input) {
    # Each replicate is independent conditional on the data and settings.
    opt <- .bbssl_optimize(yc, Xc, input$weights, sigma2, lambda0, lambda1,
                           theta, input$mu, maxit, tol, intercept = intercept)
    opt$mu <- input$mu
    opt
  }

  # Generate random inputs in the original order before forking any workers.
  # Limit the usual batch size to roughly 64 MiB of weights and prior centers.
  # At least one draw per process is needed to keep all processes occupied.
  batch_size <- if (cores == 1L) 1L else {
    max(cores, min(n_samples, floor(64 * 1024^2 / (8 * (as.double(n) + p)))))
  }
  for (start in seq.int(1, n_samples, by = batch_size)) {
    ids <- seq.int(start, min(n_samples, as.double(start) + batch_size - 1))
    if (cores == 1L) {
      results <- list(optimize_draw(draw_inputs()))
    } else {
      inputs <- lapply(ids, function(i) draw_inputs())
      results <- parallel::mclapply(inputs, optimize_draw,
                                    mc.cores = cores, mc.set.seed = FALSE,
                                    mc.preschedule = TRUE)
    }
    for (k in seq_along(ids)) {
      b <- ids[k]
      opt <- results[[k]]
      if (is.null(opt) || inherits(opt, "try-error")) {
        stop("Bootstrap draw ", b, " failed: ", as.character(opt), call. = FALSE)
      }
      # Undo the predictor scaling and reconstruct the original-scale intercept.
      beta_orig <- opt$beta * x_scale
      beta_draws[, b] <- beta_orig
      mu_draws[, b] <- opt$mu * x_scale
      intercept_draws[b] <- y_center + opt$intercept - sum(x_center * beta_orig)
      iterations[b] <- opt$iterations
      converged[b] <- opt$converged
    }
  }

  new_bbssl_fit(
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
    n = n,
    intercept_enabled = intercept,
    x_center = x_center,
    x_scale = x_scale,
    y_center = y_center,
    selection_threshold = selection_threshold,
    cores = cores,
    call = fit_call
  )
}
