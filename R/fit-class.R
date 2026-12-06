# Internal S3 constructor. Dimensions come from the coefficient matrix to
# avoid storing contradictory values. Validate once when a fit is created.
new_bbssl_fit <- function(beta, intercept, mu, iterations, converged,
                          sigma2, lambda0, lambda1, theta, alpha, n,
                          intercept_enabled, x_center, x_scale, y_center,
                          selection_threshold, cores, call) {
  fit <- structure(list(
    beta = beta,
    intercept = intercept,
    mu = mu,
    iterations = iterations,
    converged = converged,
    sigma2 = sigma2,
    lambda0 = lambda0,
    lambda1 = lambda1,
    theta = theta,
    alpha = alpha,
    n_samples = ncol(beta),
    n = n,
    p = nrow(beta),
    intercept_enabled = intercept_enabled,
    x_center = x_center,
    x_scale = x_scale,
    y_center = y_center,
    selection_threshold = selection_threshold,
    cores = cores,
    call = call
  ), class = "bbssl_fit")
  validate_bbssl_fit(fit)
}

# Check the invariants that S3 methods rely on. This is kept separate from
# the constructor so developers can validate a stored or modified object.
validate_bbssl_fit <- function(x) {
  finite_vector <- function(value, size) {
    is.numeric(value) && is.null(dim(value)) && length(value) == size &&
      all(is.finite(value))
  }
  positive_scalar <- function(value) finite_vector(value, 1L) && value > 0
  positive_integer <- function(value) {
    positive_scalar(value) && value <= .Machine$integer.max && value == floor(value)
  }
  flag <- function(value) is.logical(value) && length(value) == 1L && !is.na(value)
  valid_names <- function(value, size) {
    length(value) == size && !anyNA(value) && all(nzchar(value)) && !anyDuplicated(value)
  }
  if (!inherits(x, "bbssl_fit") || !is.list(x)) {
    stop("Expected a `bbssl_fit` object.", call. = FALSE)
  }
  if (!is.matrix(x$beta) || !is.numeric(x$beta) ||
      any(dim(x$beta) < 1L) || any(!is.finite(x$beta)) ||
      !identical(dim(x$beta), c(x$p, x$n_samples)) ||
      !valid_names(rownames(x$beta), x$p) ||
      !valid_names(colnames(x$beta), x$n_samples)) {
    stop("Invalid coefficient matrix in `bbssl_fit`.", call. = FALSE)
  }
  if (!is.matrix(x$mu) || !is.numeric(x$mu) ||
      !identical(dimnames(x$mu), dimnames(x$beta)) ||
      !identical(dim(x$mu), dim(x$beta)) || any(!is.finite(x$mu))) {
    stop("Invalid prior center matrix in `bbssl_fit`.", call. = FALSE)
  }
  if (!finite_vector(x$intercept, x$n_samples) ||
      !finite_vector(x$iterations, x$n_samples) ||
      any(x$iterations < 1L | x$iterations != floor(x$iterations)) ||
      !is.logical(x$converged) || length(x$converged) != x$n_samples ||
      anyNA(x$converged)) {
    stop("Invalid draw diagnostics in `bbssl_fit`.", call. = FALSE)
  }
  if (!positive_integer(x$n) || x$n < 2L || !flag(x$intercept_enabled) ||
      !finite_vector(x$x_center, x$p) || !finite_vector(x$x_scale, x$p) ||
      any(x$x_scale <= 0) || !finite_vector(x$y_center, 1L) ||
      (!x$intercept_enabled && any(x$intercept != 0))) {
    stop("Invalid preprocessing metadata in `bbssl_fit`.", call. = FALSE)
  }
  if (!positive_scalar(x$sigma2) || !positive_scalar(x$lambda1) ||
      !positive_scalar(x$lambda0) || x$lambda0 <= x$lambda1 ||
      !positive_scalar(x$theta) || x$theta >= 1 || !positive_scalar(x$alpha) ||
      !finite_vector(x$selection_threshold, 1L) || x$selection_threshold < 0 ||
      !positive_integer(x$cores) || x$cores > x$n_samples || !is.call(x$call)) {
    stop("Invalid model metadata in `bbssl_fit`.", call. = FALSE)
  }
  x
}
