.bbssl_rlaplace <- function(n, rate) {
  # Laplace density rate/2 * exp(-rate * |x|).
  stats::rexp(n, rate = rate) * sample(c(-1, 1), n, replace = TRUE)
}

.bbssl_log_prior <- function(beta, mu, lambda0, lambda1, theta) {
  a <- log(theta) + log(lambda1 / 2) - lambda1 * abs(beta - mu)
  b <- log1p(-theta) + log(lambda0 / 2) - lambda0 * abs(beta - mu)
  m <- pmax(a, b)
  m + log(exp(a - m) + exp(b - m))
}

.bbssl_coordinate_min <- function(A, cval, mu, lambda0, lambda1, theta) {
  if (!is.finite(A) || A <= .Machine$double.eps) return(mu)
  center <- cval / A
  radius <- max(8 / sqrt(A), 4 * lambda0 / A, abs(mu) * 0.25, 1e-6)
  lower <- min(center, mu) - radius
  upper <- max(center, mu) + radius
  objective <- function(z) 0.5 * A * z^2 - cval * z -
    .bbssl_log_prior(z, mu, lambda0, lambda1, theta)

  grid <- seq(lower, upper, length.out = 81L)
  values <- vapply(grid, objective, numeric(1))
  candidates <- c(lower, upper, mu, grid[which(values <= c(values[-1L], Inf) &
                                               values <= c(Inf, values[-length(values)]))])
  local <- which(values[-c(1L, length(values))] <= values[-c(1L, 2L)] &
                 values[-c(1L, length(values))] <= values[-c(length(values) - 1L, length(values)]) ) + 1L
  if (length(local)) {
    for (i in local) {
      opt <- stats::optimize(objective, interval = grid[c(i - 1L, i + 1L)])
      candidates <- c(candidates, opt$minimum)
    }
  }
  candidates[which.min(vapply(candidates, objective, numeric(1)))]
}

.bbssl_optimize <- function(y, X, weights, sigma2, lambda0, lambda1,
                            theta, mu, maxit, tol) {
  n <- length(y)
  p <- ncol(X)
  beta <- numeric(p)
  residual <- y
  A <- colSums(sweep(X^2, 1L, weights, "*")) / sigma2
  converged <- FALSE
  iteration <- 0L
  for (iteration in seq_len(maxit)) {
    max_change <- 0
    for (j in seq_len(p)) {
      xj <- X[, j]
      partial <- residual + xj * beta[j]
      cval <- sum(weights * xj * partial) / sigma2
      updated <- .bbssl_coordinate_min(A[j], cval, mu[j],
                                       lambda0, lambda1, theta)
      max_change <- max(max_change, abs(updated - beta[j]))
      beta[j] <- updated
      residual <- partial - xj * updated
    }
    if (max_change <= tol * (1 + max(abs(beta)))) {
      converged <- TRUE
      break
    }
  }
  list(beta = beta, iterations = iteration, converged = converged)
}
