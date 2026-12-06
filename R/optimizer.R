# Draw prior centers in R so they use R's seeded random-number generator.
.bbssl_rlaplace <- function(n, rate) {
  # A Laplace draw is a signed exponential draw.
  stats::rexp(n, rate = rate) * sample(c(-1, 1), n, replace = TRUE)
}

# The coordinate-descent loop and derivative-based scalar searches run in Rcpp.
# Keep this small R wrapper so the rest of the package has a stable internal API.
.bbssl_optimize <- function(y, X, weights, sigma2, lambda0, lambda1,
                            theta, mu, maxit, tol, intercept = FALSE) {
  .bbssl_optimize_cpp(y, X, weights, sigma2, lambda0, lambda1,
                      theta, mu, as.integer(maxit), tol, intercept)
}
