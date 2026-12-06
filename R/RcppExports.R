# Generated-style native wrapper for the internal Rcpp optimizer.
.bbssl_optimize_cpp <- function(y, X, weights, sigma2, lambda0, lambda1,
                                theta, mu, maxit, tol, intercept) {
  .Call(`_bbssl_bbssl_optimize_cpp`, y, X, weights, sigma2, lambda0,
        lambda1, theta, mu, maxit, tol, intercept)
}
