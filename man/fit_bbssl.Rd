\name{fit_bbssl}
\alias{fit_bbssl}
\title{Fit Bayesian Bootstrap Spike-and-Slab LASSO}
\usage{
fit_bbssl(y, X, sigma2, lambda0, lambda1, theta = 0.5, alpha = 1,
  n_samples = 200, intercept = TRUE, standardize = TRUE, maxit = 500,
  tol = 1e-6, seed = NULL, selection_threshold = 1e-8)
}
\arguments{
\item{y}{Numeric response vector of length \code{n}.}
\item{X}{Numeric \code{n} by \code{p} design matrix.}
\item{sigma2}{Known positive error variance.}
\item{lambda0}{Spike Laplace rate; must be larger than \code{lambda1}.}
\item{lambda1}{Slab Laplace rate.}
\item{theta}{Fixed prior slab probability in (0, 1).}
\item{alpha}{Positive symmetric Dirichlet concentration for observation weights.}
\item{n_samples}{Number of independent pseudo-posterior draws.}
\item{intercept}{Whether to center response and predictors and estimate an intercept.}
\item{standardize}{Whether to scale centered columns to Euclidean norm \code{sqrt(n)}.}
\item{maxit}{Maximum coordinate-descent sweeps per draw.}
\item{tol}{Convergence tolerance.}
\item{seed}{Optional random seed.}
\item{selection_threshold}{Absolute coefficient threshold for inclusion frequencies.}
}
\value{An object of class \code{bbssl_fit}.}
\description{Generates approximate BB-SSL pseudo-posterior draws for Gaussian regression. The implementation conditions on a fixed \code{theta}; it does not integrate over the Beta prior for the inclusion probability in Algorithm 2 of the paper.}
\references{Nie, L. and Ro\v{c}kov\'a, V. (2023). Bayesian Bootstrap Spike-and-Slab LASSO. Journal of the American Statistical Association, 118(543), 2013--2028. doi:10.1080/01621459.2022.2025815.}
\examples{
set.seed(1)
X <- matrix(rnorm(80), ncol = 4)
y <- drop(X %*% c(1, 0, 0, -1)) + rnorm(20)
fit <- fit_bbssl(y, X, sigma2 = 1, lambda0 = 10, lambda1 = 0.1,
                 n_samples = 10, seed = 2)
coef(fit)
}
