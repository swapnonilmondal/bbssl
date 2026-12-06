\name{fit_bbssl}
\alias{fit_bbssl}
\title{Fit Bayesian Bootstrap Spike-and-Slab LASSO}
\usage{
fit_bbssl(y, X, sigma2, lambda0, lambda1, theta = 0.5, alpha = 1,
  n_samples = 200, intercept = TRUE, standardize = TRUE, maxit = 500,
  tol = 1e-6, seed = NULL, selection_threshold = 1e-8, cores = 1L)
}
\arguments{
\item{y}{Finite numeric response vector of length \code{n}, with at least two observations.}
\item{X}{Finite numeric \code{n} by \code{p} design matrix, with observations in rows and predictors in columns. Numeric data frames are converted to matrices. Predictor names, if supplied, must be unique.}
\item{sigma2}{Known positive finite Gaussian error variance.}
\item{lambda0}{Positive spike Laplace rate; must be strictly larger than \code{lambda1}.}
\item{lambda1}{Positive slab Laplace rate.}
\item{theta}{Fixed prior slab probability strictly between zero and one.}
\item{alpha}{Positive symmetric Dirichlet concentration for observation weights. A value of one gives a uniform distribution on the simplex before weights are rescaled to sum to \code{n}.}
\item{n_samples}{Positive integer number of independent approximate posterior draws.}
\item{intercept}{Logical. If true, center the response and predictors and fit one weighted intercept per draw.}
\item{standardize}{Logical. If true, scale each predictor column, after any centering, to Euclidean norm \code{sqrt(n)}. Constant columns after centering cannot be standardized.}
\item{maxit}{Positive integer maximum number of coordinate-descent sweeps per draw.}
\item{tol}{Positive convergence tolerance on the internal coefficient scale. Convergence requires that the largest coefficient change is at most \code{tol * (1 + max(abs(beta)))}.}
\item{seed}{Optional integer random seed in the R seed range. When supplied, the caller's previous random-number state is restored on exit.}
\item{selection_threshold}{Finite nonnegative absolute coefficient threshold, on the original predictor scale, used by \code{summary()} to calculate selection frequencies.}
\item{cores}{Positive integer number of CPU processes used for independent bootstrap optimization. Defaults to one. More than one is supported on macOS or Linux when running R from a terminal. Use one on Windows. The main process generates random inputs in a fixed order for reproducibility.}
}
\description{
Generates independent optimization-based approximate posterior draws for
Gaussian linear regression using rescaled Dirichlet observation weights and a
spike-and-slab Laplace mixture prior with randomly jittered centers.
}
\details{
Each replicate draws independent observation weights from a symmetric
Dirichlet distribution, rescales them to sum to the sample size, and draws
independent Laplace prior centers with rate \code{lambda0}. It then minimizes the
weighted Gaussian negative log likelihood plus the negative log mixture prior
using coordinate descent. The Rcpp optimizer uses analytic derivative brackets
and safeguarded Newton steps in each one-dimensional update.

The implementation keeps the slab probability \code{theta} and error variance
\code{sigma2} fixed. It does not integrate over the random inclusion probability
in Algorithm 2 of the referenced paper. The approximate draws are obtained
through optimization, not MCMC. Since the joint mixture objective is nonconvex,
convergence of coordinate descent does not guarantee a global joint optimum.
If an intercept is enabled, each replicate profiles it out using its weighted
response and predictor means. Coefficient and prior center draws are returned
on the original predictor scale.
}
\value{
An S3 list of class \code{bbssl_fit} containing:
\describe{
  \item{\code{beta}}{A \code{p} by \code{n_samples} matrix of coefficient draws, with predictors in rows and draws in columns.}
  \item{\code{intercept}}{A numeric vector of length \code{n_samples}, containing intercept draws (zero when an intercept is disabled).}
  \item{\code{mu}}{A \code{p} by \code{n_samples} matrix of prior center draws.}
  \item{\code{iterations}, \code{converged}}{The number of sweeps and a logical convergence flag for each draw.}
  \item{\code{sigma2}, \code{lambda0}, \code{lambda1}, \code{theta}, \code{alpha}}{Fixed model settings.}
  \item{\code{n_samples}, \code{n}, \code{p}}{Number of draws, observations and predictors.}
  \item{\code{intercept_enabled}, \code{x_center}, \code{x_scale}, \code{y_center}}{Preprocessing information used to reconstruct original-scale coefficients.}
  \item{\code{selection_threshold}, \code{cores}, \code{call}}{Selection threshold, number of CPU processes used, and original function call.}
}
}
\seealso{\code{\link{summary.bbssl_fit}}, \code{\link{coef.bbssl_fit}},
\code{\link{print.bbssl_fit}}, \code{\link{predict.bbssl_fit}}, \code{\link{plot.bbssl_fit}}}
\references{Nie, L. and Ro\v{c}kov\'a, V. (2023). Bayesian Bootstrap Spike-and-Slab LASSO. Journal of the American Statistical Association, 118(543), 2013--2028. doi:10.1080/01621459.2022.2025815.}
\examples{
set.seed(1)
X <- matrix(rnorm(80), ncol = 4)
y <- drop(X \%*\% c(1, 0, 0, -1)) + rnorm(20)
fit <- fit_bbssl(y, X, sigma2 = 1, lambda0 = 10, lambda1 = 0.1,
                 n_samples = 10, seed = 2)
print(fit)
summary(fit)
coef(fit)
predict(fit, X[1:3, , drop = FALSE])
mean(fit$converged)
plot(fit)
}
