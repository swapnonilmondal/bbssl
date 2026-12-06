\name{plot.bbssl_fit}
\alias{plot.bbssl_fit}
\title{Plot coefficient uncertainty or selection frequency}
\usage{
\method{plot}{bbssl_fit}(x, y = NULL, type = c("interval", "selection"),
  level = 0.95, main = NULL, xlab = NULL, xlim = NULL, col = "#500000", ...)
}
\arguments{
\item{x}{A fitted object of class \code{bbssl_fit}.}
\item{y}{Unused; included for compatibility with the plot generic.}
\item{type}{Either \code{"interval"} for coefficient means and equal-tail intervals or \code{"selection"} for threshold-based selection frequencies.}
\item{level}{A number strictly between zero and one specifying the interval level.}
\item{main}{Optional plot title.}
\item{xlab}{Optional horizontal-axis label.}
\item{xlim}{Optional horizontal-axis limits.}
\item{col}{Color of intervals, frequency segments and points.}
\item{...}{Additional graphical parameters passed to \code{graphics::plot()}.}
}
\description{Creates a horizontal coefficient interval plot or a threshold-based selection-frequency plot for the predictors in a BB-SSL fit.}
\details{The interval display shows the approximate posterior mean and empirical equal-tail interval on the original predictor scale, with a reference line at zero. The selection display shows the fraction of draws with absolute coefficient exceeding the stored selection threshold, with a descriptive reference line at 0.5. Neither display includes the intercept.}
\value{Invisibly, a data frame containing the numerical values displayed.}
\seealso{\code{\link{fit_bbssl}}, \code{\link{summary.bbssl_fit}}}
\examples{
set.seed(1)
X <- matrix(rnorm(80), ncol = 4)
y <- drop(X \%*\% c(1, 0, 0, -1)) + rnorm(20)
fit <- fit_bbssl(y, X, 1, 10, 0.1, n_samples = 10, seed = 2)
plot(fit)
plot(fit, type = "selection")
}
