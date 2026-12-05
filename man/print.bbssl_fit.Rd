\name{print.bbssl_fit}
\alias{print.bbssl_fit}
\title{Print a BB-SSL fit}
\usage{\method{print}{bbssl_fit}(x, ...)}
\arguments{
\item{x}{A fitted object of class \code{bbssl_fit}.}
\item{...}{Additional arguments, currently ignored.}
}
\description{Prints the number of observations, predictors and approximate draws, the number of converged coordinate fits and the predictors whose threshold-based inclusion frequency is at least 0.5.}
\value{The original fitted object, returned invisibly.}
\seealso{\code{\link{summary.bbssl_fit}}, \code{\link{fit_bbssl}}}
