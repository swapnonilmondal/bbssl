\name{coef.bbssl_fit}
\alias{coef.bbssl_fit}
\title{Extract coefficient draws from a BB-SSL fit}
\usage{\method{coef}{bbssl_fit}(object, ...)}
\arguments{
\item{object}{A fitted object of class \code{bbssl_fit}.}
\item{...}{Additional arguments, currently ignored.}
}
\description{Extracts the full matrix of approximate posterior coefficient draws on the original predictor scale.}
\value{A numeric matrix with one column per bootstrap draw and one row per predictor. An additional first row named \code{(Intercept)} is included when the model was fitted with an intercept.}
\seealso{\code{\link{fit_bbssl}}, \code{\link{summary.bbssl_fit}}}
