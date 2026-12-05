\name{summary.bbssl_fit}
\alias{summary.bbssl_fit}
\title{Summarize a BB-SSL fit}
\usage{\method{summary}{bbssl_fit}(object, ...)}
\arguments{
\item{object}{A fitted object of class \code{bbssl_fit}.}
\item{...}{Additional arguments, currently ignored.}
}
\description{Summarizes the approximate posterior draws for each predictor on the original scale. The intercept is excluded from this summary.}
\value{A data frame with one row per predictor and the columns \code{term}, \code{mean}, \code{sd}, \code{lower_95}, \code{upper_95}, and \code{inclusion_probability}. The interval endpoints are the empirical 2.5 and 97.5 percent quantiles. Standard deviations are \code{NA} when only one draw is available.}
\details{\code{inclusion_probability} denotes the proportion of draws with absolute coefficient magnitude exceeding \code{object$selection_threshold}. It is a threshold-based selection frequency, not the posterior probability of a sampled latent spike/slab indicator.}
\seealso{\code{\link{fit_bbssl}}, \code{\link{print.bbssl_fit}}, \code{\link{coef.bbssl_fit}}}
