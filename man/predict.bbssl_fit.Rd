\name{predict.bbssl_fit}
\alias{predict.bbssl_fit}
\title{Predict conditional means from a BB-SSL fit}
\usage{\method{predict}{bbssl_fit}(object, newdata, ...)}
\arguments{
\item{object}{A fitted object of class \code{bbssl_fit}.}
\item{newdata}{Finite numeric matrix or numeric data frame with the same predictors as the training design matrix, on the original predictor scale. Named columns are reordered to match the fitted predictor names; otherwise use the original column order.}
\item{...}{Additional arguments, currently ignored.}
}
\description{Calculates fitted conditional-mean draws by multiplying the new design matrix by the fitted coefficient draws and adding the intercept draws, if enabled. New Gaussian observation noise is not simulated.}
\value{A numeric matrix with one row per observation in \code{newdata} and one column per approximate posterior draw.}
\seealso{\code{\link{fit_bbssl}}, \code{\link{coef.bbssl_fit}}}
