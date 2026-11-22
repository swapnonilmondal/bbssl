\name{predict.bbssl_fit}
\alias{predict.bbssl_fit}
\title{Predict from a BB-SSL fit}
\usage{\method{predict}{bbssl_fit}(object, newdata, ...)}
\arguments{\item{object}{A \code{bbssl_fit} object.}\item{newdata}{Numeric matrix or data frame of predictors.}\item{...}{Ignored.}}
\value{A matrix of fitted-value draws, one column per pseudo-posterior draw.}
\description{Calculates prediction draws for new rows of the design matrix.}
