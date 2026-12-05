# bbssl

`bbssl` is a small research package for the Bayesian Bootstrap Spike-and-Slab
LASSO (BB-SSL) method of Nie and Ročková (2023). Its coordinate-descent fitting
core is implemented in Rcpp/C++ to reduce the overhead of repeatedly fitting
the model across bootstrap draws. It generates independent
pseudo-posterior coefficient draws by perturbing the Gaussian regression
likelihood with Dirichlet weights and jittering the prior centers with
spike-Laplace draws, then optimizing a Spike-and-Slab LASSO objective.

## Important scope note

This first implementation conditions on a fixed slab probability `theta`.
The paper's Algorithm 2 integrates over a random inclusion probability with a
Beta prior. Thus, this package implements a fixed-`theta` BB-SSL variant and is
not a complete reproduction of every algorithmic detail in the paper. The
error variance `sigma2` is treated as known. Each draw uses a coordinate-wise
optimizer with a grid-assisted one-dimensional search; convergence should be
checked in `fit$converged`.

## Install from source

```r
install.packages("devtools")
devtools::install("path/to/bbssl")
```

## Example

```r
library(bbssl)
set.seed(1)
X <- matrix(rnorm(80), ncol = 4)
y <- drop(X %*% c(1, 0, 0, -1)) + rnorm(20)

fit <- fit_bbssl(
  y, X,
  sigma2 = 1,
  lambda0 = 10,
  lambda1 = 0.1,
  theta = 0.5,
  alpha = 1,
  n_samples = 200,
  seed = 42
)

summary(fit)
coef(fit)                 # coefficient draws
predict(fit, X[1:3, ])     # fitted-value draws for three rows
```

`alpha = 1` uses uniform Dirichlet weights. Choose `lambda0`, `lambda1`, and
`theta` for the application; the paper discusses data-dependent choices of
the weight concentration and prior settings. With `standardize = TRUE`, the
predictor columns are centered (if an intercept is used) and scaled to have
Euclidean norm `sqrt(n)`. `sigma2` is on the response's original scale.

## Reference

Nie, L. and Ročková, V. (2023). Bayesian Bootstrap Spike-and-Slab LASSO.
*Journal of the American Statistical Association*, 118(543), 2013--2028.
<https://doi.org/10.1080/01621459.2022.2025815>
