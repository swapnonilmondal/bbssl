# bbssl

**Bayesian Bootstrap Spike-and-Slab LASSO for R** | Version 0.1.3

`bbssl` is an R package for researchers and students who want to perform variable selection, coefficient estimation, and approximate uncertainty quantification in Gaussian linear regression. Given a response vector and a numeric predictor matrix, the package repeatedly fits a perturbed spike-and-slab LASSO objective and returns independent approximate posterior coefficient draws. The fitting algorithm uses Rcpp/C++ for speed and can distribute independent bootstrap fits across CPU cores on macOS and Linux.

## Installation

### From GitHub

In an R session, install the development version:

```r
install.packages("remotes")
remotes::install_github("swapnonilmondal/bbssl",
                        dependencies = TRUE, build_vignettes = TRUE)
library(bbssl)
```

This installs the version currently pushed to the GitHub repository. To install the downloaded source package directly, use the following instructions.

### From a local copy

Extract the ZIP file, then open `bbssl.Rproj` in RStudio. In the R console, with the package folder as the working directory, run:

```r
install.packages("devtools")
devtools::install(".", dependencies = TRUE, build_vignettes = TRUE)
```

Alternatively, from Terminal, change into the extracted `bbssl` folder and run:

```sh
Rscript -e 'if (!requireNamespace("Rcpp", quietly = TRUE)) install.packages("Rcpp", repos = "https://cloud.r-project.org")'
R CMD INSTALL .
```

The package uses compiled C++ code and requires Rcpp and a compiler compatible with the installed R release. It uses R's default C++ standard. On macOS, install the Xcode Command Line Tools (`xcode-select --install`) if a compiler is not available. Windows source installations require the Rtools version appropriate for the installed R release.

## Quick start

```r
library(bbssl)

set.seed(1)
n <- 100
p <- 5
X <- matrix(rnorm(n * p), nrow = n, ncol = p)
colnames(X) <- paste0("x", 1:p)
beta_true <- c(2, 0, -1.5, 0, 0)
y <- drop(1 + X %*% beta_true + rnorm(n, sd = 1))

fit <- fit_bbssl(
  y = y, X = X,
  sigma2 = 1, lambda0 = 10, lambda1 = 0.1,
  theta = 0.5, alpha = 1,
  n_samples = 200, seed = 42
)

print(fit)                     # Dimensions and convergence information
summary(fit)                   # Coefficient means, SDs, intervals and frequencies
coef(fit)                      # Matrix of coefficient draws
predict(fit, X[1:3, , drop = FALSE])  # Fitted-mean draws for three observations
mean(fit$converged)            # Fraction of bootstrap optimizations that converged
plot(fit)                      # Coefficient means and 95% intervals
plot(fit, type = "selection")  # Threshold-based selection frequencies
```

For a full worked simulation with three labeled plots, see
[`vignettes/bbssl-introduction.Rmd`](vignettes/bbssl-introduction.Rmd).
After installing the package with its vignette, open it with
`vignette("bbssl-introduction", package = "bbssl")`. To render it from source,
install `knitr` and `rmarkdown` and use `devtools::build_vignettes()`.

## User interface

The main fitting function is:

```r
fit_bbssl(y, X, sigma2, lambda0, lambda1, theta = 0.5,
          alpha = 1, n_samples = 200, intercept = TRUE,
          standardize = TRUE, maxit = 500, tol = 1e-6,
          seed = NULL, selection_threshold = 1e-8, cores = 1L)
```

| Argument | Meaning |
| --- | --- |
| `y` | Finite numeric response vector of length `n`. |
| `X` | Numeric `n` by `p` design matrix: observations are rows, predictors are columns. Numeric data frames are converted to matrices. |
| `sigma2` | Known positive Gaussian error variance. |
| `lambda0`, `lambda1` | Spike and slab Laplace rates, respectively. Require `lambda0 > lambda1 > 0`. A larger rate gives stronger shrinkage. |
| `theta` | Fixed slab probability in (0, 1). |
| `alpha` | Positive Dirichlet concentration controlling variability of bootstrap weights. `alpha = 1` gives a uniform distribution over the unit simplex before rescaling. |
| `n_samples` | Number of independent bootstrap replicates, denoted by `B`. |
| `intercept` | If `TRUE`, profile out an unpenalized intercept using the weighted response and predictor means in each bootstrap draw. |
| `standardize` | If `TRUE`, rescale predictor columns to have Euclidean norm `sqrt(n)`. |
| `maxit`, `tol` | Maximum coordinate-descent sweeps and tolerance for changes in coefficients. |
| `seed` | Optional integer random seed. The previous R random-number state is restored after a seeded call. |
| `selection_threshold` | Absolute coefficient magnitude used to calculate selection frequencies on the original predictor scale. |
| `cores` | Number of CPU processes for bootstrap fitting. Use `1L` on Windows or in an RStudio session; additional processes are supported when running R in a macOS/Linux terminal. |

### Returned object and S3 methods

`fit_bbssl()` returns an S3 list of class `bbssl_fit`, created by `new_bbssl_fit()` and checked by `validate_bbssl_fit()` internally. A matrix is appropriate for the draws because every column contains the same set of numeric coefficients. Keeping these matrices and diagnostics together in a list lets the user call familiar R generics on the fitted model.

| Object or method | Returned value |
| --- | --- |
| `fit$beta` | `p` by `B` matrix on the original predictor scale. Predictors are rows; bootstrap draws are columns. |
| `fit$intercept` | Length `B` intercept vector (zeros when `intercept = FALSE`). |
| `fit$mu` | `p` by `B` matrix of prior center draws, on the original predictor scale. |
| `fit$iterations`, `fit$converged` | Length `B` vectors: number of sweeps and convergence flag for each bootstrap fit. |
| `print(fit)` | Brief model description, convergence counts, and selected predictors. |
| `summary(fit)` | Data frame with one row per predictor, means, standard deviations, equal-tail 95% intervals, and threshold-based selection frequencies. |
| `coef(fit)` | Coefficient draw matrix, with an additional intercept row when fitted. |
| `predict(fit, newdata)` | Matrix of fitted conditional-mean draws (`nrow(newdata)` by `B`). No additional observation noise is simulated. |
| `plot(fit)` | Coefficient means and empirical equal-tail intervals (default 95%). |
| `plot(fit, type = "selection")` | Threshold-based selection-frequency plot. |

The field named `inclusion_probability` in `summary(fit)` is the fraction of draws for which `abs(beta_j) > selection_threshold`. It is a threshold-based diagnostic, not a sampled latent spike/slab indicator. With continuous jittered priors, a coefficient need not be exactly zero.

## Statistical method

The model is Gaussian regression. After optional centering and scaling, each bootstrap replicate draws observation weights from a rescaled symmetric Dirichlet distribution, draws independent spike-Laplace prior centers, and minimizes the weighted Gaussian loss plus the negative log of a two-component Laplace mixture prior. The slab component has rate `lambda1` and probability `theta`; the spike component has rate `lambda0` and probability `1 - theta`.

The current implementation treats `sigma2` and `theta` as fixed. The paper's Algorithm 2 integrates over an inclusion probability with a Beta prior, so this is a fixed-`theta` variant of BB-SSL. It returns approximate draws obtained by optimization, not exact posterior samples from MCMC. Individual coordinate updates use the mixture objective; convergence of coordinate descent does not guarantee the global joint optimum for this nonconvex problem.

For the mathematical objective, optimization method and code structure, read [the implementation guide](docs/implementation.md).

## Performance and parallel fitting

Version 0.1.1 replaced the earlier 81-point grid search with an analytic derivative bracket and safeguarded Newton solver. Version 0.1.2 also profiles out the weighted intercept in C++ while retaining incremental residual updates and parallel bootstrap fitting. In the most recent isolated C++ benchmark, the scalar solver was approximately 53 times faster than the previous C++ grid solver:

| Solver (200,000 coordinate updates) | Elapsed time |
| --- | ---: |
| Previous Rcpp grid search | 0.951 s |
| New derivative-based C++ solver | 0.0178 s |
| Relative speed | 53.4x |

In those benchmark cases, the new solver achieved an objective no higher than the old solver's within an absolute tolerance of `1e-8`. These are **coordinate solver timings**, not whole-package timings or a guaranteed speedup on every dataset. The benchmark source and reproduction instructions are in [benchmarks/](benchmarks/README.md).

On macOS or Linux, start R from Terminal and use, for example:

```r
fit_parallel <- fit_bbssl(y, X, sigma2 = 1, lambda0 = 10, lambda1 = 0.1,
                          n_samples = 200, seed = 42, cores = 4)
```

Random inputs are generated in the main process in the same order regardless of `cores`. Parallel fitting adds process overhead and consumes additional memory. For a small dataset, serial fitting may be faster. The package's default is `cores = 1L`.

## Input validation and convergence

The fitting function rejects missing or non-finite values, nonnumeric inputs, inconsistent dimensions, invalid prior rates or probabilities, and nonpositive iteration parameters. With standardization, constant columns after centering are rejected. Use `fit$converged` to identify any unconverged fits; if needed, increase `maxit` and inspect the model settings. The convergence flag uses the maximum coefficient change; it does not certify global optimality.

## Development and continuous integration

The repository includes an RStudio project file, Roxygen source documentation, `.Rd` help files, Rcpp native registration, a worked R Markdown vignette, an expanded `testthat` suite, and a GitHub Actions workflow. The workflow is configured to run `R CMD check` on macOS, Linux, and Windows after pushes to `main` or `master` and on pull requests. See [CONTRIBUTING.md](CONTRIBUTING.md) for development commands, the [implementation guide](docs/implementation.md) for file-by-file explanations, and [validation notes](docs/validation.md) for the current verification status.

**Current verification:** the standalone C++ numerical core and benchmark passed. Version 0.1.2 was then checked on an Apple Silicon Mac with R 4.6.1: installation, loading, tests, examples, S3 consistency and vignette rendering succeeded. The check reported zero errors, two documentation warnings from one invalid Rd macro, and one note about the obsolete C++11 standard request. Version 0.1.3 corrects both causes without changing the numerical algorithms or public interface; a repeat package check is required to confirm a clean result.

## Remaining work

The next steps are to complete installation and full-package checks, evaluate whole-fit performance and convergence on larger simulations, calibrate variable-selection thresholds, and extend the fixed-inclusion-weight implementation toward the paper's random-inclusion-probability method.

## Reference

Nie, L. and Ročková, V. (2023). Bayesian Bootstrap Spike-and-Slab LASSO. *Journal of the American Statistical Association*, 118(543), 2013–2028. <https://doi.org/10.1080/01621459.2022.2025815>

Author: Swapnonil Mondal. License: MIT.
