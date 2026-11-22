# bbssl

## Intended use

The bbssl package is a research implementation of Bayesian Bootstrap Spike-and-Slab LASSO for Gaussian regression. It generates independent approximate coefficient draws by reweighting the likelihood and jittering the prior centers; this initial version treats the error variance as known and conditions on a fixed slab probability theta.

## Installation

Once the GitHub repository is available, install the package with:

```r
install.packages("remotes")
remotes::install_github("YOUR-USERNAME/bbssl")
```

For local development, open bbssl.Rproj in RStudio and run:

```r
install.packages("devtools")
devtools::install()
```

## Work planned for the remainder of the semester

The remaining work is to implement and compare the paper's Beta-integrated inclusion-probability version, strengthen and benchmark the optimizer, add a getting-started vignette, expand tests and documentation, and run R CMD check in R before release.

## Reference

Nie, L. and Ročková, V. (2023). Bayesian Bootstrap Spike-and-Slab LASSO. *Journal of the American Statistical Association*, 118(543), 2013–2028. https://doi.org/10.1080/01621459.2022.2025815
