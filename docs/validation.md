# Validation and reproducibility (v0.1.2)

This page records the checks provided by the repository and the checks that have
actually been executed. It is not a claim that the full package has passed
`R CMD check` on all platforms.

## What is checked

| Area | Evidence in the repository |
| --- | --- |
| Computation and input compatibility | `test-inputs.R`, `test-numerics.R`, and `test-fit-bbssl.R`: finite inputs, dimensions, parameter ranges, scale transformations, the weighted intercept equation, numerical reference objectives and convergence reporting. |
| C++ correctness | `benchmarks/check_fit_core.cpp`: independent weighted objective and intercept checks with both intercept settings and two spike rates, plus invalid-weight and iteration-limit checks. |
| C++ efficiency | `benchmarks/coordinate.cpp`: fixed-seed comparison against the previous 81-point grid solver, including objective-value comparisons. |
| S3 design | `test-class-methods.R`: class invariants, constructor/validator behavior, coefficient extraction, summary calculations, prediction, printing and both plots. |
| Reproducibility | `test-reproducibility.R`: caller RNG restoration, same-seed results, different seeds, and serial versus parallel draws on fork-capable systems (skipped on Windows and CRAN). |
| Vignette and documentation | `vignettes/bbssl-introduction.Rmd` contains a complete seeded simulation with three labeled plots; `DESCRIPTION` registers the vignette engine. README and `.Rd` help pages document the interface. |
| Automated package checks | `.github/workflows/R-CMD-check.yaml` configures Pandoc, R dependencies, and `R CMD check` on macOS, Linux and Windows; a standalone C++ core check runs on Linux. |

The suite contains 20 `test_that()` blocks across five files, including the
original three tests. Individual blocks often contain multiple assertions or
parameter scenarios. Coverage percentage has not been measured.

## Executed checks

The C++ numerical core was compiled with GNU C++ using `-std=c++11 -O2 -Wall
-Wextra -pedantic`. Four objective/intercept scenarios passed along with the
iteration-limit and invalid-weight checks. The 200,000-case scalar benchmark
also compiled and ran successfully; the new solver took 0.017817 seconds versus
0.950566 seconds for the old one (53.35x for this kernel). Its objective was
never higher than the previous solver's by more than `1e-8` in these cases.
See [benchmark instructions](../benchmarks/README.md) for complete output and
reproduction commands.

R and Rcpp were unavailable in the development environment used to prepare this
release. Consequently the R package installation, R test suite, rendered
vignette and `R CMD check` results have **not yet been verified**. The workflow
is configured for these checks, but a GitHub Actions run must actually finish
before claiming a successful package check.

## Reproduce locally (RStudio or R terminal)

From the extracted package directory (the folder containing `DESCRIPTION`):

```r
install.packages(c("Rcpp", "devtools", "roxygen2", "testthat", "knitr", "rmarkdown"))
devtools::load_all()
devtools::test()
devtools::build_vignettes()
devtools::check()
```

A source installation requires a C++ compiler; building HTML vignettes requires
Pandoc. The check output should be inspected for errors, warnings and notes.
For a source archive that includes the built vignette, run from the parent of
the package folder:

```sh
R CMD build bbssl
R CMD check bbssl_0.1.2.tar.gz
R CMD INSTALL bbssl_0.1.2.tar.gz
```

Then inspect the user guide in R:

```r
library(bbssl)
vignette("bbssl-introduction", package = "bbssl")
```

## Course submission checklist

The source includes the computation, vignette, tests, substantial C++ code, S3
constructor and validator, multiple registered methods, and documentation
required by the STAT 600 final-package rubric. Successful installation,
rendered vignette and test results still depend on running the R checks above.
Frequent, early commits are judged from the actual GitHub history: preserve the
existing repository and make honest, descriptive commits. Proposal and update
points, oral delivery and the ability to answer questions are awarded by the
instructor. The accompanying [presentation notes](presentation-notes.md) can
help prepare for the oral portion.
