# bbssl 0.1.3

- Correct an invalid documentation macro in the paper reference.
- Use R's default C++ standard instead of requesting the obsolete C++11 standard, for compatibility with R 4.6.
- Record the successful installation, tests and vignette build in the version 0.1.2 macOS package check, and the remaining warnings and note addressed by this release.

# bbssl 0.1.2

- Add a formal R Markdown vignette with a reproducible simulation, coefficient interval plot, selection-frequency plot, and observed-versus-fitted plot.
- Introduce internal `new_bbssl_fit()` and `validate_bbssl_fit()` functions and a registered, documented `plot.bbssl_fit()` S3 method.
- Profile the unpenalized intercept using the replicate's weighted means. This corrects the previous unweighted intercept reconstruction, so fitted draws can differ from version 0.1.1 when `intercept = TRUE`.
- Separate the numerical C++ core from its Rcpp wrapper so it can be checked independently; retain the fast derivative-based coordinate solver.
- Expand numerical, compatibility, reproducibility, class, prediction and plot tests. Add Pandoc setup and a standalone C++ core check to CI.
- Clarify package documentation and include validation and oral-presentation preparation notes.

# bbssl 0.1.1

- Replace the 81-point grid search with a derivative-based C++ coordinate solver using safeguarded Newton steps.
- Reuse weighted residuals and precompute coordinate curvatures and turning points.
- Add the optional `cores` argument for independent parallel bootstrap fitting on macOS and Linux, with random inputs generated reproducibly in the parent process.
- Expand the README, R help pages, and mathematical implementation guide; include the standalone coordinate solver benchmark.
- Retain the existing S3 methods, tests and CI workflow.

# bbssl 0.1.0

- Initial Gaussian regression implementation of a fixed-inclusion-weight Bayesian Bootstrap Spike-and-Slab LASSO variant.
- Add `fit_bbssl()` and S3 `print`, `summary`, `coef`, and `predict` methods; use an Rcpp grid-assisted optimizer in the initial C++ version.
