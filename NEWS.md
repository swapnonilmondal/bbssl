# bbssl 0.1.1

- Replace the 81-point grid search with a derivative-based C++ coordinate solver using safeguarded Newton steps.
- Reuse weighted residuals and precompute coordinate curvatures and turning points.
- Add the optional `cores` argument for independent parallel bootstrap fitting on macOS and Linux, with random inputs generated reproducibly in the parent process.
- Expand the README, R help pages, and mathematical implementation guide; include the standalone coordinate solver benchmark.
- Retain the existing S3 methods, tests and CI workflow.

# bbssl 0.1.0

- Initial Gaussian regression implementation of a fixed-inclusion-weight Bayesian Bootstrap Spike-and-Slab LASSO variant.
- Add `fit_bbssl()` and S3 `print`, `summary`, `coef`, and `predict` methods; use an Rcpp grid-assisted optimizer in the initial C++ version.
