# STAT 600 presentation preparation notes

Use these notes to prepare a roughly 10-minute presentation with time for
questions. They describe the package as implemented in version 0.1.3. The
presentation should show actual checked results when available and identify
any remaining verification work.

## Motivation (about 2 minutes)

- Goal: regularization, variable selection and approximate uncertainty
  quantification for Gaussian regression. A researcher has `y` and `X`, then
  obtains independent approximate coefficient draws and diagnostics.
- Show the spike-and-slab Laplace prior and explain how the large spike rate
  and smaller slab rate affect shrinkage. The method uses weighted bootstrap
  perturbations and random prior centers, avoiding dependence across MCMC
  iterations. The current package fixes the variance and slab probability.

## Design and workflow (about 5 minutes)

- Show the `fit_bbssl()` signature and a short simulated example from the
  vignette. Rows of `X` are observations; columns are numeric predictors.
  The numeric matrix enables efficient numerical operations. The returned
  `bbssl_fit` list has coefficient matrices and diagnostics of different sizes.
- Explain the split: R validates data, generates random draws, preprocesses
  and back-transforms; Rcpp runs the numerical optimizer; a constructor and
  validator guarantee object dimensions; S3 methods expose the results.
- Show one `summary(fit)` output and one `plot(fit)` or selection plot. Explain
  that threshold-based frequencies are not latent inclusion probabilities.
- Design evolution: the initial version used a grid-assisted search in R;
  repeated coefficient updates motivated the first Rcpp version. Version
  0.1.1 replaced the grid with derivative brackets and added parallel draws.
  Version 0.1.2 profiled the weighted intercept exactly, added the vignette,
  expanded numerical tests and made the S3 object structure explicit.
- Tradeoffs: exact posterior MCMC could target a different posterior inference
  goal, but independent weighted optimizations are the focus here. The
  fixed-parameter version is simpler to implement and explain; extending to
  random inclusion probabilities or estimating the variance is future work.
  Forked parallel execution avoids sharing mutable RNG state, but is restricted
  to Unix-like systems in this version, and process overhead can dominate on
  small problems.
- Reproducibility: use a fixed seed; random inputs are generated in the parent
  process. Show examples of dimension, argument, prediction and independent
  numerical objective checks. A reported convergence flag is not proof of a
  global optimum.
- Reflect on actual workflow. A new empty local repository initially conflicted
  with the existing GitHub history; cloning the existing repository provided a
  way to retain its commit history when uploading package updates. For a future project,
  create the repository and CI early, validate the mathematics with small
  numerical examples before optimizing, and run package checks regularly.

## Advanced option (about 3 minutes)

Focus on C++ because the fitting function repeatedly computes weighted
coordinate updates across many bootstrap replicates. Show the derivative of
the scalar objective from `implementation.md`: its curvature changes sign at
at most two points, so the optimizer can find candidate minima without an
81-point grid. Show the benchmark table (0.951 versus 0.0178 seconds on
200,000 coordinate problems, about 53x for the kernel), and explain that it
is not a whole-package speedup. The full numerical core passed four
objective/intercept checks and invalid-weight/iteration-limit checks. On the
author's Mac, version 0.1.2 installed and passed its tests, examples and vignette
build with zero errors, two documentation warnings and one C++ standard note.
Version 0.1.3 corrects the reported causes; repeat the check before reporting a
clean result. Briefly mention the S3 constructor, plotting method and CI.

## Questions to practice

| Question | Answer |
| --- | --- |
| Why use a list rather than only a matrix? | The fit contains draws, intercepts, prior centers, convergence information, preprocessing values and settings; these have different types and shapes. |
| Why is the C++ optimizer faster? | It removes an 81-point grid search, precomputes curvature and turning points, and updates weighted residuals rather than reconstructing fitted values repeatedly. |
| Why weight-center each bootstrap draw? | The intercept is unpenalized. Differentiation of the weighted loss gives a weighted residual sum of zero, so the intercept can be profiled out using weighted means. |
| What happens with NA values or wrong dimensions? | The R interface stops with informative errors before fitting. Native code also checks its argument dimensions and weights. |
| Why are independent draws suitable for parallel computation? | Each replicate has its own perturbation and optimization; no previous replicate is needed. The parent generates all random inputs in a fixed order. |
| Do the intervals guarantee 95% coverage? | No; they are empirical equal-tail intervals of approximate draws. Coverage requires repeated simulation or other calibration evidence. |
| Why is an inactive coefficient not always zero? | The spike is continuous and its center is jittered. The diagnostic uses a chosen threshold on the original coefficient scale. |
| Does convergence imply that the global joint optimum was found? | No; the spike-and-slab mixture objective is nonconvex. Each coordinate is minimized numerically, and the stopping rule monitors coefficient changes. |
| How could you extend the package to estimate variance? | Add a variance update and objective terms, decide how to perturb the variance prior, document the algorithm, and validate it against known or independently simulated references. |
| How would you support sparse matrices? | Add a sparse input path and use a sparse linear algebra representation in the C++ core, preserving the public interface and checking numerical agreement with dense fits. |
