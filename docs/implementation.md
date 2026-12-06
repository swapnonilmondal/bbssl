# BB-SSL implementation guide

## 1. Motivation and model

For Gaussian linear regression, let

```math
y_i = b_0 + x_i^\top\beta + \varepsilon_i, \qquad
\varepsilon_i \sim N(0,\sigma^2).
```

where the error variance is treated as known. The goal is to regularize the coefficients and generate approximate uncertainty summaries without a Markov chain. The package accepts a vector `y` and a numeric matrix `X`; this shape matches the standard regression model and allows efficient numerical computation.

For a coefficient $z$ and prior center $\mu$, the fixed-inclusion-weight spike-and-slab LASSO density is

```math
\pi(z\mid\mu,\theta) =
(1-\theta)\frac{\lambda_0}{2}\exp(-\lambda_0|z-\mu|)
+ \theta\frac{\lambda_1}{2}\exp(-\lambda_1|z-\mu|),
\qquad 0<\lambda_1<\lambda_0.
```

The spike gives strong shrinkage near the center, while the slab penalizes large signals less severely. Here $\theta$ is the probability assigned to the slab component. In this package, it is fixed by the user. The rates determine the inverse scales of the Laplace distributions.

## 2. Perturbation and optimization

For replicate $b=1,\ldots,B$:

1. Draw independent Gamma random variables with shape $\alpha$ and rate 1, then normalize them:

   ```math
   g_i \sim \mathrm{Gamma}(\alpha,1), \qquad
   w_i = \frac{n g_i}{\sum_{k=1}^{n} g_k}.
   ```

   This is equivalent to drawing a symmetric Dirichlet vector and rescaling it to sum to $n$.

2. Independently draw a Laplace prior center for each predictor, with location 0 and rate $\lambda_0$:

   ```math
   \mu_j \sim \mathrm{Laplace}(0,\lambda_0).
   ```

   A signed exponential random variable generates a Laplace draw.

3. On the optionally standardized predictor scale, profile out the unpenalized intercept using the replicate's weighted means. Write $\widetilde{y}_i$ and $\widetilde{x}_i$ for the resulting weighted-centered response and design. With `intercept = FALSE`, use the uncentered response and the optionally scaled design instead. Find a coordinate-descent solution of the following objective:

   ```math
   Q(\beta) = \frac{1}{2\sigma^2}\sum_{i=1}^{n} w_i
   (\widetilde{y}_i-\widetilde{x}_i^\top\beta)^2
   -\sum_{j=1}^{p}\log\pi(\beta_j\mid\mu_j,\theta).
   ```

4. Transform the coefficient and prior center draws back to the original predictor scale. For an intercept fit, the original-scale intercept is

   ```math
   \widehat{b}_0 =
   \frac{\sum_{i=1}^{n} w_i(y_i-x_i^\top\widehat{\beta})}{\sum_{i=1}^{n} w_i}.
   ```

   This satisfies the weighted intercept normal equation:

   ```math
   \sum_{i=1}^{n} w_i(y_i-\widehat{b}_0-x_i^\top\widehat{\beta})=0.
   ```

   Version 0.1.2 corrects the earlier unweighted intercept reconstruction.

5. Store the draw, number of optimization sweeps, and convergence flag.

The independent perturbations produce independent optimization-based approximate draws conditional on the input data and fixed hyperparameters. The procedure is a fixed-$\theta$ variant; the random inclusion-probability model in the paper is outside the present implementation.

## 3. Why the faster C++ solver works

Holding all other coefficients fixed, the objective for coordinate $j$ is, up to a constant,

```math
q(z) = \frac{1}{2} A_j z^2 - c_j z - \log\pi(z\mid\mu_j,\theta),
```

where

```math
A_j = \frac{1}{\sigma^2}\sum_{i=1}^{n} w_i \widetilde{x}_{ij}^{2},
```

```math
c_j = \frac{1}{\sigma^2}\sum_{i=1}^{n} w_i \widetilde{x}_{ij}
\left(\widetilde{y}_i-\sum_{k\ne j}\widetilde{x}_{ik}\beta_k\right).
```

Set $t=|z-\mu_j|$ and $d=|c_j-A_j\mu_j|$. The best direction from the prior center is the sign of $c_j-A_j\mu_j$. Define $\Delta=\lambda_0-\lambda_1$ and

```math
L = \log\frac{(1-\theta)\lambda_0}{\theta\lambda_1}, \qquad
s(t) = \frac{1}{1+\exp[-(L-\Delta t)]}.
```

The derivative of the reduced objective for $t>0$ is

```math
q'(t) = A_j t - d + \lambda_1 + \Delta s(t),
```

and the second derivative is

```math
q''(t) = A_j - \Delta^2 s(t)[1-s(t)].
```

Because $s(t)$ is monotone, the curvature has at most two zeros. They can be calculated from the quadratic equation $s(1-s)=A_j/\Delta^2$. The solver searches the intervals with nonnegative curvature for derivative roots using safeguarded Newton steps and compares candidate minima with the cusp $t=0$. The search is bounded above by $(d-\lambda_1)/A_j$ when $d>\lambda_1$ and $A_j>0$. If $d\le\lambda_1$, the prior center is a coordinate minimum. This avoids the 81-point grid and local searches in the previous implementation.

The C++ optimizer also stores a weighted residual:

```math
r_i = \frac{w_i(\widetilde{y}_i-\widetilde{x}_i^\top\beta)}{\sigma^2}.
```

When coefficient $\beta_j$ changes by $h$, update the residual by

```math
r_i \leftarrow r_i - \frac{h w_i \widetilde{x}_{ij}}{\sigma^2}.
```

This avoids reconstructing a complete fitted-value vector for each coefficient. Curvatures and derivative turning points are precomputed for each replicate.

This numerical solver finds candidate minima for individual coordinates. The full spike-and-slab mixture objective need not be convex in the coefficient vector; coordinate descent can end at a local solution. Previous grid-based and new derivative-based implementations can give slightly different coefficient draws.

## 4. Software design

```mermaid
flowchart TD
    A["fit_bbssl(y, X, ...)"] --> B["Validate, center and scale data"]
    B --> C["Generate weights and prior centers in R"]
    C --> D["Optimize independent draws using Rcpp"]
    D --> E["Construct and validate bbssl_fit"]
    E --> F["print, summary, coef, predict, plot"]
```

The public R interface handles data, reproducible random draws, validation and object construction. Internal helpers separate Laplace sampling and the native optimizer call. Rcpp handles the computationally expensive coordinate updates. The internal `new_bbssl_fit()` constructor and `validate_bbssl_fit()` validator enforce dimensions, finite values, names, convergence diagnostics and model metadata. The S3 class lets users apply standard generics to a structured result instead of memorizing separate extraction functions. A matrix stores the homogeneous coefficient draws, and a list accommodates the different dimensions and types of diagnostics.

The optional `cores` argument sends independent draws to forked R processes on macOS and Linux. The main process samples weights and prior centers before distributing the work, preserving their order and seeded inputs. Batches avoid keeping all weight vectors in memory for very large problems. The serial path is the default and works on all platforms.

## 5. Repository files

| File or directory | Purpose |
| --- | --- |
| `DESCRIPTION` | Package name, version, author, license, description, dependencies and compilation information. |
| `NAMESPACE` | Public function exports, registered S3 methods, imports and native library registration. |
| `bbssl.Rproj` | RStudio project configuration. |
| `R/fit_bbssl.R` | Validates inputs, preprocesses data, generates perturbations, manages replicates and creates the fit object. |
| `R/optimizer.R` | Internal Laplace sampling and the interface to the optimizer. |
| `R/RcppExports.R` | R wrapper calling the registered C++ function. |
| `R/fit-class.R` | Internal S3 constructor and validator. |
| `R/methods.R` | S3 methods for printing, summarizing, extracting, predicting and plotting. |
| `src/bbssl.cpp` | Rcpp interface and native dimension validation. |
| `src/fit_core.h` | Compiled coordinate descent, weighted intercept profiling, residual updates and convergence checks. |
| `src/coordinate_solver.h` | Derivative-based one-dimensional optimization and stable prior computations. |
| `src/RcppExports.cpp` | Native function wrapper and routine registration. |
| `src/Makevars`, `src/Makevars.win` | C++ compilation configuration. |
| `man/` | R help pages used by `?fit_bbssl` and the S3 method help commands. |
| `tests/testthat/` | Tests for input validation, constructor invariants, S3 methods, numerical references, and reproducibility. |
| `vignettes/` | Reproducible worked example, simulation, plots and interpretation. |
| `.github/workflows/R-CMD-check.yaml` | Continuous integration workflow for automated package checks. |
| `benchmarks/` | Reproducible standalone C++ performance comparison and independent numerical checks. |
| `README.md`, `CONTRIBUTING.md`, `NEWS.md` | User guide, developer guide and release history. |
| `LICENSE`, `LICENSE-MIT` | MIT license information and copyright. |
| `.Rbuildignore`, `.gitignore` | Files to exclude from package builds or Git tracking. |

## 6. Interpreting and validating the results

- `beta` and `mu` contain columns corresponding to bootstrap draws. The returned quantities are back-transformed to the original predictor scale.
- `summary(fit)` calculates means, standard deviations and empirical 2.5%/97.5% quantiles of those draws. These intervals are approximate, and their calibration should be assessed by simulation.
- A selection frequency is the fraction of draws exceeding the specified absolute coefficient threshold; it is not an exact posterior probability of a latent slab indicator. The continuous jittered prior may produce small nonzero coefficients for inactive predictors.
- `predict(fit, newdata)` returns fitted conditional-mean draws. Predictive observation intervals would additionally require Gaussian residual noise.
- Convergence means that the maximum coefficient change falls below `tol * (1 + max(abs(beta)))` on the internal scale, before back-transformation. A flag of `FALSE` means the sweep limit was reached. Revisit convergence and settings rather than assuming such draws are reliable.

The standalone C++ benchmark evaluates only the coordinate solver. The standalone full numerical core also passed independent coordinate-objective and weighted-intercept checks. Version 0.1.2 passed installation, tests, examples and vignette rendering on macOS with R 4.6.1; the remaining documentation warnings and obsolete C++ standard note are addressed in version 0.1.3. See [validation notes](validation.md) for the recorded results and reproduction commands.
