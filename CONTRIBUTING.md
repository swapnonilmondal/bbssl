# Contributing to bbssl

## Set up the development environment

Open `bbssl.Rproj` in RStudio or start R from the repository root. Install the R development dependencies with:

```r
install.packages(c("Rcpp", "devtools", "roxygen2", "testthat"))
```

A source installation needs a C++ compiler. On macOS, the Xcode Command Line Tools provide a compiler; on Windows, use the Rtools version for your R release.

The package maintainer is Swapnonil Mondal. The maintainer contact email is listed in `DESCRIPTION`.

## Development workflow

1. Make the change in the relevant `R/` or `src/` file. Public functions have Roxygen comments immediately above their definitions.
2. If you change the signature of an exported native function, regenerate the Rcpp bindings using `Rcpp::compileAttributes()`.
3. If you change the public R interface or Roxygen documentation, regenerate help pages with `devtools::document()`. Keep the namespace exports and native registration consistent with the implementation.
4. Install or load the package, then run the existing tests and package checks.

```r
Rcpp::compileAttributes()
devtools::document()
devtools::load_all()
devtools::test()
devtools::check()
```

For command-line checks, from the directory containing the `bbssl` package folder:

```sh
R CMD build bbssl
R CMD check bbssl_0.1.1.tar.gz
```

The GitHub Actions workflow runs package checks on macOS, Linux and Windows after pushes to `main` or `master` and on pull requests. Local checks help identify issues before a commit is pushed. The existing test suite covers basic output shapes, seeded reproducibility and input validation. For new functionality, add focused tests that demonstrate the expected behavior.

Keep the R interface simple, use clear names and explain decisions in comments, especially optimization and numerical stability. Include descriptive commit messages, for example `Replace grid search with derivative-based solver` or `Clarify coefficient draw dimensions in documentation`.

## Updating an existing GitHub repository

Use the existing clone of `https://github.com/swapnonilmondal/bbssl`, so its commit history is retained. Start with a clean working tree (`git status`), pull the current branch, and copy the contents of the extracted package folder into that clone. Review the changes before committing:

```sh
git status
git diff
git add -A
git commit -m "Optimize BB-SSL fitting and expand documentation"
git push origin main
```

The archive contains source files and does not contain a Git history. Do not initialize a replacement repository or force-push over the existing history.

See [the implementation guide](docs/implementation.md) for the objective and code structure and [benchmark instructions](benchmarks/README.md) for performance measurements.
