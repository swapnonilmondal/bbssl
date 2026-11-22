# Contributing

To work on this package, open the repository as an R project and install the
development dependencies. Before opening a pull request, run:

    devtools::test()
    devtools::check()

The GitHub Actions workflow runs the package check automatically for pushes
to main or master and for pull requests. Please include a test for any new
public behavior or bug fix.
