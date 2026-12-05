# Coordinate solver benchmark

This is the standalone benchmark used for the version 0.1.1 performance comparison. It compares the previous C++ implementation (an 81-point grid with local golden-section searches, saved here only as a benchmark baseline) with the current derivative-based solver in `src/coordinate_solver.h`. It does not need R or Rcpp.

From the package root, run the following in Terminal (a C++ compiler is required):

```sh
c++ -std=c++11 -O2 benchmarks/coordinate.cpp -o /tmp/bbssl-coordinate-benchmark
/tmp/bbssl-coordinate-benchmark
```

The program uses a fixed C++ random seed and generates 200,000 coordinate problems with curvatures between 20 and 2,000, spike rates between 5 and 500, slab rate 0.1, and varying slab probabilities. Both solvers receive the same inputs. Prior constants and derivative turning points are precomputed before timing the new solver, just as in a package fit. It reports elapsed times and the number of cases in which the new objective is higher or lower by more than `1e-8`.

The recorded run used GNU C++ with `-std=c++11 -O2`:

```text
Coordinate updates: 200000
Old grid search seconds: 0.984692
New derivative solver seconds: 0.0166197
Speedup: 59.2487
Higher objective (>1e-8): 0
Lower objective (>1e-8): 46113
Largest loss: 0
Largest gain: 2.6083e-05
```

The benchmark measures the scalar optimization kernel, excluding R, input generation, setup, and weighted residual computations. Actual timings depend on the compiler, machine, data and model parameters. It does not establish that every full package fit is 59 times faster. A full R package installation and end-to-end benchmark are still needed.
