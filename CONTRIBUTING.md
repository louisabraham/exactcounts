# Contributing to exactcounts

Bug reports, questions and pull requests are welcome at
https://github.com/louisabraham/exactcounts/issues. For a wrong or slow
result, give the counts, the probabilities or the table, the statistic, and
the package (Python `exactcounts` or R `ExactCounts`) with its version.

## Layout

- `core/exactcounts/*.hpp`: the C++17 library, header-only (one header per
  family of tests). `core/tests/*.cpp`: its tests.
- `python/`: the Python package (nanobind bindings in `python/src/ext/`,
  the package in `python/src/exactcounts/`, tests in `python/tests/`).
- `R/ExactCounts/`: the R package (roxygen2, testthat).
- `web/`: the web page (the core in WebAssembly).
- `tools/sync_core.sh`: copies the headers, and the reference cases that both
  packages test, into the two packages.
- `benchmarks/`: the measurements of the methods paper, one folder per subject
  (`benchmarks/README.md`).
- `paper/`: the papers; `paper/scripts/` has one script per folder of
  `benchmarks/`.

## After a change

1. Copy the core into the packages: `tools/sync_core.sh`.
2. Run the C++ tests (each one: `c++ -O2 -std=c++17 -pthread -I core
   core/tests/<name>.cpp -o /tmp/<name> && /tmp/<name>`).
3. Run the Python tests in a virtual environment:
   ```
   python3 -m venv .venv
   .venv/bin/pip install "./python[test]"
   .venv/bin/python -m pytest -q python/tests
   ```
4. Run the R tests: `Rscript -e 'testthat::test_local("R/ExactCounts")'`.
   After a change of a roxygen comment: `Rscript -e
   'roxygen2::roxygenise("R/ExactCounts")'`. Before a release:
   `R CMD build R/ExactCounts && R CMD check --as-cran ExactCounts_*.tar.gz`.
5. When a result changes on purpose, write the reference cases again:
   `python tools/make_reference_cases.py`, then `tools/sync_core.sh`.

## Rules of the interface

- Every test takes counts (integers >= 0), with one rule in both languages.
- Every test has `max_seconds` (default 60): exact if the computation ends in
  time, otherwise certified bounds or a clear error.
- The names of the methods are those of the paper (`"bypass"`, `"mitm"`,
  `"dp"`, `"fourier"`, `"chernoff"`).
- A renamed function or option keeps a deprecated alias, with a warning, for
  one version.

The maintainer answers issues on a best-effort basis.
