## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## Test environments

* local macOS 27 (arm64), R 4.6.2, `R CMD check --as-cran`
* GitHub Actions (R release): ubuntu-latest, macos-latest, windows-latest
* win-builder: R-devel

## Notes

* Possibly misspelled words in DESCRIPTION: they are the names of the
  authors of the methods (Boschloo, Choulakian, Cressie, Halton, Klotz,
  Lockhart, Resin, Stephens) and of the tests (Mann, Whitney, Smirnov, Watson).
* The package uses `std::thread` only when the user sets `threads > 1` in
  `table_test()` (the default is 1). The examples and the tests use 1 thread.
* Each test has a time limit (`max_seconds`, default 60 s). The examples and
  the tests run in a few seconds.
