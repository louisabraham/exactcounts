# 3 x 3 tables with updated tails (prototype)

The closed form of 3 x 3 tables (`pair2` in `core/exactcounts/rxc.hpp`) sums
two hypergeometric tails again for each value of the loops. For 2 x 3 tables,
each tail is updated from the last one (`tail_update.hpp`). This prototype does
the same for 3 x 3 tables.

- `rxc_update.patch`: the change of `rxc.hpp` (not applied to the core). The
  environment variable `UPD` turns the update on.
- `time_3x3.cpp`: times the two versions on the same tables (equal samples, the
  draw of median X^2 of 9; one run per table).
- `times.txt`: the result. Same p-values (differences below 3e-13). At
  N = 65536, the update is about 8 times faster.

To run: copy `core/` to a new folder, apply the patch there, then
`clang++ -std=c++17 -O3 -I. time_3x3.cpp -o t33 && ./t33 65536`.
