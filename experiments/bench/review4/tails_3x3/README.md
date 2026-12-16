# 3 x 3 tables: updated tails against direct sums

The closed form of 3 x 3 tables (`pair2` in `core/exactcounts/rxc.hpp`) needs
two hypergeometric tails for each value of the loops. Since 16 December 2026,
each tail is updated from the last one (`tail_update.hpp`), as for 2 x 3
tables. Before, the two tails were summed again each time
(`tail_method_option = TailMethod::Direct` still does it).

- `time_3x3.cpp`: times the two methods on the same tables (equal samples, the
  draw of median X^2 of 9; one run per table).
- `times.txt`: the result.

To run: `clang++ -std=c++17 -O3 -I ../../../../core time_3x3.cpp -o t33 && ./t33 524288`.
