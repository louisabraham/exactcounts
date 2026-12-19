# Review 5: bypass or meet in the middle for 2 x 4 and 2 x 5 tables; the pruning bounds of meet in the middle

Two measurements for the review of `paper/methods.tex`:

- Part a (Section 3.1, after Proposition `prop:t23`): the last-level bypass
  (`detail_table2k::small_2xk`, which `table_2xk` uses for k <= 3) against meet in
  the middle (`table_rxc`, which `table_2xk` uses for k >= 4), on the same 2 x 4
  and 2 x 5 tables. The dispatch of `table_2xk` is not changed.
- Part b (Section 3.3, "Bounds that prune the lists"): meet in the middle for
  2 x 6, 3 x 4, 3 x 6 and 4 x 4 tables with the four settings of the dev switch
  `detail_rxc::bounds_option` of `core/exactcounts/rxc.hpp` (0 = both bounds, the
  default; 1 = no lower bound, so no early accept; 2 = no upper bound, so no early
  drop; 3 = neither).

Cases: the benchmark protocol (`../tools.py` `make_case`, seeds 0, 1, 2; median
over the 3 cases), p near 0.5, and p near 1e-3 and 1e-8 by a scaled deviation
from the expected table (as `../dpmitm_dev/run.py`). N doubles from 64 until a
call passes 10 s (part a: until one of the two methods passes 10 s), or N = 2^23.

## Files

- `driver.cpp`: the C++ driver (one call per process, one thread; built with
  `-DRXC_TRACE` for the sizes of the lists).
- `run.py`: the series; `results/pair.jsonl` (part a), `results/bounds.jsonl` (part b, and part c: settings 0 and 2 at p near 1e-8 and 1e-30, 2 x 6 and 3 x 4), `results/run.log`, `results/run_c.log`.
- `analyze.py`: `results/summary.json` (read by `paper/scripts/review5_tables_numbers.py`),
  `results/pair_table.csv`, `results/bounds_table.csv`, and the tables on stdout
  (`results/analysis.txt`).

## Rerun

```sh
cd experiments/bench/review5_tables
c++ -O3 -std=c++17 -DRXC_TRACE -I ../../../core driver.cpp -o driver
python3 run.py --part abc --jobs 4  # about 30 min with 4 calls at a time (other jobs on the machine)
python3 analyze.py > results/analysis.txt
python3 ../../../paper/scripts/review5_tables_numbers.py
```

## Main results (results/analysis.txt)

- 2 x 5: meet in the middle is faster than the bypass at every N (2.7 to 67 times; 8.5 to 40 times for N >= 4096).
- 2 x 4, probability statistic: meet in the middle is 2.4 to 9.4 times faster at every N up to 2^23.
- 2 x 4, X^2: at p near 0.5, meet in the middle is faster at every N. At p near 1e-8 the two are equal at
  N = 2^21 and the bypass is 1.14 times faster at 2^22; at p near 1e-3 the bypass is 1.14 times faster at 2^23.
  At N = 2^23 and p near 1e-8, meet in the middle stops at its memory limit (a bound, not the exact p).
- The lower bound (early accept) changes the exponent: without it, the transitions grow as N^(2(r-1)) instead of
  N^(r-1), and the time is 2 to 390 times larger. The upper bound (early drop) changes no count at p near 0.5 and 1e-3.
- The two methods of part a give p-values within 1e-9 up to N = 2^15. Above, for the probability statistic, up to
  1.2e-6: the merge step of meet in the middle, eps = 1e-13 |T_obs|, is larger than tau = 1e-7 when |T_obs| =
  sum log x_ij! is above 1e6. With eps = 1e-10 the difference falls to 6e-9 (checked on 3 tables, N = 2^20 and 2^22).
