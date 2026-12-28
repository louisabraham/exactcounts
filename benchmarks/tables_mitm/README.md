# Tables: bypass or meet in the middle for 2 x 4 and 2 x 5 tables; the pruning bounds of meet in the middle

Two measurements for `paper/methods.tex`:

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
from the expected table (as `../operation_counts/run.py`). N doubles from 64 until a
call passes 10 s (part a: until one of the two methods passes 10 s), or N = 2^23.

## Files

- `driver.cpp`: the C++ driver (one call per process, one thread; built with
  `-DRXC_TRACE` for the sizes of the lists).
- `run.py`: the series; `results/pair.jsonl` (part a), `results/bounds.jsonl` (part b, and part c: settings 0 and 2 at p near 1e-8 and 1e-30, 2 x 6 and 3 x 4), `results/run.log`, `results/run_c.log`.
- `analyze.py`: `results/summary.json` (read by `paper/scripts/tables_mitm.py`),
  `results/pair_table.csv`, `results/bounds_table.csv`, and the tables on stdout
  (`results/analysis.txt`).

## Rerun

```sh
cd benchmarks/tables_mitm
c++ -O3 -std=c++17 -DRXC_TRACE -I ../../core driver.cpp -o driver
python3 run.py --part abc --jobs 4  # about 30 min with 4 calls at a time (other jobs on the machine)
python3 analyze.py > results/analysis.txt
python3 ../../paper/scripts/tables_mitm.py
```

## Main results (results/analysis.txt)

Run of 2026-12-28 (radix sort of the lists).

- 2 x 5: meet in the middle is faster than the bypass at every N (1.9 to 21 times; 12 to 21 times for N >= 4096).
- 2 x 4, probability statistic: at p near 0.5, meet in the middle is faster at every N (1.04 to 2.3 times). The
  bypass is faster from N = 2^20 at p near 1e-3 (up to 1.4 times) and from N = 2^14 at p near 1e-8 (up to 1.6 times).
- 2 x 4, X^2: at p near 0.5, meet in the middle is faster at every N from 128. The bypass is faster at N = 2^21 and
  2^22 at p near 1e-8 (up to 1.16 times), and at 2^22 and 2^23 at p near 1e-3 (up to 1.03 times).
- Meet in the middle stops at its memory limit (a bound, not the exact p) for 2 x 4 at N = 2^23 and p near 1e-8,
  and for 2 x 5 from N = 2^16 (p near 1e-8) to 2^20 (p near 0.5); the bypass then gives the exact p.
- The lower bound (early accept) changes the exponent: without it, the transitions grow as N^(2(r-1)) instead of
  N^(r-1), and the time is 1.2 to 430 times larger (median over the seeds, at each N where both settings end, p near
  0.5 and 1e-3). The upper bound (early drop) changes no count at p near 0.5 and 1e-3.
- The two methods of part a give p-values within 1e-9 up to N = 2^15, and within 2.3e-8 above.
