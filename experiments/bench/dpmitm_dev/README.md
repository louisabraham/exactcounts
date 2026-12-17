# Cost of the DP + meet-in-the-middle methods against n

Empirical study of the methods of exactcounts that have no proved cost
(paper: Table `tab:map`, Section `sec:both`, Remark `rem:conj`):

- 2 x k tables, k >= 4 (`table_2xk` -> `table_rxc`, `core/exactcounts/rxc.hpp`),
- r x c tables (`table_rxc`),
- rank sum with ties, two-sided (`core/exactcounts/ranks.hpp`: MITM listing for at most 6 levels, DP on (count, rank sum) for more).

Tables: statistics `prob` (Fisher-Freeman-Halton) and `chisq` (Pearson X^2).
Levels: p near 0.5 (the case of `experiments/bench/tools.py`: of 9 null draws, the median statistic), and p near 1e-3 and 1e-8 (see `run.py`: scaled deviation for the tables, location shift for the rank sum; the p-value obtained is recorded).

## Files

- `driver.cpp`: C++ driver. It includes the headers of `core/` with `-DRXC_TRACE` (a compile-time flag of `rxc.hpp` that prints the sizes of the stages and lists to stderr; the default build does not define it and the results do not change). For the rank test, the core gives the counts of the dynamic programming, and the driver has a copy of `RankSum::mass` with counters; the driver output `count_work` equals the `work` of the package (check in the data).
- `run.py`: the series (n doubled from 32 or 64 while a call takes at most about 20 s), one process per call, one thread per call, 8 calls in parallel. `--psweep`: cost against the level at a fixed n.
- `analyze.py`: fits, `results/summary.md`, `results/exponents.csv`, figures.
- `results/series.jsonl`, `results/psweep.jsonl`: raw data (one line per call: p, time, counts per stage, the case for n <= 4096).
- `figures/fig_dpmitm_scaling.pdf`, `figures/fig_dpmitm_level.pdf`.
- `paragraph.tex`: draft paragraph for the paper.

## Rerun

```sh
cd experiments/bench/dpmitm_dev
c++ -O3 -std=c++17 -DRXC_TRACE -I ../../../core driver.cpp -o driver
python3 run.py --jobs 8          # about 6 min on an Apple M4 Max (8 calls in parallel)
python3 run.py --jobs 8 --psweep # about 1 min
python3 analyze.py
```

`run.py` skips the points that are already in `results/*.jsonl`; delete these files to start again.

## Main results (see results/summary.md)

- 2 x k: list entries grow as n^{ceil(k/2)/2} (k = 4, 5, 6, 8, 10: 1.05-1.10, 1.48-1.51, 1.53-1.56, 2.03-2.13, 2.38-2.50; at p near 0.5 and 1e-3), for both statistics. 2 x 10 at p = 1e-3 and 1e-8: 2.6-3.0, on short ranges (n <= 2048, 2 to 4 points). Time exponents are the same or slightly larger (cache). At a fixed n, the work grows as log(e/p)^{1.5} (2 x 6) and log(e/p)^{1.7} (2 x 8): cost about (n log(e/p))^{ceil(k/2)/2}.
- r x c: list entries follow (r-1) ceil(c/2)/2 (3x4: 2.0-2.2; 3x5: 2.9-3.1; 4x4: 2.9-3.0; 4x5: 4.6-5.2 on 64-512), well below (r-1)(c-1)/2. 3x3: lists of one stage (n^1), time n^1.85-2.0 (closed form per entry). The transitions of the network grow at most as fast as the lists. 3 x 4, prob, n = 32768: the discovery makes 7.3e7 transitions in stage 1 and the call stops at the memory limit (1e8 transitions) after 130 s with a bound, not an exact p-value.
- Rank sum, MITM (k = 3, 5): searches n^1.04 and n^1.73-1.94 (conjecture (n log n)^{ceil(k/2)/2} log n: local slope about 1.8 for k = 5 at n near 5000). Smaller p: fewer searches.
- Rank sum, DP (k >= 7): states n^2.3-2.6, multiply-adds n^3.0-3.5, time n^3.1-3.5 for n up to 2048-4096 (the drop of the improbable states starts to act at n near 200); independent of p. The exponent of the multiply-adds falls with n: 2.9 to 3.2 for n from 1000 to 3000 (`../review4`).
