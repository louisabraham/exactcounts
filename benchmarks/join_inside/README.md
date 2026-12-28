# Tables: the join between two columns against the join inside the middle column

One measurement for `paper/methods.tex`, Section 3.3 (after Theorem `thm:dpmitm`, paragraph
"A join inside the middle column").

For an odd number of columns c, meet in the middle can join inside the middle column: the forward side
also fills the first floor(r/2) cells of that column, the backward side the other cells. This lowers the
exponent of the bound (Theorem `thm:dpmitm`, Proposition `prop:dpgen`(c)): for 5 x 5 tables, N^5.5 in place
of N^6. Our implementation joins between two columns. This folder measures both joins on the same tables.

`code/rxc.hpp` is an experimental copy of `core/exactcounts/rxc.hpp` (the other headers are those of
`core/exactcounts/`). Its switch `cut_mask` cuts a column into two stages (bit 4: column 3), `join_at` puts
the join, and `COUNT_MODE=1` counts partial tables in place of probabilities (the program makes and keeps the
same entries). `RADIX=1` sorts the lists with the radix sort of the core. The package does not use this copy.

Cases: 5 x 5 and 4 x 5 tables with fixed margins (equal row totals, column totals proportional to
1, 1 + 1/c, ...), drawn with the seed [r, c, N, 3]; a table is kept when twice the probability statistic
minus its expected value is within 3 % of the chi2 quantile at 0.6 (p near 0.4). 8 tables for each N
(5 x 5: N = 80 to 280; 4 x 5: N = 128, 256, 512), the first 4 of them for the larger N (5 x 5: 320, 360,
400; 4 x 5: 640, 768). Probability statistic, and G and X^2 for the first series. One run at a time, with
no other program running (a run of the join inside the column needs up to 80 GB at 5 x 5, N = 400).

## Files

- `code/rxc.hpp`, `code/driver.cpp`: the experimental copy and its driver (one call per process).
- `build.sh`: builds `./driver` from the core headers and `code/rxc.hpp`.
- `run.py`: the series (`small`, then `large`); appends to `results/runs.jsonl` (one line per run: the time,
  the time of each part, the entries made and kept by each step, the states and arrows of each stage, and
  the peak memory for the larger N).
- `analyze.py`: `results/summary.json` (read by `paper/scripts/join_inside.py`), and a table on stdout.

## Rerun

```sh
cd benchmarks/join_inside
./build.sh
python3 run.py small   # about 15 min
python3 run.py large   # about 40 min, one run at a time
python3 analyze.py
python3 ../../paper/scripts/join_inside.py
```

## Main results (2026-12-28)

Time of the join inside the middle column / time of the join between two columns (probability statistic):

- 5 x 5: 1.15 (N = 80), 1.43 (160), 1.99 (280), 2.01 (320), 1.94 (360), 1.98 (400). The entries made
  follow the theory (ratio 1.46 at N = 80, 0.61 at N = 400), but the join inside the column keeps many more
  entries: its join stage has 29 times more states at N = 280, so one entry made in 2.0 is kept, against
  one in 52 between two columns.
- 4 x 5: 2.12 (N = 128), 3.10 (256), 2.04 (512), 1.25 (640), 0.93 (768). At N = 768 the join inside the
  column is faster: between two columns, fewer entries merge at large N, and each entry costs more there
  (the lists of one state hold 614,000 entries; making an entry costs 14.1 ns, against 4.4 ns at N = 256).
- G and X^2 (5 x 5 at N <= 280, 4 x 5 at N <= 512): the join inside the column is slower in all 12 cases
  (1.03 to 3.24 times).

In 10 s, our implementation reaches N = 291 (5 x 5) and N = 491 (4 x 5) (`../results/frontier_max_n_10s.json`),
where the join between two columns is about 2 times faster.

A first run of the larger N with up to 10 calls at a time (to save time) is not kept: the load slowed the
calls between two columns by up to 36 % and the calls inside the column by 6 to 13 %, so the ratio fell to
1.49 at 5 x 5, N = 400, against 1.98 one run at a time.
