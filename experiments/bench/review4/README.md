# Three measurements for the fourth review

1. The direct sum of the tail (small p-values): cost of the updates and of the new sums.
2. The merging of partial tables in the method for r x c tables.
3. The Mann-Whitney test with many levels: the join, the drop of small states, the cost model.

## Run

```sh
python3 run.py          # about 13 min on an Apple M4 Max, 3 drivers at a time
python3 analyze.py      # results/summary.md (all tables), results/summary.json
python3 ../../../paper/scripts/review4_numbers.py   # paper/generated/numbers_review4.tex
```

`python3 run.py PREFIX` runs only the outputs whose name starts with PREFIX (for example `tails`, `merge`, `ranks_model`).

## Files

- `make_counted.py`: writes `build/exactcounts`, a copy of the core headers with counters (text replacements; it stops if the core has changed). The core is not changed.
- `tails.cpp`, `merge.cpp`, `ranks.cpp`: one driver per measurement. Each is built two times: with the core headers (times, p-values) and with the counted copy (counts).
- `results/*.jsonl`: raw data, one line per case. `results/summary.md`: all the tables.

Checks: the updates and the direct sums give the same p (largest relative difference 5.5e-14); the counted copy gives the same p as the core on the 532 tables of measurement 2. Other programs used the machine during the runs (load 9 to 31 on 16 cores), so the times have some noise; the counts do not.

## Results

**1. Tail pass.** There are 4 to 5 update steps per row, for every n. The updates use pairs of doubles (`tail_update.hpp`). The bound of the rounding error never asks for a new sum: a tail is summed from its end only at the start of a loop and at its turn. The times grow as n^0.51 (k = 3), n^0.99 (k = 4) and n^0.47 (2 x 3 tables), as the rows (0.50, 1.00 and 0.50). The tail pass takes 2.4 times the first pass for k = 3 and 1.8 to 2.0 times for k = 4, for every n.

Before 16 December 2026, the updates used one double. A new sum was then necessary every 100 to 400 steps because of the error bound; these sums took half of the time at n = 3e5 (k = 3), and the fitted exponents were 0.68 (k = 3) and 1.15 (k = 4). The two versions have the same speed near n = 1e5; below, the old one was faster (k = 3, n = 1000: 5.8 against 11.3 microseconds), above, the new one (n = 1e7: 2.7 against 1.1 ms).

**2. Merging.** Unequal margins and X^2: nothing is merged (1.00 to 1.02 pairs per entry from N = 192). Equal row totals and equal column totals: X^2 takes few values (it is a constant times a sum of squares of integers), and 2 to 149 pairs are merged into one entry for N >= 192 (the most for 3 x 6 at N = 768).

**3. Rank test.** The join divides the work by 1.8 to 3.2 (N >= 200). The drop removes at most 5 % of the states up to N = 200; above, it changes the exponent of N of the work from 4.0 to 3.3 (N = 200 to 1000) and 2.6 to 2.9 (N >= 1000).
