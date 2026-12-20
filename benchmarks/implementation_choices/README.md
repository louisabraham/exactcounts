# Implementation choices: three measurements

1. The direct sum of the tail P(T >= t), in one pass: cost of the updates of the tails, of the sums of a tail from its end, and of a small p.
2. The merging of partial tables in the method for r x c tables.
3. The Mann-Whitney test: the drop of the improbable states, and the number of levels from which the dynamic programming is used.

## Run

```sh
python3 run.py          # all: about 13 min on an Apple M4 Max, 3 drivers at a time
python3 run.py tails    # measurement 1 only: about 4 min
python3 analyze.py      # results/summary.md (all tables), results/summary.json
python3 ../../paper/scripts/implementation_choices.py   # paper/generated/numbers_implementation_choices.tex
```

`python3 run.py PREFIX` runs only the outputs whose name starts with PREFIX (for example `tails`, `merge`, `ranks_choice`).

## Files

- `make_counted.py`: writes `build/exactcounts`, a copy of the core headers with counters (text replacements; it stops if the core has changed). The core is not changed.
- `tails.cpp`, `merge.cpp`, `ranks.cpp`: one driver per measurement. `tails.cpp` computes each p-value two times: with the updates of the tails (the default, `TailMethod::Update`) and with each tail summed again from its end (`TailMethod::Direct`). Targets: p near 0.5, 1e-3, 1e-8 and 1e-20; n from 1e3 to 1e7 (half decades), until a pass takes more than 5 s. The first two are built two times: with the core headers (times, p-values) and with the counted copy (counts). `ranks.cpp` needs no counted copy: the core gives its numbers of states and of operations.
- `results/*.jsonl`: raw data, one line per case. `results/summary.md`: all the tables.

Checks: the updates and the direct sums give the same p (largest relative difference 2.2e-13); the counted copy gives the same p as the core on the 532 tables of measurement 2. Other programs used the machine during the runs (load 9 to 31 on 16 cores), so the times have some noise; the counts do not.

## Results

**1. Direct sum of the tail** (17 December 2026: one pass for every p; multinomial tests with k = 3 and 4 by the rows, 2 x 3 tables; 4 series each, 138 to 144 cases).

- Update steps per row: median 4.2 for k = 3 and k = 4 (3.5 to 5.2), 4.0 for 2 x 3 tables (2.3 to 4.3). The number does not grow with n.
- Tails summed again from their end: at the start of each pass (first: 575, 826 and 300 sums for k = 3, k = 4 and 2 x 3), and because of the bound of the rounding error (error: 71, 112711 and 70 sums; 0.08 per 1000 rows for k = 4). None for the other reasons (a jump, the end of the support, a tail below 1e-270), except one for 2 x 3 tables. The loops go up and down in turn, so a tail is not summed again at the start of each loop; the error bound then asks for a new sum after many steps, when the tail has fallen far below its largest value. These sums are 5 % of the terms for k = 4 (3.2e8 terms against 6.3e9 update steps).
- Fitted exponent of n, p near 1e-8, n = 1e4 to 1e7 (median of the series): time 0.49 (k = 3), 1.00 (k = 4), 0.47 (2 x 3); terms 0.50, 1.00, 0.51; rows 0.50, 1.00, 0.50. The proof gives 1/2, 1 and 1/2. With each tail summed again from its end: time 0.96, 1.44 (n up to 3.2e5), 0.97; terms 1.00, 1.50, 1.00.
- A small p against p near 0.5, same n (median over n and the series): the time is 2.8 times larger for k = 3, 18.5 for k = 4 and 3.4 for 2 x 3. The number of rows is 5.1, 19.1 and 5.1 times larger. The rows follow the square of the radius of {T < t}, the chi-square quantile of p: (q(1e-8) / q(0.5))^((k-2)/2) = 5.2, 19.2 and 5.2. The bound of the proof, ((1 + log 1/p) / (1 + log 2))^((k-2)/2), gives 3.4, 12.2 and 3.4: the same growth with log(1/p), with another constant. For k = 3 and 2 x 3 tables the time grows less than the rows (not measured: probably the parts of a pass that do not depend on the number of rows, such as the set-up and the first sums).
- Time per row at p near 1e-8: about 105 ns (k = 3), 50 ns (k = 4), 170 to 220 ns (2 x 3 tables).

Before 17 December 2026, a first pass summed P(T < t), and a second pass (the tail pass) summed the tail when p < 1e-3; the tail pass took 2.4 times the first pass for k = 3 and 1.8 to 2.0 times for k = 4. Before 16 December 2026, the updates used one double: a new sum was then necessary every 100 to 400 steps.

**2. Merging.** Unequal margins and X^2: nothing is merged (1.00 to 1.02 pairs per entry from N = 192). Equal row totals and equal column totals: X^2 takes few values (it is a constant times a sum of squares of integers), and 2 to 149 pairs are merged into one entry for N >= 192 (the most for 3 x 6 at N = 768).

**3. Mann-Whitney test.** The dynamic programming makes one pass over the levels. Two prunings: a state is removed when all its completions are in the tail, or none is; and the states of probability below 1e-33 are dropped. The drop has no effect up to N = 200. Above, the exponent of N of the operations is 3.5 to 3.7 with the drop and 4.0 without it (N = 200 to 1000), then 2.9 to 3.2 (N = 1000 to 3000).

The listing is used for at most 6 levels: on 432 tables (276 published), the time is on average 1.07 times that of the better method (1.08 for a limit of 5 levels, 1.12 for 7), and at most 4.4 times (a test of 50 microseconds).

Before 17 December 2026, two passes were joined in the middle, and a cost model chose the method. The largest N in 1 s was the same within 9 %, and the largest N in 10 s was up to 19 % larger.
