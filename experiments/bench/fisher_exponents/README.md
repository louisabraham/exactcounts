# Exponent of the time of fisher.test for many r x c shapes

R's `fisher.test` (the network algorithm of Mehta and Patel) has no proved cost. These runs
measure how its time grows with N, for 2 x 3 to 6 x 6 tables, with the protocol of the
benchmark (`paper/methods.tex`, Section 5.1; `../tools.py`), on a grid of N with 4 points per
doubling: N = round(2^(j/4)).

```
python3 experiments/bench/fisher_exponents/run.py --jobs 4      # about 6 min (Apple M4 Max, load 9 to 17)
python3 paper/scripts/fisher_exponents_numbers.py               # the fits and the macros \Fe...
```

- `run.py` reuses the points of `../results/frontier.jsonl` that are on the grid, and writes the
  other points to `results/points.jsonl` (one line per point: the 3 times, p-values, statuses,
  error messages, and the 1-minute load average). A run stops and restarts without loss.
- For each shape, `run.py` times again one stored point (`"recheck": true`), to compare this run
  with the stored run.
- `paper/scripts/fisher_exponents_numbers.py` fits log t on log N with the rule of
  `paper/scripts/bench_figures.py` (time at least 1 ms, N within a factor 16 of the largest N
  that works), fits the exponent against d = (r-1)(c-1), and writes
  `paper/generated/numbers_fisherexp.tex`. It prints the table of the fits.
- `results/run.log`: the output of the run.
