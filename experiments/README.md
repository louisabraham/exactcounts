# Experiments

`bench/` runs every test of the package and the exact tool in use today
under one protocol (see the docstring of `bench/tools.py`):

| Script | Result | Paper |
|---|---|---|
| `bench/correctness.py` | `results/correctness.json`: every test against full enumeration in exact arithmetic | Table 3 |
| `bench/frontier.py` | `results/frontier.jsonl` (every point: time and p-values of each case), `results/frontier_max_n_1s.json`, `results/frontier_max_n_10s.json` (`--budget 1`, `--budget 10`) | Figures 1 and 3, Table 4 |
| `bench/isospec/compare.py` | `bench/isospec/results.json`: listing of the most probable outcomes, against IsoSpec and the greedy listing | Section 4.3 |
| `bench/fft_binning/run.py` | `bench/fft_binning/results/`: binning with direct sums against binning with the FFT, and against Monte Carlo; `report.md` | Section 3.4 |

The existing tools: ExactMultinom (R), `fisher.test`, `wilcox.test(exact =
TRUE)` or coin (the faster one), KSgeneral (R), `ks.test(exact = TRUE)`, SciPy's `barnard_exact`. The
R packages are found in `R_LIBS_USER`, or in `experiments/_rlib` (not in git).
`frontier.py` skips the points already in `frontier.jsonl`, so it can stop and
restart.
