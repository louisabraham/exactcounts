# Benchmarks

The measurements of the methods paper (`paper/methods.tex`). Each folder has
the scripts that run the measurement, a `results/` folder with the stored
results, and a README. The script of `paper/scripts/` with the same name reads
the results and writes the figures, tables and numbers of the paper
(`python3 paper/scripts/make_all.py` runs all of them).

## The protocol (Section 5)

The files at the top of this folder run every test of our implementation and
the existing exact tool under one protocol (see the docstring of `tools.py`):

| Script | Result | Paper |
|---|---|---|
| `correctness.py` | `results/correctness.json`: every test against full enumeration in exact arithmetic | Section 5.1 |
| `frontier.py` | `results/frontier.jsonl` (every point: time and p-values of each case), `results/frontier_max_n_1s.json`, `results/frontier_max_n_10s.json` (`--budget 1`, `--budget 10`) | Sections 5.2 and 5.3, Appendix C |
| `frontier_errors.py` | `results/frontier_errors.json`: the errors of the existing tools | Section 5.3 |

The existing tools: ExactMultinom (R), `fisher.test`, `wilcox.test(exact =
TRUE)` or coin (the faster one), KSgeneral (R), `ks.test(exact = TRUE)`, SciPy's
`barnard_exact`. The R packages are found in `R_LIBS_USER`, or in
`benchmarks/_rlib` (not in git). `frontier.py` skips the points already in
`frontier.jsonl`, so it can stop and start again; a point that failed
with a shorter call limit (the search for 1 s stops a call after 10 s, the search for 10 s after 15 s)
is computed again.

## The other measurements

In the order of the paper:

| Folder | What it measures | Paper |
|---|---|---|
| `implementation_choices/` | the direct sums of the tails in one pass; the merge of partial tables; the Mann-Whitney test (the states left out, and the number of levels from which dynamic programming is used) | Sections 2.5, 3.1, 3.3, 3.4, 4.1 |
| `most_probable_outcomes/` | the listing of the most probable outcomes, against IsoSpec and the greedy listing | Section 2.5 |
| `tables_mitm/` | the last-level bypass against meet in the middle for 2 x 4 and 2 x 5 tables; meet in the middle for tables with and without the bounds that prune the lists | Sections 3.1 and 3.3 |
| `join_inside/` | meet in the middle for tables: the join between two columns against the join inside the middle column (5 x 5 and 4 x 5 tables) | Section 3.3 |
| `dynamic_programming/` | value lists, the Watson test, X² with equal probabilities; two checks of the timing protocol | Sections 3.4, 4.2, 5.1 |
| `binning/` | binning with direct sums or with the FFT, and against Monte Carlo | Section 4.2 |
| `table_bounds/` | the certified bounds of tables: coverage, width, decisions. `note/`: the bounds of the rounding errors of each step (cited in Appendix A.8) | Section 4.2 |
| `unconditional/` | Barnard's test: our sum and our search of the maximum, against SciPy | Section 4.3 |
| `small_p/` | small p-values: time and relative error against exact enumeration | Sections 4.1, 5.3, 5.4 |
| `fisher_exponents/` | the growth of the time of `fisher.test` for many r x c shapes | Section 5.2 |
| `operation_counts/` | the operations of meet in the middle and of dynamic programming, divided by the proved bounds | Appendix C |
