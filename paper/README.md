# Paper

Two companion papers, built from the same preamble, bibliography, figures and
generated numbers:

- `methods.tex`: "Fast exact p-values for tests on counts" (the algorithms,
  their proofs and the benchmarks);
- `review.tex`: "Approximate p-values in published tests on counts: a review of
  the published tests" (the dataset and what it shows).

The methods paper stands alone: it uses no result of the dataset of published
tests, and cites the review paper once, in its introduction. The review paper uses
the methods. Neither refers to a section of the other, so each one builds on its own:

```
python3 scripts/make_all.py   # figures/*.pdf and generated/* (about 15 s)
latexmk -pdf methods.tex && latexmk -pdf review.tex
```

Until 2026-12-17 the two were one paper, `main.tex` (in the git history, last
version in commit 3dd47e3). The split moved its text without change, except the
abstracts, the contributions, the limits and the use of AI.
`scripts/split_check.py` checks that no sentence or table row of the old paper
is lost: `python3 scripts/split_check.py OLD_main.tex methods.tex review.tex`.

| Script | Writes | From |
|---|---|---|
| `scripts/fig_methods.py` | `figures/fig_rows_plane.pdf`, `fig_rows_tree.pdf`, `fig_independence.pdf`, `fig_mitm.pdf`, `fig_dp.pdf` (Sections 2 and 3) | nothing (small examples) |
| `scripts/bench_figures.py` | `figures/fig_scaling.pdf`, `generated/table_correctness.tex`, `table_frontier.tex`, `numbers_bench.tex` (Section 5) | `experiments/bench/results/` |
| `scripts/review.py` | `figures/fig_hero.pdf`, `fig_outcomes.pdf`, `fig_times.pdf`, `fig_pvalues.pdf`, `fig_errsize.pdf`, `fig_ordering.pdf`, `fig_trend.pdf`, `generated/table_twoway.tex`, `table_bounds.tex`, `numbers_review.tex` (review paper only: the methods paper does not use the dataset of published tests) | `data/published_tests/published_tests.json`, `experiments/bench/results/frontier_max_n_10s.json` |
| `scripts/ablation.py` | `generated/table_ablation.tex`, `numbers_ablation.tex` (Section 4.5) | `experiments/bench/unconditional_ablation/results.jsonl` |
| `scripts/review4_numbers.py` | `generated/numbers_review4.tex` (Sections 3 and 4) | `experiments/bench/review4/results/` |

`figures/fig_dpmitm.pdf` is a copy of
`experiments/bench/dpmitm_dev/figures/fig_dpmitm_scaling.pdf` (written by
`analyze.py` of that folder).

Do not edit `generated/`: change the script and run it again. `PLAN.md` is the
design of the paper (thesis, reader questions, experiments, figures).
