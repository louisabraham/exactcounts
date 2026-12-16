# Paper

"Computing p-values for count data: fast exact algorithms and a review of
current practice" (`main.tex`, `refs.bib`).

```
python3 scripts/make_all.py   # figures/*.pdf and generated/* (about 15 s)
latexmk -pdf main.tex
```

| Script | Writes | From |
|---|---|---|
| `scripts/fig_methods.py` | `figures/fig_rows_plane.pdf`, `fig_rows_tree.pdf`, `fig_independence.pdf`, `fig_mitm.pdf`, `fig_dp.pdf` (Sections 2 and 3) | nothing (small examples) |
| `scripts/bench_figures.py` | `figures/fig_scaling.pdf`, `generated/table_correctness.tex`, `table_frontier.tex`, `numbers_bench.tex` (Section 5) | `experiments/bench/results/` |
| `scripts/review.py` | `figures/fig_hero.pdf`, `fig_outcomes.pdf`, `fig_times.pdf`, `fig_pvalues.pdf`, `fig_errsize.pdf`, `fig_ordering.pdf`, `fig_trend.pdf`, `generated/table_twoway.tex`, `table_bounds.tex`, `numbers_review.tex` (Figure 1, Sections 5 and 8) | `data/published_tests/published_tests.json`, `experiments/bench/results/frontier_max_n_10s.json` |
| `scripts/ablation.py` | `generated/table_ablation.tex`, `numbers_ablation.tex` (Section 4.5) | `experiments/bench/unconditional_ablation/results.jsonl` |
| `scripts/review4_numbers.py` | `generated/numbers_review4.tex` (Sections 3 and 4) | `experiments/bench/review4/results/` |

`figures/fig_dpmitm.pdf` is a copy of
`experiments/bench/dpmitm_dev/figures/fig_dpmitm_scaling.pdf` (written by
`analyze.py` of that folder).

Do not edit `generated/`: change the script and run it again. `PLAN.md` is the
design of the paper (thesis, reader questions, experiments, figures).
