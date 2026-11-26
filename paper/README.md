# Paper

"Computing p-values for count data: fast exact algorithms and a review of
current practice" (`main.tex`, `refs.bib`).

```
python3 scripts/make_all.py   # figures/*.pdf and generated/* (about 15 s)
latexmk -pdf main.tex
```

| Script | Writes | From |
|---|---|---|
| `scripts/fig_methods.py` | `figures/fig_methods.pdf` (Figure 2) | the package |
| `scripts/bench_figures.py` | `figures/fig_scaling.pdf`, `generated/table_correctness.tex`, `table_frontier.tex`, `numbers_bench.tex` | `experiments/bench/results/` |
| `scripts/review.py` | `figures/fig_hero.pdf`, `fig_pvalues.pdf`, `fig_times.pdf`, `generated/numbers_review.tex` | `data/published_tests/published_tests.json`, `experiments/bench/results/frontier_max_n_10s.json` (Figure 1) |

Do not edit `generated/`: change the script and run it again. `PLAN.md` is the
design of the paper (thesis, reader questions, experiments, figures).
