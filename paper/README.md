# Paper

Two companion papers, built from the same preamble, bibliography, figures and
generated numbers:

- `methods.tex`: "Fast exact p-values for tests on counts" (the algorithms,
  their proofs and the benchmarks);
- `review.tex`: "Approximate p-values hurt published results; exact ones are fast
  enough" (the dataset and what it shows).

The methods paper stands alone: it uses no result of the dataset of published
tests, and does not cite the review paper. The review paper uses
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
| `scripts/bench_figures.py` | `figures/fig_scaling.pdf`, `generated/table_correctness.tex`, `table_frontier.tex`, `table_exponents.tex`, `numbers_bench.tex` (Section 5, Appendix C) | `experiments/bench/results/` (with `frontier_errors.json`, written by `experiments/bench/frontier_errors.py`: the errors of the existing tools), `experiments/bench/dpmitm_dev/results/exponents.csv` |
| `scripts/review.py` | `figures/fig_hero.pdf`, `fig_outcomes.pdf`, `fig_times.pdf`, `fig_pvalues.pdf`, `fig_errsize.pdf`, `fig_ordering.pdf`, `fig_trend.pdf`, `generated/table_twoway.tex`, `table_bounds.tex`, `numbers_review.tex` (review paper only: the methods paper does not use the dataset of published tests) | `data/published_tests/published_tests.json`, `experiments/bench/results/frontier_max_n_10s.json` |
| `scripts/ablation.py` | `generated/table_ablation.tex`, `numbers_ablation.tex` (Section 4.5) | `experiments/bench/unconditional_ablation/results.jsonl` |
| `scripts/review4_numbers.py` | `generated/numbers_review4.tex` (Sections 3 and 4) | `experiments/bench/review4/results/` |
| `scripts/dpmitm_numbers.py` | `generated/numbers_dpmitm.tex` (Section 3: operations divided by the bounds) | `experiments/bench/dpmitm_dev/results/ratios.json` (written by `analyze.py` there) |
| `scripts/section3_numbers.py` | `generated/numbers_dp.tex` (Section 3.4: exact lists, Watson, $X^2$ with equal probabilities; Section 5.1: checks of the protocol) | `experiments/bench/section3_numbers/results/` |
| `scripts/table_bounds_eval.py` | `figures/fig_tbounds.pdf`, `generated/numbers_tbounds.tex` (Section 4.4: evaluation of the certified bounds of tables) | `experiments/bench/table_bounds/results/` |
| `scripts/small_p_numbers.py` | `generated/table_smallp.tex`, `numbers_smallp.tex` (Sections 4.1 and 5: small p-values against exact enumeration) | `experiments/bench/small_p/results/` |
| `scripts/fisher_exponents_numbers.py` | `generated/numbers_fisherexp.tex` (Section 5.2: fitted exponents of the time of `fisher.test` for many r x c shapes, and their growth with (r-1)(c-1)) | `experiments/bench/fisher_exponents/results/points.jsonl`, `experiments/bench/results/frontier.jsonl`, `frontier_errors.json` |
| `scripts/review5_tables_numbers.py` | `generated/numbers_review5tables.tex` (Section 3.1: the last-level bypass against meet in the middle for $2 \times 4$ and $2 \times 5$ tables; Section 3.3: meet in the middle for tables with and without the bounds that prune the lists) | `experiments/bench/review5_tables/results/summary.json` (written by `analyze.py` there) |

`figures/fig_dpmitm.pdf` is a copy of
`experiments/bench/dpmitm_dev/figures/fig_dpmitm_scaling.pdf` (written by
`analyze.py` of that folder).

Do not edit `generated/`: change the script and run it again.

`scripts/make_arxiv.py` builds the arXiv source of the methods paper in `arxiv/`
(not tracked): `methods.tex` and `preamble.tex` without comments, `methods.bbl`, and
only the figures and generated files that the paper uses. It compiles the folder as
arXiv does (pdflatex, no BibTeX) and writes `arxiv/methods-arxiv.tar.gz`.
