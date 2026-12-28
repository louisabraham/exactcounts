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
python3 scripts/make_all.py   # figures/*.pdf and generated/* (about 1 min)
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
| `scripts/benchmark.py` | `figures/fig_scaling.pdf`, `generated/table_correctness.tex`, `table_frontier.tex`, `table_exponents.tex`, `numbers_benchmark.tex` (Section 5, Appendix C) | `benchmarks/results/` (with `frontier_errors.json`, written by `benchmarks/frontier_errors.py`: the errors of the existing tools), `benchmarks/operation_counts/results/exponents.csv` |
| `scripts/review.py` | `figures/fig_hero.pdf`, `fig_outcomes.pdf`, `fig_times.pdf`, `fig_pvalues.pdf`, `fig_errsize.pdf`, `fig_ordering.pdf`, `fig_trend.pdf`, `generated/table_twoway.tex`, `table_bounds.tex`, `numbers_review.tex` (review paper only: the methods paper does not use the dataset of published tests) | `data/published_tests/published_tests.json`, `benchmarks/results/frontier_max_n_10s.json` |
| `scripts/unconditional.py` | `generated/table_unconditional.tex`, `numbers_unconditional.tex` (Section 4.3) | `benchmarks/unconditional/results.jsonl` |
| `scripts/implementation_choices.py` | `generated/numbers_implementation_choices.tex` (Sections 2.5, 3.1, 3.3, 3.4, 4.1) | `benchmarks/implementation_choices/results/`, `benchmarks/most_probable_outcomes/results.json` |
| `scripts/operation_counts.py` | `generated/numbers_operation_counts.tex` (Appendix C: operations divided by the bounds) | `benchmarks/operation_counts/results/ratios.json` (written by `analyze.py` there) |
| `scripts/dynamic_programming.py` | `generated/numbers_dynamic_programming.tex` (Sections 3.4 and 4.2: value lists, Watson, $X^2$ with equal probabilities; Section 5.1: checks of the protocol) | `benchmarks/dynamic_programming/results/` |
| `scripts/table_bounds.py` | `figures/fig_tbounds.pdf`, `generated/numbers_table_bounds.tex` (Section 4.2: evaluation of the certified bounds of tables) | `benchmarks/table_bounds/results/` |
| `scripts/small_p.py` | `generated/table_small_p.tex`, `numbers_small_p.tex` (Sections 4.1, 5.3 and 5.4: small p-values against exact enumeration) | `benchmarks/small_p/results/` |
| `scripts/fisher_exponents.py` | `generated/numbers_fisher_exponents.tex` (abstract and Section 5.2: fitted exponents of the time of `fisher.test` for many r x c shapes, and their growth with (r-1)(c-1)) | `benchmarks/fisher_exponents/results/points.jsonl`, `benchmarks/results/frontier.jsonl`, `frontier_errors.json` |
| `scripts/tables_mitm.py` | `generated/numbers_tables_mitm.tex` (Section 3.1: the last-level bypass against meet in the middle for $2 \times 4$ and $2 \times 5$ tables; Section 3.3: meet in the middle for tables with and without the bounds that prune the lists) | `benchmarks/tables_mitm/results/summary.json` (written by `analyze.py` there) |
| `scripts/join_inside.py` | `generated/numbers_join_inside.tex` (Section 3.3: the join between two columns against the join inside the middle column) | `benchmarks/join_inside/results/summary.json` (written by `analyze.py` there) |

`figures/fig_dpmitm.pdf` is a copy of
`benchmarks/operation_counts/figures/fig_dpmitm_scaling.pdf` (written by
`analyze.py` of that folder).

Do not edit `generated/`: change the script and run it again.

`scripts/make_arxiv.py` builds the arXiv source of the methods paper in `arxiv/`
(not tracked): `methods.tex` and `preamble.tex` without comments, `methods.bbl`, and
only the figures and generated files that the paper uses. It compiles the folder as
arXiv does (pdflatex, no BibTeX) and writes `arxiv/methods-arxiv.tar.gz`.
