# random_pmc: the random sample of papers

## Frame

Europe PMC records with `OPEN_ACCESS:y AND HAS_FT:y`, published in 2006-2026, whose full text contains one of
"chi-square", "chi-squared", "chi square", "Fisher's exact", "Fisher exact", "Mann-Whitney", "rank-sum",
"Kolmogorov-Smirnov", "goodness of fit", "goodness-of-fit" (the query is in `draws.json`, key `frame`).
Papers with a PMC number below 1 000 000 (older deposits) are not in the frame.

## Draw

`draw_sample.py` draws PMC numbers uniformly at random in a range, with a fixed seed, asks Europe PMC which of
them are in the frame (150 numbers per query), and keeps the hits in the order of the draw. Each paper of the frame
in the range has the same chance to be drawn, so the first m hits are a simple random sample of the frame in that
range. Every query is in `draws.json` / `draws_b.json` (numbers drawn, hits).

| stratum | PMC numbers | years | seed | file | numbers drawn | hits | estimated size | papers read | sampling fraction |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A | 1 000 000 - 12 600 000 | 2006-2025 | 20261126 | `sample.csv`, `draws.json` | 7 050 | 872 | 1.43 million | 870 | 6.06 per 10 000 |
| B | 12 600 001 - 13 900 000 | 2006-2026 | 20261129 | `sample_b.csv`, `draws_b.json` | 900 | 187 | 0.27 million | 164 | 6.07 per 10 000 |

Estimated size of a stratum = hits / numbers drawn x (numbers in the range). Stratum B holds the papers of 2026 and
the last papers of 2025 (PMC numbers above 12 600 000). The two sampling fractions are almost equal, so the sample is
self-weighting: each paper has the weight 1. `paper/scripts/review.py` (function `frame`) computes these values.

Sample size: not fixed by a calculation in advance. The first draw read 400 papers of stratum A (2026-11-26); the
revision of 2026-11-29 (`../revision/BRIEF.md`) extended stratum A to 870 papers and added stratum B (164 papers). The
study was not registered in advance.

## Files

- `papers.csv`: one row per drawn paper (rank, PMC number, DOI, year, journal, field, status, number of tests,
  note, stratum). Status: `counts` (tests on printed counts), `counts_no_result` (counts printed, no result of the
  test), `no_counts` (tests on counts, counts not printed), `not_counts` (no test on counts), `not_research`.
- `notes.md`: the reading rules and the unclear cases of ranks 1-400; the notes of ranks 401-870 and of stratum B
  are in `../revision/new_*/notes.md`.
- The rows are in `../../inputs/random_pmc.csv` (ids `random_pmc-<rank>-<j>` for stratum A, `random_pmc-b<rank>-<j>`
  for stratum B).
- The check of the flagged rows against the full texts (2026-12-17) is in `../revision_2026_12/`.
