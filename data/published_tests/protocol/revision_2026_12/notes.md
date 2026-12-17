# Revision of 2026-12-17

Changes to the dataset after a review of the paper. Copies of `published_tests.json` and `.csv` were made before
each recompute; `compare.py OLD.json NEW.json` compares every field of every row.

## 1. Hardy-Weinberg tests (`set_hwe_and_rebuilt.py`)

The 194 input rows of `gof_multinomial` whose `test_reported` names Hardy-Weinberg equilibrium became
`test_family = hwe` (100 with counts, 94 without). Their `null_probs` were the HWE proportions of the allele
frequency of the same counts, so the multinomial test with known probabilities (chi-square on 2 df) was the wrong
model. Now: chi-square on 1 df, and the exact test given the allele counts (`tools/hwe.py`, checked by
`tools/check_hwe.py`). Of the 100 rows with counts, 51 were flagged before and 5 after; 3 of the 5 print a p-value
that agrees with chi-square on 2 df.

## 2. Rule of the checks (`recompute.py`)

- New boolean column `counts_rebuilt` (the rule of `set_hwe_and_rebuilt.py`, then the typos of step 3). It replaces
  the test `data_source.startswith("rebuilt")`; 7 flagged rows of the random sample had rebuilt counts with another
  `data_source`. The rule was read for every row that it marks and whose `data_source` does not start with "rebuilt".
- New accepted variants: the statistic that SPSS prints for Fisher's test of an r x c table, -2 log(gamma P) (IBM SPSS
  Exact Tests, chapter 10; asked by the author); the linear-by-linear association of SPSS, (N - 1) r^2 on 1 df, which
  is the N - 1 chi-square test for 2 x 2 tables (found by the second reading: rows 802-15 and the 147-* rows print
  it); Yates' correction for multinomial counts with k = 2.
- Parser fixes: thousands commas in a statistic ("3,418.558"), "P =" with a capital P, a middle dot as the decimal
  point (paper 197, 314 rows), a decimal comma in a p-value ("0,241"; 8 printed decisions were read as significant).
- New computed column `reporting_error_class` and `extra.p_error_factor`.
- Tolerances unchanged: statistic within max(half a unit of the last printed digit, 1%); p-value within half a unit
  of the last digit, or 5% relative, or 0.01 for Monte Carlo.

## 3. Second check of the flagged rows of the random sample

- `recheck_fulltext.py` -> `recheck.csv`: 680 flagged rows (after steps 1 and 2; 718 before), 208 papers; 409 pass,
  271 fail (101 papers). Full texts: the JATS files of `../revision/*/src/` (all 208 papers were there).
- Second reading of the 271 failing rows: six Claude readers, one batch each, same instructions
  (`readers/verdict_*.csv`, with `check_table.py`); each proposed correction was then checked by the coordinator
  (also Claude). `build_second_reading.py` -> `second_reading.csv` (final verdicts); `apply_second_reading.py`
  writes them to `inputs/random_pmc.csv` with `second check 2026-12-17: ...` in `notes`.
- Proposals not applied (verdict `confirmed`; `decision` column of `second_reading.csv`): b72-19 and b5-33 (the
  corrected count does not give the printed p either), 686-14 and 649-1/2/4 (the printed percentages fit the row as
  extracted; only the p-value fits another grouping), 749-3 (rests on the p-value only), 213-17 (kept as printed).
- Typos: a printed count that disagrees with its own percentage and totals is rebuilt from them, as rows 129-1,
  294-5 and 317-1 earlier, and marked `counts_rebuilt`; rows 491-7 and 491-8, flagged by hand earlier for the same
  reason, follow this rule now.
- Papers 197 and 343 print survey-weighted, rounded counts and weight all their results: all their rows are
  `not_checkable` (the second reading found it for rows 343-13 and 343-21; the notes of 2026-11 say it for 197).
- Row random_pmc-b13-59 came back: it was removed as a duplicate of b13-17 (same counts, another variable), and
  b13-17 has new counts.

## Result for the random sample

Flagged tests: 718 in 210 papers before, 578 in 189 papers after. The 140 flags removed: the linear-by-linear
variant 28, the SPSS Fisher-Freeman-Halton statistic 27, the two survey-weighted papers 25, extraction errors
corrected 23, typos rebuilt 20, the `counts_rebuilt` column 7, not checkable 5, HWE 4, the thousands comma 1. No flag
was added.
