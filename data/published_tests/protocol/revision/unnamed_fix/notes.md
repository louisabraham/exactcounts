# random_pmc revision, part unnamed_fix (tests whose test is not named, ranks 1-100 and 506-610)

## Rule

The owner decided (2026-11) that a test on printed counts whose test the paper does not name is in scope. Such a
test is recorded with:

- `test_reported` = "Test not named, <variable>, <groups> (<shape>)",
- `method_reported` = `unspecified`, `method_quote` = `none`, `method_quote_location` = `none`,
- `exact_stat` = `chisq` (tables). No new row is a rank test.

Two parts did not record these tests: part a of ranks 1-100 (`protocol/random_pmc/notes.md`, decision 2) and part
new_a2, ranks 506-610 (`protocol/revision/new_a2/notes.md`, rank 558). This part reads these 205 papers again.

## Method

- Full texts: `old_random_a/src/` (51 papers), `new_a2/src/` (105 papers), and 49 papers of ranks 1-100 fetched
  again with NCBI efetch (`db=pmc`) into `src/` (`scripts/fetch.py`, list in `scripts/fetch_list.txt`).
  All 205 full texts were read. Tables of ranks 9, 25 and 41 are images only; their text gives no test on counts.
- `scripts/screen.py` lists, per paper, the tables with p-values and counts. `scripts/view.py` prints the rows
  that exist in `inputs/random_pmc.csv`, the sentences that name a test or print a p, and every table with its
  footnote. Four readers (ranks 2-50, 51-100, 506-558, 559-610) read the output with the same rules.
- Rows are in `work/r<rank>.py`; per-paper notes in `work/r<rank>.md`. `scripts/build.py` writes
  `new_rows.csv` (ids: next free number of the paper) and `papers_status.csv`. `scripts/check.py` checks the ids,
  the count tokens and the p-values.
- Other rules as in `protocol/random_pmc/notes.md`: `derived` when a column is n minus the printed count,
  orientation in `notes`.

## Results

- 31 rows for unnamed tests in 2 papers: rank 32 (5 rows), rank 594 (26 rows).
- 5 rows for named tests that had no row (coordinator request, no-cap rule): rank 88 (2), 99 (1), 538 (1),
  576 (1). Rank 582: the counts are not unique, not recorded. These rows use the method and the quote of the paper.
- Total: 36 rows in 6 papers.
- Status changes (`papers_status.csv`):
  - 32: `counts`, n_recorded 1 -> 6.
  - 594: `counts_no_result` -> `counts`, n_recorded 0 -> 26 (the sizes row `random_pmc-594-s1` stays).
  - 558: `not_counts` -> `no_counts`, n_recorded 0 (the unnamed tests print weighted % only; no sizes rows).
  - 88: `no_counts` -> `counts`, n_recorded 0 -> 2.
  - 99: `counts`, n_recorded 5 -> 6.
  - 538: `not_counts` -> `counts`, n_recorded 0 -> 1.
  - 576: `no_counts` -> `counts`, n_recorded 0 -> 1.
- No other paper of ranks 1-100 or 506-610 has an unnamed test with printed counts and a printed result. Ranks 3,
  19 and 57 of decision 2: rank 3 has no test with a printed p for the cohort comparison; rank 19 see below;
  rank 57: the methods name "X2 test or two-tailed Fisher's exact test", so its tests are named.

## Per-paper notes

- 19: the text compares the TIC types of the 35 EOCs (type I 0, type II 6, type III 29; "29/35 vs. 6/35, p < 0.001") and names no test. This is one sample of 35 tumours with 3 types, not a table of groups: the null of the test is not known (equal shares assumed by the reader would be a guess). Not added; it stays out, as in the old notes. The coordinator can add it as a goodness-of-fit row with equal probabilities if wanted.
- 32: Table 1 (propensity-matched cohorts, 4690 + 4690) prints P for 5 categorical variables and names no test. Before: not recorded (the test can be a matched-pair test). Now: 5 rows (sex, race 2x4, ethnicity, education, smoker), matched pairs read as independent groups. The cardiovascular rows of Table 1 have no p (mixed-effect logistic regression in the text): not recorded.
- 51: Tables 3-4 give genotype counts of cases and controls with an odds ratio and a p per genotype model. The test of these p-values is not named, but they are the p of the odds ratios (case-control association by OR). Not recorded (OR p-values are out of scope).
- 57: the text gives more tests on counts (MFI groups vs C1q binding, p = 0.033 and 0.017; HLA-DQ, p = 0.097). The methods name "X2 test or two-tailed Fisher's exact test" for proportions, so these tests are named. The counts are not printed in a table. Nothing added.
- 61: Tables 2 and 3 give one p-value (all 0.000) and a 95% CI for each knowledge or practice item of one sample. The test is not named. The CI looks like a CI of the mean coded answer (one-sample t-test), not a test of a table. Not recorded (unclear test, not a test of a table).
- 88: Table 5 (chi-squared named in the caption and header): 2 rows, carriers rebuilt from % with EPL1 n = 11, EPL2 n = 12 (Table 3) and controls 18 + 8 = 26 (Table 1); each value is unique. The printed X2, OR and p do not fit these counts (EPL1: X2 0.056 with p 0.981 do not agree with each other). Status `no_counts` -> `counts`.
- 99: the results text gives Th2 above the median in 11/13 PF-ILD vs 4/17 non-PF-ILD (P < 0.005). The methods name the chi-squared test or Fisher's exact test, so the test is named; the old reader did not record it. Added as row 99-6 (coordinator request).
- 538: the methods name "Chi-square tests for categorical data". The results text prints a 2-year recurrence of 7/132 (first-generation DES) vs 4/108 (second-generation DES), P = 0.50; the first reader did not record it. Added as row 538-1 (coordinator request). Pearson chi-square of these counts gives p = 0.556. Status `not_counts` -> `counts`.
- 558 (PMC9848028): Table 3 gives about 48 bivariate tests (12 background variables x 4 DHS waves, marks `***`, `**`, `*`, `ns`). The paper does not name the test. With the new rule these tests are in scope. But the table prints only survey-weighted percentages with 95% CI, not the counts of pregnant teenagers per category. Status changes from `not_counts` to `no_counts` (as for other survey-weighted tests, rank 601). No rows. Sizes rows are not written here (category n in Table 2, k = 2 levels of pregnancy).
- 569: Table 1 prints the number of symptomatic participants per group. The text says that SARS-CoV-2 positive children and adults "were more likely to be symptomatic", but prints no p-value (the test is in the Extended Data). Not recorded: no printed result.
- 576: the text gives "chi2 = 56.6, p < 0.001" for the IPD cases over the 11 years; the yearly totals are printed in Table 2 (column Total, N = 811). A goodness-of-fit test with equal numbers per year gives 56.67: recorded as `gof_multinomial` (null assumed). The other chi-square tests over the years (PCV10, PCV13, PCV15, PPPV23, resistance) have per-year counts in Figure 2 only: not recorded. Status `no_counts` -> `counts`.
- 582: the text gives a named chi-square of prognosis <= 1 year, cancer (88%) vs non-cancer (56%), p < 0.0001. Prognosis is known for 243 of 249 patients (176 <= 1 year); the split of the 6 missing between cancer (128) and non-cancer (121) is not printed. Four tables fit the percentages (cancer 109/124, 110/125, 111/126, 112/128), so the counts are not unique. Not recorded (counted only).
- 594: Table 12 (abnormal laboratory values, ACE vs sham ACE, baseline and week 16) prints counts, % and one p per row. The methods name Fisher only for adverse events and ANCOVA for the laboratory changes. The test of these 26 rows is not named. Denominators come from the printed % (each one unique). The p-values fit the Pearson chi-square, with continuity correction when an expected count is small. Status changes from `counts_no_result` to `counts` (26 rows; the sizes row s1 for the adverse events stays).

## Unclear cases

- 19: one sample of 35 tumours (TIC types 0 / 6 / 29, "29/35 vs. 6/35, p < 0.001"), test and null not named.
  Not added. It can be a goodness-of-fit row with equal probabilities, if the owner wants it.
- 32: matched pairs (propensity score, 1:1) tested as independent groups; the paper can have used a matched test.
- 594: denominators come from the printed % (each unique); small-expected rows fit the Yates value, the others
  the Pearson value.
- 19: checked again on request of the coordinator: left out.
- 88: counts rebuilt from % with the group n; the printed X2, OR and p do not fit (see per-paper notes).
- 576: the null of equal numbers per year is assumed; it reproduces the printed chi2 = 56.6.
- 582: prognosis <= 1 year, cancer vs non-cancer (88% vs 56%): 4 tables fit, not recorded.

## Checks

- `new_rows.csv` and `papers_status.csv` load with `csv.DictReader`; every `counts` cell is valid JSON; the 36
  ids are unique and not in `inputs/*.csv`.
- Count tokens: every count occurs in the full text, except the derived "no" column of row 32-6 (2845, 2756 =
  4690 minus the smokers).
- `method_quote` of the 5 named rows: each part occurs in the full text (spaces removed, because JATS tags add
  spaces such as "p -value").
- Count tokens: the derived "no" column of row 538-1 (125, 104) is not a token.
- p check (Pearson, Yates and Fisher p of the counts against the printed p; GOF statistic for 576-1): the rows
  fit, except 2 rows that stay (the recompute flags them):
  - 88-1: printed p 0.010469 (X2 6.5533); counts give 0.016 (X2 5.81).
  - 538-1: printed P = 0.50; counts give 0.556 (Pearson).
  - 88-2 passes only on the Yates p (0.915 vs 0.981); the printed X2 0.056 and p 0.981 do not agree.
