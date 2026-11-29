# Revision, part old_random_a (ranks 1 to 100 of the random sample)

## Method

- Scope: ranks 1 to 100 of `protocol/random_pmc/papers.csv`. Only papers that have rows in `inputs/random_pmc.csv`
  were read again (51 papers: status `counts`, and 4 `no_counts` papers with sizes rows: ranks 52, 58, 62, 78).
- Full texts: NCBI efetch (`db=pmc`) or Europe PMC `fullTextXML`, in `src/`. All 51 full texts were downloaded.
- Task 1 (no cap): 26 papers had `n_with_counts > n_recorded`. For each, I read all tables and the test paragraphs,
  and I added every in-scope test with printed counts after the rows that exist. Same rules as
  `protocol/random_pmc/notes.md`: orientation in `notes`, `derived` when a column is n minus the printed count,
  `rebuilt` when the counts come from percentages, "chi-square or Fisher" gives `unspecified` and `exact_stat = chisq`.
- Task 2 (quotes): one quote for each of the 243 old rows of ranks 1 to 100 (`quotes.csv`), and one for each new row.
  The quotes were cut from the full text by a script (`work/build.py`, functions `sent` and `grab`), so they are
  verbatim. A quote joins the methods sentence and the table footnote with `|` when both exist.
- `work/r<rank>.py` holds the rows and quotes of each paper; `work/build.py` writes `new_rows.csv` and `quotes.csv`;
  `work/check.py` runs the checks.
- Table cells that print a significance mark next to the p (`0.010*`, `0.02∗∗`) are recorded without the mark,
  as in the old rows.

## Results

- 233 new rows in 24 papers (no new row for ranks 19 and 29). 243 quotes for old rows.
- `papers_uncapped.csv`: 26 papers.
- Method corrections in `quotes.csv` (with "method corrected 2026-11 from the quote" in `note`):
  - Rank 10, rows 10-1 to 10-4: the methods name chi-squared tests only for the histopathologic findings and
    Student's t-tests for the baseline characteristics. The test of gender and of the endoscopic findings is not
    named. New `test_reported`: "Test not named ..."; `method_reported`: unspecified. The p-values fit the Pearson
    chi-square without correction. Rows 10-2 to 10-4 have the quote `none`.
  - Rank 96, rows 96-1 to 96-6: the methods say that the pairwise comparisons (the letters of Table III) used a
    pairwise Kruskal-Wallis H test. New `test_reported` says so; `method_reported` stays unspecified. The family of
    these rows can change to `rank_ties` with 2 levels (decision of the coordinator). The 2 new PONV rows of this
    paper are `rank_ties` rows.
- Software named in the methods but `not stated` in old rows (noted in `quotes.csv`, not changed): rank 7 (SPSS
  20.0), rank 54 (R 3.1.2), rank 59 (JMP 16).

## Unclear cases per paper

- 4: C. rectus (Table 2) is 100% in all groups; no test is possible, not recorded. The Table 2 letters come from
  the adjusted analysis (logistic regression). The chi-square / Fisher rows of Table 2 have
  `reporting_error_manual = not_checkable`. P. gingivalis: P > 0.05 from the abstract.
- 10: two new rows come from the results text about Supplementary Tables S1 and S2 (counts rebuilt from %).
  The food retention test (type I vs type II) has no named test (quote `none`).
- 11: COPD, diabetes and hypertension (Table 1) stay out, as before (denominators not printed). Table 2 kidney
  disease and AKI severity print the p on the header row with the "any" count. AKI is recorded as the 2 x 4 table of
  stages: the 2 x 2 table gives Fisher p = 0.022, not < 0.001. Kidney disease is recorded as the 2 x 5 table of
  categories (the 2 x 2 table also gives p < 0.001). Validation cohort tests: counts in the supplement only.
- 19: the second test (TIC types 0/6/29 of 35, p < 0.001) stays out: the paper names no test and no null.
- 29: the seventh test with counts (Table 4, 90-day composite outcome 47/104 vs 8/56) is a log-rank test according
  to the methods. Not added. The paper has 6 in-scope tests with counts.
- 33: Table 2 ESS chi-square tests print only asterisks (* p < 0.05). The ISI tests of Table 2 are Mantel-Haenszel
  trend tests (not in scope, as before).
- 34: the protocol tests (Tables III-A and III-C) have their p in the table footnote only. The twin-pregnancy
  protocol p (0.010) does not fit the counts 5/14 vs 10/11 (Fisher 0.20).
- 36, 51: the Hardy-Weinberg rows were removed earlier by the owner; the old `n_recorded` (6) counts them.
- 37: Table 2 family history row is garbled (not recorded, as before). Table 2 smoking and drinking rows sum to less
  than the group n (missing answers); copied as printed. Table 2 prints NDDM 2883 for the eGFR >= 60 group;
  Table 1 prints 2855.
- 40: Table 3 row "abnormal patterns 1 h before birth" repeats the counts of Table 2 with other percentages; not
  recorded. Baseline variability and uterine contractions: the third level ("other") is n minus the two printed
  levels; the layout of the paper test is not printed.
- 50: Table 3, hypertension + diabetes prints 36 (48.6) and 68 (51.4), but the group has 74 patients (51.4% of 74 = 38) and the reactive column sums to 128, not 98. Copied as printed (p 0.719 does not fit: Fisher 0.018).
- 74: Table 3 labor prints 31 (27.9%) for controls (31 of 43 is 72.1%); copied as printed. Table 3 prints the same
  counts for assisted reproduction and singleton gestation with different p (0.794, 0.745). Three ART vs non-ART
  tests are rebuilt from the percentages of the results text (28 and 61 newborns); the unit (newborn or mother) is
  not certain, and the rebuilt elective cesarean table gives p = 0.002, not 0.02.
- 77: the functional constipation rows use other denominators (rural 9/329 is the 0-6 months group, urban 37/1182 is
  all ages). The table footnote marks the asterisk of the male vs female test as "Student's t-test"; the methods
  say chi-square. Both rows do not fit their p.
- 80: Table 1 eye side and macular status stay out (the counts do not fit the group n), as before. Table 2
  (propensity-matched, 544 pairs) is added: matched pairs tested as independent groups. The methods say that the
  outcomes after matching were compared by the Wilcoxon-Mann-Whitney test; the two binary outcomes are `rank_ties`
  rows with 2 levels. Table 2 ILM peeling: the denominator 417 comes from the printed 24.2%.
- 81: Table 4 prints the uncorrected p and the Bonferroni p; Table 2 prints the Bonferroni p (migration 0.012,
  depression 0.002). Old rows 81-2 and 81-4 use the uncorrected Table 4 p with the Table 2 counts (noted in
  `quotes.csv`). New rows: accident and anxiety with the Table 4 p (as row 81-6). Migration and depression of Table 4
  are the same data and p as rows 81-2 and 81-4, so they are not added again. History of headache: the counts of the
  no-overuse group are not printed. The paper has 8 rows (old estimate 11).
- 85: Table 2 has 16 categorical variables (32 tests), not 15. Table 1 (training set, 83 nonsurvivors vs 171
  survivors) adds 7 tests with counts.
- 89: Table 3 "number of subjects 53 vs 53, p = 1.0" is not a test on data; not recorded.

## Checks

1. Tokens: every count and every `reported_p` of the new rows was searched in the full text. All `reported_p`
   values were found. Counts not found: 111 rows with `derived` counts (the "no" column is n minus the printed
   count; in each of these rows at least half of the cells were found), and 3 rows with `rebuilt` counts
   (10-12, 74-19, 74-20: counts from percentages). No row with `exact` counts fails.
2. Quotes: all 476 quotes (243 old rows, 233 new rows) occur verbatim in the full text (white space removed).
   Quote `none`: 3 old rows (10-2, 10-3, 10-4) and 1 new row (10-13).
3. The CSV files load with `csv.DictReader`; every `counts` cell is valid JSON.
4. The new ids are unique and do not exist in `inputs/*.csv`.
5. A script compared the reported p with the Pearson and Fisher p of each new row. The rows that do not fit are the
   paper issues listed above (ranks 1, 31, 34, 37, 40, 50, 74, 77); no transcription error was found.
