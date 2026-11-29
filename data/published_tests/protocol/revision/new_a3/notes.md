# random_pmc, revision part new_a3 (stratum A, ranks 611 to 715)

## Method

- Ranks 611 to 715 of `protocol/random_pmc/sample.csv` (105 papers). All 105 are in `papers.csv` (column `stratum` = A).
- Full text: NCBI PMC efetch (`db=pmc`) JATS XML, with Europe PMC `fullTextXML` as fallback. All 105 full texts were
  fetched (`src/<rank>_<pmcid>.xml`). No paper has status `no_full_text`.
- Table images were read for ranks 613, 686, 691 and 712 (`src/img/`). Images came from
  `pmc.ncbi.nlm.nih.gov/articles/instance/<id>/bin/` (686, 712, 613) and from the journal site (691, PLOS).
- Scripts (in `scripts/`, run with `python3 -I` on the XML): `fetch.py`, `scan.py` (sentences that name tests, table
  captions and footnotes), `tab.py` (table cells), `sg.py` (sentence search), `meta.py` (first author),
  `data.py` (the transcribed rows, one block per paper), `build.py` (writes `new_rows.csv` and `papers.csv`),
  `check.py` (token and quote checks; output in `check_output.txt`).
- No cap: every in-scope test with printed counts was recorded.
- Rules of `protocol/random_pmc/notes.md` applied: binary rows as 2 x 2 tables with "no" = n minus yes (`derived`);
  "chi-square or Fisher as appropriate" = `method_reported` unspecified, `exact_stat` empty; only marks =
  `reported_p` as printed (`<0.05 (mark)`, `n.s. (no mark)`, `NS`) with `reported_significant`; survey-weighted
  data = `no_counts` with sizes rows; test named but no result = `counts_no_result` / `no_counts`; chi-square as
  model fit, heterogeneity, MCA, log-rank or logistic regression = not in scope.
- Sizes rows have ids `random_pmc-<rank>-s<j>` (as `random_pmc-150-s1`), `counts_public = false`.
- Sizes rows were written only for papers without recorded count rows (as part c). Rank 693 has 12 more tests
  (NPI subscales, Figure 1 only) without sizes rows for this reason.

## Checks

- Token check: 542 rows. Every count of a row with `data_source` "exact" and every `reported_p` was found in the
  full text, except rows read from table images. 167 rows have at least one token not found:
  - 29 rows from images (686: 21, 712: 6, 613: 2). Checked by eye on the image.
  - 138 rows with derived or rebuilt counts: only the derived cells (n minus yes, rebuilt values) are missing.
  - No `reported_p` fails outside the image rows.
- Quote check: every part of every `method_quote` occurs in the full text after white-space normalisation. Some
  quotes match only when the spaces around inline XML elements (italic, superscript) are also ignored.
- `new_rows.csv` and `papers.csv` load with `csv.DictReader`; every `counts` and `null_probs` cell is valid JSON;
  ids are unique and do not occur in `inputs/*.csv`.

## Unclear cases per paper

- 611: chi-square of study participants (N=303) vs all school students (N=1441, which include the participants).
  The layout is an interpretation: categories without a school value dropped; race allows more than one answer.
- 613: Table 1 is an image. 6 Fisher tests are degenerate (one column empty), counted, not recorded.
- 616: control response rates rebuilt from % of 30 (97% = 29, 93% = 28).
- 620: '2 or more adenomas' and 'adenoma location': the normal group is '-' (no adenoma by definition); recorded as
  low-risk vs high-risk.
- 628: Table 1 rural nephropathy / neuropathy p < 0.001 look not consistent with the counts; rural insulin row has
  two p-values (not recorded); Table 5 p per AMD row (0, 0, 0.045, 0.162), not recorded.
- 629: hearing-aid sex % (75% / 25%) do not match 119 / 89 of 208. Counts as printed.
- 630: 6 Mantel-Haenszel trend tests on ordered categories not recorded (not in the test list). Turning in bed:
  BPPV 9 (64%) gives a denominator of 14.
- 634: pre and post are independent employee surveys; test per cell not stated.
- 638: each category level tested against the others (40 rows); febuxostat new vs continuing printed twice.
- 642: some % suggest a denominator of 57 (not 58) in the HIV-uninfected group; group n used.
- 645: low sACR hemoglobin >= 12.7 printed '12.3 (53.2%)'; read as 123 (rebuilt).
- 649: p-values in the text, counts in the tables; LBP by chronification stage can be an ordinal test.
- 650: 5 pairwise respiratory depression tests read from the table marks (pairwise test not named).
- 653: some rows print row % instead of column %; counts are consistent with the group n.
- 660: Table 2 prints two p (0.006 and 0.022); 0.006 recorded for the count table.
- 666: header N (28,011 / 42,258) does not match the %; the % match 26,735 / 40,282 (sums of the age and race
  rows). These denominators are used. Anxiety % look swapped between the columns.
- 667: only significance marks; unmarked categorical rows read as not significant; APOE denominators from %.
- 669: methods name only the Mann-Whitney test; the test of Table 3 (binary variables) is not named. Recorded as
  2 x 2 tables, `unspecified`.
- 675: National Inpatient Sample counts (national estimates, can be weighted). Race rows not recorded (% do not
  match the totals); Table 2 event counts garbled.
- 676: 'Fisher's factorial test' read as Fisher's exact test.
- 678: Table 5 Creative-Reliable 50-59 = 88 but the Creative character row gives 77 (as printed). Temperament x
  network table summed from Table 7. The 3 GOF rows use equal nulls (16, 8 profiles) and 50 / 37.5 / 12.5%.
- 686: recurrence rows among recurrent patients; denominators 48 and 80 from the %.
- 687: tooth-level tests count teeth clustered within patients.
- 688: reinfection 8/20 vs 8/14: p = 0.34 in the abstract, p = 0.97 in the results; 0.34 recorded.
- 696: NHANES; the text says weights were analysed, but n and % are unweighted. Recorded as counts with a note.
- 702: Table 2 cardiovascular disease row (2 (6.5) / 8 (12.1)) not consistent with the group n, not recorded;
  chronic renal failure 1/84 vs 3/65 printed p = 1.
- 705: methods say Wald chi-squared tests (survey of households); age-category p printed on one row.
- 707: bilingual article (Portuguese and English); quote taken from the Portuguese methods.
- 715: microdeletion (0/1) compared with "Mann-Whitney U-test as well as one way ANOVA"; recorded as `rank_ties`
  with 2 levels, `unspecified`.
- Sizes rows: 614 (gender, n=39), 623 (surgery type 3 x 3, n=36), 626 (Medicare survey, weighted), 659, 668 (%
  only), 679, 681 (re-restorations), 709 (NHANES weighted), 710 (% of large groups).
