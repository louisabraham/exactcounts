# Notes, revision part old_random_c (ranks 201-300 of the first random sample)

## Method

- Scope: ranks 201-300 of `protocol/random_pmc/papers.csv` that have rows in `inputs/random_pmc.csv` (65 papers).
  Papers with other statuses were not read again.
- Full texts: NCBI efetch `db=pmc` (Europe PMC as fallback), in `src/<rank>_<pmcid>.xml`. All 65 were fetched.
  Ranks 259, 260 and 262 have their tables only as images; only quotes were needed for them.
- Scripts (in `scripts/`): `fetch.py` (download), `sent.py` (sentences that name a test, table footnotes),
  `tab.py` (tables), `oldrows.py` (old rows of a rank), `build.py` (writes the CSV files from per-paper spec files),
  `check.py` (token and quote checks), `merge.py`. Python was run with `-I` on the full texts.
- Ranks 230-234 were done by a second worker with the same tools (`work/w3/`), all other ranks in `work/main/spec/`.
- No cap: for every capped paper, every in-scope test with printed counts after the old rows was added, in the
  reading order of the old rows (tables in order, rows in reading order).
- Same rules as `protocol/random_pmc/notes.md`: 'no' = group n minus 'yes' (data_source 'derived');
  rows with a stated rule that gives Fisher (a cell < 5) have method 'exact'; tables with an empty row or
  column (0 vs 0) are not recorded.
- Quotes: one quote for each of the 315 old rows (`quotes.csv`) and each of the 513 new rows.
  The quote is the methods sentence, plus a table footnote or a results sentence when they name the test.

## Checks

- Every count of a row with data_source 'exact' occurs as a token in the full text (211 rows, 0 failures).
  178 of the 302 'derived' rows have a computed count (n minus yes, or a split of merged cells) that is not
  printed; this is expected. Every reported_p occurs in the full text.
- Every method_quote occurs verbatim in the full text (white space normalised): 0 failures.
- All CSV files load with `csv.DictReader`; all `counts` cells are valid JSON; new ids are unique and do not occur
  in `inputs/*.csv`.

## Corrections of old rows

- 226-1 to 226-4: test changed from 'chi-square or Fisher exact (paper does not say which)' to Fisher exact test
  (method 'exact'). The results text says 'A Fischer Exact Test was performed for each clinical parameter' of
  Table 1. Given in `quotes.csv` (method_reported_new, test_reported_new).

## Unclear cases per paper

- 206: Table 4, autologous with implant: capsular contracture and major donor-site complications are 0 vs 0 (P = 1.000). Not recorded: the table has one empty column. Old n_with_counts (20) is near the 18 recorded + 2 empty tests.
- 208: Analysis 3, race: 581/707 vs 679/860 gives p near 0.11 as a 2 x 2 table, printed 0.008. The test likely uses all race categories (not printed). Recorded as a 2 x 2 table with a note, as the old rows.
- 211: The chi-square tests are on couple cross-tables (paired data). The paper does not say if the test is a test of independence or a McNemar-type test. Recorded as tables of independence, as the old rows.
- 213: Table 4 sub-items (ED visit or admission could have been prevented) use the count of the row above as denominator (footnote §). Rows with a cell < 5 are recorded as Fisher's exact test (stated rule). Rows whose percentages do not fit the group N are marked rebuilt.
- 218: Table 2: BKPyV viremia and NODAT have the same counts (7/56 vs 13/44) but different printed p (0.043, 0.045). eGFR loss > 30% (binary) is tested with Mann-Whitney (footnote a); recorded as rank_ties with 2 levels. Old rows 4-6: footnote d is not defined in the table; the quote is the methods sentence.
- 220: Table 2: the layout of the adverse-event tests is not stated. Recorded as events vs person-times without the event (denominators from the footnote). The same person can count in three rounds. Some printed p do not look consistent with this layout (abdominal pain 0.24% vs 0.23%, p = 0.154).
- 221: Methods name 'Pearson chi-square test or Fisher's exact test'. The Table 3 p-values match the Pearson test without correction, so method_reported = asymptotic is kept (old and new rows).
- 223: Tables 4-13: 80 chi-square tests on efficient / inefficient counts. Several tests print statistic 0 and p = 1 (Yates correction on small tables). New rows include the printed statistic; old rows 1-6 do not.
- 226: Old rows 1-4 had 'chi-square or Fisher exact (paper does not say which)'. The results text says 'A Fischer Exact Test was performed for each clinical parameter' of Table 1. Corrected to Fisher exact test (method exact).
- 230 (PMC10243793): Table 1 rows diabetes, dyslipidemia, CKD and hypertension added (no = subtype N minus yes).
  Table 2 compares "one or more medication" (n = 245) with "none" (n = 264). The "one or more" column is not
  printed. It is the Total column minus the None column (the 4 drug columns overlap). All sums fit 245 and 264.
  The 'Resected' row is not recorded: the None column prints 199 yes / 65 no, but the Total column prints
  115 / 394. The two values look swapped. So 26 of 27 tests are recorded.
  The paper names SAS 9.4. The old rows say "not stated"; the new rows say "SAS 9.4".
- 231 (PMC10712394): Table 4 experience rows give 16 / 2 physicians (<=15 / >15 years), but Table 1 gives 9 / 9.
  Recorded as printed in Table 4.
- 232 (PMC9748483): Table 1, history of adverse pregnancy outcomes, overweight 'no' cell is printed 364 (12.6%).
  4,334 - 710 = 3,624 fits 12.6%. Recorded as printed (364); note in the row.
  Table 2, paternal alcohol, overweight 'no' cell is printed "7,08 (30.2)". Recorded as 7,708 = 10,592 - 2,884
  (data_source "derived (one cell)").
- 234 (PMC4614186): AFP row uses 175 patients (partial data). The late recurrence row uses only the 74 patients
  without early recurrence.
- 236: Table 1, animals and carpets: footnote b gives 1 missing value for cases; n = 124 used, but the printed percentages use 125. Table 4: small groups (11 and 37), the footnote names only the chi-square test. Methods: 'Fisher Exact test unilaterally' is never assigned to a row.
- 240: Table 3: group 2 cells sum to 127, not 118, and the total column does not fit. Recorded as printed. Text tests of germ type vs reinfection (chi2(4) = 2.060) and subsidence have no printed table; not recorded. Quote location 'table header' is used for the row label in the table body ('mortality *(χ2, p < 0.001)').
- 241: Printed p = 0.001 is a floor value in this paper (no smaller p is printed). New rows use '<=0.001' as the old rows.
- 244: Table 4 gives chewer counts by characteristic. Denominators come from Table 1 for age, mode of living, marital and working status (percentages match). Education is not recorded (Table 1 primary: 440 + 244 = 684, total printed 963). Smoking and friend rows have no denominators. Table 3 'why do you chew khat' has multiple answers (sums > 100%), not recorded. Age group 12-15 in Table 4 is 10-14 in Table 1.
- 251: No p-value is printed (only OR with 95% CI). reported_significant is set only where the text states the result (sweet feed: farming practices did not differ; knowledge of rabies: significantly higher). Two Table 2 rows (saliva contact 100% vs 100%, wash with soap 0% vs 0%) have one empty column; not recorded.
- 265: Table 3, guide catheter: the p (<0.001) is printed on the '7F sheathless' row (74 vs 0), below the 6F/7F/8F rows. Recorded as a 2 x 2 test on 7F sheathless; the p can belong to the 6F/7F/8F table. Rows with 0 vs 0 events (retry, MI, death) are not recorded.
- 271: Table 3 sub-items of each SCD-I domain use the domain counts as denominators (percentages match). Rows marked ∗ use Fisher's exact test.
- 273: Table 3 marks p-values with (f), (c), (t). The paper does not define them; the methods name only the chi-square test. (f) is read as Fisher's exact test, as in the old rows. The coordinator can decide if method_reported should be 'unspecified' for the (f) rows.
- 275: Table 2 merges the 'none' / 'no change' and 'without response' rows into one cell. Split by the printed percentages when the split fits the column sums. Future smoking-related behaviour: only one value per cell (24*, 0, 29*); recorded as one category 'no change or no response'. Many printed percentages in Tables 1-2 do not match the counts.
- 290: Table 3 prints only the normal, moderate and extremely severe columns, without group sizes. The test can use all 5 categories. Its 9 tests are not recorded. Table 2: several printed p-values do not fit Pearson on the printed counts (see second check of old rows).
- 291: Table 2, PCNA: column 1 (malignant transformation) sums to 70, but only 10 cases had transformation; the cells copy the Sum column. Recorded as printed. Table 1, PLUNC: Sum column does not fit the cells.
- 294: Table 2: gum tattooing repeats the counts of multiple sexual partners with yes/no swapped, but a different X2 (0.23 vs 6.14). Table 3: current CD4 control percentages do not match the counts; current Hgb controls sum to 337. Recorded as printed.
- 297: Table 1: the stroke row repeats the heart failure counts; several Overall cells do not fit the group counts. Counts copied as printed.
