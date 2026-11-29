# Revision 2026-11, part old_random_b (ranks 101-200 of the random PMC sample)

## Method

- Full texts: NCBI PMC efetch (`db=pmc`), Europe PMC `fullTextXML` for rank 175 (NCBI gave HTTP 429). Files in `src/`. Table images (ranks 116, 179, 192) in `src/img/` and in the worker folders.
- Only papers with rows in `inputs/random_pmc.csv` were read. Papers with other statuses were read only to quote their sizes rows.
- New rows: for the 30 papers with status `counts` and n_with_counts > n_recorded, every in-scope test with printed counts after the old rows. Same rules as part b of `protocol/random_pmc/notes.md`, without the cap of 6.
- Quotes: one quote for each of the 261 old rows (`quotes.csv`) and each of the 755 new rows. A quote is `none` when the paper does not name the test (2 old rows, 4 new rows).
- The work was split: the coordinator did ranks 101-116 and the quote-only ranks 112, 114, 170-199; six workers did the other ranks with the same brief and the same tools. The sections below are their notes.
- Location `table header` is used for table captions and column headers.

## Checks

- All CSV files load with `csv.DictReader`; every `counts` cell is valid JSON; every new id is unique and is not in `inputs/*.csv`; every old id of ranks 101-200 has exactly one quote.
- Every quote is in the full text (white space removed before the comparison): 0 failures.
- Every `reported_p` is in the full text: 0 failures.
- Counts not found as tokens: 486 rows. All are derived (`N - n`), rebuilt from percentages, or read from table images: 197 (284 rows, derived "no" counts of weighted survey tables), 116 (90, image tables), 101 (36), 175 (17), 141 (16), 104 (13), 113 (7), 165 (7), 192 (7, image), 133 (5), 129 (2), 162 (1), 186 (1, a column sum).

## Old-row corrections

- 127-1 (sex) and 127-3 (visibility score = 9): `method_reported` exact -> unspecified, test not named. The methods name the Fisher exact test only for diagnostic yield, completion and visibility >= 2.

### Ranks 101-116 and quote-only ranks 112, 114, 170-199 (coordinator)

- 101: added all remaining n (%) rows of Tables 1 and 2. The "targeted treatment" block is recorded two ways, as the paper does: one 2 x 6 test (one p) and one 2 x 2 test per category (one p per category). The previous-treatment block (0, 1, 2, 3+) is one 2 x 4 test. RF + ACPA rows have 8.7% missing data; the denominators are rebuilt from n and % (unique values). Table 1 prints identical rows for dyslipidemia and statin use; both kept as printed.
- 103: the Table 3 cell prints "0.378 MC"; the paper does not explain MC. The old row reads it as Monte Carlo; kept.
- 104: the methods name the Fisher exact test, the Table 3 footnote names chi-square. Rows keep chi-square (as the old rows). Rebuilt counts: every value unique, and the heard-yes sums equal Table 2 (184, 133, 51).
- 108: Table 4 and 3 tests in the results text (haematuria, liver enzymes, creatinine). Their p-values in the text have no test name; the methods sentence (chi-square for proportions) is the quote.
- 111: ischemic stroke and CAD have an expected count < 10, so Fisher by the stated rule (as the old rows).
- 113: only marks (* and a). The methods name Pearson chi-square for "patient characteristics". Unmarked rows are recorded as 3-group tests with `n.s. (no mark)`; this is an interpretation (the paper does not say which comparisons were run for unmarked rows). Footnote a of Table 2 also prints "(p = 0.01)"; the old rows keep "<0.05". Not recorded: concurrent medications (71 (49.3%) does not fit n = 114), endoscopic location and high-risk rows (denominators not known), the abstract test "71% vs 96% vs 91%, p = 0.048" (the % do not match one row of Table 2).
- 116: all tables are images (read at 2x zoom from the PMC JPEGs, in `src/img/`). Each dosed group vs control, per sex, by two-sided Fisher, for every nonneoplastic finding of Tables 1, 3 and 4, and for "animals with microscopic pancreatitis" in mice (Table 2). Not recorded: neoplastic findings (the paper used the Peto method), pairs with 0 in both groups, severity subgroups of Table 2, rats and monkeys of Table 2 (all 0), Table 5 (monkeys; no result printed). Table 2 prints no p; the discussion says 6 of 79 would be needed for P < 0.05, so those rows have `reported_significant = false` and an empty `reported_p`. The "P > 0.05" of the text covers Tables 1, 3 and 4. This is a large set of near-identical 2 x 2 tests (131 new rows).
- 179: the quote is the caption of the image tables ("**Pearson's Chi-Quadrat"); location `table header` (caption).
- 183: the footnote prints "P , Fisher exact test; P **, chi-squared" (the * of the first mark is lost in the XML). Quotes copy it as printed.
- 193-2, 193-3: the quote names Kruskal-Wallis; the old rows keep `unspecified` for the method.
- Location `table header` is used for table captions and for column headers (for example "t/χ 2" in rank 194).

### Worker w2

#### Worker w2, part old_random_b (ranks 117, 119, 125)

## 117 (PMC4492692, King et al. 2015), new rows

- Old rows: 2 (chemotherapy, hormone deficiency). The paper was not capped. The old reader left out the other
  Table 1 rows because no p is printed and the comparison was not clear.
- Added 5 rows (random_pmc-117-3 to -7):
  - 117-3 hydrocephalus, RT vs NRT (11/14 vs 8/13). The text says "non-significant difference". The test is not
    named for this row. method_reported = unspecified.
  - 117-4 sex and 117-5 handedness, 3 groups (RT, NRT, control). Table 1 prints only %. Counts rebuilt from %;
    each value is the only integer that gives the printed %. The methods say "Chi-Square or t-test" for
    demographic variables, so method_reported = asymptotic. The comparison can also be RT vs NRT only.
  - 117-6 surgery (no / subtotal / gross total), RT vs NRT, exact counts (1/4/9, 0/2/11). Test not named.
    The methods say treatment variables were compared with t-tests; the test is not clear.
  - 117-7 shunt, printed 2/7 vs 4/13. The RT denominator 7 is not the group n (14) nor the number with
    hydrocephalus (11). Recorded as printed.
- For rows 4 to 7, reported_p = "n.s. (no asterisk)": the Table 1 footnote marks significant rows with "*".

## 119 (PMC10516449), quotes only

- The quote names the chi-square in the methods and in the result sentence. No correction.

## 125 (PMC11637447), quotes only

- The methods say "Fisher's Exact and Chi-Square tests" for the associations. The test per row is not stated, so
  "unspecified" stays. No correction.
- Unclear case (not changed): the text says "p16-positive cases had a normal expression of p53; p16-negative
  cases, presented p53 abnormal expression (p = 0.025)". If this means all 10 p16-positive cases had normal p53,
  the 2 x 2 table could be rebuilt (p16+: 10 normal, 0 abnormal; p16-: 13 normal, 18 abnormal, from Table 1
  p53 normal 1%-49% = 23, abnormal = 18). The sentence can also be a general trend. Left as a sizes row.

## Token check

`check.py new_rows.csv quotes.csv`: 0 failures. Rows 117-4 and 117-5 are rebuilt from %; their counts pass the
token check only because the numbers also occur elsewhere in the text.

### Worker w3

#### Part old_random_b, worker w3 (ranks 131, 139, 197)

## Rank 197 (Jenkins et al. 2021, Prev Med): new rows 197-7 to 197-318

- I added 312 rows: Tables 3 to 7, every item, every group variable, in reading order.
  Table 3: 16 items, Table 4: 17 items, Table 5: 12 items, Table 6: 5 items, Table 7: 2 items.
  Each item has 6 tests (gender, LGBT2Q+, household income, ethnicity, disability, pre-existing mental health condition).
- The 6 old rows (Table 2) are not repeated. The paper now has 318 rows.
- Test: "Chi-squared tests" (methods and the note under each table). method_reported = asymptotic.
- Items in Tables 3, 4, 5 (except overall coping), 6 and 7 are yes / no items (select all that apply; the
  percentages add to more than 100%). The table prints n and % of the group. The "no" count is derived:
  group size from the table header minus n (data_source "table <t>, derived").
- Orientation: two groups: rows = the two groups, columns = item yes / no. Income (4 groups) and ethnicity
  (3 groups): rows = item yes / no, columns = the groups (contingency_2xk with k = 4 or 3).
- The survey results are weighted to Census data. The printed counts and the group sizes in the header look
  weighted and rounded (male 1492 + female 1486 = 2978; Table 1 gives 1467 / 1533). The test can use the
  weights. Same note as the old rows.
- Table 5, "Overall coping": two categories printed (very/fairly well; not very well/not well at all), one
  p-value. The two categories cover about 94% of each group. The other ~6% (probably "don't know") are not
  printed. I recorded the two printed categories only (data_source exact). Income and ethnicity give
  contingency_rxc (rows = groups). This choice is an interpretation.
- Printed p-values copied as printed. Table 4, row "Experiencing relationship challenges with my partner":
  three p-values use a period ("<0.001", "0.118", "<0.001", rows 197-184 to 197-186); the others use "·".
  Row 197-311 (suicidal thoughts by disability) has p printed as "0·000".
- The brief said about 100 tests. The real number is 312 new tests (52 items x 6).

## Rank 131 (Silver et al. 2023): quotes only

- Quote for the 5 sizes rows: methods sentence (Pearson's chi-2 test of independence) and the Table 1 footnote.
  The table gives n with weighted %. No correction.

## Rank 139 (Vidovic et al. 2024): quote only

- Quote: methods (Pearson's Chi-squared test for sex) and the results sentence with chi2(1) = 2.029, P = 0.176.
  No correction. Note: chi2(1) = 2.029 gives an asymptotic p of about 0.154, not 0.176. The recompute checks can show this.

## Token check

- check.py: 284 failures, all "counts missing" in rows of rank 197 with data_source "derived".
  A script confirmed that every missing value is a derived "no" count (group size minus n). Every printed
  count is in the text. All p-values and all quotes are found. 28 derived rows pass because the derived
  numbers occur elsewhere in the text.

### Worker w4

#### Worker w4, part old_random_b

Ranks with new rows: 120, 123, 126, 127, 129, 130, 133. Quotes only: 142, 143.
Same rules as part b. No cap of 6 tests. Orientation is in `notes` of every new row.

## Per paper

- 120 (PMC11971648): 29 rows added (-7 to -35), all from Table 2. Counts are n/N; second column = N - n (derived).
  The old note said 33 tests; Table 2 has 35 rows with a p on counts.
  Type of steroid: the p 0.041 is printed on the "topical" row only. It equals Pearson chi-square on the
  2 x 3 table topical / systemic / both (0.0410). Recorded as that 2 x 3 table.
  Methods name "both the Chi-square test and Fisher's exact test" with no rule per row: method unspecified, exact_stat prob
  (as the old rows).
- 123 (PMC11665294): 1 row added (-7): PHQ-9 depression level, 2 x 5, Fisher. Employment status has counts
  but no p; not recorded.
- 126 (PMC7545801): 10 rows added (-7 to -16): the last 3 anxiety tests and the 7 depression tests not yet
  recorded, Table 1. Counts are printed cells.
- 127 (PMC11983103): 5 rows added (-7 to -11): diagnostic yield by indication, Table 2 (n/N, derived).
  Method corrected for old rows -1 (sex) and -3 (visibility score = 9): the methods name the two-tailed Fisher
  exact test only for DY, completion rate and visibility >= 2 in all tertiles. These two tests are not named:
  method_reported_new = unspecified, quote `none`.
- 129 (PMC12404861): 3 rows added (-7 to -9): anesthesia, CPM, PJI (Table 1, with printed chi-square values).
- 130 (PMC3973187): 12 rows added (-7 to -18): tumor location, vessel involvement, perineural invasion,
  differentiation, depth of invasion, nodal metastasis, each by NLR and PLR. All group columns sum to the
  group sizes (305 / 178 and 263 / 220).
- 133 (PMC6639356): 5 rows added (-7 to -11).
  - Positivity (HRFQ or FIT) among participants by age, gender, residence: the text says "trend chi square
    tests", but the printed values 303.661, 144.283 and 3,418.558 equal Pearson chi-square on
    positives / (participants - positives). Recorded as ordinary chi-square tables; test_reported keeps "trend".
  - HRFQ positivity by gender (0.465, p = 0.497) and residence (3,514.127): layout is an interpretation.
    The text rates (9.8% vs 9.7%; rural 5.7%) fit (HRFQ + Both columns) / participants, but these counts give
    0.227 and 3492.3, and urban gives 11.9%, not 12.1%. Recorded with reporting_error_manual = not_checkable.
  - Not recorded: FIT positivity by age (609.751), gender (425.335) and residence (851.320): the number of
    FIT takers per group is not printed (only 319,194 in total). Table 1 prints two other chi-square values
    (390.076 gender, 3942.576 residence) that match no text test and no table built from the counts.
    Table 2 PPV tests (4) give percentages only.
- 142, 143: quotes only. No correction.

## Quotes

- 120: methods sentence (chi-square and Fisher, no rule) supports unspecified.
- 126: rows -1 and -2 also quote the results sentence with chi2 (df = 1).
- 133: methods sentence ("analysed by the χ2 test") plus the results sentence of each test.
- 142: stage and smoking rows: Mann-Whitney named, no exact / asymptotic choice stated: unspecified agrees.

## Token check

`check.py` gives 7 failures. All are derived counts, not printed as tokens:
- 129-8, 129-9: "no" = 113 - n.
- 133-7 to 133-9: negatives = participants - positives.
- 133-10, 133-11: positives = HRFQ + Both columns; negatives = participants - positives.
All quotes pass. All reported p-values pass. Ids are unique and not in inputs.

### Worker w5

#### Worker w5, part old_random_b

Ranks with new rows: 141, 147, 153, 158, 162. Ranks with quotes only: 144, 146, 149, 150, 155.
Files: new_rows.csv (61 rows), quotes.csv (43 old rows), papers_uncapped.csv (5 papers).
Scripts: build.py (new rows), quotes.py (quotes).

## New rows per paper

- 141 (PMC1764421): 27 new rows (random_pmc-141-7 to -33).
  - Table 1: ages 45-54, 55-64, 65-74, 75-84, and the row 16-84 (23/125 vs 16/180, the patients of known age).
    The "All" row (25/137 vs 16/180) is the same test as random_pmc-141-1. Not recorded again.
  - Results text: long history of mental disease (11/44) vs recent onset (14/93), p = 0.24.
  - Table 2: the 14 other diagnoses, each vs controls 16/180 (from the footnote). Six diagnoses have 0/1 and
    p = 0.91. They are six separate rows with the same table. The "All" row repeats random_pmc-141-1.
  - Table 3: 6 age rows and the "All" row (10/38 vs 14/140). The controls of Table 3 are the controls of
    age 25-84 (140), so this test is not the same as random_pmc-141-2 (10/38 vs 16/180).
  - exact_stat: prob when an expected count is below 5, else chisq (same rule as the old rows).
  - Unclear: many p-values look one-sided (0.91 for 0/1 vs 16/180 = 1 - 16/180). The old note on
    random_pmc-141-5 says the same. Recorded as printed, alternative two-sided as the old rows.
- 147 (PMC6188058): 11 new rows (-7 to -17). Table 2: HER2, subtype, tumor size, node, stage, each for ERβ and
  IGF2. Table 3: ERβ by IGF2 (p = 0.07).
  - The methods name only Mann-Whitney for the comparisons of characteristics. Rows of Table 2: test not named
    (as the old rows).
  - Table 3: the methods say the IGF2-ERβ correlation is a Spearman correlation; the figure legend says
    "Bivariate Correlations with two tailed test". The p is from a correlation test on a 2 x 2 table.
    Recorded with method unspecified and exact_stat chisq. This is an interpretation.
  - Unknown tumor size and unknown node are not in the tables. IGF2 columns sum to fewer than the row n
    (missing IGF2 values).
- 153 (PMC7104949): 7 new rows (-7 to -13): working division, duty type, daily contact, hospital type, goods
  supply, isolation experience, prior knowledge. Statistic χ2 printed for each.
  - "Chi-square tests and exact chi-square tests were performed", which one per row is not stated:
    method unspecified, exact_stat chisq (the old rows used prob only for gender, p > .999).
  - Isolation (6/141 vs 1/172) and duty type (daytime only 3 / 3) have small expected counts. An exact test
    is possible for these rows; not known.
- 158 (PMC8406895): 3 new rows (-7 to -9): education at 60-64, physical activity at 53 and at 69.
  - Education at 53 and 69 and physical activity at 60-64 have counts but an empty p cell (checked in the
    XML: empty td with rowspan 3). No result, so not recorded. No sizes rows (paper status counts).
- 162 (PMC9478230): 13 new rows (-7 to -19): Table 1 proteinuria; Table 2 sex, hypertension, diabetes,
  dyslipidemia, heart failure, atrial fibrillation for proteinuria groups (78 / 60) and for eGFR groups
  (90 / 48). "no" = group size - n (derived). All percentages agree with the derived counts.

## Quotes (old rows)

- 141, 147, 153, 158, 162: the general method sentence (and the table footnote for 153 and 158).
- 144: methods sentence "t -test or Chi-square analysis, where appropriate".
- 146: methods "Chi-square test was used for enumeration data analysis." and the results sentence with χ2.
- 149-1, 149-2: methods sentence on qualitative data and the Table 1 footnote "bMann–Whitney U Test." The
  rows already say that the footnote letter is Mann-Whitney and that the letters look shifted. No change.
- 149-3: methods and Table 2 footnote "fPearson chi-square test." 149-4: results text (chi-square test).
- 150: methods "chi‐squared test" (the hyphen in the XML is U+2010; copied as in the text).
- 155: methods (two-sample z-test of proportions) and the results sentence (two-sample proportion test).
- No old row needs a correction of method_reported or test_reported.

## Token check

check.py: all quotes pass. 17 rows fail the count check. All are derived counts (second column = N - n):

- 141-11 (102, 164), 141-12 (79), 141-13 to 141-26 (164 = 180 - 16): derived from the printed n and No. tested.
- 162-14 (40 = 90 - 50): derived from the group size.
  All reported_p values are in the text.

### Worker w6

#### Worker w6, part old_random_b

Ranks with new rows: 165, 175, 177. Ranks with quotes only: 160, 161, 163, 164, 167.
Rules of part b are used. There is no cap of 6 tests.

## New rows

- 165 (PMC8638137): 13 new rows (165-7 to 165-19), all the other chi-square tests of Table 1.
  Binary rows with only "yes" printed: second row = 90 - n (derived). Two-level rows with both levels printed: exact.
  Surgery type has 4 levels: contingency_rxc, rows = surgery types, columns = tertiles.
  The mortality test (p = 0.002) is also in the results text.
- 175 (PMC9612570): 17 new rows (175-7 to 175-23).
  Table 1: smoking, alcohol, drug, polypharmacy (>= 5) and polypharmacy categories, for the no-MICU and MICU strata (10 rows).
  The counts are rebuilt from % with 2 decimals x group n, as in the old rows. Every value is a unique integer. The levels sum to n.
  Table 2 (by medication count category) gives % only, and no column n. The column n is rebuilt first:
  the sum of the 4 HIV x MICU groups of the rebuilt Table 1 category counts (4873, 2691, 1119, 1215; total 9898).
  Then the Table 2 % give unique integers that sum to the column n. The Table 2 HIV row agrees exactly with the Table 1 rebuild
  (PWH 948, 477, 206, 180). The age, sex and race totals also agree with Table 1. So the rebuild is reliable.
  Table 2 three-level variables are contingency_rxc (rows = medication categories); two-level variables are 2 x 4.
  Not recorded: the text "p value for trend for MICU and medication count category was p<0.001" (trend test, test not named).
- 177 (PMC12102100): 32 new rows (177-7 to 177-38), Tables 1 to 4.
  Yes/no rows: no = N - n (derived).
  Not recorded: blood transfusion (Table 2, Table 4) and positive resection margin (Table 4): 0 vs 0, only one non-empty column.
  Recurrent tumor (Table 1), positive distal margin, positive CRM and Table 4 (y)pStage: counts but no p.
  p printed as "0.99 <" is recorded as ">0.99", with a note.

## Unclear cases

- 177, clinical lateral lymph-node metastasis: transanal 7 (38.8%) fits 7/18 (staged patients), not 7/21. N = 18 is used.
- 177, distant metastasis: transanal 2 (16.6%) fits 2/12, not 2/18 or 2/21. N = 18 is used (staging footnote, and cStage IV = 2/18 = 11.1%).
- 177, difficulty (simple / complex, Table 2): chi-square on 11/3 vs 9/12 gives about 0.04 (Yates 0.08); the printed p is 0.46. Recorded as printed.
- 177, Clavien-Dindo complications (Tables 2 and 4): the p is for the whole variable. The "none" column is not printed. It is derived as N - II - III.
  This layout is an interpretation (footnote: overlapping cases included). For Table 2, chi-square on this layout gives 0.57; printed 0.60.
- 177: several p-values (0.40 for 1/14 vs 0/21, "0.99 <") look like Fisher exact p-values, but the methods name only the chi-square test.
  The rows keep "chi-square" and asymptotic, as the old rows do.
- 160 (quotes only): the results text gives the dysuria % as 16.1% of 31 (= 5) and 39.4% of 33 (= 13), p 0.03. The abstract gives 14% and 40%, p 0.028.
  The results-text % give unique integers, so the old sizes row 160-s1 could become a counts row. Also urinary retention: 9.7% (3/31) vs 27.3% (9/33), p 0.068.
  Not changed here (quotes-only paper); the coordinator can decide.

## Quotes

- All 34 old rows of ranks 160, 161, 163, 164, 165, 167, 175 and 177 have a quote. No old method or test is corrected.
- 164: the quotes are the result sentences (they name the test). 167: the Table 1 footnote (‡, Mann-Whitney U-test).

## Token check

`check.py new_rows.csv quotes.csv`: 24 failures, all expected. All quotes pass.
- 165-7, -8, -9, -10, -12, -14, -19: the "no" row (90 - n) is derived, so it is not printed.
- 175-7 to 175-23: counts rebuilt from percentages (Tables 1 and 2), so they are not printed.
- No p-value failures.

### Worker w7

#### Worker w7, part old_random_b: ranks 184, 185, 186, 192, 195, 196, 200

Rules of part b apply. No cap. Rows are built by `build.py` in this folder.

## Per paper

- 184 (PMC6718019): added 4 rows (-7 to -10).
  - -7: Table 3, disease control, AEg vs non-AEg.
  - -8: abstract, drug-related ILD by preexisting IP (6/12 vs 3/49, P = 0.001). The paper does not name the test. The methods name chi-square only for AEg vs non-AEg. The p fits Fisher exact (0.0010). `method_reported` = unspecified, quote = none.
  - -9, -10: ILD by preexisting ILD in each drug group. The text gives only % (83% vs 7%, P = 0.002; 17% vs 6%, "not statistically significant"). Counts rebuilt from Table 5 (patient list) and Table 1 (preexisting disease per drug). The values are unique integers. -10 has no printed p: `reported_p` empty, `reported_significant` = false.
- 185 (PMC9236844): added 6 rows (-7 to -12), all Table 2 (PRP interval groups). Orientation as the old rows: rows = levels, columns = groups. EZD grade is 3 x 3 (`contingency_rxc`).
- 186 (PMC11190074): added 9 rows (-7 to -15).
  - Table 3: 4 tests per duration column. The bottom p row has 2 cells that span 2 columns each (0.843, 0.069), and the last column (0.100) spans all. I read them as MET vs HET on pooled columns (0-24 months, >24 months, all). The printed odds ratios (1.1, 2.7, 1.9) fit the pooled tables. MET 67 and HET 75 agree with the discussion.
  - -14: sex vs NEDA-3. p = 0.002 is in the results; the counts (21/46 vs 21/105) are in the discussion. Figure 1 legend names "Chi-square test/Fisher's exact test".
  - -15: EBNA-1 titer decrease, PIRA vs RAW (3/15 vs 11/15, p = 0.006, OR 11.0). The text says it stays significant after Bonferroni correction; the printed p looks unadjusted (chi-square 0.0034, Fisher 0.0092).
  - Not recorded: relapses <=1 and Gd+ lesions vs NEDA-3 (p only, counts in a figure), DR4 tests (p and OR only), Table 2 means.
- 192 (PMC2879846): added 12 rows (-5 to -16). Tables 1, 2, 4, 5 are images. I downloaded them from PMC (img/) and read them.
  - Table 2 prints "<= National income" n = 349. Table 1 prints 341, and the 3 income groups of Table 1 sum to 1,009 only with 341. The Table 2 percentages (5.9, 7.6) also fit 341. Rows -7, -8 use 341. With 341, the 2 x 2 chi-square gives p = 0.0501 and 0.1211, equal to the printed 0.05 and 0.121. "Unknown" income is left out (the text says 2 income groups).
  - -5: education, Rome II: text says not significant, no p. `reported_p` empty, `reported_significant` = false. -6: Rome III, footnote mark b (p < 0.05).
  - -9, -10: Table 4, subtype by gender, footnote marks a, b (p > 0.05).
  - Table 5 (groups A, C vs B): the footnote marks are on single cells. The layout is an interpretation. -11 (A vs B, age): 2 x 2 "15-29 vs older" gives 0.0013 (printed 0.001); the 2 x 4 gives 0.0030. -12 (C vs B, age): the 2 x 4 gives 0.0172 (printed 0.017); the 2 x 2 ">=50 vs rest" gives 0.0022. I used the layout that fits the printed p in each case.
  - -13: education A vs B: text only ("no significant relationship ... group A and C"), no p. -15, -16: income, "not significant (p > 0.05)" for all groups; Unknown left out as in Table 2. -15 has a cell < 5, so the methods rule gives Fisher exact: `method_reported` = exact.
- 195 (PMC12068764): added 7 rows (-7 to -13).
  - -7 to -12: rest of Table 1. Lymphovascular invasion: the non-relapsed column sums to 39 of 42 (no "no information" row). Recorded as printed.
  - -13: ERalpha protein expression vs relapse, from the results text (P = 0.40). Read as negative vs positive (2 x 2 chi-square 0.397; 2 x 4 gives 0.444). The test is not named for this comparison: quote = none.
  - Not recorded: hypergeometric enrichment tests (Table 2; gene universe not printed); ERalpha by grade (OR and p only).
- 196 (PMC8790035): added 2 rows (-7, -8): depression score and employment status (2 x 6), Table 1.
- 200 (PMC10205470): added 2 rows (-7, -8): sleep and BMI status, Table 1. papers.csv gave 9 tests; I find 8 chi-square tests in Table 1. Table 2 p-values come from logistic regression (not in scope).

## Quotes of old rows

- All 40 old rows have a quote. No method or test correction is necessary.
- 184-1, -2: Table 2 footnote "* Fisher's exact test.". 184-3 to -6: methods sentence (chi-square or Mann-Whitney).
- 192-1 to -4: methods sentence (chi-square, Fisher if a 2 x 2 cell < 5). All 4 old tables have cells >= 5, so asymptotic is correct.
- 195: the methods name "Pearson chi-squared test" and the footnote "chi-squared test". The p = 1.000 values suggest a Yates correction, but the method is still asymptotic.

## Token check

`check.py` gives 8 failures. All are expected:

- 186-13: count 53 is a sum of Table 3 columns (derived).
- 192-5, -6, -7, -8, -11, -15, -16: counts are derived (subjects - IBS cases, group n - count) or come from image tables (Tables 1, 2, 5), so they are not in the XML text.
  All reported p-values and all quotes pass.
