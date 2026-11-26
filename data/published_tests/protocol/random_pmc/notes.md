# random_pmc: notes of the four readers (parts a-d, ranks 1-100, 101-200, 201-300, 301-400)


## Part a

# random_pmc, part a (ranks 1 to 100)

## Method

- Ranks 1 to 100 of `protocol/random_pmc/sample.csv`, in increasing order. All 100 ranks are in `papers.csv`.
- Full text: Europe PMC `fullTextXML`, in `src/`. For ranks 11 and 79, Europe PMC gave HTTP 500 three times.
  For these two ranks, the full text is the NCBI PMC efetch XML (`src/*_ncbi.xml`).
- For each paper: a script printed each paragraph that names a test, and each table caption and footnote.
  Then I read the tables with tests.
- At most 6 rows per paper, in the order of the text (tables in order, then rows in reading order).
- Orientation of `counts`: rows are the two groups (or the two levels of a binary variable when the groups
  are more than two). The `notes` column of each row gives the orientation.
- After the work, a script checked that each printed count of an `exact` row and each `reported_p` occurs in
  the full text. No row failed.

## Decisions that apply to more than one paper

1. Test not stated per row ("chi-square or Fisher as appropriate"): `test_reported` says so,
   `method_reported = unspecified`, `exact_stat = chisq`.
2. Test not named at all for a comparison (ranks 3, 19, 32, 57 partly): not counted as in scope, except when
   the abstract or a table footnote names it (rank 22: chi-square named in the abstract).
3. Only asterisks or letters (ranks 4, 96): `reported_p` = `n.s. (no asterisk)` or `<0.05 (letter a)`, with
   `reported_significant`.
4. Hardy-Weinberg tests (ranks 36, 51): `gof_multinomial` with `null_probs` from the allele frequency of the
   same counts (estimated parameter; the df used by the paper is not stated).
5. Counts printed only as percentages of large groups (ranks 52, 58, 62): status `no_counts`, rows in
   `sizes.csv`.
6. Mann-Whitney on ordinal scores without per-level counts (ranks 28, 75, 78, 100): status `no_counts`.
   Only rank 78 has `sizes.csv` rows (scale 0-3 stated, n = 17 per subgroup).

## Unclear cases

- Rank 3: proportions of low-risk patients compared between two models on the same cohort (paired data), test
  not named. Status `no_counts`.
- Rank 13: chi-square "comparison of proportions" of yes / no answers in one sample; null 0.5 assumed. Row 6 is
  a binary variable (obesity) tested by Mann-Whitney according to the table footnote (`rank_ties` with 2 levels).
- Rank 23: article type is review, but it reports the analyses of the research network. Status `no_counts`;
  it can also be `not_research`.
- Rank 26: epicardial ablation in ICM: 5 = 11.36% gives a denominator of 44, not the 55 ICM patients.
- Rank 32: Table 1 (propensity-matched cohorts) prints P for 5 categorical variables without a test name.
  Not recorded (the test can be a matched-pair test).
- Rank 40: vaccinated 22 (9.0%) and 21 (9.0%) do not match the group sizes 119 and 116.
- Rank 57: the two recorded rows (rejection, graft loss by C1q-binding dnDSA) are read from the text. The
  grouping in Figures 1 and 4 can be different (for example with the no-DSA group).
- Rank 66: the printed p-values do not look consistent with the near-equal proportions in Table I.
- Rank 71: the PMCID is a correction notice. It gives the corrected Table 1 with one Fisher test.
- Rank 73: brief report on a trial; the printed risk difference (13.1%) does not match 21/114 - 13/111.
- Rank 76: categorical variables are compared with a z test for proportions (not in the test list; equal to
  the Pearson 2 x 2 test). Status `not_counts`. The owner can decide to add these tests (counts are printed,
  for example mRS 0-2: 130/213 vs 187/381, p = 0.005).
- Rank 77: the n/N denominators of Table 2 are not consistent between rows (rural + urban is larger than the
  age-group total). Counts copied as printed.
- Rank 81: Table 4 gives a second p-value for the factors of Table 2 (migration 0.0015 vs 0.012). Row 6 uses
  the Table 4 p-value with the Table 2 counts.
- Rank 84: counts printed, group sizes not stated (about 110 and 15). Status `no_counts`.
- Rank 89: some printed p-values do not look consistent with the counts (smoking 35 vs 27 of 53, p = 0.52).
- Rank 91: Table 2 has counts and the text says "significantly higher", with no p-value.
- Rank 98: about 34 chi-square tests; only one has counts (Table 7).
- `n_tests_on_counts` is an estimate when it starts with `~`.

## Part b

# random_pmc, part b (ranks 101 to 200)

## Sources

- Ranks 101 to 120: Europe PMC `fullTextXML`.
- Ranks 121 to 200: NCBI PMC efetch (`db=pmc`), because Europe PMC was slow (503 and long waits). The JATS
  content is the same. All 100 full texts were read; no paper has status `no_full_text`.
- Table images (JPEG from `pmc.ncbi.nlm.nih.gov/articles/instance/<id>/bin/`) were read for ranks 116, 146,
  179 and 192. The images are in `src/img/`.

## Rules applied

- Order of the first 6 tests: order of first appearance in the document (abstract, body text, tables in
  order, cells in reading order, row by row). When a test is in the abstract and in a table, it counts at
  its first appearance (ranks 108, 126, 133, 141, 192).
- `n/N` or `n (%)` with a known group size: the second column is `N - n` (`data_source` = derived).
- Counts rebuilt from percentages only when every value is a unique integer and the sums match
  (ranks 104, 141 IgM, 164, 175, 180). `data_source` starts with `rebuilt`.
- Mann-Whitney or Kruskal-Wallis on a measurement or on a score without per-level counts: not in scope.
  A count variable (for example swollen joint count) without per-level counts is treated as a measurement.
- Chi-square as model fit (SEM, CFA, likelihood ratio test, log-rank): not in scope.
- Survey-weighted tests (Rao-Scott, weighted %) with only unweighted n printed: `no_counts` (ranks 131, 156,
  171). Rank 197 prints weighted counts (rounded) next to the tests: recorded as `counts`, with a note.
- A test named in the methods, with counts printed but no result printed: `no_counts` with a sizes row
  (ranks 150, 163, 189, 199). Here "no_counts" means "no usable reported result", not "no counts".
- Tests with only "n.s." or significance marks: recorded with `reported_p` as printed (`<0.05`, `>0.05`,
  `n.s.`) and `reported_significant` when the p text alone does not give the decision (rank 186).
- Unclear test per row ("chi-square or Fisher"): `method_reported = unspecified`; `exact_stat` = prob when the
  stated rule (expected count < 5 or < 10) gives Fisher, else chisq.

## Unclear cases

- 113: only significance marks. "This group differed from the other two groups" read as two pairwise
  tests. This is an interpretation.
- 117: other Table 1 rows (sex, handedness, surgery) only "groups were similar"; not recorded.
- 146: chi-square = 129.84 on MR grade; the preoperative distribution is not printed. Sizes row assumes a
  2 x 3 table with n = 212.
- 149: Table 1 footnote letters look shifted (sex marked as Mann-Whitney U).
- 167: Mann-Whitney U on sex (binary), recorded as `rank_ties` with 2 levels.
- 178: H. pylori group labels differ between Tables I and II; group sizes printed with a footnote mark
  ("261" = 26).
- 179: group counts do not sum to the printed overall counts (female 68 vs 73, diabetes 60 vs 68); groups
  sum to 190 of 210 patients.
- 183: 4 tables rebuilt from the patient-level Table 1; the coding of "progression to epilepsy" (Yes or LGS)
  and "response" (ECR drug column) is an interpretation.
- 192: age tests (p = 0.001, 0.004) read as 2 x 4 tables; the text can also mean "30s vs the rest".
- 193: Kruskal-Wallis with 2 groups on ordinal ASM counts recorded as `rank_ties`.
- 108: abstract gives 110/112 for the intervention cure rate; Table 2 gives 107/109.

## Check against the full text

Every reported p and statistic in `tests.csv` was searched again in the full text. All match, except 3
p-values of rank 179, which come from the table image (checked on the image).

## Part c

# Notes, random_pmc part c (ranks 201-300)

Ranks 201-225 by the main agent; 226-250, 251-275, 276-300 by three workers with the same tools and rules. Counts marked 'derived' or 'rebuilt' were checked by hand; all other counts and reported p-values were found in the full text by an automatic token check.

## Ranks from w1

- 204 (PMC6711923): the chi-square tests compare susceptibility categories between methods. The paper does not give the table. Rows use the per-method category counts of Table 1 (data_source rebuilt). The data are paired (same 320 isolates); the test as written treats them as independent.
- 205 (PMC10080490): Tables 1-3 give counts by level (light, moderate, heavy) before and after; the statistic is labelled 't value' while methods say chi-squared. Rows use 2x2 (any level vs none, n=121 each). The data are paired.
- 214 (PMC2628659): the text says the gestation results 'for each of all three conditions' were not significant (P > 0.05). This can be one 3x5 test or three tests. One rxc size row is recorded.

## Ranks from w2


- 227 (PMC4994949): Table 1 gives no p-value for the chi-square tests. The footnote marks p<0.05 (*) and 0.05<p<0.10 (#). The dichotomous rows have no mark, so reported_p is ">0.10" and reported_significant is false.
- 230 (PMC10243793): Table 2, row Resected, column None gives 199 yes / 65 no, but the total column gives 115 yes. The values look swapped. Not recorded (only first 6 tests kept).
- 238 (PMC5558420): Tables 1-3 are images in the XML. The text gives only a few percentages. Status no_counts. The n of each test is not clear (189 hospitalized, 173 with obstetric data), so there are no sizes rows.
- 240 (PMC12470967): Table 1 labels age and BMI as chi-square tests (continuous data, not counted). Paprosky rows sum to 165/116, not 168/118. Table 3 group 2 sums to 127, not 118.
- 242 (PMC11900113): catecholamines, died group: 53 (79.4%) printed; 79.4% of 68 gives 54. Recorded 53 as printed.
- 245 (PMC11747001): Table 1 header gives n = 282 and 424 for the groups, but the columns sum to 1068 and 2131 (N = 3199). Counts recorded as printed in the cells.
- 246 (PMC10049287): family status row: X2=13.950 (df 5) is printed with p=0.833, which do not agree; total column for 'not married' is 173 but the cells sum to 114.
- 247 (PMC4152597): chi-square tests of genetic differentiation (DnaSP) are reported only in a supplementary PDF (Table S2). The number of tests (~8) is estimated from the comparisons in Table 1. Status no_counts, no sizes rows.
- 250 (PMC11461400): Table 4 first two rows (in person, phone) give % that fit a BCBA denominator of 265, not 276. 'No' counts for these rows are rebuilt from % (data_source rebuilt). Table 3 Mann-Whitney tests (ordinal, 13) have percentages only; no sizes rows written because the paper has status counts.

## Ranks from w3

- 254 (PMC10458076): hospitalised vs outpatient test printed with p = 0.0125 (results) and p = 0.0129 (discussion); 0.0125 recorded. Breastfeeding tests: the 2x2 tables are my reading of the text (positivity by breastfeeding group, from Table 1).
- 258 (PMC9697786): NAS histology scores (ordinal) are in Figure 1a only; the paper says all group differences use Wilcoxon rank-sum. Classified not_counts because no applied test on NAS is reported in text; this is a borderline case (could be no_counts).
- 259 (PMC10357735): Tables are JPEG images in the XML, only the text test was recorded. Text says 26/47 = 60.5% (26/43 = 60.5%), and p = 0.049 'not reaching statistical significance'. reported_significant left empty.
- 260 (PMC3079135): tables are images. Counts rebuilt from percentages of the completers (36, 38). The anti-platelet test (p=0.194) has an unclear table; recorded as dual / triple / rest.
- 262 (PMC3678010): all tables are images. One 2x2 derived from text (7/7 ventilated died, 7 deaths in 16). Printed P = 0.001 may not match the derived table; derivation could be wrong.
- 267 (PMC7922265): two-choice settling GOF tests, counts in a figure only. n per test is not stated (only settled larvae count, max 60), so no sizes.csv rows.
- 273 (PMC8169134): Table 3 counts do not add up to the group sizes (no health problems n=118, with n=85) and several percentages do not match counts. Counts copied as printed. Sex row has counts but no test result; not counted.
- 274 (PMC6702729): chi-square tests (Tables 1-2) have no printed p; recorded with reported_p empty and reported_significant=false from text. Table 3 p-values come from logistic regression, not recorded.
- 275 (PMC10273357): Table 1 percentages do not match counts; counts sum correctly to the age-group sizes. Unclear if 'without response' rows were in the chi-square; all rows recorded.

## Ranks from w4


- 276: the counts of the 3 chi-square GOF tests are derived from % and n. The printed X2 values agree with the derived counts. The 4 binomial tests are not in the list of tests, so they are not counted.
- 283: the test of incidence men vs women can be a chi-square on cases / population or a rate test. The method is not clear. Status no_counts, no sizes row (n not known).
- 286: GWAS per-SNP chi-square statistics (393,143 SNPs, n = 4862) are used, but the paper does not state the type of test (allelic or trend). Status no_counts. No sizes row because k is not known.
- 291: all counts in Tables 1-2 are multiples of 5. Some 'Sum' cells do not agree with the row (PLUNC in Table 1, PCNA in Table 2). Empty score columns (0, 0) are dropped from the recorded tables.
- 292: 2 chi-square tests (clusters vs outcome), data not shown. The number of baseline samples in the clusters is not stated, so no sizes row.
- 293: Table 1 row 'Lymphocyte/neutrophil >2.53' gives total 119, but the group counts sum to 247. This test is counted, not recorded.
- 294: marital status, cases row sums to 108, not 109. Recorded as printed.
- 295: Table 1 has no p column. The p values come from the Results text. The text order of tests is used. Sex is not recorded: the counts do not agree with the group sizes (missing answers). 'No response' rows are kept as printed. The radiation experience test has no printed p (text: not significant).
- 297: Table 1 has many 'Overall' cells that do not equal the sum of the 3 groups; the stroke row repeats the heart failure counts. The group counts agree with the group %, so the group counts are recorded.


## Part d

# Notes, random_pmc part d (ranks 301 to 400)

## General decisions

- Tests on counts with printed counts but with a test that the paper does not name (for example a Table 1 with "NS" and only quantitative tests in the methods) are recorded with status `counts` and `test_reported` "test not named". Ranks: 313, 325.
- "chi-square or Fisher exact as appropriate" without a statement per row: `method_reported` = `unspecified`, `exact_stat` empty.
- Counts "no" = group n minus "yes" are marked `derived` in `data_source`.

## Unclear cases per paper

- 303: Table 2, gender: the SM+DBR column sums to 62, the group n is 63. Recorded as printed.
- 304: same 50 trainees in the two compared attempts (paired data), but the paper used chi-square. Counts rebuilt from percentages of 50.
- 311: SES and diabetes preparedness have one p per level; the test is not clear, and the p-values do not fit a 2 x 2 test per level. Not recorded. Gender counts do not agree with the printed percentages. Not recorded.
- 312: "no formal schooling" percentages do not agree with the counts and group sizes. Recorded with group n as denominators.
- 318: post hoc pairwise p-values are in a column titled "Bonferroni-adjusted", but they look unadjusted.
- 323: the layout of the chi-square tests is not clear (positives by group only). Recorded as positive/negative x group with totals from Table 1. The printed p = 0.03 for sex can come from another layout.
- 330: Table 3 shows the experimental group pre vs post (same subjects), but the text gives p = 0.001 for experimental vs control after the program; the control counts are not printed. Recorded as Table 3.
- 339: the tables are images. The text gives part of the counts only. Recorded in sizes.csv (status no_counts).
- 342: GO / KEGG enrichment by Fisher exact test, shown in figures only. No counts and no table sizes in the text, so no sizes.csv rows. n_tests_on_counts is an estimate.
- 343: DHS survey; the printed counts are weighted and rounded, the chi-square is likely design-based. Recorded as printed with a note.
- 346: Table 2 gives counts and p-values for categorical variables, but the p-values come from univariate logistic regression (crude OR). No in-scope test: not_counts.
- 348: counts rebuilt from one-decimal percentages of the group N. Diagnosis item: X2 = 0.82 does not fit p = 0.775. Family item: Table 1 p = 0.56, text p = 0.856.
- 356: only the significant chi-square results are printed (Table 3), no counts. Answer categories of the items are not stated; sizes use k = 2 (correct / incorrect) as an assumption. n = 473 is the whole sample.
- 371: Table 1, MV use in the middle tertile printed 76 (5.7%), very different from the other tertiles (58.9%, 66.0%). Probably a typo; recorded as printed.
- 377: the tables are images. The text gives no chi-square result. Classified not_counts; the image tables can hold tests that were not read.
- 378: Table 1 prints pERK 65/108 (58.3%), but 58.3% and Table 2 give 63. Recorded as printed.
- 380: chi-square table rebuilt from the text. Group 2 size (86 ears) does not fit the printed 4.7% for 1 ear.
- 381: baseline constipation test (19/19 vs 15/15, p = 0.67) has one empty column; not recorded, counted in n_tests_on_counts.
- 385: genome-wide Fisher tests on read counts in a software paper. n_tests_on_counts is a rough estimate; no table sizes are given.
- 397: chi-square tests of independence between raters; the cross-tables are not printed. sizes.csv uses k = 2, r = 2, n = 283 as an assumption.
- 398: habits and comorbidity rows in Table 1 overlap (the both-row is also counted in the single rows). Recorded as exclusive categories rebuilt by subtraction; the layout of the paper test is not clear.
- 399: diabetes row skipped (denominators differ; the LCS denominator cannot be derived from 0 (0.0%)). The next tests with counts were recorded.

## Checks

- Each count recorded as "exact" was found as a token in the full text, and each reported p-value was found in the text (automatic check, all rows pass).
- 318: the 3-group sex table was first written with 3 rows; it is now 2 rows x 3 groups.
- 356: the sizes row for "smoking habit" was removed (number of levels not stated).
