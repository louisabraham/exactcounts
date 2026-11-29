# random_pmc, part new_a4 (ranks 716 to 820, stratum A)

## Method

- Ranks 716 to 820 of `protocol/random_pmc/sample.csv`, in increasing order. All 105 ranks are in `papers.csv` (stratum A).
- Full text: NCBI PMC efetch (`db=pmc`), Europe PMC `fullTextXML` when efetch gave HTTP 429. The XML files are in `src/`.
  Rank 807 is a conference abstract: the Europe PMC XML has no body (abstract only). It was classified from the abstract.
- Table images (JPEG from `pmc.ncbi.nlm.nih.gov/articles/instance/<id>/bin/`) were read for ranks 732, 752, 781, 782,
  793, 799 and 802. The images are in `src/img/`.
- For each paper, a script printed the sentences that name a test, the figure legends and the tables with their
  footnotes. Then I read the tables with tests and the results text.
- No cap: every in-scope test with printed counts is recorded. Rows of tests without printed counts (sizes rows,
  `counts_public = false`) follow the rules of ranks 1-400.
- Rules of `protocol/random_pmc/notes.md` apply: derived counts (`no = n minus yes`) are marked `derived`; counts
  rebuilt from percentages only when every value is a unique integer (`rebuilt`); chi-square tests of trend,
  model fit (Hosmer-Lemeshow, SEM, probit), McNemar, kappa and logistic regression are not in scope;
  "chi-square or Fisher as appropriate" gives `method_reported = unspecified` and an empty `exact_stat`.
- A test for categorical variables that the paper does not name (ranks 780, 791) is recorded as "test not named",
  `method_reported = unspecified`, as in part d of ranks 1-400.
- `method_quote`: copied from the full text (from the XML text, white space normalised). When the table footnote
  names the test, the methods sentence and the footnote are joined with `|`.
- When a printed table gives two different values for the same cell, or the counts do not fit the group size,
  the counts are copied as printed and `notes` says so.

## Unclear cases per paper

- 716: Table 2 compares the same 56 participants at two surveys with a chi-square test (paired data, tested as
  independent groups).
- 719: only the chi-squared test is named. Table 1 tests and the comparisons of FDG-PET/CT vs CA 15-3 in the same
  71 patients (paired data) are recorded as "test not stated", `unspecified`.
- 720: two chi-square tests (HOES vs diagnosis); cross-tables not printed. Sizes rows assume 4 HOES classes x 2
  diagnoses, n = 40.
- 721: Fisher tests on sex and age; the text says "no statistically significant difference" (no p). The unknown
  sex / age rows are left out (assumption).
- 723: percentages fit denominators 53 and 86, but the category counts sum to the group sizes 56 and 83 of the
  header. The derived counts use 56 and 83.
- 728: PD vs 1:1 age- and sex-matched controls, tested with chi-square as independent groups.
- 730: daily alcohol consumption recorded as 2x3 without "unknown": the 2x3 Pearson p (0.155) fits the printed 0.16.
- 738: GAHT-MAST "gender you want to be" printed as 100 (100%) with n = 64; employment column sums to 61.
- 744: total COVID-19 male/female (88/120) looks swapped against the severity columns (120/88). Copied as printed.
- 745: chi-square tests on stripe direction and sex named, no result printed (`counts_no_result`).
- 749: Table 1 tests on "missing data" rows are recorded (3 rows). The breastfeeding denominators exclude missing data.
- 757: resistant counts rebuilt from n and one-decimal percentages (values such as "(13)" read as 13.0). All 30 rebuilt
  tables give the printed X2 exactly.
- 763: donor rows sum to 51 and 48 instead of 50; the occupation p (< 0.001) does not fit 27/50 vs 23/50.
- 770: the "difference in proportion" tests are recorded as one-sample chi-square tests with a null of equal
  proportions (assumption). Table 3 (Kessler vs Wellinger tools, P < 0.05 per variable) has an unclear layout and is
  not recorded.
- 773: Table 5 p-values do not fit a Pearson chi-square on the printed n/N. They look like p of the unadjusted
  risk ratios (log-binomial models clustered on utility and event). Recorded with `method_reported = unspecified`
  and `reporting_error_manual = not_checkable`. The two "missed school/work" p of Table 4 look like Wilcoxon tests
  on days; not recorded. Table 2 (percentages only) not recorded.
- 778: 8 chi-squared tests printed as one statistic chi2(1, 90) = 57; the sizes row assumes 2x2 with n = 90.
- 780: methods name only the Mann-Whitney U test for two-group comparisons; the categorical rows are "test not
  named". mMRC (ordinal) is recorded as a 2x6 table with the "missing" column, as printed with its p.
- 781: Saudi "absent" printed 236 (43.5%) with a total of 604; 263 fits the percentage and the total. Ageusia cells
  do not sum to the printed totals. Copied as printed.
- 782: only whole percentages printed (image tables); sizes rows. The perioperative mortality comparison by centre
  volume has no named test.
- 785: PCI and CC-score are recorded without the "missing" column. The two pairwise grade tests (HAMN vs LAMN,
  adenocarcinoma vs LAMN) are read as 2x3 tables; this is an interpretation.
- 788: the two "linear-by-linear association" tests (HIV, SCA) are trend tests, not recorded. Table 1 gives
  305 / 65 for the age score, Table 3 gives 305 / 95.
- 791: the male row (134 (21.1), 198 (17.9)) does not fit the group sizes 1408 / 332; not recorded.
- 793: control G allele printed 46 (18.0%); 32 fits the percentage and the genotypes. Non-DM GG row not printed,
  derived (GG = 8, as in Table 5). The text says both groups are in Hardy-Weinberg equilibrium; the two HWE rows
  are recorded with `reported_significant = false`, but the counts do not look in equilibrium.
- 796: ccRCC CD10 printed 84/90 and 5/90 (sum 89); Table 2 gives 6 negative.
- 799: Table 5 is a literature review of other studies (not recorded). Table 7 compares propensity-matched groups
  as independent groups. Several printed p do not fit the counts (for example lymph node, HER-2 after matching).
- 806: fiber 0/58 vs 8/58 is printed with p = 0.315.
- 814: TNM stage, high-expression row printed 45 (66.2) and 46 (33.8) (sum 91, group n = 68).
- 816: Table 5 (one vs two doses) and Table 8 (unilateral involvement, CT severity) have p < 0.05 marks with an
  unclear layout; not recorded. Table 6 prints df = 1 for a 2x3 table. The methods name no test; the quote is the
  line under each table.
- 819: APOE e4 denominators (366, 253, 215) come from the printed percentages and sum to 834, not 835.
- 735, 741, 747, 752, 754, 760, 779, 787, 800, 808, 820: tests on counts exist, but the counts and the table size
  are not in the full text (figures, supplements). Status `no_counts` without sizes rows.
- 776: methodological review (`not_research`). 792, 797: study protocols (no results, `not_counts`).

## Checks

- `new_rows.csv` (609 rows: 575 with counts, 34 sizes rows) and `papers.csv` (105 rows) load with `csv.DictReader`;
  every `counts` and `null_probs` cell is valid JSON. Ids are unique and not in `inputs/*.csv`.
- Token check (each count and each reported p searched in the full text): 305 rows fail, all for a known reason.
  - derived counts (the "no" column is not printed): 719 (1 row), 723 (3), 728 (11), 730 (5), 731 (5), 749 (14),
    770 (3), 771 (1), 773 (78), 780 (16), 788 (16), 789 (2), 791 (2), 818 (13), 819 (3). In these rows only derived
    values are missing; every reported p is found.
  - rebuilt from percentages: 757 (30 rows).
  - table images (counts and p not in the XML text): 781 (10), 793 (28), 799 (34), 802 (30).
- Quote check: every `method_quote` part occurs in the full text (white space normalised). No failure.
- A Pearson / Fisher recomputation was compared with each printed p (only to find transcription errors). The
  mismatches were read again in the source; they are printed values (listed above), not transcription errors.
