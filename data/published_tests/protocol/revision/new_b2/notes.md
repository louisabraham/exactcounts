# Notes, part new_b2 (stratum B, ranks 56 to 164 of `protocol/random_pmc/sample_b.csv`)

## Method

- 109 papers, ranks 56 to 164 of `sample_b.csv`, in increasing order. All 109 are in `papers.csv` (column `stratum` = B).
- Full text: NCBI PMC efetch (`db=pmc`), with Europe PMC `fullTextXML` as fallback (`scripts/fetch.py`). All 109 full texts were
  fetched (`src/<rank>_<pmcid>.xml`). No paper has status `no_full_text`.
- For each paper, `scripts/dump.py` printed the sentences that name a test, every table with its footnotes, and the figure
  legends that name a test. I read the tables and transcribed the counts by hand into `scripts/rows.py`
  (one block per paper). `scripts/gen.py` writes `new_rows.csv` and `papers.csv` from these blocks.
- One table image was read: rank 87, Figure 1 (pie charts with counts), saved in `src/img/`.
- No cap: every in-scope test with printed counts is recorded.
- The rules of `protocol/random_pmc/notes.md` were applied. In particular:
  - `n (%)` with a known group size: the "no" column is n minus yes (`data_source` ends with `derived: n minus yes`).
  - "chi-square or Fisher as appropriate" without a statement per row: `method_reported = unspecified`, `exact_stat = chisq`.
    When the paper states a rule (rank 68: Fisher when n < 40, an expected count < 1 or an observed count <= 1),
    `exact_stat` follows the rule (`prob` or `chisq`).
  - Tests that the paper does not name (ranks 66, 106): `test_reported` says "test not named", `method_quote = none`.
  - p-values that come from logistic or Poisson regression (odds ratios, prevalence ratios) are not in scope.
  - Counts rebuilt from percentages only when every value is a unique integer (ranks 81, 161) or from patient-level
    tables (rank 100); `data_source` starts with `rebuilt`.
  - Tests without printed counts: sizes rows (`counts_public = false`) when the table size is clear
    (ranks 67, 77, 83, 109, 116, 137, 155); 24 sizes rows in total.
- `method_quote`: the sentence of the methods, the table footnote or header, or the results text that names the test.
  Two places are joined with ` | `. Location values as in BRIEF.md.
- Decimal commas (rank 124) are written with a dot in `reported_p`; `reported_statistic` keeps the printed text.

## Checks

- `scripts/check.py` (token check): every count of a row that is not `rebuilt`, every `reported_p` number and every
  `method_quote` piece was searched in the full text (white space normalised). Result: 4 rows fail, all expected:
  - b87-1: counts read from the Figure 1 image; the "negative" row is age-band n minus RAS (derived).
  - b149-1, b149-7, b149-12: the 25-34 age row is not printed and is derived as n minus the other two age rows.
  - The 19 `rebuilt` rows are not token-checked (b81-1, b98-9, b100-1..3, b131-24..35, b161-14, b161-15).
- All method quotes were found verbatim. 34 rows have `method_quote = none` (ranks 66 and 106).
- `new_rows.csv` and `papers.csv` load with `csv.DictReader`; every `counts` cell is valid JSON; the 887 ids are unique and
  none exists in `inputs/*.csv`.
- A recomputation of the asymptotic p (and Yates / Fisher for 2 x 2) was compared with the printed p to find
  transcription errors. The remaining differences come from the papers (listed below), from exact or Monte Carlo
  r x c tests, or from rounding. This check showed that ranks 133 and 162 excluded the 'Unknown' level; the rows were
  changed to exclude it (this reproduces the printed p-values).

## Decisions that apply to more than one paper

1. Survey tables with a "Missing" level (rank 149) or "Unknown" level (ranks 133, 162): the level is excluded.
   For rank 162 and 133 this reproduces the printed p. For rank 149 it was not checked against p (all p < 0.001).
2. Within-table duplicates (rank 124: the same region table tested twice with different χ²; rank 161: smoking row
   repeats the hypertension counts) are recorded as printed, with a note.
3. Counts that do not fit the printed percentages or group sizes are copied as printed, with a note
   (ranks 56, 72, 98, 115, 131, 144). When the percentages fit another denominator and the denominators sum to the
   group total, the denominator from the percentages is used (rank 79).
4. Paired or overlapping groups tested as independent are recorded as the paper did (ranks 88, 108).

## Unclear cases per paper

- 56 (PMC12754348, counts, 49 rows): Tables 2-3, survival vs mortality; Table 4 p-values from logistic regression (not counted); bile leakage total 5 does not match 9 + 5
- 57 (PMC12809116, not_counts, 0 rows): log-rank, Cox, Mann-Whitney and Kruskal-Wallis on ctDNA levels (continuous); Table 1 response counts without a test
- 58 (PMC12849465, not_counts, 0 rows): t-test, Mann-Whitney, ANOVA, Wilcoxon on expression (continuous)
- 60 (PMC13074912, not_counts, 0 rows): no statistical test on counts; goodness of fit only as R2
- 61 (PMC13679224, counts, 8 rows): Table 1 unmatched cohort tested (matched cohort: SMD only); Table 2 binary outcome p-values look like logistic regression (footnote: ORs from logistic regression; 0.046 for 26/299 vs 41/299 does not fit chi-square or Fisher) and are not recorded
- 62 (PMC12837424, not_counts, 0 rows): Wilcoxon rank-sum tests of site differences on scale scores (continuous); robust regression
- 63 (PMC13814303, counts, 1 rows): Table 2 score grades by screen time: counts without a test
- 64 (PMC12608244, not_counts, 0 rows): chi-square named in methods only; results are paired t / Wilcoxon on continuous data and Spearman correlations
- 65 (PMC13266435, counts, 76 rows): Table 3: ACT control levels (3 groups) within ICS users and within non-ICS users; one test per variable and stratum
- 66 (PMC13366720, counts, 28 rows): Tables 1-2: P for categorical variables, test not named (methods name only R, LASSO, logistic regression, Hosmer-Lemeshow)
- 67 (PMC12815412, no_counts, 1 rows): chi-square of weight status by sex printed with percentages only; 69.4% of 191 girls is not an integer count, so the counts cannot be rebuilt; sizes row
- 68 (PMC13107720, counts, 72 rows): Tables 1-4 and 6 by age stratum; exact_stat from the stated rule (Fisher when n < 40, expected < 1 or an observed cell <= 1); 3 N/A cells not tested
- 69 (PMC13364552, counts, 10 rows): Table 1 training set; Table 2 logistic regression not counted
- 70 (PMC12875853, not_counts, 0 rows): Mann-Whitney / Wilcoxon on lipid abundances (continuous)
- 72 (PMC13044996, counts, 32 rows): Table 1 derivation vs validation; Table 2 by three outcomes. Table 2 has many inconsistencies: several printed p-values do not fit the counts (sex by LOS 97/212 vs 138/240, p = .626); the stroke and CKD rows of the died/survived columns look swapped (their sums match the other variable); LOS stroke and CKD rows do not sum to the Table 1 totals; readmission hypertension 74 (80.6) and smoking 79 (21) do not fit n = 340. Counts copied as printed.
- 73 (PMC13507155, not_counts, 0 rows): chi-square only as SEM / CFA fit statistic
- 74 (PMC13139797, counts, 4 rows): research letter with original data; Table 1
- 75 (PMC13465604, counts, 15 rows): Table 3 Mann-Whitney on numbers of problems per patient (0-4) without per-level counts, not counted; Tables 4-5 Poisson regression
- 76 (PMC13564460, not_counts, 0 rows): Mann-Whitney / Wilcoxon on water parameters and alpha diversity (continuous)
- 77 (PMC12995492, counts, 7 rows): Table 2 Fisher tests read from Table 1 counts (N1 column all zero, dropped); Table 3 Pearson chi-square vs Western cohorts: Western counts only in pie charts (Figure 2A), sizes rows; per-subtype Fisher tests of the Figure 2A bar chart not counted (no counts)
- 78 (PMC13269325, not_counts, 0 rows): Mann-Whitney on blood gas analytes (continuous); descriptive reference intervals
- 79 (PMC13072997, counts, 14 rows): Table 3 subgroup denominators: the percentages fit denominators that differ from the Table 2 subgroup sizes for some non-epiblepharon age groups (for example 2 (12.5%) gives 16, Table 2 gives 15); the percentage-implied denominators sum to the group totals and are used
- 80 (PMC13138217, counts, 21 rows): Table 3: shisha 4 (11), other 18 (14) and 'close family do not smoke' 202 (44) have unknown denominators (percentages do not fit n = 497): counted, not recorded; Table 3 males 10 + 283 = 293, not 296; Table 4 logistic regression
- 81 (PMC12707705, counts, 1 rows): tables are images (literature review); GTR 47.4% vs 10.5% of 19 per group rebuilt (unique); GTR >10 cm3 subgroup (41.2% vs 0%, p = 0.008) control n not stated; GTR by year (p = 0.127) groups not stated
- 82 (PMC13347602, counts, 5 rows): Table 2: in the sex and smoking rows the two count columns are in the order MCI, NC (percentages fit n = 301 first); recorded with the correct groups. Printed p-values carry footnote marks (0.0482) = 0.048, test 2)
- 83 (PMC13167856, no_counts, 2 rows): chi-square tests of wheeze recordings by age group and location, manual (n=271) vs AI (n=217): counts only in Figures 2-3; parents vs physicians quality test (p = 0.421) with percentages only and no denominators (no sizes row)
- 84 (PMC12690229, counts, 5 rows): Table 1 chi-square (header 'χ2 (p)'); region colectomy column sums to 2235 of 2236; Tables 2-3 Cox regression
- 86 (PMC12871571, not_research, 0 rows): Current Protocols method article (article-type other); Wilcoxon posterior p-values per feature; no test on counts
- 87 (PMC13138597, counts, 1 rows): Figure 1 is a JPEG of pie charts with counts per age band (read from src/img/87_fig1.jpg); only the RAS by age-band test has a printed p (text). Other mutation groups by age band: overall P per group not legible / not printed. Bethesda (X2 = 18.08) and histology (X2 = 4.64) tests: counts in supplementary tables S9-S10 (PDF, not read)
- 88 (PMC12964099, counts, 2 rows): Table 5 CT vs E-FAST (largely the same patients, tested as independent groups); E-FAST vs no E-FAST tests (hemodynamic instability 50% vs 32.1%, ventilation, vasoactive drugs) have percentages that do not give unique counts of 149 / 53: counted, not recorded; E-FAST vs CXR sensitivity tests without counts
- 89 (PMC13573426, counts, 13 rows): Table 1 baseline by 4 arms; outcome tables continuous
- 91 (PMC13473679, not_counts, 0 rows): Mann-Whitney on eye-tracking features (durations, numbers of fixations per trial without per-level counts)
- 93 (PMC13423191, not_counts, 0 rows): KS goodness-of-fit of a power-law exponent on simulated network degrees; no counts printed
- 94 (PMC12782728, not_counts, 0 rows): chi-square / Fisher named in methods; no group comparison of counts reported in the main text (regression on aortic angulation; group data in supplement)
- 95 (PMC12636963, not_research, 0 rows): trial protocol, no results
- 96 (PMC13151177, counts, 48 rows): Table 1 unweighted P recorded (IPW-P not, weighted); Table 3 eradication by factor within regimen: eradicated counts from Table 3, level sizes from Table 1 (percentages agree to 0.1); 3 Table 3 tests not recorded because the percentages do not fit the Table 1 sizes (income EBAL 171 (85.9) of 196; smoking EBAF 101 (87.1) / 18 (90.0) of 117 / 21; shared tableware EBAT 59 (84.7) of 59); Table 4 single adverse events have no test
- 98 (PMC12954339, counts, 9 rows): statistics printed with the mathematical italic chi sign (𝜒2), written here as χ2; several statistics do not fit the counts (male 1641/2083 vs 588/831, χ2 = 3.06); symptomatic UTI fosfomycin 48 (8.2%) does not fit n = 831 (5.8%); injection ADR fosfomycin printed 'Not applicable' (oral drug), read as 0
- 100 (PMC13635032, counts, 3 rows): the categorical comparisons are in supplementary tables 4-5 (not read); 3 tables rebuilt from the patient-level Tables 1-2 (LOF group from 'Number of LOF variants' >= 1, ORT presence from the ORT column); this coding is an interpretation
- 101 (PMC12955080, not_counts, 0 rows): Wilcoxon tests and correlations on ICC values (continuous)
- 102 (PMC12658689, not_counts, 0 rows): Table 4 footnote labels the p-values 'chi-square' but the compared values are means of CBC parameters (continuous); no test on counts
- 103 (PMC13507105, counts, 15 rows): Table 1 by PFI tertile; level counts sum to 4060 for variables with stated missing data (footnote), so missing values look imputed; counts copied as printed
- 104 (PMC13545699, not_counts, 0 rows): log-rank tests and Kendall tau-b on time to onset; count tables (Tables 4-6) without a test
- 106 (PMC12841918, counts, 6 rows): categorical p-values without a named test (methods name Wilcoxon signed-rank and Mann-Whitney only); sex p = 0.835 fits the uncorrected Pearson chi-square; Table 3 screw grades without a test
- 107 (PMC13186079, counts, 1 rows): Table 1 sex test; p is FDR-corrected (pFDR)
- 108 (PMC12691272, counts, 2 rows): Table 5: each ultrasound method cross-tabulated with MRI on the same 41 fibroids (agreement data tested as association)
- 109 (PMC12808444, no_counts, 2 rows): chi-square tests men vs women on social isolation, loneliness, depression and concern; only overall percentages printed, no counts by sex; the printed 'x2 = 0.825' values look like p-values; sizes rows only for the two binary outcomes (category numbers of SI and L not stated)
- 110 (PMC12719530, not_counts, 0 rows): Mann-Whitney / Kruskal-Wallis on continuous measurements in mice
- 111 (PMC12834706, counts, 7 rows): Table 3 sex p printed '< 1.00'; Table 4 Fisher rows print a 'FET =' statistic; antipsychotic use rows (12 of 11 patients) not tested
- 112 (PMC13436977, not_counts, 0 rows): chi-square named in methods; no result of a test on counts reported
- 113 (PMC13704454, counts, 1 rows): one Fisher test in the text; poor-sleeper percentages by subgroup without a test result
- 115 (PMC13756986, counts, 8 rows): Table 2: methods say Mann-Whitney U for the ranked satisfaction data, but the table prints 'χ2 value' and 8.751 / 6.657 equal the Pearson chi-square of the 2x3 tables; recorded as chi-square. Several printed χ2 do not fit the counts (learning motivation 7.273, counts give 4.60; clinical thinking 6.977, counts give 1.67; clinical thinking percentages do not fit n = 30)
- 116 (PMC13365163, no_counts, 7 rows): chi-square balance tests of characteristics across the 4 vignette groups are in Supplementary Table 1 (not in the main text); sizes rows use the levels of Table 1 and 4 groups; Likert comparisons (Mann-Whitney in supplement) have no per-level counts and the group sizes are not stated
- 117 (PMC13043723, not_counts, 0 rows): Wilcoxon rank-sum on connectivity and volumes (continuous)
- 118 (PMC12634815, not_counts, 0 rows): Mann-Whitney on continuous parameters; sex counts without a test
- 119 (PMC13363354, counts, 1 rows): one Fisher test in the discussion text
- 120 (PMC13290973, counts, 4 rows): response row defines the groups (responders = CR/PR/SD), tested anyway
- 121 (PMC13426068, not_counts, 0 rows): Wilcoxon / Mann-Whitney / Kruskal-Wallis on cell frequencies (continuous)
- 123 (PMC13140671, not_counts, 0 rows): t-tests / Mann-Whitney on continuous measures; sex counts without a test
- 124 (PMC13445871, counts, 36 rows): Tables 5-8: answers (rows) by participant characteristic (columns); rows marked 'χ² (p (MC %95))' use the Fisher-Freeman-Halton exact test with a Monte Carlo p (footnote), the others Pearson chi-square; decimal commas in the paper written as dots in reported_p; Table 7 Q12 by region repeats the Table 6 Q4 by region counts with another χ²; Table 8 last two tests print the same χ² and p
- 125 (PMC13768792, counts, 4 rows): Table 2, enzalutamide arm, by docetaxel use within IGF ratio strata
- 126 (PMC13164876, no_counts, 0 rows): two-sided Barnard tests of response rates between groups and McNemar tests over time; results only as figure marks with counts in supplementary tables S33, S57, S67-S69 (not read); group sizes per comparison not stated in the text, so no sizes rows
- 128 (PMC13123613, not_counts, 0 rows): Fisher test named for frequencies in methods; no applied test on counts identified in text or legends; t / Wilcoxon / ANOVA on continuous data
- 129 (PMC12985639, not_counts, 0 rows): KS only as normality test; formula agreement on continuous data
- 130 (PMC12684575, counts, 17 rows): Table 1: 3 groups, row denominators from brackets; primary diagnosis test read as HLHS vs not HLHS (2x3), the subtype rows can also be part of the test (interpretation); Table 3: MH vs SH after excluding one centre
- 131 (PMC13446365, counts, 35 rows): Table 1 education: tertiary TB-DM printed 44 (6.8) in a row of 59 (4 fits), copied as printed; Table 3 lineage counts of TB-DM sum to 30, cohort n printed 29; L4 sub-lineage TB-only counts sum to 251, not 268 - 15 = 253; per-lineage and per-sub-lineage tests built as 'X vs other (classified) groups' with the others summed from the printed rows (footnote describes this for sub-lineages); nationality row has no p
- 132 (PMC13760421, counts, 5 rows): Table 1 site comparisons (χ² in the table text; discipline printed without df, study format with df = 2 for a 2x2 table); previous antibiotic use by institution (χ²(2) = 2.56) without counts by site: counted, not recorded
- 133 (PMC12958665, counts, 16 rows): Table 1 rows with an 'Unknown' level recorded without the unknown level (this reproduces the printed p-values; with unknowns the p-values do not fit); Table 3 IRR incidence: methods say chi-square for nominal variables, the abstract says Student's t-test; Table 5 IRR by 4 premedication combinations (row percentages)
- 134 (PMC13133814, not_counts, 0 rows): chi-square named for categorical variables; no applied test on counts reported in text (figures only, no counts)
- 135 (PMC13242949, not_research, 0 rows): trial protocol with empty result tables
- 137 (PMC12987048, no_counts, 1 rows): gender by group (12 HC, 8 MDD) chi-square p = 1.00; counts only in Figure 7 (image could not be fetched); sizes row
- 138 (PMC12955948, no_counts, 0 rows): chi-square tests of peri-ripple firing rates before vs after ripples (n = 3-4 neurons); spike counts only in Figure 2; the table layout is not stated, so no sizes rows
- 139 (PMC13414337, not_counts, 0 rows): chi-squared only as linear mixed model Wald statistics; PERMANOVA
- 140 (PMC13044518, not_counts, 0 rows): t-test / Mann-Whitney on continuous data
- 141 (PMC12935041, not_counts, 0 rows): Kuiper two-sample test on polarity angles (continuous); Wilcoxon on measurements
- 144 (PMC12895549, counts, 38 rows): Tables 7 and 9: characteristic levels (rows) by knowledge / practice level (columns); asterisk = Fisher, other rows χ²; professional title and IUD rows p = N/A; Table 8 and 11-12 p-values come with prevalence ratios (regression), only the two Fisher rows of Table 8 recorded; typos copied as printed: Table 7 OCP 'No' poor 2 (3.39) (13 fits n = 384), Table 9 OCP 'No' poor 5 (26.32) (60 fits)
- 145 (PMC12603956, counts, 2 rows): Table 7 dominant-eye tests; new-onset (-) row prints 12 (52%)/13 (48%) of 25 (percentages swapped)
- 146 (PMC13473583, not_counts, 0 rows): Mann-Whitney / Kruskal-Wallis on continuous measurements
- 148 (PMC13409911, not_counts, 0 rows): screen p-values and Mann-Whitney on numeric values; no test on counts table
- 149 (PMC13104484, counts, 40 rows): Table 1 by HIV status (negative / unknown / positive) for pooled data and 6 countries; unweighted counts; 'Missing' level rows excluded (unclear whether they entered the tests); the 25-34 age row is absent for pooled, Ethiopia, Malawi and Rwanda and is derived as n minus the other two age rows; Rwanda age (unknown column suppressed) and Ethiopia residence (urban only) not recorded; Rwanda wealth Q3 unknown cell blank, read as 0; Figure 1 screening tests by age group (percentages only) not recorded
- 150 (PMC13574668, not_counts, 0 rows): Wilcoxon rank-sum on GASS total scores (continuous)
- 151 (PMC12922145, not_counts, 0 rows): Friedman / Wilcoxon signed-rank on paired satisfaction ratings and compliance, Mann-Whitney on compliance; no per-level counts with a test
- 152 (PMC12764133, not_counts, 0 rows): Mann-Whitney / Wilcoxon on genomic measures (continuous)
- 153 (PMC13795771, not_counts, 0 rows): chi-square only as SEM/CFA fit; Yuen t / Kruskal-Wallis on scale scores
- 154 (PMC12990032, not_counts, 0 rows): ANOVA on continuous measures; KS only as normality test
- 155 (PMC13020365, no_counts, 6 rows): Table 3 lists 6 chi-square tests (χ², df, p) of demographic variables by use / perception; the cross-tabulations are not printed; sizes rows with n = 159 and the levels of Tables 1-2 (perception treated as binary from df = 3)
- 156 (PMC13338674, counts, 20 rows): Table 3 items at posttest (EG n = 50, CG n = 49 from the percentages); Table 4: tests of participants mentioning a theme among those who gave feedback (45 / 42 immediate, 33 / 30 long-term), this layout reproduces the printed χ² 13.69, 9.77 and 3.52; feedback provision by condition (χ² = 0.94) and VR vs app trial (χ² = 5.83) without counts: counted, not recorded
- 157 (PMC12639769, not_counts, 0 rows): Bartlett chi-square (sphericity), ANOVA / Tukey on ratings
- 158 (PMC13346328, not_counts, 0 rows): Mann-Whitney on suPAR levels (continuous); regression
- 159 (PMC13123463, not_counts, 0 rows): Mann-Whitney on strain diversity measures; genomic analyses
- 160 (PMC12728201, not_counts, 0 rows): chi-square only as feature scoring; Wilcoxon signed-rank on accuracies
- 161 (PMC13153797, counts, 15 rows): Table 3 Fisher tests: smoking row prints the same counts as hypertension (8 (32.0) vs 20 (64.5)) with p = 0.737; recurrence and survival 3-year rates rebuilt as counts of 25 / 31 (36.0% = 9/25, 35.5% = 11/31, 76.0% = 19/25, 80.6% = 25/31), the rates may be Kaplan-Meier estimates
- 162 (PMC13575255, counts, 7 rows): Table 1 test vs train split; 'Unknown' levels excluded (this reproduces the printed p-values: stage 0.033, M 0.398 and N 1.000 with Yates); test named with a LaTeX chi-square formula in the methods
- 163 (PMC13166340, not_counts, 0 rows): chi-square / Fisher named for univariate analysis; descriptive tables only, no test result reported in the main text
- 164 (PMC13159478, counts, 37 rows): Tables 1-2: food allergy cases among respondents per level; no-allergy counts derived (respondents minus cases); damp exposure during pregnancy p printed '<0.012'

## Cases for the coordinator

- 61: Table 2 binary outcomes: p-values fit logistic regression (Wald), not chi-square; not recorded.
- 72: Table 2 has many p-values that do not fit the counts; the died / survived CKD and stroke rows look swapped.
- 100: three tables rebuilt from patient-level tables; the grouping is an interpretation of the text.
- 115: methods name Mann-Whitney, the table prints χ² values that equal the Pearson χ² of the 2 x 3 tables for two rows.
- 124: 'χ² (p (MC %95))' rows recorded as Fisher-Freeman-Halton with Monte Carlo p (footnote of Tables 5-6).
- 131: per-lineage tests rebuilt as 'lineage vs other lineages'; the TB-DM lineage counts sum to 30, not 29.
- 133: the abstract names Student's t-test for the IRR incidence (Table 3); the methods name chi-square.
- 149: large population surveys (PHIA); the counts are unweighted, the test may not be design-based.
