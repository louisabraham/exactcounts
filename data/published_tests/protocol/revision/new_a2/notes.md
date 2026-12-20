# random_pmc revision, part new_a2 (stratum A, ranks 506 to 610)

## Method

- Ranks 506 to 610 of `protocol/random_pmc/sample.csv` (105 papers). All 105 are in `papers.csv` (column `stratum` = A).
- Full texts: NCBI efetch (`db=pmc`), with Europe PMC `fullTextXML` as fallback (`scripts/fetch.py`). All 105 full texts were read. No paper has status `no_full_text`.
- Table images: ranks 508, 553, 572 and 605 have tables as images only. The JPEG files are in `src/img/` (from `pmc.ncbi.nlm.nih.gov/articles/instance/<id>/bin/`). I read the images and transcribed the counts.
- For each paper, `scripts/view.py` printed the sentences that name a test, the figure legends with a test, and all tables with their footnotes. I read the tables and wrote the rows by hand in `work/r<rank>.py`. `scripts/build.py` writes `new_rows.csv` and `papers.csv`.
- No cap: every in-scope test with printed counts is recorded.
- Sizes rows (`counts_public = false`) only for papers with status `no_counts` or `counts_no_result`, as in ranks 1-400. Their ids are `random_pmc-<rank>-s<j>`. `n_recorded` in `papers.csv` counts only the rows with counts (as in ranks 1-400, where `no_counts` papers with sizes rows have `n_recorded = 0`).
- Each row has `method_quote` and `method_quote_location`. When two places apply, they are joined with `|`.
- `quotes.csv` and `papers_uncapped.csv` are not written: this part has no old rows.

## Rules applied (same as ranks 1-400)

- `n/N` or `n (%)` with a known group size: the other column is `N - n` (`data_source` = derived).
- Counts rebuilt from percentages only when each value is a unique integer (ranks 526, 540, 542).
- "Chi-square or Fisher as appropriate" without a rule per row: `method_reported = unspecified`. `exact_stat = prob` when an expected count is below 5, else `chisq` (ranks 520, 525, 544, 555, 605, 607).
- Only significance marks: `reported_p` = `<0.05 (symbol)`, `n.s. (no symbol)` and similar, with `reported_significant` when needed (ranks 511, 519, 521, 565).
- Empty levels (0 in both groups) are dropped from tables. 2 x 2 tables with an empty column (0 vs 0, p = 1) are counted but not recorded (rank 555).
- Survey-weighted tests with only weighted % printed: `no_counts`, sizes rows with the unweighted n (rank 601).
- A test named in the methods, with no comparison reported: `not_counts` (ranks 510, 512, 546, 606, 610).
- A test not named for a comparison: not in scope (rank 558).
- z-test for proportions: not in the test list (ranks 536 topics, 568, 608).

## Unclear cases per paper

- 506: review with own data; one chi-square normality test of a continuous measure, shown in a figure only. Status `not_research`.
- 508: no DOI in the sample or in the JATS file (also 527, 547). `doi` is empty, as for rank 289 of ranks 1-400. Smoking row: the following-cases column sums to 10 of 11.
- 511: Tables 1-2 print only symbols on group cells. A symbol on both cells of a pair (VM-MD, dVM-dMD, pVM-pMD) is read as a significant pairwise test. The symbol type does not always match the footnote (for example `‡` and `*` on dVM/pVM pairs); the level (p < 0.05 or p < 0.005) is read from the symbol. Comparisons with HP are not recorded (the pair is not clear). Table 2 EH rows (binary) use the rank-sum test of the footnote (`rank_ties`, 2 levels). Table 3 (signed-rank) is not in scope. 42 rows.
- 516: telemedicine tests: only one pair of % in the text; n of each test not exact. No sizes rows.
- 519: chi-square with a Monte Carlo significance test (`monte_carlo`). Counts are pooled over multiple imputation; some % do not match n / group size. About 12 goodness-of-fit tests against population rates use rates in a supplementary table: not recorded.
- 521: weighted chi-squared GOF per fungal OTU, expected from the number of sampling points (habitat) or plant individuals (host). Only the 12 tests with a mark are recorded. It is not clear which unmarked OTUs were tested (55 OTUs, many singletons).
- 525: contrast medium (2 x 8) has expected counts < 5: `exact_stat = prob` assumed.
- 529: chi-square for trend on maternal age has only LBW counts. Not recorded.
- 533: BCG scar denominators 21 and 16 read from the % (3 missing).
- 535: three rows have a denominator of 19 (from the %). Table 2 (PCL-R items, chi-square df = 2) prints only % of 2 merged levels: not recorded.
- 536: methods describe one 2 x 3 chi-square; results give one p per attitude. Recorded as three 2 x 2 tables. The neutral row p (0.233) does not fit the 2 x 2 layout well.
- 542: counts rebuilt from 4% and 8% of N = 50 cups per group. Recomputed X2 0.71, printed 0.67.
- 554: operated vs non-operated leg of the same 33 patients (paired data), chi-square, "Tests were 1-sided": `alternative = one-sided`. Table 5 read as 2 x 2 with n = 33 per leg; this layout reproduces the printed .81.
- 557: Table 3 prints origin male 38 (39.2%), which repeats the course female cell. Recorded as 37 - 18 = 19 with `reporting_error_manual = true`. Number of affected vessels: the 0 level is derived (equals CAD-RADS 0); it is not clear if the paper used it.
- 561: X2 = 2.53 for 3:1 segregation (1514 vs 547) equals the Yates-corrected value; no p printed (`reported_significant = false`). Two 1:1 tests use a supplementary table: not recorded.
- 563: baseline (30 wounds) vs end (25 wounds) are the same patients, tested as independent groups. Pain and malodour print the same p. The strain-number test is read as Mann-Whitney from the methods.
- 567: unknown categories kept as printed (not clear if the paper included them). 36 rows.
- 572: Tables 1 and 3 (images): chi-square of sensitivity and specificity of self-report across levels of 16 variables. The test layout (agreeing vs not agreeing by level) is my reading. 64 rows.
- 573: Fisher tests of 6 opt-out respondents vs others; only "no significant differences". Sizes rows assume the covariates and N of Table 1.
- 574: methods say categorical variables were compared with the Mann-Whitney U test: recorded as `rank_ties`.
- 575: tamponade row recorded with the 3 printed levels (patients without tamponade not included).
- 583: the table caption names chi-square; the methods name Fisher or chi-square "as indicated". Pulmonary embolism 5/14 vs 5/14 has p = 0.87. Table 2 survival 4/4 vs 0/6 has p = 0.39 (Mann-Whitney per caption): this does not fit.
- 585: chemotherapy collapsed to CHOP vs non-CHOP and response to CR/CRu vs rest, as the footnote says. The text PAP-1 test is a second layout of the same data.
- 586: Table 3 (9 tests) not recorded: gene labels look shifted by one row and the % fit n = 96, not the printed n = 87.
- 587: metastatic sites: the first unlabeled row is read as "no metastasis".
- 594: AE counts printed (Table 11), Fisher named, no p printed: `counts_no_result` with one sizes row.
- 595: race not recorded (APAP column sums to 929 of 652); donor female not recorded (% fit other denominators).
- 596: Tables 2-3 overall chi-square: the layout with the 6 domains that have answers (sensory and invalid excluded) reproduces the printed 0.116.
- 601: printed chi-square values (e.g. 35484) look computed on weighted population counts.
- 603: Table 1 p equal the bivariate logistic p of Table 2; methods name chi-square. Chi-square and Wald p agree at the printed precision. Place of service not recorded (one p per level vs reference).
- 605: 4 Hardy-Weinberg p in the text: the sample is not stated and the p do not fit the control or case genotype counts. Not recorded.
- 607: Table 2 footnote says t-test unless noted; the methods name Pearson chi-square and Fisher for demographic data. Stunting printed 125/397 (LP) and 78/401 (JR): denominators are swapped compared with the group n.

## Checks

- Token check (`scripts/check.py`; its log is not kept in the repository): every count of a row with `data_source` exact occurs in the full text. 208 rows have counts that are not tokens: 120 are derived complements (N - n), 88 are rows read from table images (ranks 508, 553, 572, 605). The 4 rebuilt rows (526-1, 526-2, 540-1, 542-1) are marked `rebuilt`.
- `reported_p`: all occur in the text, except 84 rows read from images and 11 rows with a label for "no mark" (`n.s. (no symbol)`, `n.s. (no asterisk)`, `n.s. (no mark)`).
- `method_quote`: every part occurs verbatim in the full text (white space normalised). No failure.
- `new_rows.csv` and `papers.csv` load with `csv.DictReader`; every `counts` cell is valid JSON; ids are unique and not in `inputs/*.csv`.
