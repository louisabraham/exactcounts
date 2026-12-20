# published_tests: statistical tests on counts in published papers (2006-2026), with exact recomputations

One row per published test on count data (multinomial tests, tests of Hardy-Weinberg
equilibrium, 2 x k and r x c contingency tables, Mann-Whitney tests with ties, tests on
ordered categories, unconditional 2 x 2 tests, power of chi-square tests). For each test the dataset gives the counts as published, the
p-value as reported, an asymptotic p-value and an exact p-value recomputed from
the counts, the time of our exact tools and of existing exact tools (R), and
checks of the reported values against the counts.

Use it to study:

1. how often asymptotic (or Monte Carlo) p-values give a different decision from the exact p-value;
2. how often the reported statistic or p-value does not match the published counts;
3. how costly exact tests are in practice, with current tools.

## Files

| file                          | content                                                                                                                                                                                                                                              |
| ----------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `published_tests.csv`         | the dataset, one row per test (JSON in the `counts`, `null_probs`, `power_params`, `extra` cells). Rows with `counts_public = false` are tests whose counts are not public: only their size, method and tool times on a synthetic table of that size |
| `published_tests.json`        | same content, typed (`{"meta": ..., "rows": [...]}`); `meta.duplicates_removed` lists removed duplicates                                                                                                                                             |
| `inputs/<audit>.csv`          | the hand-curated input records (input columns only); the single source of `recompute.py`                                                                                                                                                             |
| `recompute.py`                | recomputes every computed column from the counts and writes the CSV and the JSON                                                                                                                                                                     |
| `summarize.py`                | writes `summary.md` from the JSON                                                                                                                                                                                                                    |
| `summary.md`                  | key numbers (decision changes by cause, approximation error, times)                                                                                                                                                                                  |
| `paper_method.csv`            | Monte Carlo p-values of 2 x k tables recomputed with the number of tables of the paper and with SciPy's default (`tools/paper_method.py`)                                                                                                            |
| `protocol/<audit>/`           | per audit: `searches.md` (queries, in order), `excluded.csv` (papers read without a usable test, with the reason), `source.csv` (raw table of a targeted search) |
| `search_tools/`                | small scripts used to search Europe PMC / PubMed Central and to read JATS full texts                                                                                    |
| `converters/`                 | one converter per targeted audit (source CSV -> `inputs/<audit>.csv`), `common.py`, Crossref cache                                                                                                                                                   |
| `excluded/<audit>.csv`        | records of the audits not in the dataset (no counts), with the reason                                                                                                                                                                                |

## How the dataset was built

1. **Audits.** Each audit searched full texts (mostly open access: Europe PMC / PubMed Central JATS XML, journal
   pages) for tests on counts, read the papers and transcribed the counts, the test as written, the software and
   the reported statistic and p-value. Column `audit` gives the source:
   - **Random sample** `random_pmc`: 1034 papers drawn at random (fixed seeds) from the open-access full texts of
     Europe PMC of 2006-2026 that name a chi-square, Fisher, Mann-Whitney, Kolmogorov-Smirnov or goodness-of-fit
     test (about 1.70 million papers), in two strata of PMC numbers: A (1 000 000 - 12 600 000, 2006-2025, 870
     papers) and B (above 12 600 000, 2006-2026, 164 papers), with almost equal sampling fractions
     (`protocol/random_pmc/README.md`, `draw_sample.py`, `sample.csv`, `sample_b.csv`, `draws.json`, `draws_b.json`).
     Every drawn paper was read and classified (`protocol/random_pmc/papers.csv`: counts printed / tests on counts
     without printed counts / no test on counts / not research), and every in-scope test with printed counts was
     kept (no cap per paper since the revision of 2026-11-29, `protocol/revision/BRIEF.md`).
     **Second check (2026-12-17):** every flagged row (`reporting_error` true) was checked automatically against
     the full text of its paper (counts, totals, printed values, extra categories, copies;
     `protocol/revision_2026_12/recheck_fulltext.py`, `recheck.csv`); the rows that fail this check were read a
     second time (`protocol/revision_2026_12/second_reading.csv`), and each change is in `notes` as
     `second check 2026-12-17: ...`. Rows checked earlier have `notes` with `second check (...)`.
     This is the only audit that is a probability sample: use it for rates. It comes first in the
     order of duplicate removal, so it stays complete.
   - **Field audits** `genetics`, `ecology`, `medicine`, `economics`: papers published 2024-2026, searches by
     field and test keywords; the tests kept are those whose counts are in the paper. Not targeted at difficult
     cases.
   - **Field audits** `genetics_h`, `medicine_h`, `ecology_h`, `psych_h`, `econ_h`, `vetagri_h`, `dentsport_h`:
     papers published 2006-2023 (some 2024-2026 excluded), at least 8 journals per audit, mostly journals not in
     the first audits. Search results are taken in the order returned and every in-scope test with printed counts
     is kept (at most 6 per paper); the queries are in `protocol/<audit>/searches.md`, the papers read without a
     usable test in `protocol/<audit>/excluded.csv`. Tests without public counts are rows with `counts_public = false`.
   - **Targeted searches**: `infeasible` (papers that declare an exact test infeasible, for example R
     `fisher.test` workspace errors or "Monte Carlo because exact was not feasible", plus large GOF tests),
     `ext_large` (large tables and scans, Benford tests), `ext_smallp` (very small published p-values),
     `ext_ordinal` (ordinal per-level counts; Barnard / Boschloo 2 x 2 tests), `other_algorithms` (discrete
     Kolmogorov-Smirnov and max-|z| digit tests, mostly Benford analyses), and three searches of 2006-2026 with
     the field-audit protocol (results in the order returned, every in-scope test, at most 6 per paper; queries in
     `protocol/<audit>/searches.md`): `ks_h` (KS tests on discrete or ordinal data, not Benford), `ks_econ` (KS tests on discrete data in experimental economics), `rxc_h` (r x c tables with r, c >= 3), `ranks_h` (Mann-Whitney tests on ordinal data with per-level counts), `cvm_h`
     (Cramer-von Mises, Anderson-Darling and Watson tests on binned data), `digits_h` (digit and Benford tests
     outside COVID-19). They select hard or unusual cases on
     purpose, include some papers published before 2024, and are **not a random sample of the literature**.
     Do not use them to estimate rates; use `audit` to separate them.
     None of the audits is a probability sample of the literature (see Limitations).
     The targeted audits were converted to the input schema by `converters/convert_<audit>.py` (one per source CSV).
     Records without counts or statistic (scans with unpublished data, figures only) are not in the dataset; they
     are listed with the reason in `excluded/<audit>.csv`.
2. **Checks against the source text.** Field audits: every DOI was resolved to the JATS full text that the audit
   downloaded (all resolved). Each count was searched in the text and tables; each reported p-value and statistic
   was searched in the text. Rows where counts are not printed as such (derived as group size minus cases, rebuilt
   from percentages, or rebuilt from a statistic) are marked in `data_source` and `reconstruction_note`. Wrong
   transcriptions found in this step were fixed (for example reported p-values given as rounded numbers instead of
   the printed text, the alpha of one power calculation, the one-sided Fisher tests stated in one paper).
   Targeted audits: every DOI was resolved with Crossref (first author, journal, year; year differences are
   noted in `notes`), and the reported values were compared automatically with the recomputed values
   (`statistic_check`, `p_check`). Their counts were checked against the text by the audits themselves, not
   again for this dataset.
3. **Duplicates.** Two rows are duplicates when they have the same DOI, test family, exact statistic,
   alternative and the same table (columns in any order, rows in any order), and either come from two audits
   (the same test, read twice) or have the same description in one audit. Two rows of one audit with different
   descriptions are two tests (for example two variables or two doses with the same counts), and both stay.
   `recompute.py` keeps the first
   (audit order: genetics, ecology, medicine, economics, genetics_h, medicine_h, ecology_h, psych_h, econ_h, vetagri_h, dentsport_h, infeasible, ext_large, ext_smallp, ext_ordinal, other_algorithms) and
   lists the others in `meta.duplicates_removed`. Two different tests on the same table (for example Fisher
   and Pearson in the same paper) are two rows.
4. **Recomputation.** `python3 recompute.py --jobs 8` recomputes all computed columns from `inputs/`.

## Schema

Input columns (from `inputs/*.csv`):

| column                 | definition                                                                                                                                                                                                                                                                          |
| ---------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `id`                   | unique row id, prefixed by audit (`gen-`, `eco-`, `med-`, `econ-`, or `<audit>-`)                                                                                                                                                                                                   |
| `audit`                | genetics, ecology, medicine, economics, infeasible, ext_large, ext_smallp, ext_ordinal                                                                                                                                                                                              |
| `field`                | research field of the paper                                                                                                                                                                                                                                                         |
| `doi`                  | DOI of the paper (lower case)                                                                                                                                                                                                                                                       |
| `citation`             | short citation: first author et al. year                                                                                                                                                                                                                                            |
| `journal`, `year`      | journal title and year of first publication                                                                                                                                                                                                                                         |
| `test_family`          | `gof_multinomial`, `hwe`, `contingency_2xk`, `contingency_rxc`, `rank_ties`, `ks_discrete`, `maxz_box`, `unconditional_2x2`, `power`                                                                                                                                                |
| `test_reported`        | the test as written in the paper, with the comparison it applies to                                                                                                                                                                                                                 |
| `software_reported`    | software named for this test, or `not stated`                                                                                                                                                                                                                                       |
| `method_reported`      | `asymptotic`, `exact`, `monte_carlo`, `unspecified` (how the paper computed p)                                                                                                                                                                                                      |
| `method_quote`         | the words of the paper that state the method of the test, verbatim (`none`: the paper does not name the test) |
| `method_quote_location`| where these words are (methods, table footnote, results text, ...) |
| `paired`               | `true` when the paper tests paired data (the same units counted twice) as independent groups; the row recomputes the test of the paper |
| `in_paper`             | `false` for tests added by the auditors on published counts (not in the paper)                                                                                                                                                                                                      |
| `counts_public`        | `true`: the counts are in the paper (all computed columns apply). `false`: the counts are not public (data on request, only percentages, only the statistic); the row gives the size, the method and the tool times on one synthetic table of that size, and no p-value or decision |
| `k`                    | number of categories (non-empty columns for tables; levels for rank tests). For `counts_public = false`: as stated in the paper (input column `k_paper`)                                                                                                                            |
| `r`                    | number of rows: 1 for multinomial counts (GOF, KS, max-\|z\|, power), 2 for 2 x k tables (also rank tests and KS), r for r x c tables (input column `r_paper` when the counts are not public)                                                                            |
| `n`                    | total count (input column `n_paper` when the counts are not public)                                                                                                                                                                                                                 |
| `n_tests_same_size`    | rows without counts: number of tests of this size in the paper (for example a scan over many SNPs)                                                                                                                                                                                  |
| `why_not_exact`        | rows without counts: the reason the paper gives for not using an exact test, quoted, if any                                                                                                                                                                                         |
| `data_availability`    | rows without counts: the data statement of the paper, short                                                                                                                                                                                                                         |
| `counts`               | JSON. GOF and KS on multinomial counts: vector. `hwe`: genotype counts `[n_AA, n_AB, n_BB]` (heterozygotes in the middle). 2 x k table, also for rank tests and KS: `[[row 1], [row 2]]` (per-level counts in increasing order for rank and KS tests). Empty for `power`.                                                                                                   |
| `null_probs`           | JSON vector of null probabilities (GOF, KS on multinomial counts)                                                                                                                                                                                                                              |
| `power_params`         | JSON `{w, n, k, alpha, null}` for `power` rows (G*Power effect size w, df = k - 1)                                                                                                                                                                                                  |
| `test_params`          | JSON options of some families: `ks_discrete` `{D, n, approx}`, `maxz_box` `{z}`, `unconditional_2x2` `{test, alternative}`                                                                                                                                                          |
| `alternative`          | `two-sided` (default); `one-sided` (2 x 2 Fisher, tail in the observed direction); `greater` / `less` (unconditional tests, scipy convention)                                                                                                                                       |
| `alpha`                | significance level used by the paper (0.05 unless the paper says otherwise)                                                                                                                                                                                                         |
| `reported_statistic`   | statistic as printed, e.g. `X2=2.14`, `G=11.597`. Empty: the paper prints no statistic for this test (all empty cells were checked again on the full text, 2026-11-25; most papers print only p). The check `statistic_check` reads the labels X2 / χ2 / chi-square, G, U, D, Z, A2 and W2, ignores parentheses (df, N) and reads a decimal comma both ways                                                                                                                                                                                                                                    |
| `reported_p`           | p-value as printed, as text (`<0.001`, `2.25E-23`, `power 80%`)                                                                                                                                                                                                                     |
| `reported_significant` | optional: `true`/`false` when the text states the conclusion and the printed p alone does not give it (for example "significant, p = 0.05")                                                                                                                                         |
| `data_source`          | where the counts come from; starts with `rebuilt` when the counts are not printed in the paper                                                                                                                                                                                      |
| `counts_rebuilt`       | `true` when at least one count or denominator is not printed as a count: rebuilt from percentages, rates or a statistic, placed by inference, or a printed cell that disagrees with its own percentage and totals (a typo) and is rebuilt from them. These rows are not checked against the printed values. Empty for rows without counts |
| `reconstruction_note`  | how derived or rebuilt counts were obtained                                                                                                                                                                                                                                         |
| `reporting_error_manual` | `true`: a reporting error found by reading; `not_checkable`: the paper's value comes from a test that the row does not model (second reading; for example survey-weighted counts), so it is not checked |
| `reporting_error_note` | explanation of a reporting error (from the audit or from the automatic checks)                                                                                                                                                                                                      |
| `notes`                | other remarks                                                                                                                                                                                                                                                                       |

Computed columns (by `recompute.py`):

| column                                                                                       | definition                                                                                                                                                                                                                                                                       |
| -------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `statistic_name`, `statistic_recomputed`                                                     | statistic recomputed from the counts (Pearson X2, G, Mann-Whitney U1, KS D)                                                                                                                                                                                                      |
| `approx_p`, `approx_method`                                                                  | asymptotic p-value from scipy (for `power`: noncentral chi-square power, as G*Power)                                                                                                                                                                                             |
| `exact_p`, `exact_stat_used`, `exact_method`                                                 | exact p-value, the ordering statistic used, and the algorithm (for `power`: exact power)                                                                                                                                                                                         |
| `exact_status`                                                                               | `ok`; `timeout > 60 s` (our tool stopped at the limit; `exact_p` empty, `time_ours_s` = 60)                                                                                                                                                                                      |
| `bound_p`                                                                                    | certified upper bound on the exact p when our exact computation stopped at 60 s (GOF: Chernoff bound from `multinomial.pvalue(theta=1.0)`; KS: DKW-Massart; tables: `table_test(max_seconds=60)`)                                                                                                                      |
| `exact_over_approx`                                                                          | `exact_p / approx_p`                                                                                                                                                                                                                                                             |
| `time_ours_s`                                                                                | seconds per exact computation with our tools (protocol below)                                                                                                                                                                                                                    |
| `existing_exact_tool`, `existing_exact_p`, `time_existing_exact_s`, `existing_exact_setting` | the existing exact tool, its output, its time, its settings (workspace, theta, timelimit)                                                                                                                                                                                        |
| `existing_exact_status`                                                                      | `ok`; `inaccurate (relative error e)` (more than 1e-3 from our exact value); `negative output`; `timeout > 60 s`; `failed: message`; `not valid with ties`; `no exact tool`; `bound only`                                                                                        |
| `speedup_existing_over_ours`                                                                 | `time_existing_exact_s / time_ours_s`                                                                                                                                                                                                                                            |
| `decision_reported`                                                                          | significance at `alpha` as reported: `reported_significant` when given, else from the printed p (`<x` with x <= alpha: true; `>x` with x >= alpha: false; a number: number < alpha)                                                                                              |
| `decision_at_reported_alpha_approx`, `decision_exact`                                        | `approx_p < alpha`; `exact_p < alpha` (when the exact p is missing and `bound_p < alpha`, `decision_exact` is true, certified by the bound; `extra.decision_exact_from`)                                                                                                         |
| `decision_change`                                                                            | approximate and exact decisions differ (effect of the approximation alone)                                                                                                                                                                                                       |
| `reported_vs_exact_change`                                                                   | reported decision and exact decision differ                                                                                                                                                                                                                                      |
| `decision_change_cause`                                                                      | when the reported decision is known: `none`; `reporting_error` (the reported values do not match the counts); `approximation` (the reported decision equals the asymptotic decision, and the exact decision differs); `other` (for example Monte Carlo error, a different model) |
| `statistic_check`, `p_check`                                                                 | `consistent` / `inconsistent` / empty: reported statistic (within max(half a unit of the last printed digit, 1%)) and reported p (within half a unit of the last printed digit, or 5% relative, or 0.01 for Monte Carlo; an inequality must hold) against the recomputed values: approximate p, exact p, exact p of the other orderings, and the variants below (`extra.stat_variant`, `extra.p_variant`). A decimal comma, a thousands comma and a middle dot are read |
| `reporting_error`                                                                            | true when the audit flagged an error, or a check is inconsistent; empty when nothing can be checked, when `counts_rebuilt` is true and a mismatch can come from the rebuild, or when `reporting_error_manual` is `not_checkable`                                                    |
| `reporting_error_class`                                                                      | class of a reporting error, the most serious first: `decision` (the printed decision is neither the one of the approximate nor of the exact p-value, and the printed p agrees with no variant); `statistic only` (the printed p agrees or is absent); `p within 15%`, `p 15-50%`, `p factor 1.5-10`, `p factor > 10` (ratio of the printed p to the nearest recomputed value, `extra.p_error_factor`; for an inequality, of the bound; a printed 0.000 is p < 0.0005); `found by reading` |
| `extra`                                                                                      | JSON: exact p-values for the other orderings, two-sided p for one-sided rows, alternatives and exact powers, timing details, `compute_error`                                                                                                                                     |
| `input_hash`, `computed_at`                                                                  | hash of the input columns (used by `--reuse`) and time of computation                                                                                                                                                                                                            |

### Exact p-values

- `gof_multinomial`: P(T(X) >= T(x)) under Multinomial(n, p0), T = Pearson X2 (`chisq`), G (`llr`) or the
  probability ordering (`prob`), by full enumeration (`exactcounts.multinomial_pvalue`, theta = 0, full relative precision
  also for very small p). The ordering follows the reported test. Below about 1e-308 the p-value underflows
  and prints as 0 (`extra.exact_p_underflow`).
- `hwe`: test of Hardy-Weinberg equilibrium at one biallelic locus. The allele frequency is estimated from the same
  counts, so the approximate p is Pearson X2 with the expected counts N p^2, 2Npq, N q^2 on **1 df**. The exact p is
  the exact test given the allele counts (Haldane 1954), with the law of the number of heterozygotes by the
  recurrence of Wigginton, Cutler and Abecasis (2005) (`tools/hwe.py`; `tools/check_hwe.py` checks it against full
  enumeration for N <= 7 and against Table 1 of Wigginton et al.), ordered by X2 (`chisq`) or by the probability
  (`prob`, the P_HWE of Wigginton et al.); the other ordering is in `extra`. `extra.hwe_p_chisq_2df` (the wrong df),
  `hwe_p_midp`, `hwe_p_low`, `hwe_p_high` only explain printed values. Until 2026-12-17 these rows were
  `gof_multinomial` with the plug-in HWE proportions as known probabilities (chi-square on 2 df), which was wrong.
  No existing tool is timed (the exact p is a sum of at most N/2 + 1 terms). Rows without counts of HWE tests
  (`counts_public = false`, some with many alleles) are not timed.
- `contingency_2xk`: exact conditional test given both margins (multivariate hypergeometric), ordering by
  probability (Fisher-Freeman-Halton, for tests reported as Fisher) or by Pearson X2 (for tests reported as
  chi-square). Tool: `exactcounts.table_test` (two groups). The other ordering is in `extra`. G-tests on tables use the
  probability ordering (no LLR ordering in the tool). One-sided 2 x 2 tests: `scipy.stats.fisher_exact`.
- `rank_ties`: exact permutation distribution of U given the tied values (`exactcounts.mann_whitney_test`, two-sided = 2 x smaller
  tail, as scipy). The listing drops outcomes whose total mass is at most 1e-25.
- `ks_discrete`: multinomial counts: `exactcounts.ks_test` (chain over the cumulative counts, discrete null); rows with
  only D and n published use `test_params` `{D, n}` (the exact p needs only D, n and the null). 2 x k table:
  `exactcounts.ks_test(y=...)` (conditional law given the pooled counts). Rows with only D and n use `tools/dp.py`. Approximate p: the Kolmogorov limit (the 1.36/sqrt(n) rule), or,
  with `test_params.approx = ks2_on_proportions`, the KS test that the paper applies to two lists of k proportions. When the
  exact computation stops at 60 s, `bound_p` = 2 exp(-2 n D^2) (DKW-Massart, valid for any null).
  `exact_stat` `cvm1` / `ad1`: multinomial counts, discrete Cramer-von Mises W^2 / Anderson-Darling A^2 of Choulakian,
  Lockhart and Stephens (1994), with weights t_j = (p_j + p_{j+1}) / 2, or p_j with `test_params` `{"weights": "p"}`;
  certified bounds by `exactcounts.cvm_test` (grid 2000, width about 1e-3), `exact_p` = midpoint; when the bounds
  are not tight (very small p), `exact_status = bound only` and `bound_p` = upper bound. Approximate p:
  `dgof::cvm.test` (asymptotic law). `cvm2`: CvM of a 2 x k table, with ties, `exactcounts.cvm_test(y=...)` (permutation law given the
  pooled counts); approximate p: `scipy.stats.cramervonmises_2samp(method='asymptotic')`. `watson_u2`: Watson U^2, certified bounds by `exactcounts.watson_test` (chain over (S, A, B);
  A exact on a lattice for a uniform null, width about 0.002-0.007; rounded otherwise, width up to 0.03);
  approximate p: `dgof::cvm.test(type='U2')`. When the bounds of 1e8 cells contain alpha, one more call with 2e8
  cells (same 60 s limit; `extra.grid_refined`, the first bounds in `extra.bounds_cells_1e8`). A lower bound above
  alpha gives the exact decision (`extra.decision_exact_from`). `brown_ud2`: Brown's (1994) U_d^2 for grouped
  circular data (Humphreys and Ruxton 2017, eq. 4 and 5, with Y_j = sum_{i<j} D_i + D_j / 2),
  `exactcounts.watson_test(variant='brown')`: the lists of the Watson chain give the exact p; when they stop, a
  certified upper bound from Watson's U^2 (U_d^2 <= U^2 + C0, `bound_p`, `exact_status = bound only`). Approximate
  p: the limit law of the continuous Watson U^2 at U_d^2.
- `maxz_box`: largest Nigrini z (continuity corrected) or largest |Pearson residual| over the k cells;
  exact family-wise p = 1 - P(all cells inside the box) by Levin's convolution (`maxz_1sample` of the C++ core; `tools/maxz.py` for Pearson residuals). Approximate p:
  Bonferroni.
- `unconditional_2x2`: Barnard or Boschloo test (`test_params` `{test, alternative}`), counts
  `[[events, non-events] of group 1, [events, non-events] of group 2]`. Ours: `exactcounts.barnard_test` / `boschloo_test`
  (grid and golden-section maximization; SciPy's shgo can miss the maximum); existing: `scipy.stats.barnard_exact` / `boschloo_exact`. Approximate p:
  Pearson. The Fisher p is in `extra.exact_p_fisher`.
- `contingency_rxc` (r >= 3 rows): exact conditional test by meet in the middle over the columns, with the vector
  of partial row sums as the key (`exactcounts.table_test`), ordering by probability or Pearson X2
  (the other ordering is in `extra`); R `fisher.test` (under the 60 s limit) as the existing tool. When the exact
  computation stops (60 s or the memory limit), `exactcounts.table_test(max_seconds=60)` gives certified bounds
  (`extra.bounds`, `bound_p` = upper bound, `extra.bound_detail` = the methods): a Chernoff bound with
  Young's inequality, and the Fourier method (`benchmarks/table_bounds/note/README.md`).
- `gof_multinomial` rows whose exact computation stops at 60 s get `bound_p` from
  `multinomial_pvalue(..., theta=1.0, full=True)`: a certified upper bound (Chernoff), useful for extreme tails
  (for p near 1 it is near 1 and says nothing).
- `power`: exact power of the Pearson test with the asymptotic critical value, at an alternative with the
  stated w: one cell raised (main value) and a linear trend (`extra`). w does not define a single alternative,
  so the exact power depends on the choice. `extra.exact_power_exact_level_one_cell` uses the exact critical value.

## Timing protocol

- One thread: `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS` = 1.
  Up to 8 rows run at the same time in separate processes (16-core Apple M4 Max, macOS).
- **60 s limit per call.** No single call of any tool (ours: `exactcounts`; existing: R `fisher.test`, `ExactMultinom`, `wilcox.test`, `KSgeneral`, `ks.test`, SciPy) runs longer than 60 s.
  The first call of each tool runs under this limit (Python: forked child killed at 60 s; binaries: process
  killed at 60 s; R: `setTimeLimit(elapsed = 60)`, `ExactMultinom` `timelimit = 60`, and the R process is
  killed at 65 s). A call over the limit is recorded as `timeout > 60 s` in `exact_status` or
  `existing_exact_status`, with time = 60 and no p-value. So `time_* = 60` means "more than 60 s".
- Per tool and row: the first (limited) call; if it takes 10 s or more, its time is the result
  ("single call"). Otherwise 5 measurements; one measurement repeats the call r times so that it lasts at
  least 0.2 s; the result is the median of the 5 per-call times. `extra.time_ours_protocol` and
  `existing_exact_setting` give r.
- Python tools: timed in process with `time.perf_counter` (mean over r calls).
- R tools: timed inside one R session with `proc.time()` (mean over r calls; r doubles until 0.2 s), so
  R start-up is not included, but the R call overhead is.
- R `fisher.test`: workspace 2e5, 2e6, 2e7, 2e8, 2e9 in this order; the first that works is used and
  recorded; a call over 60 s stops the ladder. `ExactMultinom::multinom.test`: `theta = 0` (exact).
- Software: Python 3.14.8, numpy 2.5.5, scipy 1.18.1, exactcounts 0.2.0 (this repository), R 4.6.2, ExactMultinom 0.1.3, dgof 1.5.1, KSgeneral 2.1.0. Full recompute: 2026-11-26. Rows recomputed on 2026-12-17 (`--reuse`): the HWE rows and the rows changed by the second check; the checks of every row were run again.

## Running

Install the package first (`pip install -e ../../python`). The R libraries ExactMultinom, dgof and KSgeneral are
found through `R_LIBS_USER`, or `EXACTMULTINOM_LIB` and `DGOF_LIB` (default: `benchmarks/_rlib`). `python3 recompute.py --reuse`
recomputes only the rows whose inputs changed (a full run calls every tool with a 60 s limit per call).

## Adding an audit (one command)

An audit folder is accepted as is when it has at least one CSV with the columns `id, doi, test_family, counts,
reported_p` (all other input columns above are optional and are read when present). A CSV with the columns
`id, doi, test_family, k, n` and no `counts` column (for example `sizes.csv`, with `r`, `source`,
`n_tests_same_size`, `why_not_exact`, `data_availability`) is read as tests without public counts
(`counts_public = false`). Then:

```
python3 recompute.py --add /path/to/lit_new_audit --jobs 8 && python3 summarize.py
```

The audit name is the folder name without `lit_` (override with `--audit NAME`). The rows are copied to
`inputs/<audit>.csv`, ids are prefixed with the audit name, duplicates are removed, rows computed before are
reused (by input hash), and only the new rows are computed.

When the audit CSV has other columns, write a converter like `converters/convert_ext_large.py` (it writes
`inputs/<audit>.csv` and `excluded/<audit>.csv`), then run `python3 recompute.py --reuse --jobs 8 && python3 summarize.py`.
To rebuild every targeted audit from its source CSV: `for f in converters/convert_*.py; do python3 $f; done`.

## Known limitations

- **Not a random sample.** The field audits come from keyword searches of open-access full texts, with tests
  kept only when the counts were printed. The targeted audits select difficult cases on purpose. Rates
  (for example of reporting errors) apply to these samples only.
- **Variants.** A reported value that matches one of these is consistent (`extra.p_variant`, `extra.stat_variant`):
  the Yates-corrected chi-square (2 x 2 tables, multinomial counts with k = 2, HWE), the G-test, a one-sided Fisher
  or chi-square test (2 x 2), the linear-by-linear association of SPSS, (N - 1) r^2 on 1 df (for 2 x 2 tables, the
  N - 1 chi-square test), and the statistic that SPSS prints for Fisher's test of an r x c table, -2 log(gamma P)
  (`variant_stat_ffh`; IBM SPSS Exact Tests, chapter 10). The paper may not name the variant, but the value is not
  an error.
- **Rebuilt counts.** Some tables are rebuilt from percentages, rounded rates or a statistic
  (`counts_rebuilt = true`). For these rows a mismatch with the reported values is not counted as
  a reporting error (`reporting_error` empty).
- **Duplicates.** Two rows of one paper with the same table and test are removed as duplicates only when they are
  the same test read twice (two audits, or the same description). Two different variables with the same counts
  are two tests. Until 2026-12-17 they were removed too (231 rows, 191 of the random sample); they are back.
- **Ordering of the exact test.** An exact p depends on the ordering statistic. Tests reported as Pearson use
  the X2 ordering, Fisher tests the probability ordering; the other orderings are in `extra`.
- **Reported decision.** `decision_reported` is derived from the printed p-value (or `reported_significant`); papers that give only stars
  or only "n.s." have it empty.
- **Power rows.** The G*Power test is often a contingency table; the dataset uses the GOF analogue with the
  same df and w under a uniform null.
- **Missing exact p-values.** Rows where our exact computation stopped at 60 s have no `exact_p`; when their
  certified bound is below alpha the exact decision is still known, otherwise it is empty.
- **Targeted audits** include papers before 2024 and use their own reconstruction rules (see `notes` and
  `reconstruction_note`); some reported decisions come from critical-value rules or stars (`reported_significant`).
- **Auditor-added tests** (`in_paper = false`) are not published tests; drop them for literature statistics.
- **Rows without counts** (`counts_public = false`): k, r and n come from the text; the times are for one
  synthetic table of the same size drawn under the null (uniform null or equal margins; table and its p-value in
  `extra.synthetic_counts`, `extra.synthetic_exact_p`), not for the real table, and small p-values can cost
  more. The p-value, decision and check columns are empty. Drop these rows for any statistic on p-values.
- **Timings** depend on the machine; ratios between tools are more stable than absolute times. R times include
  the R function call overhead, which dominates below about 0.1 ms.
- Text checks are automatic token matches plus a second reading of the flagged rows that fail them (by Claude,
  not by a person); a count that is printed elsewhere in the paper can match by chance, and an extraction error
  that makes a row agree with its printed values is not found.

## How to cite

Cite the dataset as:

> published_tests: statistical tests on counts in published papers (2006-2026), with exact recomputations.
> fast-multinomial project, 2026. Data licence CC BY 4.0.

and cite the original papers (column `citation` and `doi`) when you use their rows. The counts and reported
values are facts taken from these papers; the original papers keep their own licences.

## Licence

Data (`published_tests.csv`, `published_tests.json`, `inputs/`, `summary.md`): Creative Commons Attribution 4.0
International (CC BY 4.0). Scripts: same licence as the fast-multinomial repository.
