# random_pmc revision, part new_a1 (stratum A, ranks 401 to 505)

## Method

- Ranks 401 to 505 of `protocol/random_pmc/sample.csv` (105 papers). All 105 are in `papers.csv` with `stratum` = A.
- Full text: NCBI PMC efetch (`db=pmc`), JATS XML, in `src/`. Two papers (PMC12348169, PMC8595266) got HTTP 429 once and
  were fetched again. No paper has status `no_full_text`.
- Rank 489 has its tables only as images. The images came from the Europe PMC `supplementaryFiles` zip
  (`src/img/PMC6799863/`). I read Tables 1 and 2 from the images.
- For each paper, a script printed the paragraphs that name a test or give a p-value, and all tables with footnotes.
  I read the tables and transcribed the counts by hand into `scripts/data.py`. `scripts/build.py` writes
  `new_rows.csv` and `papers.csv`. `scripts/check.py` runs the token and quote checks (output in
  `scripts/check_output.txt`).
- No cap: every in-scope test with printed counts is recorded.
- Orientation of `counts`: the `notes` column of each row gives the rows and the columns.
- Rules of `protocol/random_pmc/notes.md` apply. In particular:
  - "chi-square or Fisher" without a statement per row: `method_reported = unspecified`, `exact_stat = chisq`.
  - Derived counts (n minus yes) have `data_source` "derived". Counts rebuilt from percentages have `data_source`
    "rebuilt" and are recorded only when every percentage fits one integer (and, for rank 426, the sum of the
    two groups equals the Table 1 total).
  - A test with printed counts but with no test named in the paper is recorded as "test not named" with
    `method_quote = none` (as part d; ranks 479, 492).
  - Counts are copied as printed, also when they are not consistent. The row `notes` says so.

## Unclear cases per paper

- 401: the footnote lists Wilcoxon, Pearson χ2 and Fisher without a per-row mark (gtsummary style). Sex: 19 (51%)
  fits a denominator of 37, not 38. Recorded with 37.
- 402: hormonal status over 3 groups (P = 0.412): per-group counts not printed. One sizes row.
- 412: printed p-values are smaller than the Pearson p of the same counts in most rows. Recorded as printed.
- 413: 7 categorical rows have "no differences" in the text and no p. Recorded with empty `reported_p` and
  `reported_significant = false` (as rank 274). Diarrhea (9/19, 6/55, 6/31, 3/39) does not look "no difference".
- 414: the paper names Mann-Whitney and Kruskal-Wallis for Table 2, but the four 2x2 p-values are equal to the
  two-sided Fisher exact p. Recorded as tables with `method_reported = unspecified`, `exact_stat = prob`.
  Coordinator: check this choice.
- 416: Table 3 footnote says "no shows / unable to determine were excluded from analysis"; the layout of these tests
  is not clear. Many Table 3 p-values do not fit the printed counts.
- 419: Tables 3-5 give only percentages of large groups (about 80 tests). Not recorded, no sizes rows (as rank 250).
- 422: Fisher test of alcohol use; denominators (88 and 79) rebuilt from 14 (16%), 3 (4%) and 784 - 617 = 167.
- 425: methods name McNemar and Pearson chi-square. The printed p-values equal Pearson chi-square without correction
  (checked on sex, ARB, LVH). Table 2 denominators (292/255 and 202/204) rebuilt from n and %.
- 426: Table 4 unweighted rows rebuilt from % and Table 1 totals. The 14 propensity-weighted tests are not counts.
- 429: HbA1c >= 9% before matching not recorded: the denominators are not unique (347-351 and 108-111).
- 441: many printed p-values do not fit the counts (diabetes 28.1% vs 30.4%, p = 0.01). Smoking "never" derived.
- 443: the tests count glucose readings (repeated measures of 5 patients per group). The text gives P < 0.001 for
  the target range, Table 2 gives 0.017.
- 448: counts rebuilt from % of 26 and 109. "LAD as IRA" 57.4% of 109 fits no integer: not recorded.
- 452: Table 2 compares the same patients before and after surgery (paired data, tested as independent). The
  imaging-diagnosis test (χ2 = 15.084) does not fit the printed counts.
- 455: sizes rows assume n = 36 tumours.
- 456: crossover trial: the same patients are in both arms (paired), but the tests are chi-squared tests on two
  groups. Headache rebuilt from % (21/58, 1/56). AE intensity (p = 0.002) not recorded.
- 463: completion rates rebuilt with 59 randomised per group (118 / 2; 50/59 = 84.7%, 48/59 = 81.4%).
- 464: cardiac arrhythmias and ventilator support have the same counts (5 vs 12) but p = 0.01* and 0.016.
- 467: Table 2 header gives EGFR negative N = 17, the cells sum to 10. Zero columns (0/0) dropped.
- 470: kdr genotype tests: the paper uses epiR odds ratios with x2. The methods sentence does not name the
  chi-square test; the results text gives "x 2 = ..., p = ...".
- 476: Table 2 obesity p = 0.002, the abstract and Fig. 2 give p < 0.001. Table 3 uses McNemar on repeated
  samples: not recorded.
- 484: age row prints P = 1.681 (not a probability); `reporting_error_manual = true`.
- 486: Table 1 compares 3 markers on the same 84 patients (not independent). Table 4 χ2 = 7.017 with p = 0.030
  fits 2 df, not 4.
- 489: counts from table images; the token check cannot find them (see below).
- 491: two typos in Table 3 recorded as printed: male 56 (56.8%) where 56.8% of 88 is 50; physician 2 count 87
  (10.1%) where 10.1% of 69 is 7. `reporting_error_manual = true` on these two rows.
- 499: diagnosis x APOE e4: carriers per diagnosis sum to 51, not 49 (MCI 19 + 62 = 81, but MCI n = 79).
  Recorded as printed, `reporting_error_manual = true`.
- 504: Table 2 gives only % living alone; several % fit no integer (6.2% of 524). No rebuild; 9 sizes rows grouped
  by stratum and number of levels.
- 412: the XML has the first author's given name and surname swapped; citation set to "Çiyiltepe et al. 2022".
- Classified `not_counts` with a p-value for proportions but no named test: 411 (p fits a logistic Wald test),
  474 (congress abstracts).

## Checks

1. Token check: every count of a row with `data_source` "exact" and every `reported_p` occurs in the full text.
   122 rows have count tokens that are not in the text. All of them are derived (n minus yes), rebuilt from
   percentages, or read from the table images of rank 489. The 5 `reported_p` failures are the 5 rows of rank 489
   (image).
2. Quote check: every `method_quote` occurs in the text joined without added spaces (`"".join(itertext())`,
   white space collapsed). 0 failures. 255 quotes were replaced by the exact substring of the text (my copies
   had extra spaces around italic or superscript elements).
3. `new_rows.csv` and `papers.csv` load with `csv.DictReader`; every `counts` cell is valid JSON.
4. All 610 ids are unique and none is in `inputs/*.csv`.
5. Files `quotes.csv` and `papers_uncapped.csv` are not written: this part has no old rows.
