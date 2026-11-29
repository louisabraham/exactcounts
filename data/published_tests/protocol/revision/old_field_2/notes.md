# Revision 2026-11, part old_field_2 (audits psych_h, econ_h, vetagri_h, dentsport_h)

## Method

- All 141 papers of the four audits were read again (psych_h 41, econ_h 47, vetagri_h 28, dentsport_h 25).
- Full texts are in `src/<audit>/`. PMC papers: JATS XML from NCBI efetch (`scripts/fetch.py`). Papers not in PMC
  (MDPI journals of econ_h, Judgment and Decision Making): publisher PDF (`scripts/fetch_pdf.py`, MDPI files from
  mdpi-res.com, JDM files from Cambridge Core), converted with `pdftotext -layout`. For the 4 JDM papers the `.txt`
  is the plain `pdftotext` output (two columns in reading order); the `-layout` version is in `.lay`. All papers had
  a full text; no paper is `not accessible`.
- For each paper: a script printed the old rows, the sentences that name a test, and every table. I read the
  tables and wrote the counts. Long tables were parsed from the JATS table cells by a script (`table()` in
  `scripts/build.py`), and every parsed table was printed and compared with the paper.
- The data of each audit are in `scripts/data_<audit>.py`. `python3 -I scripts/build.py` writes `new_rows.csv`,
  `quotes.csv` and `papers_uncapped.csv`. `python3 -I scripts/check.py .` runs the checks.
- The scope of each audit did not change. Not added (as in the old audits): Kruskal-Wallis tests with more than 2
  groups, McNemar tests (paired), chi-square tests for trend, linear-by-linear tests, logistic regression tests,
  model-fit chi-square, Mann-Whitney tests on scale totals or continuous data.

## Decisions that apply to more than one paper

1. Sizes rows. When an old sizes row has `n_tests_same_size` > 1 and this number already counts the tests that were
   not recorded (for example psych_h Bosse 2015, 12; Casillas 2014, 22; Gauer 2016, 16; Wan 2014, 28; econ_h Blazek
   2023, 9; Khassenova 2023; vetagri_h marker scans), I did not add a sizes row per test. A row per test would count
   the same tests twice. `papers_uncapped.csv` says so for each paper.
2. Second tests in an SPSS output. When the counts are printed and the SPSS table also prints a likelihood ratio
   test or an exact p, I added these tests as separate rows on the same table (econ_h Hung Anh 2019: LR asymptotic,
   LR exact, Pearson exact; Cruz-Ruiz 2022: LR). When only sizes rows are possible (econ_h Gajdosikova 2022,
   Lamprinidou 2022), I did not add these second tests.
3. Derived and rebuilt counts. `derived` = the second column is the group size minus the printed count. `rebuilt` =
   the counts come from percentages; I used them only when the integers are unique, and when a statistic was printed,
   I checked that the rebuilt table gives it.
4. `method_quote_location`: `table header` is also used for words in the body of a table (for example an SPSS
   "Chi-Square Tests" table, or "Chi2 = ..., p = ..." in a cell). Footnotes of the main text are `results text`.
5. Only significance marks: `reported_p` as printed (`<=0.05`, `P < 0.05`, `n.s.`) or empty, with
   `reported_significant`, as in the old rows of the same paper.

## Corrections of old rows (quotes.csv)

- psych_h-ifanti11_s2, psych_h-ifanti11_s4: `method_reported` unspecified -> asymptotic. The quote names a plain
  chi-square test ("Chi-square; P = 0.02"), as for the counts row i9g of the same paper.
- vetagri_h-dogbcs18-5 (no correction made): the Results text prints the p of this test, P = 0.002622; the old row
  has `<0.005683`. The note of the quote says so.

## Token check (`scripts/check.py`)

- Every method quote of `new_rows.csv` and `quotes.csv` occurs verbatim in the full text (white space normalised).
- Every `reported_p` of the new rows occurs in the full text.
- 190 new rows have a count that is not a token of the full text. All are derived (group size minus count) or rebuilt
  (from percentages) rows: vetagri_h-amuph20 (43), econ_h-krau (22), psych_h-ijme14 (21), dentsport_h-peet (21),
  dentsport_h-liu (19), vetagri_h-mct19 (11), dentsport_h-wen (13), econ_h-ijfs910 (7), dentsport_h-lech (10),
  econ_h-noori (4), dentsport_h-bilge (4), dentsport_h-cap (3), and 12 single rows of other papers. No count of an
  `exact` row failed.
- The CSV files load with `csv.DictReader`; every `counts` cell is valid JSON; every new id is unique and is not in
  `inputs/*.csv`.

## Unclear cases per paper

### psych_h

- Roberts 2018 (fpsyg.2018.01642): 72 Mann-Whitney tests added from Tables 1-3 with the per-level counts of Tables
  4A-6C (levels in printed order). For 4 tests the counts sum to an n that differs from the test n by 1 to 7 (noted
  per row). Not added: age, riding preference (nominal), two items without counts.
- Alers 2014 (ijme.5403.2b71): 50 tests added. Many items have missing answers, so the denominator is not the group
  size. The denominator was taken from the printed percentage when one integer fits (data_source `rebuilt`). 10 tests
  were not added: the count and the percentage do not agree (list in papers_uncapped.csv). Table 2 (change over 3
  years) not added: the 'never' option is not printed.
- Hendaus 2016 (amep.s95559): 6 chi-square tests with counts in Tables 1-2 were not recorded before; added. The Table 2
  header prints 'Strongly disagree' first and 'Strongly agree' last; the text shows that the order is the same as in
  Table 1, so the labels are read as swapped. A 7th test (feedback, % only) added as a sizes row.
- Arvidson 2015 (meo.v20.29297): the old rows say 6 tests (n_tests_same_size = 6), the paper has 9. 3 sizes rows added.
  The coordinator can change n_tests_same_size of the old rows to 1.
- Lillo-Martin 2014 (fpsyg.2014.01163): 2 IGOR rows of the 8-test series and 4 speech-vs-sign rows added as sizes
  rows. The old rows give n_tests_same_size = 8 (risk of double count for the 2 IGOR rows). The Table 1 n for TOM (839)
  is below the printed range (943-4671).
- Assous 2018: the gender test (X2 = 8.865, p = 0.03, 2 df) was not recorded before; added. The printed p looks large.
- Swenne 2018: ED diagnosis by ED group not added (the 'No ED' column prints 0/0/0/0).

### econ_h

- Kraus 2021: 22 tests rebuilt from column percentages with the column sizes of the old rows (149, 1353, 514, 310).
  21 rebuilt tables give the printed X2; 'social therapy classes' gives 7.78, printed 8.78.
- Chamboko 2021 (ijfs9010010): the 7 tests of Table 2 were not recorded before. Rebuilt from 2-decimal row
  percentages; the only bettor group size that fits all 14 percentages is 304 (non-bettors 736). All 7 rebuilt tables
  give the printed X2 to 4 decimals.
- Hoyer 2018: the 'binomial tests' on treatment differences (Section 6.3.1) are not added; their tables are not clear.
- Raihani 2016: 7 tests added (the old note said 4).
- Chowdhury 2021: 10 LR chi-square tests of stage 2 added; group sizes from count / proportion (unique integers).
- Megbowon 2023: 14 sizes rows added (Table 3, percentages only). Table 3 prints "p < 0.00" for several tests; copied
  as printed.
- Garcia 2014: Study 4 conditions: the Table 5 header repeats 'Breaking Letter And Spirit'; the text names the second
  condition 'Breaking Spirit, Not Letter'. 30 per condition assumed (60 participants, all % are multiples of 1/30).

### vetagri_h

- Lagrada 2020: 54 Fisher tests added (all drugs of Tables 1 and 2). p is not printed; significance from the asterisk.
  Table 1 fosfomycin, swine: cell printed '(0%)*' without a count, read as 0.
- ElTahir 2018: village test, individual level, rebuilt from Table 5 gives X2 = 85.86, printed 89.677.
- Adam 2014: the old note said 9 more tests in Table 1; the JATS Table 1 has 3 more (added).
- Mshelia 2013: Table 5 gives 2 chi-square tests with counts (campylobacteriosis vs brucellosis); added as counts rows
  (the old rows of this paper are all sizes rows).
- Suarez 2018: one post hoc Fisher test with p in the text added (Dutch BCS 3 vs BCS 5). The other post hoc comparisons
  are not listed by the paper.

### dentsport_h

- Montuori 2021: 3 rows of Table 1 repeat a table that is already recorded (transposed); not added.
- Saczuk 2019: in tables 6-7, a test with no chi-square value but a p is a Fisher test by the rule of the methods
  ("Fisher's exact test was used and there was no chi-square, only p"); recorded as exact. Rows with a chi-square
  value keep `unspecified` (Yates or not is not stated per test).
- Lee 2018: Table 1 prints a p per category row (NS / P < 0.01), also for 6 practice-type rows. The table of these
  per-row tests is not stated; not added.
- Capella 2017: past treatment for SUD not added (the % do not fit N = 60 / 62). The Mann-Whitney tests on single
  categories of consumption pattern and relapses are not added (layout not clear).
- Ziebolz 2012: tooth-level tests (number of lost teeth) not added; the table of the test is not printed.
- Liu 2012: the abstract test 'at least one negative impact' rebuilt from 56.51% of 538 and 12.94% of 85 (unique).
