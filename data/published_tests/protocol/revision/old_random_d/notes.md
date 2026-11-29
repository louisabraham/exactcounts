# Revision, part old_random_d (random_pmc ranks 301 to 400)

## Method

- Scope: the 58 papers of ranks 301-400 that have rows in `inputs/random_pmc.csv` (49 with status `counts`, 9 with status
  `no_counts` and sizes rows). Papers with other statuses were not read again.
- Full texts: NCBI efetch `db=pmc` (54 papers) and Europe PMC `fullTextXML` (4 papers: PMC12174219, PMC12520358,
  PMC6490907, PMC8429730, because NCBI gave "rate limit exceeded"). Files are in `src/`.
- `tools/dump.py` printed, for each paper, the sentences that name a test, every table (cells separated by `|`) with
  its footnotes, and the figure captions (`work/dump/<rank>.txt`). I read the tables in the dumps and wrote the rows
  by hand in `work/rows/<rank>.py` (one file per rank). For the three large regular tables (ranks 305, 347, 368) a
  short script listed the cells; I checked the result against the printed table.
- `tools/build.py` writes `new_rows.csv`, `quotes.csv` and `papers_uncapped.csv` from `work/rows/*.py`. The fields
  `field`, `citation`, `journal`, `year` and `software_reported` of new rows are copied from the old rows of the paper.
  New ids continue the numbering of the old rows.
- Rules: the rules of `protocol/random_pmc/notes.md` (part d), with no cap. Orientation, derived and rebuilt counts
  follow the old rows of the same paper. Each row states the orientation in `notes`.
- Quotes: every old row of ranks 301-400 (268 rows, including 44 sizes rows) has a quote in `quotes.csv`; every new row
  has a quote. The quote is the methods sentence, plus the table footnote or table header or result sentence when one
  exists (joined with `|`). Where the paper names no test for the comparison, the quote is `none` (ranks 313 and 325).

## Results

- 542 new rows for 29 papers (all `contingency_2xk` or `contingency_rxc`, all with `counts_public` empty, as the old
  rows). Two other capped papers (311, 381) were read again and not extended (see below).
- 268 quotes for old rows. No old `method_reported` or `test_reported` was changed: every quote supports the old value.
- New rows per rank: 301: 2, 303: 13, 305: 35, 307: 6, 309: 4, 312: 6, 315: 9, 317: 35, 325: 4, 326: 4, 332: 20,
  333: 2, 334: 4, 343: 18, 344: 66, 347: 30, 353: 4, 361: 2, 363: 12, 366: 33, 368: 108, 371: 8, 375: 14, 378: 18,
  384: 2, 386: 68, 395: 6, 398: 6, 399: 3.

## Checks

1. Token check (`tools/check.py`): every count of a row marked `exact`, every `reported_p` and every
   `reported_statistic` is a token of the full text. Rows with derived cells (no = n minus yes) fail only on the
   derived cells; `tools/check_derived.py` confirms that the printed part of each derived row (first column, first row,
   or all cells but the last column or row) is in the text (0 failures). Rows that fail because counts are rebuilt:
   - 312-9, 312-10: denominators rebuilt from percentages (no = 115, 248 are not printed). 312-7 and 312-8 are also
     rebuilt from percentages, but their cells happen to be tokens of the text.
   - 317-17 (breathlessness, post-ED 46 rebuilt from 13.7% of 336; printed 6/336) and 317-35 (physiotherapy referral,
     PH 47 rebuilt from 7.5% of 626; printed 41/626). In both rows the rebuilt count gives the printed p; the printed
     count does not.
   - 333-7 (motorcycle unfavourable 34 rebuilt from the row total; printed 78), 344-55 (non-SLE 25 rebuilt from 69.44%
     of 36; printed 35), 363-11 (steroids, the two group cells swapped to fit the percentages), 378-17 (gallstones
     p-ERK positive 39 rebuilt from 67.2% of 58; printed 36). These counts are also tokens elsewhere in the text, so the
     automatic check does not flag them.
2. Quote check: every `method_quote` (each part between `|` and `...`) occurs in the full text after white-space and
   dash/quote-mark normalisation. 0 failures.
3. `new_rows.csv`, `quotes.csv`, `papers_uncapped.csv` load with `csv.DictReader`; every `counts` cell is valid JSON;
   the header of `new_rows.csv` is the header of `inputs/random_pmc.csv` plus the two quote columns.
4. All 542 new ids are unique and are not in any `inputs/*.csv`.

## Unclear cases per paper

- 301: Table 4 steatosis at follow-up, SIRD printed 39/52 (76%); 39/52 is 75%.
- 303: Table 3 neurological symptoms is labelled "No / Yes", but the counts look like "Yes / No" (compare Table 2).
  Copied as printed.
- 305: immunosuppression in acute wards has only a p-value (0.26), no counts. Not recorded.
- 307: Table 2 (walking ability at 1 and 2 weeks, 2 x 4) names no test; the methods name only t-test or chi-square.
- 311: not extended. Gender has no p. SES and diabetes preparedness print one p per level; a level-vs-rest 2 x 2 does
  not fit the printed p-values (for example SES low 7/65 vs 34/77 with p = 0.31). The layout of the test is not known.
  The coordinator can decide to add them.
- 312: commercial partners (89 (20.6%) vs 35 (29.7%)) not recorded: the denominator is 432 or 433 (not unique).
  "Able to find a condom": total printed 426, but 321 + 104 = 425. Type of contraceptive: total 59 for "other", but
  40 + 18 = 58.
- 317: chest X-ray result prints only "normal" and "significantly improved"; the third column ("other") is derived
  from the denominator. The test layout is not stated.
- 326: 10-year CVD risk has 7 classes (the class printed "<40%" is likely ">40%"); the classes sum to one less than the
  urban and semi-urban n. Table 4 semi-urban denominator for "optimal preventive treatment" is 1211, not 1214.
- 332: all Table 1 rows recorded (Table 1 is also an image; the XML table was used).
- 333: Table 4 mortality status, motorcycle cells sum to 77, not 78.
- 343: survey-weighted, rounded counts (as the old rows).
- 344: several Table 1 and 3 p-values do not fit Fisher on the printed counts (for example low C3/C4, 0.66 vs 0.43;
  small placenta in Table 3, 0.49 vs 0.17). Copied as printed. "Other placental processes" no-SGA prints 12 (57.14%);
  12/16 is 75%.
- 353: bad outcome (7 (82.5%)) not recorded: no integer denominator gives 82.5%.
- 361: aphasia severity (0/1/2) is ordinal, the paper used Pearson chi-square.
- 363: steroids row, the counts are in the wrong columns (2 = 11% and 8 = 61% fit 2/18 and 8/13). Recorded as
  ECMO 8, no ECMO 2 (rebuilt). Rows with a star have `reported_p` "<0.05 (asterisk)"; rows without a star have an empty
  `reported_p` and `reported_significant = false`, as the old rows.
- 366: Table 2 prints one p for each FIB-4 level. Recorded as level vs the other levels (an interpretation); for
  1.3-2.67 this layout gives p = 0.07, printed 0.01. Remote residence (p = 0.04) has no asterisk.
- 368: many printed percentages do not fit the counts (old notes). In Table 4, did-not-reach-CEP PCI + medical is 200,
  not 203. Stars after p-values (significance marks) were not copied into `reported_p`.
- 375: Numano class IIA is 0 in both groups and is dropped (2 x 5).
- 378: old rows 378-1 and 378-3 use 63 p-ERK positive adenocarcinomas (rebuilt), but old row 378-5 uses the printed 65.
  The coordinator can make them the same. New rows: Table 2 (6 variables x 2 markers), Table 3 overall (2 x 5, two
  markers), and 4 pairwise tests from the Table 3 footnote. The footnote "adenoma lesions vs poorly-differentiated"
  (p = 0.08 and 0.05) does not fit the adenoma canceration row (Fisher about 0.005-0.008). Layout uncertain.
- 381: not extended. The fifth test (constipated at baseline, 19/19 vs 15/15, p = 0.67) has one empty column.
- 384: iron infusion rate (46.5% vs 8.6%) not recorded: no count of 117 gives 8.6%. Table 3 header gives intervention
  n = 138, but 14 (13.9%) fits 101. Transfusion p-values are equal to the logistic-regression p-values.
- 386: Table 3 and Table 5 compare matched pairs; the paper names only chi-square, but some p-values look like Fisher
  values (fever 0/56 vs 2/56, p = 0.495). Table 5 denominators are 125 or 126 (from the two-decimal percentages);
  a zero cell takes the denominator of the other group. After PSM, performance status 2 is 0 in both groups and dropped.
- 395: MS disability prints only two of three levels; the third is derived from 1725 available patients (footnote) and
  from n = 8 (moderate group, all assumed available).
- 399: diabetes and COVID-treatment rows not recorded (other denominators, not derivable). PCR row, ECM 356 (86.7%):
  356/408 is 87.3%.
