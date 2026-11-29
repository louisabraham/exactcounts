# Part old_targeted (revision 2026-11)

Audits: infeasible, ext_large, ext_smallp, ext_ordinal, other_algorithms, ks_h, ks_econ, cvm_h, digits_h, rxc_h,
ranks_h (478 old rows, 154 papers).

## Method

- DOI to PMCID: NCBI idconv. Full text: NCBI efetch `db=pmc` (JATS XML), in `src/PMC*.xml`. All 154 papers have a
  full text in PMC. No paper needed the journal page.
- For each paper, a script printed the rows of the paper, each sentence that names a test, and each table caption
  and footnote. I chose the quote from this list and read the tables when the quote was not clear.
- Quotes are copied from the XML text. The check removes all white space and then searches the quote in the full
  text (a XML cell break gives a space, or no space, in different places). Text cut with `...` is checked part by part.
- Capped papers: every paper with 6 rows, and every paper whose notes say "first 6 kept" or "cap", was read again.
  The tests after the cap were added with the rules of the audit of the paper (for example ranks_h: ordinal, 3 or
  more levels, independent groups).
- New ids continue the id pattern of the paper (`ranks_h-psoter-7`, `ks_h-putri25_t5edu`, `cvm_h-coronel24_djia_w2`).

## Results

- `quotes.csv`: 478 rows (all old rows of the 11 audits).
- `new_rows.csv`: 89 new rows in 13 papers (`papers_uncapped.csv`, 16 papers read again). No sizes rows.
- Corrections of old rows (11 method, 1 test), each with "method corrected 2026-11 from the quote" in `note`:
  - infeasible-09 (Jacoby 2022): `asymptotic` to `exact`. The footnote says the Fisher exact p could not be computed
    ("insufficient memory"); no p is printed.
  - rxc_h-hein-1 (Heinz 2019): `monte_carlo` to `asymptotic`, and the test to Pearson chi-square. The Table 4 test is
    "χ2 = 73.03, df = 12, p < .001". The Fisher-Freeman-Halton Monte Carlo test of the methods is for another table
    (management of a suicidal caller, p = 0.44).
  - ext_ordinal FMED_3, DENT_4, DENT_5, MEDIC_18, FNEUR_19 and rxc_h lith-1 to lith-4: `asymptotic` to `unspecified`.
    The papers say "chi-square or Fisher's exact test" with no test per row (rule 1 of random_pmc). The printed p
    equals the Pearson chi-square p, as the old notes say.

## Unclear cases (for the coordinator)

- ext_smallp tooth_ATF1, tooth_DUSP10 (Williams 2018): the footnote says "Fisher Exact test", but the printed p is
  the asymptotic chi-square p. `method_reported` kept as `asymptotic`.
- ext_smallp hh_* (Nurm 2026): the footnote says sparse rows were retested with Fisher's exact test; the printed p
  is the chi-square p. Kept as `asymptotic`.
- ext_smallp rice_EPI* (Sun 2023): the methods say "Chi-square independence test" (chisq.test); the Table 6 footnote
  says deviation from 1:1:1:1 (goodness of fit, as in the rows).
- ext_smallp gd_* (Konarbayeva 2026): the Results text and the Table 1 footnote name the opposite tests for
  N370S/N370S and L444P/RecNciI. Rows follow the table.
- cvm_h-morzy16: the paper does not say how p was computed; `monte_carlo` is the default of BenfordTests.
- ks_h-pyles21_hec_rec (new): the Table 2 footnote names the KS test; the Results text names a BH-adjusted Fisher
  exact test (p > 0.05) for this comparison.
- ks_h-manuppelli26: the old note mentions one more exact KS test (Table 2, change in comfort, n = 51). It is a test of
  change scores with no stated levels; no sizes row added.
- ranks_h gerbil-10, gerbil-12 (new): the Table 1 footnote gives one bound, P≤0.003, for the PMN tests of controls
  against both infected groups at 45 days and six months. Recorded as `≤0.003`.
- ranks_h Junior 2015: "MN (P=0.01) and PMN (P=0.04) ... at six months ... than in the 45 days" are not recorded
  (the groups of these tests are not clear).
- ranks_h yosmd-12, yosmd-13 (Yoshida 2017): the "strongly agree" cells are the same in both items (28, 4).
  ranks_h psoter-17, psoter-18: the presidents row is the same for state and federal agencies. Copied as printed.
- digits_h phillips-8, phillips-9: printed n (105, 201) does not equal the digit sum (107, 203).
- rxc_h mats2-7, mats2-8: some row percentages do not match the counts; column totals match.
- Some quotes name a software that the old row gives as "not stated" (for example Hsu 2023 SAS 9.4, Putri 2025
  SPSS 29.0). The `note` of `quotes.csv` says so. `software_reported` was not changed.
- Quotes of infeasible-04, infeasible-05, ext_large-39 have 440 to 470 characters (two parts joined).

## Checks

1. Token check of the new rows: every count and every number in `reported_p` occurs as a token in the full text.
   89 of 89 rows pass (ranks_h-slezak-7 counts are derived from per-animal grades; the grades occur in the text).
2. Quote check: all 478 + 89 quotes occur in the full text (white space removed). No failure.
3. Both CSV files load with `csv.DictReader`; every `counts` cell is valid JSON.
4. New ids are unique and do not occur in `inputs/*.csv`.
