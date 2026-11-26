# ranks_h searches

All searches run on 2026-11-26. Scope: Mann-Whitney U / Wilcoxon rank-sum tests between two independent groups on
ordinal data (Likert items, severity grades, histological scores, ordered classes) when the paper prints the
per-level counts of both groups. Results are taken in the order returned (Europe PMC relevance order).

Full texts: JATS XML from NCBI PMC (efetch) or Europe PMC (`fullTextXML`), in `src/`. Screen of each full text:

1. All sentences with Mann-Whitney, Wilcoxon, rank-sum or U test, and all tables whose caption, cells or footnote
   name one of these tests, with a count of table rows that hold two or more count cells.
2. Every table with count rows was read in full, with its footnote and the Results text for the p-values.
3. Papers with no such table were excluded with the reason in `excluded.csv` (screen of the test sentences and
   table captions; most of these papers apply Mann-Whitney to continuous measures only).

Papers already in `published_tests.csv` (`doi` column) are marked DUP and skipped. Binary (2-level) rows and nominal
rows tested by Mann-Whitney were not kept (not ordinal with 3 or more levels). Pairs of groups that hold the same
subjects (paired data) were not kept.

## Europe PMC (REST search, resultType=lite)

| id  | query                                                                                                                                                                                                                           | hits  | results used                                                                                                                                            |
| --- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ----- | ------------------------------------------------------------------------------------------------------------------------------------------------------- |
| P0  | `"Mann-Whitney" AND "Likert" AND ("strongly agree") AND OPEN_ACCESS:y AND HAS_FT:y AND PUB_YEAR:[2006 TO 2026] AND (TABLE:"n (%)" OR TABLE:"strongly agree")`                                                                   | 7828  | pilot; too broad (2026 papers first), not used                                                                                                          |
| E1  | `JOURNAL:"BMC Med Educ" AND "Mann-Whitney" AND "strongly agree" AND "strongly disagree" AND OPEN_ACCESS:y AND HAS_FT:y AND PUB_YEAR:[2006 TO 2016]`                                                                             | 38    | 1-25 (#2 DUP); 1 paper with tests (Park et al. 2016)                                                                                                    |
| E2  | `JOURNAL:"BMC Anesthesiol" AND "Mann-Whitney" AND ("ASA I" OR "ASA physical status") AND ("PONV" OR "sedation score") AND OPEN_ACCESS:y AND HAS_FT:y AND PUB_YEAR:[2006 TO 2019]`                                               | 30    | 1-20 screened; no paper with tests                                                                                                                      |
| T1  | `(TABLE:"Mann-Whitney" OR TABLE:"U test") AND TABLE:"strongly agree" AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2017]`                                                                                                             | 103   | 1-30 (#7 DUP; #8 read in E1); 3 papers with tests (Yoshida et al. 2017, Yoshida et al. 2016, Quader et al. 2017)                                        |
| T2  | `(TABLE:"Mann-Whitney" OR TABLE:"U test" OR TABLE:"rank-sum") AND TABLE:"mild" AND TABLE:"moderate" AND TABLE:"severe" AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2015]`                                                           | 371   | 1-30; 6 papers with tests (Junior et al. 2015, Venturini et al. 2014, Gokyildiz et al. 2013, Menakaya et al. 2015, Peimani et al. 2014, Hu et al. 2015) |
| T3  | `(TABLE:"Mann-Whitney" OR TABLE:"U test" OR TABLE:"rank-sum") AND (TABLE:"grade 0" OR TABLE:"score 0") AND TABLE:"grade 1" AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2020]`                                                       | 165   | 1-25; 1 paper with tests (Slezak et al. 2020)                                                                                                           |
| T4  | `(TABLE:"Mann-Whitney" OR TABLE:"U test") AND TABLE:"strongly agree" AND OPEN_ACCESS:y AND PUB_YEAR:[2018 TO 2026]`                                                                                                             | 1044  | 1-25 (#1 DUP); no paper with tests (recent papers print medians or means only)                                                                          |
| T5  | `(TABLE:"Mann-Whitney" OR TABLE:"U test" OR TABLE:"rank-sum" OR TABLE:"rank sum") AND TABLE:"+++" AND TABLE:"++" AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2019]`                                                                 | 37439 | 1-25 screened; the search engine ignores "+++", so the query did not select graded tables; no paper with tests                                          |
| T1b | T1, results 31-60 (pageSize 60)                                                                                                                                                                                                 | 103   | 31-60 (#31 and #51 read in E1); 3 papers with tests (Takeuchi et al. 2016, Psoter et al. 2012, Woodruff et al. 2016)                                    |
| T6  | `(TABLE:"Mann-Whitney" OR TABLE:"U test" OR TABLE:"rank-sum") AND (TABLE:"Ramsay" OR TABLE:"sedation score" OR TABLE:"PONV score" OR TABLE:"nausea score") AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2018]`                       | 24    | 1-20; no paper with tests                                                                                                                               |
| T7  | `(TABLE:"Mann-Whitney" OR TABLE:"U test" OR TABLE:"rank-sum") AND (TABLE:"NYHA" OR TABLE:"Gleason" OR TABLE:"Child-Pugh" OR TABLE:"WHO grade" OR TABLE:"Hurley") AND TABLE:"III" AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2014]` | 69    | 1-20; 2 papers with tests (Cheng et al. 2013, Poli et al. 2014)                                                                                         |

Note on T1 and T1b: the second call (pageSize 60) returned a slightly different order for the first 30 results;
results 31-60 of that call were used, and the papers already read were skipped.

## Notes

- 64 tests from 16 papers in 15 journals (Nagoya Journal of Medical Science has 2 papers). Years 2012-2020.
- Counts are transcribed from printed tables. Two papers print per-subject grades or titres (Venturini et al. 2014,
  Slezak et al. 2020) and the per-level counts are counted from these rows (`data_source` "derived from per-...").
  One table is rebuilt from percentages and survey sizes (Quader et al. 2017, `data_source` starts with `rebuilt`).
- At most 6 tests per paper, taken in the order of the paper (tables, then text).
- Two papers have no DOI (Nagoya J Med Sci 2016, J Dent Tehran 2014); the `doi` column holds `pmcid:pmc<id>`.
- A quick asymptotic check (scipy `mannwhitneyu`, tie correction) was run on every row; differences from the printed
  value are written in `notes` (for example Yoshida et al. 2017 rows 3 and 6, Hu et al. 2015 row 1, Peimani et al.
  2014 row 3, Cheng et al. 2013 row 3, Woodruff et al. 2016 rows 2 and 3).
- Papers that print only stars or "n.s." have `reported_p` as `<0.05`, `<0.01` or `n.s.`; for "n.s." rows
  `reported_significant` is `false`.
