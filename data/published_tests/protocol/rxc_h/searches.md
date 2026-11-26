# rxc_h searches

All searches ran on 2026-11-26 on Europe PMC (REST search, `OPEN_ACCESS:y AND HAS_FT:y` added to each query).
Results are taken in the order returned. "Read" means that the JATS full text was downloaded to `src/` and
screened: (1) a script (`tools/cand.py`) lists every table block with 3 or more levels and 3 or more count
columns, (2) the methods and table footnotes are searched for Fisher, Freeman-Halton, chi-square, Monte Carlo
and the software, (3) each candidate block is read in the table and the test is matched to its footnote.
Papers already in `published_tests.csv` are marked and skipped (only W2 #1 was a duplicate; W2 was not used).

Scope: tests of independence on r x c tables with r >= 3 and c >= 3, all cells printed. 2 x k tables, tables
with only a "Total" third column, and binary rows tested one at a time across 3 groups are out of scope
(listed in `excluded.csv` with the reason). A level with zero counts in all columns is dropped; when the drop
gives a 2 x k table, the test is not recorded.

| id  | query                                                                                                                                                                                                                                                                                                                               | hits | results used                                                                                                     |
| --- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ---- | ---------------------------------------------------------------------------------------------------------------- |
| P1  | `"Freeman-Halton" AND JOURNAL:"PLoS One" AND PUB_YEAR:[2010 TO 2019]`                                                                                                                                                                                                                                                               | 46   | pilot, then 1-13 read (#1 is also A1 #17); #14-#25 not read (time)                                               |
| B1  | `"Freeman-Halton" AND ("3 × 3" OR "3x3" OR "3 x 3" OR "R × C" OR "r × c" OR "larger than 2 × 2") AND (JOURNAL:"BMC*") AND PUB_YEAR:[2006 TO 2020]`                                                                                                                                                                                  | 0    | none (journal wildcard not supported)                                                                            |
| A1  | `"Freeman-Halton" AND ("3 × 3" OR "3x3" OR "3 x 3" OR "R × C" OR "r × c" OR "larger than 2 × 2") AND PUB_YEAR:[2006 TO 2020]`                                                                                                                                                                                                       | 128  | 1-30 read                                                                                                        |
| A2  | `("3 × 3 contingency" OR "3 x 3 contingency" OR "3x3 contingency" OR "4 × 3 contingency" OR "3 × 4 contingency" OR "4 × 4 contingency") AND ("chi-square" OR "Fisher") AND PUB_YEAR:[2006 TO 2016]`                                                                                                                                 | 22   | 1-22 read (#4 Nat Neurosci: no XML full text)                                                                    |
| A3  | `"Fisher-Freeman-Halton" AND ("three groups" OR "four groups") AND (JOURNAL:"Medicina (Kaunas)" OR JOURNAL:"J Clin Med" OR JOURNAL:"Children (Basel)" OR JOURNAL:"Healthcare (Basel)" OR JOURNAL:"BMC Oral Health" OR JOURNAL:"Medicine (Baltimore)") AND PUB_YEAR:[2015 TO 2023]`                                                  | 14   | 1-14 read                                                                                                        |
| A4  | `("Freeman-Halton" OR "Fisher-Freeman-Halton") AND ("three groups" OR "four groups") AND PUB_YEAR:[2006 TO 2014]`                                                                                                                                                                                                                   | 30   | 1-24 read; #25-#30 are withdrawn abstracts (no text)                                                             |
| W1  | `("fisher.test" AND "workspace") AND ("contingency table" OR "Monte Carlo" OR "simulated")`                                                                                                                                                                                                                                         | 0    | none                                                                                                             |
| W2  | `("Fisher" AND "workspace" AND ("contingency" OR "Freeman-Halton"))`                                                                                                                                                                                                                                                                | 74   | not used: results are 2024-2026 and mostly off topic ("workspace" in other senses); #1 is already in the dataset |
| A5  | `("Fisher-Freeman-Halton" OR "Freeman-Halton") AND ("three groups" OR "four groups" OR "3 × 3" OR "3 × 4") AND (JOURNAL:"PeerJ" OR JOURNAL:"Front Vet Sci" OR JOURNAL:"BMC Vet Res" OR JOURNAL:"Animals (Basel)" OR JOURNAL:"Vet Sci" OR JOURNAL:"BMC Oral Health" OR JOURNAL:"J Appl Oral Sci") AND PUB_YEAR:[2014 TO 2024]`       | 16   | 1-16 read (#4 is also A3 #3)                                                                                     |
| A6  | `"Fisher Freeman Halton" AND "Monte Carlo" AND ("three groups" OR "four groups") AND PUB_YEAR:[2016 TO 2023]`                                                                                                                                                                                                                       | 8    | 1-8 read (#2 is a preprint without PMC full text, not read)                                                      |
| A7  | `("Fisher-Freeman-Halton" OR "Fisher Freeman Halton") AND ("three groups" OR "four groups") AND (JOURNAL:"Medicine (Baltimore)" OR JOURNAL:"BMC Pediatr" OR JOURNAL:"BMC Med Educ" OR JOURNAL:"BMC Public Health" OR JOURNAL:"Front Psychiatry" OR JOURNAL:"Front Public Health" OR JOURNAL:"Sci Rep") AND PUB_YEAR:[2015 TO 2022]` | 8    | 1-8 read                                                                                                         |
| A8  | `("Freeman-Halton" OR "Fisher-Freeman-Halton") AND ("three groups" OR "3 groups" OR "among the groups") AND PUB_YEAR:[2015 TO 2019]`                                                                                                                                                                                                | 83   | 1-15 read (#4, #5, #12 also in A1)                                                                               |

## Papers with recorded tests, by search

- A1: Taha 2018 (PLoS One), Dorterler 2019 (Lung India), Heinz 2019 (BMC Psychiatry), Peretz 2020 (BMC Pregnancy
  Childbirth), Kampan 2020 (Sci Rep).
- A2: Johnson 2015 (Open J Stat), Masso 2015 (PeerJ), Njage 2014 (Microbial Biotechnology).
- A3: Kucukkaraca 2023 (Children), Ugur 2023 (Healthcare), Matsuura 2023 (Healthcare), Immohr 2022 (J Clin Med).
- A4: Hamre 2009 (Eur J Health Econ), Deschamps 2013 (PLoS One), Rossi 2013 (J Headache Pain), Kramer 2012
  (Health Qual Life Outcomes).
- A6: Elbasan 2023 (PLoS One), Amanvermez Senarslan 2022 (Turk Gogus Kalp Damar Cerrahisi Derg), Oguz 2021
  (Asia Pac J Oncol Nurs).
- A7: Olander 2022 (BMC Pediatr), Li 2021 (Sci Rep).
- A8: Ipek 2019 (Turk J Med Sci), Caldas 2018 (Front Psychol), Cvejoska-Cholakovska 2019 (OA Maced J Med Sci),
  Martin 2017 (AIDS), Matsunaga 2015 (J Bras Pneumol).
- P1: Uutela 2018, van den Berge 2018, Kim 2017 (all PLoS One).

## Notes

- Yield: most hits for "Freeman-Halton" are 2 x k tables (two groups, or a binary outcome by 3 groups). About 1
  paper in 4 read has an r x c test with printed cells.
- Counts derived from printed counts: Taha 2018 (site columns summed to the 4 countries named in the methods).
  Rebuilt counts: Heinz 2019 (from column % and column n; the rebuilt table gives the printed X2 = 73.03),
  Cvejoska-Cholakovska 2019 (one garbled cell).
- Infeasible exact tests: no paper read says that the exact test was not feasible. Several use Monte Carlo
  (Dorterler, Heinz, Senarslan, Elbasan, Oguz, Matsunaga) without a reason. Two tables have large n (Li 2021,
  n = 438,747; Taha 2018, n = 1987, 6 x 4). `sizes.csv` has one table that is not printed (Tyakht 2014,
  n = 24,628, simulated p).
- Auditor checks with scipy / R `fisher.test` are in `notes` (rows where the printed p does not match the
  printed counts: Immohr #1, Ugur #1, Deschamps #1, Kim #1, Njage #1, Kampan #1).
