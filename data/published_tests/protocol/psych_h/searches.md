# psych_h searches

All searches run on 2026-11-25. Results were taken in the order returned (Europe PMC default order; NCBI esearch
`sort=relevance`). Full texts: JATS XML in `src/` (fetched with NCBI efetch `db=pmc`, because the Europe PMC
fullTextXML endpoint timed out that day). Each paper read is in `psych_h.csv`, `sizes.csv` or `excluded.csv`
(some papers are in more than one file).

| id | service | query | results read |
| -- | ------- | ----- | ------------ |
| S1 | Europe PMC REST search | `(OPEN_ACCESS:y) AND (JOURNAL:"Frontiers in Psychology") AND "Mann-Whitney" AND "Likert" AND (PUB_YEAR:[2006 TO 2019])` (158 hits) | first 8 |
| S2 | Europe PMC REST search | `(OPEN_ACCESS:y) AND (JOURNAL:"BMC Med Educ") AND ("chi-square" OR "Fisher's exact") AND "Likert" AND (PUB_YEAR:[2006 TO 2015])` (98 hits) | first 8 |
| S3 | Europe PMC REST search | `(OPEN_ACCESS:y) AND (JOURNAL:"J Educ Eval Health Prof") AND ("chi-square" OR "Fisher exact" OR "Mann-Whitney") AND (PUB_YEAR:[2006 TO 2019])` (54 hits) | first 8 |
| S4 | Europe PMC REST search | `(OPEN_ACCESS:y) AND (JOURNAL:"Med Educ Online") AND ("chi-square" OR "Fisher's exact") AND (PUB_YEAR:[2006 TO 2017])` (57 hits) | first 6 (an erratum, result 4, skipped) |
| S5 | Europe PMC REST search | `(OPEN_ACCESS:y) AND (JOURNAL:"R Soc Open Sci") AND ("chi-square" OR "Mann-Whitney") AND (participants) AND (PUB_YEAR:[2014 TO 2019])` (22 hits) | first 12; the 5 non-psychology papers (fiddler crabs, shear stress, platelets, salmon, parrot conservation) skipped as out of field |
| S6 | Europe PMC REST search | `(OPEN_ACCESS:y) AND (JOURNAL:"BMC Psychol") AND ("chi-square" OR "Fisher's exact" OR "Mann-Whitney") AND (PUB_YEAR:[2013 TO 2018])` (66 hits) | first 8 |
| S7 | Europe PMC REST search | `(OPEN_ACCESS:y) AND (JOURNAL:"Adv Med Educ Pract") AND ("chi-square" OR "Fisher's exact" OR "Mann-Whitney") AND (PUB_YEAR:[2010 TO 2016])` (42 hits) | first 8 |
| S8 | Europe PMC REST search | `(OPEN_ACCESS:y) AND (JOURNAL:"Front Psychol") AND ("chi-square" OR "Fisher's exact") AND (choice OR choose) AND (PUB_YEAR:[2010 TO 2014])` (110 hits) | first 8 |
| S9 | NCBI esearch, db=pmc, sort=relevance | `"Int J Med Educ"[ta] AND (chi-square OR "Fisher's exact") AND 2010:2017[pdat]` (10 hits) | first 3 (PMC4205539, PMC5694691, PMC4216727) |

Searches that returned nothing usable (no papers read):

- Europe PMC `JOURNAL:"Collabra"` and `JOURNAL:"Judgm Decis Mak"` queries: request timed out twice.
- NCBI esearch db=pmc: `"Collabra Psychol"[ta] AND "chi-square"`, `"Judgm Decis Mak"[ta] AND "chi-square"`,
  `"SAGE Open"[ta] AND "chi-square" AND "Likert"`, `"Psychol Sci"[ta] AND (chi-square) AND 2008:2018[pdat]`: 0 hits
  (these journals are not in PMC under these abbreviations).

Inclusion rules used while reading:

- `rank_ties`: Mann-Whitney / Wilcoxon rank-sum on a single ordinal item, ordered categories, or a discrete score
  with few levels (<= 15). Tests on multi-item scale totals with many levels or on continuous measures were not
  counted as in scope.
- Up to 6 rows per paper in reading order (tables and text in page order), separately for `psych_h.csv` and
  `sizes.csv`.
- Counts "derived" = second column computed as printed group size minus printed count; "rebuilt" = computed from
  percentages or proportions (only when the integers are unique, or when the rebuilt table gives the printed
  statistic).
