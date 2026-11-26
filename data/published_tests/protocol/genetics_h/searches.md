# genetics_h: searches

All searches: Europe PMC REST search API (`resultType=lite`, default relevance order), run on 2026-11-25 (UTC).
Full texts: Europe PMC `/{PMCID}/fullTextXML`, saved in `src/`. Papers were read in the order returned
(first 2 to 4 results of each query; see the table at the end).

| # | query | hits | read (in order) |
|---|-------|------|-----------------|
| 1 | `JOURNAL:"BMC Med Genet" AND "Hardy-Weinberg" AND "genotype frequencies" AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2010]` | 154 | PMC2829010, PMC2833147, PMC2830932, PMC2988760 |
| 2 | `JOURNAL:"Mol Vis" AND "Hardy-Weinberg" AND OPEN_ACCESS:y AND PUB_YEAR:[2008 TO 2013]` | 195 | PMC3786451 (read), PMC3782368, PMC3668686, PMC3398488 (excluded: no DOI) |
| 3 | `JOURNAL:"Genet Mol Biol" AND "Hardy-Weinberg" AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2015]` | 114 | results 1, 2, 4, 6: PMC4763321, PMC4530642, PMC4415558, PMC4171762 (results 3 PMC4612593 and 5 PMC4171772 not read) |
| 4 | `JOURNAL:"G3 (Bethesda)" AND "segregation ratio" AND "chi-square" AND OPEN_ACCESS:y AND PUB_YEAR:[2011 TO 2019]` | 17 | PMC6829139, PMC6723138, PMC6505134, PMC4978915 |
| 5 | `JOURNAL:"PeerJ" AND "Hardy-Weinberg" AND "genotype" AND PUB_YEAR:[2013 TO 2019]` | 118 | results 1, 2, 3, 5: PMC6472467, PMC6836753, PMC6679645, PMC5827040 (result 4 PMC6237114 not read) |
| 6 | `JOURNAL:"Hereditas" AND "chi-square" AND "segregation" AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2022]` | 2 | PMC5899335, PMC5226094 |
| 7 | `JOURNAL:"Front Genet" AND "Hardy-Weinberg" AND "case-control" AND PUB_YEAR:[2014 TO 2019]` | 77 | results 1, 2, 6: PMC6690263, PMC6546831, PMC6962328 (results 3 PMC6422869 meta-analysis, 4 PMC6753222, 5 PMC6812609 methods paper not read) |
| 8 | `JOURNAL:"Genet Sel Evol" AND "chi-square" AND "genotype frequencies" AND PUB_YEAR:[2006 TO 2018]` | 3 | PMC4980790 |
| 9 | `JOURNAL:"BMC Genet" AND "Mendelian" AND "chi-square" AND PUB_YEAR:[2006 TO 2019]` | 45 | PMC6398231, PMC4151023, PMC6694670 |
| 10 | `JOURNAL:"Hum Genomics" AND "Hardy-Weinberg" AND PUB_YEAR:[2006 TO 2016]` | 34 | PMC4965732, PMC4635554, PMC4898353, PMC4776394 |
| 11 | `JOURNAL:"Heredity (Edinb)" AND "segregation" AND "chi-square" AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2013]` | 0 | - |
| 12 | `JOURNAL:"BMC Med Genet" AND "Hardy-Weinberg" AND "Fisher" AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2008]` | 11 | PMC1831766, PMC2225392 |
| 13 | `JOURNAL:"Genet Mol Biol" AND "chi-square" AND "genotype" AND OPEN_ACCESS:y AND PUB_YEAR:[2011 TO 2013]` | 14 | PMC3715282, PMC3389526 |

Notes
- Deviations from the protocol: 6 results inside the read range were not read (listed above): two were chosen
  out because the titles showed a meta-analysis or a methods paper (no new count data), and the others because
  the first download attempt failed (HTTP 503) and the list was not completed afterwards. These papers are not in
  `excluded.csv` (not read).
- Molecular Vision does not assign DOIs, so its papers were recorded in `excluded.csv` and not transcribed.
- Cap: at most 6 rows per paper in `genetics_h.csv` and 6 rows per paper in `sizes.csv`, first in reading order.
