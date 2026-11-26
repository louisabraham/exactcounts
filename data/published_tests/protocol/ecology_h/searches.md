# Searches (audit ecology_h)

All searches: Europe PMC REST search API (resultType=lite, default relevance order), run on 2026-11-25.
Papers were read in the order returned. Papers already in published_tests.csv were skipped.

| # | date | query | results read |
|---|------|-------|--------------|
| 1 | 2026-11-25 | `JOURNAL:"PeerJ" AND "goodness of fit" AND "sex ratio" AND PUB_YEAR:[2013 TO 2019] AND OPEN_ACCESS:y` | 1-4 |
| 2 | 2026-11-25 | `JOURNAL:"Journal of Insect Science" AND "chi-square" AND "choice" AND PUB_YEAR:[2006 TO 2019] AND OPEN_ACCESS:y` | 1-6, 10 (7, 8, 11, 12 not read; 9 full text not retrieved) |
| 3 | 2026-11-25 | `JOURNAL:"Royal Society Open Science" AND ("chi-square" OR "χ2") AND ("sex ratio" OR "choice test" OR "habitat use") AND PUB_YEAR:[2014 TO 2019]` | 1-5 |
| 4 | 2026-11-25 | `JOURNAL:"Animals (Basel)" AND "chi-square" AND ("preference" OR "sex ratio" OR "behaviour") AND PUB_YEAR:[2011 TO 2021]` | 1-5 |
| 5 | 2026-11-25 | `JOURNAL:"Biology Letters" AND ("chi-square" OR "Fisher") AND ("choice" OR "sex ratio") AND PUB_YEAR:[2006 TO 2016] AND OPEN_ACCESS:y` | 1, 4 (2 is human psychology, 3 is a review) |
| 6 | 2026-11-25 | `JOURNAL:"ZooKeys" AND ("chi-square" OR "χ2") AND ("sex ratio" OR "habitat") AND PUB_YEAR:[2008 TO 2021]` | 3, 6 (1, 2 community diversity indices; 6 no full text) |
| 7 | 2026-11-25 | `JOURNAL:"Behav Ecol" AND ("chi-square" OR "G-test" OR "Fisher exact") AND ("choice" OR "sex ratio") AND PUB_YEAR:[2006 TO 2015] AND OPEN_ACCESS:y` | 1-4 |
| 8 | 2026-11-25 | `JOURNAL:"BMC Ecol" AND ("chi-square" OR "G-test") AND ("preference" OR "sex ratio" OR "habitat selection") AND PUB_YEAR:[2006 TO 2019]` | 1-5 |
| 9 | 2026-11-25 | `JOURNAL:"Oecologia" AND ("chi-square" OR "G-test") AND ("availability" OR "selection") AND PUB_YEAR:[2006 TO 2018] AND OPEN_ACCESS:y` | 1-4, 7 |
| 10 | 2026-11-25 | `JOURNAL:"Ecosphere" AND ("chi-square" OR "Fisher") AND ("habitat" OR "diet") AND PUB_YEAR:[2010 TO 2020]` | none (all 4 hits are ecosystem services or nutrient studies, not animal ecology) |
| 11 | 2026-11-25 | `JOURNAL:"Front Ecol Evol" AND ("chi-square" OR "Fisher exact") AND ("sex ratio" OR "choice")` | 1-2 |
| 12 | 2026-11-25 | `"sex ratio" AND "1:1" AND ("chi-square" OR "χ2") AND (bird OR lizard OR frog OR fish) AND PUB_YEAR:[2006 TO 2012] AND OPEN_ACCESS:y` | 1, 3, 5-8 (PLOS ONE hits 2, 4 skipped: journal already frequent in the dataset) |
| 13 | 2026-11-25 | `"habitat" AND "availability" AND "chi-square goodness" AND PUB_YEAR:[2006 TO 2014] AND OPEN_ACCESS:y` | 1, 2, 5 (PLOS ONE hits skipped) |
| 14 | 2026-11-25 | `"Mann-Whitney" AND "Likert" AND ("zoo" OR "wildlife" OR "conservation") AND PUB_YEAR:[2008 TO 2019] AND OPEN_ACCESS:y` | 1, 2 (PLOS ONE hits skipped) |
| 15 | 2026-11-25 | `JOURNAL:"Insects" AND ("chi-square" OR "χ2") AND ("choice" OR "sex ratio") AND PUB_YEAR:[2010 TO 2020]` | 1-4, 6-8 (5 is molecular) |
| 16 | 2026-11-25 | `JOURNAL:"Front Zool" AND ("chi-square" OR "G-test" OR "Fisher") AND ("choice" OR "sex ratio" OR "preference")` | none (top hits all 2023-2026, outside the target years of this audit) |
| 17 | 2026-11-25 | `JOURNAL:"BMC Evol Biol" AND ("chi-square" OR "Fisher exact") AND ("sex ratio" OR "mate choice") AND PUB_YEAR:[2006 TO 2015]` | 1-6 |
| 18 | 2026-11-25 | `JOURNAL:"J Insect Sci" AND ("sex ratio" AND "1:1") AND PUB_YEAR:[2006 TO 2016]` | 1-6 |
| 19 | 2026-11-25 | `"contingency table" AND "chi-square" AND ("behaviour" OR "behavior") AND (primate OR bird OR lizard OR dolphin) AND PUB_YEAR:[2006 TO 2016] AND OPEN_ACCESS:y NOT JOURNAL:"PLoS One"` | 1, 5, 7 (2 neuroscience, 3 poultry transport, 8 human genetics: out of field; 4 Scientific Reports skipped: journal frequent; 6 already read) |
| 20 | 2026-11-25 | `"Mann-Whitney" AND ("score" OR "scale") AND ("behaviour" OR "behavior") AND ("zoo" OR "shelter" OR "captive") AND PUB_YEAR:[2010 TO 2018] AND OPEN_ACCESS:y NOT JOURNAL:"PLoS One"` | 2, 3, 5, 8 (PeerJ hits 1, 7 skipped: PeerJ already at the 25% cap of this audit; Scientific Reports hits skipped) |
| 21 | 2026-11-25 | `"diet" AND ("prey" OR "stomach") AND ("chi-square" OR "G-test") AND "availability" AND PUB_YEAR:[2006 TO 2017] AND OPEN_ACCESS:y NOT JOURNAL:"PLoS One"` | 5, 7, 8 (PeerJ and Scientific Reports hits skipped, same reason) |
| 22 | 2026-11-25 | `("G*Power" OR "power analysis") AND "chi-square" AND ("animal behaviour" OR "animal behavior" OR "wildlife") AND PUB_YEAR:[2010 TO 2022] AND OPEN_ACCESS:y NOT JOURNAL:"PLoS One" NOT JOURNAL:"Sci Rep"` | 1 (2, 6 veterinary; 3, 4, 7, 8 human health; 5 review: out of field) |

Notes
- "results read" lists the ranks (1 = first result returned) of the papers that were read in full. Hits outside the
  field of this audit (human health, neuroscience, molecular work) were not read.
- PLOS ONE and Scientific Reports hits were skipped (journals already frequent in published_tests.csv). After PeerJ
  reached 15 rows (from 4 papers), PeerJ hits were also skipped to keep any single journal at or below 25% of rows.
- Full texts: Europe PMC fullTextXML; when Europe PMC timed out, NCBI E-utilities efetch (db=pmc) for the same PMCID.
  One table (Martin-Vega and Baz 2013, Table 1) is only an image in the full text; it was read from the image
  (src/img/PMC3735048_t01_01.jpg).
