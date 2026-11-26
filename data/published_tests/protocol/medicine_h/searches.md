# medicine_h searches

All searches: Europe PMC REST API (`/search`, `resultType=lite`), run 2026-11-25. Results taken in the order returned.
Scope rule for this audit: tests on 2 x k tables with k >= 3, r x c tables, GOF, rank tests on ordinal levels,
Barnard / Boschloo, chi-square power. 2 x 2 Fisher / chi-square tests are not recorded (the audit scope is
categorical variables with 3 or more levels).

| id | date | query | hits | read |
|----|------|-------|------|------|
| Q1 | 2026-11-25 | `"Freeman-Halton" AND JOURNAL:"BMC Infect Dis" AND PUB_YEAR:[2006 TO 2019] AND OPEN_ACCESS:y` | 5 | 1-5 |
| Q2 | 2026-11-25 | `"Fisher-Freeman-Halton" AND JOURNAL:"Trials" AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2023]` | 2 | 1-2 |
| Q3 | 2026-11-25 | `"chi-square test" AND "Fisher" AND JOURNAL:"Emerg Infect Dis" AND PUB_YEAR:[2006 TO 2015] AND OPEN_ACCESS:y` | 3 | 1-3 |
| Q4 | 2026-11-25 | `"Freeman-Halton" AND JOURNAL:"Medicine (Baltimore)" AND PUB_YEAR:[2015 TO 2020]` | 3 | 1-3 (tables are images; read from the PMC table images) |
| Q5 | 2026-11-25 | `"Freeman-Halton" AND JOURNAL:"BMC Cancer" AND PUB_YEAR:[2006 TO 2014]` | 4 | 1-4 |
| Q6 | 2026-11-25 | `"Freeman-Halton" AND JOURNAL:"BMJ Open" AND PUB_YEAR:[2011 TO 2016]` | 3 | 1-3 |
| Q7 | 2026-11-25 | `"Fisher exact test" AND "chi-square" AND JOURNAL:"Pan Afr Med J" AND PUB_YEAR:[2010 TO 2016]` | 5 | 1-5 |
| Q8 | 2026-11-25 | `"Freeman-Halton" AND JOURNAL:"Int J Environ Res Public Health" AND PUB_YEAR:[2010 TO 2019]` | 1 | 1 |
| Q9 | 2026-11-25 | `"Freeman-Halton" AND JOURNAL:"PLoS Med" AND PUB_YEAR:[2006 TO 2023]` | 2 | 1-2 |
| Q10 | 2026-11-25 | `"Freeman-Halton" AND JOURNAL:"BMC Public Health" AND PUB_YEAR:[2006 TO 2018]` | 2 | 1-2 |
| Q11 | 2026-11-25 | `"Freeman-Halton" AND JOURNAL:"J Med Case Rep"` | 0 | - |
| Q12 | 2026-11-25 | `"Freeman-Halton" AND JOURNAL:"BMC Med Res Methodol"` | 2 | 1-2 |
| Q13 | 2026-11-25 | `"chi-square" AND "Fisher" AND "Monte Carlo" AND JOURNAL:"BMC Infect Dis" AND PUB_YEAR:[2010 TO 2013]` | 1 | 1 |
| Q14 | 2026-11-25 | `"Freeman-Halton" AND JOURNAL:"Emerg Infect Dis"` | 3 | 1-3 (no. 2 is 2004, outside the window) |
| Q15 | 2026-11-25 | `"exact test was not" AND "chi-square" AND JOURNAL:"BMC Infect Dis" AND PUB_YEAR:[2006 TO 2020]` | 648 | none (the phrase was not applied as a phrase; results not read) |
| Q16 | 2026-11-25 | `"chi-square test" AND "Fisher" AND JOURNAL:"J Med Case Rep" AND PUB_YEAR:[2006 TO 2023]` | 0 | - |

Notes
- Q15 was a test of a phrase search; Europe PMC did not apply the phrase and the results were not read (no paper taken from it).
- Medicine (Baltimore) tables are images in the JATS files; they were read from the PMC table images (src/img/).
- Full texts: PMC OAI (`pmc.ncbi.nlm.nih.gov/api/oai/v1/mh/`, JATS) because the Europe PMC fullTextXML endpoint timed out; files in src/.
- Self-check: check.py (scipy asymptotic p and R fisher.test exact or Monte Carlo p); mismatches are written in the notes column.
