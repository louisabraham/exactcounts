# Searches, audit dentsport_h

All searches: Europe PMC REST API (`search`, resultType=lite, default relevance order), run on 2026-11-25.
Results were taken in the order returned (first N listed per query). Papers with a DOI already in
published_tests.csv were skipped.

| # | date | query | hits | taken (in order) |
|---|------|-------|------|------------------|
| 1 | 2026-11-25 | `(JOURNAL:"BMC Oral Health") AND PUB_YEAR:2012 AND OPEN_ACCESS:y AND "chi-square" AND "questionnaire"` | 12 | first 5 |
| 2 | 2026-11-25 | `(JOURNAL:"BMC Nursing") AND PUB_YEAR:2010 AND OPEN_ACCESS:y AND "chi-square"` | 6 | first 4 |
| 3 | 2026-11-25 | `(JOURNAL:"J Sports Sci Med") AND PUB_YEAR:2009 AND OPEN_ACCESS:y AND "chi-square"` | 0 | none |
| 3b | 2026-11-25 | `(ISSN:"1303-2968") AND PUB_YEAR:2009 AND "chi-square"` | 9 | first 4 listed (PMC3761530, PMC3737795, PMC3763279, PMC3761549); no full-text XML in Europe PMC or NCBI PMC (front matter only), not read |
| 4 | 2026-11-25 | `(JOURNAL:"J Appl Oral Sci") AND PUB_YEAR:2014 AND OPEN_ACCESS:y AND "chi-square"` | 11 | first 4 |
| 5 | 2026-11-25 | `(JOURNAL:"J Foot Ankle Res") AND PUB_YEAR:2011 AND OPEN_ACCESS:y AND "chi-square"` | 4 | all 4 (one conference abstract without full text) |
| 6 | 2026-11-25 | `(JOURNAL:"Braz Oral Res") AND PUB_YEAR:2016 AND OPEN_ACCESS:y AND "chi-square"` | 0 | none |
| 7 | 2026-11-25 | `(JOURNAL:"BMC Musculoskelet Disord") AND PUB_YEAR:2008 AND OPEN_ACCESS:y AND "chi-square" AND "questionnaire"` | 20 | first 4 |
| 8 | 2026-11-25 | `(JOURNAL:"Chiropr Man Therap") AND PUB_YEAR:2018 AND OPEN_ACCESS:y AND "chi-square"` | 7 | first 4 |
| 9 | 2026-11-25 | `(JOURNAL:"Nurs Open") AND PUB_YEAR:2019 AND OPEN_ACCESS:y AND "chi-square" AND "Fisher"` | 0 | none |
| 9b | 2026-11-25 | `(JOURNAL:"Nursing open") AND PUB_YEAR:2019 AND "chi-square"` | 27 | first 4 |
| 10 | 2026-11-25 | `(JOURNAL:"BMC Sports Sci Med Rehabil") AND PUB_YEAR:2021 AND "chi-square"` | 17 | first 4 |
| 11 | 2026-11-25 | `(JOURNAL:"Int J Environ Res Public Health") AND PUB_YEAR:2015 AND "chi-square" AND "dental"` | 7 | first 4 |
| 12 | 2026-11-25 | `(JOURNAL:"PeerJ") AND PUB_YEAR:2017 AND Likert AND "Mann-Whitney"` | 1 | 1 |

Europe PMC became unavailable (HTTP 503 and time-outs) after search 12. The next searches used NCBI PMC
E-utilities (`esearch` db=pmc, default order, then `esummary`), and full texts were downloaded with NCBI
`efetch` (db=pmc) for papers found from search 10 on.

| # | date | query (NCBI PMC) | hits | taken (in order) |
|---|------|------------------|------|------------------|
| 13 | 2026-11-25 | `"BMC Oral Health"[journal] AND 2016[pdat] AND "Mann-Whitney" AND Likert` | 1 | 1 |
| 14 | 2026-11-25 | `"Braz Oral Res"[journal] AND 2016[pdat] AND "chi-square"` | 0 | none |
| 15 | 2026-11-25 | `"Int J Environ Res Public Health"[journal] AND 2019[pdat] AND "Mann-Whitney" AND Likert AND dental` | 4 | all 4 |
| 16 | 2026-11-25 | `"J Sports Sci Med"[journal] AND 2016[pdat] AND "chi-square" AND questionnaire` | 0 | none |

Papers read: 43 DOIs, one of them a conference abstract without full text (search 3b papers not read: no full text). Papers with transcribed rows: 20. Papers with
size rows only: 5. Papers without a usable test: 18 (excluded.csv). Rows per paper are capped at 6 (first 6
in reading order); the notes say when a paper has more.
