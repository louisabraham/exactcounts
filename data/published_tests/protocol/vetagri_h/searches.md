# Searches (audit vetagri_h)

All searches: Europe PMC REST `search` (resultType=lite, default relevance order), run on 2026-11-25.
Results were read in the order returned, from rank 1, skipping DOIs already in the dataset (existing_dois.txt; none
of the results read was in it). Full texts: JATS XML from PubMed Central (NCBI efetch, db=pmc), because the Europe
PMC fullTextXML endpoint timed out repeatedly; journal page for the Euphytica result (blocked). Files in `src/`.
Tools: `tools/epmc.py` (search, fetch, show), `tools/data.py` (records as transcribed), `tools/build.py` (writes the CSVs).

| # | query | hits | ranks read | result |
|---|-------|------|------------|--------|
| S0 | `(JOURNAL:"Euphytica" OR JOURNAL:"Crop Breeding and Applied Biotechnology" OR JOURNAL:"Genetics and Molecular Research" OR JOURNAL:"Frontiers in Plant Science" OR JOURNAL:"Plants (Basel)") AND "segregation ratio" AND "chi-square" AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2023]` | 176 | none | results almost all 2022-2023; replaced by S1 and S2 (split by years) |
| S1 | `"segregation" AND ("chi-square" OR "χ2") AND (JOURNAL:"Euphytica" OR JOURNAL:"Genetics and Molecular Research" OR JOURNAL:"Crop Breeding and Applied Biotechnology" OR JOURNAL:"Plant Methods" OR JOURNAL:"BMC Plant Biology" OR JOURNAL:"Theor Appl Genet") AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2013]` | 113 | 1-4 | rose12, sesame13 (sizes only), clover13, pine10 |
| S2 | `"segregation" AND "chi-square" AND (JOURNAL:"Front Plant Sci" OR JOURNAL:"Plants (Basel)" OR JOURNAL:"Agronomy" OR JOURNAL:"BMC Plant Biology") AND OPEN_ACCESS:y AND PUB_YEAR:[2014 TO 2019]` | 197 | none | not read (enough plant papers from S1, S6, S8) |
| S3 | `("breed" AND "prevalence") AND ("chi-square" OR "Fisher") AND (JOURNAL:"BMC Vet Res" OR JOURNAL:"Acta Vet Scand" OR JOURNAL:"Ir Vet J") AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2014]` | 67 | 1-5 | igedog14, pnst14 (sizes), btvdarf14, catar14, campy13 (sizes) |
| S3b | `("herd" OR "farm") AND ("chi-square" OR "Fisher exact") AND (JOURNAL:"Front Vet Sci" OR JOURNAL:"Vet Sci" OR JOURNAL:"Animals (Basel)") AND OPEN_ACCESS:y AND PUB_YEAR:[2015 TO 2020]` | 275 | 1-3 | covidpk20, amuph20, excluded (Wente 2020) |
| S4 | `("breed" OR "herd" OR "farm") AND ("chi-square" OR "Fisher") AND (JOURNAL:"BMC Vet Res" OR JOURNAL:"Acta Vet Scand" OR JOURNAL:"Ir Vet J") AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2010]` | 67 | 1-5 | johne09, silage07, excluded (Reksen 2010), excluded (Gormley 2009), organic10 |
| S5 | `("Likert" OR "ordinal") AND ("Mann-Whitney" OR "Wilcoxon") AND (owner OR farmer OR veterinarian) AND (JOURNAL:"BMC Vet Res" OR JOURNAL:"Front Vet Sci" OR JOURNAL:"Vet Sci" OR JOURNAL:"Ir Vet J" OR JOURNAL:"Acta Vet Scand") AND OPEN_ACCESS:y AND PUB_YEAR:[2008 TO 2021]` | 57 | 1-4 | excluded (Kleinsorgen 2021), dogbcs18, vhhm21, excluded (Buijs 2021) |
| S6 | `("inheritance" OR "segregation") AND ("chi-square" OR "χ2") AND (JOURNAL:"Euphytica" OR JOURNAL:"Genet Mol Res" OR JOURNAL:"Crop Breed Appl Biotechnol" OR JOURNAL:"Agronomy" OR JOURNAL:"Plants (Basel)") AND PUB_YEAR:[2006 TO 2018]` | 24 | 1-5 | ranks 1-3 not open (excluded), rye18, soyd13 |
| S6b | `("breed" OR "prevalence") AND ("chi-square" OR "Fisher") AND (JOURNAL:"Vet Sci" OR JOURNAL:"Animals (Basel)" OR JOURNAL:"Vet Med Sci" OR JOURNAL:"J Vet Sci" OR JOURNAL:"Vet Rec Open") AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2019]` | 289 | 1-3 | srlv19, mct19, brucoman18 |
| S7 | `("disease score" OR "severity score" OR "lameness score" OR "body condition score") AND ("Mann-Whitney" OR "Wilcoxon rank") AND (JOURNAL:"Acta Vet Scand" OR JOURNAL:"Ir Vet J" OR JOURNAL:"BMC Vet Res" OR JOURNAL:"Plant Methods" OR JOURNAL:"Front Plant Sci") AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2016]` | 32 | 1-3 | nasha16, excluded (abstract 2015), excluded (Meijer 2014) |
| S7b | `("Hardy-Weinberg") AND ("chi-square" OR "exact test") AND (cattle OR sheep OR goat OR dog OR horse OR pig) AND (JOURNAL:"BMC Vet Res" OR JOURNAL:"Acta Vet Scand" OR JOURNAL:"Ir Vet J" OR JOURNAL:"J Vet Sci" OR JOURNAL:"Vet Sci") AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2017]` | 10 | 1-4 | dogsnp15, barbari09, pigsa15, hanwoo12 (all sizes only: tables are images or counts not printed) |
| S8 | `("segregation ratio" OR "Mendelian") AND ("chi-square" OR "χ2") AND (JOURNAL:"Front Plant Sci" OR JOURNAL:"Agronomy") AND OPEN_ACCESS:y AND PUB_YEAR:[2012 TO 2016]` | 42 | 1-3 | riceblast15, peanut16 (sizes), excluded (Dai 2017) |
| S9 | `("chi-square" OR "Fisher") AND ("disease incidence" OR "infection rate" OR "germination") AND (JOURNAL:"Agronomy" OR JOURNAL:"Plant Methods" OR JOURNAL:"Plant Dis" OR JOURNAL:"Plants (Basel)") AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2022]` | 505 | none | not read (target number of papers reached) |

Note: the journal names "Agronomy", "Crop Breed Appl Biotechnol" and "Genet Mol Res" gave few or no open full
texts in PMC, so these journals are not in the audit.
