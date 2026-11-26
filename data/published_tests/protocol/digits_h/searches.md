# digits_h searches

All searches run on 2026-11-25 (21:32-22:15 CET). Europe PMC REST search (`resultType=core`), results taken in the order
returned. DOIs already in `published_tests.csv` (`existing_dois.txt`) and PLOS ONE / Science Progress / COVID-19 papers skipped.
Full texts in `src/` (`PMCxxxx.xml`, flattened text `PMCxxxx.xml.txt`).

| id | query | hits | results used |
| -- | ----- | ---- | ------------ |
| D0 | `(TITLE_ABS:"Benford") AND ("Kolmogorov" OR "Kuiper" OR "z-statistic" OR "z statistic" OR "chi-square") AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2026] NOT (TITLE_ABS:"COVID" OR ...)` | 9 | pilot; results covered by D1 |
| D1 | `(TITLE_ABS:"Benford" OR TITLE_ABS:"first digit" OR TITLE_ABS:"first-digit" OR TITLE_ABS:"leading digit") AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2026] NOT (COVID terms)` | 77 | Benford data papers read: #26, #54, #48, #56, #17, #52; #30 (PMC4979126) and #61 (PMC4707587) downloaded but not read (time limit); #46 PNAS and #52 MethodsX were read by econ_h (MethodsX recorded here in sizes.csv); PLOS ONE results skipped; anatomy hits ("first digit" = thumb) skipped |
| D2 | `(TITLE_ABS:"terminal digit" OR TITLE_ABS:"last digit" OR TITLE_ABS:"digit preference" OR TITLE_ABS:"final digit") AND ("chi-square" OR "chi-squared" OR "Kolmogorov") AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2026]` | 21 | #2, #3, #6, #11, #13, #17, #18, #19 read; #1 already in dataset; others not digit tests (title screen) |
| D2b | `TITLE:"Error in statistical tests of error in statistical tests"` (cited by D2 #18) | 1 | read (Jeng 2006) |
| D3 | `("Benford" OR "terminal digit" OR "last digit" OR "digit preference") AND ("chi-square" OR "chi-squared" OR "Kolmogorov") AND (JOURNAL:"R Soc Open Sci" OR JOURNAL:"Res Integr Peer Rev" OR JOURNAL:"BMJ Open" OR JOURNAL:"J Clin Epidemiol" OR JOURNAL:"Entropy (Basel)" OR JOURNAL:"Heliyon" OR JOURNAL:"Sci Rep" OR JOURNAL:"PeerJ" OR JOURNAL:"F1000Res") AND PUB_YEAR:[2006 TO 2026] NOT TITLE_ABS:"COVID"` | 27 | #2, #4, #7 read; others not digit studies (title/abstract screen) |
| D4 | `"Benford" AND ("Nigrini" OR "Kuiper" OR "Kolmogorov-Smirnov") AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2026] NOT (COVID terms OR JOURNAL:"PLoS One")` | 25 | #1, #4, #7, #18, #19 read; others methods/reviews or not digit tests |
| D5 | `("Benford" OR "last digit" OR "terminal digit") AND ("chi-square" OR "Kolmogorov") AND ("fabricat" OR "election" OR "earthquake" OR "streamflow" OR "audit" OR "financial statements") AND OPEN_ACCESS:y ... NOT (COVID OR PLoS One OR Sci Prog)` | 22 | no new digit papers except #3 (PMC13764382, downloaded, keyword screen found no chi-square) |
| D6 | `(TITLE_ABS:"end digit" OR TITLE_ABS:"end-digit" OR TITLE_ABS:"terminal digit" OR TITLE_ABS:"zero preference" OR TITLE_ABS:"digit preference") AND ("chi-square" OR "chi-squared" OR "χ2") AND OPEN_ACCESS:y AND PUB_YEAR:[2006 TO 2026]` | 20 | #3, #14 read; #5 (PMC12704563) downloaded, keyword screen found no chi-square; BMJ Open papers cited in #3 (Parker 2018, Greiver 2019) read |

Crossref (`prefix:10.3390`, query "Benford law ...") was tried for MDPI journals (JRFM, Economies, Mathematics); relevance was
poor and the API returned HTTP 429 on the third query. mdpi.com returned HTTP 403 to scripted requests, so no MDPI full text
was read. Accounting and auditing journals (JFAR, IJA, MAJ, JETA) are not in Europe PMC; not reached within the time limit.
