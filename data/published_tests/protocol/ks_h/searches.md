# ks_h searches

All searches were run on 2026-11-25 with the Europe PMC REST search service (default order, results taken in
the order returned; papers whose DOI is already in published_tests.csv were dropped before reading). Full texts
(JATS XML) are in `src/` (Europe PMC fullTextXML, NCBI efetch as fallback). The PMC ids of each search are in
`search_ids/ids_<tag>.txt`.

Screening method: for every downloaded paper, the sentences around each "Kolmogorov"/"K-S" mention and every
table that mentions KS were printed (`tools/snip.py`, `tools/tsnip.py`, `tools/cand.py`). Papers where KS was only
a normality test, or was applied to continuous measurements, were dropped at this step (most hits). Papers with a
possible KS test on discrete or ordinal data were read (Methods, Results, tables) and put in `ks_h.csv`,
`sizes.csv` or `excluded.csv`. Only papers read past the snippet step are listed in `excluded.csv`.

| tag | query | results fetched |
| --- | ----- | --------------- |
| S0a | `"Kolmogorov-Smirnov" AND "Likert" AND (OPEN_ACCESS:y) AND (PUB_YEAR:[2006 TO 2019]) AND "two-sample"` (85 hits) | first 20 |
| S0b | `"two-sample Kolmogorov-Smirnov" AND "Likert" AND (OPEN_ACCESS:y) AND (PUB_YEAR:[2006 TO 2026])` (61 hits) | first 15 |
| S0c | `"Kolmogorov-Smirnov" AND "size classes" AND "frequency distribution" AND (OPEN_ACCESS:y) AND (PUB_YEAR:[2006 TO 2026])` (54 hits) | first 15 |
| A | `"Kolmogorov-Smirnov" AND "uniform distribution" AND (month OR months) AND (nests OR births OR captures OR strandings) AND (OPEN_ACCESS:y) AND (PUB_YEAR:[2006 TO 2026])` | 12 (new, not in dataset) |
| C | `"Kolmogorov-Smirnov" AND ("age classes" OR "size classes") AND "one-sample" AND (OPEN_ACCESS:y) AND (PUB_YEAR:[2006 TO 2019])` | 12 (new, not in dataset) |
| B | `"Kolmogorov-Smirnov" AND "strongly agree" AND ("distribution of responses" OR "response distribution") AND (OPEN_ACCESS:y) AND (PUB_YEAR:[2006 TO 2019])` | 12 (new, not in dataset) |
| D | `"Kolmogorov-Smirnov" AND ("ordinal data" OR "ordinal scale") AND ("distribution of scores" OR "score distribution") AND (OPEN_ACCESS:y) AND (PUB_YEAR:[2006 TO 2019])` | 8 (new, not in dataset) |
| E | `"Kolmogorov-Smirnov" AND "Poisson" AND "observed frequencies" AND "expected frequencies" AND (OPEN_ACCESS:y) AND (PUB_YEAR:[2006 TO 2026])` | 10 (new, not in dataset) |
| F | `"Kolmogorov-Smirnov" AND ("clutch size" OR "litter size" OR "brood size") AND "frequency distribution" AND (OPEN_ACCESS:y) AND (PUB_YEAR:[2006 TO 2026])` | 12 (new, not in dataset) |
| G | `"Kolmogorov-Smirnov" AND "Likert" AND "distributions of" AND "two groups" AND (OPEN_ACCESS:y) AND (PUB_YEAR:[2006 TO 2015])` | 12 (new, not in dataset) |
| I | `"Kolmogorov-Smirnov Z" AND ("Likert" OR "ordinal") AND (OPEN_ACCESS:y) AND (PUB_YEAR:[2006 TO 2019])` | 12 (new, not in dataset) |
| H | `"Kolmogorov-Smirnov" AND "image quality" AND ("5-point scale" OR "five-point scale" OR "4-point scale") AND (OPEN_ACCESS:y) AND (PUB_YEAR:[2006 TO 2026])` | 11 (new, not in dataset) |
| J | `"Kolmogorov-Smirnov" AND "Siegel" AND ("ordinal" OR "ranked") AND ("one-sample" OR "goodness of fit") AND (OPEN_ACCESS:y) AND (PUB_YEAR:[2006 TO 2019])` | 12 (new, not in dataset) |
| K | `"Kolmogorov-Smirnov" AND ("choices" OR "preference") AND "uniform" AND ("ranked" OR "rank order") AND (OPEN_ACCESS:y) AND (PUB_YEAR:[2006 TO 2019])` | 12 (new, not in dataset) |
| L | `(TABLE:"Kolmogorov-Smirnov") AND (TABLE:"strongly agree") AND (PUB_YEAR:[2006 TO 2026]) AND (OPEN_ACCESS:y)` | 36 (new, not in dataset) |
| M | `(TABLE:"Kolmogorov-Smirnov test") AND (TABLE:"n (%)") AND (PUB_YEAR:[2006 TO 2019]) AND (OPEN_ACCESS:y)` | 40 (new, not in dataset) |
| N | `(TABLE:"Kolmogorov-Smirnov") AND (TABLE:"Likert") AND (PUB_YEAR:[2006 TO 2019]) AND (OPEN_ACCESS:y)` | 4 (new, not in dataset) |
| O | `(TABLE:"Kolmogorov") AND (TABLE:"strongly disagree") AND (PUB_YEAR:[2006 TO 2019]) AND (OPEN_ACCESS:y)` | 2 (new, not in dataset) |
| M2 | `(TABLE:"Kolmogorov-Smirnov test") AND (TABLE:"n (%)") AND (PUB_YEAR:[2006 TO 2016]) AND (OPEN_ACCESS:y)` | 50 (new, not in dataset) |
| M3 | `(TABLE:"Kolmogorov-Smirnov") AND (TABLE:"n (%)") AND (PUB_YEAR:[2020 TO 2026]) AND (OPEN_ACCESS:y)` | 50 (new, not in dataset) |
| P | `"Kolmogorov-Smirnov" AND "chi-square" AND "alternative" AND (Indonesia OR Indonesian) AND (OPEN_ACCESS:y) AND (PUB_YEAR:[2006 TO 2026])` | 50 (new, not in dataset) |
| Q | `("alternative Kolmogorov-Smirnov" OR "alternative Kolmogorov Smirnov" OR "Kolmogorov-Smirnov test as an alternative" OR "Kolmogorov-Smirnov test for tables") AND (OPEN_ACCESS:y)` | 31 (new, not in dataset) |
| R | `("Kolmogorov-Smirnov" OR "Kolmogorov Smirnov") AND ("2 x K" OR "2xK" OR "2 × K" OR "2 x k table" OR "2xk table") AND (OPEN_ACCESS:y)` | 49 (new, not in dataset) |
| S | `"Kolmogorov" AND "chi-square" AND ("not met" OR "not fulfilled" OR "requirements" OR "do not meet" OR "does not meet") AND (Indonesia) AND (PUB_YEAR:[2006 TO 2021]) AND (OPEN_ACCESS:y)` | 49 (new, not in dataset) |
| T | `("Kolmogorov-Smirnov" OR "Kolmogorov Smirnov") AND ("as an alternative" OR "alternative test" OR "alternatively") AND ("chi-square" OR "chi square") AND ("expected" OR "requirement") AND (PUB_YEAR:[2006 TO 2019]) AND (OPEN_ACCESS:y)` | 50 (new, not in dataset) |
| U | `("Kolmogorov-Smirnov test for categorical" OR "Kolmogorov-Smirnov for categorical" OR "Kolmogorov-Smirnov test for ordinal" OR "Kolmogorov-Smirnov for ordinal" OR "ordinal variables were compared using the Kolmogorov" OR "Kolmogorov-Smirnov test for ordinal variables") AND (OPEN_ACCESS:y)` | 50 (new, not in dataset) |
| V | `(JOURNAL:"Asian Pac J Cancer Prev" OR JOURNAL:"Open Access Maced J Med Sci" OR JOURNAL:"Med J Indones" OR JOURNAL:"Acta Med Indones") AND "Kolmogorov" AND "alternative" AND ("chi-square" OR "chi square") AND (OPEN_ACCESS:y)` | 14 (new, not in dataset) |
| W | `(TABLE:"Kolmogorov-Smirnov Z") AND (PUB_YEAR:[2006 TO 2019]) AND (OPEN_ACCESS:y)` | 60 (new, not in dataset) |
| X | `(TABLE:"Kolmogorov-Smirnov test") AND (TABLE:"n (%)") AND (PUB_YEAR:[2017 TO 2021]) AND (OPEN_ACCESS:y)` | 75 (new, not in dataset) |
| Y | `"Kolmogorov" AND "alternative" AND ("chi-square" OR "chi square") AND "Fisher" AND (Indonesia) AND (PUB_YEAR:[2019 TO 2026]) AND (OPEN_ACCESS:y)` | 55 (new, not in dataset) |
| Z | `("Kolmogorov Smirnov" OR "Kolmogorov-Smirnov") AND ("Exact Fisher" OR "Fisher Exact") AND ("Chi-Square requirements" OR "requirements of the Chi-Square" OR "Chi-square requirements" OR "chi-square assumptions") AND (OPEN_ACCESS:y)` | 15 (new, not in dataset) |
| AA | `("Kolmogorov Smirnov" OR "Kolmogorov-Smirnov") AND ("Exact Fisher" OR "Fisher Exact") AND ("chi-square" OR "chi square") AND (Indonesia OR Indonesian OR Jakarta OR Surabaya OR Medan OR Bandung) AND (PUB_YEAR:[2006 TO 2019]) AND (OPEN_ACCESS:y)` | 32 (new, not in dataset) |
| BB | `(TABLE:"Kolmogorov") AND (TABLE:"grade" OR TABLE:"stage" OR TABLE:"class") AND (TABLE:"n (%)") AND (OPEN_ACCESS:y)` | 80 (new, not in dataset) |
| CC | `("Kolmogorov-Smirnov" OR "Kolmogorov Smirnov") AND "alternative" AND ("chi-square" OR "chi square") AND ("2 x 2" OR "2x2" OR "2 × 2") AND "Fisher" AND (OPEN_ACCESS:y)` | 80 (new, not in dataset) |
| DD | `(TABLE:"Kolmogorov") AND (TABLE:"size class" OR TABLE:"age class" OR TABLE:"observed frequency" OR TABLE:"expected frequency") AND (OPEN_ACCESS:y)` | 16 (new, not in dataset) |
| EE | `"Kolmogorov" AND ("Exact Fisher" OR "Fisher Exact") AND ("Chi-Square" OR "chi square") AND "alternative" AND (PUB_YEAR:[2019 TO 2026]) AND (OPEN_ACCESS:y)` | 80 (new, not in dataset) |
| FF | `(TABLE:"Kolmogorov") AND (TABLE:"Likert" OR TABLE:"agree" OR TABLE:"satisfied") AND (PUB_YEAR:[2020 TO 2026]) AND (OPEN_ACCESS:y)` | 79 (new, not in dataset) |
| GG | `(TABLE:"Kolmogorov Smirnov" OR TABLE:"Kolmogorov-Smirnov" OR TABLE:"Kolmogorov–Smirnov") AND (TABLE:"Fisher") AND (TABLE:"Chi") AND (OPEN_ACCESS:y)` | 84 (new, not in dataset) |

Most productive searches: M/M2/M3/X/GG (KS named in a table footnote of a table with n (%) cells) and P/Q/S/Y/Z
(papers that state "chi-square, with Kolmogorov-Smirnov as the alternative when chi-square conditions are not met";
this rule is common in Indonesian clinical papers and applies KS to 2 x k tables of nominal or ordinal categories).
Free-text searches A-K (ecology, Likert, rankings) gave almost only normality tests or KS on continuous data.
