# Revision of the dataset (2026-11-29): brief for the readers

Three changes to the dataset `data/published_tests`:

1. **No cap on the tests per paper.** The earlier audits kept "the first 6 tests per paper". From now on, every
   in-scope test with printed counts is kept. For a paper that was capped, add the tests after the sixth.
2. **The words of the paper for the method.** Every row (old and new) gets two new columns:
   - `method_quote`: the words of the paper, copied verbatim (no paraphrase, keep the original spelling), that say
     which test or method gave this p-value. Usually one sentence of the statistical-analysis section, a table
     footnote, or the words next to the result ("χ2 = 4.1, Fisher's exact test"). When two places apply (a general
     sentence and a footnote of the table), join them with `|`. At most about 400 characters; cut with `...`.
     When the paper does not name the method of this test anywhere: the value `none`.
   - `method_quote_location`: where the quote is: `methods`, `table footnote`, `table header`, `results text`,
     `figure legend`, `abstract`, `supplement`, joined with `|` when there are two.
     The quote must support the value of `method_reported` (asymptotic / exact / monte_carlo / unspecified). If the
     quote shows that `method_reported` or `test_reported` of an old row is wrong, correct it and say so in your
     report and in `notes` ("method corrected 2026-11 from the quote").
3. **A larger random sample.** Ranks 401 to 870 of `protocol/random_pmc/sample.csv` (stratum A, same draw as ranks
   1-400) and ranks 1 to 164 of `protocol/random_pmc/sample_b.csv` (stratum B: the papers of 2006-2026 with a PMCID
   above 12 600 000, mostly 2026). They are read with the same protocol as ranks 1-400, with no cap and with the
   quotes.

## Protocol (read these first)

- `data/published_tests/README.md`: the schema of the input columns (section "Schema", input columns), the test
  families, the meaning of every column.
- `data/published_tests/protocol/random_pmc/notes.md`: the rules that the four readers of ranks 1-400 used
  (what is in scope, derived and rebuilt counts, orientation of tables, unclear tests, paired data, survey
  weights, only asterisks, "chi-square or Fisher as appropriate", Hardy-Weinberg, sizes rows). Apply the same
  rules. The only rule that changes: **no cap of 6 tests per paper**.
- `data/published_tests/inputs/random_pmc.csv` and the other `inputs/*.csv`: examples of rows. Copy their style.
- `data/published_tests/search_tools/`: scripts to fetch and read JATS full texts (Europe PMC `fullTextXML`, NCBI
  efetch `db=pmc`). If Europe PMC is slow, use NCBI efetch. Be polite: at most a few requests per second, and
  send the header `User-Agent: research-client`.

## What each reader writes

Write ONLY in your own folder `data/published_tests/protocol/revision/<your part name>/`. Do not edit
`inputs/*.csv`, `papers.csv` or any other shared file: the coordinator merges the parts.

- `new_rows.csv`: new input rows, with exactly the header of `inputs/random_pmc.csv` plus the two columns
  `method_quote,method_quote_location` at the end. Ids:
  - new tests of an existing paper: the id of that paper's rows with the next free number (for example
    `random_pmc-1-7`, `random_pmc-1-8` after `random_pmc-1-6`; for other audits, look at the id pattern of the
    paper's rows and continue it).
  - new random ranks: `random_pmc-<rank>-<j>` for stratum A, `random_pmc-b<rank>-<j>` for stratum B; `audit` is
    `random_pmc` for both.
  - Sizes rows (tests whose counts are not printed, `counts_public = false`): as in ranks 1-400 (see
    README and notes), in `new_rows.csv` too, with `counts_public=false` and `k_paper,r_paper,n_paper`.
- `quotes.csv` (old rows only): `id,method_quote,method_quote_location,method_reported_new,test_reported_new,note`.
  `method_reported_new` and `test_reported_new` are empty unless you correct the old value.
- `papers.csv` (new random ranks only): the header of `protocol/random_pmc/papers.csv`, plus a column `stratum`
  (`A` or `B`); one row per paper read, with its status (`counts`, `no_counts`, `not_counts`, `not_research`,
  `counts_no_result`, `no_full_text`) and `n_recorded` = the number of rows that you wrote (no cap now).
- `papers_uncapped.csv` (old capped papers): `doi,old_n_recorded,new_n_recorded,note`.
- `notes.md`: the method, and every unclear case per paper, in the style of `protocol/random_pmc/notes.md`.

## Quality checks before you finish

1. Every count of every new row and every `reported_p` must occur in the full text (an automatic token check,
   as in the earlier parts). List the rows that fail and why (derived, rebuilt, image).
2. Every `method_quote` must occur verbatim in the full text (normalise white space only). List failures.
3. Your CSV files must load with Python's `csv.DictReader`, and every `counts` cell must be valid JSON.
4. Run `python3 -c` checks that every new id is unique and does not exist in `inputs/*.csv`.

## Writing style

Simplified Technical English (ASD-STE100): short sentences, one idea per sentence, no jargon.
