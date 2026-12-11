# Worker w3 (ranks 230-234)

## Method

- Full texts: `src/230_*.xml` to `src/234_*.xml`. Rank 233 is `not_counts`; it has no old rows and was not read.
- Tables were printed with `scripts/tab.py`. Counts were typed into `work/w3/make_w3.py`, which writes the rows.
  The script checks that derived rows add up to the group sizes.
- No cap: every in-scope test after the old 6 rows was added, in table order.

## Unclear cases

- 230 (PMC10243793): Table 1 rows diabetes, dyslipidemia, CKD and hypertension added (no = subtype N minus yes).
  Table 2 compares "one or more medication" (n = 245) with "none" (n = 264). The "one or more" column is not
  printed. It is the Total column minus the None column (the 4 drug columns overlap). All sums fit 245 and 264.
  The 'Resected' row is not recorded: the None column prints 199 yes / 65 no, but the Total column prints
  115 / 394. The two values look swapped. So 26 of 27 tests are recorded.
  The paper names SAS 9.4. The old rows say "not stated"; the new rows say "SAS 9.4".
- 231 (PMC10712394): Table 4 experience rows give 16 / 2 physicians (<=15 / >15 years), but Table 1 gives 9 / 9.
  Recorded as printed in Table 4.
- 232 (PMC9748483): Table 1, history of adverse pregnancy outcomes, overweight 'no' cell is printed 364 (12.6%).
  4,334 - 710 = 3,624 fits 12.6%. Recorded as printed (364); note in the row.
  Table 2, paternal alcohol, overweight 'no' cell is printed "7,08 (30.2)". Recorded as 7,708 = 10,592 - 2,884
  (data_source "derived (one cell)").
- 234 (PMC4614186): AFP row uses 175 patients (partial data). The late recurrence row uses only the 74 patients
  without early recurrence.

## Quotes and corrections

- Quotes: one per old row (24). No correction of `method_reported` or `test_reported` of old rows.
