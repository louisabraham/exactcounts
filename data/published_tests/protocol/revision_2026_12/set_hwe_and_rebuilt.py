#!/usr/bin/env python3
"""Revision of 2026-12-17, step 1: two changes to inputs/*.csv.

1. Hardy-Weinberg tests: the rows of test_family gof_multinomial whose test_reported names Hardy-Weinberg
   equilibrium (HWE) become test_family hwe, with an empty null_probs. Their null probabilities were the HWE
   proportions of the allele frequency of the same counts (an estimated parameter), so the multinomial test with
   known probabilities (chi-square on 2 df) was the wrong model. recompute.py now uses chi-square on 1 df and the
   exact test conditional on the allele counts (tools/hwe.py).
2. counts_rebuilt: a new boolean column. true when at least one count or denominator of the row is not printed
   as a count in the paper: rebuilt from percentages, rates or a statistic, or placed by inference (data_source
   starts with "rebuilt", or data_source or reconstruction_note says that a value comes from a percentage).
   Rows without public counts: empty. The rule below was read row by row for every row that it marks and that
   does not start with "rebuilt" (protocol/revision_2026_12/notes.md).

Run once from data/published_tests: python3 protocol/revision_2026_12/set_hwe_and_rebuilt.py
"""
import csv
import glob
import os
import re

HERE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
HWE = re.compile(r"hardy|hwe|h-w |weinberg", re.I)
PAT = [re.compile(p, re.I) for p in (
    r"rebuil",
    r"from (the )?(printed |one-decimal |two-decimal |column |row |text |rounded )?(%|percent)",
    r"split by the printed percentages",
    r"(denominators?|group sizes?)[^;|]{0,80}(from|fit|give)[^;|]{0,40}(%|percent)",
    r"the only integers? that gives?",
    r"unless the percentage gives",
    r"\d+(\.\d+)?% of \d+",
)]


def is_rebuilt(r):
    ds, rn = r.get("data_source") or "", r.get("reconstruction_note") or ""
    if ds.strip().lower().startswith("rebuilt"):
        return True
    return any(p.search(ds + " | " + rn) for p in PAT)


def main():
    n_hwe = n_reb = 0
    for f in sorted(glob.glob(os.path.join(HERE, "inputs", "*.csv"))):
        rows = list(csv.DictReader(open(f, newline="")))
        cols = list(rows[0].keys())
        if "counts_rebuilt" not in cols:
            cols.append("counts_rebuilt")
        for r in rows:
            if r["test_family"] == "gof_multinomial" and HWE.search(r.get("test_reported") or ""):
                r["test_family"] = "hwe"
                r["null_probs"] = ""
                n_hwe += 1
            if str(r.get("counts_public", "")).strip().lower() == "false":
                r["counts_rebuilt"] = ""
            else:
                r["counts_rebuilt"] = "true" if is_rebuilt(r) else "false"
                n_reb += r["counts_rebuilt"] == "true"
        with open(f, "w", newline="") as fh:
            w = csv.DictWriter(fh, cols)
            w.writeheader()
            w.writerows(rows)
    print(f"{n_hwe} rows set to test_family hwe; {n_reb} rows with counts_rebuilt = true")


if __name__ == "__main__":
    main()
