#!/usr/bin/env python3
"""Revision of 2026-12-17, step 3b: the second reading of the flagged rows that fail the automatic check
(recheck.csv). Six readers (Claude agents, one batch each, same instructions) read the full text of each paper and
proposed a verdict per row; this script records the final verdict after a check of every proposal by the
coordinator, and writes second_reading.csv (id, verdict, changes, evidence, note, decision).
readers/verdict_7.csv: the flagged rows that came back after the change to the duplicate rule (recheck_returned.csv;
1 of 9 fails), read by the coordinator with the same instructions.

Verdicts: confirmed (the row matches the paper; the flag stands), fix (an extraction error, corrected),
typo (a printed count disagrees with its own percentage and totals; as in the earlier rows 129-1, 294-5 and 317-1,
the count is rebuilt from the percentage and the row is marked counts_rebuilt), not_checkable (the paper shows that
its value comes from a test that the row does not model), variant (the printed value is a variant that the check
now accepts), parser (the check misread the printed value; recompute.py is corrected), unreadable (table image
not available).

usage: python3 build_second_reading.py VERDICT_CSV...   (the readers' files: readers/verdict_1.csv ... verdict_7.csv)
"""
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

TYPO = {"random_pmc-b6-22", "random_pmc-781-3", "random_pmc-678-10", "random_pmc-b131-22", "random_pmc-240-8",
        "random_pmc-294-32", "random_pmc-b164-25", "random_pmc-793-4", "random_pmc-738-2", "random_pmc-738-5",
        "random_pmc-814-7", "random_pmc-275-19", "random_pmc-491-7", "random_pmc-491-8", "random_pmc-497-15",
        "random_pmc-625-2", "random_pmc-b144-9", "random_pmc-b144-28", "random_pmc-b13-15", "random_pmc-b13-17"}
# proposals not applied: the corrected count does not give the printed value, or the evidence is the p-value only
# and the printed percentages fit the row as extracted
REJECT = {
    "random_pmc-b72-19": "the corrected count (274) does not give the printed p either, so the row keeps the printed counts",
    "random_pmc-b5-33": "the corrected count (8) does not give the printed p either, so the row keeps the printed counts",
    "random_pmc-686-14": "the printed percentages (54.0% vs 45.4%) fit the row as extracted (all patients); only the p-value fits the patients with chemotherapy",
    "random_pmc-649-1": "the printed percentages (18.5% vs 3.4%) fit the row as extracted (established vs mild); only the p-value fits established vs all others",
    "random_pmc-649-2": "the printed percentages (40.0% vs 17.2%) fit the row as extracted (established vs mild); only the p-value fits established vs all others",
    "random_pmc-649-4": "the printed percentages (18.0% vs 3.6%) fit the row as extracted (established vs mild); only the p-value fits established vs all others",
    "random_pmc-749-3": "the other missing-data rows of the table test missing yes/no; the 3 x 4 reading rests on the p-value only",
    "random_pmc-213-17": "the paper prints 0.60; the value is kept as printed",
}
VARIANT = {"random_pmc-802-15": "the printed p is the N - 1 chi-square (linear-by-linear) p, now an accepted variant"}
PARSER = {"random_pmc-b53-3": "the check read the thousands comma of '1,789.43' as a decimal comma; recompute.py now reads it"}


def main():
    rows = []
    for f in sys.argv[1:]:
        rows += list(csv.DictReader(open(f)))
    out = []
    for r in rows:
        v, ch, dec = r["verdict"], r["changes"], ""
        if r["id"] in TYPO:
            v = "typo"
        elif r["id"] in REJECT:
            v, ch, dec = "confirmed", "", "proposed fix not applied: " + REJECT[r["id"]]
        elif r["id"] in VARIANT:
            v, ch, dec = "variant", "", VARIANT[r["id"]]
        elif r["id"] in PARSER:
            v, ch, dec = "parser", "", PARSER[r["id"]]
        if ch:
            c = json.loads(ch)
            if "exact_stat_used" in c:
                c["exact_stat"] = c.pop("exact_stat_used")
            ch = json.dumps(c, ensure_ascii=False)
        out.append(dict(id=r["id"], verdict=v, changes=ch, evidence=r["evidence"], note=r["note"], decision=dec))
    out.sort(key=lambda r: r["id"])
    with open(os.path.join(HERE, "second_reading.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, ["id", "verdict", "changes", "evidence", "note", "decision"])
        w.writeheader()
        w.writerows(out)
    from collections import Counter
    print(len(out), Counter(r["verdict"] for r in out))


if __name__ == "__main__":
    main()
