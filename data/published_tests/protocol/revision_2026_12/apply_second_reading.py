#!/usr/bin/env python3
"""Revision of 2026-12-17, step 3c: apply second_reading.csv to inputs/random_pmc.csv.

fix: the fields of `changes`; typo: the counts of `changes`, counts_rebuilt = true and a data_source that starts
with "rebuilt: a printed cell is a typo"; not_checkable: reporting_error_manual = not_checkable. Every changed row
gets "second check 2026-12-17: ..." in notes. The flagged rows of paper random_pmc-343 that passed the automatic
check, and all the rows of paper random_pmc-197, get the same not_checkable mark as rows 343-13 and 343-21
(survey-weighted, rounded counts). Run once, on the inputs before the second reading.

usage: python3 apply_second_reading.py
       python3 apply_second_reading.py --only readers/verdict_7.csv
With --only, the script applies only the rows of second_reading.csv whose id is in the given verdict files, and
skips the steps for other rows (rows 491-7 and 491-8, EXTRA, papers 197 and 343). This is for a later batch, such as
the flagged rows that came back after the change to the duplicate rule.
"""
import argparse
import csv
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.dirname(os.path.dirname(HERE))
TAG = "second check 2026-12-17: "
OWN_NOTES = {  # notes for the rows whose proposed fix was not applied (the readers' notes describe the fix)
    "random_pmc-b72-19": "Table 2 prints '74 (80.6)'; 80.6% of 340 and the Table 1 total give 274, but 274 does not give the printed p (.179) either, so the counts stay as printed.",
    "random_pmc-b5-33": "the printed '6 (33)' is probably 8 (8 of 24 is 33%), but 8 does not give the printed p (.001) either, so the counts stay as printed.",
    "random_pmc-686-14": "the text prints 54.0% vs 45.4%, which fit the counts of all patients (188/348, 109/240); the printed P = 0.031 fits only the patients with chemotherapy (Fisher 0.031), so the paper is not consistent.",
    "random_pmc-649-1": "the text prints 18.5% vs 3.4% (12/65 vs 1/29, established vs mild), as in the row; the printed p = 0.006 fits established vs mild + very early (Fisher 0.0058), so the paper is not consistent.",
    "random_pmc-649-2": "the text prints 40.0% vs 17.2% (26/65 vs 5/29, established vs mild), as in the row; the printed p < 0.001 fits established vs mild + very early, so the paper is not consistent.",
    "random_pmc-649-4": "the text prints 18.0% vs 3.6% (9/50 vs 1/28, established vs mild), as in the row; the printed p = 0.008 fits established vs mild + very early (Fisher 0.0079), so the paper is not consistent.",
    "random_pmc-749-3": "the printed 0.49 does not fit missing yes/no (0.72); it fits child race with the missing level (3 x 4, 0.494), but the other missing-data rows of the table test missing yes/no, so the row stays.",
    "random_pmc-213-17": "the table prints 0.60; it seems to round p-values above 0.2 to one decimal (0.852 printed 0.90), so 0.60 can mean 0.6 (counts give 0.555). Kept as printed.",
}
EXTRA = {  # rows outside the reading set, found by the readers
    "random_pmc-859-15": ({"reported_statistic": "χ2=17.079"}, "the paper prints '17..079' (double dot); read as 17.079."),
    "random_pmc-585-43": ({}, "the same test as random_pmc-585-40 (Table 4); the text repeats it."),
}


def add_note(r, text):
    n = (r.get("notes") or "").strip()
    if TAG + text in n:
        return
    r["notes"] = (n + "; " if n else "") + TAG + text


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="+", metavar="VERDICT_CSV", help="apply only the rows of these verdict files")
    args = ap.parse_args()
    only = {r["id"] for v in args.only for r in csv.DictReader(open(v))} if args.only else None
    f = os.path.join(DATA, "inputs", "random_pmc.csv")
    rows = list(csv.DictReader(open(f, newline="")))
    cols = list(rows[0].keys())
    by = {r["id"]: r for r in rows}
    sr = list(csv.DictReader(open(os.path.join(HERE, "second_reading.csv"))))
    if only is not None:
        missing = only - {s["id"] for s in sr}
        if missing:
            raise SystemExit(f"not in second_reading.csv: {sorted(missing)}")
        sr = [s for s in sr if s["id"] in only]
    done = 0
    for s in sr:
        r = by[s["id"]]
        ch = json.loads(s["changes"]) if s["changes"] else {}
        v = s["verdict"]
        if v == "fix":
            for k, val in ch.items():
                r[k] = json.dumps(val) if k == "counts" else ("true" if val is True else "false" if val is False else str(val))
            add_note(r, s["note"])
        elif v == "typo":
            r["counts"] = json.dumps(ch["counts"])
            r["counts_rebuilt"] = "true"
            old = ch.get("data_source") or r["data_source"]
            r["data_source"] = old if old.startswith("rebuilt") else (
                "rebuilt: a printed cell is a typo (it disagrees with its percentage or its totals); counts from the paper's own numbers (" + old + ")")
            if ch.get("reconstruction_note"):
                r["reconstruction_note"] = ch["reconstruction_note"]
            for k in ("method_reported", "exact_stat", "test_reported"):
                if k in ch:
                    r[k] = ch[k]
            add_note(r, s["note"])
        elif v == "not_checkable":
            r["reporting_error_manual"] = "not_checkable"
            add_note(r, s["note"])
        elif s["id"] in OWN_NOTES:
            add_note(r, OWN_NOTES[s["id"]])
        else:
            continue
        done += 1
    if only is not None:
        rows_out(f, cols, rows, done)
        return
    # two rows that an earlier reader flagged by hand as a typo of a printed count; they now follow the rule of the
    # other typos (rebuilt from the percentage, not checked)
    for i in ("random_pmc-491-7", "random_pmc-491-8"):
        if by[i]["reporting_error_manual"] == "true":
            by[i]["reporting_error_manual"] = ""
            add_note(by[i], "the manual flag of the typo is removed: the count is rebuilt from its percentage, as for the other typos.")
    for i, (ch, note) in EXTRA.items():
        for k, val in ch.items():
            by[i][k] = val
        add_note(by[i], note)
        done += 1
    # the two papers of the random sample that print survey-weighted, rounded counts and weight all their results
    # (ranks 197 and 343; notes.md): their tests can differ from a chi-square test on the printed counts, so none of
    # their rows is checked (the second reading found this for rows 343-13 and 343-21)
    for i, r in by.items():
        if i.startswith(("random_pmc-197-", "random_pmc-343-")) and r.get("counts_public", "") != "false" \
                and r["reporting_error_manual"] != "not_checkable":
            r["reporting_error_manual"] = "not_checkable"
            add_note(r, "survey-weighted, rounded counts; the paper weights all its results, so its test can differ from a "
                        "chi-square test on these counts; not checked.")
            done += 1
    rows_out(f, cols, rows, done)


def rows_out(f, cols, rows, done):
    with open(f, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols)
        w.writeheader()
        w.writerows(rows)
    print(f"{done} rows changed in {f}")


if __name__ == "__main__":
    main()
