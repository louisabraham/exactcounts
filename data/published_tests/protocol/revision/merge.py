"""Merge the parts of the revision of 2026-11 into the inputs of the dataset.

Each part folder (see BRIEF.md) can hold:
  new_rows.csv         new input rows (any audit; the column `audit` gives the input file)
  extra_k2_rows.csv    same, the 2-cell tests of the first field audits (kept: no cap on the tests)
  quotes.csv           method quotes (and corrections) for existing rows, by id
  papers.csv           new papers of the random sample, with a column `stratum`
  papers_uncapped.csv  old capped papers: doi, old_n_recorded, new_n_recorded

Writes inputs/<audit>.csv and protocol/random_pmc/papers.csv in place. Run it once, after all parts are
finished; it stops if an id is not unique.

usage: python3 merge.py part1 part2 ...   (folder names under protocol/revision/)
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, DATA)
from recompute import INPUT_COLS  # noqa: E402

PAPERS = os.path.join(DATA, "protocol", "random_pmc", "papers.csv")


def read(path):
    return list(csv.DictReader(open(path, newline=""))) if os.path.exists(path) else []


def main(parts):
    inputs = {}
    for f in sorted(os.listdir(os.path.join(DATA, "inputs"))):
        if f.endswith(".csv"):
            inputs[f[:-4]] = read(os.path.join(DATA, "inputs", f))
    by_id = {r["id"]: r for rows in inputs.values() for r in rows}
    papers = read(PAPERS)
    for p in papers:
        p.setdefault("stratum", "A")
        p["stratum"] = p.get("stratum") or "A"
    by_doi_rank = {p["doi"]: p for p in papers if p["doi"]}
    seen_pmcid = {p["pmcid"] for p in papers}
    n_new = n_quotes = n_corr = n_papers = 0
    for part in parts:
        d = os.path.join(HERE, part)
        for r in read(os.path.join(d, "new_rows.csv")) + read(os.path.join(d, "extra_k2_rows.csv")):
            if r["id"] in by_id:
                sys.exit(f"{part}: id {r['id']} exists already")
            row = {c: r.get(c, "") for c in INPUT_COLS}
            inputs.setdefault(row["audit"], []).append(row)
            by_id[row["id"]] = row
            n_new += 1
        for q in read(os.path.join(d, "quotes.csv")):
            row = by_id.get(q["id"])
            if row is None:
                sys.exit(f"{part}: quote for unknown id {q['id']}")
            row["method_quote"] = q.get("method_quote", "")
            row["method_quote_location"] = q.get("method_quote_location", "")
            n_quotes += 1
            for col in ("method_reported", "test_reported"):
                v = (q.get(col + "_new") or "").strip()
                if v and v != row[col]:
                    row["notes"] = (row["notes"] + "; " if row["notes"] else "") + \
                        f"{col} corrected 2026-11 from the quote (was: {row[col]})" + \
                        (f"; {q['note']}" if q.get("note") else "")
                    row[col] = v
                    n_corr += 1
        for p in read(os.path.join(d, "papers.csv")):
            if p["pmcid"] in seen_pmcid:
                sys.exit(f"{part}: paper {p['pmcid']} is already in papers.csv")
            seen_pmcid.add(p["pmcid"])
            papers.append(p)
            n_papers += 1
        for u in read(os.path.join(d, "papers_uncapped.csv")):
            p = by_doi_rank.get(u["doi"])
            if p is not None and u.get("new_n_recorded"):
                p["n_recorded"] = u["new_n_recorded"]
    drop = {"ecology_h-sz-carrion-rest"}  # covered by the count rows of the same paper (old_field_1)
    for audit in inputs:
        inputs[audit] = [r for r in inputs[audit] if r["id"] not in drop]
    pmcid_of = {}
    for f in ("sample.csv", "sample_b.csv"):
        for p in read(os.path.join(DATA, "protocol", "random_pmc", f)):
            pmcid_of[("b" if f == "sample_b.csv" else "") + p["rank"]] = p["pmcid"]
    for r in inputs.get("random_pmc", []):
        if not r["doi"]:
            rank = r["id"].split("-")[1]
            if rank in pmcid_of:
                r["doi"] = "pmcid:" + pmcid_of[rank].lower()
    for audit, rows in inputs.items():
        with open(os.path.join(DATA, "inputs", audit + ".csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, INPUT_COLS)
            w.writeheader()
            w.writerows(rows)
    cols = list(papers[0].keys())
    for c in ("stratum",):
        if c not in cols:
            cols.append(c)
    with open(PAPERS, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(papers)
    print(f"new rows {n_new}, quotes {n_quotes}, corrections {n_corr}, new papers {n_papers}")


if __name__ == "__main__":
    main(sys.argv[1:])
