"""Append rows (from a JSON file: a list of dicts) to <workdir>/new_rows.csv, or papers to <workdir>/papers.csv.
Usage: python3 -I append.py rows <workdir> <file.json>
       python3 -I append.py papers <workdir> <file.json>
Rows: defaults audit=random_pmc, in_paper=true, counts_public=true, alternative=two-sided, alpha=0.05.
A row with the same id as an existing row replaces it (so a paper can be written again)."""
import csv, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
ROWH = next(csv.reader(open(os.path.join(ROOT, "inputs", "random_pmc.csv")))) + ["method_quote", "method_quote_location"]
PAPH = next(csv.reader(open(os.path.join(ROOT, "protocol", "random_pmc", "papers.csv")))) + ["stratum"]

kind, wd, jf = sys.argv[1:4]
os.makedirs(wd, exist_ok=True)
new = json.load(open(jf))
if kind == "rows":
    path, hdr, key = os.path.join(wd, "new_rows.csv"), ROWH, "id"
    for r in new:
        r.setdefault("audit", "random_pmc")
        r.setdefault("in_paper", "true")
        r.setdefault("counts_public", "true")
        if r["counts_public"] == "true":
            r.setdefault("alternative", "two-sided")
            r.setdefault("alpha", "0.05")
            if not isinstance(r["counts"], str):
                r["counts"] = json.dumps(r["counts"])
            json.loads(r["counts"])
        for k in ("doi",):
            r[k] = r[k].lower()
else:
    path, hdr, key = os.path.join(wd, "papers.csv"), PAPH, None
    samp = {}
    for st, fn in (("A", "sample.csv"), ("B", "sample_b.csv")):
        for s in csv.DictReader(open(os.path.join(ROOT, "protocol", "random_pmc", fn), newline="")):
            samp[(st, s["rank"])] = s
    for r in new:
        s = samp[(r["stratum"], str(r["rank"]))]
        for k in ("pmcid", "doi", "year", "journal"):
            if not r.get(k):
                r[k] = s[k]
        if r["pmcid"] != s["pmcid"]:
            sys.exit(f"pmcid mismatch for rank {r['rank']}")
for r in new:
    bad = set(r) - set(hdr)
    if bad:
        sys.exit(f"unknown columns {bad}")
old = list(csv.DictReader(open(path, newline=""))) if os.path.exists(path) else []
if kind == "rows":
    ids = {r["id"] for r in new}
    old = [r for r in old if r["id"] not in ids]
else:
    ks = {(r["rank"], r["stratum"]) for r in new}
    old = [r for r in old if (r["rank"], r["stratum"]) not in ks]
w = csv.DictWriter(open(path, "w", newline=""), fieldnames=hdr)
w.writeheader()
for r in old + new:
    w.writerow({k: r.get(k, "") for k in hdr})
print(kind, "now", len(old) + len(new), "in", path)
