"""Checks of the part new_a5_b1.
Usage: python3 -I check.py <part folder>
1. CSV files load; counts are valid JSON.
2. ids unique, not in inputs/*.csv.
3. token check: each count and reported_p of each counts_public=true row occurs in the full text.
4. each method_quote occurs verbatim in the full text (white space normalised)."""
import csv, glob, json, os, re, sys
from xml.etree import ElementTree as ET

part = sys.argv[1]
HERE = os.path.dirname(os.path.abspath(__file__))
root = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
src = os.path.join(HERE, "..", "src")


def load(name):
    p = os.path.join(part, name)
    return list(csv.DictReader(open(p, newline=""))) if os.path.exists(p) else []


rows = load("new_rows.csv")
papers = load("papers.csv")
hdr = next(csv.reader(open(os.path.join(root, "inputs", "random_pmc.csv"))))
got = next(csv.reader(open(os.path.join(part, "new_rows.csv"))))
if got != hdr + ["method_quote", "method_quote_location"]:
    print("HEADER MISMATCH", got)

old = set()
for f in glob.glob(os.path.join(root, "inputs", "*.csv")):
    for r in csv.DictReader(open(f, newline="")):
        old.add(r["id"])
ids = [r["id"] for r in rows]
dup = {i for i in ids if ids.count(i) > 1}
print("rows", len(rows), "unique ids", len(set(ids)), "duplicates", dup, "in inputs", set(ids) & old)

# map pmcid / rank -> xml file
files = {}
for f in glob.glob(os.path.join(src, "*.xml")):
    b = os.path.basename(f).split("_")[0]
    files[b] = f
texts = {}


def text(rank):
    if rank not in texts:
        t = ET.parse(files[rank]).getroot()
        a = " ".join("".join(t.itertext()).split())
        b = " ".join(" ".join(t.itertext()).split())
        texts[rank] = (a, b, set(re.findall(r"\d+(?:[.,]\d+)*", a + " " + b)))
    return texts[rank]


def norm(s):
    return " ".join(s.split())


fails_tok, fails_q = [], []
for r in rows:
    m = re.match(r"random_pmc-(b?\d+)-\d+$", r["id"])
    if not m:
        print("BAD ID", r["id"]); continue
    rank = m.group(1)
    a, b, nums = text(rank)
    if r["counts_public"] == "true":
        try:
            c = json.loads(r["counts"])
        except Exception as e:
            print("BAD JSON", r["id"], r["counts"])
            continue
        flat = []
        def walk(x):
            if isinstance(x, list):
                for y in x: walk(y)
            else:
                flat.append(x)
        walk(c)
        miss = [v for v in flat if str(v) not in nums and f"{v:,}" not in nums]
        p = r["reported_p"]
        pn = re.sub(r"^[^\d.]*", "", p).split(" ")[0].rstrip(".")
        pm = bool(pn) and re.search(r"\d", pn) and pn not in a and pn not in b
        if miss or pm:
            fails_tok.append((r["id"], miss, p if pm else "", r["data_source"]))
    q = r.get("method_quote", "")
    if q and q != "none":
        for part_q in q.split("|"):
            for piece in part_q.split("..."):
                piece = norm(piece)
                if len(piece) > 3 and piece not in a and piece not in b:
                    fails_q.append((r["id"], piece[:80]))
soft = [x for x in fails_tok if not x[2] and re.search(r"derived|rebuilt", x[3])]
hard = [x for x in fails_tok if x not in soft]
print("TOKEN FAILURES on derived/rebuilt rows (counts only, expected):", len(soft))
print("TOKEN FAILURES to read (exact rows, or reported_p):", len(hard))
for x in hard:
    print("  ", x)
print("QUOTE FAILURES", len(fails_q))
for x in fails_q:
    print("  ", x)
for name in ["papers.csv", "quotes.csv", "papers_uncapped.csv"]:
    print(name, len(load(name)))
ranks_rows = {}
for r in rows:
    k = re.match(r"random_pmc-(b?\d+)-", r["id"]).group(1)
    ranks_rows[k] = ranks_rows.get(k, 0) + 1
for p in papers:
    k = ("b" if p["stratum"] == "B" else "") + p["rank"]
    if str(ranks_rows.get(k, 0)) != p["n_recorded"]:
        print("n_recorded mismatch", k, p["n_recorded"], ranks_rows.get(k, 0))
