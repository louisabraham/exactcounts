"""Merge work/w*/ into the part files new_rows.csv, papers.csv (sorted: stratum A then B, by rank)."""
import csv, glob, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
PART = os.path.abspath(os.path.join(HERE, ".."))
rows, papers = [], []
for w in sorted(glob.glob(os.path.join(PART, "work", "w*"))):
    for name, acc in (("new_rows.csv", rows), ("papers.csv", papers)):
        p = os.path.join(w, name)
        if os.path.exists(p):
            acc.extend(csv.DictReader(open(p, newline="")))


def rkey(i):
    m = re.match(r"random_pmc-(b?)(\d+)-(\d+)$", i)
    return (m.group(1) == "b", int(m.group(2)), int(m.group(3)))


rows.sort(key=lambda r: rkey(r["id"]))
papers.sort(key=lambda r: (r["stratum"], int(r["rank"])))
for name, data in (("new_rows.csv", rows), ("papers.csv", papers)):
    src = sorted(glob.glob(os.path.join(PART, "work", "w*", name)))[0]
    hdr = next(csv.reader(open(src)))
    w = csv.DictWriter(open(os.path.join(PART, name), "w", newline=""), fieldnames=hdr)
    w.writeheader()
    w.writerows(data)
    print(name, len(data))
