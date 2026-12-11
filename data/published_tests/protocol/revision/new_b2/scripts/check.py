"""Token checks for new_rows.csv: counts, reported_p and method_quote against the full text.
Usage: python3 -I check.py <part folder>"""
import csv, json, re, sys, os, glob
from xml.etree import ElementTree as ET

part = sys.argv[1]
src = os.path.join(part, "src")
files = {}
for f in glob.glob(os.path.join(src, "*.xml")):
    rank = os.path.basename(f).split("_")[0]
    files.setdefault(rank, []).append(f)

cache = {}


def text(rank):
    if rank not in cache:
        s = ""
        q = ""
        for f in files.get(rank, []):
            try:
                root = ET.parse(f).getroot()
                s += " " + " ".join(" ".join(root.itertext()).split())
                q += " " + " ".join("".join(root.itertext()).split())
            except Exception:
                s += " " + " ".join(open(f, encoding="utf8", errors="ignore").read().split())
        for f in glob.glob(os.path.join(src, f"{rank}_*.txt")):
            s += " " + " ".join(open(f, encoding="utf8").read().split())
        q += " " + s
        toks = set(re.findall(r"\d+(?:\.\d+)?", s))
        toks |= set(re.findall(r"\d+(?:\.\d+)?", re.sub(r"(?<=\d),(?=\d{3})", "", s)))
        toks |= set(re.findall(r"\d+(?:\.\d+)?", s.replace("·", ".").replace(",", ".")))
        toks |= {"0" + t for t in re.findall(r"(?<![\d])\.\d+", s.replace("·", ".").replace(",", "."))}
        cache[rank] = (s, toks, q)
    return cache[rank]


def norm(q):
    q = " ".join(q.split())
    return q


fails = 0
with open(os.path.join(part, "new_rows.csv"), newline="") as fh:
    for r in csv.DictReader(fh):
        m = re.match(r"random_pmc-b(\d+)-\d+", r["id"])
        rank = m.group(1)
        s, toks, qtext = text(rank)
        problems = []
        if r["counts"]:
            c = json.loads(r["counts"])
            flat = []
            def walk(x):
                if isinstance(x, list):
                    for y in x:
                        walk(y)
                else:
                    flat.append(x)
            if "n minus yes" in r["data_source"]:
                c = c[0] if r["notes"].startswith("rows: yes / no") else [row[0] for row in c]
            walk(c)
            if not r["data_source"].startswith("rebuilt"):
                miss = sorted({str(v) for v in flat if str(v) not in toks})
                if miss:
                    problems.append("counts not found: " + ",".join(miss))
        p = r["reported_p"].strip()
        if p:
            nums = re.findall(r"\d*\.?\d+(?:[eE]-?\d+)?", p)
            for n in nums:
                if n not in toks and ("0" + n) not in toks and n not in s:
                    problems.append("p not found: " + n)
        q = r.get("method_quote", "")
        if q and q != "none":
            ns = norm(qtext)
            for piece in q.split("|"):
                for sub in piece.strip().split("..."):
                    sub = norm(sub).strip()
                    if len(sub) > 3 and sub not in ns:
                        problems.append("quote not found: " + sub[:80])
        if problems:
            fails += 1
            print(r["id"], r["data_source"], "; ".join(problems))
print("rows with problems:", fails)
