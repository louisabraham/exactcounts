"""Checks of the part files.
Usage: python3 -I check.py <folder with new_rows.csv and/or quotes.csv> [more folders]
1. every count of every new row (counts_public != false) and every reported_p occurs as a token in the full text;
2. every method_quote (pieces split on '|' and '...') occurs verbatim in the full text (white space normalised);
3. CSV loads, counts cells are JSON, ids unique and not in inputs/*.csv.
The full text of a DOI: src/<audit>/<safe doi>.xml or .txt or .html (first that exists)."""
import csv, glob, json, os, re, sys
from xml.etree import ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
PART = os.path.join(HERE, "..")
ROOT = os.path.join(PART, "..", "..", "..")  # data/published_tests
SRC = os.path.join(PART, "src")

old = {}
for f in glob.glob(os.path.join(ROOT, "inputs", "*.csv")):
    for r in csv.DictReader(open(f, encoding="utf-8")):
        old[r["id"]] = r


def safe(doi):
    return doi.replace("/", "_").replace(":", "_")


_cache = {}


def norm(s):
    s = s.replace(" ", " ").replace(" ", " ").replace(" ", " ").replace(" ", " ")
    s = s.replace("−", "-").replace("–", "-")
    return " ".join(s.split())


def fulltext(doi, audit):
    if doi in _cache:
        return _cache[doi]
    s = None
    cands = [c for c in glob.glob(os.path.join(SRC, "*", safe(doi) + ".*")) if c.endswith((".xml", ".txt", ".html"))]
    for c in sorted(cands, key=lambda c: (not c.endswith(".xml"), c)):
        try:
            if c.endswith(".xml"):
                t = ET.parse(c).getroot()
                # join text nodes with no separator and with a space, keep both
                s = " ".join(t.itertext())
                s2 = "".join(t.itertext())
                s = s + "\n" + s2
            else:
                s = open(c, encoding="utf-8", errors="replace").read()
            break
        except Exception:
            continue
    _cache[doi] = norm(s) if s else None
    return _cache[doi]


def tokens(s):
    toks = set(re.findall(r"\d+(?:[.,]\d+)*", s))
    more = set()
    for t in toks:
        more.add(t.replace(",", ""))
        more.add(t.replace(",", "."))
        if t.startswith("0."):
            more.add(t[1:])
    return toks | more


def count_ints(c):
    out = []
    def walk(x):
        if isinstance(x, list):
            for y in x:
                walk(y)
        else:
            out.append(x)
    walk(c)
    return out


def pnum(p):
    return re.findall(r"\d*\.?\d+(?:[eE][-−]?\d+)?", p.replace("·", "."))


def qcheck(q, text):
    bad = []
    if q in ("", "none"):
        return bad
    nt = norm(text)
    nt2 = nt.replace(" ", "")
    for piece in q.split("|"):
        for sub in piece.split("..."):
            sub = norm(sub).strip(" .;,")
            if len(sub) < 4:
                continue
            if sub not in nt and sub.replace(" ", "") not in nt2:
                bad.append(sub[:80])
    return bad


ok = True
allids = set()
for folder in sys.argv[1:]:
    nr = os.path.join(folder, "new_rows.csv")
    if os.path.exists(nr):
        rows = list(csv.DictReader(open(nr, encoding="utf-8")))
        for r in rows:
            i = r["id"]
            if i in allids or i in old:
                print("DUPLICATE ID", i); ok = False
            allids.add(i)
            text = fulltext(r["doi"], r["audit"])
            if text is None:
                print("NO TEXT", i, r["doi"]); continue
            tk = tokens(text)
            if r["counts"]:
                try:
                    c = json.loads(r["counts"])
                except Exception as e:
                    print("BAD JSON", i, e); ok = False; continue
                if r.get("counts_public") != "false":
                    miss = [str(x) for x in count_ints(c) if str(x) not in tk]
                    if miss:
                        print("COUNT NOT IN TEXT", i, "missing", miss[:8], "| data_source:", r["data_source"][:40])
            if r["reported_p"]:
                miss = [x for x in pnum(r["reported_p"]) if x not in tk and x.lstrip("0") not in tk and x.lstrip("0").lstrip(".") not in tk]
                if miss:
                    print("P NOT IN TEXT", i, r["reported_p"])
            b = qcheck(r.get("method_quote", ""), text)
            if b:
                print("QUOTE NOT IN TEXT", i, b)
            if not r.get("method_quote"):
                print("EMPTY QUOTE", i)
    qf = os.path.join(folder, "quotes.csv")
    if os.path.exists(qf):
        seen = set()
        for r in csv.DictReader(open(qf, encoding="utf-8")):
            i = r["id"]
            if i not in old:
                print("QUOTE ID NOT IN INPUTS", i); ok = False; continue
            if i in seen:
                print("QUOTE ID TWICE", i)
            seen.add(i)
            text = fulltext(old[i]["doi"], old[i]["audit"])
            if text is None:
                if "not accessible" not in r.get("note", ""):
                    print("NO TEXT (quote)", i)
                continue
            b = qcheck(r["method_quote"], text)
            if b:
                print("QUOTE NOT IN TEXT", i, b)
            if not r["method_quote"]:
                print("EMPTY QUOTE", i)
print("done", "ok" if ok else "ERRORS")
