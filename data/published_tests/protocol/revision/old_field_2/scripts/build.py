"""Build new_rows.csv, quotes.csv and papers_uncapped.csv of part old_field_2 from data_<audit>.py.
Run: python3 -I build.py   (reads the JATS files with ElementTree only; no code from the texts runs)

A data file defines, with the helpers below:
  Q[doi_or_id] = (quote, location)      quote for the old rows (doi = default of the paper, id = override)
  CORR[id] = dict(method_reported_new=..., test_reported_new=..., note=...)
  QNOTE[id_or_doi] = note for quotes.csv
  new(doi, id, **cols)                  a new row; missing columns are copied from the paper's first old row
                                        (field, citation, journal, year, software_reported, method_reported,
                                        test_family, exact_stat, alpha); q=..., loc=... for the quote
  UNCAP[doi] = note                     a line in papers_uncapped.csv
"""
import csv, json, os, re, sys
from xml.etree import ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
PART = os.path.normpath(os.path.join(HERE, ".."))
D = os.path.normpath(os.path.join(PART, "..", "..", ".."))
AUDITS = ["psych_h", "econ_h", "vetagri_h", "dentsport_h"]
HEADER = next(csv.reader(open(os.path.join(D, "inputs", "random_pmc.csv"), encoding="utf-8")))
NEWH = HEADER + ["method_quote", "method_quote_location"]

OLD = {}
OLDBYDOI = {}
for a in AUDITS:
    for r in csv.DictReader(open(os.path.join(D, "inputs", a + ".csv"), encoding="utf-8")):
        OLD[r["id"]] = r
        OLDBYDOI.setdefault(r["doi"], []).append(r)

Q, CORR, QNOTE, UNCAP, NEW = {}, {}, {}, {}, []


def txt(e):
    return " ".join("".join(e.itertext()).split())


def safe(doi):
    return doi.replace("/", "_").replace(":", "_")


def srcfile(doi):
    a = OLDBYDOI[doi][0]["audit"]
    b = os.path.join(PART, "src", a, safe(doi))
    return b + ".xml" if os.path.exists(b + ".xml") else b + ".txt"


def table(doi, label):
    """Rows (lists of cell texts) of the first table whose label+caption starts with / contains `label`."""
    t = ET.parse(srcfile(doi)).getroot()
    for tw in t.iter("table-wrap"):
        lab = tw.find("label")
        cap = tw.find("caption")
        s = (txt(lab) if lab is not None else "") + " " + (txt(cap) if cap is not None else "")
        if label.lower() in s.lower():
            return [[txt(c) for c in tr] for tr in tw.iter("tr")]
    raise KeyError(label)


def num(s):
    s = s.strip().replace(",", "").replace(" ", "")
    m = re.match(r"^\d+", s)
    if not m:
        raise ValueError(s)
    return int(m.group(0))


def chisq(t):
    rs = [sum(r) for r in t]
    cs = [sum(c) for c in zip(*t)]
    n = sum(rs)
    return sum((t[i][j] - rs[i] * cs[j] / n) ** 2 / (rs[i] * cs[j] / n) for i in range(len(t)) for j in range(len(t[0])) if rs[i] * cs[j] > 0)


def new(doi, id, **cols):
    base = OLDBYDOI[doi][0]
    r = {k: "" for k in NEWH}
    for k in ("audit", "field", "doi", "citation", "journal", "year", "software_reported", "method_reported",
              "test_family", "exact_stat", "alternative", "alpha", "in_paper"):
        r[k] = base[k]
    r["alternative"] = r["alternative"] or "two-sided"
    r["alpha"] = r["alpha"] or "0.05"
    r["in_paper"] = "true"
    while id in OLD or any(x["id"] == id for x in NEW):
        id = id + "_2"
    r["id"] = id
    q = cols.pop("q", None)
    loc = cols.pop("loc", None)
    for k, v in cols.items():
        if k not in r:
            raise KeyError(k)
        if k == "counts" and not isinstance(v, str):
            v = json.dumps(v)
        r[k] = "" if v is None else str(v)
    if r["counts"] and not r["exact_stat"]:
        r["exact_stat"] = {"rank_ties": "mwu"}.get(r["test_family"], "prob" if r["method_reported"] == "exact" else "chisq")
    if r["counts"] and not r["alternative"]:
        r["alternative"] = "two-sided"
    if q is None:
        q, loc = Q.get(id) or Q.get(doi) or ("", "")
    r["method_quote"], r["method_quote_location"] = q, loc
    NEW.append(r)
    return r


G = dict(chisq=chisq, Q=Q, CORR=CORR, QNOTE=QNOTE, UNCAP=UNCAP, new=new, table=table, num=num, OLDBYDOI=OLDBYDOI, json=json, re=re)
for a in AUDITS:
    f = os.path.join(HERE, "data_%s.py" % a)
    if os.path.exists(f):
        exec(compile(open(f, encoding="utf-8").read(), f, "exec"), G)

# new_rows.csv
with open(os.path.join(PART, "new_rows.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, NEWH)
    w.writeheader()
    for r in NEW:
        w.writerow(r)
# quotes.csv
miss = 0
with open(os.path.join(PART, "quotes.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["id", "method_quote", "method_quote_location", "method_reported_new", "test_reported_new", "note"])
    for a in AUDITS:
        for r in csv.DictReader(open(os.path.join(D, "inputs", a + ".csv"), encoding="utf-8")):
            q = Q.get(r["id"]) or Q.get(r["doi"])
            if not q:
                miss += 1
                continue
            c = CORR.get(r["id"], {})
            note = c.get("note") or QNOTE.get(r["id"]) or QNOTE.get(r["doi"], "")
            w.writerow([r["id"], q[0], q[1], c.get("method_reported_new", ""), c.get("test_reported_new", ""), note])
# papers_uncapped.csv
with open(os.path.join(PART, "papers_uncapped.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["doi", "old_n_recorded", "new_n_recorded", "note"])
    for doi, note in UNCAP.items():
        o = len(OLDBYDOI[doi])
        n = o + sum(1 for r in NEW if r["doi"] == doi)
        w.writerow([doi, o, n, note])
print("new rows", len(NEW), "| old rows without quote", miss, "| uncapped papers", len(UNCAP))
