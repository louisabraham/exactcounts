#!/usr/bin/env python3
"""Revision of 2026-12-17, step 3: automatic check of every flagged test of the random sample (reporting_error =
true) against the full text of its paper (JATS XML of Europe PMC or PubMed Central).

For each flagged row, the script searches the full text (body, tables, table footnotes, abstract; not the list of
references) for:
  1. counts: every nonzero count of the row, as a number token;
  2. totals: the total N, and the totals of the rows or of the columns (the group sizes; one of the two sets is
     enough, because papers print the group sizes but not always the totals of the categories);
  3. values: the printed statistic and the printed p-value (as printed, decimal comma or point);
  4. extra categories: in the table that holds most of the counts, the words "unknown", "missing", "other",
     "not known", "not reported", "not available", "unclassified", "undetermined", "n/a" (a category that the
     row can have dropped);
  5. copies: two flagged or unflagged rows of the same paper with the same printed statistic and p-value but
     different counts.
A row fails when 1, 2 or 3 fails, or when 4 or 5 finds something. Rows whose counts are derived (for example
"no = group size minus yes", data_source "derived") pass test 1 when test 2 passes. Rows read from a table
image fail (no text to search). Every failing row is read again by hand
(second_reading.csv).

Full texts: protocol/revision/*/src/ (downloaded by the readers of 2026-11), else downloaded to
protocol/revision_2026_12/src/ from Europe PMC (fullTextXML), or from NCBI efetch (db=pmc) when Europe PMC fails.

usage (from data/published_tests): python3 protocol/revision_2026_12/recheck_fulltext.py
writes protocol/revision_2026_12/recheck.csv
       python3 protocol/revision_2026_12/recheck_fulltext.py --out recheck_returned.csv ID...
checks only the rows ID... (for example the flagged rows that came back after a change to the duplicate rule) and
writes protocol/revision_2026_12/recheck_returned.csv; recheck.csv is not changed.
"""
import argparse
import csv
import glob
import json
import os
import re
import sys
import time
import urllib.request
from xml.etree import ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.dirname(os.path.dirname(HERE))
SRC = os.path.join(HERE, "src")
EXTRA_WORDS = re.compile(r"\b(unknown|missing|others?|not known|not reported|not available|unclassified|undetermined|n/a)\b", re.I)


def local_xml():
    files = {}
    for f in glob.glob(os.path.join(DATA, "protocol", "revision", "*", "src", "**", "*.xml"), recursive=True) + \
            glob.glob(os.path.join(SRC, "*.xml")):
        m = re.search(r"(PMC\d+)", os.path.basename(f))
        if m:
            files.setdefault(m.group(1), f)
    return files


def fetch(pmcid):
    """Download the JATS XML of one open-access paper (generic requests, a generic User-Agent)."""
    os.makedirs(SRC, exist_ok=True)
    out = os.path.join(SRC, pmcid + ".xml")
    urls = [f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML",
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmcid[3:]}&rettype=xml"]
    for u in urls:
        for _ in range(3):
            try:
                req = urllib.request.Request(u, headers={"User-Agent": "research-client"})
                b = urllib.request.urlopen(req, timeout=60).read()
                if b.lstrip().startswith(b"<") and b"<body" in b:
                    open(out, "wb").write(b)
                    return out
                break
            except Exception:
                time.sleep(2)
        time.sleep(0.5)
    return None


def norm(t):
    t = t.replace("\u2212", "-").replace("\u2013", "-").replace("\u00b7", ".").replace("\u2009", " ")
    return t.replace("\u202f", " ").replace("\xa0", " ")


def texts(path):
    """(whole text without references, list of (table text, table element))."""
    root = ET.parse(path).getroot()
    for rl in list(root.iter("ref-list")):
        rl.clear()
    whole = norm(" ".join(" ".join(root.itertext()).split()))
    tables = [norm(" ".join(" ".join(tw.itertext()).split())) for tw in root.iter("table-wrap")]
    return whole, tables


def num_tokens(t):
    """Number tokens of a text: the integers (with thousands separators removed) and the decimals (as strings
    without a leading zero, decimal comma or point)."""
    ints, decs = set(), set()
    for m in re.finditer(r"\d+(?:[.,]\d+)*", t):
        s = m.group(0)
        if re.fullmatch(r"\d{1,3}(,\d{3})+", s) or re.fullmatch(r"\d{1,3}( \d{3})+", s):
            ints.add(str(int(s.replace(",", "").replace(" ", ""))))
        if re.fullmatch(r"\d+", s):
            ints.add(str(int(s)))
        for d in {s.replace(",", "."), s}:
            if re.fullmatch(r"\d+\.\d+", d):
                decs.add(round(float(d), 12))
    return ints, decs


def dec_key(s):
    s = s.strip().replace(",", ".")
    if not re.fullmatch(r"\d*\.?\d+", s):
        return None
    if "." not in s:
        return ("int", str(int(s)))
    return ("dec", round(float(s), 12))


def stat_number(rs):
    t = re.sub(r"\([^)]*\)", "", rs or "")
    m = re.search(r"=\s*(-?\d+(?:[.,]\d+)?)", t)
    return m.group(1).lstrip("-") if m else None


def p_number(rp):
    t = (rp or "").replace(" ", "")
    m = re.search(r"(\d*[.,]?\d+)(?:[eE]-?\d+)?", t)
    return m.group(1) if m else None


def found(key, ints, decs):
    if key is None:
        return None
    kind, v = key
    return v in (ints if kind == "int" else decs)


def check_row(r, whole, tables):
    ints, decs = num_tokens(whole)
    c = r["counts"]
    rows = c if c and isinstance(c[0], list) else [c]
    cells = [v for row in rows for v in row]
    miss_counts = sorted({v for v in cells if v and str(v) not in ints})
    N = sum(cells)
    rs = [sum(row) for row in rows]
    cs = [sum(col) for col in zip(*rows)] if len(rows) > 1 else []
    rows_ok = all(str(v) in ints for v in rs if v)
    cols_ok = bool(cs) and all(str(v) in ints for v in cs if v)
    totals_ok = (str(N) in ints) or rows_ok or cols_ok
    sv = stat_number(r.get("reported_statistic"))
    stat_found = found(dec_key(sv), ints, decs) if sv else None
    pv = p_number(r.get("reported_p"))
    p_found = found(dec_key(pv), ints, decs) if pv else None
    # the table that holds most of the counts (only counts of at least 2 digits are informative)
    best, score = None, 0
    big = [v for v in cells if v >= 10] or [v for v in cells if v]
    for tt in tables:
        ti, _ = num_tokens(tt)
        s = sum(str(v) in ti for v in big)
        if s > score:
            best, score = tt, s
    words = sorted({w.lower() for w in EXTRA_WORDS.findall(best)}) if best and score >= max(1, len(big) // 2) else []
    return dict(miss_counts=miss_counts, N=N, totals_ok=totals_ok, rows_ok=rows_ok, cols_ok=cols_ok,
                stat=sv or "", stat_found=stat_found, p=pv or "", p_found=p_found,
                table_found=bool(best and score >= max(1, len(big) // 2)), extra_words=words)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ids", nargs="*", help="check only these flagged rows")
    ap.add_argument("--out", default="recheck.csv", help="output file name, in this folder")
    args = ap.parse_args()
    rows = [r for r in json.load(open(os.path.join(DATA, "published_tests.json")))["rows"] if r["audit"] == "random_pmc"]
    papers = {(p["stratum"], p["rank"]): p for p in csv.DictReader(open(os.path.join(DATA, "protocol", "random_pmc", "papers.csv")))}
    files = local_xml()
    flagged = [r for r in rows if r.get("reporting_error") is True]
    if args.ids:
        missing = set(args.ids) - {r["id"] for r in flagged}
        if missing:
            sys.exit(f"not flagged rows of the random sample: {sorted(missing)}")
        flagged = [r for r in flagged if r["id"] in set(args.ids)]
    # copies: same printed statistic and p-value, different counts, in one paper
    pairs = {}
    for r in rows:
        if r.get("counts_public") is False or not r.get("reported_statistic"):
            continue
        k = (r["doi"], stat_number(r["reported_statistic"]), r.get("reported_p"))
        pairs.setdefault(k, []).append(r)
    copies = {r["id"]: [o["id"] for o in v if o["id"] != r["id"]] for v in pairs.values() if len(v) > 1
              for r in v if len({json.dumps(o["counts"]) for o in v}) > 1}
    out = []
    cache = {}
    for r in flagged:
        m = re.match(r"random_pmc-(b?)(\d+)-\d+$", r["id"])
        p = papers[("B" if m.group(1) else "A", m.group(2))]
        pmc = p["pmcid"]
        path = files.get(pmc) or fetch(pmc)
        rec = dict(id=r["id"], pmcid=pmc, xml=os.path.relpath(path, DATA) if path else "")
        if not path:
            rec.update(result="fail", reasons="no full text")
            out.append(rec)
            continue
        if path not in cache:
            cache[path] = texts(path)
        res = check_row(r, *cache[path])
        reasons = []
        ds = (r.get("data_source") or "").lower()
        derived = "derived" in ds
        if "image" in ds:
            reasons.append("table printed as an image")
        if res["miss_counts"] and not (derived and res["totals_ok"]):
            reasons.append("counts not found: " + " ".join(map(str, res["miss_counts"])))
        if not res["totals_ok"]:
            reasons.append(f"no total found (N = {res['N']}, row totals and column totals)")
        if res["stat_found"] is False:
            reasons.append(f"statistic {res['stat']} not found")
        if res["p_found"] is False:
            reasons.append(f"p-value {res['p']} not found")
        if res["extra_words"]:
            reasons.append("table has the words: " + ", ".join(res["extra_words"]))
        if r["id"] in copies:
            reasons.append("same printed values as " + " ".join(copies[r["id"]]))
        rec.update(result="fail" if reasons else "pass", reasons="; ".join(reasons),
                   miss_counts=" ".join(map(str, res["miss_counts"])), totals_ok=res["totals_ok"],
                   stat_found=res["stat_found"], p_found=res["p_found"], extra_words=" ".join(res["extra_words"]),
                   copy_of=" ".join(copies.get(r["id"], [])))
        out.append(rec)
    cols = ["id", "pmcid", "xml", "result", "reasons", "miss_counts", "totals_ok", "stat_found", "p_found", "extra_words", "copy_of"]
    with open(os.path.join(HERE, os.path.basename(args.out)), "w", newline="") as fh:
        w = csv.DictWriter(fh, cols)
        w.writeheader()
        w.writerows(out)
    n_fail = sum(o["result"] == "fail" for o in out)
    print(f"{len(out)} flagged rows of the random sample, {len({o['pmcid'] for o in out})} papers: "
          f"{len(out) - n_fail} pass, {n_fail} fail")


if __name__ == "__main__":
    sys.exit(main())
