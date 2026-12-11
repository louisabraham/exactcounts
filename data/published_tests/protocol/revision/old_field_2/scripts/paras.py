"""Print paragraphs that name a test, then every table (caption, rows, footnotes).
Usage: python3 -I paras.py <file.xml|file.txt> [tables|paras]"""
import re, sys
from xml.etree import ElementTree as ET

PAT = re.compile(r"(chi.?squ|χ|\bX2\b|Fisher|Mann.?Whitney|Wilcoxon|Kruskal|rank.?sum|\bexact\b|goodness.of.fit|contingency|binomial|McNemar|Yates|Monte Carlo|SPSS|Stata|\bSAS\b|R version|statistic)", re.I)


def txt(e):
    return " ".join("".join(e.itertext()).split())


f = sys.argv[1]
mode = sys.argv[2] if len(sys.argv) > 2 else "all"
if f.endswith(".txt"):
    s = open(f, encoding="utf-8", errors="replace").read()
    if mode == "sent":
        s1 = " ".join(s.split())
        seen = set()
        for sen in re.split(r"(?<=[.;])\s+(?=[A-Z(])", s1):
            if PAT.search(sen) and sen not in seen:
                seen.add(sen); print("-", sen[:600])
        sys.exit()
    for para in re.split(r"\n\s*\n", s):
        p = " ".join(para.split())
        if PAT.search(p):
            print("-", p[:1500], "\n")
    sys.exit()
t = ET.parse(f).getroot()
if mode == "sent":
    parents = {c: p for p in t.iter() for c in p}
    seen = set()
    for p in list(t.iter("p")) + list(t.iter("caption")) + list(t.iter("table-wrap-foot")) + list(t.iter("title")):
        s = txt(p)
        for sen in re.split(r"(?<=[.;])\s+(?=[A-Z(])", s):
            if PAT.search(sen) and sen not in seen:
                seen.add(sen)
                print("-", sen[:600])
    sys.exit()
if mode in ("all", "paras"):
    print("##### PARAGRAPHS")
    for el in t.iter():
        if el.tag in ("p", "title") and el.tag != "table-wrap":
            # skip paragraphs inside table-wrap (printed with tables)
            pass
    parents = {c: p for p in t.iter() for c in p}

    def in_table(e):
        while e in parents:
            e = parents[e]
            if e.tag in ("table-wrap", "fig"):
                return True
        return False

    for p in t.iter("p"):
        if in_table(p):
            continue
        s = txt(p)
        if PAT.search(s):
            print("-", s, "\n")
    for fig in t.iter("fig"):
        s = txt(fig)
        if PAT.search(s):
            print("FIG-", s[:1500], "\n")
if mode in ("all", "tables"):
    print("##### TABLES")
    for tw in t.iter("table-wrap"):
        lab = tw.find("label")
        cap = tw.find("caption")
        print("=== ", txt(lab) if lab is not None else "", txt(cap) if cap is not None else "")
        for tr in tw.iter("tr"):
            print(" | ".join(txt(c) for c in tr))
        for fn in tw.iter("table-wrap-foot"):
            print("FOOT:", txt(fn))
        for g in tw.iter("graphic"):
            print("GRAPHIC:", g.attrib)
        print()
