"""Print the parts of a JATS full text that matter for the protocol.
Usage: python3 -I show.py <xml> [--all-tables]
Prints: title, article type, year, statistical sentences, tables (with footnotes), figure captions with tests."""
import re, sys
from xml.etree import ElementTree as ET

TEST = re.compile(r"(chi[- ]?squ|χ|\bx2\b|fisher|exact test|mann[- ]?whitney|wilcoxon|rank[- ]sum|kruskal|kolmogorov|smirnov|goodness[- ]of[- ]fit|mcnemar|cochran|\bG[- ]test|likelihood ratio|freeman|monte carlo|permutation|binomial test|trend test|armitage|hardy)", re.I)
STATS = re.compile(r"(statistic|SPSS|Stata|SAS\b|R software|R version|GraphPad|Prism|software|p\s*[<=]\s*0?\.0)", re.I)


def txt(e):
    return " ".join("".join(e.itertext()).split())


def main():
    f = sys.argv[1]
    t = ET.parse(f).getroot()
    art = t.find(".//article") if t.tag != "article" else t
    if art is None:
        art = t
    print("##### FILE", f)
    print("TYPE", art.get("article-type"))
    a = t.find(".//article-title")
    print("TITLE", txt(a) if a is not None else "")
    ab = t.find(".//abstract")
    if ab is not None:
        print("ABSTRACT", txt(ab)[:1500])
    body = t.find(".//body")
    if body is None:
        print("NO BODY")
        return
    print("BODY LENGTH", len(txt(body)))
    # sections: print the statistical analysis section in full
    for sec in body.iter("sec"):
        ti = sec.find("title")
        tt = txt(ti) if ti is not None else ""
        if re.search(r"statist|data analys", tt, re.I):
            print("=== SECTION:", tt)
            for p in sec.findall("p"):
                print("  P:", txt(p)[:2500])
    print("=== SENTENCES WITH TESTS")
    seen = set()
    for p in body.iter("p"):
        s = txt(p)
        for sen in re.split(r"(?<=[.;])\s+(?=[A-Z(])", s):
            if TEST.search(sen) and sen not in seen:
                seen.add(sen)
                print("  -", sen[:600])
    print("=== TABLES")
    for tw in t.iter("table-wrap"):
        lab = tw.find("label")
        cap = tw.find("caption")
        print("--- TABLE", txt(lab) if lab is not None else "", "|", txt(cap)[:400] if cap is not None else "")
        tabs = list(tw.iter("table"))
        if not tabs:
            g = [x.get("{http://www.w3.org/1999/xlink}href") for x in tw.iter("graphic")]
            print("   [IMAGE ONLY]", g)
        for tr in tw.iter("tr"):
            print("   ", " | ".join(txt(c) for c in tr))
        for ft in tw.iter("table-wrap-foot"):
            print("   FOOT:", txt(ft)[:1500])
    print("=== FIGURE CAPTIONS WITH TESTS")
    for fg in t.iter("fig"):
        c = fg.find("caption")
        if c is not None and TEST.search(txt(c)):
            lab = fg.find("label")
            print("  FIG", txt(lab) if lab is not None else "", txt(c)[:800])
    sm = [txt(x)[:150] for x in t.iter("supplementary-material")]
    if sm:
        print("=== SUPPLEMENTS", len(sm), sm[:5])


main()
