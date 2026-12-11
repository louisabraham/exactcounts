import re, sys
from xml.etree import ElementTree as ET

TEST = re.compile(r"(chi[- ]?squa|χ2|χ<sup>2|χ²|\bX2\b|Fisher(?!.{0,3}Scientific)|Mann.Whitney|Wilcoxon|Kruskal|Kolmogorov|Smirnov|goodness.of.fit|Hardy|McNemar|Cochran|Barnard|Boschloo|exact test|Monte Carlo|Yates|G-test|likelihood ratio|trend test|Armitage|statistical analys|SPSS|Stata|\bSAS\b|GraphPad|R software|R version|Jamovi|JASP|MedCalc|Epi Info)", re.I)


def txt(e):
    return " ".join("".join(e.itertext()).split())


def main(f, full=False):
    t = ET.parse(f).getroot()
    art = t.find(".//article")
    if art is None:
        art = t
    print("#####", f)
    print("TYPE:", art.get("article-type"))
    a = t.find(".//article-title")
    print("TITLE:", txt(a) if a is not None else "")
    ab = t.find(".//abstract")
    if ab is not None:
        print("ABSTRACT:", txt(ab)[:3000])
    body = t.find(".//body")
    if body is None:
        print("NO BODY")
        return
    tables = set()
    for tw in body.iter("table-wrap"):
        for p in tw.iter("p"):
            tables.add(p)
    print("\n--- PARAGRAPHS NAMING TESTS")
    for sec in body.iter("sec"):
        pass
    for p in body.iter("p"):
        if p in tables:
            continue
        s = txt(p)
        if full:
            print("  *", s); continue
        for sen in re.split(r"(?<=[.;])\s+(?=[A-Z(])", s):
            if TEST.search(sen):
                print("  *", sen[:600])
    print("\n--- TABLES")
    for tw in t.iter("table-wrap"):
        lab = tw.find("label")
        cap = tw.find("caption")
        print("=== ", txt(lab) if lab is not None else "", "|", txt(cap) if cap is not None else "")
        tab = tw.find(".//table")
        if tab is None:
            g = tw.find(".//graphic")
            print("   [IMAGE ONLY]", g.attrib if g is not None else "")
        else:
            for tr in tab.iter("tr"):
                print("   " + " | ".join(txt(c) for c in tr))
        for fn in tw.iter("table-wrap-foot"):
            print("   FOOT:", txt(fn))
    print("\n--- FIGURE LEGENDS NAMING TESTS")
    for fg in t.iter("fig"):
        s = txt(fg)
        if TEST.search(s):
            print("  F:", s[:1500])
    sm = [txt(x)[:200] for x in t.iter("supplementary-material")]
    if sm:
        print("\n--- SUPPLEMENTS:", sm[:10])


if __name__ == "__main__":
    full = "--full" in sys.argv
    for f in [a for a in sys.argv[1:] if a != "--full"]:
        try:
            main(f, full)
        except Exception as e:
            print("FAIL", f, e)
