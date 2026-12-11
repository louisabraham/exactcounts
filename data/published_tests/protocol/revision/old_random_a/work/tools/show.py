# usage: show.py <xml> [mode]  mode: tests | tables | all
import re,sys
from xml.etree import ElementTree as ET
f=sys.argv[1]; mode=sys.argv[2] if len(sys.argv)>2 else "all"
t=ET.parse(f).getroot()
pat=re.compile(r"(chi|χ|χ|X2|Fisher|exact|Mann|Wilcoxon|Kruskal|McNemar|Hardy|binomial|Cochran|Mantel|Kolmogorov|G-test|log.likelihood|statistic|SPSS|Stata|SAS\b|R software|R version|GraphPad|Prism|p\s*[<=>]|P\s*value|significan)",re.I)
def txt(e): return " ".join("".join(e.itertext()).split())
if mode in("tests","all"):
    a=t.find(".//abstract")
    if a is not None: print("ABSTRACT:",txt(a)[:3000]); print()
    body=t.find(".//body")
    for i,p in enumerate(body.iter("p") if body is not None else []):
        s=txt(p)
        if pat.search(s): print(f"[p{i}]",s[:2500]); print()
if mode in("tables","all"):
    for tw in t.iter("table-wrap"):
        cap=txt(tw.find("caption")) if tw.find("caption") is not None else ""
        lab=tw.find("label"); lab=txt(lab) if lab is not None else ""
        print("=== ",lab,cap[:500])
        for tr in tw.iter("tr"):
            print(" | ".join(txt(c) for c in tr))
        fn=tw.find(".//table-wrap-foot")
        if fn is not None: print("FOOT:",txt(fn)[:1500])
        for g in tw.iter("graphic"):
            print("GRAPHIC:", {k:v for k,v in g.attrib.items()})
        print()
