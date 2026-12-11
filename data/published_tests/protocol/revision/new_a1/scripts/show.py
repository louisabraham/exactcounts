# print: title, article type, test paragraphs, table captions+bodies+footnotes
import re,sys
from xml.etree import ElementTree as ET
f=sys.argv[1]; mode=sys.argv[2] if len(sys.argv)>2 else "all"
t=ET.parse(f).getroot()
def tx(e): return " ".join(" ".join(e.itertext()).split())
art=t.find(".//article")
at=(art if art is not None else t).get("article-type")
a=t.find(".//article-title"); print("TITLE:",tx(a) if a is not None else "", "| TYPE:",at)
pat=re.compile(r"(\b[Pp] ?[<=>≤≥]|[Pp]-?value|signific|chi[- ]?squ|χ|x2|χ2|fisher|mann[- ]whitney|wilcoxon|kruskal|kolmogorov|smirnov|goodness[- ]of[- ]fit|g[- ]test|exact test|hardy|mcnemar|cochran|monte carlo|statistical analys|SPSS|Stata|\bR\b version|SAS|GraphPad|Prism)",re.I)
if mode in("all","text"):
    for p in t.iter("p"):
        s=tx(p)
        if pat.search(s): print("P:",s[:1500]); print()
if mode in("all","tab"):
    for tw in t.iter("table-wrap"):
        print("=== TABLE",tx(tw.find("label")) if tw.find("label") is not None else "", tx(tw.find("caption")) if tw.find("caption") is not None else "")
        g=tw.find(".//graphic")
        if tw.find(".//table") is None: print("   [NO XML TABLE; graphic]" )
        for tr in tw.iter("tr"):
            print("  "," | ".join(tx(c) for c in tr))
        fn=tw.find(".//table-wrap-foot")
        if fn is not None: print("   FOOT:",tx(fn))
for sm in t.iter("supplementary-material"):
    print("SUPP:",tx(sm)[:200])
