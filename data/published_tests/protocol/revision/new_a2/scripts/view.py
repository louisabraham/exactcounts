import re,sys
from xml.etree import ElementTree as ET
KW=re.compile(r"(chi[- ]?squ|χ|\bX2\b|(?<!Thermo )Fisher(?!\s*Scientific)|Mann[- –]Whitney|Wilcoxon|Kruskal|Kolmogorov|Smirnov|G[- ]test|goodness[- ]of[- ]fit|Hardy|Pearson.s chi|exact test|McNemar|Cochran|Freeman|Monte Carlo|rank[- ]sum|U[- ]test|SPSS|Stata\b|GraphPad|\bSAS\b)",re.I)
def txt(e): return " ".join(" ".join(e.itertext()).split())
f=sys.argv[1]; mode=sys.argv[2] if len(sys.argv)>2 else "all"
t=ET.parse(f).getroot()
art=t.find(".//article") if t.tag!="article" else t
if art is None: art=t
print("TYPE:",art.get("article-type"))
a=t.find(".//article-title"); print("TITLE:",txt(a) if a is not None else "")
d=t.find(".//article-id[@pub-id-type='doi']"); print("DOI:",d.text if d is not None else "")
ab=t.find(".//abstract")
if ab is not None: print("ABSTRACT:",txt(ab)[:2500])
body=t.find(".//body")
# paragraphs with keywords
print("---- PARAGRAPHS")
for p in (body.iter("p") if body is not None else []):
    s=txt(p)
    if KW.search(s):
        if re.search(r"statistic|analys",s,re.I) and len(s)<3000: print("*",s); print(); continue
        for sen in re.split(r"(?<=[.;])\s+(?=[A-Z(])",s):
            if KW.search(sen): print("-",sen[:800])
        print()
for fig in t.iter("fig"):
    s=txt(fig)
    if KW.search(s):
        for sen in re.split(r"(?<=[.;])\s+(?=[A-Z(])",s):
            if KW.search(sen): print("FIG-",sen[:800])
print("---- TABLES")
for tw in t.iter("table-wrap"):
    lab=tw.find("label"); lab=txt(lab) if lab is not None else ""
    cap=tw.find("caption"); cap=txt(cap) if cap is not None else ""
    print("=== ",lab,cap[:500])
    g=tw.find(".//graphic")
    if tw.find(".//table") is None: print("   [IMAGE ONLY]", g.get("{http://www.w3.org/1999/xlink}href") if g is not None else "")
    for tr in tw.iter("tr"):
        print(" | ".join(txt(c) for c in tr))
    for fn in tw.iter("table-wrap-foot"): print("FOOT:",txt(fn)[:1500])
