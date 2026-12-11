# usage: python3 -I paras.py file.xml  -> methods/test paragraphs, table captions and footnotes
import re,sys
from xml.etree import ElementTree as ET
pat=re.compile(r"(chi|χ|χ|fisher|exact|mann|whitney|wilcoxon|kruskal|mcnemar|cochran|mantel|g-test|likelihood ratio|monte carlo|kolmogorov|binomial|statistic|spss|stata|sas\b|\bR\b|p\s*[<=>]|p-value|p value|compared|significan)",re.I)
t=ET.parse(sys.argv[1]).getroot()
def txt(e): return " ".join("".join(e.itertext()).split())
a=t.find(".//article-title"); print("TITLE:",txt(a) if a is not None else "")
ab=t.find(".//abstract")
if ab is not None: print("ABSTRACT:",txt(ab)[:2500]); print()
body=t.find(".//body")
tw_ps=set()
for tw in t.iter("table-wrap"):
    for p in tw.iter("p"): tw_ps.add(p)
for p in body.iter("p"):
    if p in tw_ps: continue
    s=txt(p)
    if pat.search(s): print("P:",s); print()
for tw in t.iter("table-wrap"):
    lab=tw.find("label"); cap=tw.find("caption")
    print("TABLE",txt(lab) if lab is not None else "", "|", txt(cap) if cap is not None else "")
    for fn in tw.iter("table-wrap-foot"): print("  FOOT:",txt(fn))
    if tw.find(".//table") is None: print("  (NO XML TABLE: image?)")
for f in t.iter("fig"):
    cap=f.find("caption")
    if cap is not None and pat.search(txt(cap)): print("FIG:",txt(cap)[:800])
