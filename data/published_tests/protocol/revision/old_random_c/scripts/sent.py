# usage: python3 -I sent.py file.xml -> sentences naming a test (body, abstract), table footnotes, fig captions with tests
import re,sys
from xml.etree import ElementTree as ET
pat=re.compile(r"(\bchi\b|chi.squ|\bchi2|chi-sq|χ|χ|fisher|exact test|mann|whitney|wilcoxon|kruskal|mcnemar|cochran|mantel|g-test|likelihood.ratio|monte carlo|kolmogorov|binomial test|z.test|test of proportion|proportion test|spss|stata|\bsas\b|graphpad|prism|r software|r version|statistical analys|were compared|categorical)",re.I)
t=ET.parse(sys.argv[1]).getroot()
def txt(e): return " ".join("".join(e.itertext()).split())
inside=set()
for tw in t.iter("table-wrap"):
    for e in tw.iter(): inside.add(e)
for f in t.iter("fig"):
    for e in f.iter(): inside.add(e)
ab=t.find(".//abstract")
if ab is not None:
    for s in re.split(r"(?<=[.;])\s+(?=[A-Z])",txt(ab)):
        if pat.search(s): print("ABS:",s)
for p in t.iter("p"):
    if p in inside or (ab is not None and p in set(ab.iter())): continue
    for s in re.split(r"(?<=[.;])\s+(?=[A-Z(])",txt(p)):
        if pat.search(s): print("-",s)
for tw in t.iter("table-wrap"):
    lab=tw.find("label"); cap=tw.find("caption")
    print("TABLE",txt(lab) if lab is not None else "","|",txt(cap) if cap is not None else "")
    for fn in tw.iter("table-wrap-foot"): print("  FOOT:",txt(fn))
for f in t.iter("fig"):
    cap=f.find("caption")
    if cap is not None and pat.search(txt(cap)): print("FIG:",txt(cap)[:600])
