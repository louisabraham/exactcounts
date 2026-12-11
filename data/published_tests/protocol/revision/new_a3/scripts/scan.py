import re,sys
from xml.etree import ElementTree as ET
TEST=re.compile(r"(chi.?squ|χ\s*2|χ2|x2\b|\bX\s*2|Fisher|Mann.Whitney|Wilcoxon|Kruskal|Kolmogorov|Smirnov|goodness.of.fit|exact test|McNemar|G.test|likelihood ratio|Cochran|Yates|Monte Carlo|rank.sum|U.test|trend test|Barnard|Boschloo|Hardy|SPSS|Stata|\bSAS\b|R version|R software|GraphPad|Prism|Epi ?Info|MedCalc|JMP|Minitab)",re.I)
def txt(e): return " ".join("".join(e.itertext()).split())
f=sys.argv[1]; mode=sys.argv[2] if len(sys.argv)>2 else "all"
t=ET.parse(f).getroot()
art=t.find(".//article"); art = art if art is not None else t
at=art.get('article-type'); ti=t.find(".//article-title")
print("#####",f,"|",at,"|",txt(ti)[:150] if ti is not None else "")
# abstract
for ab in t.iter("abstract"):
    s=txt(ab)
    for sen in re.split(r"(?<=[.;])\s+",s):
        if TEST.search(sen) or re.search(r"[Pp]\s*[<=>]",sen): print("  ABS:",sen[:400])
    break
body=t.find(".//body")
if body is None: print("NO BODY"); sys.exit()
for p in body.iter("p"):
    s=txt(p)
    for sen in re.split(r"(?<=[.;])\s+(?=[A-Z])",s):
        if TEST.search(sen): print("  -",sen[:500])
for tw in t.iter("table-wrap"):
    cap=txt(tw.find("caption")) if tw.find("caption") is not None else ""
    lab=tw.find("label"); lab=txt(lab) if lab is not None else ""
    foot=" ".join(txt(x) for x in tw.iter("table-wrap-foot"))
    ntr=len(list(tw.iter("tr"))); img=len(list(tw.iter("graphic")))
    print("  TABLE",lab,"| rows",ntr,"img",img,"|",cap[:250],"| FOOT:",foot[:400])
for fg in t.iter("fig"):
    cap=txt(fg.find("caption")) if fg.find("caption") is not None else ""
    if TEST.search(cap): print("  FIG:",cap[:400])
for sm in t.iter("supplementary-material"):
    print("  SUPP:",txt(sm)[:120])
