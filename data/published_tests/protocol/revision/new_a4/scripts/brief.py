import sys,re
from xml.etree import ElementTree as ET
pat=re.compile(r"(chi.?squ|χ2|χ\s*2|χ²|x2\b|Fisher|Mann.?Whitney|Wilcoxon|Kruskal|Kolmogorov|Smirnov|goodness.of.fit|exact test|McNemar|Cochran|Monte Carlo|likelihood.ratio|G.test|Hardy|Pearson|z.test|binomial|U.test|test of proportion|proportions were compared|categorical)",re.I)
f=sys.argv[1]
t=ET.parse(f).getroot()
art=t.find('.//article')
if art is None: art=t
a=t.find('.//article-title')
print("TYPE:",art.get('article-type'),"|"," ".join("".join(a.itertext()).split())[:150] if a is not None else "")
body=t.find('.//body')
print("BODYLEN", len(" ".join(body.itertext())) if body is not None else 0, "N_TABLES", len(list(t.iter('table-wrap'))), "IMG_TABLES", sum(1 for tw in t.iter('table-wrap') if tw.find('.//table') is None))
ab=t.find('.//abstract')
if ab is not None:
    s=" ".join(" ".join(ab.itertext()).split())
    for m in pat.finditer(s): print("ABS:",s[max(0,m.start()-200):m.end()+200])
for p in (body.iter('p') if body is not None else []):
    s=" ".join("".join(p.itertext()).split())
    for sen in re.split(r"(?<=[.;])\s+(?=[A-Z(])",s):
        if pat.search(sen): print("-",sen[:600])
for fg in t.iter('fig'):
    c=fg.find('caption')
    if c is not None:
        s=" ".join(" ".join(c.itertext()).split())
        for sen in re.split(r"(?<=[.;])\s+",s):
            if pat.search(sen): print("FIG-",sen[:400])
for tw in t.iter("table-wrap"):
    cap=" ".join(" ".join(tw.find("caption").itertext()).split()) if tw.find("caption") is not None else ""
    lab=tw.find("label"); lab="".join(lab.itertext()) if lab is not None else ""
    print("TAB",lab,cap[:250], "| rows:",len(list(tw.iter('tr'))))
    fn=tw.find('table-wrap-foot')
    if fn is not None: print("   FOOT:"," ".join(" ".join(fn.itertext()).split())[:600])
