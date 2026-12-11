import sys,re
from xml.etree import ElementTree as ET
pat=re.compile(r"(chi.?squ|χ2|χ\s*2|χ²|x2\b|Fisher|Mann.?Whitney|Wilcoxon|Kruskal|Kolmogorov|Smirnov|goodness.of.fit|exact test|McNemar|Cochran|Monte Carlo|likelihood ratio|G.test|trend test|Hardy|Pearson|z.test|proportion|\bp\s*[<=>≤]|p.value|signific)",re.I)
f=sys.argv[1]; full=len(sys.argv)>2
t=ET.parse(f).getroot()
art=t.find('.//article')
if art is None: art=t
print("TYPE:",art.get('article-type'))
for tag in ['article-title']:
    a=t.find('.//'+tag); print("TITLE:"," ".join("".join(a.itertext()).split()) if a is not None else "")
j=t.find('.//journal-title'); print("JOURNAL:", "".join(j.itertext()) if j is not None else "")
d=t.find('.//article-id[@pub-id-type="doi"]'); print("DOI:", d.text if d is not None else "")
for y in t.iter('pub-date'):
    yy=y.find('year'); print("YEAR:",y.get('pub-type') or y.get('date-type'), yy.text if yy is not None else ""); 
c=t.find('.//contrib[@contrib-type="author"]/name/surname'); print("AUTH1:", c.text if c is not None else "")
ab=t.find('.//abstract')
if ab is not None: print("ABSTRACT:"," ".join(" ".join(ab.itertext()).split())[:1500])
body=t.find('.//body')
print("BODYLEN", len(" ".join(body.itertext())) if body is not None else 0)
print("N_TABLES", len(list(t.iter('table-wrap'))), "N_TABLE_IMG", sum(1 for tw in t.iter('table-wrap') if tw.find('.//table') is None))
print("SUPP", [ (s.get('{http://www.w3.org/1999/xlink}href')) for s in t.iter('supplementary-material')][:10])
print("---- PARAGRAPHS")
for p in (body.iter('p') if body is not None else []):
    s=" ".join("".join(p.itertext()).split())
    if full or pat.search(s): print("*",s[:3000]); print()
print("---- FIG CAPTIONS")
for fg in t.iter('fig'):
    c=fg.find('caption')
    if c is not None:
        s=" ".join(" ".join(c.itertext()).split())
        if pat.search(s) or full: print("*",s[:1500])
print("---- TABLES")
for tw in t.iter("table-wrap"):
    cap=" ".join(" ".join(tw.find("caption").itertext()).split()) if tw.find("caption") is not None else ""
    lab=tw.find("label"); lab="".join(lab.itertext()) if lab is not None else ""
    print("=== ",lab,cap[:500])
    for tr in tw.iter("tr"):
        print(" | ".join(" ".join("".join(c.itertext()).split()) for c in tr))
    fn=tw.find('table-wrap-foot')
    if fn is not None: print("FOOT:"," ".join(" ".join(fn.itertext()).split())[:1500])
