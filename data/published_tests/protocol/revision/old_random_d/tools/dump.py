# dump a JATS file: test-naming sentences, tables (cells | separated) with captions and footnotes, figure captions
import re,sys
from xml.etree import ElementTree as ET
f=sys.argv[1]
t=ET.parse(f).getroot()
def tx(e): return " ".join("".join(e.itertext()).split())
pat=re.compile(r"(chi|χ|Fisher|Mann|Whitney|Wilcoxon|Kruskal|Kolmogorov|McNemar|goodness|exact|Pearson|Yates|likelihood|G-test|test|SPSS|Stata|SAS\b|R version|software|p\s*[<=>]|P\s*[<=>]|signific)",re.I)
a=t.find(".//article-title"); print("TITLE:",tx(a) if a is not None else "")
print("##### SENTENCES (abstract, body, back) naming tests")
for sec in ("abstract","body","back"):
    for root in t.iter(sec):
        for p in root.iter("p"):
            # skip paragraphs inside tables/figs
            s=tx(p)
            for sen in re.split(r"(?<=[.;])\s+(?=[A-Z])",s):
                if pat.search(sen): print(f"[{sec}]",sen[:600])
print("##### TABLES")
for tw in t.iter("table-wrap"):
    lab=tw.find("label"); cap=tw.find("caption")
    print("=== ",tx(lab) if lab is not None else "",tx(cap) if cap is not None else "")
    for g in tw.iter("graphic"):
        print("   [graphic]", g.get("{http://www.w3.org/1999/xlink}href"))
    for tr in tw.iter("tr"):
        print(" | ".join(tx(c) for c in tr))
    for ft in tw.iter("table-wrap-foot"):
        print("   FOOT:",tx(ft))
print("##### FIGURES")
for fg in t.iter("fig"):
    lab=fg.find("label"); cap=fg.find("caption")
    print("--- ",tx(lab) if lab is not None else "",(tx(cap) if cap is not None else "")[:800])
