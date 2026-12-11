# usage: python3 -I paras.py file.xml  -> sentences naming tests, with location tag
import re,sys
from xml.etree import ElementTree as ET
def _load(fn):
    t=ET.parse(fn).getroot()
    for e in t.iter():
        if isinstance(e.tag,str) and '}' in e.tag: e.tag=e.tag.split('}',1)[1]
    a=t.find('.//article')
    return a if a is not None else t
pat=re.compile(r"(chi|χ|\bX2|Fisher|Freeman|Halton|Mann|Whitney|Wilcoxon|Kruskal|G[- ]test|log-likelihood|likelihood ratio|goodness|Hardy|HWE|exact|Monte Carlo|Kolmogorov|Smirnov|power|Barnard|Boschloo|McNemar|Cochran|contingency|SPSS|Stata|\bR\b|SAS|GraphPad|Prism|statistic)",re.I)
t=_load(sys.argv[1])
def txt(e): return " ".join("".join(e.itertext()).split())
seen=set()
for tag in ['abstract','body','back','floats-group']:
    for sec in t.iter(tag):
        for e in sec.iter():
            if e.tag in ('p','caption','title','td','th') :
                pass
            else: continue
            if e.tag in ('td','th'): continue
            s=txt(e)
            if not s or s in seen: continue
            seen.add(s)
            loc=tag
            for sen in re.split(r"(?<=[.;])\s+(?=[A-Z(])",s):
                if pat.search(sen): print(f"[{loc}/{e.tag}]",sen[:600])
