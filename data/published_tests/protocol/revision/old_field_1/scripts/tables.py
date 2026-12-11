# usage: python3 -I tables.py file.xml [filter]  -> tables with caption, rows, footnotes
import sys
from xml.etree import ElementTree as ET
def _load(fn):
    t=ET.parse(fn).getroot()
    for e in t.iter():
        if isinstance(e.tag,str) and '}' in e.tag: e.tag=e.tag.split('}',1)[1]
    a=t.find('.//article')
    return a if a is not None else t
f=sys.argv[1]; filt=sys.argv[2].lower() if len(sys.argv)>2 else ""
t=_load(f)
def txt(e): return " ".join("".join(e.itertext()).split())
for tw in t.iter("table-wrap"):
    cap=txt(tw.find("caption")) if tw.find("caption") is not None else ""
    lab=txt(tw.find("label")) if tw.find("label") is not None else ""
    if filt and filt not in (cap+lab).lower(): continue
    alltxt=txt(tw)
    import re as _re
    if not filt and not _re.search(r"(\bp\b|p.value|P.value|χ|chi|Fisher|\bX2|test|signific|\*)",alltxt,_re.I): print("=== (no test words)",lab,cap[:120]); continue
    print("=== ",lab,cap[:500])
    g=tw.find(".//graphic")
    if tw.find(".//table") is None and g is not None: print("   [IMAGE ONLY]", g.attrib)
    for tr in tw.iter("tr"):
        print(" | ".join(txt(c) for c in tr))
    for ft in tw.iter("table-wrap-foot"): print("  FOOT:",txt(ft)[:1500])
