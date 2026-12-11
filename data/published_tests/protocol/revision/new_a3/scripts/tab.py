import sys
from xml.etree import ElementTree as ET
f=sys.argv[1]; filt=sys.argv[2].lower() if len(sys.argv)>2 else ""
t=ET.parse(f).getroot()
def txt(e): return " ".join("".join(e.itertext()).split())
for tw in t.iter("table-wrap"):
    cap=txt(tw.find("caption")) if tw.find("caption") is not None else ""
    lab=tw.find("label"); lab=txt(lab) if lab is not None else ""
    if filt and filt not in (cap+" "+lab).lower(): continue
    print("=== ",lab,cap[:400])
    for tr in tw.iter("tr"):
        print(" | ".join(txt(c) for c in tr))
    for x in tw.iter("table-wrap-foot"): print("FOOT:",txt(x))
