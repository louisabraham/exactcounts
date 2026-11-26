import sys
from xml.etree import ElementTree as ET
f=sys.argv[1]; filt=sys.argv[2].lower() if len(sys.argv)>2 else ""
t=ET.parse(f).getroot()
for tw in t.iter("table-wrap"):
    cap=" ".join("".join(tw.find("caption").itertext()).split()) if tw.find("caption") is not None else ""
    lab=tw.find("label"); lab="".join(lab.itertext()) if lab is not None else ""
    if filt and filt not in (cap+lab).lower(): continue
    print("=== ",lab,cap[:300])
    for tr in tw.iter("tr"):
        print(" | ".join(" ".join("".join(c.itertext()).split()) for c in tr))
