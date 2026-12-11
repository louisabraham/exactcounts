# usage: python3 -I tab.py file.xml [label filter] -> tables with rows (handles rowspan/colspan crudely)
import sys
from xml.etree import ElementTree as ET
f=sys.argv[1]; filt=sys.argv[2].lower() if len(sys.argv)>2 else ""
t=ET.parse(f).getroot()
def txt(e): return " ".join("".join(e.itertext()).split())
for tw in t.iter("table-wrap"):
    cap=txt(tw.find("caption")) if tw.find("caption") is not None else ""
    lab=txt(tw.find("label")) if tw.find("label") is not None else ""
    if filt and filt not in (lab+" "+cap).lower(): continue
    print("=== ",lab,cap[:400])
    for tr in tw.iter("tr"):
        cells=[]
        for c in tr:
            s=txt(c); cs=c.get("colspan"); rs=c.get("rowspan")
            if cs and cs!="1": s+=f" <cs{cs}>"
            if rs and rs!="1": s+=f" <rs{rs}>"
            cells.append(s)
        print(" | ".join(cells))
    for fn in tw.iter("table-wrap-foot"): print("FOOT:",txt(fn))
