import re,sys,json
from xml.etree import ElementTree as ET
t=ET.parse(sys.argv[1]).getroot()
def txt(e): return " ".join("".join(e.itertext()).split())
out=[]
for tw in t.iter("table-wrap"):
    lab=txt(tw.find("label"))
    if lab not in ("Table 1","Table 2"): continue
    sec=""
    for tr in tw.iter("tr"):
        c=[txt(x) for x in tr]
        if len(c)<9: continue
        m=[re.match(r"^(\d+) \(([\d.]+)\)$",x) for x in c[1:8] if x!=c[5] or True]
        vals=[re.match(r"^(\d+) \(([\d.]+)\)$",c[i]) for i in (1,2,3,4,6,7)]
        if not all(vals):
            if c[1] and not c[2]: sec=c[0]
            continue
        v=[int(x.group(1)) for x in vals]
        out.append(dict(table=lab,name=c[0],v=v,p1=c[5],p2=c[8],chk=(v[0]-sum(v[1:4]),v[0]-v[4]-v[5])))
for o in out: print(o)
json.dump(out,open("tools/t837.json","w"))
