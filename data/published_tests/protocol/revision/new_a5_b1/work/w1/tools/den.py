import re,sys
from xml.etree import ElementTree as ET
t=ET.parse(sys.argv[1]).getroot()
Ns=eval(sys.argv[2])  # dict label->(N1,N2,...)
cols=eval(sys.argv[3]) # dict label -> list of column idx
def txt(e): return " ".join("".join(e.itertext()).split())
for tw in t.iter("table-wrap"):
    lab=txt(tw.find("label"))
    if lab not in Ns: continue
    for tr in tw.iter("tr"):
        c=[txt(x) for x in tr]
        out=[]
        ok=True
        for N,i in zip(Ns[lab],cols[lab]):
            if i>=len(c): ok=False;break
            m=re.match(r"^(\d+) \(([\d.]+)%?\)$",c[i])
            if not m: ok=False;break
            n=int(m.group(1)); p=m.group(2); dec=len(p.split(".")[1]) if "." in p else 0
            ds=[d for d in range(max(n,1),N+1) if round(100*n/d,dec)==round(float(p),dec) or abs(100*n/d-float(p))<0.5*10**-dec+1e-9]
            out.append((n,p,N if N in ds else (ds if len(ds)<=4 else f"{len(ds)} cands {ds[0]}..{ds[-1]}")))
        if ok: print(lab,"|",c[0],"|",out,"|",c[-1])
