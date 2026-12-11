import sys,re,json
from xml.etree import ElementTree as ET
t=ET.parse(sys.argv[1]).getroot()
def txt(e): return " ".join("".join(e.itertext()).split())
out=[]
for tw in t.iter("table-wrap"):
    lab=txt(tw.find("label")); n=int(lab.split()[1])
    if not 4<=n<=13: continue
    cap=txt(tw.find("caption")); block=None; groups=None
    for tr in tw.iter("tr"):
        c=[txt(x) for x in tr]
        if len(c)==1: block=c[0]; continue
        if c[0]=="" and len(c)>2 and c[1] and not re.match(r"\d",c[1]): groups=(c[1],c[2]); continue
        if re.fullmatch(r"20\d\d",c[0]):
            a=re.fullmatch(r"(\d+)\((\d+)\)",c[1]); b=re.fullmatch(r"(\d+)\((\d+)\)",c[2])
            out.append(dict(table=n,caption=cap,block=block,groups=groups,year=c[0],counts=[[int(a[1]),int(a[2])],[int(b[1]),int(b[2])]],stat=c[7],p=c[8]))
json.dump(out,open(sys.argv[2],"w"),indent=0,ensure_ascii=False)
print(len(out))
