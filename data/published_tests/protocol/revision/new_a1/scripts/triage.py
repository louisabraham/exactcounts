import re,sys,csv,os
from xml.etree import ElementTree as ET
src=sys.argv[1]; rows=[r for r in csv.DictReader(open(sys.argv[2])) if int(sys.argv[3])<=int(r['rank'])<=int(sys.argv[4])]
pat=re.compile(r"(chi[- ]?squ|χ ?2|χ2|fisher|mann[- ]whitney|wilcoxon|kruskal|kolmogorov|smirnov|goodness[- ]of[- ]fit|g[- ]test|exact test|hardy|mcnemar|cochran|monte carlo)",re.I)
def tx(e): return " ".join(" ".join(e.itertext()).split())
for r in rows:
    f=os.path.join(src,r['pmcid']+'.xml')
    if not os.path.exists(f): print(r['rank'],r['pmcid'],"MISSING"); continue
    t=ET.parse(f).getroot()
    art=t.find(".//article"); at=(art if art is not None else t).get("article-type")
    nt=len(list(t.iter("table-wrap"))); nimg=sum(1 for tw in t.iter("table-wrap") if tw.find(".//table") is None)
    body=t.find(".//body"); blen=len(tx(body)) if body is not None else 0
    print("#####",r['rank'],r['pmcid'],at,"tables",nt,"img",nimg,"bodylen",blen,"|",r['title'][:90])
    s=tx(t); seen=0
    for m in pat.finditer(s):
        seen+=1
    print("   mentions:",seen)
    k=0
    for sen in re.split(r"(?<=[.;])\s+",s):
        if pat.search(sen) and k<5: print("   -",sen[:260]); k+=1
