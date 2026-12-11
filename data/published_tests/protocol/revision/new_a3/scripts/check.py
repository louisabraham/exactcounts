import csv,json,re,glob,sys
from xml.etree import ElementTree as ET
src={};SRC2={}
for f in glob.glob("src/*.xml"):
    rk=int(f.split("/")[-1][:3]); t=ET.parse(f).getroot()
    s=" ".join(" ".join(t.itertext()).split()); src[rk]=s; SRC2[rk]=" ".join("".join(t.itertext()).split())
def nums(s):
    out=set()
    for s2 in (s, re.sub(r"(?<=\d),(?=\d{3}\b)","",s), re.sub(r"(?<=\d)[,  ](?=\d{3}\b)","",s)):
        out|=set(re.findall(r"\d+(?:\.\d+)?",s2))|set(re.findall(r"\d+",s2))
    return out
NUM={k:nums(v) for k,v in src.items()}
def norm(s): return " ".join(s.split())
rows=list(csv.DictReader(open("new_rows.csv")))
fails=[];qf=[]
for r in rows:
    rk=int(r['id'].split('-')[1]); T=src[rk]; N=NUM[rk]
    if r['counts']:
        c=json.loads(r['counts']); flat=c if isinstance(c[0],int) else [x for y in c for x in y]
        miss=sorted({str(x) for x in flat if str(x) not in N})
        if miss: fails.append((r['id'],'counts',miss,r['data_source']))
    p=r['reported_p']
    if p:
        m=re.findall(r"\d*\.?\d+",p)
        pm=[x for x in m if x not in T]
        if pm: fails.append((r['id'],'p',p,r['data_source']))
    for q in r['method_quote'].split('|'):
        q=norm(q)
        if q and q!='none' and q not in T and q not in SRC2[rk]:
            if q.replace(" ","") in SRC2[rk].replace(" ",""): continue
            qf.append((r['id'],q[:90]))
for f in fails: print("TOKEN",*f)
for f in qf: print("QUOTE",*f)
print(len(rows),"rows",len(fails),"token fails",len(qf),"quote fails")
