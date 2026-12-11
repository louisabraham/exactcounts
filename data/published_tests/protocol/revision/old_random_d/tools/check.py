# token check: counts / reported_p / method_quote of rows against the JATS full text
# usage: python3 -I check.py <base_dir> <csv> ...
import csv,json,re,sys,os,unicodedata
from xml.etree import ElementTree as ET
base=sys.argv[1]
pm={}
for l in open(os.path.join(base,"work/pmcids.txt")):
    r,i,s=l.split(); pm[r]=i
cache={}
def norm(s):
    s=unicodedata.normalize("NFKC",s)
    s=s.replace(" "," ").replace(" "," ").replace(" "," ")
    return " ".join(s.split())
def text(rank):
    if rank in cache: return cache[rank]
    t=ET.parse(os.path.join(base,"src",pm[rank]+".xml")).getroot()
    a=norm(" ".join(t.itertext())); b=norm("".join(t.itertext()))
    toks=set(re.findall(r"\d+(?:[.,]\d+)?",a))
    toks|={x.replace(",","") for x in re.findall(r"\d{1,3}(?:,\d{3})+",a)}
    toks|={x.replace(" ","") for x in re.findall(r"\d{1,3}(?: \d{3})+",a)}
    nums=set()
    for x in toks:
        nums.add(x); 
    cache[rank]=(a,b,toks); return cache[rank]
def qnorm(s):
    s=norm(s)
    for a,b in (("–","-"),("—","-"),("−","-"),("‘","'"),("’","'"),("“",'"'),("”",'"')): s=s.replace(a,b)
    return s
bad=0
for fn in sys.argv[2:]:
    for row in csv.DictReader(open(fn)):
        rid=row["id"]; rank=rid.split("-")[1]
        a,b,toks=text(rank)
        out=[]
        q=row.get("method_quote","")
        if q and q!="none":
            for part in q.split("|"):
                part=part.strip()
                for seg in part.split("..."):
                    seg=seg.strip()
                    if not seg: continue
                    if qnorm(seg) not in qnorm(a) and qnorm(seg) not in qnorm(b) and qnorm(seg).replace(" ","") not in qnorm(b).replace(" ",""):
                        out.append("QUOTE not found: "+seg[:80])
        if "counts" in row and row.get("counts"):
            c=json.loads(row["counts"])
            flat=[]
            def fl(x):
                if isinstance(x,list):
                    for y in x: fl(y)
                else: flat.append(x)
            fl(c)
            miss=[v for v in flat if str(v) not in toks]
            if miss: out.append(f"COUNTS missing {miss} ({row.get('data_source','')[:40]})")
        p=row.get("reported_p","")
        if p and "counts" in row:
            m=re.findall(r"\d*\.?\d+(?:[eE]-?\d+)?",p)
            for v in m:
                if v not in a and v.lstrip("0") not in a: out.append("P not found "+p)
        st=row.get("reported_statistic","")
        if st:
            for v in re.findall(r"\d+\.\d+",st):
                if v not in a: out.append("STAT not found "+st)
        if out:
            bad+=1; print(rid,"; ".join(out))
print("rows with problems:",bad)
