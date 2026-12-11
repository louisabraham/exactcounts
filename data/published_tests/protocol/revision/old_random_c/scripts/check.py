# usage: python3 -I check.py PARTDIR [CSVDIR LO HI]  -> token check of new rows, quote check of new rows and quotes.csv
import csv,json,re,sys,glob,os
part=sys.argv[1]
csvdir=sys.argv[2] if len(sys.argv)>2 else part
lo,hi=(int(sys.argv[3]),int(sys.argv[4])) if len(sys.argv)>4 else (201,300)
src=os.path.join(part,"src")
inputs=os.path.join(part,"..","..","..","inputs","random_pmc.csv")
old={x["id"]:x for x in csv.DictReader(open(inputs))}
from xml.etree import ElementTree as ET
cache={}
def text(rank):
    if rank in cache: return cache[rank]
    fs=glob.glob(os.path.join(src,f"{rank}_*.xml"))
    a=b="";
    for f in fs:
        t=ET.parse(f).getroot()
        a+=" "+" ".join("".join(t.itertext()).split())
        b+=" "+" ".join(" ".join(t.itertext()).split())
    def norm(s):
        s=s.replace(" "," ").replace(" "," ").replace(" "," ")
        return " ".join(s.split())
    cache[rank]=(norm(a),norm(b)); return cache[rank]
def nq(s): return " ".join(s.replace(" "," ").replace(" "," ").replace(" "," ").split())
def rank_of(i): return re.match(r"random_pmc-(\d+)-",i).group(1)
def quote_ok(q,rank):
    if q.strip()=="none": return True,""
    a,b=text(rank); bad=[]
    for part_ in q.split(" | "):
        for frag in part_.split("..."):
            frag=nq(frag).strip(" .;,")
            if len(frag)<3: continue
            if frag not in a and frag not in b and frag.lower() not in a.lower() and frag.lower() not in b.lower(): bad.append(frag[:80])
    return not bad,bad
def tokens(s):
    return re.findall(r"\d+(?:\.\d+)?",s)
nfail=0
fn=os.path.join(csvdir,"new_rows.csv")
if os.path.exists(fn):
    rows=list(csv.DictReader(open(fn)))
    ids=set()
    for x in rows:
        i=x["id"]
        if i in ids or i in old: print("DUP ID",i); nfail+=1
        ids.add(i)
        r=rank_of(i); a,b=text(r)
        al=a+" "+b
        alc=re.sub(r"(?<=\d),(?=\d{3})","",al)
        if x.get("counts"):
            try: c=json.loads(x["counts"])
            except Exception as e: print("BAD JSON",i); nfail+=1; continue
            flat=[]
            def fl(v):
                if isinstance(v,list): [fl(u) for u in v]
                else: flat.append(v)
            fl(c)
            ds=x["data_source"].lower()
            if not ("derived" in ds or "rebuilt" in ds):
                miss=[v for v in flat if not re.search(r"(?<![\d.])%s(?![\d])"%re.escape(str(v)),alc)]
                if miss: print("COUNT MISSING",i,miss); nfail+=1
        p=x["reported_p"].strip()
        if p:
            core=re.sub(r"^[<>=≤≥\s]+","",p)
            core=core.replace(" ","")
            if core and re.search(r"\d",core) and core not in al.replace(" ","") and core.lstrip("0") not in al.replace(" ",""):
                print("P MISSING",i,p); nfail+=1
        ok,bad=quote_ok(x.get("method_quote",""),r)
        if not ok: print("QUOTE MISSING",i,bad); nfail+=1
        if not x.get("method_quote"): print("NO QUOTE",i); nfail+=1
fq=os.path.join(csvdir,"quotes.csv")
if os.path.exists(fq):
    qs=list(csv.DictReader(open(fq)))
    seen=set()
    for x in qs:
        if x["id"] not in old: print("QUOTE ID NOT OLD",x["id"]); nfail+=1
        if x["id"] in seen: print("DUP QUOTE",x["id"]); nfail+=1
        seen.add(x["id"])
        ok,bad=quote_ok(x["method_quote"],rank_of(x["id"]))
        if not ok: print("QUOTE MISSING",x["id"],bad); nfail+=1
    want=[i for i in old if re.match(r"random_pmc-(\d+)-",i) and lo<=int(rank_of(i))<=hi]
    miss=[i for i in want if i not in seen]
    print("old rows without quote:",len(miss),miss[:20])
print("failures:",nfail)
