import csv,json,re,sys,glob
from xml.etree import ElementTree as ET
BASE="/Users/louis/code/fast-multinomial/data/published_tests"; OUT=BASE+"/protocol/revision/new_a1"
samp={r['doi']:r for r in csv.DictReader(open(BASE+"/protocol/random_pmc/sample.csv"))}
rank2p={r['rank']:r['pmcid'] for r in csv.DictReader(open(BASE+"/protocol/random_pmc/sample.csv"))}
rows=list(csv.DictReader(open(OUT+"/new_rows.csv")))
cache={}
def texts(pmc):
    if pmc not in cache:
        t=ET.parse(OUT+"/src/"+pmc+".xml").getroot()
        A=" ".join(" ".join(t.itertext()).split()); B=" ".join("".join(t.itertext()).split())
        cache[pmc]=(A,B)
    return cache[pmc]
fix=0; qfail=[]; tfail=[]; pfail=[]
def nows(s): return re.sub(r"\s+","",s)
for r in rows:
    rank=r['id'].split('-')[1]; pmc=rank2p[rank]; A,B=texts(pmc)
    # quotes
    if r['method_quote'] and r['method_quote']!='none':
        parts=r['method_quote'].split('|'); newparts=[]
        for q in parts:
            qn=" ".join(q.split())
            if qn in B: newparts.append(qn); continue
            # whitespace-insensitive search in B, map back
            Bn=nows(B); qq=nows(qn); i=Bn.find(qq)
            if i<0:
                An=nows(A); 
                qfail.append((r['id'],q[:80])); newparts.append(qn); continue
            # map index in Bn to B
            idx=[k for k,c in enumerate(B) if not c.isspace()]
            st=idx[i]; en=idx[i+len(qq)-1]+1
            newparts.append(B[st:en]); fix+=1
        r['method_quote']="|".join(newparts)
    # counts tokens
    if r['counts']:
        c=json.loads(r['counts']); flat=[x for row in (c if isinstance(c[0],list) else [c]) for x in row]
        toks=set(re.findall(r"\d+",re.sub(r"(?<=\d)[, ](?=\d{3}\b)","",A)))|set(re.findall(r"\d+",A))
        miss=[x for x in flat if str(x) not in toks]
        if miss: tfail.append((r['id'],r['data_source'][:40],miss))
    p=r['reported_p']
    if p:
        pn=re.sub(r"\s+","",p)
        if pn not in nows(A) and pn not in nows(B): pfail.append((r['id'],p))
with open(OUT+"/new_rows.csv","w",newline="") as f:
    w=csv.DictWriter(f,list(rows[0].keys())); w.writeheader(); [w.writerow(x) for x in rows]
print("quote fixes",fix); print("QUOTE FAIL",len(qfail)); [print(" ",x) for x in qfail]
print("TOKEN FAIL",len(tfail)); [print(" ",x) for x in tfail]
print("P FAIL",len(pfail)); [print(" ",x) for x in pfail]
