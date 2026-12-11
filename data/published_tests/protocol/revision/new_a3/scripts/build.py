# builds new_rows.csv and papers.csv from scripts/data.py
import csv,json,sys,os,collections
sys.path.insert(0,os.path.dirname(__file__))
base=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
pt=os.path.abspath(os.path.join(base,"../../.."))
HDR=open(os.path.join(pt,"inputs/random_pmc.csv")).readline().strip().split(",")+["method_quote","method_quote_location"]
sample={int(r['rank']):r for r in csv.DictReader(open(os.path.join(pt,"protocol/random_pmc/sample.csv")))}
meta={int(k):v for k,v in json.load(open(os.path.join(base,"meta.json"))).items()}
import data
rows=[]; cnt=collections.Counter()
for e in data.ROWS:
    rk=e['rank']; s=sample[rk]; P=data.PAPERS[rk]
    sz=e.get('counts_public')=='false'
    cnt[(rk,sz)]+=1
    nid=f"random_pmc-{rk}-s{cnt[(rk,sz)]}" if sz else f"random_pmc-{rk}-{cnt[(rk,sz)]}"
    m=meta.get(rk,{})
    cit=P.get('citation') or (f"{m['surname']} et al. {s['year']}" if m.get('nauth',2)>2 else (f"{m['surname']} {s['year']}"))
    r=dict.fromkeys(HDR,"")
    r.update(id=nid,audit="random_pmc",field=P['field'],doi=s['doi'].lower(),citation=cit,
             journal=s['journal'],year=s['year'],software_reported=P.get('software','not stated'),in_paper="true",
             alternative="two-sided",alpha="0.05",counts_public="true",
             method_quote=P.get('quote',''),method_quote_location=P.get('qloc',''))
    for k,v in e.items():
        if k=='rank': continue
        if k=='counts' and not isinstance(v,str): v=json.dumps(v)
        r[k]=v
    if r['counts_public']=="false":
        r["alternative"]=""; r["alpha"]=""
    fam=r['test_family']
    if not r['exact_stat'] and r['counts_public']=="true":
        tr=r['test_reported'].lower()
        if r['method_reported']=='exact' and fam.startswith('contingency'): r['exact_stat']='prob'
        elif r['method_reported']=='asymptotic' and fam.startswith(('contingency','gof')): r['exact_stat']='chisq'
        elif fam=='rank_ties': r['exact_stat']='mwu'
    rows.append(r)
with open(os.path.join(base,"new_rows.csv"),"w",newline="") as f:
    w=csv.DictWriter(f,HDR); w.writeheader(); w.writerows(rows)
PH=open(os.path.join(pt,"protocol/random_pmc/papers.csv")).readline().strip().split(",")+["stratum"]
with open(os.path.join(base,"papers.csv"),"w",newline="") as f:
    w=csv.DictWriter(f,PH); w.writeheader()
    for rk in sorted(data.PAPERS):
        s=sample[rk]; P=data.PAPERS[rk]
        w.writerow(dict(rank=rk,pmcid=s['pmcid'],doi=s['doi'].lower(),year=s['year'],journal=s['journal'],field=P['field'],
            status=P['status'],n_tests_on_counts=P.get('ntests',''),n_with_counts=P.get('nwith',''),n_recorded=cnt[(rk,False)]+cnt[(rk,True)],note=P.get('note',''),stratum="A"))
print(len(rows),"rows;",len(data.PAPERS),"papers")
