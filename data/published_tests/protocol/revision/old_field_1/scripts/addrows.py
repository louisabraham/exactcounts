# usage: python3 -I addrows.py <csv> <jsonfile>   jsonfile: list of dicts (missing keys empty; id required). Replaces rows with same id.
import csv,sys,os,json
base='/Users/louis/code/fast-multinomial/data/published_tests'
hdr=open(base+'/inputs/random_pmc.csv').readline().strip().split(',')+['method_quote','method_quote_location']
fn=sys.argv[1]; new=json.load(open(sys.argv[2]))
rows=list(csv.DictReader(open(fn))) if os.path.exists(fn) else []
ids={d['id'] for d in new}
rows=[r for r in rows if r['id'] not in ids]
old={}
for a in os.listdir(base+'/inputs'):
    if a.endswith('.csv'):
        for r in csv.DictReader(open(base+'/inputs/'+a)): old[r['id']]=r
for d in new:
    lk=d.pop('_like',None)
    if lk:
        for k in ('audit','field','doi','citation','journal','year','software_reported'):
            d.setdefault(k,old[lk][k])
    for k,v in (('in_paper','true'),('alternative','two-sided'),('alpha','0.05'),('counts_public','true')): d.setdefault(k,v)
    for k in d:
        if k not in hdr: sys.exit('bad key '+k)
    for k in ('counts','null_probs','power_params','test_params'):
        if isinstance(d.get(k),(list,dict)): d[k]=json.dumps(d[k])
    rows.append({k:('true' if d.get(k) is True else 'false' if d.get(k) is False else str(d.get(k,''))) for k in hdr})
w=csv.DictWriter(open(fn,'w',newline=''),fieldnames=hdr); w.writeheader(); w.writerows(rows)
print(len(rows))
