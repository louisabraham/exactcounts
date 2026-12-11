# usage: python3 -I addqs.py <csv> < tsv   (id \t quote \t loc [\t method_new \t test_new \t note]); quote "=" repeats previous quote+loc
import csv,sys,os
fn=sys.argv[1]
hdr=['id','method_quote','method_quote_location','method_reported_new','test_reported_new','note']
rows=list(csv.DictReader(open(fn))) if os.path.exists(fn) else []
prev=None; new=[]
for line in sys.stdin:
    line=line.rstrip('\n')
    if not line.strip(): continue
    a=line.split('\t')+['']*6
    if a[1]=='=': a[1],a[2]=prev
    prev=(a[1],a[2]); new.append(dict(zip(hdr,a[:6])))
ids={d['id'] for d in new}
rows=[r for r in rows if r['id'] not in ids]+new
w=csv.DictWriter(open(fn,'w',newline=''),fieldnames=hdr); w.writeheader(); w.writerows(rows)
print(len(rows))
