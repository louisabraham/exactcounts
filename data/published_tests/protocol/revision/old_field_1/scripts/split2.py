# move k = 2 tests (2x2 tables, 2-cell GOF) of the audits genetics, ecology, medicine to extra_k2_rows.csv
import csv,json,sys,os
d=sys.argv[1]
fn=os.path.join(d,'new_rows.csv'); ex=os.path.join(d,'extra_k2_rows.csv')
R=list(csv.DictReader(open(fn))); hdr=list(R[0].keys())
E=list(csv.DictReader(open(ex))) if os.path.exists(ex) else []
keep=[];
for r in R:
    k=None
    if r['counts']:
        c=json.loads(r['counts']); k=len(c[0]) if isinstance(c[0],list) else len(c)
    if r['audit'] in ('genetics','ecology','medicine') and k==2: E.append(r)
    else: keep.append(r)
for f,rows in ((fn,keep),(ex,E)):
    w=csv.DictWriter(open(f,'w',newline=''),fieldnames=hdr); w.writeheader(); w.writerows(rows)
print(len(keep),len(E))
