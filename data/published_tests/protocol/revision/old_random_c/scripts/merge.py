import csv,re,sys
def rk(i): m=re.match(r"random_pmc-(\d+)-(\d+|s\d+)",i); n=m.group(2); return (int(m.group(1)), int(n) if n.isdigit() else 1000+int(n[1:]))
def merge(name,key,out,srcs):
    rows=[];hdr=None
    for s in srcs:
        r=list(csv.DictReader(open(f"work/{s}/{name}")))
        if hdr is None: hdr=list(csv.DictReader(open(f"work/{s}/{name}")).fieldnames)
        rows+=r
    if key: rows.sort(key=lambda x:rk(x[key]))
    with open(out,"w",newline="") as f:
        w=csv.DictWriter(f,hdr); w.writeheader(); w.writerows(rows)
    print(out,len(rows))
merge("new_rows.csv","id","new_rows.csv",["main","w3"])
merge("quotes.csv","id","quotes.csv",["main","w3"])
merge("uncapped.csv",None,"papers_uncapped.csv",["main","w3"])
