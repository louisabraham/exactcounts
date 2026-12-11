# merge work/rows/<rank>.py into new_rows.csv, quotes.csv, papers_uncapped.csv
import csv,json,os,glob,sys
B=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D=os.path.join(B,"../../..")
old=list(csv.DictReader(open(os.path.join(D,"inputs/random_pmc.csv"))))
H=list(old[0].keys())
byrank={}
for x in old:
    r=x["id"].split("-")[1]
    if r.isdigit(): byrank.setdefault(int(r),[]).append(x)
papers={int(x["rank"]):x for x in csv.DictReader(open(os.path.join(D,"protocol/random_pmc/papers.csv")))}
new=[];quotes=[];unc=[]
for f in sorted(glob.glob(os.path.join(B,"work/rows/*.py")),key=lambda p:int(os.path.basename(p)[:-3])):
    rank=int(os.path.basename(f)[:-3]); g={}
    exec(open(f).read(),g)
    olds=byrank[rank]; o=[x for x in olds if x.get("counts_public")!="false"] or olds
    o=o[0]
    oldids=[x["id"] for x in olds]
    q=g.get("QUOTES",{})
    for x in olds:
        if x["id"] not in q: print("MISSING QUOTE",x["id"])
    for i,(qq,loc,*rest) in q.items():
        assert i in oldids,i
        rest+=[""]*(3-len(rest))
        quotes.append(dict(id=i,method_quote=qq,method_quote_location=loc,method_reported_new=rest[0],test_reported_new=rest[1],note=rest[2]))
    nj=max([int(i.split("-")[2]) for i in oldids if i.split("-")[2].isdigit()] or [0])
    for k,r in enumerate(g.get("NEW",[])):
        row={h:"" for h in H}
        for h in ("audit","field","doi","citation","journal","year","software_reported","in_paper"): row[h]=o[h]
        row.update(alternative="two-sided",alpha="0.05",in_paper="true")
        row["id"]=f"random_pmc-{rank}-{nj+k+1}"
        for kk,v in r.items():
            if kk=="counts" and not isinstance(v,str): v=json.dumps(v)
            if kk=="null_probs" and not isinstance(v,str): v=json.dumps(v)
            row[kk]=v
        assert set(row)<=set(H)|{"method_quote","method_quote_location"},set(row)-set(H)
        new.append(row)
    if g.get("NEW") or g.get("UNC_NOTE"):
        p=papers[rank]
        unc.append(dict(doi=p["doi"],old_n_recorded=p["n_recorded"],new_n_recorded=str(int(p["n_recorded"])+len(g.get("NEW",[]))),note=g.get("UNC_NOTE","")))
def w(fn,rows,h):
    with open(os.path.join(B,fn),"w",newline="") as fh:
        wr=csv.DictWriter(fh,fieldnames=h); wr.writeheader(); wr.writerows(rows)
w("new_rows.csv",new,H+["method_quote","method_quote_location"])
w("quotes.csv",quotes,["id","method_quote","method_quote_location","method_reported_new","test_reported_new","note"])
w("papers_uncapped.csv",unc,["doi","old_n_recorded","new_n_recorded","note"])
print(len(new),"new rows;",len(quotes),"quotes;",len(unc),"uncapped papers")
