# usage: python3 build.py SPECDIR OUTDIR
# spec files <rank>.py define: NEW (list of dicts), QUOTES (dict id -> (quote, loc[, method_new, test_new, note])),
# optional DEFAULT (dict for all new rows), UNCAP (tuple old,new,note), NOTE (str)
import csv,re,sys,glob,os,json
spec,out=sys.argv[1],sys.argv[2]
inputs=os.path.join(os.path.dirname(__file__),"..","..","..","..","inputs","random_pmc.csv")
rows=list(csv.DictReader(open(inputs))); hdr=list(rows[0].keys())
byrank={}
for x in rows:
    m=re.match(r"random_pmc-(\d+)-",x["id"])
    if m: byrank.setdefault(int(m.group(1)),[]).append(x)
new=[];quotes=[];unc=[];notes=[]
for f in sorted(glob.glob(os.path.join(spec,"*.py")),key=lambda s:int(os.path.basename(s)[:-3])):
    rank=int(os.path.basename(f)[:-3]); g={}
    exec(open(f).read(),g)
    base=byrank[rank]; b0=next((x for x in base if x["counts"]),base[0])
    nxt=max(int(x["id"].split("-")[-1]) for x in base if x["id"].split("-")[-1].isdigit())
    for d in g.get("NEW",[]):
        nxt+=1
        r={k:"" for k in hdr}
        for k in ["audit","field","doi","citation","journal","year"]: r[k]=b0[k]
        r.update(dict(test_family="contingency_2xk",software_reported=b0["software_reported"] or "not stated",method_reported=b0["method_reported"],in_paper="true",exact_stat=b0["exact_stat"],alternative="two-sided",alpha="0.05"))
        r.update(g.get("DEFAULT",{})); r.update(d)
        if isinstance(r["counts"],list): r["counts"]=json.dumps(r["counts"])
        r["id"]=f"random_pmc-{rank}-{nxt}"
        assert set(r)<=set(hdr)|{"method_quote","method_quote_location"},set(r)-set(hdr)
        new.append(r)
    for i,q in g.get("QUOTES",{}).items():
        q=list(q)+[""]*(5-len(q))
        quotes.append(dict(id=i,method_quote=q[0],method_quote_location=q[1],method_reported_new=q[2],test_reported_new=q[3],note=q[4]))
    if "UNCAP" in g:
        o,n,nt=g["UNCAP"]; unc.append(dict(doi=b0["doi"],old_n_recorded=o,new_n_recorded=n,note=nt))
    if g.get("NOTE"): notes.append(f"- {rank}: {g['NOTE']}")
H=hdr+["method_quote","method_quote_location"]
with open(os.path.join(out,"new_rows.csv"),"w",newline="") as fh:
    w=csv.DictWriter(fh,H); w.writeheader(); [w.writerow({k:r.get(k,"") for k in H}) for r in new]
with open(os.path.join(out,"quotes.csv"),"w",newline="") as fh:
    w=csv.DictWriter(fh,["id","method_quote","method_quote_location","method_reported_new","test_reported_new","note"]); w.writeheader(); w.writerows(quotes)
with open(os.path.join(out,"uncapped.csv"),"w",newline="") as fh:
    w=csv.DictWriter(fh,["doi","old_n_recorded","new_n_recorded","note"]); w.writeheader(); w.writerows(unc)
open(os.path.join(out,"paper_notes.md"),"w").write("\n".join(notes)+"\n")
print(len(new),"new rows,",len(quotes),"quotes,",len(unc),"uncapped")
