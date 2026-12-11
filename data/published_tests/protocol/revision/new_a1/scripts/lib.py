import csv,json,os,re
from xml.etree import ElementTree as ET
BASE="/Users/louis/code/fast-multinomial/data/published_tests"
OUT=BASE+"/protocol/revision/new_a1"
SAMPLE={r['rank']:r for r in csv.DictReader(open(BASE+"/protocol/random_pmc/sample.csv"))}
HDR=open(BASE+"/inputs/random_pmc.csv").readline().strip().split(",")+["method_quote","method_quote_location"]
ROWS=[]; PAPERS=[]; FIELD={}
def meta(rank):
    s=SAMPLE[str(rank)]
    f=OUT+"/src/"+s['pmcid']+".xml"
    cit=""
    try:
        t=ET.parse(f).getroot()
        au=t.findall(".//article-meta//contrib[@contrib-type='author']")
        sn=None
        for a in au:
            sn=a.find(".//surname")
            if sn is None: sn=a.find(".//collab")
            if sn is not None: break
        if sn is None: sn=t.find(".//surname")
        n=len(au)
        if sn is not None: cit="".join(sn.itertext()).strip()+(" et al." if n!=1 else "")+" "+s['year']
    except Exception: pass
    return s,cit
CNT={}
def R(rank,fam,test,counts,p,method,src,notes="",quote="none",qloc="",sw="not stated",stat="",es=None,sig="",alt="two-sided",alpha="0.05",null=None,rec="",tp="",rem="",ren=""):
    s,cit=meta(rank)
    CNT[rank]=CNT.get(rank,0)+1
    if es is None: es={"asymptotic":"chisq","exact":"prob","unspecified":"chisq","monte_carlo":"chisq"}[method] if fam.startswith("contingency") or fam=="gof_multinomial" else ("mwu" if fam=="rank_ties" else "")
    d=dict(id=f"random_pmc-{rank}-{CNT[rank]}",audit="random_pmc",field=FIELD.get(rank,""),doi=s['doi'],citation=cit,journal=s['journal'],year=s['year'],
      test_family=fam,test_reported=test,software_reported=sw,method_reported=method,in_paper="true",counts=json.dumps(counts) if counts is not None else "",
      null_probs=json.dumps(null) if null else "",power_params="",test_params=tp,exact_stat=es,alternative=alt,alpha=alpha,reported_statistic=stat,reported_p=p,
      reported_significant=sig,data_source=src,reconstruction_note=rec,reporting_error_manual=rem,reporting_error_note=ren,notes=notes,counts_public="true",
      k_paper="",r_paper="",n_paper="",n_tests_same_size="",why_not_exact="",data_availability="",method_quote=quote,method_quote_location=qloc)
    ROWS.append(d)
def SZ(rank,fam,test,k,r,n,method,quote="none",qloc="",sw="not stated",ntests=1,why="",avail="not stated",notes=""):
    s,cit=meta(rank)
    CNT[rank]=CNT.get(rank,0)+1
    d={h:"" for h in HDR}
    d.update(id=f"random_pmc-{rank}-{CNT[rank]}",audit="random_pmc",field=FIELD.get(rank,""),doi=s['doi'],citation=cit,journal=s['journal'],year=s['year'],
      test_family=fam,test_reported=test,software_reported=sw,method_reported=method,in_paper="true",counts_public="false",k_paper=str(k),r_paper=str(r),n_paper=str(n),
      n_tests_same_size=str(ntests),why_not_exact=why,data_availability=avail,notes=notes,method_quote=quote,method_quote_location=qloc)
    ROWS.append(d)
def P(rank,field,status,ntests,nwith,note):
    FIELD[rank]=field
    PAPERS.append((rank,field,status,ntests,nwith,note))
def write():
    with open(OUT+"/new_rows.csv","w",newline="") as f:
        w=csv.DictWriter(f,HDR); w.writeheader(); [w.writerow(r) for r in ROWS]
    ph=open(BASE+"/protocol/random_pmc/papers.csv").readline().strip().split(",")+["stratum"]
    with open(OUT+"/papers.csv","w",newline="") as f:
        w=csv.writer(f); w.writerow(ph)
        for rank,field,status,nt,nw,note in sorted(PAPERS):
            s=SAMPLE[str(rank)]
            w.writerow([rank,s['pmcid'],s['doi'],s['year'],s['journal'],field,status,nt,nw,CNT.get(rank,0),note,"A"])
