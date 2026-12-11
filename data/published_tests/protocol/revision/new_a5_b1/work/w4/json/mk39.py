import json
Q="The P values for categorical variables were derived from the Pearson χ2 or the 2-sided Fisher exact test."
base=dict(field="orthopaedics (calcaneal fracture)",doi="10.1177/24730114261434237",citation="Hecht et al. 2026",journal="Foot Ankle Orthop",year="2026",software_reported="R",method_reported="unspecified",exact_stat="chisq",test_family="contingency_2xk",method_quote=Q,method_quote_location="methods")
rows=[]
for name,a,b,p,ds in [("operative treatment",[47,12],[37,5],".397","table 1, derived: n minus yes"),("smoker",[9,50],[7,35],"1.00","table 1, derived: n minus yes"),("alcohol abuse",[9,50],[6,36],"1.00","table 1, derived: n minus yes"),("Sanders classification (1-4)",[13,27,13,6],[4,14,15,9],".150","table 1, exact"),("Essex Lopresti classification (joint depression, tongue, tuber calcanei)",[45,10,4],[32,7,3],".225","table 1, exact")]:
    r=dict(base); r.update(test_reported=f"Pearson chi-square or Fisher exact test, {name}, heel-unloader vs cast (2x{len(a)})",counts=[a,b],reported_p=p,data_source=ds,notes="rows: heel-unloader (N=59) / cast (N=42); columns: "+("yes / no (derived)" if len(a)==2 else "levels")+("; printed p=.225 looks high-variance: the two distributions are almost equal (p near 1 expected)" if name.startswith("Essex") else "")); rows.append(r)
for i,r in enumerate(rows,1): r["id"]=f"random_pmc-b39-{i}"
json.dump(rows,open("work/w4/json/r39.json","w"),ensure_ascii=False,indent=0)
