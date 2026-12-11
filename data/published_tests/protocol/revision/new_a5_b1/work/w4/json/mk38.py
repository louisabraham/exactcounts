import json
Q="To assess significant differences in baseline patient characteristics among CTPs, either the Mann–Whitney U test or Fisher’s exact test was applied."
base=dict(field="paediatric rheumatology (chronic nonbacterial osteomyelitis)",doi="10.3390/children13101410",citation="Özaslan et al. 2026",journal="Children (Basel)",year="2026",software_reported="SPSS 32",method_reported="exact",exact_stat="prob",test_family="contingency_2xk",method_quote=Q,method_quote_location="methods")
rows=[]
for name,a,b,p,ds,cols in [("sex (female, male)",[36,46],[31,52],"0.391","table 4, exact","female / male"),("active spinal lesion",[11,71],[23,60],"0.020","table 4, derived: n minus yes","yes / no (derived)")]:
    r=dict(base); r.update(test_reported=f"Fisher's exact test, {name}, csDMARD only vs switched to TNFi (2x2)",counts=[a,b],reported_p=p,data_source=ds,notes=f"rows: csDMARD (n=82) / TNFi (n=83); columns: {cols}"); rows.append(r)
for i,r in enumerate(rows,1): r["id"]=f"random_pmc-b38-{i}"
json.dump(rows,open("work/w4/json/r38.json","w"),ensure_ascii=False,indent=0)
