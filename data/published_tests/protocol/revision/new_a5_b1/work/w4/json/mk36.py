import json
Q="No significant differences were observed in gender, BMI, tumor diameter, and central lymph node metastasis among the groups, as determined by the chi-square test, indicating that the groups were comparable (Table 1)."
base=dict(field="surgery (endoscopic thyroidectomy)",doi="10.3389/fonc.2025.1677239",citation="Qin et al. 2025",journal="Front Oncol",year="2025",software_reported="SPSS 26.0",method_reported="asymptotic",exact_stat="chisq",test_family="contingency_2xk",method_quote=Q,method_quote_location="results text",data_source="table 1, exact")
G=["BAET","TOETVA","AAET"]
V=[("sex (male, female)",[[14,36],[10,40],[9,41]],[15,35],["0.05","1.33","1.97"],["0.83","0.25","0.16"]),
("obesity BMI>=24 (yes, no)",[[22,28],[15,35],[16,34]],[24,26],["0.16","3.41","2.67"],["0.69","0.07","0.10"]),
("tumor diameter (>=1 cm, <1 cm)",[[20,30],[21,29],[16,34]],[23,27],["0.37","0.16","2.06"],["0.55","0.69","0.15"]),
("central lymph node metastasis (yes, no)",[[23,27],[22,28],[19,31]],[21,29],["0.16","0.04","0.17"],["0.69","0.84","0.68"])]
rows=[]
for name,gs,cot,xs,ps in V:
    for g,c,x,p in zip(G,gs,xs,ps):
        r=dict(base); r.update(test_reported=f"Chi-square test, {name}, {g} vs COT (2x2)",counts=[c,cot],reported_statistic=f"χ2={x}",reported_p=p,notes=f"rows: {g} (n=50) / COT (n=50); columns: levels"); rows.append(r)
for i,r in enumerate(rows,1): r["id"]=f"random_pmc-b36-{i}"
json.dump(rows,open("work/w4/json/r36.json","w"),ensure_ascii=False,indent=0)
