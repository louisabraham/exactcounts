import json
Q="Comparisons were made using the χ2 test for categorical data and Mann-Whitney test for continuous data."
base=dict(field="paediatric intensive care (biomarkers)",doi="10.1136/bmjresp-2025-003630",citation="Wong et al. 2026",journal="BMJ Open Respir Res",year="2026",software_reported="not stated",method_reported="asymptotic",exact_stat="chisq",test_family="contingency_2xk",method_quote=Q,method_quote_location="methods")
rows=[]
for name,a,na,b,p in [("infant <1 year",21,92,39,"0.096"),("male",51,92,72,"0.373"),("comorbidities",55,92,68,"0.808"),("cardiovascular dysfunction",53,84,64,"0.234"),("multiorgan dysfunction",56,92,23,"<0.001"),("ICU mortality",16,92,13,"0.192")]:
    r=dict(base); r.update(test_reported=f"Chi-square test, {name}, PARDS vs non-PARDS critical illness (2x2)",counts=[[a,na-a],[b,117-b]],reported_p=p,data_source=f"rebuilt: PARDS denominator {na} from the percentage",reconstruction_note=f"PARDS group n=93, but {a} ({a/na*100:.1f}%) fits a denominator of {na}; non-PARDS: 117 minus yes",notes="rows: PARDS / non-PARDS (n=117); columns: yes / no"+("; results text prints 56/93 (60.9%), but 56/93 = 60.2%" if a==56 else "")); rows.append(r)
for i,r in enumerate(rows,1): r["id"]=f"random_pmc-b47-{i}"
json.dump(rows,open("work/w4/json/r47.json","w"),ensure_ascii=False,indent=0)
