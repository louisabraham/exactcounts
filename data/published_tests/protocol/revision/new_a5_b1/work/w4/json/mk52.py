import json
base=dict(field="medicine (obesity, metabolic syndrome)",doi="10.1159/000548333",citation="Liu et al. 2026",journal="Obes Facts",year="2026",software_reported="not stated",method_reported="asymptotic",exact_stat="chisq",test_family="contingency_2xk",reported_p="<0.001",data_source="table 1, derived: n minus yes",method_quote="One-way analysis of variance or chi-square tests were used to explore differences between groups.",method_quote_location="methods",notes="rows: men (n=13,968) / women (n=7,804); columns: yes / no (derived)")
rows=[]
for name,m,w in [("high BP",6536,2558),("high FPG",2063,535),("high TG",6320,2043),("low HDL-C",3021,454),("high WC",7115,1935),("MetS",4123,820)]:
    r=dict(base); r.update(test_reported=f"Chi-square test, {name}, men vs women (2x2)",counts=[[m,13968-m],[w,7804-w]]); rows.append(r)
for i,r in enumerate(rows,1): r["id"]=f"random_pmc-b52-{i}"
json.dump(rows,open("work/w4/json/r52.json","w"),ensure_ascii=False,indent=0)
