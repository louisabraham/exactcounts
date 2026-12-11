import json
Q="Additionally, Chi-square tests and p-values were employed to determine the relationship between the variables."
base=dict(field="dentistry (paediatric, silver diamine fluoride)",doi="10.21142/2523-2754-1401-2026-272",citation="Cruz-Flores et al. 2025",journal="Rev Cient Odontol (Lima)",year="2025",software_reported="SPSS 27.0",method_reported="asymptotic",exact_stat="chisq",test_family="contingency_2xk",method_quote=Q+"|X2= Chi-square",method_quote_location="methods|table footnote")
rows=[]
T=[("1","acceptance of SDF on anterior teeth","acceptable / not acceptable",[
 ("age (18-31, 32-45, 46-60)",[19,22,2],[20,51,10],"5.777","0.056"),("sex (male, female)",[4,39],[11,70],"0.483","0.487"),("education (primary, secondary, higher)",[3,18,22],[0,31,50],"6.283","0.043*")]),
 ("2","acceptance of SDF on posterior teeth","acceptable / not acceptable",[
 ("age (18-31, 32-45, 46-60)",[17,22,3],[22,51,9],"2.521","0.284"),("sex (male, female)",[6,36],[9,73],"0.286","0.593"),("education (primary, secondary, higher)",[3,17,22],[0,32,50],"6.225","0.044*")]),
 ("3","perception of SDF on anterior teeth","favorable / unfavorable",[
 ("age (18-31, 32-45, 46-60)",[30,49,10],[9,24,2],"2.081","0.353"),("sex (male, female)",[10,79],[5,30],"0.220","0.639"),("education (primary, secondary, higher)",[3,36,50],[0,13,22],"1.442","0.486")]),
 ("4","perception of SDF on posterior teeth","favorable / unfavorable",[
 ("age (18-31, 32-45, 46-60)",[31,52,10],[8,21,2],"1.416","0.493"),("sex (male, female)",[11,82],[4,27],"0.025","0.874"),("education (primary, secondary, higher)",[3,38,52],[0,11,20],"1.466","0.480")])]
for tab,outc,lev,items in T:
    for var,a,b_,x,p in items:
        r=dict(base); r.update(test_reported=f"Chi-square test, {outc} by {var} (2x{len(a)})",counts=[a,b_],reported_statistic=f"X2={x}",reported_p=p,data_source=f"table {tab}, exact"+(" ('-' read as 0)" if 0 in b_ else ""),notes=f"rows: {lev}; columns: levels of {var.split(' (')[0]}"); rows.append(r)
for name,a,b_,x,p in [("acceptance (not acceptable / acceptable)",[81,43],[82,42],"0.000","1.000"),("perception (favorable / unfavorable)",[89,35],[93,31],"0.186","0.666")]:
    r=dict(base); r.update(test_reported=f"Chi-square test, {name}, anterior vs posterior teeth (2x2)",counts=[a,b_],reported_statistic=f"X2={x}",reported_p=p,data_source="table 5, exact",notes="rows: anterior / posterior teeth; columns: answer levels; paired data (same 124 parents), tested as independent groups"); rows.append(r)
for i,r in enumerate(rows,1): r["id"]=f"random_pmc-b48-{i}"
json.dump(rows,open("work/w4/json/r48.json","w"),ensure_ascii=False,indent=0)
print(len(rows))
