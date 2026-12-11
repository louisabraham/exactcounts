m="Categorical variables (sex, medical history, smoking, drinking, personal history, SCD-plus features, and SCD-I domains) are described as percentages; the chi-squared (χ2) test was employed to assess differences between groups."
q1=m+" | cThe p value was calculated using Chi-square."
qf="∗The p value was calculated using Fisher's Exact Test."
QUOTES={f"random_pmc-271-{i}":(q1,"methods|table footnote") for i in range(1,7)}
C=dict(method_reported="asymptotic",exact_stat="chisq")
F=dict(method_reported="exact",exact_stat="prob",method_quote=qf,method_quote_location="table footnote")
def yn(name,a,na,b,nb,x,p,tab,q,loc,base=C):
    d=dict(base,test_reported=("Fisher's exact test" if base is F else "Pearson chi-square")+f", convenience vs population sample: {name}",counts=[[a,na-a],[b,nb-b]],
        reported_p=p,data_source=f"{tab}, derived (no = n minus yes)",notes=f"rows: convenience sample (n={na}) / population sample (n={nb}); columns: yes / no")
    if x: d["reported_statistic"]=f"X2={x}"
    if base is C: d.update(method_quote=q,method_quote_location=loc)
    return d
NEW=[yn("married",181,212,96,110,"0.216","0.642","table 1",q1,"methods|table footnote"),
 dict(C,test_reported="Pearson chi-square, convenience vs population sample: job category (mental / physical / mental+physical)",counts=[[148,30,34],[11,92,7]],reported_statistic="X2=150.082",reported_p="<0.001",data_source="table 1, exact",notes="rows: convenience sample (n=212) / population sample (n=110); columns: mental / physical / mental+physical",method_quote=q1,method_quote_location="methods|table footnote"),
 yn("family history",49,212,3,110,"22.227","<0.001","table 1",q1,"methods|table footnote")]
for name,a,b,x,p in [("decline in memory: particular concerns/worries",133,25,"46.386","<0.001"),("decline in memory: onset within 5 years",175,72,"11.843","0.001"),
                     ("decline in memory: feeling worse than peers",59,27,"0.399","0.528"),("decline in memory: medical help-seeking",16,1,"6.381","0.012")]:
    NEW.append(yn(name,a,212,b,110,x,p,"table 3",m,"methods"))
for dom,(da,db,dx,dp),subs in [("language",(65,51,"7.749","0.005"),[(35,15,"6.957","0.008"),(56,36,"4.220","0.040"),(19,20,"1.277","0.259"),(1,0,None,"1.000")]),
                               ("planning",(32,33,"9.987","0.002"),[(14,10,"1.261","0.261"),(28,21,"4.986","0.026"),(4,15,"8.529","0.003"),(1,0,None,"0.492")]),
                               ("attention",(66,30,"0.516","0.473"),[(34,11,"1.826","0.177"),(55,20,"3.352","0.067"),(12,10,"2.680","0.102"),(2,0,None,"1.000")])]:
    NEW.append(yn(f"decline in {dom}",da,212,db,110,dx,dp,"table 3",m,"methods"))
    for (a,b,x,p),item in zip(subs,["particular concerns/worries","onset within 5 years","feeling worse than peers","medical help-seeking"]):
        r=yn(f"decline in {dom}, {item}, among subjects with decline in {dom}",a,da,b,db,x,p,"table 3",m,"methods",base=F if x is None else C)
        NEW.append(r)
NEW.append(yn("decline in other domains",13,212,1,110,None,"0.059","table 3",m,"methods",base=F))
UNCAP=(6,29,"Table 1: married, job category, family history; Table 3: 20 SCD-plus and SCD-I tests (5 Fisher). Decline in memory (100% vs 100%) has no test.")
NOTE="Table 3 sub-items of each SCD-I domain use the domain counts as denominators (percentages match). Rows marked ∗ use Fisher's exact test."
