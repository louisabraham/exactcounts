q="Categorical variables were compared using the χ2 test or Fisher’s exact test based on the sample size and expected cell frequencies."
QUOTES={f"random_pmc-239-{i}":(q,"methods") for i in range(1,7)}
N1=(450,186,139); N2=(69,57,24)
rows=[("joint pain",(89,27,22),"0.230",(15,4,5),"0.063"),("oedema",(161,19,10),"<0.001",(22,3,3),"<0.001"),
      ("proteinuria",(118,6,11),"<0.001",(10,1,1),"0.024"),("fever",(89,40,33),"0.588",(16,1,5),"0.002"),("rash",(72,42,6),"<0.001",(15,6,1),"0.059")]
NEW=[]
for name,c1,p1,c2,p2 in rows:
    for coh,c,N,p in [(1,c1,N1,p1),(2,c2,N2,p2)]:
        NEW.append(dict(method_reported="unspecified",exact_stat="",test_reported=f"chi-square or Fisher exact (not stated which), SLE vs IM vs SS, cohort {coh}, {name}",
            counts=[list(c),[N[i]-c[i] for i in range(3)]],reported_p=p,data_source="table 2, derived",notes="columns: SLE / IM / SS; rows: yes / no",method_quote=q,method_quote_location="methods"))
UNCAP=(6,16,"Table 2: 5 more variables x 2 cohorts")
