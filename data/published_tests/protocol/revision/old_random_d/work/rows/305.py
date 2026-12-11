Q="For categorical variables, a comparative analysis for detecting significant differences between groups was carried out using the chi-square test or Fisher’s exact test."
QUOTES={f"random_pmc-305-{j}":(Q,"methods") for j in range(1,7)}
# Table 4 rows (name, acute AE-free yes, AE yes, p acute, ICU non-AE yes, AE yes, p ICU); group n: acute 7258/1237, ICU 1886/1587
T=[("chronic disease",4112,995,"< 0.001",994,963,"< 0.001"),
("uncontrolled pain",1342,329,"< 0.001",356,439,"< 0.001"),
("extreme weight",584,136,"< 0.001",173,207,"< 0.001"),
("position impairment",518,227,"< 0.001",107,211,"< 0.001"),
("urinary or faecal incontinence",595,257,"< 0.001",80,120,"< 0.001"),
("anatomical and functional disorders",293,103,"< 0.001",60,98,"< 0.001"),
("communication disorders",136,56,"< 0.001",20,66,"< 0.001"),
("vascular fragility",99,34,"< 0.001",23,26,"0.30"),
("immunosuppression",None,None,"0.26",11,10,"0.86"),
("involuntary movements",34,11,"0.064",3,9,"0.056"),
("high risk of haemorrhage",26,6,"0.50",8,6,"0.83"),
("fear/anxiety",502,103,"0.075",133,118,"0.66"),
("impaired adaptation",507,98,"0.24",125,114,"0.52"),
("aggressive behaviour",20,4,"0.77",3,6,"0.22"),
("mental status impairments",1136,550,"< 0.001",274,465,"< 0.001"),
("agitation",69,34,"< 0.001",9,15,"0.10"),
("impaired cognitive functions",28,11,"0.019",3,3,"0.83"),
("language barriers",154,19,"0.18",54,37,"0.33")]
NEW=[]
for name,a,b,pa,c,d,pc in T:
    for ward,x,y,p,n1,n2 in (("acute wards",a,b,pa,7258,1237),("ICU",c,d,pc,1886,1587)):
        if x is None: continue
        NEW.append(dict(test_family="contingency_2xk",method_reported="unspecified",
          test_reported=f"chi-square or Fisher exact (not stated per row), {name} (yes/no), non-AE vs AE patients, {ward}",
          counts=[[x,n1-x],[y,n2-y]],reported_p=p,data_source="table 4, derived: no = group n minus yes",
          reconstruction_note=f"no = group n ({n1}, {n2}) minus yes",notes="rows: non-AE, AE; columns: yes, no",method_quote=Q,method_quote_location="methods"))
UNC_NOTE="Table 4: immunosuppression in acute wards has no counts (only p = 0.26); not recorded"
