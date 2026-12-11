q="Categorical values were analyzed via Pearson's chi-square analysis and continuous variables were analyzed via independent Student’s t-test."
QUOTES={f"random_pmc-241-{i}":(q,"methods") for i in range(1,7)}
A,B=255854,92
t2=[("coagulopathy",2041,2,"0.138"),("cerebrovascular disease",340,3,"0.001"),("type 2 diabetes mellitus",7207,3,"0.797"),("hypertension",648,1,"0.112"),
("alcohol use disorder",355,0,"0.721"),("liver disease",992,2,"0.006"),("peripheral vascular disease",44,0,"0.900"),("atrial fibrillation",169,4,"0.001"),
("hypothyroidism",11828,2,"0.263"),("HIV",76,0,"0.869"),("coronary artery disease",172,2,"0.001"),("pulmonary hypertension",496,1,"0.052"),
("tobacco use disorder",207,0,"0.785"),("obstructive sleep apnea",1434,5,"0.001"),("gestational diabetes mellitus",30164,15,"0.179"),
("cocaine use disorder",870,1,"0.219"),("opioid use disorder",2247,2,"0.183"),("obesity",49613,16,"0.628")]
t3=[("in-hospital mortality",43,1,"0.001"),("cardiac arrest",93,11,"0.001"),("permanent pacemaker",214,6,"0.001"),("eclampsia",746,0,"0.604"),
("HELLP syndrome",10982,5,"0.588"),("shock after delivery",250,4,"0.001"),("postpartum hemorrhage",18646,17,"0.001"),("right heart catheterization",23,2,"0.001"),
("left heart catheterization",24,4,"0.001"),("cardiogenic shock",26,3,"0.001"),("mechanical ventilation",274,4,"0.001"),("NSTEMI",48,2,"0.001")]
NEW=[]
for tab,lst in [("table 2",t2),("table 3",t3)]:
    for name,a,b,p in lst:
        fl=p=="0.001"
        NEW.append(dict(method_reported="asymptotic",exact_stat="chisq",test_reported=f"Pearson chi-square, pre-eclampsia patients without VT (n=255,854) vs with VT (n=92), {name} (yes / no)",
          counts=[[a,A-a],[b,B-b]],reported_p="<=0.001" if fl else p,data_source=f"{tab}, derived",
          reconstruction_note="'no' column derived: without VT n=255,854 (sum of Table 1 disposition rows) and with VT n=92, minus 'yes'",
          notes="rows: without VT / with VT."+(" Printed 0.001; the paper prints 0.001 for every smaller p (floor value), read as an upper limit, as in the old rows." if fl else ""),
          method_quote=q,method_quote_location="methods"))
UNCAP=(6,36,"Table 2: 18 more comorbidities; Table 3: 12 count outcomes")
NOTE="Printed p = 0.001 is a floor value in this paper (no smaller p is printed). New rows use '<=0.001' as the old rows."
