Q="differences in categorical variables were analyzed using the chi-square test for comparisons of categorical variables with large numbers and the Fisher’s exact test for comparisons of categorical variables with numbers <5."
QUOTES={f"random_pmc-332-{j}":(Q,"methods") for j in range(1,7)}
T=[("metabolic disease",11,29,7,28,"NS"),("diabetes mellitus",7,29,5,28,"NS"),("renal disease",3,29,4,28,"NS"),("neurologic disorder",0,29,3,28,"NS"),("immunosuppressive conditions",7,29,5,28,"NS"),
("pregnant (among females)",2,12,1,14,"NS"),("obesity (BMI known, age >= 20)",15,24,11,22,"NS"),("BMI >= 40 (among those with BMI data)",8,15,4,11,"NS"),
("pneumonia/ARDS",29,29,26,28,"NS"),("mechanical ventilation",27,29,27,28,"NS"),("sepsis requiring vasopressors",21,28,13,25,"NS"),("acute renal failure requiring hemodialysis",14,28,5,25,"0.023"),("ECMO",5,28,4,27,"NS"),("pulmonary embolus",1,29,0,28,"NS"),("secondary bacterial infection",7,29,7,28,"NS"),
("steroids",21,28,15,24,"NS"),("intravenous immunoglobulin (IVIG)",4,27,5,24,"NS"),("treated with peramivir and oseltamivir",28,29,28,28,"NS"),("treated with peramivir and double-dose oseltamivir",8,28,15,28,"NS"),("treated with peramivir plus two or more other antivirals",4,29,1,28,"NS")]
NEW=[]
for v,a,n1,b,n2,p in T:
    xn = (n1,n2)!=(29,28)
    NEW.append(dict(test_family="contingency_2xk",test_reported=f"chi-square, or Fisher exact for numbers < 5 (not stated per row), fatal (n = 29) vs non-fatal (n = 28) peramivir recipients, {v}",method_reported="unspecified",
      counts=[[a,n1-a],[b,n2-b]],reported_p=p,data_source="table 1, derived: no = "+("denominator (x/N printed)" if xn else "group n")+" minus yes",
      reconstruction_note=f"no = {n1} minus yes (fatal), {n2} minus yes (non-fatal)"+("; non-fatal printed '15 (54%)' without denominator; 15/28 = 54%" if "double" in v else ""),
      notes="rows: fatal, non-fatal; columns: yes, no. Table 1 is also given as an image",method_quote=Q,method_quote_location="methods"))
