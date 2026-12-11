q="The baseline characteristics across the 3 LV size categories were statistically compared using the Kruskal–Wallis test for continuous variables and the chi‐square test for categorical variables."
QUOTES={f"random_pmc-297-{i}":(q,"methods") for i in range(1,7)}
N=[33991,4305,1067]
rows=[("history of stroke",[608,128,246],"0.009","; the stroke row repeats the heart failure counts (Overall 230 does not fit); the p column may be shifted by one row (see old row 6)"),
("history of heart failure",[608,128,246],"<0.001",""),
("history of atrial fibrillation",[902,130,57],"<0.001",""),("history of hypertension",[9534,1749,317],"<0.001","; Overall cell 7464 does not equal the sum of groups (11600)"),
("history of diabetes",[1541,496,48],"<0.001","; Overall cell 1005 does not equal the sum of groups (2085)"),
("antihypertensive medication",[6754,1248,242],"<0.001",""),("antiplatelet medication",[2698,442,110],"<0.001",""),
("lipid lowering medication",[6123,1253,183],"<0.001",""),("beta blocker",[1682,217,93],"<0.001",""),("diuretics",[1046,241,41],"<0.001","")]
NEW=[]
for name,a,p,e in rows:
    if name=="history of heart failure": e=""
    NEW.append(dict(method_reported="asymptotic",exact_stat="chisq",test_reported=f"chi-square, {name} (yes/no) across LV size groups",counts=[a,[N[i]-a[i] for i in range(3)]],
        reported_p=p,data_source="Table 1, derived (group size minus count)",notes="columns: normal / small / large LV"+e,method_quote=q,method_quote_location="methods"))
UNCAP=(6,16,"Table 1: 10 more categorical variables (stroke row repeats heart failure counts)")
NOTE="Table 1: the stroke row repeats the heart failure counts; several Overall cells do not fit the group counts. Counts copied as printed."
