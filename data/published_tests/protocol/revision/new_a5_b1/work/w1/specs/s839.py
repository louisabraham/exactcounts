BASE=dict(field="medicine (gynaecology, premenstrual symptoms)",doi="10.1155/2016/6943852",citation="Kumari et al. 2016",journal="Scientifica (Cairo)",year="2016",software_reported="not stated",method_reported="asymptotic",exact_stat="chisq",test_family="contingency_2xk",method_quote="For assessing level of significance chi square tests were applied.",method_quote_location="methods")
PAPER=dict(rank="839",pmcid="PMC4884805",status="counts",n_tests_on_counts="50",n_with_counts="30",note="Table 3: 10 symptoms x 5 sociodemographic variables; age and education columns give only p (20 tests without counts, no sizes rows because the paper has counts)")
S=[("backache",[15,77,13],"0.001",[90,15],"0.000",[70,35],"0.176"),
("joint and muscle pain",[11,51,9],"0.004",[51,20],"0.695",[50,21],"0.914"),
("irritability",[12,42,12],"0.020",[55,11],"0.014",[36,30],"0.000"),
("feeling very lazy and lethargic",[12,36,12],"0.603",[45,15],"0.708",[47,13],"0.071"),
("fatiguability",[11,35,11],"0.362",[44,13],"0.404",[46,11],"0.025"),
("losing temper easily",[9,35,9],"0.006",[45,9],"0.038",[30,24],"0.003"),
("stomachache",[11,30,9],"0.391",[38,12],"0.601",[32,18],"0.257"),
("increased micturition",[9,28,7],"0.048",[33,11],"0.762",[30,14],"0.754"),
("breast ache",[9,26,7],"0.661",[29,13],"0.461",[28,14],"0.578"),
("poor efficiency",[6,28,6],"0.002",[35,5],"0.018",[34,6],"0.015")]
ROWS=[]
for nm,o,po,f,pf,m,pm in S:
    ROWS.append(dict(test_reported=f"Chi-square test, {nm}, by occupation (student, nursing staff, ward attendant) (2x3)",counts=[o,[33-o[0],87-o[1],30-o[2]]],reported_p=po,data_source="table 3, derived: n minus yes",notes="rows: symptom yes / no (derived); columns: student (n=33) / nursing staff (n=87) / ward attendant (n=30); leading zeros printed"))
    ROWS.append(dict(test_reported=f"Chi-square test, {nm}, nuclear vs joint family (2x2)",counts=[[f[0],110-f[0]],[f[1],40-f[1]]],reported_p=pf,data_source="table 3, derived: n minus yes",notes="rows: nuclear (n=110) / joint (n=40); columns: symptom yes / no (derived)"))
    ROWS.append(dict(test_reported=f"Chi-square test, {nm}, married vs unmarried (2x2)",counts=[[m[0],105-m[0]],[m[1],45-m[1]]],reported_p=pm,data_source="table 3, derived: n minus yes",notes="rows: married (n=105) / unmarried (n=45); columns: symptom yes / no (derived)"))
