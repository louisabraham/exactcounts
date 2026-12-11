m="Chi-square test or Fisher exact test was used for data analysis of qualitative variables and mean values were compared using independent T-test."
q=m+" | * The used statistical test: Chi-square test"
QUOTES={f"random_pmc-289-{i}":(q,"methods|table footnote") for i in range(1,7)}
D=dict(method_reported="asymptotic",exact_stat="chisq",method_quote=q,method_quote_location="methods|table footnote",data_source="exact",notes="rows: ART (n=61) / natural conception (n=61); table footnote: Chi-square test")
NEW=[dict(D,test_reported="chi-square, problem solving (normal, delay) by group, Table III",counts=[[24,37],[40,21]],reported_p="0.004"),
     dict(D,test_reported="chi-square, personal social skills (normal, delay) by group, Table III",counts=[[52,9],[48,13]],reported_p="0.35"),
     dict(D,test_reported="chi-square, communication (normal, delay) by group, Table III",counts=[[61,0],[60,1]],reported_p="0.31")]
UNCAP=(6,9,"Table III: problem solving, personal social skills, communication")
