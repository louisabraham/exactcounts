M="Exploratory associations between clinicopathologic variables and nodal positivity were assessed using chi-square (χ²) or Fisher's exact testing with ORs and 95% CIs."
BASE=dict(field="medicine (thyroid surgery)",doi="10.7759/cureus.102284",citation="Talasila et al. 2026",journal="Cureus",year="2026",test_family="contingency_2xk",software_reported="not stated")
G="rows: CCLN+ (n=20) / CCLN- (n=30); "
Pq=M+"|Pearson chi-square tests were used to compare the overall distribution across categories."
Fq=M+"|Fisher’s exact tests with odds ratios were employed."
R=[
dict(test_reported="Pearson chi-square test, age group (5 levels), node-positive vs node-negative (2x5)",method_reported="asymptotic",exact_stat="chisq",counts=[[3,5,3,9,0],[3,11,8,5,3]],reported_statistic="χ²=6.94 (df 4)",reported_p="0.139",data_source="table 4, exact",notes=G+"columns: 10-25, 25-40, 40-55, 55-70, >70 years",method_quote=Pq,method_quote_location="methods|table header"),
dict(test_reported="Pearson chi-square test, tumour size (<1, 1-2, 2-4 cm), node-positive vs node-negative (2x3)",method_reported="asymptotic",exact_stat="chisq",counts=[[3,4,13],[9,17,4]],reported_statistic="χ²=14.39 (df 2)",reported_p="<0.001",data_source="table 4, exact",notes=G+"columns: <1, 1-2, 2-4 cm",method_quote=Pq,method_quote_location="methods|table header"),
]
for v,a,b,p in [("tumour size >2 cm",13,4,"0.000245"),("sex male",9,8,"0.229"),("lymphovascular invasion",8,5,"0.100"),("capsular invasion",17,1,"<0.001"),("multifocality",15,2,"<0.001")]:
    R.append(dict(test_reported=f"Fisher exact test, {v}, node-positive vs node-negative (2x2)",method_reported="exact",exact_stat="prob",counts=[[a,20-a],[b,30-b]],reported_p=p,data_source="table 5, derived: n minus yes",notes=G+"columns: yes / no (derived)",method_quote=Fq,method_quote_location="methods|table header"))
