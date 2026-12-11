Q="To find the association between knowledge, attitude, practice, and the selected variables, Pearson’s Chi-square test (or Fisher’s exact test) was applied and P < 0.05 was considered statistically significant."
BASE=dict(field="public health (biomedical waste, KAP survey)",doi="10.4103/jehp.jehp_1884_23",citation="Thapa et al. 2024",journal="J Educ Health Promot",year="2024",software_reported="SPSS 27",method_reported="asymptotic",exact_stat="chisq",method_quote=Q+"|Statistical test χ 2",method_quote_location="methods|table header")
PAPER=dict(rank="831",pmcid="PMC11657893",status="counts",n_tests_on_counts="33",n_with_counts="31",note="Tables 1, 3, 5 (knowledge, attitude, practice by variables, n=50); chi-square statistic printed per row; Table 5 attitude and type-of-job rows incomplete, not recorded")
T={1:("knowledge","inadequate / adequate knowledge"),3:("attitude","unfavorable / favorable attitude"),5:("practice","poor / good practice")}
data=[
(1,"age group (20-30, 30.1-40, >40)","20-30 / 30.1-40 / >40",[[6,5,6],[16,11,6]],"1.867","0.393"),
(1,"gender","male / female",[[4,7],[2,9]],"0.318","0.318"),
(1,"religion","Hindu / Buddhist / Christian",[[11,5,1],[21,9,3]],"0.165","0.921"),
(1,"education level","masters / graduate / diploma and below",[[1,2,14],[1,15,17]],"5.695","0.049"),
(1,"marital status","unmarried / married",[[5,12],[12,21]],"0.242","0.623"),
(1,"type of job","regular / contractual",[[10,7],[21,12]],"0.110","0.740"),
(1,"occupation","doctor / nurse / sanitary worker / other",[[1,5,2,9],[10,14,1,8]],"7.686","0.048"),
(1,"work experience","<10 / 10-20 / >20 years",[[11,4,2],[19,9,5]],"0.247","0.884"),
(1,"trained in BMWM","yes / no",[[6,11],[19,14]],"2.228","0.136"),
(1,"attitude score","unfavorable / favorable",[[8,9],[8,25]],"2.684","0.101"),
(1,"practice score","poor / good",[[10,7],[10,23]],"3.803","0.043"),
(3,"age group (20-30, 30-40, >40)","20-30 / 30-40 / >40",[[5,8,3],[17,8,9]],"3.522","0.172"),
(3,"gender","male / female",[[6,10],[10,24]],"0.327","0.567"),
(3,"religion","Hindu / Buddhist / Christian",[[10,5,1],[22,9,3]],"0.187","0.911"),
(3,"education level","masters / graduate / diploma and below",[[1,3,12],[1,14,19]],"2.549","0.280"),
(3,"marital status","unmarried / married",[[4,12],[13,21]],"0.849","0.357"),
(3,"type of job","regular / contractual",[[10,6],[21,13]],"0.002","0.960"),
(3,"occupation","doctor / nurse / sanitary worker / other",[[3,3,0,10],[8,16,3,7]],"7.686","0.024"),
(3,"work experience","<10 / 10-20 / >20 years",[[9,5,2],[21,8,5]],"0.342","0.843"),
(3,"trained in BMWM","yes / no",[[8,8],[17,17]],"0.000","1.000"),
(3,"knowledge score","inadequate / adequate",[[8,8],[9,25]],"2.684","0.101"),
(3,"practice score","poor / good",[[6,10],[14,20]],"0.061","0.804"),
(5,"age group (20-30, 30-40, >40)","20-30 / 30-40 / >40",[[10,7,3],[12,9,9]],"1.491","0.474"),
(5,"gender","male / female",[[6,10],[10,24]],"0.327","0.567"),
(5,"religion","Hindu / Buddhist / Christian",[[10,10,0],[22,4,4]],"10.314","0.001"),
(5,"education level","masters / graduate / diploma and below",[[2,7,11],[0,10,20]],"3.273","0.195"),
(5,"marital status","unmarried / married",[[4,12],[13,21]],"0.849","0.357"),
(5,"occupation","doctor / nurse / sanitary worker / other",[[7,3,0,10],[4,16,3,7]],"11.711","0.008"),
(5,"work experience","<10 / 10-20 / >20 years",[[16,2,2],[14,11,5]],"5.885","0.049"),
(5,"trained in BMWM","yes / no",[[5,15],[20,10]],"8.333","0.004"),
(5,"knowledge score","inadequate / adequate",[[10,10],[7,23]],"3.803","0.050"),
]
ROWS=[]
for t,v,cols,c,s,p in data:
    k=len(c[0]); out,o=T[t]
    ROWS.append(dict(test_family="contingency_2xk",test_reported=f"Pearson chi-square test, {v} by {out} (2x{k})",counts=c,reported_statistic=f"X2={s}",reported_p=p,data_source=f"table {t}, exact",notes=f"rows: {o}; columns: {cols}; leading zeros printed (06 = 6)"))
