Q="After stratifying the sample by Veteran status, chi-square tests (for categorical variables) and independent t-tests (for continuous variables) were used to compare the responses of Veterans versus non-Veterans."
BASE=dict(field="medicine (medical cannabis, veterans survey)",doi="10.1089/imr.2023.0022",citation="Valikhanova et al. 2023",journal="Integr Med Rep",year="2023",software_reported="Python 3.10",method_reported="asymptotic",exact_stat="chisq",test_family="contingency_2xk")
PAPER=dict(rank="841",pmcid="PMC10619467",status="counts",n_tests_on_counts="~45",n_with_counts="32",note="only asterisks / bold for significance; Table 2 conditions (18 tests) and Table 4 mode of administration (14 tests), men and women separately; Table 1 and other Table 4 rows not recorded (categories incomplete, no marks)")
T2=[("chronic pain",[44,12],"",[12,17],""),("headaches/migraines",[14,3],"",[6,5],""),("acute pain",[29,6],"",[6,6],""),("sleeping problems",[60,10],"",[12,12],""),("muscle spasm",[14,6],"",[6,6],""),("PTSD",[37,1],"**",[9,3],"**"),("depression",[38,3],"**",[9,6],""),("anxiety",[54,4],"***",[12,10],""),("arthritis",[37,6],"",[9,3],"***")]
T4=[("oil",[36,16],"",[7,16],""),("edible",[49,2],"***",[10,6],"**"),("tincture",[6,1],"",[0,1],""),("smoked",[24,2],"",[2,3],""),("vaporized",[35,7],"",[4,4],""),("topical",[9,2],"",[2,1],"")]
F="The bold values represent all the values that are significantly different.Data are presented as n (%) or mean (median). ** p < 0.01, ***p < 0.001."
def pp(s): return {"":("n.s. (no asterisk)","false"),"**":("<0.01",""),"***":("<0.001","")}[s]
ROWS=[]
def add(nm,m,sm,f,sf,tab):
    for sex,v,s,(a,b) in (("men",m,sm,(75,22)),("women",f,sf,(15,24))):
        p,rs=pp(s)
        ROWS.append(dict(test_reported=f"Chi-square test, {nm}, veterans vs non-veterans ({sex}) (2x2)",counts=[[v[0],a-v[0]],[v[1],b-v[1]]],reported_p=p,reported_significant=rs,data_source=f"{tab}, derived: n minus yes",notes=f"rows: veterans (N={a}) / non-veterans (N={b}); columns: yes / no (derived); significance only by asterisks and bold",method_quote=Q+"|"+F,method_quote_location="methods|table footnote"))
for x in T2: add("medical cannabis use for "+x[0],x[1],x[2],x[3],x[4],"table 2")
for x in T4: add("mode of administration "+x[0],x[1],x[2],x[3],x[4],"table 4")
