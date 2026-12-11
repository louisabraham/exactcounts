Q="The intergroup comparison of clinicopathologic variables was performed using the chi-square test for categorical covariates and analysis of variance for numerical covariates."
QUOTES={f"random_pmc-347-{j}":(Q,"methods") for j in range(1,7)}
# variable: (label, levels [(name, AC, ASC, SqCC)], p overall, ASC vs AC, ASC vs SqCC, AC vs SqCC)
V=[("race white/black/other",[("White",12539,137,4296),("Black",366,8,1609),("Other",343,7,722)],"<0.001","0.049","<0.001","<0.001"),
("pathological grade I/II/III/IV/unknown",[("I",716,0,323),("II",4443,20,2687),("III",5582,100,2242),("IV",141,2,36),("Unknown",2366,30,1339)],"<0.001","<0.001","<0.001","<0.001"),
("summary stage localized/regional/distant",[("L",2888,16,1335),("R",4675,48,2806),("D",5685,88,2486)],"<0.001","<0.001","<0.001","<0.001"),
("AJCC stage I/II/III/IV",[("I",2651,13,1055),("II",2149,22,1523),("III",3538,44,2208),("IV",4910,73,1841)],"<0.001","0.002","<0.001","<0.001"),
("T stage T1/T2/T3/T4",[("T1",3639,30,1689),("T2",1456,14,747),("T3",4852,57,2336),("T4",3301,51,1855)],"<0.001","0.042","0.226","<0.001"),
("LN metastasis no/yes",[("No",5283,42,2711),("Yes",7965,110,3916)],"0.003","0.002","0.001","0.162"),
("M stage M0/M1",[("M0",8338,79,4786),("M1",4910,73,1841)],"<0.001","0.005","<0.001","<0.001"),
("primary site cervical-upper/thoracic-middle/abdominal-lower/overlapping",[("C",152,3,1425),("T",1130,39,2898),("A",11400,95,1947),("O",566,15,357)],"<0.001","<0.001","<0.001","<0.001")]
NEW=[]
def r(v,fam,c,p,note=""):
    return dict(test_family=fam,test_reported=f"chi-square (methods), SEER esophageal cancer, {v}",method_reported="asymptotic",exact_stat="chisq",counts=c,reported_p=p,data_source="table 1, exact",notes=note,method_quote=Q,method_quote_location="methods")
for k,(v,L,p0,p1,p2,p3) in enumerate(V):
    if k>0:
        NEW.append(r(v+", AC vs ASC vs SqCC","contingency_rxc" if len(L)>2 else "contingency_2xk",[[a,b,c] for _,a,b,c in L],p0,"rows: levels; columns: AC, ASC, SqCC"+("; the unknown grade is a column of the printed table and is kept" if "unknown" in v else "")))
        NEW.append(r(v+", pairwise ASC vs AC","contingency_2xk",[[b for _,a,b,c in L],[a for _,a,b,c in L]],p1))
    NEW.append(r(v+", pairwise ASC vs SqCC","contingency_2xk",[[b for _,a,b,c in L],[c for _,a,b,c in L]],p2))
    NEW.append(r(v+", pairwise AC vs SqCC","contingency_2xk",[[a for _,a,b,c in L],[c for _,a,b,c in L]],p3))
