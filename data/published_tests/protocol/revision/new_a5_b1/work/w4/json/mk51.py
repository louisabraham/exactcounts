import json
Q="Differences in continuous variables were analyzed using the Student t-test or analysis of variance, while categorical variables were compared using the chi-square test or the Fisher exact test."
base=dict(field="medicine (kidney transplantation)",doi="10.4285/ctr.25.0035",citation="Ryu et al. 2026",journal="Clin Transplant Res",year="2026",software_reported="not stated",method_reported="unspecified",exact_stat="chisq",test_family="contingency_2xk",method_quote=Q,method_quote_location="methods")
rows=[]
def b(name,l,d,p,N=(885,195),ds="table 1, derived: n minus yes",note=""):
    r=dict(base); r.update(test_reported=f"Chi-square test or Fisher exact test, {name}, LDKT vs DDKT (2x2)",counts=[[l,N[0]-l],[d,N[1]-d]],reported_p=p,data_source=ds,notes=f"rows: LDKT (n={N[0]}) / DDKT (n={N[1]}); columns: yes / no (derived)"+note); rows.append(r)
def k(name,l,d,p,cols,note=""):
    r=dict(base); r.update(test_reported=f"Chi-square test or Fisher exact test, {name}, LDKT vs DDKT (2x{len(l)})",counts=[l,d],reported_p=p,data_source="table 1, exact ('-' read as 0)",notes=f"rows: LDKT / DDKT; columns: {cols}"+note); rows.append(r)
b("male sex",543,131,"0.129")
k("education attainment",[3,43,78,299,454],[0,10,24,83,78],"0.037","illiteracy, elementary, middle, high school, college or more","; LDKT sums to 877 of 885")
b("diabetes mellitus",233,40,"0.091")
b("hypertension",805,183,"0.191")
b("coronary artery disease",49,13,"0.665")
b("cerebrovascular disease",33,6,"0.659")
b("congestive heart failure",14,2,"0.750",note="; DDKT 2 printed with 1.3%, which does not fit n=195")
k("primary kidney disease",[190,189,283,3,49,8,1,44,118],[26,48,50,0,7,1,0,8,55],"<0.001","diabetes, hypertension, GN, tubulointerstitial, PKD, genetic, obstructive, others, unknown")
k("dialysis before transplantation",[557,88,221],[148,45,1],"<0.001","hemodialysis, peritoneal dialysis, preemptive","; sums 866 and 194")
R=("rebuilt: denominators 882 and 194 from the percentages","the printed percentages fit 882 (LDKT) and 194 (DDKT), not the group n 885 and 195 (e.g. 824/882 = 93.42%, 181/194 = 93.3%); no = denominator minus yes")
def rb(name,l,d,p):
    r=dict(base); r.update(test_reported=f"Chi-square test or Fisher exact test, {name}, LDKT vs DDKT (2x2)",counts=[[l,882-l],[d,194-d]],reported_p=p,data_source=R[0],reconstruction_note=R[1],notes="rows: LDKT (n=882 with data) / DDKT (n=194); columns: yes / no"); rows.append(r)
rb("desensitization",282,5,"<0.001")
b("HLA-incompatible KT",68,1,"<0.001")
k("number of HLA mismatches (0-6)",[55,69,144,227,106,137,106],[16,3,16,45,53,29,28],"0.001","0, 1, 2, 3, 4, 5, 6 mismatches","; sums 844 and 190")
b("donor-specific antibody",68,1,"<0.001",note="; LDKT 68 printed with 7.2%, which does not fit n=885")
b("PRA >=50%",91,14,"0.186")
rb("tacrolimus at discharge",824,181,"0.949")
rb("cyclosporine at discharge",51,10,"0.732")
rb("mycophenolate mofetil at discharge",467,93,"0.206")
rb("mycophenolic acid at discharge",260,86,"<0.001")
rb("steroid at discharge",877,192,"0.616")
for i,r in enumerate(rows,1): r["id"]=f"random_pmc-b51-{i}"
json.dump(rows,open("work/w4/json/r51.json","w"),ensure_ascii=False,indent=0)
print(len(rows))
