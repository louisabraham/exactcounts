m="The Student’s t-test and Mann-Whitney U test (nonparametric statistical analyses) were used to compare continuous variables between cases and controls, and the χ2 test and Fisher Exact test for discrete variables."
q1=m+" | *t-test, χ2 test, Mann-Whitney U test."
qc=m+" | *χ2 test."
QUOTES={f"random_pmc-236-{i}":(q1,"methods|table footnote") for i in range(1,7)}
D=dict(method_reported="asymptotic",exact_stat="chisq")
def yn(name,a,na,b,nb,p,tab,q,extra=""):
    return dict(D,test_reported=f"chi-square, cases vs controls, {name} (yes / no)",counts=[[a,na-a],[b,nb-b]],reported_p=p,data_source=f"{tab}, derived (no = N minus yes)",notes=f"rows: case (n={na}) / control (n={nb}); columns: yes / no{extra}",method_quote=q,method_quote_location="methods|table footnote")
NEW=[yn("animals in the home",26,124,82,362,"NS","table 1",q1,"; footnote b: 1 missing value for cases, so n = 124 (percent 20.8 uses 125)"),
     yn("carpets in the home",60,124,126,362,"0.005","table 1",q1,"; footnote b: 1 missing value for cases, so n = 124 (percent 48.0 uses 125)"),
     yn("family history of atopy, close relative",73,125,189,362,"NS","table 1",q1),
     yn("family history of atopy, first degree relative",62,125,166,362,"NS","table 1",q1)]
t2={"simple wheezing":[(24,70,46,181,"NS"),(44,123,88,358,"0.012"),(32,124,54,350,"0.008"),(27,120,58,333,"NS"),(18,113,44,321,"NS"),(80,120,174,354,"0.001")],
    "recurrent wheezing":[(29,70,22,182,"<0.001"),(36,123,55,358,"0.001"),(23,124,44,350,"NS"),(18,120,31,333,"NS"),(14,113,31,321,"NS"),(35,75,95,347,"0.001")],
    "severe wheezing":[(25,70,18,181,"<0.001"),(33,123,47,358,"0.001"),(22,124,43,350,"NS"),(16,120,22,333,"0.021"),(9,113,28,321,"NS"),(29,77,83,350,"0.010")],
    "total wheezing":[(42,70,63,181,"<0.001"),(66,123,126,358,"<0.001"),(47,124,91,350,"0.009"),(39,120,80,333,"0.047"),(26,113,66,321,"NS"),(50,70,186,342,"0.006")]}
per=["year 2","year 3","year 4","year 5","year 6","years 2-6"]
for w,lst in t2.items():
    for pp,(a,na,b,nb,p) in zip(per,lst):
        NEW.append(dict(D,test_reported=f"chi-square, cases vs controls, {w}, {pp}",counts=[[a,na-a],[b,nb-b]],reported_p=p,data_source="table 2, derived (no = N minus n, n/N printed)",notes=f"rows: case / control; columns: wheezing / no wheezing",method_quote=qc,method_quote_location="methods|table footnote"))
for w,a,b,p in [("simple wheezing",10,19,"0.018"),("recurrent wheezing",8,7,"0.002"),("severe wheezing",6,6,"0.018")]:
    NEW.append(dict(D,test_reported=f"chi-square, cases vs controls with FEV1 Z-score in [-2; -1], {w}",counts=[[a,11-a],[b,37-b]],reported_p=p,data_source="table 4, derived (no = n minus yes)",notes="rows: case (n=11) / control (n=37); columns: yes / no; small expected counts, but the footnote names only the chi-square test",method_quote=qc,method_quote_location="methods|table footnote"))
for w,a,b,p in [("outpatient care",105,240,"<0.001"),("emergency care",78,122,"<0.001"),("hospital admission",12,23,"NS"),("bronchodilators",78,153,"<0.001"),("leukotriene antagonists",20,23,"0.002"),("inhaled steroids",33,58,"0.009"),("antibiotics",47,97,"0.016"),("oral steroids",23,39,"0.023")]:
    NEW.append(yn(w+" through 6 years",a,125,b,362,p,"table 5",qc))
UNCAP=(6,45,"Table 1: 4 more; Table 2: 24 wheezing tests (4 types x 6 periods); Table 4: 3; Table 5: 8")
NOTE="Table 1, animals and carpets: footnote b gives 1 missing value for cases; n = 124 used, but the printed percentages use 125. Table 4: small groups (11 and 37), the footnote names only the chi-square test. Methods: 'Fisher Exact test unilaterally' is never assigned to a row."
