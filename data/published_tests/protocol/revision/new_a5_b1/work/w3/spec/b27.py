M="Categorical variables are presented as frequencies and percentages, and comparisons were performed via the chi‐square test or Fisher's exact test when expected cell frequencies were < 5."
F="The Kruskal–Wallis test was applied for comparisons among the four groups."
BASE=dict(field="medicine (hepatology, obstetrics)",doi="10.1111/liv.70471",citation="Yang et al. 2026",journal="Liver Int",year="2026",test_family="contingency_2xk",software_reported="not stated",method_reported="unspecified",exact_stat="chisq",method_quote=M+"|"+F,method_quote_location="methods|table footnote")
n=[3415,110,90,191]
C="columns: non-SLD (n=3415), T1-SLD (110), T3-SLD (90), T1+T3-SLD (191)"
X="; the table footnote names the Kruskal-Wallis test for all rows, the methods name chi-square or Fisher for categorical variables"
R=[]
def b(v,y,p,tab):
    R.append(dict(test_reported=f"Chi-square or Fisher exact test (Kruskal-Wallis in the footnote), {v}, 4 SLD groups (2x4)",counts=[y,[a-b for a,b in zip(n,y)]],reported_p=p,data_source=f"{tab}, derived: n minus yes",notes=f"rows: {v} yes / no (derived); "+C+X))
R.append(dict(test_reported="Chi-square or Fisher exact test (Kruskal-Wallis in the footnote), educational level < college vs >= college, 4 SLD groups (2x4)",counts=[[671,25,14,62],[2744,85,76,129]],reported_p="< 0.001",data_source="table 1, exact",notes="rows: < college / >= college; "+C+X))
b("chronic hypertension",[37,7,2,19],"< 0.001","table 1")
b("type 2 diabetes mellitus",[35,11,0,16],"< 0.001","table 1")
R.append(dict(test_family="contingency_rxc",test_reported="Chi-square or Fisher exact test (Kruskal-Wallis in the footnote), gestational weight gain (insufficient, normal, excessive), 4 SLD groups (4x3)",counts=[[391,1542,1482],[32,31,47],[6,23,61],[36,60,95]],reported_p="< 0.001",data_source="table 2, exact",notes="rows: non-SLD, T1-SLD, T3-SLD, T1+T3-SLD; columns: insufficient, normal, excessive"+X))
for v,y,p in [("caesarean section",[1367,70,47,124],"< 0.001"),("adverse pregnancy outcomes",[1474,70,50,133],"< 0.001"),("gestational diabetes mellitus",[630,44,17,76],"< 0.001"),("pregnancy-associated hypertension",[168,9,12,31],"< 0.001"),("preterm birth",[65,5,2,11],"0.003"),("small-for-gestational age",[472,19,15,26],"0.607"),("large-for-gestational age",[250,16,7,36],"< 0.001"),("postpartum haemorrhage",[206,3,10,9],"0.077")]:
    b(v,y,p,"table 2")
