import json
D=json.load(open("/Users/louis/code/fast-multinomial/data/published_tests/protocol/revision/new_a5_b1/work/w1/tools/t837.json"))
F1="P-values comparing (1) dentists’ COVID-19 test status (no test, negative or positive) and (2) dentists with a COVID-19-related clinical phenotype vs not, are from (#) Mann-Whitney U test, (*) Kruskal-Wallis or Fisher’s exact test when not specified."
F2="P-values comparing (1) dentists’ COVID-19 test status (no test, negative or positive) and (2) dentists with a COVID-19-related clinical phenotype vs not, are from Fisher’s exact test."
BASE=dict(field="dentistry (COVID-19 epidemiology, survey)",doi="10.1371/journal.pone.0246586",citation="Jungo et al. 2021",journal="PLoS One",year="2021",software_reported="not stated",method_reported="exact",exact_stat="prob",test_family="contingency_2xk")
PAPER=dict(rank="837",pmcid="PMC7877573",status="counts",note="Tables 1-2: each binary row tested twice by Fisher exact test (3 test-status groups; phenotype vs not); all recorded")
lab={(0,13):"other comorbidity",(0,25):"other specialty",(0,29):"public transportation before lockdown",(0,30):"public transportation after lockdown",(0,34):"other change of family environment",(1,"Unknown",0):"unknown private contact",(1,"Unknown",1):"unknown professional exposure"}
sec1={**{i:"comorbidity" for i in range(4,13)},**{i:"specialty" for i in range(14,25)},**{i:"change of family environment" for i in range(31,34)},**{i:"change of work environment" for i in range(35,42)}}
N={"Table 1":((3973,120,79),(3546,626)),"Table 2":((921,99,77),(471,626))}
ROWS=[]
unk=0
t1=[d for d in D if d["table"]=="Table 1"]; t2=[d for d in D if d["table"]=="Table 2"]
def name(ti,i,d):
    if ti==0:
        if (0,i) in lab: return lab[(0,i)]
        s=sec1.get(i)
        return f"{s}: {d['name']}" if s else d["name"]
    return d["name"]
items=[]
for i,d in enumerate(t1): items.append((0,i,d))
items_t2=[]
for i,d in enumerate(t2): items_t2.append((1,i,d))
def rows_for(ti,i,d,nm):
    tab="table 1" if ti==0 else "table 2"
    (a,b,c),(e,f)=N[d["table"]]
    v=list(d["v"]); note=""
    if ti==0 and d["name"]=="≥ 1 child":
        v=[v[0],v[2],v[1],v[3],v[4],v[5]]; note="; printed cells of no-test and negative groups are swapped (44 (36.7) under no test, 1780 (44.8) under negative); recorded in the order that fits the group sizes"
    q=F1 if ti==0 else F2
    pop="all dentists" if ti==0 else "symptomatic dentists"
    r1=dict(test_reported=f"Fisher's exact test, {nm}, by COVID-19 test status (no test, negative, positive) ({pop}) (2x3)",counts=[[v[1],v[2],v[3]],[a-v[1],b-v[2],c-v[3]]],reported_p=d["p1"],data_source=f"{tab}, derived: n minus yes",notes=f"rows: yes / no (derived); columns: no test (n={a}) / negative (n={b}) / positive (n={c})"+note,method_quote=q,method_quote_location="table footnote")
    r2=dict(test_reported=f"Fisher's exact test, {nm}, no COVID-19-related clinical phenotype vs phenotype ({pop}) (2x2)",counts=[[v[4],e-v[4]],[v[5],f-v[5]]],reported_p=d["p2"],data_source=f"{tab}, derived: n minus yes",notes=f"rows: no phenotype (n={e}) / phenotype (n={f}); columns: yes / no (derived)",method_quote=q,method_quote_location="table footnote")
    return [r1,r2]
for ti,i,d in items:
    ROWS+=rows_for(ti,i,d,name(ti,i,d))
# COVID phenotype by test status (Table 1, p-value (1) only) and test status by phenotype (p-value (2) only)
ROWS.append(dict(test_reported="Fisher's exact test, COVID-19-related clinical phenotype, by COVID-19 test status (no test, negative, positive) (2x3)",counts=[[501,57,68],[3973-501,120-57,79-68]],reported_p="<0.001",data_source="table 1, derived: n minus yes",notes="rows: phenotype yes / no (derived); columns: no test (n=3973) / negative (n=120) / positive (n=79)",method_quote=F1,method_quote_location="table footnote"))
uc=0
for ti,i,d in items_t2:
    nm=d["name"]
    if nm=="Unknown":
        nm=lab[(1,"Unknown",uc)]; uc+=1
    elif nm in ("Spouse","Child","Maid","Medical appointment","During public transportation","During travel"): nm="private contact: "+nm
    elif nm in ("Coworker","Assistant","Secretary","Dental procedures"): nm="professional exposure: "+nm
    elif i>=24: nm="PPE: "+nm
    else: nm="symptom: "+nm
    ROWS+=rows_for(ti,i,d,nm)
PAPER["n_tests_on_counts"]=str(len(ROWS)); PAPER["n_with_counts"]=str(len(ROWS))
