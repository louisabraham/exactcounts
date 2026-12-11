Q="Fisher’s exact test was used to determine association between categorical variables and the Mann–Whitney U test (Wilcoxon rank-sum test) for continuous variables."
QUOTES={f"random_pmc-344-{j}":(Q,"methods") for j in range(1,7)}
G={1:("SLE pregnancies without SGA (n = 16) vs with SGA infant (n = 12)",16,12),2:("SLE pregnancies without SGA (n = 16) vs with SGA infant (n = 12)",16,12),3:("SLE pregnancies with SGA infant (n = 12) vs non-SLE pregnancies with SGA infant (n = 36)",12,36)}
def r(t,v,c,p,ds=None,rn="",note=""):
    g,n1,n2=G[t]
    if isinstance(c,tuple):
        a,b=c; c=[[a,n1-a],[b,n2-b]]; ds=ds or f"table {t}, derived: no = group n minus yes"; rn=rn or f"no = group n ({n1}, {n2}) minus yes"
        note=("columns: yes, no. "+note).strip()
    return dict(test_family="contingency_2xk",test_reported=f"Fisher exact (methods), {g}, {v}",method_reported="exact",exact_stat="prob",counts=c,reported_p=p,data_source=ds or f"table {t}, exact",reconstruction_note=rn,notes=note,method_quote=Q,method_quote_location="methods")
T1=[("anticoagulation during pregnancy",3,3,"1.00"),("any steroid use during pregnancy",6,6,"0.7"),("SLE flare",3,4,"0.42"),("low C3/C4 during delivery admission",4,5,"0.66"),("abnormal dsDNA during delivery admission",2,5,"0.15"),("UPCR > 0.5 during delivery admission",5,6,"0.52"),("moderate-high titre SSA/SSB positive",5,7,"0.25"),("APLA-positive",3,3,"1.00"),("APS",2,2,"1.00"),("primigravida",3,5,"0.23")]
T1b=[("preeclampsia",6,9,"0.07"),("preterm birth (<37 WOG)",8,7,"0.72"),("early to moderate preterm birth (<34 weeks)",0,3,"0.07"),("NICU admission",8,7,"0.72")]
T2=[("small placenta (<10th percentile for GA)",9,12,"0.01")]
T2b=[("UC abnormalities",1,1,"1.00"),("maternal vascular malperfusion (MVM)",8,10,"0.11"),("accelerated villous maturation",7,5,"1.00"),("placental disc infarct",1,6,"0.02"),("decidual vasculopathy",11,4,"0.13"),("haematoma (retroplacental/marginal)",1,2,"0.56"),("any FVM",4,4,"0.69"),("pure FVM",1,0,"1.00"),("villitis of unknown aetiology (VUE)",2,3,"0.62"),("acute chorioamnionitis (ACA)",4,4,"0.69"),("chorioamnionitis/subchorionitis/chorionitis",4,4,"0.69"),("fetal vasculitis",2,1,"1.00"),("evidence of foetal stress",11,9,"0.66"),("normoblastemia",11,8,"1.00"),("meconium staining",1,1,"1.00")]
T2c=[("increased perivillous fibrin",0,7,"0.001"),("chorangiosis",4,0,"0.11"),("intervillous thrombosis",5,1,"0.20"),("villous oedema",1,0,"1.00")]
T3a=[("chronic hypertension",5,8,"0.26"),("preeclampsia",9,27,"1.00"),("PTB (<37 WOG)",7,28,"0.26"),("early PTB (<32 WOG)",3,15,"0.48"),("NICU admission",7,28,"0.26"),("small placenta (<10th percentile for GA)",12,29,"0.49")]
T3b=[("umbilical cord abnormalities",1,1,"0.44"),("maternal vascular malperfusion (MVM)",10,23,"0.29")]
T3c=[("placental disc infarct",6,18,"1.00"),("decidual vasculopathy",4,19,"0.32"),("haematoma (retroplacental/marginal)",2,2,"0.26"),("any FVM",4,14,"1.00"),("pure FVM",0,5,"0.31"),("villitis of unknown aetiology (VUE)",3,6,"0.67"),("acute chorioamnionitis (ACA)",4,13,"1.00"),("chorioamnionitis/subchorionitis/chorionitis",3,13,"0.73"),("fetal vasculitis",1,5,"1.00"),("evidence of foetal stress",9,26,"1.00"),("normoblastemia",8,25,"1.00"),("meconium staining",1,2,"1.00"),("other placental processes",8,14,"0.11"),("increased perivillous fibrin",7,8,"0.03"),("chorangiosis",0,2,"1.00"),("intervillous thrombosis",1,4,"1.00"),("villous oedema",0,1,"1.00")]
NEW=[r(1,v,(a,b),p) for v,a,b,p in T1]
NEW.append(r(1,"mode of delivery vaginal / C/S",[[10,6],[2,10]],"0.02",note="columns: vaginal, C/S"))
NEW+=[r(1,v,(a,b),p) for v,a,b,p in T1b]
NEW+=[r(2,v,(a,b),p) for v,a,b,p in T2]
NEW.append(r(2,"UC insertion central-eccentric / marginal",[[15,1],[11,1]],"1.00",note="columns: central/eccentric, marginal. SGA marginal printed 1 (6.25); 1/12 is 8.33%"))
NEW+=[r(2,v,(a,b),p) for v,a,b,p in T2b]
NEW.append(r(2,"other placental processes",(12,9),"1.00",note="no-SGA printed 12 (57.14); 12/16 is 75%"))
NEW+=[r(2,v,(a,b),p) for v,a,b,p in T2c]
NEW.append(r(3,"mode of delivery vaginal / caesarean",[[2,10],[15,21]],"0.17",note="columns: vaginal, caesarean"))
NEW.append(r(3,"diabetes mellitus no / type 1 or 2 / gestational",[[12,0,0],[26,5,5]],"0.35",note="columns: no DM, type 1 or 2 DM, gestational"))
NEW+=[r(3,v,(a,b),p) for v,a,b,p in T3a]
NEW.append(r(3,"UC insertion central-eccentric / marginal-velamentous / avulsed-fragmented-disrupted",[[11,1,0],[24,8,4]],"0.34",note="columns: central/eccentric, marginal or velamentous, avulsed/fragmented/disrupted"))
NEW+=[r(3,v,(a,b),p) for v,a,b,p in T3b]
NEW.append(r(3,"accelerated villous maturation",[[5,7],[25,11]],"0.10",ds="rebuilt: a printed cell is a typo (it disagrees with its percentage); counts from the percentage",rn="non-SLE printed '35 (69.44)'; 35/36 is 97.2%; 69.44% of 36 is 25 (unique)",note="columns: yes, no"))
NEW+=[r(3,v,(a,b),p) for v,a,b,p in T3c]
