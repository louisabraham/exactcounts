M="Characteristics of the PPHN groups were compared to each other (typical versus developmental) and PPHN cases to controls via t-test for continuous variables and by chi-squared analysis for categorical variables."
M2="Secondary exploratory stratified analyses comparing placental findings for each etiology of PPHN (developmental or typical) to controls included chi-squared analysis and logistic regression modeling."
H="Univariate analyses by chi-squared and univariate logistic regression."
BASE=dict(field="medicine (neonatology, placental pathology)",doi="10.1016/j.placenta.2026.06.024",citation="Tsoi et al. 2026",journal="Placenta",year="2026",test_family="contingency_2xk",software_reported="not stated",method_reported="asymptotic",exact_stat="chisq",method_quote=M,method_quote_location="methods")
R=[]
def b(name,a,na,c,nc,p,lab,src,q=M,loc="methods",extra=""):
    ds=f"{src}, derived: n minus yes"
    if extra and "rebuilt" in extra: ds=f"rebuilt: {src}, denominators from %"
    R.append(dict(test_reported=f"Chi-squared test, {name}, {lab} (2x2)",counts=[[a,na-a],[c,nc-c]],reported_p=p,data_source=ds,notes=f"rows: {lab.split(' vs ')[0]} (n={na}) / {lab.split(' vs ')[1]} (n={nc}); columns: yes / no (derived)"+extra,method_quote=q,method_quote_location=loc))
L1="PPHN vs control"; L2="developmental PPHN vs typical PPHN"
R.append(dict(test_reported="Chi-squared test, race (White, Black, Asian, multiple/other), PPHN vs control (2x4)",counts=[[17,2,8,23],[25,2,8,18]],reported_p="0.07",data_source="table 2, exact",notes="rows: PPHN (50 with race) / control (53); columns: White, Black, Asian, multiple/other; control multiple/other printed 18 (34.9%)"))
R.append(dict(test_reported="Chi-squared test, race (White, Black, Asian, multiple/other), developmental vs typical PPHN (2x4)",counts=[[12,1,6,19],[5,1,2,4]],reported_p="0.03",data_source="table 2, exact",notes="rows: developmental PPHN (38 with race) / typical PPHN (12); columns: White, Black, Asian, multiple/other"))
T2=[("chronic hypertension",3,53,3,53,"1.00",2,1,"0.65",""),
("gestational hypertension",17,53,9,53,"0.04",9,8,"< 0.01","; control printed 9 (15.1%): 9/53 = 17.0%; recorded with n = 53"),
("preeclampsia",7,53,2,50,"0.10",4,3,"0.17","; control denominator 50 rebuilt from 2 (4.0%)"),
("pregestational diabetes",2,53,1,53,"0.56",2,0,"0.44",""),
("gestational diabetes",2,53,5,53,"0.24",2,0,"0.44",""),
("BMI > 30 kg/m2",20,53,6,50,"< 0.01",17,3,"0.30","; control denominator 50 rebuilt from 6 (12.0%)"),
("substance use",2,53,0,53,"0.17",1,1,"0.35",""),
("smoking",4,53,0,53,"0.05",3,1,"0.91",""),
("IVF pregnancy",3,53,8,49,"0.08",2,1,"0.65","; control denominator 49 rebuilt from 8 (16.3%)"),
("advanced maternal age",15,53,26,53,"0.03",9,6,"0.06",""),
("no comorbidities",11,53,15,53,"0.37",9,2,"0.69",""),
("multiple pregnancy",3,53,3,53,"1.00",3,0,"0.34",""),
("oligohydramnios",6,53,1,48,"0.07",5,1,"0.71","; control denominator 48 rebuilt from 1 (2.1%)"),
("fetal growth restriction",11,53,3,50,"0.03",11,0,"0.04","; control denominator 50 rebuilt from 3 (6.0%)"),
("chorioamnionitis",9,53,6,50,"0.47",5,4,"0.09","; control denominator 50 rebuilt from 6 (12.0%)"),
("C-section delivery",24,53,21,53,"0.56",16,8,"0.09",""),
("preterm delivery (<37 wk)",6,53,2,53,"0.14",5,1,"0.71",""),
("small for gestational age",10,53,5,53,"0.16",8,2,"0.83",""),
("infant sex male",30,53,29,53,"0.85",24,6,"0.60","")]
for name,a,na,c,nc,p,d,t,p2,ex in T2:
    b(name,a,na,c,nc,p,L1,"table 2",extra=ex if "rebuilt" in ex or "printed" in ex else "")
    b(name,d,41,t,12,p2,L2,"table 2")
for name,a,c,p,d,t,p2 in [("congenital heart disease",21,0,"<0.01",None,None,None),("congenital diaphragmatic hernia",23,0,"<0.01",None,None,None),("fetal renal disease",3,0,"0.08",None,None,None),("meconium aspiration syndrome",7,3,"0.46",None,None,None),("sepsis",1,0,"0.32",0,1,"0.06"),("idiopathic PPHN",5,0,"0.02",None,None,None),("ECMO",7,0,"<0.01",5,2,"0.69"),("NICU admission",53,12,"< 0.01",None,None,None),("death",9,0,"< 0.01",7,2,"0.97")]:
    b(name,a,53,c,53,p,L1,"table 2")
    if d is not None: b(name,d,41,t,12,p2,L2,"table 2")
Q3=M+"|"+H; L3="methods|table header"
for name,a,c,p in [("fetal vascular malperfusion",16,5,"<0.01"),("maternal vascular malperfusion",18,9,"0.05"),("placental inflammation",35,20,"< 0.01"),("maternal inflammatory response",28,17,"0.03"),("fetal inflammatory response",23,3,"< 0.01"),("meconium",23,8,"< 0.01"),("chorangiosis",4,0,"0.04"),("intervillous thrombi",4,2,"0.40"),("no lesions",4,21,"< 0.01")]:
    b(name,a,53,c,53,p,L1,"table 3",Q3,L3)
Q4=M2+"|"+H
lab4="; Table 4 labels: the 'Other Findings' row is meconium, the unlabelled row is chorangiosis, the 'Meconium-Chorangiosis-Intervillous thrombi' row is intervillous thrombi (order of Table 3)"
for part,nn,L,vals in [("table 4a",41,"developmental PPHN vs control",[("fetal vascular malperfusion",12,5,"0.01"),("maternal vascular malperfusion",14,9,"0.06"),("placental inflammation",26,20,"0.01"),("maternal inflammatory response",19,17,"0.16"),("fetal inflammatory response",15,3,"< 0.01"),("meconium",14,8,"0.03"),("chorangiosis",2,0,"0.10"),("intervillous thrombi",3,2,"0.45"),("no lesions",4,21,"< 0.01")]),
("table 4b",12,"typical PPHN vs control",[("fetal vascular malperfusion",4,5,"0.03"),("maternal vascular malperfusion",4,9,"0.20"),("placental inflammation",9,20,"0.02"),("maternal inflammatory response",9,17,"< 0.01"),("fetal inflammatory response",8,3,"< 0.01"),("meconium",9,8,"< 0.01"),("chorangiosis",2,0,"< 0.01"),("intervillous thrombi",1,2,"0.50"),("no lesions",0,21,"< 0.01")])]:
    for name,a,c,p in vals:
        b(name,a,nn,c,53,p,L,part,Q4,L3,extra=lab4 if name in ("meconium","chorangiosis","intervillous thrombi") else "")
