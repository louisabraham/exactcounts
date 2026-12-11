import csv, json, os
here=os.path.dirname(os.path.abspath(__file__))
inp=os.path.join(here,"../../../../../inputs/random_pmc.csv")
old={x["id"]:x for x in csv.DictReader(open(inp))}
hdr=list(next(csv.reader(open(inp))))+["method_quote","method_quote_location"]
rows=[]
def add(base,j,**kw):
    b=old[base]; r={k:"" for k in hdr}
    for k in ("audit","field","doi","citation","journal","year","software_reported","method_reported","in_paper","exact_stat","alternative","alpha"):
        r[k]=b[k]
    r["id"]=base.rsplit("-",1)[0]+"-"+str(j)
    r["counts_public"]=b.get("counts_public","")
    r.update(kw)
    if isinstance(r["counts"],list): r["counts"]=json.dumps(r["counts"])
    rows.append(r)

# ---------- 230 ----------
Q230="Categorical variables were described using the χ2-test or Fisher’s exact test."
sub=[571,209,88,249,23]
for j,(name,yes,p) in enumerate([("diabetes",[140,47,22,68,13],".01"),("dyslipidemia",[144,60,33,70,7],".19"),
        ("chronic kidney disease",[68,22,7,32,6],".18"),("hypertension",[360,129,64,146,20],".02")],start=7):
    add("random_pmc-230-1",j,test_family="contingency_2xk",
        test_reported=f"chi-square or Fisher exact (not stated which), across 5 BTC subtypes (IHCCA, HCCA, DCCA, GBCA, CCA-HCC), {name} (yes / no)",
        software_reported="SAS 9.4",counts=[yes,[n-y for n,y in zip(sub,yes)]],reported_p=p,data_source="table 1, derived",
        reconstruction_note="no = subtype N minus yes",notes="columns: IHCCA / HCCA / DCCA / GBCA / CCA-HCC. ",
        method_quote=Q230,method_quote_location="methods")
Q230b=Q230+" | †P-value compares patients who took one or more medications versus none."
tot2={"gender":([240,269],[136,128],"F / M",".04"),
 "race":([35,7,436,31],[20,6,223,15],"African American / Asian / Caucasian / other-unknown",".28"),
 "ethnicity":([11,461,37],[5,233,26],"Hispanic / non-Hispanic / unknown",".06"),
 "type of cancer":([298,79,27,97,8],[150,45,13,52,4],"IHCCA / HCCA / DCCA / GBCA / mixed CCA-HCC",".85"),
 "stage at diagnosis":([80,141,288],[39,78,147],"resectable / locally advanced / metastatic",".59"),
 "stage at first-line systemic therapy start":([132,297,80],[74,152,38],"locally advanced / metastatic / recurrent",".45")}
j=11
for name,(t,nn,lev,p) in tot2.items():
    one=[a-b for a,b in zip(t,nn)]; assert sum(one)==245 and sum(nn)==264,(name,sum(one),sum(nn))
    add("random_pmc-230-1",j,test_family="contingency_2xk",
        test_reported=f"chi-square or Fisher exact (not stated which), one or more concurrent medication vs none, {name} ({lev})",
        software_reported="SAS 9.4",counts=[one,nn],reported_p=p,data_source="table 2, derived (one or more = total minus none)",
        reconstruction_note="one or more column = Total column minus None column (the 4 drug columns overlap)",
        notes=f"rows: one or more (n=245) / none (n=264); columns: {lev}",method_quote=Q230b,method_quote_location="methods|table footnote")
    j+=1
yn={"cardiovascular disease":(187,72,"<.0001"),"diabetes":(120,26,"<.0001"),"dyslipidemia":(131,34,"<.0001"),
    "chronic kidney disease":(65,19,"<.0001"),"hypertension":(308,107,"<.0001"),
    "first-line therapy included gemcitabine":(417,209,".09"),"first-line therapy included fluoropyrimidine":(103,57,".43"),
    "first-line therapy included platinum":(393,211,".13"),"first-line therapy included immunotherapy":(34,17,".82"),
    "first-line therapy included other agent":(52,20,".04")}
for name,(t,nn,p) in yn.items():
    one=t-nn
    add("random_pmc-230-1",j,test_family="contingency_2xk",
        test_reported=f"chi-square or Fisher exact (not stated which), one or more concurrent medication vs none, {name} (yes / no)",
        software_reported="SAS 9.4",counts=[[one,245-one],[nn,264-nn]],reported_p=p,data_source="table 2, derived (one or more = total minus none; no = group N minus yes)",
        reconstruction_note="one or more yes = Total minus None; no = group N (245 / 264) minus yes",
        notes="rows: one or more (n=245) / none (n=264); columns: yes / no",method_quote=Q230b,method_quote_location="methods|table footnote")
    j+=1

# ---------- 231 ----------
Q231="Finally, all participants’ overall knowledge level was determined to find the association between the categorised variables, and Fisher’s exact test was performed. | *Using Fisher’s exact test."
add("random_pmc-231-4",7,test_family="contingency_2xk",test_reported="Fisher exact test, correct way of holding the tooth (yes / no) vs measured knowledge",
    counts=[[9,5],[1,3]],reported_p="0.275",data_source="table 3, derived",
    reconstruction_note="second row derived: totals high-moderate 10 and low 8 (Table 4, gender rows) minus the printed row",
    notes="rows: correct / not correct; columns: high-moderate / low",method_quote=Q231,method_quote_location="methods|table footnote")
for j,(name,c,p,lev) in enumerate([("gender (male / female)",[[5,3],[5,5]],"0.664","male / female"),
    ("clinical grade (house officer-resident / specialist-senior specialist)",[[3,7],[7,1]],"0.025","house officer-resident / specialist-senior specialist"),
    ("country of graduation (Oman / others)",[[8,6],[2,2]],"1.000","Oman / others"),
    ("experience in years (<=15 / >15)",[[8,8],[2,0]],"0.477","<=15 / >15")],start=8):
    add("random_pmc-231-4",j,test_family="contingency_2xk",test_reported=f"Fisher exact test, measured knowledge (high-moderate / low) vs {name}",
        counts=c,reported_p=p,data_source="table 4, exact",reconstruction_note="",
        notes=f"rows: {lev}; columns: high-moderate / low"+("; Table 1 gives experience 9 / 9, Table 4 gives 16 / 2" if "experience" in name else "")+("; Table 1 gives 4 clinical grades (5/5/5/3); Table 4 groups them in 2 (10 / 8)" if "clinical" in name else ""),
        method_quote=Q231,method_quote_location="methods|table footnote")
rows[-3]["method_quote"]=rows[-3]["method_quote"]  # placeholder

# ---------- 232 ----------
Q232="Descriptive statistics were used to assess the characteristics of the study population, and the Chi-square test was used to compare categorical variables."
T1=[ # name, levels, rows, p
("maternal passive smoking before pregnancy","yes / no",[[690,3517,620,111],[4230,20408,3714,814]],"0.091"),
("maternal alcohol consumption before pregnancy","yes / no",[[91,385,87,17],[4829,23540,4247,908]],"0.222"),
("maternal folic acid consumption before or during pregnancy","yes / no",[[4708,22807,4146,895],[212,1118,188,30]],"0.134"),
("maternal history of adverse pregnancy outcomes","yes / no",[[856,3659,710,163],[4064,20266,364,762]],"< 0.001"),
("maternal history of pregnancy complications","yes / no",[[708,3200,539,121],[4212,20725,3795,804]],"0.052"),
("maternal gestational weight gain range","inadequate / adequate / excessive",[[1638,7393,505,93],[2429,10860,1557,270],[853,5672,2272,562]],"< 0.001"),
("maternal pregnancy complications in this pregnancy","yes / no",[[616,4421,1129,299],[4304,19504,3205,626]],"< 0.001"),
("paternal age","<25 / 25-29 / 30-34 / >=35 y",[[332,1638,286,74],[1760,8707,1559,320],[1644,8047,1468,317],[1184,5533,1021,214]],"0.799"),
("paternal ethnicity","Han / minority",[[4760,23142,4196,902],[160,783,138,23]],"0.614"),
("paternal educational level","4 levels",[[603,2888,544,103],[1252,6077,1141,244],[2640,12927,2317,478],[425,2033,332,100]],"0.135"),
("paternal smoking status before wife pregnancy","yes / no",[[2112,10096,1953,397],[2808,13829,2381,528]],"0.006"),
("paternal alcohol consumption before wife pregnancy","yes / no",[[1262,5961,1096,235],[3658,17964,3238,690]],"0.717"),
]
T2=[
("paternal age","<25 / 25-29 / 30-34 / >=35 y",[[206,1494,420,210],[786,6990,3298,1272],[372,5704,3952,1448],[78,3930,2922,1022]],"< 0.001"),
("paternal ethnicity","Han / minority",[[1412,17480,10402,3706],[30,638,190,246]],"< 0.001"),
("paternal educational level","4 levels",[[120,2178,1156,684],[870,5424,1876,544],[388,9092,6498,2384],[64,1424,1062,340]],"< 0.001"),
("paternal smoking status before wife pregnancy","yes / no",[[962,7260,4390,1946],[480,10858,6202,2006]],"< 0.001"),
("paternal alcohol consumption before wife pregnancy","yes / no",[[342,4110,2884,1218],[1100,14008,7708,2734]],"< 0.001"),
("maternal age","<25 / 25-29 / 30-34 / >=35 y",[[57,911,581,220],[539,6293,3716,1325],[533,6933,3835,1502],[313,3981,2460,905]],"0.002"),
("maternal ethnicity","Han / minority",[[1422,17885,10442,3907],[20,233,150,45]],"0.581"),
("maternal educational level","4 levels",[[93,1377,779,298],[403,5095,3094,1103],[693,8275,4794,1832],[253,3371,1925,719]],"0.354"),
("parity","yes / no",[[737,9411,5435,2075],[705,8707,5157,1877]],"0.530"),
("family income per month","<=2500 / 2500-5000 / >5000 RMB",[[816,3470,1324,282],[420,9582,5990,2214],[206,5066,3278,1456]],"< 0.001"),
("maternal active smoking before pregnancy","yes / no",[[0,198,112,32],[1442,17920,10480,3920]],"< 0.001"),
("maternal passive smoking before pregnancy","yes / no",[[204,2568,1596,570],[1238,15550,8996,3382]],"0.215"),
("maternal alcohol consumption before pregnancy","yes / no",[[8,306,210,56],[1434,17812,10382,3896]],"< 0.001"),
("maternal folic acid consumption before or during pregnancy","yes / no",[[1370,17280,10136,3770],[72,838,456,182]],"0.498"),
("maternal history of adverse pregnancy outcomes","yes / no",[[179,2740,1832,637],[1263,15378,8760,3315]],"< 0.001"),
("maternal history of pregnancy complications","yes / no",[[78,2218,1518,754],[1364,15900,9074,3198]],"< 0.001"),
("maternal gestational weight gain range","under / normal / excessive",[[415,5254,2757,1203],[630,8105,4657,1724],[397,4759,3178,1025]],"< 0.001"),
("maternal pregnancy complications in this pregnancy","yes / no",[[239,3392,1987,847],[1203,14726,8605,3105]],"< 0.001"),
]
N1=[4920,23925,4334,925]; N2=[1442,18118,10592,3952]
j=7
for tab,T,N,who in ((1,T1,N1,"maternal"),(2,T2,N2,"paternal")):
    for name,lev,c,p in T:
        cs=[sum(col) for col in zip(*c)]
        note="rows: levels of the characteristic; columns: 4 BMI groups. "
        ds=f"table {tab}, exact"; rn=""
        if cs!=N: note+=f"column sums {cs} differ from group n {N}. "
        if tab==1 and "adverse" in name:
            note+="overweight 'no' cell printed 364 (12.6); 4,334 - 710 = 3,624 fits 12.6%; recorded as printed. "
        if tab==2 and name=="paternal alcohol consumption before wife pregnancy":
            ds="table 2, derived (one cell)"; rn="overweight 'no' cell printed '7,08 (30.2)'; 7,708 = 10,592 - 2,884"
        add("random_pmc-232-1",j,test_family="contingency_rxc" if len(c)>2 else "contingency_2xk",
            test_reported=f"Pearson chi-square, {who} pre-pregnancy BMI (underweight / normal / overweight / obesity) vs {name} ({lev})",
            counts=c,reported_p=p,data_source=ds,reconstruction_note=rn,notes=note,method_quote=Q232,method_quote_location="methods")
        j+=1

# ---------- 234 ----------
Q234="The association of ATAD2 expression with clinicopathologic features was examined by the chi-square test or Fisher exact test."
T234=[("intrahepatic metastasis (- / +)",[[72,47],[129,53]],"< 0.001"),
("multicentric occurrence (- / +)",[[116,3],[176,6]],"0.418"),
("AJCC T-stage (1 / 2 / 3 / 4)",[[35,48,33,3],[72,71,36,3]],"< 0.001"),
("BCLC stage (0-A / B / C)",[[50,60,9],[92,80,10]],"0.004"),
("albumin level (>3.5 / <=3.5 g/dL)",[[100,19],[158,24]],"0.128"),
("AFP level (<=200 / >200 ng/mL)",[[61,54],[102,73]],"0.052"),
("etiology (non-viral / HBV / HCV)",[[18,90,11],[25,141,16]],"0.700"),
("liver cirrhosis (- / +)",[[59,60],[87,95]],"0.509"),
("early recurrence <=2 yr (- / +)",[[37,82],[74,108]],"< 0.001"),
("late recurrence >2 yr (- / +)",[[24,13],[50,24]],"0.619")]
for j,(name,(pos,n),p) in enumerate([(a,(b[0],b[1]),c) for a,b,c in T234],start=7):
    neg=[a-b for a,b in zip(n,pos)]
    add("random_pmc-234-1",j,test_family="contingency_2xk",
        test_reported=f"chi-square or Fisher exact (not stated which), ATAD2 expression (positive / negative) vs {name}",
        counts=[pos,neg],reported_p=p,data_source="table 1, derived",reconstruction_note="ATAD2-negative = level n minus ATAD2-positive n",
        notes="rows: ATAD2 positive / negative; columns: levels of the variable"+("; AFP: partial data (n=175)" if "AFP" in name else "")+("; late recurrence: only the 74 patients without early recurrence" if "late" in name else ""),
        method_quote=Q234,method_quote_location="methods")

with open(os.path.join(here,"new_rows.csv"),"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=hdr); w.writeheader(); w.writerows(rows)

# ---------- quotes for old rows ----------
Q=[]
for i in range(1,7): Q.append((f"random_pmc-230-{i}",Q230+" | † P-value compares biliary tract cancer subtypes, thereby describing variation between BTC subtypes.","methods|table footnote","","",""))
for i in range(1,7): Q.append((f"random_pmc-231-{i}",Q231,"methods|table footnote","","",""))
for i in range(1,7): Q.append((f"random_pmc-232-{i}",Q232,"methods","","",""))
for i in range(1,7): Q.append((f"random_pmc-234-{i}",Q234,"methods","","",""))
with open(os.path.join(here,"quotes.csv"),"w",newline="") as f:
    w=csv.writer(f); w.writerow(["id","method_quote","method_quote_location","method_reported_new","test_reported_new","note"]); w.writerows(Q)
from collections import Counter
print(Counter(r["id"].split("-")[1] for r in rows))
