P(788,'clinical nutrition (COVID-19, nutritional risk)','counts',39,39,'Table 3: 4 tests survivors vs non-survivors; Table 2: 35 tests across NRS-2002 risk groups; 2 linear-by-linear trend tests (HIV, SCA) not in scope')
qm="The comparison was performed using Kruskal–Wallis or one-way ANOVA for quantitative and Chi-square test or Fishers exact test for qualitative and categorical variables, respectively."
q3c=qm+"|P-Value obtained by chi-square test unless indicated."
q3f=qm+"|Fishers Exact test."
n3="rows: survivors / non-survivors; columns: score levels"
R("Chi-square test, NRS-2002 age score (<70, >=70), survivors vs non-survivors",[[295,84],[10,11]],"0.002",ds='table 3, exact',notes=n3+"; Table 1 gives 305 / 65 for the age score, Table 3 gives 305 / 95",q=q3c,ql='methods|table footnote')
R("Fisher exact test, NRS-2002 severity of disease score (2, 3; scores 0 and 1 empty), survivors vs non-survivors",[[328,51],[3,18]],"<0.0001",method='exact',es='prob',ds='table 3, exact',notes=n3+"; empty score levels 0 and 1 dropped",q=q3f,ql='methods|table footnote')
R("Chi-square test, NRS-2002 impaired nutritional status score (0-3), survivors vs non-survivors (2x4)",[[22,70,187,100],[0,5,2,14]],"<0.0001",ds='table 3, exact',notes=n3,q=q3c,ql='methods|table footnote')
R("Chi-square test, Glasgow Prognostic Score (0, 1, 2), survivors vs non-survivors (2x3)",[[43,131,205],[0,3,18]],"0.015",ds='table 3, exact',notes=n3,q=q3c,ql='methods|table footnote')
qc=qm+"|Chi-square test."
qf=qm+"|Fisher's exact test."
g=[13,242,145]
n2="rows: yes / no; columns: NRS-2002 at risk (n=13), moderate (n=242), severe (n=145); no = group n minus yes"
def B(t,y,p,f):
    if f=='b': R("Chi-square test, "+t+" by NRS-2002 risk group (2x3)",[y,[a-b for a,b in zip(g,y)]],p,ds='table 2, derived (no = group n minus yes)',notes=n2,q=qc,ql='methods|table footnote')
    else: R("Fisher exact test, "+t+" by NRS-2002 risk group (2x3)",[y,[a-b for a,b in zip(g,y)]],p,method='exact',es='prob',ds='table 2, derived (no = group n minus yes)',notes=n2,q=qf,ql='methods|table footnote')
R("Chi-square test, gender female/male by NRS-2002 risk group (2x3)",[[5,101,59],[8,141,86]],"0.981",ds='table 2, exact',notes="rows: female / male; columns: at risk, moderate, severe",q=qc,ql='methods|table footnote')
for t,y,p,f in [("smoking history",[0,11,7],"0.866",'b'),("diabetes",[3,59,40],"0.787",'b'),("hypertension",[5,66,61],"0.009",'b'),("cancer",[0,5,8],"0.181",'c'),("CVD",[4,24,26],"0.016",'b'),("CKD",[0,7,5],"0.845",'c'),
 ("hyperlipidemia",[0,11,4],"0.467",'b'),("hypothyroidism",[0,9,5],"1.000",'b'),("history of CVA",[1,10,15],"0.075",'b'),("asthma",[0,7,6],"0.719",'c'),("COPD",[0,5,3],"1.000",'c'),("autoimmune disorders",[2,10,8],"0.200",'b'),
 ("TB",[0,0,1],"0.395",'c'),("Parkinson",[0,1,2],"0.601",'c'),("IBD",[0,1,2],"0.601",'c'),("chronic liver failure",[0,1,3],"0.256",'c'),
 ("nausea",[10,197,111],"0.526",'b'),("vomiting",[2,32,25],"0.538",'b'),("diarrhea",[1,41,20],"0.511",'b'),("constipation",[1,19,28],"0.005",'b'),("impaired appetite",[6,216,136],"0.002",'b'),("loss of smell or taste",[0,76,33],"0.014",'b'),
 ("dyspnea",[10,178,121],"0.077",'b'),("fever",[11,223,134],"0.744",'b'),("cough",[13,204,111],"0.036",'b'),("headache",[11,99,41],"<0.0001",'b'),("chest pain",[11,121,78],"0.047",'b'),("fatigue",[10,188,102],"0.266",'b')]:
    B(t,y,p,f)
R("Fisher exact test, O2 saturation (<=93% / >93%) by NRS-2002 risk group (2x3)",[[13,236,145],[0,6,0]],"0.147",method='exact',es='prob',ds='table 2, exact',notes="rows: <=93% / >93%; columns: at risk, moderate, severe",q=qf,ql='methods|table footnote')
R("Chi-square test, respiratory rate (>=30 / <30 per min) by NRS-2002 risk group (2x3)",[[11,228,141],[2,14,4]],"0.084",ds='table 2, exact',notes="rows: >=30 / <30 breaths per min; columns: at risk, moderate, severe",q=qc,ql='methods|table footnote')
R("Chi-square test, unit admission (ICU / non-ICU) by NRS-2002 risk group (2x3)",[[0,14,56],[13,228,89]],"<0.0001",ds='table 2, exact',notes="rows: ICU / non-ICU; columns: at risk, moderate, severe",q=qc,ql='methods|table footnote')
R("Chi-square test, Glasgow Prognostic Score (0, 1, 2) by NRS-2002 risk group (3x3)",[[3,7,3],[36,93,113],[4,34,107]],"<0.0001",fam='contingency_rxc',ds='table 2, exact',notes="rows: at risk, moderate, severe; columns: GPS 0, 1, 2",q=qc,ql='methods|table footnote')
R("Chi-square test, clinical outcome (death / discharge) by NRS-2002 risk group (2x3)",[[0,5,16],[13,237,129]],"<0.0001",ds='table 2, exact',notes="rows: death / discharge; columns: at risk, moderate, severe",q=qc,ql='methods|table footnote')
R("Chi-square test, nutrition support (oral, enteral, TPN, enteral + parenteral) by NRS-2002 risk group (3x4)",[[13,0,0,0],[217,22,1,2],[88,49,1,7]],"<0.0001",fam='contingency_rxc',ds='table 2, exact',notes="rows: at risk, moderate, severe; columns: oral, enteral, TPN, enteral + parenteral",q=qc,ql='methods|table footnote')
