F1="There were no significant differences in any of these characteristics between arms based on Kruskal-Wallis P value for continuous variables and chi-square P value for categorical variables."
M="The Wilcoxon rank-sum, chi-square, and Fisher's exact tests compared selected features between groups."
F2="Toxicity was summarized descriptively, and toxicity proportions by grade were compared between groups using Fisher's exact test.|Fisher exact P value."
BASE=dict(field="medicine (oncology, prostate cancer RCT)",doi="10.1200/jco-25-01553",citation="Kishan et al. 2025",journal="J Clin Oncol",year="2025",test_family="contingency_2xk",software_reported="SAS 9.4; R 4.3.3",method_reported="asymptotic",exact_stat="chisq")
G="rows: SBRT only (n=42) / 177Lu + SBRT (n=45); columns: "
R=[]
def t1(v,cols,c,p="n.s. (table footnote)",ds="table 1, exact"):
    d=dict(test_reported=f"Chi-square test, {v}, SBRT vs 177Lu + SBRT (2x{len(cols)})",counts=c,reported_p=p,data_source=ds,notes=G+", ".join(cols)+("; Table 1 gives no p for this row; footnote: no significant differences" if p.startswith("n.s.") else "; p printed in the label row"),method_quote=F1,method_quote_location="table footnote")
    if p.startswith("n.s."): d["reported_significant"]="false"
    R.append(d)
t1("race",["White","Black","Hispanic","East Asian","other"],[[37,2,1,1,1],[35,5,3,2,0]])
t1("type of previous definitive treatment",["radical prostatectomy","radiotherapy"],[[30,12],[33,12]])
t1("number of recurrences",["1","2-3",">=4"],[[16,20,6],[24,18,3]])
t1("previous ADT",["yes","no"],[[16,26],[25,20]])
t1("previous ARSI",["yes","no"],[[9,33],[8,37]])
t1("previous chemotherapy",["yes","no"],[[3,39],[3,42]])
t1("previous metastasis-directed therapy",["yes","no"],[[16,26],[13,32]])
t1("concurrent recurrence in prostate or fossa",["yes","no"],[[9,33],[5,40]])
t1("initial ISUP grade group",["1","2","3","4","5"],[[3,7,10,5,17],[2,12,15,3,13]])
t1("stage by conventional imaging",["N0M0","N1M0","N0M1a","N0M1b"],[[29,2,2,9],[34,1,1,9]])
t1("stage by PSMA",["N1a/M1a","M1b"],[[26,16],[28,17]],p="0.97572")
t1("lesion count by PSMA",["1","2","3","4","5"],[[17,13,5,2,5],[20,11,7,2,5]],p="0.93242")
t1("PSMA tracer",["68Ga-PSMA","18F-piflufolastat"],[[29,13],[25,20]])
U="Chi-square or Fisher exact test (test not stated per comparison)"
R.append(dict(test_reported=U+", PSA decline >= 50%, SBRT vs 177Lu + SBRT (2x2)",method_reported="unspecified",counts=[[13,29],[23,21]],reported_p=".04",data_source="rebuilt: denominator 44 for 177Lu + SBRT from 23 (52%)",reconstruction_note="13 (31%) of 42; 23 (52%) fits 23/44, not 23/45 (51%)",notes="rows: SBRT / 177Lu + SBRT; columns: decline >= 50% / no",method_quote=M,method_quote_location="methods"))
R.append(dict(test_reported=U+", upstaging at progression, SBRT vs 177Lu + SBRT patients with progression (2x2)",method_reported="unspecified",counts=[[11,25],[10,19]],reported_p=".74",data_source="results text, derived: n minus yes",notes="rows: SBRT (n=36 progressions) / 177Lu + SBRT (n=29); columns: upstaging yes / no",method_quote=M,method_quote_location="methods"))
R.append(dict(test_reported=U+", further upstaging at progression, SBRT vs 177Lu + SBRT (2x2)",method_reported="unspecified",counts=[[9,27],[3,26]],reported_p=".13",data_source="results text, derived: n minus yes",notes="rows: SBRT (n=36) / 177Lu + SBRT (n=29); columns: yes / no",method_quote=M,method_quote_location="methods"))
def t2(v,cols,c,p,ds,note=""):
    R.append(dict(test_reported=f"Fisher exact test, {v} by grade, SBRT vs 177Lu + SBRT (2x{len(cols)})",method_reported="exact",exact_stat="prob",counts=c,reported_p=p,data_source=ds,notes="rows: SBRT / 177Lu + SBRT; columns: "+", ".join(cols)+note,method_quote=F2,method_quote_location="methods|table footnote"))
D="table 2, derived: n minus grades"
t2("anemia",["none","grade 1"],[[33,9],[31,14]],".3",D)
t2("lymphopenia",["none","grade 1","grade 2","grade 3"],[[30,6,4,2],[20,14,8,3]],".08",D)
t2("neutropenia",["none","grade 1","grade 2"],[[41,1,0],[40,4,1]],".4",D)
t2("thrombocytopenia",["none","grade 1"],[[38,4],[39,6]],".7",D)
t2("transaminitis",["none","grade 1"],[[41,1],[45,0]],".5",D)
t2("renal failure",["none","grade 2"],[[41,1],[45,0]],".48",D,"; empty grade 1 column (0, 0) dropped")
t2("fatigue",["none","grade 1","grade 2"],[[8,26,0],[13,27,2]],".4","rebuilt: denominators 34 and 42 from % (76.5, 64.3, 4.8)","; denominators of this row are not 42 / 45")
t2("dry mouth",["none","grade 1"],[[34,2],[41,3]],"1.0","rebuilt: denominators 36 and 44 from % (5.6, 6.8)","; denominators of this row are not 42 / 45")
t2("dry eyes",["none","grade 1"],[[42,0],[43,2]],".5",D)
t2("nausea",["none","grade 1","grade 2"],[[29,5,1],[41,4,0]],".4","rebuilt: SBRT denominator 35 from % (14.3, 2.9)","; SBRT denominator 35, not 42")
t2("constipation",["none","grade 1","grade 2"],[[33,2,0],[38,6,1]],".4","rebuilt: SBRT denominator 35 from % (5.7)","; SBRT denominator 35, not 42")
t2("diarrhea",["none","grade 1"],[[42,0],[40,5]],".06",D)
t2("abdominal pain",["none","grade 1","grade 2"],[[33,1,1],[43,2,0]],".8","rebuilt: SBRT denominator 35 from % (2.9)","; SBRT denominator 35, not 42")
